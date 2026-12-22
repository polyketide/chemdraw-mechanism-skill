#!/usr/bin/env python3
"""Clean-room CDXML layout, markup, face=96 bitmask, row_gaps_bl, and label-flip gate (MIT).

Zero external dependencies (stdlib only). Checks five recurring real-world failure modes
in ChemDraw CDXML generation pipelines:
  1. CDXML-FORMULA-FACE96: Bitmask helper treating face & 96 == 96 (Formula) as normal size,
     only (face & 96) in (32, 64) as sub/superscript (prevents 32% bbox underestimation).
  2. CDXML-MARKUP-HYGIENE: Blocks bare caret superscripts (^3-, ^-1), bare ion charges
     (Fe2+, Mg2+, BF4-), Unicode sub/superscripts, and unbalanced _{...}/^{...} braces in
     CDXML display fields (above/below/left/right/caption/label/title/heading).
  3. CDXML-ROW-GAPS-OVERRIDE: Flags per-row row_gaps_bl overrides below a safe minimum
     (default 1.5 bl) that silently defeat top-level row_gap_bl increases.
  4. CDXML-LABEL-DISPLAY-FLIP: Collision-aware Left<->Right terminal heteroatom label
     justification flipper (checks text-box vs text-box + text-box vs bond + atom centers)
     writing LabelDisplay, LabelJustification, LabelAlignment, and Justification together
     so ChemDraw preserves explicit orientations on open (prevents auto-flip OH<->HO hits).
  5. CDXML-ANTI-STALE: Simple mtime guard refusing pre-rendered CDXML older than its spec.

Usage:
  python3 -I -B cdxml_layout_gate.py --selftest
  python3 -I -B cdxml_layout_gate.py --check-markup path/to/spec.json
  python3 -I -B cdxml_layout_gate.py --flip-labels in.rendered.cdxml --out out.cdxml
"""
from __future__ import annotations

import argparse
import collections
import json
import math
import pathlib
import re
import sys
import tempfile
import xml.etree.ElementTree as ET
from typing import Any

DISPLAY_KEYS = frozenset({"above", "below", "left", "right", "caption", "label", "title", "heading"})
SKIP_KEYS = frozenset({"smiles", "reactant_smiles", "product_smiles", "template", "above_smiles", "below_smiles"})

UNICODE_SUBSUP_RE = re.compile(r"[₀₁₂₃₄₅₆₇₈₉⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻]+")
BARE_CARET_RE = re.compile(r"\^(?!\{)(?:[0-9n]*[+\-\u2022]|[0-9]+)")
BARE_ION_RE = re.compile(
    r"\b(?:Fe|Cu|Mg|Mn|Zn|Ca|Co|Ni|Cr|Pd|Pt|Au|Ag|Rh|Ru|Ir|Sn|Ti|Ce|Sm|Bi|Mo|W)[234]\+(?![a-zA-Z0-9}])"
    r"|\b(?:BF|PF|ClO)_?\{?[46]\}?-(?![a-zA-Z0-9}])"
    r"|\b(?:PO|VO|SO|CO|HPO|OPO|OSO)_?\{?[34]\}?\^(?!\{)[234]-"
)


def is_script_run(face: int) -> bool:
    """Return True only for CDXML subscript (32) or superscript (64), NOT Formula (96 = 32|64)."""
    return (face & 96) in (32, 64)


def is_stale_artifact(spec_path: pathlib.Path, staged_cdxml: pathlib.Path, tolerance_s: float = 0.5) -> bool:
    """Return True when staged_cdxml is missing or older than spec_path by more than tolerance_s."""
    if not staged_cdxml.exists():
        return True
    if not spec_path.exists():
        return False
    return spec_path.stat().st_mtime > staged_cdxml.stat().st_mtime + tolerance_s


def check_markup_text(text: str) -> list[str]:
    """Validate one CDXML display text string for native _{...}/^{...} markup hygiene."""
    issues: list[str] = []
    if UNICODE_SUBSUP_RE.search(text):
        issues.append("CDXML-UNICODE-SUBSUP: use _{...}/^{...} markup instead of Unicode sub/superscripts")
    if BARE_CARET_RE.search(text):
        issues.append("CDXML-BARE-CARET: wrap superscripts in ^{...} (e.g. PO_{4}^{3-}, min^{-1})")
    if BARE_ION_RE.search(text):
        issues.append("CDXML-BARE-ION: format ion charges as ^{2+}/^{3-}/_{4}^{-} markup")
    if text.count("{") != text.count("}"):
        issues.append("CDXML-UNBALANCED-BRACE: unmatched '{' or '}' in markup")
    return issues


def check_spec_layout_and_markup(doc: dict[str, Any], min_row_gap_bl: float = 1.5) -> list[dict[str, str]]:
    """Audit a reaction-scheme JSON spec for markup violations and tight row_gaps_bl overrides."""
    findings: list[dict[str, str]] = []

    rg = doc.get("row_gaps_bl")
    if isinstance(rg, dict):
        for k, v in rg.items():
            if isinstance(v, (int, float)) and v < min_row_gap_bl:
                findings.append({
                    "code": "CDXML-ROW-GAPS-OVERRIDE",
                    "path": f"$.row_gaps_bl.{k}",
                    "msg": f"per-row gap {v} bl < {min_row_gap_bl} bl (overrides top-level row_gap_bl)",
                })
    elif isinstance(rg, list):
        for i, v in enumerate(rg):
            if isinstance(v, (int, float)) and v < min_row_gap_bl:
                findings.append({
                    "code": "CDXML-ROW-GAPS-OVERRIDE",
                    "path": f"$.row_gaps_bl[{i}]",
                    "msg": f"per-row gap {v} bl < {min_row_gap_bl} bl (overrides top-level row_gap_bl)",
                })

    def _walk(obj: Any, path: str) -> None:
        if isinstance(obj, dict):
            for k, v in obj.items():
                if k in SKIP_KEYS or k.startswith("_"):
                    continue
                if k in DISPLAY_KEYS:
                    vals = v if isinstance(v, list) else [v]
                    for item in vals:
                        if isinstance(item, str):
                            for msg in check_markup_text(item):
                                code, detail = msg.split(": ", 1)
                                findings.append({"code": code, "path": f"{path}.{k}", "msg": detail})
                else:
                    _walk(v, f"{path}.{k}")
        elif isinstance(obj, list):
            for idx, item in enumerate(obj):
                _walk(item, f"{path}[{idx}]")

    _walk(doc, "$")
    return findings


def _box(el: ET.Element) -> tuple[float, float, float, float] | None:
    b = el.get("BoundingBox")
    if not b:
        return None
    v = [float(x) for x in b.split()]
    return (min(v[0], v[2]), min(v[1], v[3]), max(v[0], v[2]), max(v[1], v[3]))


def _box_gap(a: tuple[float, float, float, float], b: tuple[float, float, float, float]) -> float:
    dx = max(a[0] - b[2], b[0] - a[2], 0.0)
    dy = max(a[1] - b[3], b[1] - a[3], 0.0)
    if dx == 0.0 and dy == 0.0:
        return -min(min(a[2], b[2]) - max(a[0], b[0]), min(a[3], b[3]) - max(a[1], b[1]))
    return math.hypot(dx, dy)


def _overlap_area(a: tuple[float, float, float, float], b: tuple[float, float, float, float]) -> float:
    dx = min(a[2], b[2]) - max(a[0], b[0])
    dy = min(a[3], b[3]) - max(a[1], b[1])
    return dx * dy if (dx > 0.0 and dy > 0.0) else 0.0


def _seg_in_box(
    p: tuple[float, float],
    q: tuple[float, float],
    b: tuple[float, float, float, float],
    skip: float = 1.2,
    n: int = 32,
) -> bool:
    if (p[0] <= b[0] and q[0] <= b[0]) or (p[0] >= b[2] and q[0] >= b[2]):
        return False
    if (p[1] <= b[1] and q[1] <= b[1]) or (p[1] >= b[3] and q[1] >= b[3]):
        return False
    seg_l = math.hypot(q[0] - p[0], q[1] - p[1]) or 1.0
    for i in range(n + 1):
        t = i / n
        if t * seg_l < skip or (1.0 - t) * seg_l < skip:
            continue
        x = p[0] + (q[0] - p[0]) * t
        y = p[1] + (q[1] - p[1]) * t
        if b[0] < x < b[2] and b[1] < y < b[3]:
            return True
    return False


def flip_colliding_terminal_labels(
    src: pathlib.Path,
    dst: pathlib.Path | None = None,
    passes: int = 3,
    anchor_offset_pt: float = 3.4,
) -> dict[str, Any]:
    """Resolve terminal atom-label tt/tb overlaps via explicit Left<->Right justification flips.

    Moves zero atom coordinates and leaves all bonds/stereochemistry untouched. Sets LabelDisplay
    alongside LabelJustification/LabelAlignment/Justification so ChemDraw keeps the chosen side.
    """
    tree = ET.parse(src)
    root = tree.getroot()

    labels: list[dict[str, Any]] = []
    all_pos: dict[str, tuple[float, float]] = {}
    all_bonds: list[tuple[str, str]] = []
    deg: collections.Counter[str] = collections.Counter()

    for page in root.findall(".//page"):
        for pt in page.findall("t"):
            bb = _box(pt)
            if bb is not None:
                labels.append({
                    "el": None, "t_el": pt, "id": "", "frag_id": -1,
                    "flippable": False, "cur_box": bb, "cur_side": "Fixed",
                })
        for fidx, frag in enumerate(page.findall(".//fragment")):
            for n in frag.findall("n"):
                nid, p = n.get("id") or "", n.get("p")
                if nid and p:
                    vals = p.split()
                    all_pos[nid] = (float(vals[0]), float(vals[1]))
            for b in frag.findall("b"):
                u, v = b.get("B") or "", b.get("E") or ""
                if u and v:
                    all_bonds.append((u, v))
                    deg[u] += 1
                    deg[v] += 1
            for n in frag.findall("n"):
                nid = n.get("id") or ""
                t = n.find("t")
                if t is None or nid not in all_pos:
                    continue
                txt = "".join(t.itertext()).strip()
                if not txt:
                    continue
                nx, ny = all_pos[nid]
                bb = _box(t)
                cur = t.get("LabelJustification") or t.get("Justification") or "Left"
                if cur not in ("Left", "Right"):
                    cur = "Left"
                w = (bb[2] - bb[0]) if bb is not None else max(len(txt) * 6.5, 8.0)
                y0, y1 = (bb[1], bb[3]) if bb is not None else (ny - 3.7, ny + 3.7)
                box_l = (nx - anchor_offset_pt, y0, nx - anchor_offset_pt + w, y1)
                box_r = (nx + anchor_offset_pt - w, y0, nx + anchor_offset_pt, y1)
                labels.append({
                    "el": n, "t_el": t, "id": nid, "frag_id": fidx, "xy": (nx, ny),
                    "txt": txt, "orig_side": cur, "cur_side": cur,
                    "box_l": box_l, "box_r": box_r,
                    "cur_box": bb if bb is not None else (box_r if cur == "Right" else box_l),
                    "flippable": False,
                })

    for lb in labels:
        if lb["el"] is not None:
            lb["flippable"] = len(lb["txt"]) >= 2 and deg.get(lb["id"], 0) <= 1

    def _score_one(bx: tuple[float, float, float, float], idx: int, oid: str) -> tuple[int, int, int, float]:
        tt = near = 0
        pen = 0.0
        for j, ob_rec in enumerate(labels):
            if j == idx:
                continue
            g = _box_gap(bx, ob_rec["cur_box"])
            if g < -0.1:
                tt += 1
                pen += _overlap_area(bx, ob_rec["cur_box"])
            elif g < 1.5:
                near += 1
                pen += (1.5 - g) * 0.5
        tb = sum(
            1 for u, v in all_bonds
            if oid not in (u, v) and u in all_pos and v in all_pos and _seg_in_box(all_pos[u], all_pos[v], bx)
        )
        at = sum(
            1 for aid, (ax, ay) in all_pos.items()
            if aid != oid and (bx[0] - 1.2 < ax < bx[2] + 1.2 and bx[1] - 1.2 < ay < bx[3] + 1.2)
        )
        return (tt, tb, at + near, round(pen, 2))

    def _totals() -> tuple[int, int]:
        tt = 0
        for i in range(len(labels)):
            for j in range(i + 1, len(labels)):
                if labels[i]["frag_id"] == -1 and labels[j]["frag_id"] == -1:
                    continue
                if _box_gap(labels[i]["cur_box"], labels[j]["cur_box"]) < -0.1:
                    tt += 1
        tb = 0
        for lb in labels:
            if lb["el"] is None:
                continue
            oid = lb["id"]
            tb += sum(
                1 for u, v in all_bonds
                if oid not in (u, v) and u in all_pos and v in all_pos and _seg_in_box(all_pos[u], all_pos[v], lb["cur_box"])
            )
        return tt, tb

    before_tt, before_tb = _totals()
    if before_tt > 0 or before_tb > 0:
        for _ in range(passes):
            changed = 0
            for idx, lb in enumerate(labels):
                if not lb["flippable"]:
                    continue
                cur_sc = _score_one(lb["cur_box"], idx, lb["id"])
                if cur_sc[0] == 0 and cur_sc[1] == 0:
                    continue
                alt = "Right" if lb["cur_side"] == "Left" else "Left"
                alt_bx = lb["box_r"] if alt == "Right" else lb["box_l"]
                if _score_one(alt_bx, idx, lb["id"]) < cur_sc:
                    lb["cur_side"] = alt
                    lb["cur_box"] = alt_bx
                    changed += 1
            if not changed:
                break

    flipped: list[str] = []
    for lb in labels:
        if lb["el"] is not None and lb["cur_side"] != lb["orig_side"]:
            side = lb["cur_side"]
            t = lb["t_el"]
            nx, ny = lb["xy"]
            t.set("LabelJustification", side)
            t.set("LabelAlignment", side)
            t.set("Justification", side)
            lb["el"].set("LabelDisplay", side)
            ty = float(t.get("p").split()[1]) if t.get("p") else ny + 3.64
            t.set("p", f"{nx + (3.89 if side == 'Right' else -3.89):.2f} {ty:.2f}")
            t.attrib.pop("BoundingBox", None)
            flipped.append(f"{lb['id']}:{lb['txt']}({lb['orig_side']}->{side})")

    after_tt, after_tb = _totals()
    if dst is not None and flipped:
        tree.write(dst, encoding="utf-8", xml_declaration=True)
    return {
        "before_tt": before_tt, "before_tb": before_tb,
        "after_tt": after_tt, "after_tb": after_tb,
        "flipped": len(flipped), "detail": flipped,
    }


def _selftest() -> int:
    checks = 0

    def _ok(cond: bool, msg: str) -> None:
        nonlocal checks
        assert cond, msg
        checks += 1

    # 1. CDXML-FORMULA-FACE96 bitmask
    _ok(not is_script_run(0), "face=0 must not be script")
    _ok(is_script_run(32), "face=32 must be subscript")
    _ok(is_script_run(64), "face=64 must be superscript")
    _ok(not is_script_run(96), "face=96 (Formula 32|64) must be normal size")
    _ok(is_script_run(33), "face=33 (bold+sub) must be subscript")
    _ok(not is_script_run(97), "face=97 (bold+Formula) must be normal size")

    # 2. CDXML-MARKUP-HYGIENE
    _ok(check_markup_text("Pd(OAc)_{2}, PO_{4}^{3-}, Fe^{2+}, min^{-1}, Δ") == [], "valid native markup must pass")
    _ok(any("CDXML-BARE-CARET" in x for x in check_markup_text("- PO_{4}^3-")), "bare ^3- must fail")
    _ok(any("CDXML-BARE-CARET" in x for x in check_markup_text("k_obs 4.7 min^-1")), "bare ^-1 must fail")
    _ok(any("CDXML-UNICODE-SUBSUP" in x for x in check_markup_text("H₂O")), "Unicode sub must fail")
    _ok(any("CDXML-UNICODE-SUBSUP" in x for x in check_markup_text("Zn²⁺")), "Unicode sup must fail")
    _ok(any("CDXML-BARE-ION" in x for x in check_markup_text("ATP, Mg2+, Fe2+")), "bare Mg2+/Fe2+ must fail")
    _ok(any("CDXML-BARE-ION" in x for x in check_markup_text("BF4-")), "bare BF4- must fail")
    _ok(any("CDXML-UNBALANCED-BRACE" in x for x in check_markup_text("PO_{4")), "unbalanced brace must fail")

    # 3. Spec-level traversal + row_gaps_bl override + SMILES exclusion
    bad_spec = {
        "row_gap_bl": 2.4,
        "row_gaps_bl": {"0": 0.7, "1": 2.2},
        "rows": [[{"smiles": "O=P(O)(O)O", "caption": "- PO_{4}^3-"}, {"arrow": True, "above": "Fe2+, H₂O"}]],
    }
    f_bad = check_spec_layout_and_markup(bad_spec)
    codes = {x["code"] for x in f_bad}
    _ok("CDXML-ROW-GAPS-OVERRIDE" in codes, f"tight row_gaps_bl missed: {codes}")
    _ok("CDXML-BARE-CARET" in codes, f"bare caret missed: {codes}")
    _ok("CDXML-BARE-ION" in codes, f"bare ion missed: {codes}")
    _ok("CDXML-UNICODE-SUBSUP" in codes, f"unicode sub missed: {codes}")

    good_spec = {
        "spacing": "synthesis", "label_room": True, "row_gap_bl": 2.4,
        "row_gaps_bl": {"0": 2.0},
        "rows": [[{"smiles": "CCO", "caption": "PO_{4}^{3-}"}, {"arrow": True, "above": "Fe^{2+}, H_{2}O"}]],
    }
    _ok(check_spec_layout_and_markup(good_spec) == [], "clean spec must have 0 findings")

    # 4. Synthetic OH <-> HO collision flip with LabelDisplay persistence
    synth_xml = """<?xml version="1.0" encoding="UTF-8"?>
<CDXML><page><fragment id="1">
  <n id="1" p="100 100" Element="6"/>
  <n id="2" p="100 114" Element="8">
    <t p="96.6 117.6" BoundingBox="96.6 110.0 110.3 117.4" LabelJustification="Left" LabelAlignment="Left"><s font="3" size="10" face="96">OH</s></t>
  </n>
  <n id="3" p="118.4 114" Element="8">
    <t p="121.8 117.6" BoundingBox="108.1 110.0 121.8 117.4" LabelJustification="Right" Justification="Right" LabelAlignment="Right"><s font="3" size="10" face="96">OH</s></t>
  </n>
  <n id="4" p="125 100" Element="6"/>
  <b id="10" B="1" E="2" Order="1"/>
  <b id="11" B="4" E="3" Order="1"/>
</fragment></page></CDXML>"""
    with tempfile.TemporaryDirectory() as td:
        src = pathlib.Path(td) / "in.cdxml"
        dst = pathlib.Path(td) / "out.cdxml"
        src.write_text(synth_xml, encoding="utf-8")
        res = flip_colliding_terminal_labels(src, dst)
        _ok(res["before_tt"] == 1, f"expected 1 collision before, got {res}")
        _ok(res["after_tt"] == 0, f"expected 0 collisions after, got {res}")
        _ok(res["flipped"] == 1, f"expected 1 flip, got {res}")
        out_txt = dst.read_text(encoding="utf-8")
        _ok('LabelDisplay="Right"' in out_txt, "must emit explicit LabelDisplay='Right'")
        _ok('LabelJustification="Right"' in out_txt, "must emit LabelJustification='Right'")

        # 5. Anti-stale check
        sp_f = pathlib.Path(td) / "spec.json"
        sp_f.write_text("{}", encoding="utf-8")
        import os
        os.utime(src, (1000, 1000))
        os.utime(sp_f, (1005, 1005))
        _ok(is_stale_artifact(sp_f, src), "newer spec must flag staged CDXML stale")
        os.utime(sp_f, (999, 999))
        _ok(not is_stale_artifact(sp_f, src), "older spec must not flag staged CDXML stale")

    print(f"cdxml_layout_gate SELFTEST PASS: {checks}/{checks} checks")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--check-markup", type=pathlib.Path)
    ap.add_argument("--flip-labels", type=pathlib.Path)
    ap.add_argument("--out", type=pathlib.Path)
    args = ap.parse_args()
    if args.selftest:
        return _selftest()
    if args.check_markup:
        doc = json.loads(args.check_markup.read_text(encoding="utf-8"))
        f = check_spec_layout_and_markup(doc)
        print(json.dumps({"ok": not f, "findings": f}, indent=2, ensure_ascii=False))
        return 0 if not f else 1
    if args.flip_labels and args.out:
        res = flip_colliding_terminal_labels(args.flip_labels, args.out)
        print(json.dumps(res, indent=2, ensure_ascii=False))
        return 0
    ap.print_help()
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
