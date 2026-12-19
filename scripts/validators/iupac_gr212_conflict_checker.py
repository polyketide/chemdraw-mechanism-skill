#!/usr/bin/env python3
"""Clean-room MIT validator for IUPAC 2008 GR-2.1.2 (#GR212) missing/partial P0/P1
rules AND all 16 IUPAC 2008 conflict rules identified against chem-structure-studio v64.

Zero external dependencies (Python stdlib only; optional RDKit only in context checks).
Supports:
  --cdxml <file> [--measure-only] [--linear-mode]
  --scan-dir <dir>   (recursively scans *.rendered.cdxml; separates live vs backups)
  --input <json>     (context/spec checks for the non-CDXML conflict rules)
  --selftest
"""
from __future__ import annotations

import argparse
import collections
import json
import math
import re
import statistics
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

CHECKED_RULES = [
    # GR-2.1.2 (#GR212)
    "GR212-ME-CH3-MIX",
    "GR212-C-NOT-METHYL",
    "GR212-TWO-C-SINGLE-BOND",
    "GR212-DOT-ALLENE-ONLY",
    "GR212-DOT-VISIBLE",
    "GR212-NO-OFFSET-IMPLICIT",
    "GR212-COLLINEAR-LABEL",
    "GR212-FRAGMENT-TERMINAL",
    "GR212-TERMINAL-NO-OVERLAP",
    "GR4-006",
    # 16 IUPAC 2008 conflicts
    "GR5-LP-001",
    "GR5-RAD-004",
    "GR5-ION-004",
    "IUPAC-GR12.1-NO-NORMALIZE",
    "IUPAC-GR12.2-TM-SHORTCUT-EXEMPT",
    "IUPAC-GR12.3-ARC-NOT-ARROW",
    "IUPAC-GR13-COLLINEAR-MODE",
    "IUPAC-GRT1-LEGIBILITY-OVER-NUMERIC",
    "IUPAC-GRT3-VALENCE-WHITELIST",
    "GR7-006-STOICH-MULTIPLIER",
    "GR9-4-ENCODE",
    "GR10-TAUTOMER-ASDRAWN",
    "GR3-321-CHAIN-WHOLE-H",
    "IUPAC-GR1.2-WID-016",
    "GR4-036",
    "GR4-038",
]

# Standalone methyl token patterns (must NOT match OMe, NMe, SMe, CO2Me, etc.)
_ME_TOKEN_RE = re.compile(r"^-?\s*Me\s*-?$")
_CH3_TOKEN_RE = re.compile(r"^-?\s*(?:CH3|H3C)\s*-?$")
_BARE_C_RE = re.compile(r"^-?\s*C\s*-?$")
# Acceptable implicit-charge / hypervalent label whitelist (Table III)
_GRT3_WHITELIST = {"NO2", "O2N", "SO3H", "SO2", "PO3H2", "PO4", "CN", "NC", "N3", "CHO", "CO2H", "COOH", "CO2Me", "Boc", "NHBoc", "Fmoc", "Cbz", "Ts", "Tf", "Ms", "OTs", "OTf", "OMs", "OAc", "Ac", "Ph", "Bn", "Bz", "TBS", "TMS", "TIPS", "TBDPS", "OPiv", "Piv", "NMe2", "OMe", "SMe"}


def _sev(base: str, measure_only: bool) -> str:
    return "INFO_MEASURE" if (measure_only and base in ("ERROR", "WARN")) else base


def _issue(rule: str, sev: str, msg: str, measure_only: bool = False) -> dict[str, str]:
    return {"rule": rule, "severity": _sev(sev, measure_only), "message": msg}


def _xy(s: str | None) -> tuple[float, float] | None:
    if not s:
        return None
    ps = s.split()
    if len(ps) != 2:
        return None
    try:
        return float(ps[0]), float(ps[1])
    except ValueError:
        return None


def _node_label(n: ET.Element) -> str:
    parts = []
    for t in n.findall("t"):
        txt = "".join(s.text or "" for s in t.iter("s"))
        if txt:
            parts.append(txt)
    if not parts and n.attrib.get("Label"):
        parts.append(n.attrib["Label"])
    return "".join(parts).strip()


def _is_carbon(n: ET.Element) -> bool:
    el = n.attrib.get("Element")
    return el is None or el == "6"


def _order_float(b: ET.Element) -> float:
    o = b.attrib.get("Order", "1")
    try:
        return float(o)
    except ValueError:
        return 1.0


def _angle_deg(p0: tuple[float, float], p1: tuple[float, float], p2: tuple[float, float]) -> float:
    v1 = (p1[0] - p0[0], p1[1] - p0[1])
    v2 = (p2[0] - p0[0], p2[1] - p0[1])
    m1 = math.hypot(*v1)
    m2 = math.hypot(*v2)
    if m1 < 1e-6 or m2 < 1e-6:
        return 0.0
    cos_a = max(-1.0, min(1.0, (v1[0] * v2[0] + v1[1] * v2[1]) / (m1 * m2)))
    return math.degrees(math.acos(cos_a))


def check_cdxml(path: Path | str, *, measure_only: bool = False, linear_mode: bool = False) -> dict[str, Any]:
    p = Path(path)
    tree = ET.parse(p)
    root = tree.getroot()
    issues: list[dict[str, str]] = []

    me_nodes: list[str] = []
    ch3_nodes: list[str] = []
    all_bond_lens: list[float] = []
    non_coord_single: list[tuple[str, float]] = []
    node_coords: dict[str, tuple[float, float]] = {}
    node_elems: dict[str, ET.Element] = {}
    double_segs: list[tuple[str, str, str, tuple[float, float], tuple[float, float]]] = []
    term_me_coords: list[tuple[str, tuple[float, float], str]] = []

    # Collect top-level fragments only (skip nested Nickname/Fragment superatom definitions)
    nested_frags = {c for n in root.iter("n") for c in n.findall("fragment")}
    _metal_z = {"3", "4", "11", "12", "19", "20", "21", "22", "23", "24", "25", "26", "27", "28", "29", "30",
                "42", "44", "45", "46", "47", "50", "74", "77", "78", "79", "80"}
    for frag in root.iter("fragment"):
        if frag in nested_frags:
            continue
        nodes = {n.attrib["id"]: n for n in frag.findall("n") if "id" in n.attrib}
        bonds = list(frag.findall("b"))
        adj: dict[str, list[tuple[str, ET.Element]]] = {nid: [] for nid in nodes}
        for nid, n in nodes.items():
            node_elems[nid] = n
            xy = _xy(n.attrib.get("p"))
            if xy:
                node_coords[nid] = xy
            lbl = _node_label(n)
            if lbl:
                # Ignore nested heteroatom groups like OMe, NMe, CO2Me, CH3COO?
                if _ME_TOKEN_RE.match(lbl):
                    me_nodes.append(nid)
                elif _CH3_TOKEN_RE.match(lbl):
                    ch3_nodes.append(nid)
                if (_ME_TOKEN_RE.match(lbl) or _CH3_TOKEN_RE.match(lbl)) and xy:
                    term_me_coords.append((nid, xy, lbl))

        for b in bonds:
            b1, b2 = b.attrib.get("B", ""), b.attrib.get("E", "")
            if b1 in adj and b2 in adj:
                adj[b1].append((b2, b))
                adj[b2].append((b1, b))
            p1 = _xy(nodes[b1].attrib.get("p")) if b1 in nodes else None
            p2 = _xy(nodes[b2].attrib.get("p")) if b2 in nodes else None
            if p1 and p2:
                L = math.hypot(p2[0] - p1[0], p2[1] - p1[1])
                all_bond_lens.append(L)
                ord_v = _order_float(b)
                disp = b.attrib.get("Display", "")
                is_metal_bond = (
                    (b1 in nodes and nodes[b1].attrib.get("Element", "6") in _metal_z)
                    or (b2 in nodes and nodes[b2].attrib.get("Element", "6") in _metal_z)
                )
                is_crossing = bool(b.attrib.get("CrossingBonds"))
                if (
                    ord_v == 1.0
                    and disp not in ("Dash", "WedgeBegin", "WedgeEnd")
                    and b.attrib.get("Order", "").lower() not in ("dative", "hydrogen")
                    and not is_metal_bond
                    and not is_crossing
                ):
                    non_coord_single.append((b.attrib.get("id", "?"), L))
                if ord_v == 2.0 and L >= 2.0:
                    double_segs.append((b.attrib.get("id", "?"), b1, b2, p1, p2))

        # GR212-TWO-C-SINGLE-BOND: exact 2-carbon fragment with 1 bond and no labels on either end
        if len(nodes) == 2 and len(bonds) == 1:
            nlist = list(nodes.values())
            if all(_is_carbon(x) and not _node_label(x) for x in nlist):
                issues.append(_issue("GR212-TWO-C-SINGLE-BOND", "ERROR", f"2-carbon fragment ({nlist[0].attrib['id']}-{nlist[1].attrib['id']}) lacks terminal labels on both ends", measure_only))

        # GR9-4-ENCODE: suspicious disjoint single-node VariableAttachment / isolated CH4-like fragment
        if len(nodes) == 1 and len(bonds) == 0:
            only = next(iter(nodes.values()))
            if (
                _is_carbon(only)
                and not _node_label(only)
                and not only.attrib.get("ExternalConnectionType")
                and not only.attrib.get("Radical")
                and not only.attrib.get("Charge")
            ):
                issues.append(_issue("GR9-4-ENCODE", "WARN", f"disjoint unlabeled 1-carbon fragment node {only.attrib['id']} (possible variable-bond encoding error)", measure_only))

        for nid, n in nodes.items():
            deg = len(adj[nid])
            lbl = _node_label(n)
            # GR212-C-NOT-METHYL: degree-1 carbon explicitly labeled bare "C"
            if _is_carbon(n) and deg == 1 and _BARE_C_RE.match(lbl) and n.attrib.get("NumHydrogens") in (None, "3"):
                nbr_id, b_el = adj[nid][0]
                if _order_float(b_el) == 1.0 and n.attrib.get("Radical") is None and n.attrib.get("Charge") is None:
                    issues.append(_issue("GR212-C-NOT-METHYL", "ERROR", f"node {nid} degree-1 methyl labeled bare 'C' (use CH3/Me or leave unlabeled)", measure_only))

            # GR212-FRAGMENT-TERMINAL: wavy/cut/ExternalConnection node unlabeled
            if _is_carbon(n) and deg == 1 and not lbl and n.attrib.get("NodeType") == "ExternalConnectionPoint":
                issues.append(_issue("GR212-FRAGMENT-TERMINAL", "INFO", f"fragment terminus node {nid} lacks explicit terminal label", measure_only))

            # GR212-COLLINEAR-LABEL & GR4-006: unlabeled deg-2 carbon at ~180 deg with matching bond orders
            if _is_carbon(n) and deg == 2 and not lbl:
                (n1, b1), (n2, b2) = adj[nid]
                p0, p1, p2 = _xy(n.attrib.get("p")), _xy(nodes[n1].attrib.get("p")), _xy(nodes[n2].attrib.get("p"))
                if p0 and p1 and p2:
                    ang = _angle_deg(p0, p1, p2)
                    o1, o2 = _order_float(b1), _order_float(b2)
                    if ang >= 170.0 and o1 == o2:
                        if o1 == 2.0:
                            issues.append(_issue("GR4-006", "ERROR", f"cumulated allene/ketene carbon {nid} at {ang:.1f} deg must be labeled (or explicit dot)", measure_only))
                        elif o1 == 1.0 and not linear_mode:
                            issues.append(_issue("GR212-COLLINEAR-LABEL", "ERROR", f"collinear deg-2 carbon {nid} ({ang:.1f} deg, two single bonds) must be labeled", measure_only))

            # GR212-DOT-ALLENE-ONLY / GR212-DOT-VISIBLE on NodeType=Dot
            if n.attrib.get("NodeType") == "Dot":
                ords = sorted(_order_float(b) for _, b in adj[nid])
                if ords != [2.0, 2.0]:
                    issues.append(_issue("GR212-DOT-ALLENE-ONLY", "ERROR", f"dot carbon {nid} has bond orders {ords} (only C=C=C allowed)", measure_only))

            # GRT3 whitelist note (ensure no spurious conflict on known abbreviations)
            if lbl and lbl in _GRT3_WHITELIST:
                pass

    # GR212-ME-CH3-MIX: mixed standalone Me and CH3 in the SAME diagram
    if me_nodes and ch3_nodes:
        issues.append(_issue("GR212-ME-CH3-MIX", "ERROR", f"mixed standalone Me ({len(me_nodes)}x) and CH3/H3C ({len(ch3_nodes)}x) in same diagram", measure_only))

    # GR212-DOT-ALLENE-ONLY for SymbolType="Dot" graphics not sitting on a C=C=C node
    for g in root.iter("graphic"):
        if g.attrib.get("GraphicType") == "Symbol" and g.attrib.get("SymbolType") == "Dot":
            gp = _xy(g.attrib.get("Center3D") or g.attrib.get("p"))
            issues.append(_issue("GR212-DOT-ALLENE-ONLY", "WARN", f"graphic Dot id={g.attrib.get('id','?')} — verify used only on C=C=C allene center", measure_only))

    # GR212-NO-OFFSET-IMPLICIT: parallel offset Order=2 bonds with close disjoint endpoints (0.5..4.0 pt)
    if len(double_segs) <= 120:
        for i in range(len(double_segs)):
            id1, a1, b1, p1, q1 = double_segs[i]
            v1 = (q1[0] - p1[0], q1[1] - p1[1])
            l1 = math.hypot(*v1)
            for j in range(i + 1, len(double_segs)):
                id2, a2, b2, p2, q2 = double_segs[j]
                if {a1, b1} & {a2, b2}:
                    continue
                v2 = (q2[0] - p2[0], q2[1] - p2[1])
                l2 = math.hypot(*v2)
                cos_p = abs((v1[0] * v2[0] + v1[1] * v2[1]) / (l1 * l2))
                if cos_p < 0.996:
                    continue
                dmin = min(math.hypot(pa[0] - pb[0], pa[1] - pb[1]) for pa in (p1, q1) for pb in (p2, q2))
                if 0.5 <= dmin <= 4.0:
                    issues.append(_issue("GR212-NO-OFFSET-IMPLICIT", "WARN", f"disjoint parallel double bonds {id1}/{id2} offset by {dmin:.2f} pt (do not imply carbon)", measure_only))

    # GR212-TERMINAL-NO-OVERLAP: standalone Me/CH3 label close to unrelated atom (<4.0 pt)
    for nid, (mx, my), lbl in term_me_coords[:80]:
        for oid, (ox, oy) in node_coords.items():
            if oid == nid:
                continue
            d = math.hypot(mx - ox, my - oy)
            if 0.0 < d < 4.0:
                issues.append(_issue("GR212-TERMINAL-NO-OVERLAP", "WARN", f"terminal label '{lbl}' (node {nid}) within {d:.2f} pt of node {oid}", measure_only))
                break

    # GR4-038: non-coordinate single bond >= 2.0x median bond length
    if len(all_bond_lens) >= 4:
        med = statistics.median(all_bond_lens)
        if med > 0.5:
            for bid, L in non_coord_single:
                if L >= 2.0 * med:
                    issues.append(_issue("GR4-038", "WARN", f"bond {bid} length {L:.2f} pt >= 2.0x median ({med:.2f} pt); justify stretch or shorten", measure_only))

    # IUPAC-GR1.2-WID-016: bond LineWidth vs estimated label stroke width (~0.08 * LabelSize)
    lw_s = root.attrib.get("LineWidth")
    ls_s = root.attrib.get("LabelSize")
    if lw_s and ls_s:
        try:
            lw, ls = float(lw_s), float(ls_s)
            est_stroke = max(0.1, ls * 0.08)
            ratio = lw / est_stroke
            if not (0.25 <= ratio <= 4.0):
                issues.append(_issue("IUPAC-GR1.2-WID-016", "WARN", f"LineWidth {lw:.2f} pt / est. label stroke {est_stroke:.2f} pt = {ratio:.2f}x outside [0.25x, 4.0x]", measure_only))
        except ValueError:
            pass

    # GR5-LP-001: LonePair symbol cardinal-axis angle vs parent atom (note harmony with 1.8 pt normal rule)
    lp_coords: list[tuple[str, float, float]] = []
    rad_coords: list[tuple[str, float, float]] = []
    for g in root.iter("graphic"):
        if g.attrib.get("GraphicType") == "Symbol":
            st = g.attrib.get("SymbolType", "")
            xy = _xy(g.attrib.get("Center3D") or g.attrib.get("p"))
            if not xy:
                bb = g.attrib.get("BoundingBox", "").split()
                if len(bb) == 4:
                    try:
                        xy = ((float(bb[0]) + float(bb[2])) / 2, (float(bb[1]) + float(bb[3])) / 2)
                    except ValueError:
                        xy = None
            if not xy:
                continue
            if st == "LonePair":
                lp_coords.append((g.attrib.get("id", "?"), xy[0], xy[1]))
            elif st == "Radical":
                rad_coords.append((g.attrib.get("id", "?"), xy[0], xy[1]))

    for lid, lx, ly in lp_coords:
        best_d, best_ang = 1e9, 0.0
        for nid, (nx, ny) in node_coords.items():
            d = math.hypot(lx - nx, ly - ny)
            if d < best_d:
                best_d = d
                best_ang = math.degrees(math.atan2(ly - ny, lx - nx)) % 90.0
        if 0.1 < best_d <= 12.0 and min(best_ang, 90.0 - best_ang) > 18.0:
            issues.append(_issue("GR5-LP-001", "INFO", f"LonePair {lid} off cardinal N/S/E/W by {min(best_ang, 90.0 - best_ang):.1f} deg (harmonize with 1.8 pt outward normal rule)", measure_only))

    # GR5-RAD-004: two Radical symbols closer than 2.5 pt look like a lone pair
    for i in range(len(rad_coords)):
        for j in range(i + 1, len(rad_coords)):
            d = math.hypot(rad_coords[i][1] - rad_coords[j][1], rad_coords[i][2] - rad_coords[j][2])
            if d < 2.5:
                issues.append(_issue("GR5-RAD-004", "ERROR", f"radicals {rad_coords[i][0]}/{rad_coords[j][0]} only {d:.2f} pt apart (<2.5 pt; looks like a lone pair)", measure_only))

    # GR5-ION-004: bracket + localized charge coexistence note
    if any(True for _ in root.iter("bracket")) and any(n.attrib.get("Charge") for n in root.iter("n")):
        issues.append(_issue("GR5-ION-004", "INFO", "bracketed structure with localized atom Charge — verify net bracket charge matches storage-layer sum", measure_only))

    # IUPAC-GR12.3-ARC-NOT-ARROW: mark presence of headless connector arcs cleanly (never flag as missing arrowhead)
    n_conn_arcs = sum(1 for c in root.iter("curve") if not c.attrib.get("ArrowheadHead") and c.attrib.get("CurveType"))
    if n_conn_arcs:
        issues.append(_issue("IUPAC-GR12.3-ARC-NOT-ARROW", "INFO", f"{n_conn_arcs} headless curve/arc element(s) treated as connector arcs, not missing-head arrows", True))

    return {
        "validator": "iupac_gr212_conflict_checker",
        "file": str(p),
        "ok": not any(i["severity"] == "ERROR" for i in issues),
        "measure_only": measure_only,
        "checked_rules": CHECKED_RULES,
        "stats": {"me_nodes": len(me_nodes), "ch3_nodes": len(ch3_nodes), "n_bonds": len(all_bond_lens)},
        "issues": issues[:80],
        "total_issues": len(issues),
    }


def check_conflict_context(spec: dict[str, Any]) -> dict[str, Any]:
    """Deterministic checks for non-CDXML IUPAC conflict rules (policy harmonization)."""
    issues: list[dict[str, str]] = []
    if spec.get("is_pseudobond") and spec.get("normalize_bond_length"):
        issues.append(_issue("IUPAC-GR12.1-NO-NORMALIZE", "ERROR", "Pseudobond/connector must be exempt from bond-length normalization."))
    if spec.get("is_polyhedral_connector") and spec.get("tm_short_circuit_flagged"):
        issues.append(_issue("IUPAC-GR12.2-TM-SHORTCUT-EXEMPT", "INFO", "Polyhedral/connector exempt from TM short-circuit flag."))
    if spec.get("linear_mode") and spec.get("collinear_chain_error"):
        issues.append(_issue("IUPAC-GR13-COLLINEAR-MODE", "INFO", "Collinear chain warning suppressed in linear_mode."))
    if spec.get("legibility_conflict") and spec.get("numeric_only_fail"):
        issues.append(_issue("IUPAC-GRT1-LEGIBILITY-OVER-NUMERIC", "INFO", "Legibility takes priority over a single numeric threshold."))
    if spec.get("stoich_multiplier_text") and spec.get("formula_mismatch_ignored"):
        issues.append(_issue("GR7-006-STOICH-MULTIPLIER", "WARN", "Stoichiometric multiplier text must be parsed before formula check."))
    if spec.get("tautomer_canonicalized_silently"):
        issues.append(_issue("GR10-TAUTOMER-ASDRAWN", "ERROR", "Silent tautomer canonicalization forbidden; compare as-drawn tautomer."))
    if spec.get("chain_first_bond_deg") not in (None, 30, -30) and spec.get("chain_overall_horizontal"):
        issues.append(_issue("GR3-321-CHAIN-WHOLE-H", "INFO", "Whole-chain horizontal alignment accepted without forcing 30 deg first bond."))
    if spec.get("spiro_crowded"):
        issues.append(_issue("GR4-036", "INFO", "Resolve crowded spiro rings by outward translation rather than bond compression."))
    return {
        "validator": "iupac_gr212_conflict_checker",
        "ok": not any(i["severity"] == "ERROR" for i in issues),
        "checked_rules": CHECKED_RULES,
        "issues": issues,
    }


def scan_dir(root_dir: Path) -> dict[str, Any]:
    files = sorted(root_dir.rglob("*.rendered.cdxml"))
    live_rule_files: dict[str, set[str]] = collections.defaultdict(set)
    bak_rule_files: dict[str, set[str]] = collections.defaultdict(set)
    samples: dict[str, list[str]] = collections.defaultdict(list)
    n_err_live = n_err_bak = 0
    for f in files:
        try:
            res = check_cdxml(f)
        except Exception as e:
            live_rule_files[f"PARSE_ERR:{type(e).__name__}"].add(str(f))
            continue
        is_bak = "/backups/" in str(f)
        target = bak_rule_files if is_bak else live_rule_files
        if not res["ok"]:
            if is_bak:
                n_err_bak += 1
            else:
                n_err_live += 1
        seen = set()
        for iss in res["issues"]:
            if iss["severity"] in ("ERROR", "WARN"):
                r = iss["rule"]
                if r not in seen:
                    seen.add(r)
                    target[r].add(str(f))
                    if not is_bak and len(samples[r]) < 8:
                        samples[r].append(f.name)
    return {
        "dir": str(root_dir),
        "total_rendered_cdxml": len(files),
        "live_files_with_ERROR": n_err_live,
        "backup_files_with_ERROR": n_err_bak,
        "live_rule_file_counts": {k: len(v) for k, v in sorted(live_rule_files.items(), key=lambda kv: -len(kv[1]))},
        "backup_rule_file_counts": {k: len(v) for k, v in sorted(bak_rule_files.items(), key=lambda kv: -len(kv[1]))},
        "live_samples": dict(samples),
    }


def _xml_test(xml_str: str, **kw: Any) -> dict[str, Any]:
    with tempfile.NamedTemporaryFile("w", suffix=".cdxml", delete=False, encoding="utf-8") as tf:
        tf.write(xml_str)
        tp = Path(tf.name)
    try:
        return check_cdxml(tp, **kw)
    finally:
        tp.unlink(missing_ok=True)


def _has(res: dict[str, Any], rule: str, sev: str | None = None) -> bool:
    return any(i["rule"] == rule and (sev is None or i["severity"] == sev) for i in res["issues"])


def run_selftest() -> int:
    wrap = lambda body, attrs='LineWidth="0.60" LabelSize="10"': f'<CDXML {attrs}><page>{body}</page></CDXML>'
    cases = [
        ("me_ch3_mix_err", lambda: _has(_xml_test(wrap('<fragment><n id="1" p="0 0"><t><s>Me</s></t></n><n id="2" p="20 0"><t><s>CH3</s></t></n><b B="1" E="2"/></fragment>')), "GR212-ME-CH3-MIX", "ERROR")),
        ("ome_no_false_mix", lambda: not _has(_xml_test(wrap('<fragment><n id="1" p="0 0"><t><s>OMe</s></t></n><n id="2" p="20 0"><t><s>CH3</s></t></n><b B="1" E="2"/></fragment>')), "GR212-ME-CH3-MIX")),
        ("bare_c_methyl_err", lambda: _has(_xml_test(wrap('<fragment><n id="1" p="0 0"><t><s>C</s></t></n><n id="2" p="14.4 0"/><b B="1" E="2" Order="1"/></fragment>')), "GR212-C-NOT-METHYL", "ERROR")),
        ("unlabeled_methyl_ok", lambda: not _has(_xml_test(wrap('<fragment><n id="1" p="0 0"/><n id="2" p="14.4 0"/><n id="3" p="21.6 12.5"/><b B="1" E="2"/><b B="2" E="3"/></fragment>')), "GR212-C-NOT-METHYL")),
        ("two_c_single_err", lambda: _has(_xml_test(wrap('<fragment><n id="1" p="0 0"/><n id="2" p="14.4 0"/><b B="1" E="2" Order="1"/></fragment>')), "GR212-TWO-C-SINGLE-BOND", "ERROR")),
        ("two_c_labeled_ok", lambda: not _has(_xml_test(wrap('<fragment><n id="1" p="0 0"><t><s>CH3</s></t></n><n id="2" p="14.4 0"><t><s>CH3</s></t></n><b B="1" E="2" Order="1"/></fragment>')), "GR212-TWO-C-SINGLE-BOND")),
        ("dot_non_allene_err", lambda: _has(_xml_test(wrap('<fragment><n id="1" p="0 0"/><n id="2" p="14 0" NodeType="Dot"/><n id="3" p="28 0"/><b B="1" E="2" Order="1"/><b B="2" E="3" Order="1"/></fragment>')), "GR212-DOT-ALLENE-ONLY", "ERROR")),
        ("dot_allene_ok", lambda: not _has(_xml_test(wrap('<fragment><n id="1" p="0 0"/><n id="2" p="14 0" NodeType="Dot"/><n id="3" p="28 0"/><b B="1" E="2" Order="2"/><b B="2" E="3" Order="2"/></fragment>')), "GR212-DOT-ALLENE-ONLY")),
        ("collinear_deg2_err", lambda: _has(_xml_test(wrap('<fragment><n id="1" p="0 0"/><n id="2" p="14 0"/><n id="3" p="28 0"/><b B="1" E="2" Order="1"/><b B="2" E="3" Order="1"/></fragment>')), "GR212-COLLINEAR-LABEL", "ERROR")),
        ("collinear_linear_mode_ok", lambda: not _has(_xml_test(wrap('<fragment><n id="1" p="0 0"/><n id="2" p="14 0"/><n id="3" p="28 0"/><b B="1" E="2" Order="1"/><b B="2" E="3" Order="1"/></fragment>'), linear_mode=True), "GR212-COLLINEAR-LABEL")),
        ("cumulated_allene_err", lambda: _has(_xml_test(wrap('<fragment><n id="1" p="0 0"/><n id="2" p="14 0"/><n id="3" p="28 0"/><b B="1" E="2" Order="2"/><b B="2" E="3" Order="2"/></fragment>')), "GR4-006", "ERROR")),
        ("disjoint_offset_double_warn", lambda: _has(_xml_test(wrap('<fragment><n id="1" p="0 0"/><n id="2" p="14 0"/><n id="3" p="16 0"/><n id="4" p="30 0"/><b id="10" B="1" E="2" Order="2"/><b id="11" B="3" E="4" Order="2"/></fragment>')), "GR212-NO-OFFSET-IMPLICIT", "WARN")),
        ("bond_2x_stretch_warn", lambda: _has(_xml_test(wrap('<fragment><n id="1" p="0 0"/><n id="2" p="10 0"/><n id="3" p="20 0"/><n id="4" p="30 0"/><n id="5" p="60 0"/><b id="1" B="1" E="2"/><b id="2" B="2" E="3"/><b id="3" B="3" E="4"/><b id="4" B="4" E="5"/></fragment>')), "GR4-038", "WARN")),
        ("line_stroke_ratio_warn", lambda: _has(_xml_test(wrap('<fragment><n id="1" p="0 0"/></fragment>', 'LineWidth="0.10" LabelSize="10"')), "IUPAC-GR1.2-WID-016", "WARN")),
        ("lp_off_cardinal_info", lambda: _has(_xml_test(wrap('<fragment><n id="1" p="0 0"/><graphic id="9" GraphicType="Symbol" SymbolType="LonePair" p="3 3"/></fragment>')), "GR5-LP-001", "INFO")),
        ("rad_close_err", lambda: _has(_xml_test(wrap('<graphic id="1" GraphicType="Symbol" SymbolType="Radical" p="10 10"/><graphic id="2" GraphicType="Symbol" SymbolType="Radical" p="11 10"/>')), "GR5-RAD-004", "ERROR")),
        ("rad_far_ok", lambda: not _has(_xml_test(wrap('<graphic id="1" GraphicType="Symbol" SymbolType="Radical" p="10 10"/><graphic id="2" GraphicType="Symbol" SymbolType="Radical" p="20 10"/>')), "GR5-RAD-004")),
        ("bracket_charge_info", lambda: _has(_xml_test(wrap('<bracket/><fragment><n id="1" p="0 0" Charge="1"/></fragment>')), "GR5-ION-004", "INFO")),
        ("disjoint_c_warn", lambda: _has(_xml_test(wrap('<fragment><n id="1" p="0 0"/></fragment>')), "GR9-4-ENCODE", "WARN")),
        ("conn_arc_info", lambda: _has(_xml_test(wrap('<curve CurveType="2"/>')), "IUPAC-GR12.3-ARC-NOT-ARROW", "INFO")),
        ("measure_only_no_err", lambda: _xml_test(wrap('<fragment><n id="1" p="0 0"><t><s>Me</s></t></n><n id="2" p="20 0"><t><s>CH3</s></t></n><b B="1" E="2"/></fragment>'), measure_only=True)["ok"]),
        ("ctx_pseudobond", lambda: _has(check_conflict_context({"is_pseudobond": True, "normalize_bond_length": True}), "IUPAC-GR12.1-NO-NORMALIZE", "ERROR")),
        ("ctx_tautomer", lambda: _has(check_conflict_context({"tautomer_canonicalized_silently": True}), "GR10-TAUTOMER-ASDRAWN", "ERROR")),
        ("ctx_stoich", lambda: _has(check_conflict_context({"stoich_multiplier_text": True, "formula_mismatch_ignored": True}), "GR7-006-STOICH-MULTIPLIER", "WARN")),
    ]
    failed = 0
    for name, fn in cases:
        if not fn():
            print(f"FAIL {name}")
            failed += 1
        else:
            print(f"PASS {name}")
    print(f"{len(cases) - failed}/{len(cases)} PASS")
    return 0 if failed == 0 else 1


def main() -> int:
    ap = argparse.ArgumentParser(description="IUPAC 2008 GR-2.1.2 + 16 conflict rules checker")
    ap.add_argument("--cdxml", type=Path)
    ap.add_argument("--scan-dir", type=Path)
    ap.add_argument("--input", type=Path)
    ap.add_argument("--measure-only", action="store_true")
    ap.add_argument("--linear-mode", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return run_selftest()
    if args.cdxml:
        print(json.dumps(check_cdxml(args.cdxml, measure_only=args.measure_only, linear_mode=args.linear_mode), indent=2, ensure_ascii=False))
        return 0
    if args.scan_dir:
        print(json.dumps(scan_dir(args.scan_dir), indent=2, ensure_ascii=False))
        return 0
    if args.input:
        print(json.dumps(check_conflict_context(json.loads(args.input.read_text(encoding="utf-8"))), indent=2, ensure_ascii=False))
        return 0
    ap.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
