#!/usr/bin/env python3
"""cdxml_common.py - shared read-only CDXML parser & geometry utilities.

Stdlib-only, clean-room MIT implementation for ChemDraw validators.
Run `python cdxml_common.py --selftest` to execute built-in checks.
"""
from __future__ import annotations

import copy
import math
import re
import statistics
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Optional, Union

__all__ = [
    "is_backup_path", "iter_cdxml_files", "parse_cdxml", "parse_point",
    "parse_bbox", "get_header_params", "get_node_label", "extract_fragments",
    "extract_graphics", "extract_arrows", "extract_texts", "point_to_seg_dist",
    "segments_intersect", "bbox_overlaps", "page_bounds", "strip_residue_nodes",
]

MODULE = "CDXML_COMMON"
PathLike = Union[Path, str]

# ---------------------------------------------------------------- files
_BACKUP_DIRS = {"backup", "backups", ".backup", "bak", ".bak"}


def is_backup_path(path: PathLike) -> bool:
    """True if the file name or any parent directory looks like a backup."""
    p = Path(path)
    name = p.name.lower()
    if (name.endswith(".bak") or name.endswith(".backup") or name.endswith(".old")
            or ".bak." in name or ".backup." in name or ".old." in name
            or name.startswith("orig_") or "_tmp" in name or "backup" in name):
        return True
    for part in p.parts[:-1]:
        pl = part.lower()
        if (pl in _BACKUP_DIRS or pl.endswith(".bak") or pl.endswith(".backup")
                or pl.endswith(".old") or pl.startswith("orig_") or pl.endswith("_tmp")):
            return True
    return False


def iter_cdxml_files(root: PathLike, pattern: str = "*.rendered.cdxml",
                     include_backups: bool = False) -> list[Path]:
    """Sorted, deterministic recursive file list; backups skipped by default."""
    r = Path(root)
    if r.is_file():
        cands = [r]
    elif r.is_dir():
        cands = [p for p in r.rglob(pattern) if p.is_file()]
    else:
        return []
    if not include_backups:
        cands = [p for p in cands
                 if not is_backup_path(p.relative_to(r) if r.is_dir() else p)]
    return sorted(cands, key=lambda p: p.as_posix())


# ---------------------------------------------------------------- parsing
_DOCTYPE_RE = re.compile(r"<!DOCTYPE[^>\[]*(\[[^\]]*\])?\s*>", re.S)
_ENTITY_RE = re.compile(r"<!ENTITY", re.I)


def _strip_ns(root: ET.Element) -> ET.Element:
    for el in root.iter():
        if not isinstance(el.tag, str):
            continue  # comments / processing instructions
        if "}" in el.tag:
            el.tag = el.tag.split("}", 1)[1]
        for k in list(el.attrib):
            if "}" in k:
                el.attrib[k.split("}", 1)[1]] = el.attrib.pop(k)
    return root


def parse_cdxml(path_or_xml: Union[PathLike, bytes]) -> ET.Element:
    """Parse a file path, XML string or bytes. Strips namespaces and DOCTYPE.

    Raises ValueError on malformed input or entity declarations (XXE guard).
    """
    data: Optional[str] = None
    if isinstance(path_or_xml, bytes):
        data = path_or_xml.decode("utf-8", errors="replace")
    elif isinstance(path_or_xml, Path):
        data = path_or_xml.read_bytes().decode("utf-8", errors="replace")
    elif isinstance(path_or_xml, str):
        s = path_or_xml.lstrip("\ufeff \t\r\n")
        if s.startswith("<"):
            data = s
        else:
            data = Path(path_or_xml).read_bytes().decode("utf-8", errors="replace")
    else:
        raise TypeError("parse_cdxml expects path, str or bytes")
    data = data.lstrip("\ufeff")
    if _ENTITY_RE.search(data):
        raise ValueError("CDXML with ENTITY declarations rejected")
    data = _DOCTYPE_RE.sub("", data)
    # drop XML declaration (encoding attr conflicts with str input)
    data = re.sub(r"^\s*<\?xml[^>]*\?>", "", data)
    try:
        root = ET.fromstring(data)
    except ET.ParseError as exc:
        raise ValueError(f"malformed CDXML: {exc}") from exc
    return _strip_ns(root)


def _floats(s: Optional[str]) -> list[float]:
    if not s:
        return []
    out = []
    for tok in s.replace(",", " ").split():
        try:
            out.append(float(tok))
        except ValueError:
            return []
    return out


def parse_point(s: Optional[str]) -> Optional[tuple[float, float]]:
    v = _floats(s)
    return (v[0], v[1]) if len(v) >= 2 else None


def parse_bbox(s: Optional[str]) -> Optional[tuple[float, float, float, float]]:
    v = _floats(s)
    if len(v) < 4:
        return None
    x1, y1, x2, y2 = v[:4]
    return (min(x1, x2), min(y1, y2), max(x1, x2), max(y1, y2))


def _fnum(s: Optional[str]) -> Optional[float]:
    if s is None:
        return None
    try:
        return float(s.strip())
    except ValueError:
        return None


def _inum(s: Optional[str]) -> Optional[int]:
    f = _fnum(s)
    return int(f) if f is not None else None


def get_header_params(root: ET.Element) -> dict:
    keys = ("BondLength", "BondSpacing", "LineWidth", "HashSpacing", "MarginWidth")
    return {k: _fnum(root.get(k)) for k in keys}


def get_node_label(n: ET.Element) -> str:
    """Join text of the node's direct <t> children (via <s> runs)."""
    parts = []
    for t in n.findall("t"):
        runs = t.findall("s")
        if runs:
            parts.append("".join((s.text or "") for s in runs))
        else:
            parts.append("".join(t.itertext()))
    return re.sub(r"\s+", " ", "".join(parts)).strip()


def _objtags(el: ET.Element) -> dict:
    out = {}
    for ot in el.findall("objecttag"):
        nm = ot.get("Name") or ot.get("name")
        if nm is not None:
            out[nm] = ot.get("Value", ot.get("value"))
    return out


_ELEM = {1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 11: "Na", 12: "Mg",
         14: "Si", 15: "P", 16: "S", 17: "Cl", 19: "K", 35: "Br", 53: "I",
         3: "Li", 29: "Cu", 30: "Zn", 46: "Pd", 26: "Fe"}


def _node_dict(n: ET.Element) -> dict:
    z = _inum(n.get("Element"))
    nt = n.get("NodeType")
    return {
        "id": n.get("id"),
        "p": parse_point(n.get("p")),
        "elem": _ELEM.get(z, str(z)) if z is not None else ("C" if nt in (None, "Element") else None),
        "label": get_node_label(n),
        "node_type": nt or "Element",
        "charge": _inum(n.get("Charge")) or 0,
        "nh": _inum(n.get("NumHydrogens")),
        "is_ext_cp": nt == "ExternalConnectionPoint",
        "objtags": _objtags(n),
    }


def extract_fragments(root: ET.Element) -> list[dict]:
    """Return top-level fragments (nested fragments in nicknames are folded
    into their parent's node table only if they are direct children)."""
    frags = []
    for fr in root.iter("fragment"):
        nodes = {}
        for n in fr.findall("n"):
            d = _node_dict(n)
            if d["id"] is not None:
                nodes[d["id"]] = d
        bonds = []
        lengths = []
        for b in fr.findall("b"):
            bi, ei = b.get("B"), b.get("E")
            pb = nodes.get(bi, {}).get("p")
            pe = nodes.get(ei, {}).get("p")
            ln = math.hypot(pe[0] - pb[0], pe[1] - pb[1]) if pb and pe else None
            if ln is not None:
                lengths.append(ln)
            order = b.get("Order", "1")
            bonds.append({
                "id": b.get("id"), "b": bi, "e": ei,
                "order": _fnum(order) if _fnum(order) is not None else order,
                "display": b.get("Display"),
                "crossing_bonds": (b.get("CrossingBonds") or "").split(),
                "objtags": _objtags(b), "length_pt": ln,
            })
        frags.append({
            "id": fr.get("id"), "nodes": nodes, "bonds": bonds,
            "median_bond_length_pt": statistics.median(lengths) if lengths else None,
        })
    return frags


def extract_graphics(root: ET.Element) -> list[dict]:
    out = []
    for g in root.iter("graphic"):
        bb = _floats(g.get("BoundingBox"))
        p1 = (bb[0], bb[1]) if len(bb) >= 4 else None
        p2 = (bb[2], bb[3]) if len(bb) >= 4 else None
        out.append({
            "kind": "graphic", "id": g.get("id"),
            "type": g.get("GraphicType"), "oval_type": g.get("OvalType"),
            "symbol_type": g.get("SymbolType"), "arrow_type": g.get("ArrowType"),
            "line_type": g.get("LineType"), "bbox": parse_bbox(g.get("BoundingBox")),
            "p1": p1, "p2": p2, "head_size": _fnum(g.get("HeadSize")),
            "color": g.get("color"), "fade_percent": _fnum(g.get("FadePercent")),
            "objtags": _objtags(g),
        })
    for c in root.iter("curve"):
        v = _floats(c.get("CurvePoints"))
        pts = [(v[i], v[i + 1]) for i in range(0, len(v) - 1, 2)]
        out.append({
            "kind": "curve", "id": c.get("id"), "points": pts,
            "arrowhead_head": c.get("ArrowheadHead"),
            "arrowhead_tail": c.get("ArrowheadTail"),
            "curve_type": c.get("CurveType"), "line_type": c.get("LineType"),
            "color": c.get("color"), "angular_size": _fnum(c.get("AngularSize")),
            "closed": (c.get("Closed") or "").lower() in ("yes", "true", "1"),
            "objtags": _objtags(c),
        })
    return out


def _p3(s: Optional[str]) -> Optional[tuple[float, float, float]]:
    v = _floats(s)
    if len(v) >= 3:
        return (v[0], v[1], v[2])
    if len(v) == 2:
        return (v[0], v[1], 0.0)
    return None


def extract_arrows(root: ET.Element) -> list[dict]:
    out = []
    for a in root.iter("arrow"):
        h3, t3 = _p3(a.get("Head3D")), _p3(a.get("Tail3D"))
        head, tail = a.get("ArrowheadHead"), a.get("ArrowheadTail")
        atype = a.get("ArrowheadType")
        ang = _fnum(a.get("AngularSize"))
        is_curved = ang is not None and abs(ang) > 1e-6
        half = {"HalfLeft", "HalfRight"}
        eq_type = (a.get("ArrowType") or "").lower()
        is_eq = ("equil" in eq_type) or (
            bool(tail) and not is_curved and a.get("ArrowShaftSpacing") is not None
        )
        fish = (not is_eq) and ((atype in half) or (head in half) or (tail in half))
        out.append({
            "id": a.get("id"), "head3d": h3, "tail3d": t3,
            "p_head": (h3[0], h3[1]) if h3 else None,
            "p_tail": (t3[0], t3[1]) if t3 else None,
            "arrowhead_head": head, "arrowhead_tail": tail,
            "arrowhead_type": atype, "type_attr": a.get("ArrowType"),
            "shaft_spacing": _fnum(a.get("ArrowShaftSpacing")),
            "is_straight": not is_curved, "is_curved": is_curved,
            "is_fishhook": fish,
            "is_double_headed": bool(head) and bool(tail) and not is_eq,
            "is_equilibrium": is_eq, "color": a.get("color"),
        })
    return out


def _font_size(t: ET.Element) -> Optional[float]:
    for s in t.findall("s"):
        sz = _fnum(s.get("size"))
        if sz is not None:
            return sz
    return None


def extract_texts(root: ET.Element) -> list[dict]:
    """Top-level <t> only (exclude node labels inside <n>)."""
    out = []

    def walk(el: ET.Element, in_node: bool):
        for ch in el:
            if not isinstance(ch.tag, str):
                continue
            if ch.tag == "t" and not in_node:
                txt = "".join((s.text or "") for s in ch.findall("s")) or "".join(ch.itertext())
                out.append({
                    "id": ch.get("id"), "p": parse_point(ch.get("p")),
                    "bbox": parse_bbox(ch.get("BoundingBox")), "text": txt.strip(),
                    "justification": ch.get("Justification"),
                    "label_alignment": ch.get("LabelAlignment"),
                    "color": ch.get("color"), "font_size": _font_size(ch),
                })
            walk(ch, in_node or ch.tag == "n")

    walk(root, False)
    return out


# ---------------------------------------------------------------- geometry
def point_to_seg_dist(px, py, x1, y1, x2, y2) -> float:
    dx, dy = x2 - x1, y2 - y1
    L2 = dx * dx + dy * dy
    if L2 <= 0:
        return math.hypot(px - x1, py - y1)
    t = max(0.0, min(1.0, ((px - x1) * dx + (py - y1) * dy) / L2))
    return math.hypot(px - (x1 + t * dx), py - (y1 + t * dy))


def _orient(a, b, c, eps=1e-9) -> int:
    v = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    return 0 if abs(v) < eps else (1 if v > 0 else -1)


def _on_seg(a, b, c) -> bool:
    return (min(a[0], b[0]) - 1e-9 <= c[0] <= max(a[0], b[0]) + 1e-9 and
            min(a[1], b[1]) - 1e-9 <= c[1] <= max(a[1], b[1]) + 1e-9)


def segments_intersect(a, b, c, d) -> bool:
    """Segment AB intersects CD (inclusive of touching/collinear overlap)."""
    o1, o2, o3, o4 = _orient(a, b, c), _orient(a, b, d), _orient(c, d, a), _orient(c, d, b)
    if o1 != o2 and o3 != o4:
        return True
    return ((o1 == 0 and _on_seg(a, b, c)) or (o2 == 0 and _on_seg(a, b, d)) or
            (o3 == 0 and _on_seg(c, d, a)) or (o4 == 0 and _on_seg(c, d, b)))


def bbox_overlaps(b1, b2, pad: float = 0.0) -> bool:
    if not b1 or not b2:
        return False
    return not (b1[2] + pad < b2[0] or b2[2] + pad < b1[0] or
                b1[3] + pad < b2[1] or b2[3] + pad < b1[1])


def page_bounds(root: ET.Element) -> Optional[tuple[float, float, float, float]]:
    bb = parse_bbox(root.get("BoundingBox"))
    if bb:
        return bb
    pg = root.find(".//page")
    if pg is not None:
        bb = parse_bbox(pg.get("BoundingBox"))
        if bb:
            return bb
    xs, ys = [], []
    for el in root.iter():
        if not isinstance(el.tag, str):
            continue
        p = parse_point(el.get("p"))
        if p:
            xs.append(p[0]); ys.append(p[1])
        b = parse_bbox(el.get("BoundingBox"))
        if b:
            xs += [b[0], b[2]]; ys += [b[1], b[3]]
    if not xs:
        return None
    return (min(xs), min(ys), max(xs), max(ys))


def strip_residue_nodes(root: ET.Element) -> ET.Element:
    """Deep-copy and remove ExternalConnectionPoint nodes, residue-tagged
    nodes/bonds, and bonds dangling on removed nodes. Input untouched."""
    new = copy.deepcopy(root)
    for fr in list(new.iter("fragment")):
        removed = set()
        for n in list(fr.findall("n")):
            if n.get("NodeType") == "ExternalConnectionPoint" or "residue_id" in _objtags(n):
                removed.add(n.get("id"))
                fr.remove(n)
        for b in list(fr.findall("b")):
            if "residue_id" in _objtags(b) or b.get("B") in removed or b.get("E") in removed:
                fr.remove(b)
    return new


# ---------------------------------------------------------------- selftest
_FIXTURE = """<?xml version="1.0" encoding="UTF-8" ?>
<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >
<CDXML xmlns="http://www.cambridgesoft.com/xml/cdxml" BondLength="14.40" BondSpacing="18"
 LineWidth="0.60" HashSpacing="2.50" MarginWidth="1.60" BoundingBox="0 0 540 720">
<page id="1" BoundingBox="0 0 540 720">
<fragment id="10">
 <n id="11" p="100 100"/>
 <n id="12" p="114.4 100"/>
 <n id="13" p="128.8 100" Element="8" NumHydrogens="1"><t p="126 104"><s font="3" size="10">O</s><s font="3" size="7">H</s></t></n>
 <n id="14" p="86 100" NodeType="ExternalConnectionPoint"/>
 <n id="15" p="100 86" Element="7" Charge="1"><objecttag Name="residue_id" Value="R1"/><t><s>N</s></t></n>
 <b id="21" B="11" E="12"/>
 <b id="22" B="12" E="13" Order="2" Display="Bold"/>
 <b id="23" B="14" E="11"/>
 <b id="24" B="11" E="15"><objecttag Name="residue_id" Value="R1"/></b>
</fragment>
<t id="30" p="200 50" BoundingBox="195 42 240 52" Justification="Center"><s size="12" color="3">Step 1 (é)</s></t>
<graphic id="40" GraphicType="Oval" OvalType="Circle" BoundingBox="300 300 310 310"><objecttag Name="role" Value="lone_pair"/></graphic>
<curve id="41" CurvePoints="10 10 20 0 30 0 40 10" ArrowheadHead="Full"/>
<arrow id="50" Head3D="200 100 0" Tail3D="150 100 0" ArrowheadHead="Full" ArrowheadType="Solid"/>
<arrow id="51" Head3D="200 150 0" Tail3D="150 150 0" ArrowheadHead="HalfLeft" ArrowheadType="Solid" AngularSize="90"/>
<arrow id="52" Head3D="200 200 0" Tail3D="150 200 0" ArrowheadHead="Full" ArrowheadTail="Full" ArrowheadType="Solid"/>
<arrow id="53" Head3D="200 250 0" Tail3D="150 250 0" ArrowheadHead="HalfLeft" ArrowheadTail="HalfLeft" ArrowheadType="Solid" ArrowShaftSpacing="4"/>
<arrow id="54" Head3D="200 300 0" Tail3D="150 300 0" ArrowheadHead="Full" ArrowheadType="Solid" AngularSize="120"/>
</page></CDXML>"""


def _selftest() -> int:
    import tempfile
    results: list[tuple[str, bool]] = []

    def check(name: str, cond: Any):
        results.append((name, bool(cond)))
        print(f"  [{'PASS' if cond else 'FAIL'}] {name}")

    # backups
    check("backup detection", all(is_backup_path(p) for p in
          ["a.cdxml.bak", "x/backups/a.cdxml", "orig_a.cdxml", "a.old", "a_tmp.cdxml",
           "backup/a.cdxml", "a.backup"]) and not is_backup_path("data/mol.rendered.cdxml"))
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        (tdp / "b.rendered.cdxml").write_text(_FIXTURE, encoding="utf-8")
        (tdp / "a.rendered.cdxml").write_text(_FIXTURE, encoding="utf-8")
        (tdp / "backups").mkdir()
        (tdp / "backups" / "c.rendered.cdxml").write_text(_FIXTURE, encoding="utf-8")
        (tdp / "orig_d.rendered.cdxml").write_text(_FIXTURE, encoding="utf-8")
        fs = iter_cdxml_files(tdp)
        check("iter skips backups, sorted", [f.name for f in fs] == ["a.rendered.cdxml", "b.rendered.cdxml"])
        check("iter include_backups", len(iter_cdxml_files(tdp, include_backups=True)) == 4)
        rp = parse_cdxml(tdp / "a.rendered.cdxml")
        check("parse from path (UTF-8)", rp.tag == "CDXML")

    root = parse_cdxml(_FIXTURE)
    check("namespace stripped", root.tag == "CDXML" and root.find("page") is not None)
    try:
        parse_cdxml("<CDXML><page></CDXML>")
        check("malformed raises ValueError", False)
    except ValueError:
        check("malformed raises ValueError", True)
    try:
        parse_cdxml('<!DOCTYPE x [<!ENTITY e "boom">]><CDXML>&e;</CDXML>')
        check("entity rejected", False)
    except ValueError:
        check("entity rejected", True)

    hp = get_header_params(root)
    check("header params", hp["BondLength"] == 14.4 and hp["LineWidth"] == 0.6
          and hp["MarginWidth"] == 1.6 and hp["HashSpacing"] == 2.5)
    check("parse_point/bbox", parse_point("1.5 2") == (1.5, 2.0) and parse_point(None) is None
          and parse_bbox("10 20 0 5") == (0, 5, 10, 20) and parse_bbox("1 2") is None)

    frs = extract_fragments(root)
    f = frs[0]
    check("node label OH", f["nodes"]["13"]["label"] == "OH" and f["nodes"]["13"]["elem"] == "O"
          and f["nodes"]["13"]["nh"] == 1)
    check("ExternalConnectionPoint flag", f["nodes"]["14"]["is_ext_cp"] and not f["nodes"]["11"]["is_ext_cp"])
    check("node objtag + charge", f["nodes"]["15"]["objtags"] == {"residue_id": "R1"}
          and f["nodes"]["15"]["charge"] == 1)
    b22 = [b for b in f["bonds"] if b["id"] == "22"][0]
    check("bond geometry", abs(b22["length_pt"] - 14.4) < 1e-6 and b22["order"] == 2.0
          and b22["display"] == "Bold" and abs(f["median_bond_length_pt"] - 14.2) < 1e-6)

    texts = extract_texts(root)
    check("top-level texts only", len(texts) == 1 and texts[0]["text"] == "Step 1 (é)"
          and texts[0]["font_size"] == 12.0 and texts[0]["justification"] == "Center")

    gr = extract_graphics(root)
    g = [x for x in gr if x["id"] == "40"][0]
    c = [x for x in gr if x["id"] == "41"][0]
    check("graphic objecttag", g["objtags"] == {"role": "lone_pair"} and g["oval_type"] == "Circle")
    check("curve points", len(c["points"]) == 4 and c["arrowhead_head"] == "Full")

    ar = {a["id"]: a for a in extract_arrows(root)}
    check("2e straight arrow", ar["50"]["is_straight"] and not ar["50"]["is_fishhook"]
          and not ar["50"]["is_equilibrium"] and not ar["50"]["is_double_headed"])
    check("fishhook curved arrow", ar["51"]["is_fishhook"] and ar["51"]["is_curved"])
    check("resonance double-headed", ar["52"]["is_double_headed"] and not ar["52"]["is_equilibrium"])
    check("equilibrium arrow", ar["53"]["is_equilibrium"] and not ar["53"]["is_double_headed"])
    check("curved 2e arrow", ar["54"]["is_curved"] and not ar["54"]["is_fishhook"])

    before = ET.tostring(root)
    cleaned = strip_residue_nodes(root)
    cf = extract_fragments(cleaned)[0]
    check("strip_residue_nodes result", set(cf["nodes"]) == {"11", "12", "13"}
          and {b["id"] for b in cf["bonds"]} == {"21", "22"})
    check("strip_residue_nodes non-mutating", ET.tostring(root) == before and len(f["nodes"]) == 5)

    check("point_to_seg_dist", abs(point_to_seg_dist(5, 5, 0, 0, 10, 0) - 5) < 1e-9
          and abs(point_to_seg_dist(-3, 4, 0, 0, 10, 0) - 5) < 1e-9)
    check("segments_intersect", segments_intersect((0, 0), (10, 10), (0, 10), (10, 0))
          and not segments_intersect((0, 0), (1, 1), (2, 2), (3, 0))
          and segments_intersect((0, 0), (2, 0), (1, 0), (3, 0)))
    check("bbox_overlaps", bbox_overlaps((0, 0, 10, 10), (5, 5, 15, 15))
          and not bbox_overlaps((0, 0, 10, 10), (11, 0, 20, 10))
          and bbox_overlaps((0, 0, 10, 10), (11, 0, 20, 10), pad=1.5))
    nob = parse_cdxml('<CDXML><page><fragment><n id="1" p="5 6"/><n id="2" p="50 60"/></fragment></page></CDXML>')
    check("page_bounds", page_bounds(root) == (0, 0, 540, 720) and page_bounds(nob) == (5, 6, 50, 60))

    n_ok = sum(ok for _, ok in results)
    print(f"{MODULE} SELFTEST: {n_ok}/{len(results)} PASS")
    return 0 if n_ok == len(results) else 1


def main(argv: list[str]) -> int:
    if "--selftest" in argv:
        return _selftest()
    if len(argv) > 1:
        rc = 0
        for f in iter_cdxml_files(argv[1]):
            try:
                r = parse_cdxml(f)
                print(f"{f}: fragments={len(extract_fragments(r))} arrows={len(extract_arrows(r))}"
                      f" texts={len(extract_texts(r))} graphics={len(extract_graphics(r))}")
            except (ValueError, OSError) as exc:
                print(f"{f}: ERROR {exc}")
                rc = 1
        return rc
    print("usage: cdxml_common.py --selftest | <dir_or_file>")
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
