#!/usr/bin/env python3
"""cdxml_mechanism — mechanism-figure primitives that operate directly on ChemDraw CDXML.

Why this exists (2026-11-11): `cdxml_scheme.py` composes schemes but can only draw STRAIGHT
arrows, and `arrow_pushing.py` draws curly arrows as a matplotlib overlay on an RDKit picture,
which is not ChemDraw linework. A mechanism figure in the author's reference style (blue
electron-pushing arrows, bold intermediate names, abbreviated phosphate, a tracked hydrogen in
colour) needs curved `<arrow>` objects INSIDE the CDXML, next to fragments lifted from the
author's own files. These are the reusable primitives for publication mechanism figures.

Standard library only, so it runs under any interpreter the skill already uses.

What is a style operation and what is chemistry
    restyle (arrow colour, phosphate abbreviation, names, spacing)  -> safe to script
    which step is reversible, what an intermediate is called, which hydrogen is tracked,
    where an electron pair goes                                     -> the author supplies it
`curly()` draws the arrow it is told to draw. It never decides where electrons move.

CLI
    cdxml_mechanism.py --selftest
    cdxml_mechanism.py --restyle IN.cdxml OUT.cdxml [--blue-arrows] [--abbreviate-phosphate]
                       [--ymin Y]      # only objects whose top edge is at or below Y (a panel)
"""
import argparse
import copy
import math
import sys
import xml.etree.ElementTree as ET

XY_ATTRS = ("p", "BoundingBox")
P3_ATTRS = ("Head3D", "Tail3D", "Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D")
ID_ATTRS = ("id", "B", "E")
ID_LIST_ATTRS = ("BondOrdering", "BondCircularOrdering")

# Arrowhead parameters measured on the author's own ChemDraw files (22 + 32 + 22 + 18 curved
# arrows across four figures, all identical). Indigo's defaults render as a bare line in
# ChemDraw (SKILL.md R10), so these are transplanted, not invented.
CURVED_HEAD = {"HeadSize": "800", "ArrowheadCenterSize": "700", "ArrowheadWidth": "200"}
STRAIGHT_HEAD = {"HeadSize": "1500", "ArrowheadCenterSize": "1313", "ArrowheadWidth": "375"}
ARROW_BASE = {"FillType": "None", "ArrowheadHead": "Full", "ArrowheadType": "Solid"}


# ----------------------------------------------------------------------------- file I/O
def load(path):
    """-> (prolog, root). The prolog (XML declaration + DOCTYPE) is kept verbatim because
    ElementTree drops it and ChemDraw wants it back."""
    text = open(path, encoding="utf-8").read()
    i = text.index("<CDXML")
    return text[:i], ET.fromstring(text[i:])


def save(path, prolog, root):
    open(path, "w", encoding="utf-8").write(prolog + ET.tostring(root, encoding="unicode"))


# ----------------------------------------------------------------------------- geometry
def shift(elem, dx, dy):
    """Translate an element and everything inside it."""
    for x in elem.iter():
        for k in XY_ATTRS:
            if x.get(k):
                v = [float(q) for q in x.get(k).split()]
                for i in range(0, len(v) - 1, 2):
                    v[i] += dx
                    v[i + 1] += dy
                x.set(k, " ".join(f"{q:.2f}" for q in v))
        for k in P3_ATTRS:
            if x.get(k):
                v = [float(q) for q in x.get(k).split()]
                v[0] += dx
                v[1] += dy
                x.set(k, " ".join(f"{q:.2f}" for q in v))


def reid(elem, offset):
    """Renumber every id an element uses, so a copy can sit beside its original.
    `SupersededBy` is dropped: it points at the legacy <graphic> twin, which a copy leaves behind."""
    for x in elem.iter():
        for k in ID_ATTRS:
            if x.get(k):
                x.set(k, str(int(x.get(k)) + offset))
        for k in ID_LIST_ATTRS:
            if x.get(k):
                x.set(k, " ".join(v if v == "0" else str(int(v) + offset) for v in x.get(k).split()))
        x.attrib.pop("SupersededBy", None)


def point(node):
    return tuple(float(q) for q in node.get("p").split())


def midpoint(a, b):
    return ((a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0)


def bbox_centre(elem):
    v = [float(q) for q in elem.get("BoundingBox").split()]
    return ((v[0] + v[2]) / 2.0, (v[1] + v[3]) / 2.0)


def node_extent(fragments):
    """(x0, y0, x1, y1) over the ATOM positions of the given fragments. Labels overhang this:
    a condensed label such as OPO3(2-) reaches about 45 pt beyond its node."""
    xs, ys = [], []
    for f in fragments:
        for n in f.findall("n"):
            x, y = point(n)
            xs.append(x)
            ys.append(y)
    return min(xs), min(ys), max(xs), max(ys)


# ----------------------------------------------------------------------------- colours
def ensure_colour(root, rgb):
    """Index of `rgb` (three floats 0..1) in the document colour table, appended if absent.
    CDXML numbers the table from 2: indices 0 and 1 are the fixed black and white."""
    table = root.find("colortable")
    if table is None:
        table = ET.Element("colortable")
        root.insert(0, table)
    for i, c in enumerate(table):
        if all(abs(float(c.get(k)) - v) < 1e-6 for k, v in zip("rgb", rgb)):
            return str(i + 2)
    ET.SubElement(table, "color", {k: f"{v:g}" for k, v in zip("rgb", rgb)})
    return str(len(table) + 1)


def colour_arrows(page, colour_index, ymin=None):
    """Colour every page-level arrow and its legacy <graphic> twin. With `ymin`, only objects
    whose top edge is at or below it (one panel of a multi-panel figure). -> count by kind."""
    n = {"curved": 0, "straight": 0, "graphic": 0}
    twins = [g for g in page.findall("graphic") if g.get("GraphicType") in ("Arc", "Line")]
    for e in list(page.findall("arrow")) + twins:
        bb = [float(q) for q in e.get("BoundingBox").split()]
        if ymin is not None and min(bb[1], bb[3]) < ymin:
            continue
        e.set("color", colour_index)
        if e.tag == "graphic":
            n["graphic"] += 1
        else:
            n["curved" if e.get("AngularSize") else "straight"] += 1
    return n


# ----------------------------------------------------------------------------- arcs
def arc_geometry(tail, head, angle, bulge):
    """The circle of a curved arrow. -> {cx, cy, r, a0, sweep, n}; angles in degrees, screen
    coordinates (y down); `sweep` is signed and runs from the tail to the head THROUGH the bulge;
    `n` is the unit normal of the chord on the bulge side. The centre is on the far side of the
    chord below 180 degrees, on the chord at 180, and on the bulge side beyond."""
    vx, vy = head[0] - tail[0], head[1] - tail[1]
    d = math.hypot(vx, vy)
    half = math.radians(angle) / 2.0
    r = d / (2.0 * math.sin(half))
    h = r * math.cos(half)                      # signed: negative beyond 180
    nx, ny = -vy / d, vx / d
    if nx * bulge[0] + ny * bulge[1] < 0:
        nx, ny = -nx, -ny
    cx = (tail[0] + head[0]) / 2.0 - nx * h
    cy = (tail[1] + head[1]) / 2.0 - ny * h
    apex = (cx + nx * r, cy + ny * r)
    a0 = math.degrees(math.atan2(tail[1] - cy, tail[0] - cx))
    best = None
    for sw in (angle, -angle):                  # the sense whose half-way point is the apex
        am = math.radians(a0 + sw / 2.0)
        e = math.hypot(cx + r * math.cos(am) - apex[0], cy + r * math.sin(am) - apex[1])
        if best is None or e < best[0]:
            best = (e, sw)
    assert best[0] < 1e-6 * max(1.0, r), best
    return {"cx": cx, "cy": cy, "r": r, "a0": a0, "sweep": float(best[1]), "n": (nx, ny)}


def arc_points(g, step=0.75):
    """The arc as a polyline, tail first, one point about every `step` pt."""
    n = max(8, int(abs(math.radians(g["sweep"])) * g["r"] / step))
    return [(g["cx"] + g["r"] * math.cos(math.radians(g["a0"] + g["sweep"] * i / n)),
             g["cy"] + g["r"] * math.sin(math.radians(g["a0"] + g["sweep"] * i / n))) for i in range(n + 1)]


def arrow_arc(elem):
    """The circle of an <arrow> ChemDraw or this tool wrote, or None for a straight one.
    `AngularSize` is positive when the screen angle decreases from tail to head (see `curly`)."""
    if not (elem.get("AngularSize") and elem.get("Center3D") and elem.get("Tail3D") and elem.get("Head3D")):
        return None
    c = [float(v) for v in elem.get("Center3D").split()[:2]]
    t = [float(v) for v in elem.get("Tail3D").split()[:2]]
    return {"cx": c[0], "cy": c[1], "r": math.hypot(t[0] - c[0], t[1] - c[1]),
            "a0": math.degrees(math.atan2(t[1] - c[1], t[0] - c[0])), "sweep": -float(elem.get("AngularSize"))}


# ----------------------------------------------------------------------------- arrows
def curly(tail, head, angle, bulge, colour=None, arrow_id=None):
    """A two-electron arrow from `tail` to `head` along a circular arc of `angle` degrees that
    bulges toward the direction `bulge` (dx, dy; only its side of the chord matters).

    🔴 Sign convention, measured on an arrow ChemDraw itself wrote (selftest case 1), not assumed:
    `AngularSize` is POSITIVE when the screen angle atan2(y - cy, x - cx) DECREASES from tail to
    head. Screen y points down, so that is counter-clockwise as seen. Getting it backwards draws
    the mirror-image arc, which still looks like a plausible arrow on the wrong side of the bond.

    `angle` is 20..300. Through v43 it stopped at 175 ("at 180 the bulge side is undefined"): it is
    not -- `bulge` gives it -- and 180 is the arc the author draws most (measured 2026-12-12 on 732
    curved arrows in the author's own files: 366 at 180, 133 at 90, 139 at 120, 30 beyond 180)."""
    if not 20 <= angle <= 300:
        raise ValueError(f"angle {angle} outside 20..300")
    vx, vy = head[0] - tail[0], head[1] - tail[1]
    d = math.hypot(vx, vy)
    if d < 1e-6:
        raise ValueError("tail and head coincide")
    g = arc_geometry(tail, head, angle, bulge)
    cx, cy, r, sweep = g["cx"], g["cy"], g["r"], g["sweep"]
    attrs = dict(ARROW_BASE, **CURVED_HEAD)
    attrs.update({
        "AngularSize": f"{-sweep:.2f}",
        "Head3D": f"{head[0]:.2f} {head[1]:.2f} 0",
        "Tail3D": f"{tail[0]:.2f} {tail[1]:.2f} 0",
        "Center3D": f"{cx:.2f} {cy:.2f} 0",
        "MajorAxisEnd3D": f"{cx + r:.2f} {cy:.2f} 0",
        "MinorAxisEnd3D": f"{cx:.2f} {cy + r:.2f} 0",
        "BoundingBox": f"{min(tail[0], head[0]) - r:.2f} {min(tail[1], head[1]) - r:.2f} "
                       f"{max(tail[0], head[0]) + r:.2f} {max(tail[1], head[1]) + r:.2f}",
    })
    if colour is not None:
        attrs["color"] = colour
    if arrow_id is not None:
        attrs["id"] = str(arrow_id)
    return ET.Element("arrow", attrs)


def curve_arrow(points, head="Full", line_w=0.6, colour=None, arrow_id=None):
    """A curved arrow along a Bezier path: ChemDraw's pen-tool <curve> with an arrowhead at its end.
    `points`: the CDXML CurvePoints, three per anchor (handle in, anchor, handle out).

    Measured on ChemDraw 22 (2026-12-12): an <arrow> cannot follow a Bezier (its CurvePoints are dropped
    and it is drawn straight); a <curve> with ArrowheadHead is kept as one object with its head. ChemDraw
    draws that head BEYOND the last anchor (tip 6.67 x LineWidth along the end tangent) and sizes it from
    LineWidth alone, ignoring HeadSize -- so none is written. head: Full | HalfLeft | HalfRight
    (HalfLeft = barb on the left of the direction of travel, as seen)."""
    if head not in ("Full", "HalfLeft", "HalfRight"):
        raise ValueError(f"head {head!r}: Full, HalfLeft or HalfRight")
    if len(points) < 6 or len(points) % 3:
        raise ValueError(f"a curve needs three points per anchor and two anchors at least ({len(points)} given)")
    attrs = {"LineWidth": f"{line_w:.2f}", "CurveType": "8" if head == "Full" else "32",
             "ArrowheadHead": head, "ArrowheadType": "Solid",
             "CurvePoints": " ".join(f"{x:.2f} {y:.2f}" for x, y in points)}
    if colour is not None:
        attrs["color"] = colour
    if arrow_id is not None:
        attrs["id"] = str(arrow_id)
    return ET.Element("curve", attrs)


def straight(x0, y0, x1, y1, colour=None, arrow_id=None):
    """A reaction arrow in any direction (`cdxml_scheme.arrow_obj` is horizontal only)."""
    length = math.hypot(x1 - x0, y1 - y0)
    if length < 1e-6:
        raise ValueError("zero-length arrow")
    ux, uy = (x1 - x0) / length, (y1 - y0) / length
    cx, cy = (x0 + x1) / 2.0, (y0 + y1) / 2.0
    attrs = dict(ARROW_BASE, **STRAIGHT_HEAD)
    attrs.update({
        "Head3D": f"{x1:.2f} {y1:.2f} 0", "Tail3D": f"{x0:.2f} {y0:.2f} 0",
        "Center3D": f"{cx:.2f} {cy:.2f} 0",
        "MajorAxisEnd3D": f"{cx + ux * length:.2f} {cy + uy * length:.2f} 0",
        "MinorAxisEnd3D": f"{cx - uy * length:.2f} {cy + ux * length:.2f} 0",
        "BoundingBox": f"{min(x0, x1) - 3:.2f} {min(y0, y1) - 3:.2f} {max(x0, x1) + 3:.2f} {max(y0, y1) + 3:.2f}",
    })
    if colour is not None:
        attrs["color"] = colour
    if arrow_id is not None:
        attrs["id"] = str(arrow_id)
    return ET.Element("arrow", attrs)


# ----------------------------------------------------------------------------- structure edits
def abbreviate_phosphate(fragment):
    """Replace a fully drawn phosphate monoester  C-O-P(=O)(O-)(O-)  by the label  OPO3(2-)
    on the bridging oxygen. Refuses anything that is not exactly that group, and refuses a
    phosphate drawn to the LEFT of its carbon, where the label would have to read the other
    way round. -> {"nodes": -4, "bonds": -4, "minus": -2}

    The label is display only: a fragment carrying it has no computable InChIKey, so identity
    must be checked on the fully drawn structure BEFORE this is applied."""
    nodes = {n.get("id"): n for n in fragment.findall("n")}
    bonds = fragment.findall("b")
    ps = [n for n in nodes.values() if n.get("Element") == "15"]
    if len(ps) != 1:
        raise ValueError(f"expected exactly one P, found {len(ps)}")
    p = ps[0]

    def other(b, nid):
        return b.get("E") if b.get("B") == nid else b.get("B")

    def degree(n):
        return sum(1 for b in bonds if n.get("id") in (b.get("B"), b.get("E")))

    nb = [(nodes[other(b, p.get("id"))], b) for b in bonds if p.get("id") in (b.get("B"), b.get("E"))]
    bridge = [n for n, _ in nb if degree(n) == 2]
    term = [n for n, _ in nb if degree(n) == 1]
    if not (len(nb) == 4 and len(bridge) == 1 and len(term) == 3):
        raise ValueError("P is not a monoester phosphate (need one bridging O and three terminal O)")
    if any(n.get("Element") != "8" for n, _ in nb):
        raise ValueError("a neighbour of P is not oxygen")
    anions = [point(n) for n in term if n.get("Charge") == "-1"]
    if len(anions) != 2:
        raise ValueError(f"expected two O(-) on P, found {len(anions)}")
    bridge = bridge[0]
    carbon = [nodes[other(b, bridge.get("id"))] for b in bonds
              if bridge.get("id") in (b.get("B"), b.get("E")) and p.get("id") not in (b.get("B"), b.get("E"))][0]
    if point(carbon)[0] >= point(bridge)[0]:
        raise ValueError("phosphate is drawn to the left of its carbon: the label would read backwards")
    removed = 0
    for g in list(fragment.findall("graphic")):
        if g.get("SymbolType") == "Minus":
            gx, gy = bbox_centre(g)
            if any(math.hypot(gx - x, gy - y) < 9.0 for x, y in anions):
                fragment.remove(g)
                removed += 1
    if removed != 2:
        raise ValueError(f"expected two charge symbols beside the O(-), removed {removed}")
    for _, b in nb:
        fragment.remove(b)
    for n in term + [p]:
        fragment.remove(n)
    for k in ("Element", "NumHydrogens", "Charge"):
        bridge.attrib.pop(k, None)
    bridge.set("NodeType", "Unspecified")
    t = bridge.find("t")
    base = dict(t.find("s").attrib)
    for s in list(t):
        t.remove(s)
    t.attrib.pop("BoundingBox", None)              # ChemDraw recomputes it; a stale box clips the label
    t.set("LabelJustification", "Left")
    t.set("LabelAlignment", "Left")
    ET.SubElement(t, "s", dict(base, face="96")).text = "OPO3"     # face 96 = formula: the 3 drops
    ET.SubElement(t, "s", dict(base, face="64")).text = "2−"  # face 64 = superscript
    return {"nodes": -4, "bonds": -4, "minus": -removed}


# ----------------------------------------------------------------------------- selftest
def _synthetic_phosphate(left=False):
    """CH3-CH2-O-P(=O)(O-)(O-) with ChemDraw-style labels and charge symbols."""
    sx = -1.0 if left else 1.0
    f = ET.Element("fragment", {"id": "1"})

    def node(i, x, y, el=None, q=None):
        a = {"id": str(i), "p": f"{100 + sx * x:.2f} {y:.2f}"}
        if el:
            a["Element"] = el
            a["NumHydrogens"] = "0"
        if q:
            a["Charge"] = q
        n = ET.SubElement(f, "n", a)
        if el:
            t = ET.SubElement(n, "t", {"p": a["p"], "BoundingBox": "0 0 1 1"})
            ET.SubElement(t, "s", {"font": "3", "size": "10", "face": "96"}).text = {"8": "O", "15": "P"}[el]
        return n

    node(2, 0, 100)
    node(3, 14, 108)
    node(4, 28, 100, "8")
    node(5, 42, 108, "15")
    node(6, 42, 124, "8")
    node(7, 56, 100, "8", "-1")
    node(8, 42, 92, "8", "-1")
    for i, (b, e, o) in enumerate([(2, 3, None), (3, 4, None), (4, 5, None), (5, 6, "2"), (5, 7, None), (5, 8, None)]):
        a = {"id": str(20 + i), "B": str(b), "E": str(e)}
        if o:
            a["Order"] = o
        ET.SubElement(f, "b", a)
    for i, (x, y) in enumerate([(56, 100), (42, 92)]):
        gx = 100 + sx * x
        ET.SubElement(f, "graphic", {"id": str(40 + i), "GraphicType": "Symbol", "SymbolType": "Minus",
                                     "BoundingBox": f"{gx + 4:.2f} {y - 5:.2f} {gx - 4:.2f} {y - 5:.2f}"})
    return f


def selftest():
    ok = []

    def check(name, cond):
        ok.append(cond)
        print(("  PASS  " if cond else "  FAIL  ") + name)

    # 1. the convention, against an arrow ChemDraw wrote in the author's Figure 1 (id 116776):
    #    Head 202.29 619.83, Tail 179.81 673.56, Center 163.71 635.65, AngularSize +90.
    a = curly((179.81, 673.56), (202.29, 619.83), 90, (1, 0))
    c = [float(v) for v in a.get("Center3D").split()]
    check("curly reproduces ChemDraw's own arc (centre within 1.5 pt)",
          math.hypot(c[0] - 163.71, c[1] - 635.65) < 1.5)
    check("curly reproduces its sign (AngularSize +90)", abs(float(a.get("AngularSize")) - 90) < 0.01)
    # 2. mutation control: the other bulge must give the mirror arc, with the opposite sign.
    m = curly((179.81, 673.56), (202.29, 619.83), 90, (-1, 0))
    cm = [float(v) for v in m.get("Center3D").split()]
    check("opposite bulge flips the sign", abs(float(m.get("AngularSize")) + 90) < 0.01)
    check("opposite bulge moves the centre across the chord", math.hypot(cm[0] - c[0], cm[1] - c[1]) > 30)
    # 3. both endpoints lie on the circle
    r = float(a.get("MajorAxisEnd3D").split()[0]) - c[0]
    check("tail and head are on the circle",
          abs(math.hypot(179.81 - c[0], 673.56 - c[1]) - r) < 0.01 and abs(math.hypot(202.29 - c[0], 619.83 - c[1]) - r) < 0.01)
    # 4. refusals
    for bad in (10, 310, 360):
        try:
            curly((0, 0), (10, 0), bad, (0, 1))
            check(f"angle {bad} refused", False)
        except ValueError:
            check(f"angle {bad} refused", True)
    # 4b. v44: the half circle and beyond (the author's most frequent arc is 180 degrees)
    for ang in (180, 245):
        h = curly((0.0, 0.0), (20.0, 0.0), ang, (0, -1))
        g = arrow_arc(h)
        pts = arc_points(g)
        top = min(p[1] for p in pts)
        want = -(g["r"] + (g["r"] ** 2 - 100.0) ** 0.5) if ang > 180 else -g["r"]
        check(f"angle {ang}: the arc ends on its head and bows to the asked side",
              math.hypot(pts[-1][0] - 20.0, pts[-1][1]) < 0.02 and abs(top - want) < 0.05 and max(p[1] for p in pts) < 0.01 + (0 if ang <= 180 else 1e9))
    m180 = curly((0.0, 0.0), (20.0, 0.0), 180, (0, 1))
    check("angle 180: the other side is the mirror arc", max(p[1] for p in arc_points(arrow_arc(m180))) > 9.9)
    # 4c. v45: a Bezier arrow is a <curve> (an <arrow> loses its CurvePoints in ChemDraw), with the
    #     head written the way ChemDraw 22 saved it back (ArrowheadHead + CurveType 8 / 32), no HeadSize
    pts = [(0, 0), (0, 0), (5, 5), (10, 5), (15, 0), (20, -5), (25, -5), (30, 0), (30, 0)]
    cv = curve_arrow(pts, head="HalfLeft", arrow_id=7)
    check("curve_arrow: a <curve> with its half head, CurveType 32, three points per anchor, no HeadSize",
          cv.tag == "curve" and cv.get("ArrowheadHead") == "HalfLeft" and cv.get("CurveType") == "32"
          and len(cv.get("CurvePoints").split()) == 18 and cv.get("HeadSize") is None
          and curve_arrow(pts).get("CurveType") == "8")
    try:
        curve_arrow(pts[:7])
        check("curve_arrow: points not in threes refused", False)
    except ValueError:
        check("curve_arrow: points not in threes refused", True)
    # 5. straight arrow in a direction cdxml_scheme cannot draw
    s = straight(10, 10, 10, 60)
    check("vertical arrow keeps head and tail", s.get("Head3D") == "10.00 60.00 0" and s.get("Tail3D") == "10.00 10.00 0")
    # 6. phosphate
    f = _synthetic_phosphate()
    rep = abbreviate_phosphate(f)
    check("phosphate: 4 nodes, 4 bonds, 2 charge symbols removed",
          rep == {"nodes": -4, "bonds": -4, "minus": -2} and len(f.findall("n")) == 3
          and len(f.findall("b")) == 2 and len(f.findall("graphic")) == 0)
    label = [n for n in f.findall("n") if n.get("NodeType") == "Unspecified"]
    check("phosphate: label reads OPO3 + superscript 2-",
          len(label) == 1 and [(s.text, s.get("face")) for s in label[0].iter("s")] == [("OPO3", "96"), ("2−", "64")])
    try:
        abbreviate_phosphate(_synthetic_phosphate(left=True))
        check("phosphate drawn leftwards refused", False)
    except ValueError:
        check("phosphate drawn leftwards refused", True)
    try:
        abbreviate_phosphate(f)                    # already abbreviated: no P left
        check("fragment without P refused", False)
    except ValueError:
        check("fragment without P refused", True)
    # 7. shift / reid / colours
    g = copy.deepcopy(_synthetic_phosphate())
    before = point(g.find("n"))
    shift(g, 5, -7)
    after = point(g.find("n"))
    check("shift moves atoms", abs(after[0] - before[0] - 5) < 1e-6 and abs(after[1] - before[1] + 7) < 1e-6)
    reid(g, 1000)
    check("reid renumbers nodes and bond ends", g.find("n").get("id") == "1002" and g.find("b").get("B") == "1002")
    root = ET.Element("CDXML")
    i1 = ensure_colour(root, (0, 0, 1))
    i2 = ensure_colour(root, (0, 0, 1))
    i3 = ensure_colour(root, (0.5, 0, 0.5))
    check("colour table: first entry is index 2, repeat is idempotent", (i1, i2, i3) == ("2", "2", "3"))
    page = ET.SubElement(root, "page")
    page.append(curly((0, 400), (10, 410), 90, (1, 0)))
    page.append(straight(0, 100, 50, 100))
    n = colour_arrows(page, i1, ymin=300)
    check("colour_arrows respects the panel boundary", n == {"curved": 1, "straight": 0, "graphic": 0})
    print(f"== cdxml_mechanism selftest: {sum(ok)}/{len(ok)} ==")
    return 0 if all(ok) else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--restyle", nargs=2, metavar=("IN", "OUT"))
    ap.add_argument("--blue-arrows", action="store_true")
    ap.add_argument("--abbreviate-phosphate", action="store_true")
    ap.add_argument("--ymin", type=float, default=None)
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    if not a.restyle:
        ap.error("nothing to do: --selftest or --restyle IN OUT")
    if a.restyle[0] == a.restyle[1]:
        ap.error("IN and OUT are the same file: a restyle never overwrites its source")
    prolog, root = load(a.restyle[0])
    page = root.find("page")
    if a.blue_arrows:
        print("arrows coloured:", colour_arrows(page, ensure_colour(root, (0, 0, 1)), a.ymin))
    if a.abbreviate_phosphate:
        done = 0
        for f in page.findall("fragment"):
            if a.ymin is not None and node_extent([f])[1] < a.ymin:
                continue
            if any(n.get("Element") == "15" for n in f.findall("n")):
                abbreviate_phosphate(f)
                done += 1
        print("phosphates abbreviated:", done)
    save(a.restyle[1], prolog, root)
    print("wrote", a.restyle[1])


if __name__ == "__main__":
    main()
