#!/usr/bin/env python3
"""Gate: strict 9-class zero-arrow-occlusion & lone-pair-centering check.

Checks EVERY ChemDraw figure (.cdxml + .pdf) for BOTH curved
electron-pushing arrows and straight reaction arrows (shafts AND arrowheads)
against all 9 forbidden occlusion targets:
  1. Atoms (bystander & non-cleared endpoint unlabelled vertices; labelled via #5)
  2. Other arrows (curved x curved, curved x straight, straight x straight)
  3. Arcs / brackets / rings / borders / non-bond graphics
  4. Covalent / double / triple / wedge / hash / dashed / H-bonds
  5. Characters & atom labels (rawdict tight ink boxes, incl. '[')
  6. Free text / reagents / conditions / captions / panel letters
  7. Single electrons (Electron / radical dots)
  8. Lone pairs (clear clearance AND exact perpendicular-bisector centering, para <= 0.05 pt)
  9. Formal charges (Plus / Minus / CirclePlus / CircleMinus)

Also verifies 600-dpi rendered pixels (zero non-blue ink rendered over blue arrows)
and zero unmatched CDXML arrows in PDF drawings. Exit 1 if any violation is found.
"""
from __future__ import annotations

import argparse
import glob
import math
import os
import sys
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import numpy as np
import pymupdf as fitz
from PIL import Image, ImageDraw

SK_DEFAULT = Path(os.environ.get("CSS_SKILL", str(Path(__file__).resolve().parent.parent))) / "scripts"
FIGDIR_DEFAULT = Path(".")

# Tight ironclad clearance thresholds (pt edge-to-edge on rendered PDF)
THRESH = {
    "char": 0.80,
    "bond": 0.45,
    "other_arrow": 0.50,
    "dot": 0.55,
    "symbol": 0.55,
    "bystander_atom": 1.20,
    "endpoint_atom": 0.45,
    "lp_para": 0.05,
    "lp_min_dot": 1.90,
}


def _import_ca():
    if str(SK_DEFAULT) not in sys.path:
        sys.path.insert(0, str(SK_DEFAULT))
    import curly_arrows as CA  # noqa: E402

    return CA


def parse_bb(s: str | None):
    if not s:
        return None
    xs = [float(v) for v in s.split()]
    return (xs[0], xs[1], xs[2], xs[3]) if len(xs) == 4 else None


def parse_pt(s: str | None):
    if not s:
        return None
    xs = [float(v) for v in s.split()]
    return (xs[0], xs[1]) if len(xs) >= 2 else None


def is_blue(col) -> bool:
    return isinstance(col, (tuple, list)) and len(col) == 3 and col[2] > 0.45 and (col[2] - col[0]) > 0.25


def is_pale_bg_fill(d) -> bool:
    fill, stroke, r = d.get("fill"), d.get("color"), d["rect"]
    if fill is not None and stroke is None and r.width > 18 and r.height > 18:
        if isinstance(fill, (tuple, list)) and len(fill) == 3:
            if (0.299 * fill[0] + 0.587 * fill[1] + 0.114 * fill[2]) > 0.78:
                return True
    return False


def is_white_mask(d) -> bool:
    fill, stroke = d.get("fill"), d.get("color")
    return (
        fill is not None
        and stroke is None
        and isinstance(fill, (tuple, list))
        and len(fill) == 3
        and all(c > 0.98 for c in fill)
    )


def pt_seg_dist(px: float, py: float, x1: float, y1: float, x2: float, y2: float) -> float:
    dx, dy = x2 - x1, y2 - y1
    l2 = dx * dx + dy * dy
    if l2 < 1e-12:
        return math.hypot(px - x1, py - y1)
    t = max(0.0, min(1.0, ((px - x1) * dx + (py - y1) * dy) / l2))
    return math.hypot(px - (x1 + t * dx), py - (y1 + t * dy))


def seg_seg_dist(a1, a2, b1, b2) -> float:
    def ccw(A, B, C):
        return (C[1] - A[1]) * (B[0] - A[0]) - (B[1] - A[1]) * (C[0] - A[0])

    d1, d2 = ccw(a1, a2, b1), ccw(a1, a2, b2)
    d3, d4 = ccw(b1, b2, a1), ccw(b1, b2, a2)
    if ((d1 > 0 and d2 < 0) or (d1 < 0 and d2 > 0)) and ((d3 > 0 and d4 < 0) or (d3 < 0 and d4 > 0)):
        return 0.0
    return min(
        pt_seg_dist(a1[0], a1[1], b1[0], b1[1], b2[0], b2[1]),
        pt_seg_dist(a2[0], a2[1], b1[0], b1[1], b2[0], b2[1]),
        pt_seg_dist(b1[0], b1[1], a1[0], a1[1], a2[0], a2[1]),
        pt_seg_dist(b2[0], b2[1], a1[0], a1[1], a2[0], a2[1]),
    )


def sample_drawing_pts(d, n_bez: int = 16):
    polylines, cur = [], []
    for item in d["items"]:
        op = item[0]
        if op == "l":
            p1, p2 = item[1], item[2]
            if not cur or math.hypot(cur[-1][0] - p1.x, cur[-1][1] - p1.y) > 0.05:
                if len(cur) >= 2:
                    polylines.append(cur)
                cur = [(p1.x, p1.y), (p2.x, p2.y)]
            else:
                cur.append((p2.x, p2.y))
        elif op == "c":
            p0, p1, p2, p3 = item[1], item[2], item[3], item[4]
            if not cur or math.hypot(cur[-1][0] - p0.x, cur[-1][1] - p0.y) > 0.05:
                if len(cur) >= 2:
                    polylines.append(cur)
                cur = [(p0.x, p0.y)]
            for i in range(1, n_bez + 1):
                t = i / n_bez
                mt = 1.0 - t
                cur.append(
                    (
                        mt**3 * p0.x + 3 * mt**2 * t * p1.x + 3 * mt * t**2 * p2.x + t**3 * p3.x,
                        mt**3 * p0.y + 3 * mt**2 * t * p1.y + 3 * mt * t**2 * p2.y + t**3 * p3.y,
                    )
                )
        elif op == "re":
            r = item[1]
            if len(cur) >= 2:
                polylines.append(cur)
            cur = []
            polylines.append([(r.x0, r.y0), (r.x1, r.y0), (r.x1, r.y1), (r.x0, r.y1), (r.x0, r.y0)])
    if len(cur) >= 2:
        polylines.append(cur)
    return polylines


def poly_min_dist(p1, p2) -> float:
    best = 1e9
    for i in range(len(p1) - 1):
        for j in range(len(p2) - 1):
            d = seg_seg_dist(p1[i], p1[i + 1], p2[j], p2[j + 1])
            if d < best:
                best = d
                if best == 0.0:
                    return 0.0
    return best


def poly_rect_dist(poly, r) -> float:
    x0, y0, x1, y1 = r
    for x, y in poly:
        if x0 <= x <= x1 and y0 <= y <= y1:
            return 0.0
    edges = [((x0, y0), (x1, y0)), ((x1, y0), (x1, y1)), ((x1, y1), (x0, y1)), ((x0, y1), (x0, y0))]
    best = 1e9
    for i in range(len(poly) - 1):
        for e1, e2 in edges:
            d = seg_seg_dist(poly[i], poly[i + 1], e1, e2)
            if d < best:
                best = d
                if best == 0.0:
                    return 0.0
    return best


def _visible_bare_nodes(page_el):
    """Collect bare atom vertices excluding hidden internals inside collapsed Nickname/Fragment nodes."""
    out = []

    def walk(el, collapsed: bool):
        for ch in el:
            tag = ch.tag
            if tag == "n":
                is_coll = collapsed or (ch.get("NodeType", "") in ("Nickname", "Fragment"))
                if not collapsed:
                    nid, p = ch.get("id"), parse_pt(ch.get("p"))
                    if (
                        nid
                        and p
                        and ch.find("t") is None
                        and ch.get("NodeType", "") not in ("ExternalConnectionPoint", "Fragment")
                    ):
                        out.append((nid, p[0], p[1]))
                walk(ch, is_coll)
            else:
                walk(ch, collapsed)

    walk(page_el, False)
    return out


def find_offset(page_el, drawings):
    nodes = {}
    for n in page_el.iter("n"):
        p = parse_pt(n.get("p"))
        if n.get("id") and p:
            nodes[n.get("id")] = (p[0], p[1], n.find("t") is not None)
    cd_segs = []
    for b in page_el.iter("b"):
        b1, b2 = b.get("B"), b.get("E")
        if b1 in nodes and b2 in nodes and not nodes[b1][2] and not nodes[b2][2]:
            x1, y1, _ = nodes[b1]
            x2, y2, _ = nodes[b2]
            if math.hypot(x2 - x1, y2 - y1) > 10.0:
                cd_segs.append((x1, y1, x2, y2))
    for a in page_el.iter("arrow"):
        if a.get("AngularSize") is None:
            t, h = parse_pt(a.get("Tail3D")), parse_pt(a.get("Head3D"))
            if t and h:
                cd_segs.append((t[0], t[1], h[0], h[1]))
    pdf_segs = []
    for d in drawings:
        if is_pale_bg_fill(d) or is_white_mask(d):
            continue
        for item in d["items"]:
            if item[0] == "l":
                p1, p2 = item[1], item[2]
                if math.hypot(p2.x - p1.x, p2.y - p1.y) > 8.0:
                    pdf_segs.append((p1.x, p1.y, p2.x, p2.y))
    votes = []
    for cx1, cy1, cx2, cy2 in cd_segs[:40]:
        cdx, cdy = cx2 - cx1, cy2 - cy1
        for px1, py1, px2, py2 in pdf_segs:
            if abs((px2 - px1) - cdx) < 0.4 and abs((py2 - py1) - cdy) < 0.4:
                votes.append((round(px1 - cx1, 2), round(py1 - cy1, 2)))
            elif abs((px1 - px2) - cdx) < 0.4 and abs((py1 - py2) - cdy) < 0.4:
                votes.append((round(px2 - cx1, 2), round(py2 - cy1, 2)))
    if votes:
        coarse = Counter((round(x, 1), round(y, 1)) for x, y in votes).most_common(1)[0][0]
        good = [(x, y) for x, y in votes if abs(x - coarse[0]) < 0.25 and abs(y - coarse[1]) < 0.25]
        return sum(x for x, _ in good) / len(good), sum(y for _, y in good) / len(good)
    return 0.0, 0.0


def is_arrowhead_poly(d) -> bool:
    if d.get("fill") is None or d.get("color") is not None:
        return False
    ops = [it[0] for it in d["items"]]
    if len(ops) == 1 and ops[0] == "re":
        return False  # straight-arrow shaft rectangle
    r = d["rect"]
    mx = max(r.width, r.height)
    if mx < 2.2 or mx > 12.0:
        return False
    if all(op == "c" for op in ops) and mx < 2.6:
        return False
    return True


def check_figure(cdxml_path: Path, pdf_path: Path, CA):
    stem = cdxml_path.stem
    rend = cdxml_path.with_suffix(".rendered.cdxml")
    src_xml = rend if rend.exists() else cdxml_path
    root = ET.parse(src_xml).getroot()
    page_el = root.find("page")
    doc = fitz.open(pdf_path)
    pdf_page = doc[0]
    drawings = pdf_page.get_drawings()

    dx_off, dy_off = find_offset(page_el, drawings)

    cd_arrows = []
    for a in page_el.iter("arrow"):
        aid = a.get("id", "?")
        t, h = parse_pt(a.get("Tail3D")), parse_pt(a.get("Head3D"))
        if not t or not h:
            continue
        ang = a.get("AngularSize")
        pts = (CA.read_arc(a, 0.8) or [t, h]) if ang is not None else [t, h]
        pdf_pts = [(x + dx_off, y + dy_off) for x, y in pts]
        xs, ys = [p[0] for p in pdf_pts], [p[1] for p in pdf_pts]
        cd_arrows.append(
            {
                "id": aid,
                "kind": "CURVED" if ang is not None else "STRAIGHT",
                "el": a,
                "pdf_pts": pdf_pts,
                "pdf_rect": (min(xs), min(ys), max(xs), max(ys)),
                "pdf_tail": (t[0] + dx_off, t[1] + dy_off),
                "pdf_head": (h[0] + dx_off, h[1] + dy_off),
                "has_tail_head": bool(a.get("ArrowheadTail")),
                "matched_drawings": set(),
            }
        )

    bare_nodes = [(nid, x + dx_off, y + dy_off) for nid, x, y in _visible_bare_nodes(page_el)]

    cd_symbols = []
    seen_sym = set()
    for g in page_el.iter("graphic"):
        if g.get("GraphicType") == "Symbol":
            sid, bb = g.get("id"), parse_bb(g.get("BoundingBox"))
            if sid not in seen_sym and bb:
                seen_sym.add(sid)
                pbb = (bb[0] + dx_off, bb[1] + dy_off, bb[2] + dx_off, bb[3] + dy_off)
                cd_symbols.append((g.get("SymbolType", ""), (pbb[0] + pbb[2]) / 2, (pbb[1] + pbb[3]) / 2, pbb, sid))

    drawing_polys = {}
    for idx, d in enumerate(drawings):
        if is_pale_bg_fill(d) or is_white_mask(d):
            continue
        drawing_polys[idx] = sample_drawing_pts(d, n_bez=16)

    arrow_drawing_owner = {}
    for idx, d in enumerate(drawings):
        if idx not in drawing_polys or not drawing_polys[idx]:
            continue
        polys = drawing_polys[idx]
        r = d["rect"]
        is_stroke = d.get("color") is not None
        is_fill_only = d.get("fill") is not None and d.get("color") is None
        is_head = is_arrowhead_poly(d)
        all_pts = [p for poly in polys for p in poly]

        best_a, best_role, best_score = None, None, 1e9
        for ai, a in enumerate(cd_arrows):
            ar = a["pdf_rect"]
            if r.x1 < ar[0] - 9 or r.x0 > ar[2] + 9 or r.y1 < ar[1] - 9 or r.y0 > ar[3] + 9:
                continue
            if a["kind"] == "CURVED" and not (is_blue(d.get("color")) or is_blue(d.get("fill"))):
                continue
            if a["kind"] == "STRAIGHT" and is_fill_only and not is_head and len(all_pts) >= 4:
                adx, ady = a["pdf_head"][0] - a["pdf_tail"][0], a["pdf_head"][1] - a["pdf_tail"][1]
                alen = math.hypot(adx, ady)
                if alen > 1e-3:
                    ux, uy = adx / alen, ady / alen
                    perps = [abs((p[0] - a["pdf_tail"][0]) * (-uy) + (p[1] - a["pdf_tail"][1]) * ux) for p in all_pts]
                    paras = [(p[0] - a["pdf_tail"][0]) * ux + (p[1] - a["pdf_tail"][1]) * uy for p in all_pts]
                    if max(perps) < 2.2 and (max(paras) - min(paras)) > 3.0 and max(perps) < best_score:
                        best_score, best_a, best_role = max(perps), ai, "shaft"
                        continue
            if is_head:
                dh = min(math.hypot(p[0] - a["pdf_head"][0], p[1] - a["pdf_head"][1]) for p in all_pts)
                dt = (
                    min(math.hypot(p[0] - a["pdf_tail"][0], p[1] - a["pdf_tail"][1]) for p in all_pts)
                    if a["has_tail_head"]
                    else 1e9
                )
                d_end = min(dh, dt)
                tol_h = 3.2 if a["kind"] == "STRAIGHT" else 2.2
                if d_end < tol_h and d_end < best_score:
                    best_score, best_a, best_role = d_end, ai, "head"
            if is_stroke and len(all_pts) >= 2:
                si = sorted(set([0, len(all_pts) // 4, len(all_pts) // 2, 3 * len(all_pts) // 4, len(all_pts) - 1]))
                max_d = max(
                    min(
                        pt_seg_dist(
                            all_pts[k][0],
                            all_pts[k][1],
                            a["pdf_pts"][m][0],
                            a["pdf_pts"][m][1],
                            a["pdf_pts"][m + 1][0],
                            a["pdf_pts"][m + 1][1],
                        )
                        for m in range(len(a["pdf_pts"]) - 1)
                    )
                    for k in si
                )
                slen = sum(
                    math.hypot(all_pts[k + 1][0] - all_pts[k][0], all_pts[k + 1][1] - all_pts[k][1])
                    for k in range(len(all_pts) - 1)
                )
                tol = 2.8 if a["kind"] == "STRAIGHT" else 1.6
                if max_d < tol and slen >= 2.5 and max_d < best_score:
                    if a["kind"] == "STRAIGHT":
                        adx, ady = a["pdf_head"][0] - a["pdf_tail"][0], a["pdf_head"][1] - a["pdf_tail"][1]
                        ddx, ddy = all_pts[-1][0] - all_pts[0][0], all_pts[-1][1] - all_pts[0][1]
                        alen, dlen = math.hypot(adx, ady), math.hypot(ddx, ddy)
                        if alen > 1e-3 and dlen > 1e-3 and abs(adx * ddx + ady * ddy) / (alen * dlen) < 0.94:
                            continue
                    best_score, best_a, best_role = max_d, ai, "shaft"
        if best_a is not None:
            arrow_drawing_owner[idx] = (best_a, best_role)
            cd_arrows[best_a]["matched_drawings"].add((idx, best_role))

    # Extract tight PDF rawdict glyph boxes
    raw = pdf_page.get_text("rawdict")
    chars = []
    for b in raw.get("blocks", []):
        if b.get("type") != 0:
            continue
        for line in b.get("lines", []):
            for span in line.get("spans", []):
                for ch in span.get("chars", []):
                    c = ch.get("c", "")
                    if not c.strip():
                        continue
                    x0, y0, x1, y1 = ch["bbox"]
                    h = y1 - y0
                    if c in "gjpqy,;_()[]{}|":
                        ty0, ty1 = y0 + 0.14 * h, y1 - 0.04 * h
                    elif c in "aceimnorsuvwxz":
                        ty0, ty1 = y0 + 0.30 * h, y1 - 0.18 * h
                    elif c in "−-–—·•":
                        ty0, ty1 = y0 + 0.35 * h, y1 - 0.35 * h
                    else:
                        ty0, ty1 = y0 + 0.16 * h, y1 - 0.18 * h
                    chars.append((c, (x0, ty0, x1, ty1)))

    hits = []

    # Lone-pair perpendicular bisector check (CDXML native frame -> translation invariant)
    lps = [g for g in page_el.iter("graphic") if g.get("SymbolType") == "LonePair" and g.get("BoundingBox")]
    lp_checked = 0
    for g in lps:
        bb = [float(v) for v in g.get("BoundingBox").split()]
        if len(bb) < 4:
            continue
        p0, p1 = (bb[0], bb[1]), (bb[2], bb[3])
        mid = ((p0[0] + p1[0]) / 2.0, (p0[1] + p1[1]) / 2.0)
        sep = math.hypot(p1[0] - p0[0], p1[1] - p0[1])
        if sep < 0.1:
            continue
        u_para = ((p1[0] - p0[0]) / sep, (p1[1] - p0[1]) / sep)
        best = None
        for a in cd_arrows:
            if a["kind"] != "CURVED":
                continue
            pts = CA.read_arc(a["el"], 0.5)
            d_mid = math.hypot(pts[0][0] - mid[0], pts[0][1] - mid[1])
            if best is None or d_mid < best[0]:
                best = (d_mid, a, pts)
        if best and best[0] < 5.0:
            lp_checked += 1
            _, a, pts = best
            v = (pts[0][0] - mid[0], pts[0][1] - mid[1])
            para = abs(v[0] * u_para[0] + v[1] * u_para[1])
            min_dot = min(
                min(math.hypot(q[0] - p0[0], q[1] - p0[1]), math.hypot(q[0] - p1[0], q[1] - p1[1])) for q in pts
            )
            if para > THRESH["lp_para"] or min_dot < THRESH["lp_min_dot"]:
                hits.append(
                    (
                        "LP_OFFCENTER",
                        "CURVED",
                        a["id"],
                        "tail",
                        f"LP:{g.get('id')} para={para:.3f} min_dot={min_dot:.2f}",
                        round(para, 3),
                        (round(mid[0] + dx_off, 1), round(mid[1] + dy_off, 1)),
                    )
                )

    for ai, a in enumerate(cd_arrows):
        a_drawings = sorted(a["matched_drawings"])
        if not a_drawings:
            hits.append(("UNMATCHED_ARROW", a["kind"], a["id"], "", "", 0.0, (round(a["pdf_tail"][0], 1), round(a["pdf_tail"][1], 1))))
            continue
        for idx, role in a_drawings:
            polys = drawing_polys[idx]
            r = drawings[idx]["rect"]
            lw = (drawings[idx].get("width") or 0.6) if drawings[idx].get("color") is not None else 0.0

            # 1 & 5 & 6: vs tight rawdict characters (atom labels, brackets, captions, reagents, free text)
            for c, tbox in chars:
                if r.x1 < tbox[0] - 1.2 or r.x0 > tbox[2] + 1.2 or r.y1 < tbox[1] - 1.2 or r.y0 > tbox[3] + 1.2:
                    continue
                md = min(poly_rect_dist(poly, tbox) for poly in polys) - lw / 2.0
                if md < THRESH["char"]:
                    hits.append(
                        (
                            "CHAR",
                            a["kind"],
                            a["id"],
                            role,
                            f"'{c}'",
                            round(md, 2),
                            (round((tbox[0] + tbox[2]) / 2, 1), round((tbox[1] + tbox[3]) / 2, 1)),
                        )
                    )

            # 2, 3, 4, 7: vs other PDF drawings (bonds, wedges, dashes, arcs, graphics, dots, other arrows)
            for oidx, od in enumerate(drawings):
                if oidx not in drawing_polys or oidx == idx:
                    continue
                if oidx in arrow_drawing_owner and arrow_drawing_owner[oidx][0] == ai:
                    continue
                or_ = od["rect"]
                if r.x1 < or_.x0 - 1.2 or r.x0 > or_.x1 + 1.2 or r.y1 < or_.y0 - 1.2 or r.y0 > or_.y1 + 1.2:
                    continue
                olw = (od.get("width") or 0.6) if od.get("color") is not None else 0.0
                md = min(poly_min_dist(p1, p2) for p1 in polys for p2 in drawing_polys[oidx]) - (lw + olw) / 2.0
                if oidx in arrow_drawing_owner:
                    oai, orole = arrow_drawing_owner[oidx]
                    if oai < ai:
                        continue
                    cat = "ARROW_x_ARROW"
                    okind = f"OTHER_ARROW({cd_arrows[oai]['kind']}:{cd_arrows[oai]['id']}:{orole})"
                    th = THRESH["other_arrow"]
                elif od.get("fill") is not None and od.get("color") is None and max(or_.width, or_.height) <= 2.4:
                    cat = "DOT"
                    okind = "DOT(LP/RADICAL/HASH)"
                    th = THRESH["dot"]
                else:
                    cat = "BOND_OR_GRAPHIC"
                    okind = f"BOND/ARC/GRAPHIC(w={or_.width:.1f},h={or_.height:.1f})"
                    th = THRESH["bond"]
                if md < th:
                    cx = (max(r.x0, or_.x0) + min(r.x1, or_.x1)) / 2.0
                    cy = (max(r.y0, or_.y0) + min(r.y1, or_.y1)) / 2.0
                    hits.append((cat, a["kind"], a["id"], role, okind, round(md, 2), (round(cx, 1), round(cy, 1))))

            # 1: vs visible bare atoms
            for nid, px, py in bare_nodes:
                if px < r.x0 - 2.0 or px > r.x1 + 2.0 or py < r.y0 - 2.0 or py > r.y1 + 2.0:
                    continue
                dt = math.hypot(px - a["pdf_tail"][0], py - a["pdf_tail"][1])
                dh = math.hypot(px - a["pdf_head"][0], py - a["pdf_head"][1])
                md = min(pt_seg_dist(px, py, poly[k][0], poly[k][1], poly[k + 1][0], poly[k + 1][1]) for poly in polys for k in range(len(poly) - 1)) - lw / 2.0
                if dt < 3.5 or dh < 3.5:
                    if md < THRESH["endpoint_atom"]:
                        hits.append(("ENDPOINT_ATOM", a["kind"], a["id"], role, f"bare:{nid}", round(md, 2), (round(px, 1), round(py, 1))))
                else:
                    if md < THRESH["bystander_atom"]:
                        hits.append(("BYSTANDER_ATOM", a["kind"], a["id"], role, f"bare:{nid}", round(md, 2), (round(px, 1), round(py, 1))))

            # 8 & 9: vs CDXML symbols (Plus, Minus, Electron, LonePair)
            for st, sx, sy, pbb, sid in cd_symbols:
                if r.x1 < pbb[0] - 1.2 or r.x0 > pbb[2] + 1.2 or r.y1 < pbb[1] - 1.2 or r.y0 > pbb[3] + 1.2:
                    continue
                md = min(poly_rect_dist(poly, pbb) for poly in polys) - lw / 2.0
                if md < THRESH["symbol"]:
                    hits.append(("SYMBOL", a["kind"], a["id"], role, f"{st}:{sid}", round(md, 2), (round(sx, 1), round(sy, 1))))

    # 600-dpi rendered check: ensure no non-blue ink is painted ON TOP of blue curved arrow shafts/heads
    curved_drawings = [
        (idx, drawing_polys[idx], drawings[idx])
        for idx, (ai, role) in arrow_drawing_owner.items()
        if cd_arrows[ai]["kind"] == "CURVED"
    ]
    if curved_drawings:
        DPI = 600
        sc = DPI / 72.0
        pix = pdf_page.get_pixmap(dpi=DPI, alpha=False)
        arr = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, 3)
        mask_arr = Image.new("L", (pix.width, pix.height), 0)
        dr = ImageDraw.Draw(mask_arr)
        for idx, polys, d in curved_drawings:
            lw_px = max(1, int(round((d.get("width") or 0.6) * sc)))
            is_fill = d.get("fill") is not None and d.get("color") is None
            for poly in polys:
                pts = [(x * sc, y * sc) for x, y in poly]
                if is_fill and len(pts) >= 3:
                    dr.polygon(pts, fill=255)
                elif len(pts) >= 2:
                    dr.line(pts, fill=255, width=lw_px)
        m = np.array(mask_arr) > 128
        R, G, B = arr[:, :, 0].astype(np.int16), arr[:, :, 1].astype(np.int16), arr[:, :, 2].astype(np.int16)
        non_blue_dark = (np.minimum(np.minimum(R, G), B) < 160) & ((B - R) < 25)
        ys, xs = np.where(m & non_blue_dark)
        if len(xs) >= 8:
            hits.append(
                (
                    "PIXEL_OVER_BLUE",
                    "CURVED",
                    "raster",
                    "ink",
                    f"{len(xs)}px",
                    0.0,
                    (round(float(xs.mean() / sc), 1), round(float(ys.mean() / sc), 1)),
                )
            )

    doc.close()
    n_c = sum(1 for a in cd_arrows if a["kind"] == "CURVED")
    n_s = sum(1 for a in cd_arrows if a["kind"] == "STRAIGHT")
    return {"stem": stem, "curved": n_c, "straight": n_s, "lp_checked": lp_checked, "hits": hits}


def save_crops(crop_items, out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    W_TILE, H_TILE = 360, 320
    COLS = 4
    ROWS = max(1, math.ceil(len(crop_items) / COLS))
    sheet = Image.new("RGB", (COLS * W_TILE, ROWS * H_TILE), (245, 245, 245))
    dr = ImageDraw.Draw(sheet)
    for i, (pdf_path, stem, h) in enumerate(crop_items):
        cat, ak, aid, role, obj, clr, (cx, cy) = h
        doc = fitz.open(pdf_path)
        page = doc[0]
        half = 24.0
        clip = fitz.Rect(max(0, cx - half), max(0, cy - half), min(page.rect.width, cx + half), min(page.rect.height, cy + half))
        pix = page.get_pixmap(dpi=600, clip=clip, alpha=False)
        im = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
        sc = 600.0 / 72.0
        rx, ry = (cx - clip.x0) * sc, (cy - clip.y0) * sc
        ImageDraw.Draw(im).ellipse([rx - 14, ry - 14, rx + 14, ry + 14], outline=(220, 0, 0), width=2)
        im.thumbnail((W_TILE - 16, H_TILE - 46))
        r_i, c_i = divmod(i, COLS)
        x0, y0 = c_i * W_TILE, r_i * H_TILE
        sheet.paste(im, (x0 + 8, y0 + 38))
        short_s = "-".join(stem.split("-")[:2])
        dr.text((x0 + 8, y0 + 4), f"#{i+1} {short_s} d={clr}", fill=(0, 0, 0))
        dr.text((x0 + 8, y0 + 18), f"{cat} {aid}:{role} {obj}"[:46], fill=(180, 0, 0))
        doc.close()
    out_png = out_dir / "arrow_occlusion_hits.png"
    sheet.save(out_png)
    return out_png


def run_selftest(CA) -> int:
    """Negative control: synthesize a PDF + CDXML with a deliberate arrow-over-char and arrow-over-bond."""
    with tempfile.TemporaryDirectory() as td:
        tp = Path(td)
        doc = fitz.open()
        page = doc.new_page(width=200, height=200)
        # Draw text "H" and a covalent bond and a blue curved arrow cutting right across "H"
        page.insert_text((95, 101), "H", fontsize=10, fontname="helv", color=(0, 0, 0))
        page.draw_line((60, 100), (85, 100), color=(0, 0, 0), width=0.6)
        page.draw_line((115, 100), (140, 100), color=(0, 0, 0), width=0.6)
        import cdxml_mechanism as M  # noqa: E402
        el = M.curly((85.0, 100.0), (115.0, 100.0), 25.0, (0.0, -1.0))
        el.set("id", "9")
        arc_pts = CA.read_arc(el, 0.8)
        page.draw_polyline(arc_pts, color=(0, 0, 1), width=0.6)
        page.draw_polyline([(110, 98), (115, 100), (110, 102)], color=None, fill=(0, 0, 1), closePath=True)
        pdf_p = tp / "neg.pdf"
        doc.save(pdf_p)
        doc.close()
        cdxml_txt_curv = (
            '<?xml version="1.0" encoding="UTF-8"?>\n'
            '<CDXML BondLength="14.40" LineWidth="0.60">\n'
            '<page Width="200" Height="200">\n'
            '<fragment id="1"><n id="2" p="60.00 100.00"/><n id="3" p="85.00 100.00"/>'
            '<b id="4" B="2" E="3"/></fragment>\n'
            + ET.tostring(el, encoding="unicode")
            + '\n</page></CDXML>\n'
        )
        cd_p = tp / "neg.cdxml"
        cd_p.write_text(cdxml_txt_curv, encoding="utf-8")
        res = check_figure(cd_p, pdf_p, CA)
        cats = {h[0] for h in res["hits"]}
        if "CHAR" not in cats:
            print(f"SELFTEST FAIL: expected CHAR hit on synthetic occluded arrow, got {res['hits']}")
            return 1
        print(f"SELFTEST PASS: synthetic occluded arrow caught {sorted(cats)} ({len(res['hits'])} hits)")
        return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dir", type=Path, default=FIGDIR_DEFAULT)
    ap.add_argument("--all", action="store_true", help="Check all *.cdxml in --dir (default behavior)")
    ap.add_argument("--crops", type=Path, default=None, help="Directory to save 600-dpi zoom crops of hits")
    ap.add_argument("--selftest", action="store_true", help="Run negative-control selftest")
    ap.add_argument("files", nargs="*", type=Path)
    args = ap.parse_args()

    CA = _import_ca()
    if args.selftest:
        return run_selftest(CA)

    if args.files:
        cdxmls = [p for p in args.files if not str(p).endswith(".rendered.cdxml")]
    else:
        cdxmls = sorted(p for p in args.dir.glob("*.cdxml") if not p.name.endswith(".rendered.cdxml"))

    total_c, total_s, total_lp, total_hits = 0, 0, 0, 0
    crop_items = []
    for cd in cdxmls:
        pdf = cd.with_suffix(".pdf")
        if not pdf.exists():
            print(f"ERROR: missing PDF for {cd}")
            return 1
        res = check_figure(cd, pdf, CA)
        total_c += res["curved"]
        total_s += res["straight"]
        total_lp += res["lp_checked"]
        nh = len(res["hits"])
        total_hits += nh
        status = "OK" if nh == 0 else f"FAIL({nh})"
        print(f"{res['stem']:<40s} {res['curved']:2d}C + {res['straight']:2d}S (LP={res['lp_checked']:2d}) | {status}")
        for h in res["hits"]:
            print(f"   -> {h}")
            crop_items.append((pdf, res["stem"], h))

    if args.crops and crop_items:
        out_png = save_crops(crop_items, args.crops)
        print(f"Saved {len(crop_items)} zoom crops -> {out_png}")

    print(
        f"\nSUMMARY: {len(cdxmls)} figures, {total_c} curved + {total_s} straight arrows "
        f"({total_c + total_s} total), {total_lp} LP bisector-checked | total_violations={total_hits}"
    )
    return 0 if total_hits == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
