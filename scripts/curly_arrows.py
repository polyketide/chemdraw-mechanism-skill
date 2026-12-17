#!/usr/bin/env python3
"""curly_arrows -- where an electron-pushing arrow goes, and a ruler for the ones already drawn.

Why this exists (2026-12-12, author: "the mechanism arrows must hide nothing, must not jar, must be
tidy, and the electron movement each one stands for must be plain"). Through v43 the skill drew a
curved arrow where it was told and looked at nothing around it:

    arrow_pushing.py   endpoints pulled back a FIXED 11 px along the straight chord, a bow whose
                       side and depth the caller guessed, no idea where a label or a bond was;
    cdxml_mechanism.curly()   tail, head, angle and side all supplied by the caller.

Ten textbook steps drawn that way and looked at (2026-12-12): arrows started INSIDE "HO" and "NH2",
ran through "O-" on the way to somewhere else, lay along the bond they came from, shrank to a bare
arrowhead between neighbouring atoms, and two steps with an explicit H (every proton transfer)
could not be drawn at all.

Two things live here, on ONE geometry so that what is drawn and what is checked cannot disagree:

    place()   tail, head, arc and side of each arrow, chosen among candidates by what they would
              hit. The arc angles and the preference among them are the AUTHOR'S, measured on 732
              curved arrows in the author's own ChemDraw files (2026-12-12):
                  chord < 1.1 bond lengths    180 deg  (330 of 483)
                  1.1 - 2.5 bond lengths      120 deg  (113 of 207), then 90
                  > 2.5 bond lengths           90 deg  (24 of 42)
              and so are the arrowhead (800/700/200, all but 8 of them) and the lone pair
              (8.3 pt from the atom, median of 747).
    audit()   the same measurements on ANY CDXML that has curved arrows -- this tool's or a
              hand-drawn one: an arrow over a label, across a bond or another arrow, a tail or a
              head that touches nothing, an arrow that is all head, mixed heads on one page.

    v45: an S-shaped arrow (two circular lobes as Bezier segments, drawn by ChemDraw as a pen-tool
    <curve> with its own head) where every arc crosses something or goes the long way round; the
    ruler reads those curves too (`read_curve`). See S_TANGENTS for what ChemDraw does with them.

What is geometry and what is chemistry
    where the tail and head SIT, which way the arc bows, how far it stays from ink  -> here
    WHICH electrons move, from what to what                                          -> the caller
`place()` never moves an arrow to another atom or bond. It draws the arrow it is given, clearly.

Standard library only.

CLI
    curly_arrows.py --selftest
    curly_arrows.py --audit FILE.cdxml [...] [--json OUT]     # numbers only, never the drawing
"""
import argparse
import copy
import json
import math
import os
import sys
import xml.etree.ElementTree as ET

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cdxml_mechanism as M  # noqa: E402

BL = 14.4                    # ACS Document 1996 bond length, pt
LINE_W = 0.6
HEAD_LEN = 4.8               # HeadSize 800 = 8 x the line width (measured on a render, 2026-12-12)
# ArrowheadWidth is the HALF-width in % of the line width: 200 -> 1.2 pt (2.4 pt across). Read off ChemDraw's own
# vector PDF of 60 curved arrows (o-arrows, 2026-12-12): half-width median 1.21 for 200, 1.49 for 248. Was 1.3.
# (On a curve ChemDraw draws the whole head about 5 % smaller than HeadSize says: 800 -> 4.57 pt along the axis.)
HEAD_HALF_W = 1.2
LP_DIST = 8.3                # lone pair: centre to atom centre, the author's median (n = 747)
LP_HALF = 2.2                # the two dots sit LP_HALF either side of the centre (author: 4.4 pt apart)
MIN_ARC = 2.6 * HEAD_LEN     # shorter than this an arrow is an arrowhead with a stub
ANGLES = (60, 90, 120, 150, 180, 210, 245, 270)

# which arc for which chord -- the author's own choices (see the module docstring); cost 0 = the
# author's usual one. Rows: upper bound of the VISIBLE chord in bond lengths.
ANGLE_PRIOR = (
    (0.7, {180: 0, 210: 0.5, 245: 1, 270: 1.5, 150: 1.5, 120: 3, 90: 4, 60: 6}),
    (1.1, {180: 0, 150: 1, 120: 1.5, 90: 2, 210: 1.5, 245: 3, 270: 4, 60: 4}),
    (1.6, {120: 0, 150: 0.5, 180: 0.7, 90: 1, 60: 3, 210: 3, 245: 5, 270: 6}),
    (2.5, {120: 0, 90: 0.5, 150: 1.5, 60: 1.5, 180: 3, 210: 6, 245: 6, 270: 6}),
    (1e9, {90: 0, 60: 0.7, 120: 1, 150: 2.5, 180: 4, 210: 8, 245: 8, 270: 8}),
)
LONE_PAIR_ELEMENTS = {"7", "8", "9", "15", "16", "17", "33", "35", "53"}

# v45: two house styles. "author" = the author's own ChemDraw files (above; the default, for the author's
# figures). "circled" = the circled-charge curved-arrow geometric preset, calibrated on classic vector
# PDF twice and independently on 2026-12-12 (a parallel window: 2,550 curved arrows; this skill: 2,566;
# per-bin medians 5-7.4 degrees apart, the two used different turn measures): the book's arcs turn about
# 148 deg below 0.8 bond lengths, 132 at 0.8-1.1, 118 at 1.1-1.6, 112 beyond; an anion's arrow leaves its
# CIRCLED charge, with no lone-pair dots (dots only on a neutral atom whose pair moves); circled +/-;
# a slightly larger head. Units of the prior: as above (x3 in the score).
#
# o-arrows (2026-12-12): the prior is in AngularSize, which is NOT the turn a reader sees. ChemDraw lays a
# curved head along the chord from its notch (on the circle) to its tip, so the head points
# asin(c / 2r) less far round than the arc's end (read off ChemDraw's own vector PDF of 60 test arcs: head
# axis on that chord to 0.0 deg; c = 3.85 pt median, 3.78-4.08, for 833/671/248, smaller in proportion on
# arcs under ~11.9 pt). The first cut used the book's turns themselves as AngularSize, and its arrows came
# out 20-38 deg flatter than the book's at 130-145 deg. Now: for each of the book's 2,326 single-curvature
# arrows (2,316 could be matched), the AngularSize whose ChemDraw drawing between the same tail and tip
# shows the book's turn (head axis against first tangent; the book's own head continues its shaft to
# 0.1 deg), as a median per tail-to-TIP chord in bond lengths -- the planner's own key (`chord_bl`). That
# AngularSize falls steadily with the chord (189 below 0.4 bond lengths, 118 beyond 1.4), so the rows are
# narrower than the old four:
#     chord <  0.5  0.6  0.7  0.8  0.9  1.1  1.25  1.4  beyond
#     arc    185  180  170  160  155  145  135   125  120     (n 262 492 411 313 111 258 136 71 262)
# Drawn this way, the book's arrows would turn as the book's do to a median -0.5 deg (IQR -5.2..+5.1; the
# first cut: -23.5). The cost of another angle grows with its distance from the row's own, as before
# (0.3 at 5 deg, 0.5 at 10, then +0.1 per deg). One circle cannot match the book's turn AND its bulge
# (the book's shafts bulge like 166-204 deg circles); the turn is what is matched.
CIRCLE_R = 3.6                # a circled charge's radius (circled-charge preset: 7.15 pt across)
CIRCLED_TURN = ((0.5, 185), (0.6, 180), (0.7, 170), (0.8, 160), (0.9, 155), (1.1, 145), (1.25, 135), (1.4, 125), (1e9, 120))
CIRCLED_ANGLES = (90, 100, 110, 120, 125, 135, 145, 155, 160, 170, 180, 185, 195, 210)


def _turn_cost(d):
    d = abs(d)
    return round(0.06 * d if d <= 5 else 0.3 + 0.04 * (d - 5) if d <= 10 else 0.5 + 0.1 * (d - 10), 2)


CIRCLED_PRIOR = tuple((lim, {a: _turn_cost(a - x0) for a in CIRCLED_ANGLES}) for lim, x0 in CIRCLED_TURN)
# lp_dist / lp_half: a lone pair's centre from its atom (above or below) and half the distance between its dots.
# circled-charge preset, calibrated on reference vectors (o-arrows, 2026-12-12): dots 3.73 pt apart (591 pairs, IQR 3.71-3.74), the pair
# 7.0 pt from the centre of its letter (566 pairs, IQR 6.4-7.7). The author's: 4.4 and 8.3 (above).
# tail_gap: how far a tail on a single / double bond starts from the bond's midpoint. The book's tails start
# 1.85 pt from the midpoint of a single bond line (498 arrows, IQR 1.49-2.31); on a double bond 1.83 pt from the
# NEARER line, and which side ChemDraw puts the second line on is not in its file, so a double bond keeps 3.9.
# min_arc_heads: below this many head lengths an arc costs "short". The book draws its short arrows (tail-to-tip
# under 0.8 bond lengths) with arcs of 13.0 pt (median; P25 11.8, P10 10.8 pt, as the matched ChemDraw circle):
# at the author's 2.6 heads (13 pt) half of them would be "short", and the cost-0 arc lost to a 190 deg one.
STYLES = {
    "author": dict(angles=ANGLES, prior=ANGLE_PRIOR, head=("800", "700", "200"), head_len=4.8, head_half_w=1.2,
                   anion_lone_pair=True, circled=False, lp_dist=8.3, lp_half=2.2, tail_gap=(2.4, 3.9), min_arc_heads=2.6),
    "circled": dict(angles=CIRCLED_ANGLES, prior=CIRCLED_PRIOR,
                     head=("833", "671", "248"), head_len=5.0, head_half_w=1.49, anion_lone_pair=False, circled=True,
                     lp_dist=7.0, lp_half=1.865, tail_gap=(1.85, 3.9), min_arc_heads=2.2),
}
TAIL_GAP = STYLES["author"]["tail_gap"]
STYLE = "author"

# v47 (R11): ChemDraw sizes an <arrow> head in % of the LINE WIDTH it is drawn with, not in points: 800 is
# 4.8 pt at 0.60 pt and 9.5 pt at 1.19 pt (the same 1000/875/250 straight head was read as 5.0 x 2.9 pt at
# 0.60 pt, n = 54, and 10.3 x 5.5 pt at 1.19 pt, n = 66). The STYLES numbers above are written for 0.60 pt; in a
# document with thicker lines the same numbers draw a head so long that a short arrow is all head. So the
# numbers WRITTEN are scaled by 0.60 / line width and the head DRAWN keeps its 0.60 pt size (4.8 x 2.4 pt, or
# circled-charge preset's 5.0 x 3.0 pt) -- which is also why the planner's HEAD_LEN / HEAD_HALF_W, in points, need no change.
# At 0.60 pt the numbers are the STYLES strings themselves, untouched. An S-shaped arrow is a <curve>, whose
# head ChemDraw sizes from the curve's own line width whatever the numbers say: it still grows with the line.
HEAD_OVERRIDE = {}            # style -> (HeadSize, ArrowheadCenterSize, ArrowheadWidth): see `set_head`


def head_numbers(style=None, line_w=None):
    """(HeadSize, ArrowheadCenterSize, ArrowheadWidth), as the strings to write, of a style's curved arrow in a
    document drawn with `line_w` pt lines (None = 0.60): the style's own numbers, or its `set_head` override,
    times 0.60 / line_w, so that the head ChemDraw draws stays the size it has at 0.60 pt."""
    name = style or STYLE
    return _scaled_head(HEAD_OVERRIDE.get(name) or STYLES[name]["head"], line_w)


def _scaled_head(base, line_w=None):
    lw = LINE_W if not line_w else float(line_w)
    if lw <= 0 or abs(lw - LINE_W) < 0.005:
        return tuple(base)
    return tuple(str(max(1, int(round(int(v) * LINE_W / lw)))) for v in base)


def set_head(style, head=None):
    """Opt-in (v47), for drawing candidates: give `style`'s curved arrows another head. None (the default
    everywhere) puts the style's own numbers back. `head` is a HeadSize (800, "800") -- the notch then stays at
    the same fraction of the head's length (ArrowheadCenterSize scaled with it) and the width is kept -- or all
    three numbers ("800/644/248", or a sequence of three), written for 0.60 pt lines. Only the numbers written
    change: the planner places the arrows with the style's own head, so candidates differ in the head alone.
    -> the three strings in force."""
    if style not in STYLES:
        raise ValueError(f"style {style!r}: one of {', '.join(STYLES)}")
    if head is None or head == "":
        HEAD_OVERRIDE.pop(style, None)
        return STYLES[style]["head"]
    parts = [p for p in str(head).replace(",", "/").split("/")] if isinstance(head, (str, int, float)) else list(head)
    try:
        nums = [int(round(float(p))) for p in parts]
    except (TypeError, ValueError):
        raise ValueError(f"head {head!r}: a HeadSize, or HeadSize/ArrowheadCenterSize/ArrowheadWidth")
    b = [int(v) for v in STYLES[style]["head"]]
    if len(nums) == 1:
        nums = [nums[0], int(round(b[1] * nums[0] / b[0])), b[2]]
    if len(nums) != 3 or not all(50 <= n <= 5000 for n in nums) or nums[1] > nums[0]:
        raise ValueError(f"head {head!r}: a HeadSize, or HeadSize/ArrowheadCenterSize/ArrowheadWidth "
                         "(each 50-5000, the centre no longer than the head)")
    HEAD_OVERRIDE[style] = tuple(str(n) for n in nums)
    return HEAD_OVERRIDE[style]


# S-shaped arrows (two circular lobes, one each side of the line from tail to head). circled-charge preset draws about
# 9 % of his curved arrows that way, to go round a crowded centre; an arc bows to ONE side along its whole
# length and cannot. Used only when the best arc crosses a bond, a label or another arrow, or goes the
# long way round (beyond a half circle over more than 1.1 bond lengths), and an S does better (`_s_pass`).
#
# What ChemDraw 22 accepts, measured 2026-12-12 by sending candidate CDXML through chemdraw_render and
# reading what it saved and drew (PDF at 2400 dpi):
#   * an <arrow> cannot follow a Bezier: its CurvePoints are dropped and it is drawn STRAIGHT;
#   * a <curve> (the pen tool's object) with ArrowheadHead="Full" | "HalfLeft" | "HalfRight" and
#     ArrowheadType="Solid" is kept as ONE object with its head (ChemDraw adds CurveType 8 / 32 itself);
#     CurvePoints are triples (handle in, anchor, handle out) per anchor;
#   * its head IGNORES HeadSize / ArrowheadCenterSize / ArrowheadWidth (five settings, one shape) and scales
#     with the curve's LineWidth (0.3 / 0.6 / 1.0 pt): the tip lies 6.67 x LineWidth BEYOND the last anchor
#     along the end tangent, the head is 7.83 x LineWidth long and 5.05 x LineWidth wide -- 4.0, 4.7 and
#     3.0 pt at 0.6 pt (an <arrow> 800/700/200 head: 4.75 x 2.5 pt; circled-charge preset's: 5.0 x 3.0 pt);
#   * "HalfLeft" puts the barb on the left of the direction of travel (screen), as on an arc.
CURVE_TIP_LW, CURVE_HEAD_LW, CURVE_HALF_W_LW = 6.67, 7.83, 2.52
# departure and arrival angles (degrees from the tail -> head line, both turned to the same side, which is
# what makes the curve an S), and what an S costs in the units of the arc prior (x3 in the score)
S_TANGENTS = ((30, 20), (30, 40), (50, 20), (50, 40), (50, 60), (70, 40), (70, 60))
S_PRIOR = 4.0


def set_style(name):
    """Switch the house style for everything placed afterwards. -> the style dict."""
    global STYLE, ANGLES, ANGLE_PRIOR, HEAD_LEN, HEAD_HALF_W, MIN_ARC, LP_DIST, LP_HALF, TAIL_GAP
    if name not in STYLES:
        raise ValueError(f"style {name!r}: one of {', '.join(STYLES)}")
    st = STYLES[name]
    STYLE, ANGLES, ANGLE_PRIOR = name, st["angles"], st["prior"]
    HEAD_LEN, HEAD_HALF_W = st["head_len"], st["head_half_w"]
    LP_DIST, LP_HALF, TAIL_GAP = st["lp_dist"], st["lp_half"], st["tail_gap"]
    MIN_ARC = st["min_arc_heads"] * HEAD_LEN
    return st


# ----------------------------------------------------------------------------- small geometry
def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def _unit(v):
    d = math.hypot(v[0], v[1])
    return (v[0] / d, v[1] / d) if d > 1e-9 else (0.0, 0.0)


def _dist(a, b):
    return math.hypot(a[0] - b[0], a[1] - b[1])


def box_dist(box, p):
    """Distance from p to an axis-aligned box; 0 inside."""
    dx = max(box[0] - p[0], 0.0, p[0] - box[2])
    dy = max(box[1] - p[1], 0.0, p[1] - box[3])
    return math.hypot(dx, dy)


def in_box(box, p, grow=0.0):
    return box[0] - grow <= p[0] <= box[2] + grow and box[1] - grow <= p[1] <= box[3] + grow


def seg_dist(a, b, p):
    vx, vy = b[0] - a[0], b[1] - a[1]
    L2 = vx * vx + vy * vy
    t = 0.0 if L2 < 1e-12 else max(0.0, min(1.0, ((p[0] - a[0]) * vx + (p[1] - a[1]) * vy) / L2))
    return math.hypot(p[0] - a[0] - t * vx, p[1] - a[1] - t * vy)


def seg_cross(a, b, c, d):
    """Do the open segments ab and cd cross?"""
    def o(p, q, r):
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    o1, o2, o3, o4 = o(a, b, c), o(a, b, d), o(c, d, a), o(c, d, b)
    return (o1 * o2 < 0) and (o3 * o4 < 0)


def poly_len(pts):
    return sum(_dist(pts[i], pts[i + 1]) for i in range(len(pts) - 1))


def poly_crossings(p, q):
    return sum(1 for i in range(len(p) - 1) for j in range(len(q) - 1) if seg_cross(p[i], p[i + 1], q[j], q[j + 1]))


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def _cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def _rot(v, deg):
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return (v[0] * c - v[1] * s, v[0] * s + v[1] * c)


def bezier_points(p0, p1, p2, p3, step=0.5):
    """A cubic Bezier as a polyline, about one point every `step` pt, p0 first."""
    est = _dist(p0, p1) + _dist(p1, p2) + _dist(p2, p3)
    n = max(8, int(est / step))
    out = []
    for k in range(n + 1):
        t = k / n
        u = 1.0 - t
        a, b, c, d = u * u * u, 3 * u * u * t, 3 * u * t * t, t * t * t
        out.append((a * p0[0] + b * p1[0] + c * p2[0] + d * p3[0], a * p0[1] + b * p1[1] + c * p2[1] + d * p3[1]))
    return out


def _arc_cubic(p0, t0, p1):
    """The circular arc that leaves p0 along the unit vector t0 and ends at p1, as one cubic Bezier.
    -> (handle 1, handle 2, end tangent, signed turn in degrees; + = clockwise as seen) or None."""
    ch = _sub(p1, p0)
    L = math.hypot(ch[0], ch[1])
    if L < 1e-6:
        return None
    u = (ch[0] / L, ch[1] / L)
    half = math.atan2(_cross(t0, u), _dot(t0, u))      # the chord halves the turn of a circular arc
    if abs(half) < 1e-6:
        return (p0[0] + t0[0] * L / 3.0, p0[1] + t0[1] * L / 3.0), (p1[0] - t0[0] * L / 3.0, p1[1] - t0[1] * L / 3.0), t0, 0.0
    phi = 2.0 * half
    r = L / (2.0 * math.sin(abs(half)))
    h = 4.0 / 3.0 * math.tan(abs(phi) / 4.0) * r
    t1 = _rot(t0, math.degrees(phi))
    return (p0[0] + h * t0[0], p0[1] + h * t0[1]), (p1[0] - h * t1[0], p1[1] - h * t1[1]), t1, math.degrees(phi)


def biarc(p0, t0, p1, t1):
    """Two circular arcs, p0 -> joint -> p1, tangent to t0 at p0 and to t1 at p1 and to each other at
    the joint (the equal-tangent-length construction). -> {"joint", "handles": [4 points], "turns":
    (deg, deg), "t_joint"} or None when no such pair exists."""
    v = _sub(p1, p0)
    a = 2.0 * (_dot(t0, t1) - 1.0)
    b = 2.0 * _dot(v, (t0[0] + t1[0], t0[1] + t1[1]))
    c = _dot(v, v)
    if abs(a) < 1e-9:
        if b <= 1e-9:
            return None
        d = c / b
    else:
        disc = b * b - 4.0 * a * c
        if disc < 0:
            return None
        d = (b - math.sqrt(disc)) / (2.0 * a)
    if d <= 1e-6:
        return None
    q1 = (p0[0] + d * t0[0], p0[1] + d * t0[1])
    q2 = (p1[0] - d * t1[0], p1[1] - d * t1[1])
    J = ((q1[0] + q2[0]) / 2.0, (q1[1] + q2[1]) / 2.0)
    r1 = _arc_cubic(p0, t0, J)
    if r1 is None:
        return None
    r2 = _arc_cubic(J, r1[2], p1)
    if r2 is None or _angle_between(r2[2], t1) > 0.5:
        return None
    return {"joint": J, "handles": [r1[0], r1[1], r2[0], r2[1]], "turns": (r1[3], r2[3]), "t_joint": r1[2]}


def s_geometry(T, H, depart, arrive, side, line_w=None):
    """An S-shaped arrow whose DRAWN tip is H: leaves T `depart` degrees off the line T -> H toward
    `side`, crosses that line, and arrives `arrive` degrees off it from the other side. The <curve>
    ends short of H because ChemDraw draws its head beyond the last anchor (CURVE_TIP_LW).
    -> {"curve_points": the 9 CDXML points, "shaft": polyline T -> last anchor, "end": last anchor,
        "t_out", "t_in", "turns"} or None when the two lobes do not make an S."""
    lw = LINE_W if line_w is None else line_w
    ch = _sub(H, T)
    L = math.hypot(ch[0], ch[1])
    if L < 1e-6:
        return None
    u = (ch[0] / L, ch[1] / L)
    n = (-u[1] * side, u[0] * side)
    t0 = _unit((math.cos(math.radians(depart)) * u[0] + math.sin(math.radians(depart)) * n[0],
                math.cos(math.radians(depart)) * u[1] + math.sin(math.radians(depart)) * n[1]))
    t1 = _unit((math.cos(math.radians(arrive)) * u[0] + math.sin(math.radians(arrive)) * n[0],
                math.cos(math.radians(arrive)) * u[1] + math.sin(math.radians(arrive)) * n[1]))
    tip = CURVE_TIP_LW * lw
    E = (H[0] - tip * t1[0], H[1] - tip * t1[1])
    if _dist(T, E) < 3.0:
        return None
    ba = biarc(T, t0, E, t1)
    if ba is None:
        return None
    a1, a2 = ba["turns"]
    # an S: the two lobes turn opposite ways, each visibly, neither into a loop
    if a1 * a2 >= 0 or min(abs(a1), abs(a2)) < 12.0 or max(abs(a1), abs(a2)) > 160.0:
        return None
    J = ba["joint"]
    c1, c2, c3, c4 = ba["handles"]
    shaft = bezier_points(T, c1, c2, J) + bezier_points(J, c3, c4, E)[1:]
    return {"curve_points": [T, T, c1, c2, J, c3, c4, E, E], "shaft": shaft, "end": E, "t_out": t0, "t_in": t1,
            "turns": (a1, a2), "joint": J, "line_w": lw}


def thin(pts, step=1.0):
    out, acc = [pts[0]], 0.0
    for i in range(1, len(pts)):
        acc += _dist(pts[i - 1], pts[i])
        if acc >= step:
            out.append(pts[i])
            acc = 0.0
    if out[-1] != pts[-1]:
        out.append(pts[-1])
    return out


# ----------------------------------------------------------------------------- the scene
class Scene:
    """What an arrow can hit: atoms (with the box of their label, if they have one), bonds, loose
    texts, charge and lone-pair symbols, and the arrows already there."""

    def __init__(self):
        self.atoms = {}          # key -> {"p": (x, y), "box": (x0, y0, x1, y1) or None, "el": str, "charge": int}
        self.bonds = []          # {"a": key, "b": key, "order": int}
        self.texts = []          # boxes of texts that are not atom labels
        self.symbols = []        # {"kind": "LonePair"|"Minus"|..., "box": (...)}
        self.arrows = []         # the <arrow> elements
        self.bl = BL
        self.line_w = LINE_W

    def bonds_of(self, key):
        return [b for b in self.bonds if key in (b["a"], b["b"])]

    def bond(self, i, j):
        for b in self.bonds:
            if {b["a"], b["b"]} == {i, j}:
                return b
        return None

    def bond_dirs(self, key):
        p = self.atoms[key]["p"]
        return [_unit(_sub(self.atoms[b["b"] if b["a"] == key else b["a"]]["p"], p)) for b in self.bonds_of(key)]

    def label_sides(self, key):
        """Which horizontal sides of an atom are taken by the rest of its own label."""
        a = self.atoms[key]
        g, box = a.get("g", a["p"]), a["box"]
        if not box:
            return []
        return [d for d, far in (((1.0, 0.0), box[2] - g[0]), ((-1.0, 0.0), g[0] - box[0])) if far > 6.5]

    def free_direction(self, key, label_aware=False):
        """The bisector of the widest gap between an atom's bonds. For an atom with no bond: the side
        its own label leaves free ("HO", "H2O": the right), else None. `label_aware` (asked for the
        SOURCE of an arrow, whose lone pair has to sit there): if the label runs that way ("NH2"),
        the nearest free compass direction instead."""
        dirs = self.bond_dirs(key)
        taken = self.label_sides(key)
        if not dirs:
            return (-taken[0][0], 0.0) if len(taken) == 1 else None
        d = self._bisector(key, dirs)
        if label_aware and any(_angle_between(d, t) < 50.0 for t in taken):
            free = [c for c in ((0.0, -1.0), (0.0, 1.0), (1.0, 0.0), (-1.0, 0.0))
                    if c not in taken and all(_angle_between(c, bd) >= 35.0 for bd in dirs)]
            if free:
                d = max(free, key=lambda c: c[0] * d[0] + c[1] * d[1])
        return d

    def _bisector(self, key, dirs):
        if len(dirs) == 1:
            return (-dirs[0][0], -dirs[0][1])
        nb = [b["b"] if b["a"] == key else b["a"] for b in self.bonds_of(key)]
        ang = sorted((math.atan2(d[1], d[0]), self.atoms[k]["box"] is not None) for d, k in zip(dirs, nb))
        best = None
        for i, (a, la) in enumerate(ang):
            b, lb = ang[(i + 1) % len(ang)]
            b += 2 * math.pi if i == len(ang) - 1 else 0.0
            worth = (b - a) - 0.35 * (la + lb)          # a gap between two labels is a narrower door
            if best is None or worth > best[0] + 1e-9:
                best = (worth, (a + b) / 2.0)
        return (math.cos(best[1]), math.sin(best[1]))


def _norm_box(v):
    return (min(v[0], v[2]), min(v[1], v[3]), max(v[0], v[2]), max(v[1], v[3]))


def estimate_label_box(p, text, size=10.0, justify="Left"):
    """The box of an atom label that carries none (a generator's file). Generous: 0.62 em per
    character, the first (Left) or last (Right) character centred on the atom."""
    n = max(1, len(text))
    w, h, half = 0.62 * size * n, 0.78 * size, 0.34 * size
    if justify == "Right":
        x1 = p[0] + half
        x0 = x1 - w
    elif justify == "Center":
        x0, x1 = p[0] - w / 2.0, p[0] + w / 2.0
    else:
        x0 = p[0] - half
        x1 = x0 + w
    return (x0, p[1] - h / 2.0, x1, p[1] + h / 2.0)


SYMBOL = {"1": "H", "5": "B", "6": "C", "7": "N", "8": "O", "9": "F", "14": "Si", "15": "P", "16": "S", "17": "Cl",
          "34": "Se", "35": "Br", "53": "I"}
# Arial advance widths, em (subscripts are set at 75 %)
_ADV = {"H": .722, "O": .778, "C": .722, "N": .722, "S": .667, "P": .667, "F": .611, "B": .667, "I": .278,
        "r": .333, "l": .222, "i": .222, "e": .556}


def glyph_centre(p, box, runs, element):
    """Where the LETTER of the atom is inside its label. For a bonded atom ChemDraw sets the label
    so that this is the atom position. For an atom with no bond it does not: the position is under
    the FIRST letter, so in "HO" and "H2O" the atom position is under the H (measured 2026-12-12:
    the lone pair of hydroxide and of water was drawn on the H). runs: [(text, is_subscript)]."""
    sym = SYMBOL.get(element)
    if not sym or not box:
        return p
    widths, at = [], None
    flat = [(ch, sub) for text, sub in runs for ch in text]
    i = 0
    while i < len(flat):
        ch, sub = flat[i]
        w = _ADV.get(ch, .556) * (0.75 if sub or ch.isdigit() else 1.0)
        if at is None and not sub and "".join(c for c, _ in flat[i:i + len(sym)]) == sym \
                and not (len(sym) == 1 and i + 1 < len(flat) and flat[i + 1][0].islower()):
            w = sum(_ADV.get(c, .556) for c, _ in flat[i:i + len(sym)])
            at = (sum(widths), w)
            widths.append(w)
            i += len(sym)
            continue
        widths.append(w)
        i += 1
    total = sum(widths)
    if at is None or total <= 0:
        return p
    x = box[0] + (at[0] + at[1] / 2.0) / total * (box[2] - box[0])
    return (x, p[1]) if abs(x - p[0]) > 2.0 else p


def scene_from_cdxml(root):
    """A Scene from a parsed CDXML document (ChemDraw's or a generator's)."""
    sc = Scene()
    drawn = []

    def fragment(frag):
        for n in frag.findall("n"):
            if not n.get("p") or n.get("NodeType") == "ExternalConnectionPoint":
                continue
            p = tuple(float(q) for q in n.get("p").split()[:2])
            t = n.find("t")
            box = None
            if t is not None:
                text = "".join((s.text or "") for s in t.iter("s")).strip()
                if t.get("BoundingBox"):
                    box = _norm_box([float(q) for q in t.get("BoundingBox").split()])
                elif text:
                    s0 = t.find("s")
                    size = float(s0.get("size")) if s0 is not None and s0.get("size") else 10.0
                    box = estimate_label_box(p, text, size, t.get("LabelJustification") or "Left")
            el = n.get("Element") or "6"
            runs = [((s_.text or ""), s_.get("face") == "32") for s_ in t.iter("s")] if t is not None else []
            sc.atoms[n.get("id")] = {"p": p, "g": p, "box": box, "el": el, "charge": int(float(n.get("Charge") or 0)),
                                     "runs": runs}
        for b in frag.findall("b"):
            if b.get("B") in sc.atoms and b.get("E") in sc.atoms:
                o = b.get("Order") or "1"
                sc.bonds.append({"a": b.get("B"), "b": b.get("E"), "order": {"1.5": 2}.get(o, int(float(o)) if o.replace(".", "").isdigit() else 1)})
                drawn.append(_dist(sc.atoms[b.get("B")]["p"], sc.atoms[b.get("E")]["p"]))
        for g in frag.findall("graphic"):
            symbol(g)
        # Only for an atom with NO bond: ChemDraw stores "CH3" and may draw "H3C", so the order of
        # the letters in the file is not their order on the page -- but for a bonded atom it sets the
        # label so that the atom's letter is on the atom position, and nothing needs finding.
        bonded = {k for b in sc.bonds for k in (b["a"], b["b"])}
        for n in frag.findall("n"):
            a = sc.atoms.get(n.get("id"))
            if a and a["box"] and n.get("id") not in bonded:
                a["g"] = glyph_centre(a["p"], a["box"], a["runs"], a["el"])

    def symbol(g):
        if g.get("GraphicType") == "Symbol" and g.get("BoundingBox"):
            v = [float(q) for q in g.get("BoundingBox").split()]
            if g.get("SymbolType") == "LonePair":
                box = _norm_box(v)                      # the two dots are the two ends
            else:
                # a charge or radical symbol is drawn AT the first point; the second only gives its
                # size (measured on a render, 2026-12-12); a circled one is wider
                r = CIRCLE_R if (g.get("SymbolType") or "").startswith("Circle") else 2.2
                box = (v[0] - r, v[1] - r, v[0] + r, v[1] + r)
            rep = g.find("represent")          # the atom ChemDraw tied the symbol to (o-arrows: the ruler reads it)
            sc.symbols.append({"kind": g.get("SymbolType"), "box": box, "of": rep.get("object") if rep is not None else None})

    def walk(elem):
        for c in elem:
            if c.tag == "fragment":
                fragment(c)
            elif c.tag in ("group", "page"):
                walk(c)
            elif c.tag == "t" and c.get("BoundingBox"):
                sc.texts.append(_norm_box([float(q) for q in c.get("BoundingBox").split()]))
            elif c.tag == "arrow":
                sc.arrows.append(c)
            elif c.tag == "curve" and curve_head(c):
                sc.arrows.append(c)              # a pen-tool curve with an arrowhead: an S-shaped arrow
            elif c.tag == "graphic":
                symbol(c)

    walk(root)
    if drawn:
        sc.bl = sorted(drawn)[len(drawn) // 2]
    if root.get("LineWidth"):
        sc.line_w = float(root.get("LineWidth"))
    return sc


def curve_head(elem):
    """Which end of a <curve> carries an arrowhead: "end", "start", "both" or None. ChemDraw writes
    ArrowheadHead / ArrowheadTail; older files only the CurveType bits (8 / 32 end, 16 / 64 start)."""
    try:
        ct = int(float(elem.get("CurveType") or 0))
    except ValueError:
        ct = 0
    end = (elem.get("ArrowheadHead") or "None") != "None" or bool(ct & 0x28)
    start = (elem.get("ArrowheadTail") or "None") != "None" or bool(ct & 0x50)
    if elem.get("Closed") == "yes" or ct & 0x1:
        return None
    return "both" if end and start else "end" if end else "start" if start else None


def load_scene(path):
    text = open(path, encoding="utf-8", errors="replace").read()
    return scene_from_cdxml(ET.fromstring(text[text.index("<CDXML"):]))


# ----------------------------------------------------------------------------- anchors
def _forming_point(sc, i, j, source, kind="2e"):
    """Where the head of an arrow that FORMS the bond i-j points. v45, from drawing biosynthetic steps
    (2026-12-12): the midpoint is right only when neither atom is where the electrons come from.

    - One of i, j is in the arrow's source (the migrating group of a 1,2-shift, the nucleophilic carbon
      of an enol): the head goes toward the OTHER atom, the destination.
    - i and j share a neighbour (a 1,2-shift of H, alkyl or aryl to a cation): the midpoint of i-j lies
      next to the shared atom itself, and an arrow drawn there reads as going nowhere (seen on a
      methyl shift). The head goes along the bond shared atom -> destination, 62 % of the way.
    - Otherwise (two species meeting): toward the destination, stopping 6 pt short of it (or 28 % of
      the gap when that is shorter).
    - v46: a FISHHOOK (kind "1e") brings ONE electron to the new bond, and its partner fishhook brings
      the other: both heads go to the middle of the bond that forms, where the two electrons pair.
      Through v45 the rule above sent the fishhook of a radical toward the far atom and its partner
      toward the near one: in an H-atom abstraction (2026-12-12) the two heads ended at the O and at the
      H, a whole bond length apart, and the picture read as two separate electron moves.
    -> (point, destination key or None)."""
    pi, pj = sc.atoms[i]["p"], sc.atoms[j]["p"]
    mid = ((pi[0] + pj[0]) / 2.0, (pi[1] + pj[1]) / 2.0)
    if kind == "1e":
        return mid, None
    src = set(str(v) for v in (source or {}).get("bond", []) or ([source["atom"]] if source and "atom" in source else []))
    if (i in src) == (j in src):
        return mid, None
    mover, dest = (i, j) if i in src else (j, i)
    nb = lambda k: {b["b"] if b["a"] == k else b["a"] for b in sc.bonds if k in (b["a"], b["b"])}
    common = nb(mover) & nb(dest)
    pd = sc.atoms[dest]["p"]
    if common:
        pc = sc.atoms[sorted(common)[0]]["p"]
        return (pc[0] + 0.62 * (pd[0] - pc[0]), pc[1] + 0.62 * (pd[1] - pc[1])), dest
    pm = sc.atoms[mover]["p"]
    d = _dist(pm, pd)
    if d <= 1e-6:
        return pd, dest
    # the author's heads stop about 5.5 pt from the atom they name (measured on 3,458 arrows); a fixed
    # fraction of a long gap left the head 10 pt short, beside a neighbour of the target (2026-12-12)
    back = min(0.28 * d, 6.0)
    return (pd[0] + back * (pm[0] - pd[0]) / d, pd[1] + back * (pm[1] - pd[1]) / d), dest


def _anchor(sc, spec, role, source=None, kind="2e"):
    """What one end of an arrow touches. spec: {"atom": i} | {"bond": [i, j]} | {"between": [i, j]}.
    A "bond" between two atoms that are NOT bonded is the place a new bond forms: "between".
    `source`: the other end's spec, for a "between" head (see `_forming_point`); `kind`: "1e" for a
    fishhook."""
    if "atom" in spec and role == "from" and spec.get("from_dot"):
        # v46: a radical's fishhook leaves its dot (the single electron that moves), ~1 pt out
        k = str(spec["atom"])
        dpt = tuple(spec["from_dot"])
        return {"kind": "dot", "pt": dpt, "zone": lambda p, c=dpt: _dist(c, p) - DOT_R, "gap": 1.0, "atoms": [k],
                "labelled": False, "avoid": [], "cone": 0.0, "dest": None}
    if "atom" in spec and role == "from" and spec.get("from_charge"):
        # v45 (circled-charge preset): an anion's arrow leaves the edge of its circled charge, ~2 pt out
        k = str(spec["atom"])
        cpt = tuple(spec["from_charge"])
        return {"kind": "charge", "pt": cpt, "zone": lambda p, c=cpt: _dist(c, p) - CIRCLE_R, "gap": 2.0, "atoms": [k],
                "labelled": False, "avoid": [], "cone": 0.0, "dest": None}
    if "atom" in spec:
        k = str(spec["atom"])
        a = sc.atoms[k]
        gap = 1.6 if a["box"] else 3.0
        if a["box"]:
            def zone(p, box=a["box"]):
                return box_dist(box, p)
        else:
            def zone(p, c=a["p"]):
                return _dist(c, p)
        return {"kind": "atom", "pt": a.get("g", a["p"]), "zone": zone, "gap": gap, "atoms": [k], "labelled": a["box"] is not None,
                "avoid": sc.bond_dirs(k), "cone": 28.0, "dest": k}
    key = "bond" if "bond" in spec else "between"
    i, j = (str(v) for v in spec[key])
    pi, pj = sc.atoms[i]["p"], sc.atoms[j]["p"]
    mid = ((pi[0] + pj[0]) / 2.0, (pi[1] + pj[1]) / 2.0)
    b = sc.bond(i, j)
    if key == "between" or b is None:
        pt, dest = (_forming_point(sc, i, j, source, kind) if role == "to" else (mid, None))
        if dest is not None and sc.atoms[dest]["box"]:
            box = sc.atoms[dest]["box"]
            return {"kind": "between", "pt": pt, "zone": lambda p, box=box, pt=pt: min(_dist(pt, p) + 3.0, box_dist(box, p)),
                    "gap": 1.6, "atoms": [i, j], "labelled": False, "avoid": [], "cone": 0.0, "dest": dest}
        return {"kind": "between", "pt": pt, "zone": lambda p, pt=pt: _dist(pt, p), "gap": 1.2, "atoms": [i, j],
                "labelled": False, "avoid": [], "cone": 0.0, "dest": dest}
    axis = _unit(_sub(pj, pi))
    # a double bond's second line is 2.6 pt off the first; a TAIL keeps the style's gap (circled-charge preset: closer)
    r = (TAIL_GAP if role == "from" else (2.4, 3.9))[0 if b["order"] == 1 else 1]
    return {"kind": "bond", "pt": mid, "zone": lambda p: _dist(mid, p), "gap": r, "atoms": [i, j], "labelled": False,
            "avoid": [axis, (-axis[0], -axis[1])], "cone": 35.0, "bond": b}


def _wants_lone_pair(sc, spec, opts):
    if "atom" not in spec or spec.get("lone_pair") is False or not opts.get("lone_pairs", True):
        return False
    a = sc.atoms[str(spec["atom"])]
    if spec.get("lone_pair") is True:
        return True
    if a["charge"] < 0 and not STYLES[STYLE]["anion_lone_pair"]:
        return False                       # circled-charge preset: the arrow leaves the circled charge instead
    return a["el"] in LONE_PAIR_ELEMENTS or (a["el"] == "6" and a["charge"] < 0)


def _angle_between(u, v):
    d = max(-1.0, min(1.0, u[0] * v[0] + u[1] * v[1]))
    return math.degrees(math.acos(d))


# ----------------------------------------------------------------------------- one candidate arc
COMPASS = ((0.0, -1.0), (0.0, 1.0), (1.0, 0.0), (-1.0, 0.0))        # above, below, right, left (screen)


def _open_sides(sc, key, reach):
    """The compass directions around a labelled atom that hold neither a bond nor the rest of its
    own label ("HO": the H is to the left of the O, so left is taken). -> [(direction, distance)],
    the distance being where something `reach` pt clear of the label would sit."""
    a = sc.atoms[key]
    p, box = a.get("g", a["p"]), a["box"]
    out = []
    for d in COMPASS:
        if any(_angle_between(d, bd) < 35.0 for bd in sc.bond_dirs(key)):
            continue
        if box:
            edge = (box[2] - p[0]) if d[0] > 0 else (p[0] - box[0]) if d[0] < 0 else (box[3] - p[1]) if d[1] > 0 else (p[1] - box[1])
            if d[1] == 0 and edge > 6.5:                   # more label text on that side
                continue
            out.append((d, edge + reach))
        else:
            out.append((d, 3.0 + reach))
    return out


CHARGE_SITES = ((5.4, -5.5), (7.3, -7.4), (-5.4, -5.5), (-7.3, -7.4), (5.4, 5.5), (-5.4, 5.5),
                (0.0, -8.0), (0.0, 8.0), (8.5, 0.0), (-8.5, 0.0))


def small_rings(sc, max_size=8):
    """Rings of up to `max_size` atoms of a scene, as lists of atom keys (smallest ring through each
    bond). Used to keep a charge symbol out of the inside of a ring."""
    adj = {}
    for b in sc.bonds:
        adj.setdefault(b["a"], set()).add(b["b"])
        adj.setdefault(b["b"], set()).add(b["a"])
    rings = set()
    for b in sc.bonds:
        u, v = b["a"], b["b"]
        prev, frontier = {u: None}, [u]
        found = False
        while frontier and not found:
            nxt = []
            for x in frontier:
                for y in adj.get(x, ()):
                    if (x, y) in ((u, v),) or y in prev:
                        continue
                    prev[y] = x
                    if y == v:
                        found = True
                        break
                    nxt.append(y)
                if found:
                    break
            frontier = nxt
        if found:
            path, x = [], v
            while x is not None:
                path.append(x)
                x = prev[x]
            if 3 <= len(path) <= max_size:
                rings.add(tuple(sorted(path)) + ("|",) + tuple(path))
    return [list(r[r.index("|") + 1:]) for r in rings]


def _inside(poly, p):
    inside = False
    for i in range(len(poly)):
        (x1, y1), (x2, y2) = poly[i], poly[(i + 1) % len(poly)]
        if (y1 > p[1]) != (y2 > p[1]) and p[0] < (x2 - x1) * (p[1] - y1) / ((y2 - y1) or 1e-9) + x1:
            inside = not inside
    return inside


def charge_site(sc, key, extra=(), toward=None, loops=()):
    """Where the + or - of an atom is drawn as a symbol: upper right, where ChemDraw itself puts it
    (measured 2026-12-12: +5.4, -5.5 pt from the atom; the author's files: 338 upper right, 298
    upper left, 244 above), unless something is there. A charge written INSIDE the label ("N+")
    pushes the bond on that side out of sight: O=N(+)=O drawn in a line lost its second double bond
    that way. Straight above comes late: a minus exactly over an O reads as a macron.

    A site must be 3.2 pt clear of bonds, arrows and lone pairs (`extra`), and 5.5 pt clear of every
    OTHER atom's label -- seen 2026-12-12: the minus of an O(-) drawn 3 pt from a neighbouring "HO"
    read as HO(-).

    v45: never inside a ring (seen 2026-12-12: the plus of a pyridinium N drawn in the middle of the
    ring); a circled charge (circled-charge style) is wider, so it keeps 1.4 pt more room. `toward`: for a
    charge an arrow will LEAVE from (circled-charge preset), the first clear site at least a bond length away from
    that point wins, so the arrow has room to leave the circle.

    v46: `loops` -- the arcs of the arrows already placed. A site inside the region an arc closes with
    its chord is refused: a charge sitting in an arrow's loop reads as circled (seen 2026-12-12 on a
    protonated epoxide: the arc from the C-O bond onto "HO" went round the plus)."""
    a = sc.atoms[key]
    p = a.get("g", a["p"])
    best = None
    need = 3.2 + ((CIRCLE_R - 2.2) if STYLES[STYLE]["circled"] else 0.0)
    polys = [[sc.atoms[k]["p"] for k in r] for r in small_rings(sc) if key in r]
    ok = []
    # a second, wider ring of places when the near ones are all taken (a circled charge needs more room:
    # seen 2026-12-12 on a pyridinium N, whose circled plus landed on a ring bond)
    rings_of_sites = [1.0, 1.2] if STYLES[STYLE]["circled"] else [1.0]
    sites = []
    for wide in rings_of_sites:
        k = (1.0 if a["box"] else 0.8) * (1.3 if STYLES[STYLE]["circled"] else 1.0) * wide
        for dx, dy in CHARGE_SITES:
            over = bool(a["box"]) and ((dx < 0 and p[0] - a["box"][0] > 6.5) or (dx > 0 and a["box"][2] - p[0] > 6.5))
            sites.append(((p[0] + dx * k, p[1] + dy * k), wide, over))
        if wide == 1.0 and a["box"]:
            # v45: AFTER the end of a label that runs on past the atom ("NH", "OH", "NH2"): "NH(+)" and
            # "OH(-)" are the conventional readings, unlike a sign above or below the H. Through v45's first
            # cut every site on that side was refused, so a pyridinium N in a ring had no clear place left
            # and its circled plus fell under the N, where the head of an arrow onto that N then sat on it
            # (seen 2026-12-12, circled-charge style, PLP step).
            r = (CIRCLE_R if STYLES[STYLE]["circled"] else 2.2) + 1.2
            for side, edge in ((1, a["box"][2]), (-1, a["box"][0])):
                if side * (edge - p[0]) > 6.5:
                    for dy in (-4.5, 4.5):
                        sites.append(((edge + side * r, p[1] + dy), 1.0, False))
    for c, wide, over in sites:
        if ok and wide > 1.0:
            break
        clear = 9.0
        if over:
            clear = 0.0            # over the other letters of its own label ("HO": a minus above the H)
        for b in sc.bonds:
            clear = min(clear, seg_dist(sc.atoms[b["a"]]["p"], sc.atoms[b["b"]]["p"], c))
        for k2, o in sc.atoms.items():
            if k2 != key:
                clear = min(clear, (box_dist(o["box"], c) - 2.3) if o["box"] else _dist(o["p"], c))
            elif o["box"] and in_box(o["box"], c, 0.3):
                clear = 0.0
        for sym in sc.symbols:
            clear = min(clear, box_dist(sym["box"], c))
        for q in extra:
            clear = min(clear, _dist(q, c) - 0.5)
        if any(_inside(poly, c) for poly in polys):
            clear = 0.0
        if any(len(lp) > 2 and _inside(lp, c) for lp in loops):
            clear = 0.0
        # v45: ChemDraw binds a charge symbol to the NEAREST atom when it opens a file, whatever the
        # file's `represent` says (measured 2026-12-12: a circled plus 12 pt from its pyridinium N went
        # to the ring carbon beside it, which then carried the charge; the identity check caught it).
        # So the symbol's own atom must be clearly the nearest.
        d_own = _dist(a["p"], c)
        if any(_dist(o["p"], c) < d_own + 1.5 for k2, o in sc.atoms.items() if k2 != key):
            clear = 0.0
        if clear >= need:
            if toward is None:
                return c
            ok.append(c)
        if best is None or clear > best[0]:
            best = (clear, c)
    if ok:
        # the arrow needs room to leave the circle and arc over to its target: the first clear site in the
        # usual order that is at least one bond length from the target (nearer, the arrow is all head;
        # seen 2026-12-12 when the nearest site was taken)
        far = [c for c in ok if _dist(c, toward) >= 1.0 * sc.bl]
        return (far or ok)[0]
    return best[1]


def charge_element(centre, charge, node_id, gid, colour=None):
    sym = ("CirclePlus" if charge > 0 else "CircleMinus") if STYLES[STYLE]["circled"] else ("Plus" if charge > 0 else "Minus")
    g = ET.Element("graphic", {"id": str(gid), "BoundingBox": f"{centre[0]:.2f} {centre[1]:.2f} {centre[0] - 7.5:.2f} {centre[1]:.2f}",
                               "GraphicType": "Symbol", "SymbolType": sym})
    if colour is not None:
        g.set("color", colour)
    ET.SubElement(g, "represent", {"object": str(node_id), "attribute": "Charge"})
    return g


# v46: radical dots. ChemDraw's own way (its sample files, and what it writes): a <graphic SymbolType=
# "Electron"> tied to the atom by <represent attribute="Radical">, the dot drawn AT the first point of its
# BoundingBox. Measured 2026-12-12 on ChemDraw 22: an atom with Radical="Doublet" and NO such symbol was
# read back as the closed-shell compound (a propyl radical came back as propane) or drawn as a label
# "•H2C"; with the symbol, the radical survived Clean Up and the vertex stayed bare. ChemDraw's Clean Up
# put the dot 2.9 pt from a bare vertex along its free side, and 2.7 pt beyond the top of an "O".
DOT_R = 0.9                  # radius of the dot as drawn
DOT_BARE = 3.5               # dot centre from a bare vertex (a little more than ChemDraw's 2.9: a fishhook leaves it)
DOT_LABEL = 2.6              # dot centre beyond the edge of a label


def _ray_exit(box, p, d):
    """Distance from p (inside `box`) along the unit direction d to the edge of the box."""
    t = 1e9
    if d[0] > 1e-9:
        t = min(t, (box[2] - p[0]) / d[0])
    elif d[0] < -1e-9:
        t = min(t, (box[0] - p[0]) / d[0])
    if d[1] > 1e-9:
        t = min(t, (box[3] - p[1]) / d[1])
    elif d[1] < -1e-9:
        t = min(t, (box[1] - p[1]) / d[1])
    return max(0.0, t)


def radical_site(sc, key, extra=(), toward=None):
    """Where the dot of a radical is drawn: on the atom's free side (the bisector of the widest gap
    between its bonds; beside the letter for a label), turned in 30-degree steps when that is taken.
    `toward`: the point a fishhook from this radical goes to -- the dot then faces it, because the
    fishhook leaves the dot. The site must be clear of bonds, labels, other symbols and `extra` ink,
    outside every ring, and nearer its own atom than any other (ChemDraw binds a symbol to the NEAREST
    atom when it opens a file, measured for charges in v45). -> (x, y)"""
    a = sc.atoms[key]
    p = a.get("g", a["p"])
    box = a["box"]
    free = sc.free_direction(key)
    base = math.atan2(free[1], free[0]) if free else -math.pi / 2.0
    taken = sc.label_sides(key)
    polys = [[sc.atoms[k]["p"] for k in r] for r in small_rings(sc) if key in r]
    want = _unit(_sub(toward, p)) if toward is not None else None
    best = None
    for off in (0, 30, -30, 60, -60, 90, -90, 120, -120, 150, -150, 180):
        t = base + math.radians(off)
        d = (math.cos(t), math.sin(t))
        if box:
            if any(_angle_between(d, s) < 50.0 for s in taken):     # over the other letters of its own label
                continue
            r = _ray_exit(box, p, d) + DOT_LABEL
        else:
            r = DOT_BARE
        c = (p[0] + d[0] * r, p[1] + d[1] * r)
        clear = 9.0
        for b in sc.bonds:
            clear = min(clear, seg_dist(sc.atoms[b["a"]]["p"], sc.atoms[b["b"]]["p"], c) - DOT_R)
        for k2, o in sc.atoms.items():
            if k2 != key:
                clear = min(clear, (box_dist(o["box"], c) if o["box"] else _dist(o["p"], c)) - DOT_R)
        for sym in sc.symbols:
            clear = min(clear, box_dist(sym["box"], c) - DOT_R)
        for q in extra:
            clear = min(clear, _dist(q, c) - DOT_R)
        if any(_inside(poly, c) for poly in polys):
            clear = -1.0
        d_own = _dist(a["p"], c)
        if any(_dist(o["p"], c) < d_own + 1.5 for k2, o in sc.atoms.items() if k2 != key):
            clear = -1.0
        cost = abs(off) / 30.0 + (4.0 * (1.0 - (d[0] * want[0] + d[1] * want[1])) if want else 0.0)
        cand = (clear >= 1.6, -cost if clear >= 1.6 else clear, c)
        if best is None or cand[:2] > best[:2]:
            best = cand
    return best[2] if best else (p[0], p[1] - DOT_BARE)


def radical_element(centre, node_id, gid, colour=None):
    """ChemDraw's radical dot, tied to its atom the way ChemDraw writes it."""
    g = ET.Element("graphic", {"id": str(gid), "BoundingBox": f"{centre[0]:.2f} {centre[1]:.2f} {centre[0] - 9.0:.2f} {centre[1]:.2f}",
                               "GraphicType": "Symbol", "SymbolType": "Electron"})
    if colour is not None:
        g.set("color", colour)
    ET.SubElement(g, "represent", {"object": str(node_id), "attribute": "Radical"})
    return g


def fishhook_pairs(specs):
    """v46: the fishhooks that make ONE bond together -- two "1e" arrows whose heads name the same two
    atoms (a "between" or "bond" head). -> [(n, m)] arrow positions (0-based)."""
    seen, out = {}, []
    for n, s in enumerate(specs):
        if s.get("kind") != "1e" or "atom" in s["to"]:
            continue
        key = frozenset(str(v) for v in (s["to"].get("between") or s["to"].get("bond")))
        if key in seen:
            out.append((seen[key], n))
        else:
            seen[key] = n
    return out


def fishhooks_apart(placed, pairs, slack=2.5):
    """Pairs of fishhooks that do NOT meet at the bond they make: either head farther than its own stop
    distance + `slack` from the shared point. -> [(n, m)] (0-based). The ruler cannot see this: it does
    not know which two arrows belong together."""
    bad = []
    for n, m in pairs:
        a, b = placed[n], placed[m]
        pt = a["B"]["pt"]
        far = max(_dist(a["head"], pt) - a["B"]["gap"], _dist(b["head"], b["B"]["pt"]) - b["B"]["gap"], _dist(pt, b["B"]["pt"]))
        if far > slack:
            bad.append((n, m))
    return bad


def lone_pair_sites(sc, key, toward=None):
    """Where a lone pair may be drawn on an atom: above or below it (the author's usual place: 435
    of 494 measured), or beside it when that side is free. Centre 8.3 pt from the atom above and
    below -- the author's median -- and just clear of the letter at the sides.
    v46 `toward`: the point the electrons go to. When NONE of those places faces it (all more than 90
    degrees off), the middle of each wide free gap between the atom's bonds that does face it is
    offered too, outside any ring ("gap": True). Seen 2026-12-12 on the ring N of NADH: bonds up, lower
    left (the N-methyl) and lower right, so the only usual place was below, and the arrow to the N-C
    bond above went 270 degrees round the N-methyl."""
    sites = []
    g = sc.atoms[key].get("g", sc.atoms[key]["p"])
    for d, dist in _open_sides(sc, key, 3.0):
        r = LP_DIST if d[0] == 0 else max(6.5, dist)
        c = (g[0] + d[0] * r, g[1] + d[1] * r)
        sites.append({"centre": c, "dir": d, "ends": ((c[0] - d[1] * LP_HALF, c[1] + d[0] * LP_HALF),
                                                       (c[0] + d[1] * LP_HALF, c[1] - d[0] * LP_HALF))})
    if toward is None:
        return sites
    to = _unit(_sub(toward, g))
    dirs = sc.bond_dirs(key)
    if len(dirs) < 2 or any(s["dir"][0] * to[0] + s["dir"][1] * to[1] > 0.0 for s in sites):
        return sites
    angs = sorted(math.atan2(d[1], d[0]) for d in dirs)
    polys = [[sc.atoms[k]["p"] for k in r] for r in small_rings(sc) if key in r]
    box = sc.atoms[key]["box"]
    for i, a0 in enumerate(angs):
        a1 = angs[(i + 1) % len(angs)] + (2.0 * math.pi if i == len(angs) - 1 else 0.0)
        if a1 - a0 < math.radians(100.0):
            continue
        t = (a0 + a1) / 2.0
        d = (math.cos(t), math.sin(t))
        if d[0] * to[0] + d[1] * to[1] <= 0.0:
            continue
        r = max(6.5, (_ray_exit(box, g, d) if box else 3.0) + 3.0)
        c = (g[0] + d[0] * r, g[1] + d[1] * r)
        if any(_inside(poly, c) for poly in polys):
            continue
        sites.append({"centre": c, "dir": d, "gap": True,
                      "ends": ((c[0] - d[1] * LP_HALF, c[1] + d[0] * LP_HALF), (c[0] + d[1] * LP_HALF, c[1] - d[0] * LP_HALF))})
    return sites


def aims(sc, B):
    """The points an arrow may be aimed at on its target: the atom itself, and for a labelled atom
    the top, bottom and free sides of its letter. Measured on the author's arrows from a bond to
    the atom next to it: tail and head are 8-10 pt apart, i.e. the head sits on the far edge of the
    letter, not on the nearest point of it."""
    if B["kind"] != "atom" or not B["labelled"]:
        return [B["pt"]]
    return [B["pt"]] + [(B["pt"][0] + d[0] * 4.5, B["pt"][1] + d[1] * 4.5) for d, _ in _open_sides(sc, B["atoms"][0], 0.0)]


def _candidate(sc, A, B, angle, side, kind, lp=None, aim=None):
    """An arc of `angle` degrees on one side of the chord, from the source (or from the lone pair
    `lp` drawn on it) toward `aim`, cut back to where it leaves the ink of its source and reaches
    the ink of its target. None if nothing visible is left."""
    start = lp["centre"] if lp else A["pt"]
    end = aim or B["pt"]
    chord = _sub(end, start)
    c0 = math.hypot(chord[0], chord[1])
    if c0 < 1e-6:
        return None
    n = (-chord[1] / c0 * side, chord[0] / c0 * side)
    pts = M.arc_points(M.arc_geometry(start, end, angle, n), 0.25)
    if lp:
        i = next((k for k, p in enumerate(pts) if _dist(p, start) >= 2.4 and A["zone"](p) >= 1.0), None)
    else:
        i = next((k for k, p in enumerate(pts) if A["zone"](p) >= A["gap"]), None)
    j = next((k for k in range(len(pts) - 1, -1, -1) if B["zone"](pts[k]) >= B["gap"]), None)
    if i is None or j is None or j - i < 8:
        return None
    T, H = pts[i], pts[j]
    if _dist(T, H) < 3.0:
        return None
    g = M.arc_geometry(T, H, angle, n)
    arc = M.arc_points(g, 0.5)
    length = abs(math.radians(g["sweep"])) * g["r"]
    t_out = _unit(_sub(arc[1], arc[0]))
    t_in = _unit(_sub(arc[-1], arc[-2]))
    back = (H[0] - t_in[0] * HEAD_LEN, H[1] - t_in[1] * HEAD_LEN)
    head = [H, (back[0] - t_in[1] * HEAD_HALF_W, back[1] + t_in[0] * HEAD_HALF_W),
            (back[0] + t_in[1] * HEAD_HALF_W, back[1] - t_in[0] * HEAD_HALF_W)]
    return {"tail": T, "head": H, "angle": angle, "bulge": n, "kind": kind, "lp": lp, "arc": arc, "length": length,
            "head_poly": head, "t_out": t_out, "t_in": t_in, "sweep": g["sweep"], "A": A, "B": B,
            "chord_bl": _dist(T, H) / sc.bl, "aimed_off_centre": aim is not None and aim != B["pt"],
            "line_w": sc.line_w}


def _s_drawn(sg, H, step=0.5):
    """The ink of an S as a reader sees it: the curve, then the head's axis out to the tip H."""
    E = sg["end"]
    n = max(2, int(_dist(E, H) / step))
    return sg["shaft"] + [(E[0] + (H[0] - E[0]) * k / n, E[1] + (H[1] - E[1]) * k / n) for k in range(1, n + 1)]


def _s_candidate(sc, A, B, depart, arrive, side, kind, lp=None, aim=None):
    """An S-shaped candidate, built like `_candidate`: drawn from the source (or its lone pair) toward
    `aim`, cut back to where it leaves and reaches ink, then built again between those two points with
    the same departure and arrival angles. Its head is where ChemDraw will draw it. None if no S fits."""
    start = lp["centre"] if lp else A["pt"]
    end = aim or B["pt"]
    lw = sc.line_w
    sg = s_geometry(start, end, depart, arrive, side, lw)
    if sg is None:
        return None
    pts = thin(_s_drawn(sg, end, 0.25), 0.25)
    if lp:
        i = next((k for k, p in enumerate(pts) if _dist(p, start) >= 2.4 and A["zone"](p) >= 1.0), None)
    else:
        i = next((k for k, p in enumerate(pts) if A["zone"](p) >= A["gap"]), None)
    j = next((k for k in range(len(pts) - 1, -1, -1) if B["zone"](pts[k]) >= B["gap"]), None)
    if i is None or j is None or j - i < 8:
        return None
    T, H = pts[i], pts[j]
    if _dist(T, H) < 3.0:
        return None
    sg = s_geometry(T, H, depart, arrive, side, lw)
    if sg is None:
        return None
    arc = _s_drawn(sg, H)
    t_in = sg["t_in"]
    hl, hw = CURVE_HEAD_LW * lw, CURVE_HALF_W_LW * lw
    back = (H[0] - t_in[0] * hl, H[1] - t_in[1] * hl)
    head = [H, (back[0] - t_in[1] * hw, back[1] + t_in[0] * hw), (back[0] + t_in[1] * hw, back[1] - t_in[0] * hw)]
    ch = _unit(_sub(H, T))
    return {"tail": T, "head": H, "angle": None, "shape": "s", "s": (depart, arrive, side), "bulge": (-ch[1] * side, ch[0] * side),
            "kind": kind, "lp": lp, "arc": arc, "length": poly_len(arc), "head_poly": head, "t_out": sg["t_out"], "t_in": t_in,
            "sweep": None, "turns": sg["turns"], "curve_points": sg["curve_points"], "line_w": lw, "A": A, "B": B,
            "chord_bl": _dist(T, H) / sc.bl, "aimed_off_centre": aim is not None and aim != B["pt"]}


def _label_hits(sc, c):
    """-> (points of the arrow over a label, a text or a symbol that is not its own; reserved charge
    places it passes over)."""
    A, arc = c["A"], c["arc"]                   # the names _score used before the loop moved here (scurve)
    own = set(A["atoms"]) | set(c["B"]["atoms"])
    probe = arc + c["head_poly"][1:]
    hit = 0
    for k, a in sc.atoms.items():
        if a["box"] and k not in own:
            hit += sum(1 for p in probe if in_box(a["box"], p, 0.9))
    for box in sc.texts:
        hit += sum(1 for p in probe if in_box(box, p, 0.9))
    # ... and over the letter of one of its OWN atoms that it neither leaves nor lands on (v46): the H of
    # a C-H bond a fishhook leaves, that is also the H of the bond it forms, was "own" at both ends and
    # never looked at; the arc swung round under the H and over its letter (H-atom abstraction,
    # 2026-12-12; the ruler flagged over_label). The ruler's own test: the box shrunk by 1 pt, the
    # last 1.5 pt at either end left out.
    inner = [p for p in arc if _dist(p, c["tail"]) > 1.5 and _dist(p, c["head"]) > 1.5]
    for k in own:
        a = sc.atoms.get(k)
        if a and a["box"]:
            hit += sum(1 for p in inner if in_box(a["box"], p, -1.0))
    reserved = 0
    for s in sc.symbols:
        if s.get("owner") is not None and A["kind"] == "dot" and s["owner"] in A["atoms"]:
            continue                       # v46: the radical dot this fishhook leaves from
        if s["kind"] == "Reserved":
            if A["kind"] == "charge" and in_box(s["box"], A["pt"]):
                # o-arrows: the arrow's OWN circled charge, which it leaves from (circled-charge preset). Counted, it barred every
                # arc that leaves the circle upward: with the corrected prior an SN2 arrow went the long way round
                # under the HO (seen 2026-12-12). Running back over the circle still costs "own_label".
                continue
            # the place a charge would take with no arrow there: a flat cost, so an arrow avoids it when
            # it can and takes it when the way round is far worse (the charge then moves). v45: as a
            # per-point cost it sent a 1,2-methyl shift round the whole molecule (seen 2026-12-12).
            reserved += 1 if any(in_box(s["box"], p, 1.6) for p in probe) else 0
            continue
        hit += sum(1 for p in probe if in_box(s["box"], p, 1.6))
    return hit, reserved


def _score(sc, c, others):
    """Lower is better. -> (total, parts). Every part is something a reader would see."""
    A, B = c["A"], c["B"]
    own = set(A["atoms"]) | set(B["atoms"])
    arc = c["arc"]
    probe = arc + c["head_poly"][1:]
    parts = {}
    # 1. over a label that is not this arrow's own
    hit, reserved = _label_hits(sc, c)
    # a circled charge is wider and cannot slide aside as easily: its reserved place costs more
    parts["label"] = 60.0 * hit + (45.0 if STYLES[STYLE]["circled"] else 15.0) * reserved
    # 2. across, or along, a bond
    cross = near = 0
    for b in sc.bonds:
        if b is A.get("bond") or b is B.get("bond"):
            continue
        p, q = sc.atoms[b["a"]]["p"], sc.atoms[b["b"]]["p"]
        cross += sum(1 for m in range(len(arc) - 1) if seg_cross(arc[m], arc[m + 1], p, q))
        reach = 1.4 + (2.6 if b["order"] > 1 else 0.0)
        near += sum(1 for x in probe[3:-3] if seg_dist(p, q, x) < reach)
    parts["bond_cross"] = 25.0 * cross
    parts["bond_near"] = 1.2 * near
    # 3. brushing a bare atom that is not its own
    parts["atom_near"] = 4.0 * sum(1 for k, a in sc.atoms.items() if not a["box"] and k not in own
                                   for p in arc if _dist(a["p"], p) < 1.6)
    # 4. another arrow
    x = n2 = 0
    for o in others:
        x += poly_crossings(thin(arc, 1.0), thin(o["arc"], 1.0))
        n2 += sum(1 for p in thin(arc, 1.0) if min(_dist(p, q) for q in thin(o["arc"], 1.0)) < 2.2)
        if o["lp"] and min(_dist(o["lp"]["centre"], p) for p in arc) < 3.0:
            n2 += 6
    parts["arrow_cross"] = 30.0 * x
    parts["arrow_near"] = 1.5 * n2
    # 5. the arc the author would have chosen for this length
    if c.get("shape") == "s":
        # an S is the exception in both houses (circled-charge preset ~9 %, the author's own files: arcs only); a sharp
        # departure or arrival reads as a kink, so the gentler S is preferred among them
        parts["angle"] = 3.0 * (S_PRIOR + (max(c["s"][0], c["s"][1]) - 30.0) / 40.0)
    else:
        prior = next(t for lim, t in ANGLE_PRIOR if c["chord_bl"] < lim)
        parts["angle"] = 3.0 * prior.get(c["angle"], 6.0)
    # 6. all head, no arrow
    parts["short"] = 8.0 * max(0.0, MIN_ARC - c["length"]) + (80.0 if c["length"] < 2.1 * HEAD_LEN else 0.0)
    # 7. leaving or arriving ALONG a bond of the atom, or along the bond it comes from
    bad = 0.0
    for d in A["avoid"]:
        bad += max(0.0, A["cone"] - _angle_between(c["t_out"], d))
    for d in B["avoid"]:
        bad += max(0.0, B["cone"] - _angle_between((-c["t_in"][0], -c["t_in"][1]), d))
    parts["along_bond"] = 0.8 * bad
    # 8. a tail or head that reaches its label far from the atom's own letter ("OH": the H end)
    far = 0.0
    if A["kind"] == "atom" and A["labelled"] and not c["lp"]:
        far += max(0.0, _dist(c["tail"], A["pt"]) - 7.5)
    if B["kind"] == "atom" and B["labelled"]:
        far += max(0.0, _dist(c["head"], B["pt"]) - 7.5)
        # ... and sideways, for a label of several letters: a head over the "H3" of "H3C" points
        # at the hydrogens (seen 2026-12-12). A single letter is approached from any side.
        bx = sc.atoms[B["atoms"][0]]["box"]
        if bx[2] - bx[0] > 9.5:
            far += 2.0 * max(0.0, abs(c["head"][0] - B["pt"][0]) - 4.2)
    if A["kind"] == "atom" and A["labelled"] and not c["lp"]:
        bx = sc.atoms[A["atoms"][0]]["box"]
        if bx[2] - bx[0] > 9.5:
            far += 2.0 * max(0.0, abs(c["tail"][0] - A["pt"][0]) - 4.2)
    parts["wrong_end"] = 6.0 * far
    # 8a. a head that stops beside its target but points past it (seen 2026-12-12: an arrow "to O"
    #     ending under the O and pointing sideways)
    to_target = _unit(_sub(B["pt"], c["head"]))
    parts["head_misses"] = 0.5 * max(0.0, _angle_between(c["t_in"], to_target) - 40.0) if _dist(B["pt"], c["head"]) > 0.5 else 0.0
    # 8c. v45: the head reads as pointing at ANOTHER atom. Just ahead of the head, the destination must be
    #     the nearest atom (seen 2026-12-12: a Pictet-Spengler arrow "to the iminium carbon" ending
    #     beside the N+, a Claisen arrow "to the carbonyl carbon" ending at the S). The ruler on the
    #     finished drawing could not see this: it does not know what each arrow is meant to do.
    parts["wrong_target"] = 0.0
    if B.get("dest") is not None:
        q = (c["head"][0] + 3.0 * c["t_in"][0], c["head"][1] + 3.0 * c["t_in"][1])
        dp = sc.atoms[B["dest"]]
        dd = box_dist(dp["box"], q) if dp["box"] else _dist(dp.get("g", dp["p"]), q)
        for k, a in sc.atoms.items():
            if k in own or k == B["dest"]:
                continue
            da = box_dist(a["box"], q) if a["box"] else _dist(a.get("g", a["p"]), q)
            if da + 1.0 < dd:
                parts["wrong_target"] = 40.0 + 4.0 * (dd - da)
                break
    # 8d. v45: an arrow that starts on a bond and then crosses that same bond reads as a strike-through
    #     (seen 2026-12-12 on a C=N of a PLP aldimine; the ruler excludes an arrow's own bond)
    parts["own_bond"] = 0.0
    if A["kind"] == "bond":
        p0, p1 = sc.atoms[A["atoms"][0]]["p"], sc.atoms[A["atoms"][1]]["p"]
        reach = 1.0 + (2.6 if A["bond"]["order"] > 1 else 0.0)
        far = [x for x in arc if _dist(x, c["tail"]) > 2.5]
        if B["kind"] == "atom" and B["atoms"][0] in A["atoms"]:
            # v46: an arrow from a bond to one of ITS atoms (a fishhook from a C=C to the carbon that keeps
            # the electron) must arrive at that atom, which is on the bond: the last few points near it
            # are the arrival, not a strike-through. Through v45 every candidate of such an arrow on a
            # double bond (reach 3.6 pt) counted as crossing it (radical addition, 2026-12-12).
            pd = sc.atoms[B["atoms"][0]]
            far = [x for x in far if (box_dist(pd["box"], x) if pd["box"] else _dist(pd["p"], x)) > reach + 2.0]
        if any(seg_dist(p0, p1, x) < reach for x in far) or \
                any(seg_cross(far[m], far[m + 1], p0, p1) for m in range(len(far) - 1)):
            parts["own_bond"] = 60.0
    # 8e. v45 (circled-charge preset): an arrow leaving a circled charge must go round its own atom's letter, not over
    #     it (seen 2026-12-12: an arc from the circled minus of a carboxylate curled across the O)
    if A["kind"] in ("charge", "dot"):
        ab = sc.atoms[A["atoms"][0]]["box"]
        if ab:
            parts["own_letter"] = 60.0 * sum(1 for x in arc if _dist(x, c["tail"]) > 2.0 and in_box(ab, x, 0.9))
        elif A["kind"] == "dot":
            # v46: a fishhook from the dot of a BARE carbon must not pass over the vertex it belongs to
            pv = sc.atoms[A["atoms"][0]]["p"]
            parts["own_letter"] = 60.0 * sum(1 for x in arc if _dist(x, c["tail"]) > 2.0 and _dist(x, pv) < 2.4)
    # 8f. v46: an arrow from one bond of a LABELLED atom to its other bond (the C-O sigma bond onto the
    #     forming O=C of a Claisen) that goes round the far side of the letter ENCIRCLES it, and reads as
    #     a circled atom -- in circled-charge preset's style, a circled charge (seen 2026-12-12 on two [3,3] steps
    #     drawn folded). The angle the arc sweeps about that atom is measured; past 200 degrees it costs.
    parts["wrap"] = 0.0
    if A["kind"] == "bond" and B["kind"] == "bond":
        shared = set(A["atoms"]) & set(B["atoms"])
        if len(shared) == 1:
            xa = sc.atoms[next(iter(shared))]
            if xa["box"]:
                c0 = xa.get("g", xa["p"])
                tot, prev = 0.0, None
                for p in arc:
                    ang = math.atan2(p[1] - c0[1], p[0] - c0[0])
                    if prev is not None:
                        d = ang - prev
                        d = (d + math.pi) % (2.0 * math.pi) - math.pi
                        tot += d
                    prev = ang
                if abs(math.degrees(tot)) > 200.0:
                    parts["wrap"] = 40.0
    # 8b. the visible arrow dipping back into its own source or target label
    own_hit = sum(1 for p in arc[2:-2] if B["zone"](p) < B["gap"] - 0.6)
    own_hit += sum(1 for p in arc[2:-2] if A["zone"](p) < (0.8 if c["lp"] else A["gap"] - 0.6))
    parts["own_label"] = 20.0 * own_hit
    # 9. the lone pair: clear of everything else, the arrow leaving it AWAY from the atom, and --
    #    all else equal -- on the side that faces where the electrons go, above/below before beside
    lpc = 0.0
    if c["lp"]:
        L = c["lp"]
        for k, a in sc.atoms.items():
            if k in A["atoms"]:
                continue
            for q in (L["centre"],) + L["ends"]:
                if (in_box(a["box"], q, 3.6) if a["box"] else _dist(a["p"], q) < 4.2):
                    lpc += 40.0
                    break
        for b in sc.bonds:
            if seg_dist(sc.atoms[b["a"]]["p"], sc.atoms[b["b"]]["p"], L["centre"]) < 3.0:
                lpc += 40.0
        for o in others:
            if min(_dist(L["centre"], q) for q in o["arc"]) < 3.2:
                lpc += 30.0
        for sym in sc.symbols:
            if any(in_box(sym["box"], q, 1.8) for q in (L["centre"],) + L["ends"]):
                lpc += 40.0
        lpc += 14.0 * max(0.0, 0.35 - (c["t_out"][0] * L["dir"][0] + c["t_out"][1] * L["dir"][1]))
        to = _unit(_sub(B["pt"], A["pt"]))
        lpc += 2.0 * (1.0 - (to[0] * L["dir"][0] + to[1] * L["dir"][1])) + (0.6 if L["dir"][1] == 0 else 0.0)
        lpc += 1.0 if L.get("gap") else 0.0          # v46: a place between bonds, only when no usual one faces
    parts["lone_pair"] = 1.0 * lpc
    # 10. room: an arrow bows into open space, away from the structure
    room = []
    for p in thin(arc, 2.0)[1:-1]:
        d = 9.0
        for k, a in sc.atoms.items():
            if k in own:
                continue
            d = min(d, box_dist(a["box"], p) if a["box"] else _dist(a["p"], p))
        for b in sc.bonds:
            if b is A.get("bond") or b is B.get("bond"):
                continue
            d = min(d, seg_dist(sc.atoms[b["a"]]["p"], sc.atoms[b["b"]]["p"], p))
        room.append(d)
    parts["room"] = -0.9 * (sum(room) / len(room) if room else 9.0)
    return sum(parts.values()), parts


# ----------------------------------------------------------------------------- placement
def place(sc, specs, lone_pairs=True, trace=None):
    """-> one placed arrow per spec, in order. spec: {"from": anchor, "to": anchor, "kind": "2e"|"1e",
    optional "angle": deg, "side": +1|-1, "lone_pair": bool}. Raises ValueError for an arrow that
    cannot be drawn (the two ends on the same spot, nothing visible between the two labels).

    `trace` (v1.1, opt-in, default None): a list that receives, per arrow, every ARC candidate that was
    scored, with its total and the parts of its score against the final choice of the other arrows, and
    which one was drawn. It only records; the choice is the same with or without it
    (`examples/explain_arrow_placement.py` draws it)."""
    opts = {"lone_pairs": lone_pairs}
    cands, ctx = [], []
    for n, s in enumerate(specs):
        if s.get("shape", "auto") not in ("auto", "arc", "s"):
            raise ValueError(f"arrow {n + 1}: shape {s.get('shape')!r} is auto, arc or s")
        if s.get("shape") == "s" and (s.get("angle") or s.get("side")):
            # v46: angle / side set an ARC; _s_pass skipped such an arrow, so shape=s was ignored without a word
            raise ValueError(f"arrow {n + 1}: shape=s takes no angle or side (those set an arc)")
        kind = s.get("kind", "2e")
        A, B = _anchor(sc, s["from"], "from", kind=kind), _anchor(sc, s["to"], "to", source=s["from"], kind=kind)
        # o-arrows: "lone_pair=yes|no" as mechanism_step.parse_arrow writes it sits on the arrow, not on its "from"
        # end, and was silently ignored here (seen 2026-12-12 forcing dots onto an anion)
        lp = _wants_lone_pair(sc, dict(s["from"], lone_pair=s["lone_pair"]) if "lone_pair" in s else s["from"], opts)
        if kind == "1e":
            lp = False if s.get("lone_pair") is not True else lp
        sites = lone_pair_sites(sc, A["atoms"][0], toward=B["pt"]) if lp else []
        ctx.append((A, B, kind, sites))
        cs = []
        for L in (sites or [None]):
            for aim in aims(sc, B):
                for ang in ([s["angle"]] if s.get("angle") else ANGLES):
                    for side in ([s["side"]] if s.get("side") else (1, -1)):
                        c = _candidate(sc, A, B, ang, side, kind, L, aim)
                        if c:
                            cs.append(c)
        if not cs:
            raise ValueError(f"arrow {n + 1}: nothing visible can be drawn between its two ends "
                             f"({s['from']} -> {s['to']}); the structures are too close or the ends coincide")
        cands.append(cs)
    chosen = [None] * len(specs)
    for sweep in range(3):
        changed = False
        for n, cs in enumerate(cands):
            others = [c for m, c in enumerate(chosen) if c is not None and m != n]
            best = min(cs, key=lambda c: _score(sc, c, others)[0])
            if best is not chosen[n]:
                chosen[n], changed = best, True
        if not changed:
            break
    _s_pass(sc, specs, cands, ctx, chosen)
    for n, c in enumerate(chosen):
        others = [o for m, o in enumerate(chosen) if m != n]
        c["score"], c["parts"] = _score(sc, c, others)
        c["hard"] = hard_defects(sc, c, others)
    if trace is not None:
        for n, cs in enumerate(cands):
            others = [o for m, o in enumerate(chosen) if m != n]
            rows = []
            for c in cs:
                total, parts = _score(sc, c, others)
                rows.append(_trace_row(c, total, parts, c is chosen[n]))
            if not any(r["chosen"] for r in rows):       # an S-curve from _s_pass replaced every arc
                rows.append(_trace_row(chosen[n], chosen[n]["score"], chosen[n]["parts"], True))
            trace.append({"spec": {k: v for k, v in specs[n].items() if k in ("from", "to", "kind")}, "candidates": rows})
    return chosen


def _trace_row(c, total, parts, chosen):
    ch = _sub(c["head"], c["tail"])
    side = 1 if _cross(ch, c["bulge"]) >= 0 else -1
    return {"angle": c.get("angle"), "side": side, "shape": c.get("shape", "arc"), "score": round(total, 3),
            "parts": {k: round(v, 3) for k, v in parts.items()}, "chosen": chosen,
            "lone_pair": bool(c.get("lp")), "tail": list(c["tail"]), "head": list(c["head"]),
            "arc": [list(p) for p in thin(c["arc"], 1.5)], "head_poly": [list(p) for p in c["head_poly"]]}


def hard_defects(sc, c, others):
    """What a reader would call WRONG about an arrow, counted (0 = nothing): points of it over a
    foreign label, text or symbol; crossings with a bond away from its two ends (the ruler's reading:
    more than 2.5 pt from either end), with another arrow, with the bond it starts from; points over its
    own atom's letter when it leaves a circled charge. The soft costs (the arc the house would choose,
    room, a lone pair beside rather than above) are not in it."""
    _, parts = _score(sc, c, others)
    hit, _ = _label_hits(sc, c)
    arc = c["arc"]
    cross = 0
    for b in sc.bonds:
        if b is c["A"].get("bond") or b is c["B"].get("bond"):
            continue
        p, q = sc.atoms[b["a"]]["p"], sc.atoms[b["b"]]["p"]
        cross += sum(1 for m in range(len(arc) - 1) if seg_cross(arc[m], arc[m + 1], p, q)
                     and _dist(arc[m], arc[0]) > 2.5 and _dist(arc[m], arc[-1]) > 2.5)
    return (hit + cross + int(round(parts["arrow_cross"] / 30.0))
            + (1 if parts["own_bond"] > 0 else 0) + int(round(parts.get("own_letter", 0.0) / 60.0)))


def _detour(c):
    """An arc that goes the long way round (beyond a half circle over more than 1.1 bond lengths) to
    miss what lies between its ends: what an S is for in circled-charge preset's figures."""
    return c.get("shape") != "s" and c["angle"] is not None and c["angle"] > 180 and c["chord_bl"] >= 1.1


def _s_pass(sc, specs, cands, ctx, chosen):
    """S-shaped candidates, for an arrow whose best ARC has a hard defect or is a detour (or that asks
    for shape "s"). An S replaces the arc only when it has fewer hard defects (none, for a detour) AND a
    lower score, the S's own cost included -- i.e. when every arc crosses something or scores worse.
    Nothing changes for an arrow whose best arc is clean and direct, and with no such arrow this does
    nothing at all."""
    gated = {}
    for n, s in enumerate(specs):
        shape = s.get("shape", "auto")
        if shape == "arc" or s.get("angle") or s.get("side"):
            continue
        others = [c for m, c in enumerate(chosen) if m != n]
        if shape != "s" and hard_defects(sc, chosen[n], others) == 0 and not _detour(chosen[n]):
            continue
        A, B, kind, sites = ctx[n]
        ss = []
        for L in (sites or [None]):
            for aim in aims(sc, B):
                for depart, arrive in S_TANGENTS:
                    for side in (1, -1):
                        c = _s_candidate(sc, A, B, depart, arrive, side, kind, L, aim)
                        if c:
                            ss.append(c)
        if not ss and shape == "s":
            raise ValueError(f"arrow {n + 1}: no S-shaped curve fits between its two ends ({s['from']} -> {s['to']})")
        if ss:
            gated[n] = ss
    if not gated:
        return
    for _sweep in range(3):
        changed = False
        for n in range(len(specs)):
            others = [c for m, c in enumerate(chosen) if m != n]
            best = min(cands[n], key=lambda c: _score(sc, c, others)[0])
            if n in gated:
                forced = specs[n].get("shape") == "s"
                hb = hard_defects(sc, best, others)
                if forced or hb > 0 or _detour(best):
                    bs = min(gated[n], key=lambda c: (hard_defects(sc, c, others), _score(sc, c, others)[0]))
                    hs = hard_defects(sc, bs, others)
                    if forced or ((hs < hb or hs == hb == 0) and _score(sc, bs, others)[0] < _score(sc, best, others)[0]):
                        best = bs
            if best is not chosen[n]:
                chosen[n], changed = best, True
        if not changed:
            break


def elements(placed, colour=None, first_id=90000):
    """The CDXML elements of placed arrows: [<graphic LonePair>..., <arrow>...]."""
    out, i = [], first_id
    for c in placed:
        if c["lp"]:
            (x0, y0), (x1, y1) = c["lp"]["ends"]
            g = ET.Element("graphic", {"id": str(i), "BoundingBox": f"{x0:.2f} {y0:.2f} {x1:.2f} {y1:.2f}",
                                       "GraphicType": "Symbol", "SymbolType": "LonePair"})
            if colour is not None:
                g.set("color", colour)
            out.append(g)
            i += 1
        if c.get("shape") == "s":
            # the barb of a fishhook outside the LAST bend, as on an arc (turn > 0 = clockwise as seen)
            head = "Full" if c["kind"] != "1e" else ("HalfLeft" if c["turns"][1] > 0 else "HalfRight")
            out.append(M.curve_arrow(c["curve_points"], head=head, line_w=c["line_w"], colour=colour, arrow_id=i))
            i += 1
            continue
        a = M.curly(c["tail"], c["head"], c["angle"], c["bulge"], colour=colour, arrow_id=i)
        # v47 (R11): the numbers for the line width of the document the arrow was placed in (0.60 pt: as before)
        hs, hc, hw = head_numbers(STYLE, c.get("line_w"))
        a.set("HeadSize", hs)
        a.set("ArrowheadCenterSize", hc)
        a.set("ArrowheadWidth", hw)
        i += 1
        if c["kind"] == "1e":
            # the barb on the OUTER side of the arc (measured on a ChemDraw render, 2026-12-12:
            # HalfLeft is outside when the arc runs clockwise on screen, HalfRight when it does not)
            a.set("ArrowheadHead", "HalfLeft" if c["sweep"] > 0 else "HalfRight")
        out.append(a)
    return out


# ----------------------------------------------------------------------------- reading drawn arrows
def read_arc(elem, step=0.5):
    """The path of a curved <arrow> as drawn, tail first, or None when it cannot be followed to
    its own head (then nothing is judged about it). Handles the ellipses ChemDraw writes when an
    arc has been stretched: 358 of the author's 3,458 curved arrows. v45: also a <curve> with an
    arrowhead (an S-shaped arrow), see `read_curve`."""
    if elem.tag == "curve":
        return read_curve(elem, step=step)
    try:
        size = float(elem.get("AngularSize"))
        C = [float(v) for v in elem.get("Center3D").split()[:2]]
        T = [float(v) for v in elem.get("Tail3D").split()[:2]]
        H = [float(v) for v in elem.get("Head3D").split()[:2]]
        U = _sub([float(v) for v in elem.get("MajorAxisEnd3D").split()[:2]], C)
        V = _sub([float(v) for v in elem.get("MinorAxisEnd3D").split()[:2]], C)
    except (TypeError, ValueError, AttributeError):
        return None
    det = U[0] * V[1] - U[1] * V[0]
    if abs(det) < 1e-9 or abs(size) < 1.0:
        return None
    dx, dy = T[0] - C[0], T[1] - C[1]
    a, b = (dx * V[1] - dy * V[0]) / det, (U[0] * dy - U[1] * dx) / det
    t0 = math.atan2(b, a)
    rho = math.hypot(a, b)
    # WHICH WAY ROUND. A positive AngularSize runs with the screen angle DEcreasing. The end points
    # cannot tell: for a half circle -- the author's most frequent arc -- both ways round end on the
    # head. Measured 2026-12-12 on the author's 3,458 curved arrows: 1,425 are ambiguous by their
    # end points (1,360 of them half circles); of the 2,002 that are not, the rule holds for 2,002.
    # (Before this the side of every half circle was decided by rounding error, and an arrow drawn
    # clear of a label was read as running through it.) Mirrored axes (det < 0) do not occur in
    # those files, so the rule is unverified for them: such an arrow is "not followed", not judged.
    if det < 0:
        return None
    n = max(8, int(abs(math.radians(size)) * max(math.hypot(*U), math.hypot(*V)) * rho / step))
    pts = []
    for k in range(n + 1):
        t = t0 - math.radians(size) * k / n
        pts.append((C[0] + rho * (math.cos(t) * U[0] + math.sin(t) * V[0]), C[1] + rho * (math.cos(t) * U[1] + math.sin(t) * V[1])))
    return pts if _dist(pts[-1], H) < 1.0 else None


def read_curve(elem, step=0.5, line_w=None):
    """The path of a <curve> arrow as drawn, tail first, ending at the TIP of its head -- which ChemDraw
    draws beyond the last anchor (CURVE_TIP_LW x LineWidth along the end tangent; measured 2026-12-12).
    A head at the start only is read the other way round. None: no head, a closed curve, points that
    are not three per anchor, or a double-headed curve (not an electron-pushing arrow)."""
    which = curve_head(elem)
    if which not in ("end", "start"):
        return None
    try:
        v = [float(q) for q in (elem.get("CurvePoints") or "").split()]
        lw = float(elem.get("LineWidth")) if elem.get("LineWidth") else (LINE_W if line_w is None else line_w)
    except ValueError:
        return None
    P = list(zip(v[0::2], v[1::2]))
    if len(v) % 2 or len(P) < 6 or len(P) % 3:
        return None
    if which == "start":
        P = P[::-1]                           # (in, anchor, out) reversed is (out, anchor, in): still triples
    pts = [P[1]]
    for k in range(1, len(P) - 3, 3):
        pts += bezier_points(P[k], P[k + 1], P[k + 2], P[k + 3], step)[1:]
    E = P[-2]
    t = _unit(_sub(E, P[-3]))
    if t == (0.0, 0.0):                      # no handle on the last anchor: the curve arrives from its other control
        t = _unit(_sub(E, P[-4] if len(P) >= 4 else P[1]))
    if t == (0.0, 0.0):
        return None
    tip = CURVE_TIP_LW * lw
    n = max(2, int(tip / step))
    pts += [(E[0] + t[0] * tip * k / n, E[1] + t[1] * tip * k / n) for k in range(1, n + 1)]
    return pts


# ----------------------------------------------------------------------------- the ruler
FLAGS = ("over_label", "tail_in_label", "head_in_label", "crosses_bond", "crosses_arrow", "all_head",
         "tail_touches_nothing", "head_touches_nothing", "half_head_concave")
PAGE_FLAGS = ("redundant_anion_lone_pair",)


def barb_outside(elem):
    """v46: is the single barb of a fishhook on the CONVEX side of its arc? -> True / False, or None for an
    arrow that is not a fishhook. The ruler's flag half_head_concave is `barb_outside(a) is False` (o-arrows
    and radical reached the same rule independently; one flag). Measured 2026-12-12 on ChemDraw 22 renders of four arcs (120 and 180
    degrees, both senses), each drawn once with HalfLeft and once with HalfRight, by which barb lies
    farther from the arc's own centre: HalfLeft is outside when AngularSize is negative (the screen angle
    increasing from tail to head), HalfRight when it is positive -- on all four. ChemDraw saved both
    attributes unchanged."""
    head = elem.get("ArrowheadHead") or ""
    if head not in ("HalfLeft", "HalfRight") or not elem.get("AngularSize"):
        return None
    try:
        size = float(elem.get("AngularSize"))
    except ValueError:
        return None
    return (size < 0) == (head == "HalfLeft")


def audit(sc, style=None):
    """Measure every curved arrow of a scene. -> {"arrows": n, "unread": n, "flags": {flag: count},
    "flagged": n, "per_arrow": [...], "heads": n distinct, "colours": n distinct, "style": name,
    "page_flags": {flag: count}}. Numbers only.

    o-arrows (2026-12-12), two codes adopted from a parallel prototype:
      half_head_concave  a fishhook whose barb is on the INSIDE of its arc. Read off ChemDraw's vector PDF of
                         both signs: a positive AngularSize has its outside barb with HalfRight, a negative one
                         with HalfLeft (the negative case had not been seen drawn before).
      redundant_anion_lone_pair (page)  in the circled-charge style an anion's arrow leaves its circled charge and the
                         anion gets no lone pair; dots drawn on an anion there are one convention too many. Keyed
                         on the atom ChemDraw tied the dots to (<represent>), else the nearest atom. Never raised
                         in the author style, where an anion's lone pair is the house habit. `style`: given, or
                         "circled" when every curved arrow carries the circled-charge preset head, else "author"."""
    paths = []
    for a in sc.arrows:
        if a.tag == "curve":
            # v45: an S-shaped arrow (a pen-tool curve with a head). A double-headed one is not followed.
            paths.append((a, read_curve(a, line_w=sc.line_w)))
        elif a.get("AngularSize"):
            paths.append((a, read_arc(a)))
    read = [(a, p) for a, p in paths if p]
    # the straight (reaction) arrows of the page
    straight = []
    for a in sc.arrows:
        if not a.get("AngularSize") and a.get("Head3D") and a.get("Tail3D"):
            try:
                straight.append((tuple(float(v) for v in a.get("Tail3D").split()[:2]),
                                 tuple(float(v) for v in a.get("Head3D").split()[:2])))
            except ValueError:
                pass
    labels = [a["box"] for a in sc.atoms.values() if a["box"]] + sc.texts
    segs = [(sc.atoms[b["a"]]["p"], sc.atoms[b["b"]]["p"]) for b in sc.bonds]
    lps = [s["box"] for s in sc.symbols if s["kind"] in ("LonePair", "Electron")]
    # the gap where a new bond forms: between two atoms that are not bonded and no more than
    # 2.6 bond lengths apart (the middle 60 % of it)
    keys = list(sc.atoms)
    bonded = {frozenset((b["a"], b["b"])) for b in sc.bonds}
    forming = []
    for i, ka in enumerate(keys):
        for kb in keys[i + 1:]:
            pa, pb = sc.atoms[ka]["p"], sc.atoms[kb]["p"]
            if frozenset((ka, kb)) not in bonded and 0.9 * sc.bl < _dist(pa, pb) <= 2.6 * sc.bl:
                forming.append(((pa[0] + 0.2 * (pb[0] - pa[0]), pa[1] + 0.2 * (pb[1] - pa[1])),
                                (pa[0] + 0.8 * (pb[0] - pa[0]), pa[1] + 0.8 * (pb[1] - pa[1]))))

    def touch(p):
        """Distance from an arrow end to the nearest thing it could be about."""
        d = 1e9
        for a in sc.atoms.values():
            d = min(d, box_dist(a["box"], p) if a["box"] else _dist(a["p"], p))
        for s0, s1 in segs:
            d = min(d, seg_dist(s0, s1, p))
        for box in lps:
            d = min(d, box_dist(box, p))
        for s0, s1 in forming:
            d = min(d, seg_dist(s0, s1, p))
        # a free text ("B:", "H2O", a residue name) and a charge or radical symbol are things an
        # arrow can start from or end on too
        for box in sc.texts:
            d = min(d, box_dist(box, p))
        for sy in sc.symbols:
            d = min(d, box_dist(sy["box"], p))
        return d

    rows = []
    scheme = 0
    for a, pts in read:
        try:
            if a.tag == "curve":
                head_len = CURVE_HEAD_LW * float(a.get("LineWidth") or sc.line_w)
            else:
                head_len = float(a.get("HeadSize") or 800) / 100.0 * sc.line_w
        except ValueError:
            head_len = HEAD_LEN
        L = poly_len(pts)
        # NOT an electron-pushing arrow: a curved arrow with an end ON a straight reaction arrow
        # is the "reagent in / by-product out" swoop of a scheme. It is counted and not judged.
        # (Calibration 2026-12-12 on the author's files: 4 of 8 sampled "tail touches nothing"
        # started on a reaction arrow -- versions of one figure.)
        on_rxn = [min([seg_dist(s0, s1, e) for s0, s1 in straight] or [1e9]) for e in (pts[0], pts[-1])]
        if min(on_rxn) <= 3.0 and min(on_rxn) < min(touch(pts[0]), touch(pts[-1])) + 6.0 \
                and (touch(pts[0]) > 3.0 if on_rxn[0] <= 3.0 else touch(pts[-1]) > 3.0):
            scheme += 1
            continue
        inner = [p for p in pts if _dist(p, pts[0]) > 1.5 and _dist(p, pts[-1]) > 1.5]
        f = {}
        # ChemDraw's text boxes carry about a point of air: an arrow is "over" a label when it is
        # inside the box shrunk by that much
        f["over_label"] = any(in_box(b, p, -1.0) for b in labels for p in inner)
        f["tail_in_label"] = any(in_box(b, pts[0], -1.0) for b in labels)
        f["head_in_label"] = any(in_box(b, pts[-1], -1.0) for b in labels)
        cross = 0
        for s0, s1 in segs:
            # o-arrows: only an end that sits ON this bond (a tail started on its bond, a head ended on a bond or a
            # bare vertex) may cut it within 2.5 pt: that is touching. Through v45 any crossing within 2.5 pt of an
            # end was skipped, so a strike-through of an arrow's own source bond 2.5 pt from the tail, and
            # crossings 2.0 pt from each end, were never reported.
            on = [seg_dist(s0, s1, e) <= 1.0 for e in (pts[0], pts[-1])]
            for m in range(len(pts) - 1):
                if seg_cross(pts[m], pts[m + 1], s0, s1) and not (on[0] and _dist(pts[m], pts[0]) <= 2.5) \
                        and not (on[1] and _dist(pts[m], pts[-1]) <= 2.5):
                    cross += 1
        f["crosses_bond"] = cross > 0
        f["crosses_arrow"] = any(poly_crossings(thin(pts, 1.0), thin(q, 1.0)) > 0 for b, q in read if b is not a)
        f["all_head"] = L < 2.0 * head_len
        f["tail_touches_nothing"] = touch(pts[0]) > 6.0
        f["head_touches_nothing"] = touch(pts[-1]) > 6.0
        f["half_head_concave"] = barb_outside(a) is False
        rows.append({"tail": [round(pts[0][0], 1), round(pts[0][1], 1)], "head": [round(pts[-1][0], 1), round(pts[-1][1], 1)],
                     "length": round(L, 2), "tail_gap": round(touch(pts[0]), 2), "head_gap": round(touch(pts[-1]), 2),
                     "bond_crossings": cross, "flags": [k for k in FLAGS if f[k]]})
    # a curve's head is ChemDraw's own, sized by its line width (HeadSize is ignored): its own style
    heads = {("curve", a.get("LineWidth")) if a.tag == "curve" else (a.get("HeadSize"), a.get("ArrowheadCenterSize"), a.get("ArrowheadWidth"))
             for a, _ in paths}
    colours = {a.get("color") for a, _ in paths}
    # v47: the circled-charge preset head is recognised as written for this document's line width too (R11), and as its
    # `set_head` candidate when one is in force; the 0.60 pt numbers are still accepted at any line width
    fk_heads = {h for b in (STYLES["circled"]["head"], HEAD_OVERRIDE.get("circled")) if b
                for h in (tuple(b), _scaled_head(b, sc.line_w))}
    st = style or ("circled" if len(heads) == 1 and heads <= fk_heads else "author")
    page = {k: 0 for k in PAGE_FLAGS}
    if not STYLES[st]["anion_lone_pair"]:
        for s in sc.symbols:
            if s["kind"] != "LonePair":
                continue
            k = s.get("of")
            if k not in sc.atoms:
                c = ((s["box"][0] + s["box"][2]) / 2.0, (s["box"][1] + s["box"][3]) / 2.0)
                near = sorted((box_dist(a["box"], c) if a["box"] else _dist(a["p"], c), key) for key, a in sc.atoms.items())
                k = near[0][1] if near and near[0][0] <= 12.0 else None
            if k is not None and sc.atoms[k]["charge"] < 0:
                page["redundant_anion_lone_pair"] += 1
    return {"arrows": len(paths), "unread": len(paths) - len(read), "scheme_arrows": scheme,
            "s_curves": sum(1 for a, _ in paths if a.tag == "curve"),
            "flags": {k: sum(1 for r in rows if k in r["flags"]) for k in FLAGS},
            "flagged": sum(1 for r in rows if r["flags"]), "per_arrow": rows,
            "heads": len(heads), "colours": len(colours), "style": st, "page_flags": page,
            "checks_covered": ["curved_arrow_geometry_and_style", "curved_arrow_label_clearance_coarse", "page_edge_clearance"],
            "not_checked": ["straight_reaction_arrows", "arrowhead_polygon_vs_bond", "bracket_overhang", "visual_600dpi_inspection"]}


def audit_file(path, style=None):
    return audit(load_scene(path), style=style)


# ----------------------------------------------------------------------------- selftest
def _toy():
    """Acetate-like toy: C1-C2(=O3)-O4(-), with labels on the oxygens, plus a lone "Nu" at the left.
    Coordinates in pt, 14.4 pt bonds."""
    sc = Scene()
    def atom(k, x, y, label=None, el="6", q=0, justify="Left"):
        sc.atoms[k] = {"p": (x, y), "g": (x, y), "box": estimate_label_box((x, y), label, 10.0, justify) if label else None, "el": el, "charge": q}
    atom("1", 100.0, 100.0)
    atom("2", 112.47, 92.8)
    atom("3", 112.47, 78.4, "O", "8")
    atom("4", 124.94, 100.0, "O", "8", -1)
    atom("9", 70.0, 92.8, "HO", "8", -1, "Right")
    sc.bonds = [{"a": "1", "b": "2", "order": 1}, {"a": "2", "b": "3", "order": 2}, {"a": "2", "b": "4", "order": 1}]
    return sc


def _staggered_toy(mod):
    """Two substituents reaching toward the line from atom 1 to atom 3 from OPPOSITE sides, one near
    each end, each bent back along that side (a crowded centre): every arc either crosses one of them
    or goes the long way round."""
    sc = mod.Scene()
    sc.bl = 14.4
    P = {"1": (100.0, 100.0), "2": (85.6, 100.0), "3": (130.0, 100.0), "4": (144.4, 100.0), "5": (109.0, 97.5),
         "6": (112.0, 86.0), "9": (126.0, 86.0), "7": (121.0, 102.5), "8": (118.0, 114.0), "10": (104.0, 114.0)}
    for k, p in P.items():
        sc.atoms[k] = {"p": p, "g": p, "box": None, "el": "6", "charge": 0}
    sc.bonds = [{"a": a, "b": b, "order": 1} for a, b in (("1", "2"), ("3", "4"), ("5", "6"), ("6", "9"), ("7", "8"), ("8", "10"))]
    return sc


# a <curve> exactly as ChemDraw 22 saved it back (2026-12-12), and where it DREW the head's tip, measured
# on its PDF at 2400 dpi: 3.98 pt beyond the last anchor along the end tangent
_CD_CURVE = ('<curve id="5000" Z="21" LineWidth="0.60" CurveType="8" ArrowheadHead="Full" ArrowheadType="Solid" '
             'HeadSize="800" ArrowheadCenterSize="700" ArrowheadWidth="200" CurvePoints="82.88 110 82.88 110 89.03 '
             '120.59 95.52 121.11 105.38 115 115.24 108.89 121.73 109.41 127.88 120 127.88 120"/>')
_CD_CURVE_TIP = (129.87, 123.45)


def _selftest_s(check, mod):
    """v45: S-shaped arrows. `mod` is this module; the mutation control passes the code before them."""
    def run(name, fn):
        try:
            check(name, fn())
        except Exception as e:               # the code before S-curves has none of this: that is a FAIL
            check(f"{name}  [{type(e).__name__}: {e}]", False)

    def geometry():
        ok = True
        for dep, arr in mod.S_TANGENTS:
            for side in (1, -1):
                sg = mod.s_geometry((0.0, 0.0), (40.0, 5.0), dep, arr, side)
                E, t = sg["end"], sg["t_in"]
                tip = (E[0] + mod.CURVE_TIP_LW * 0.6 * t[0], E[1] + mod.CURVE_TIP_LW * 0.6 * t[1])
                cp = sg["curve_points"]
                kink = mod._angle_between(mod._unit(mod._sub(cp[4], cp[3])), mod._unit(mod._sub(cp[5], cp[4])))
                ok &= mod._dist(tip, (40.0, 5.0)) < 0.01 and kink < 0.01 and sg["turns"][0] * sg["turns"][1] < 0
        return ok
    run("S geometry: for every shape the head ChemDraw draws ends ON the target, the two lobes meet without a kink "
        "and turn opposite ways", geometry)

    def readback():
        e = ET.fromstring(_CD_CURVE)
        pts = mod.read_arc(e)
        return pts is not None and mod._dist(pts[0], (82.88, 110.0)) < 0.01 and mod._dist(pts[-1], _CD_CURVE_TIP) < 0.15
    run("read_arc follows a <curve> ChemDraw saved, to the tip ChemDraw drew (measured on its render, 0.15 pt)", readback)

    def ends():
        e = ET.fromstring(_CD_CURVE)
        back = ET.fromstring(_CD_CURVE.replace('ArrowheadHead="Full"', 'ArrowheadTail="Full"').replace('CurveType="8"', 'CurveType="16"'))
        both = ET.fromstring(_CD_CURVE.replace('ArrowheadHead="Full"', 'ArrowheadHead="Full" ArrowheadTail="Full"'))
        none = ET.fromstring(_CD_CURVE.replace('ArrowheadHead="Full" ', '').replace('CurveType="8"', 'CurveType="0"'))
        a, b = mod.read_arc(e), mod.read_arc(back)
        return (b is not None and mod._dist(b[0], (127.88, 120.0)) < 0.01 and mod._dist(a[0], b[-1]) > 4.0
                and mod.read_arc(both) is None and mod.read_arc(none) is None)
    run("control: a head at the START is read the other way round; double-headed and headless curves are not arrows", ends)

    sc = _staggered_toy(mod)
    spec = [{"from": {"atom": 1}, "to": {"atom": 3}}]

    def chosen():
        c = mod.place(sc, spec)[0]
        return c.get("shape") == "s" and c["parts"]["bond_cross"] == 0 and c["parts"]["label"] == 0
    run("staggered substituents: place() draws an S between them, crossing nothing", chosen)

    def arc_only():
        c = mod.place(_staggered_toy(mod), [dict(spec[0], shape="arc")])[0]
        return c.get("shape") != "s" and (c["angle"] > 180 or c["parts"]["bond_cross"] > 0)
    run("control: the same arrow with shape=arc goes the long way round or crosses a substituent (why the S is there)", arc_only)

    def elements_ruler():
        c = mod.place(_staggered_toy(mod), spec)[0]
        els = mod.elements([c])
        cv = [e for e in els if e.tag == "curve"]
        s2 = _staggered_toy(mod)
        s2.arrows = cv
        rep = mod.audit(s2)
        back = mod.read_arc(cv[0]) if cv else None
        return (len(els) == 1 and len(cv) == 1 and cv[0].get("ArrowheadHead") == "Full" and cv[0].get("HeadSize") is None
                and back is not None and mod._dist(back[0], c["tail"]) < 0.05 and mod._dist(back[-1], c["head"]) < 0.05
                and rep["arrows"] == 1 and rep["s_curves"] == 1 and rep["unread"] == 0 and rep["flagged"] == 0)
    run("the S is ONE ChemDraw <curve> with its own head; the ruler reads it back onto its tail and tip and flags nothing", elements_ruler)

    def ruler_sees_crossing():
        # a pen-tool curve with a head, straight through the upper substituent (bond 5-6 crosses y = 92 at x = 110.4)
        root = ET.fromstring('<page><curve LineWidth="0.60" CurveType="8" ArrowheadHead="Full" ArrowheadType="Solid" '
                             'CurvePoints="103 92 103 92 111 92 120 92 128 92 128 92"/></page>')
        s2 = mod.scene_from_cdxml(root)
        s2.atoms, s2.bonds = _staggered_toy(mod).atoms, _staggered_toy(mod).bonds
        rep = mod.audit(s2)
        return rep["arrows"] == 1 and rep["flags"]["crosses_bond"] == 1
    run("control: an S drawn across a substituent is seen by the ruler crossing a bond", ruler_sees_crossing)

    def clean_case_unchanged():
        pl = mod.place(_toy(), [{"from": {"atom": 9}, "to": {"atom": 2}}, {"from": {"bond": [2, 3]}, "to": {"atom": 3}}])
        return all(c.get("shape") != "s" for c in pl) and all(c["angle"] in mod.ANGLES for c in pl)
    run("control: where an arc is clean and direct (the acetate toy) no S is drawn", clean_case_unchanged)

    def fishhook():
        c = mod.place(_staggered_toy(mod), [dict(spec[0], kind="1e")])[0]
        cv = [e for e in mod.elements([c]) if e.tag == "curve"]
        want = "HalfLeft" if c["turns"][1] > 0 else "HalfRight"
        return c.get("shape") == "s" and len(cv) == 1 and cv[0].get("ArrowheadHead") == want and cv[0].get("CurveType") == "32"
    run("fishhook S: a half head, the barb outside the last bend (HalfLeft = clockwise as seen, as on an arc)", fishhook)

    def forced():
        c = mod.place(_toy(), [{"from": {"atom": 9}, "to": {"atom": 2}, "shape": "s"}])[0]
        return c.get("shape") == "s"
    run("shape=s asks for an S even where an arc would do", forced)

    def s_with_arc_fields():                   # v46: an arc's angle / side with shape=s is refused, not dropped
        bad = 0
        for extra in ({"side": 1}, {"angle": 120}):
            try:
                mod.place(_toy(), [dict({"from": {"atom": 9}, "to": {"atom": 2}, "shape": "s"}, **extra)])
            except ValueError:
                bad += 1
        return bad == 2
    run("shape=s with side= or angle= is refused (through the first v46 draft the S was silently not tried)",
        s_with_arc_fields)


# what v46 (commit d55874dd) wrote at 0.60 pt for the arrows of `_selftest_heads`, as sha256 of the serialised
# elements, per style: (three arrows given outright, the toy as the planner places it)
_V46_BYTES = {
    "author": ("c44ed76415a445e554ffd9c946a818e70d690114a1a41ef0b27128b32fe49c8f",
               "064eadf04b2beeb80c6ef5ced1015c73dbaddb26f31996e0e5007a59201ca935"),
    "circled": ("4f48a02a15ddd019bbfe8bbc26fdcc10da41c537a7c4b389700d811aa1138bbd",
                 "59747634a73b702db17a27580538b9061eedab1ef6f0aaaa61598b3901e2b516"),
}


def _selftest_heads(check):
    """v47: the head numbers follow the document's line width (R11); the opt-in head override (`set_head`)."""
    import hashlib
    fixed = [
        {"tail": (52.18, 51.70), "head": (83.67, 49.05), "angle": 120, "bulge": (0.0, 1.0), "kind": "2e",
         "lp": {"ends": ((48.37, 49.78), (52.77, 49.78))}},
        {"tail": (91.26, 39.35), "head": (99.42, 36.28), "angle": 180, "bulge": (0.0, -1.0), "kind": "1e", "lp": None, "sweep": 180.0},
        {"tail": (10.0, 10.0), "head": (30.0, 25.0), "angle": 90, "bulge": (1.0, -1.0), "kind": "1e", "lp": None, "sweep": -90.0},
    ]
    toy_specs = [{"from": {"atom": 9}, "to": {"atom": 2}}, {"from": {"bond": [2, 3]}, "to": {"atom": 3}},
                 {"from": {"bond": [1, 2]}, "to": {"atom": 1}, "kind": "1e"}]
    keys = ("HeadSize", "ArrowheadCenterSize", "ArrowheadWidth")

    def ser(els):
        return "".join(ET.tostring(e, encoding="unicode") for e in els)

    def sha(s):
        return hashlib.sha256(s.encode()).hexdigest()

    def written(style, lw=None):
        """(the three given arrows, the toy planned), serialised, in a document of `lw` pt lines"""
        set_style(style)
        try:
            a = ser(elements([dict(c, **({"line_w": lw} if lw else {})) for c in fixed], first_id=7000))
            sc = _toy()
            if lw:
                sc.line_w = lw
            return a, ser(elements(place(sc, [dict(s) for s in toy_specs]), first_id=7000))
        finally:
            set_style("author")

    def as_v46(s, style, lw):
        """the same bytes with the 0.60 pt numbers put back in place of the ones written for `lw`"""
        new = " ".join(f'{k}="{v}"' for k, v in zip(keys, head_numbers(style, lw)))
        old = " ".join(f'{k}="{v}"' for k, v in zip(keys, STYLES[style]["head"]))
        return s.replace(new, old)

    def drawn_as_at_060(nums, lw, style, tol=0.02):
        """every head number draws, at `lw`, within `tol` of what the style's own number draws at 0.60 pt"""
        return all(abs(int(n) * lw - int(b) * LINE_W) <= tol * int(b) * LINE_W for n, b in zip(nums, STYLES[style]["head"]))

    check("R11: at 0.60 pt the elements are byte-identical to v46's, both styles (three given arrows, and the toy planned)",
          not HEAD_OVERRIDE and all(tuple(sha(s) for s in written(st)) == _V46_BYTES[st] for st in STYLES)
          and all(tuple(sha(s) for s in written(st, 0.6)) == _V46_BYTES[st] for st in STYLES))
    thick = {st: written(st, 1.19) for st in STYLES}
    check("control: at 1.19 pt the bytes are NOT v46's -- and putting the three 0.60 pt numbers back makes them v46's again "
          "(nothing else moved: the drawn head is the same size, so the arrows are placed as before)",
          all(tuple(sha(s) for s in thick[st]) != _V46_BYTES[st]
              and tuple(sha(as_v46(s, st, 1.19)) for s in thick[st]) == _V46_BYTES[st] for st in STYLES))
    check("R11: the numbers written for 1.19 pt lines are 403/353/101 (author) and 420/338/125 (circled-charge preset)",
          head_numbers("author", 1.19) == ("403", "353", "101") and head_numbers("circled", 1.19) == ("420", "338", "125"))
    check("R11: at 0.60, 1.00, 1.19 and 2.00 pt the drawn head length, notch and half-width stay within 2 % of their 0.60 pt size",
          all(drawn_as_at_060(head_numbers(st, lw), lw, st) for st in STYLES for lw in (0.6, 1.0, 1.19, 2.0)))
    check("control: v46's own numbers at 1.19 pt fail that test (800 draws 9.5 pt, 1.98 x), and so does the rounder "
          "500/438/150 (5.95 pt long, +24 %; half-width 1.79 pt, +49 %)",
          not any(drawn_as_at_060(STYLES[st]["head"], 1.19, st) for st in STYLES)
          and not drawn_as_at_060(("500", "438", "150"), 1.19, "author")
          and abs(500 * 1.19 / 100 - 5.95) < 0.01 and abs(150 * 1.19 / 100 - 1.785) < 0.01)

    # what R11 is for: in a thick-line document a short arrow is no longer all head. The toy's arrow from its
    # C=O bond to the O is 13 pt of arc: under two 9.5 pt heads, over two 4.8 pt heads.
    def page(numbers, lw=1.19, style="author"):
        sc = _toy()
        sc.line_w = lw
        set_style(style)
        try:
            els = [e for e in elements(place(sc, [dict(toy_specs[1])])) if e.tag == "arrow"]
        finally:
            set_style("author")
        if numbers:
            for e in els:
                for k, v in zip(keys, numbers):
                    e.set(k, v)
        sc.arrows = els
        return sc
    r47, r46 = audit(page(None)), audit(page(STYLES["author"]["head"]))
    check("R11: a 13 pt arrow in a 1.19 pt document is not 'all head' as written now; with v46's 800/700/200 it was",
          r47["arrows"] == 1 and 12.0 < r47["per_arrow"][0]["length"] < 14.5
          and r47["flags"]["all_head"] == 0 and r46["flags"]["all_head"] == 1)
    check("ruler: a circled-charge preset page written for 1.19 pt lines is still recognised as circled-charge preset's (and v46's unscaled numbers too)",
          audit(page(None, style="circled"))["style"] == "circled"
          and audit(page(STYLES["circled"]["head"], style="circled"))["style"] == "circled")
    check("control: the author's head written for 1.19 pt lines is not taken for circled-charge preset's",
          audit(page(None))["style"] == "author" and audit(page(("420", "338", "126"), style="circled"))["style"] == "author")

    # ---- the head override: opt-in, for drawing candidates; the defaults stay
    check("head override: none in force by default -- circled-charge preset 833/671/248, author 800/700/200",
          not HEAD_OVERRIDE and head_numbers("circled") == ("833", "671", "248") and head_numbers("author") == ("800", "700", "200"))
    base_f = written("circled")
    try:
        got = set_head("circled", 800)
        over = written("circled")
        check("head override: set_head('circled', 800) writes 800/644/248 (notch at the same fraction of the length, "
              "width kept) on every arrow, and nothing else changes",
              got == ("800", "644", "248") and all('HeadSize="833"' not in s and s.count('HeadSize="800"') == b.count('HeadSize="833"')
                                                   for s, b in zip(over, base_f))
              and tuple(s.replace('HeadSize="800" ArrowheadCenterSize="644"', 'HeadSize="833" ArrowheadCenterSize="671"')
                        for s in over) == base_f)
        check("control: with the override in force the circled-charge preset bytes are no longer v46's (the default test above can fail) "
              "while the author's still are",
              tuple(sha(s) for s in over) != _V46_BYTES["circled"]
              and tuple(sha(s) for s in written("author")) == _V46_BYTES["author"])
        check("head override: it follows the line width as well (800/644/248 -> 403/325/125 at 1.19 pt), and a page "
              "drawn with it is still read as circled-charge preset's while it is in force",
              head_numbers("circled", 1.19) == ("403", "325", "125")
              and audit(page(None, lw=0.6, style="circled"))["style"] == "circled")
        check("head override: all three numbers can be given ('790/671/248'; a sequence too)",
              set_head("circled", "790/671/248") == ("790", "671", "248") and set_head("circled", (810, 652, 248)) == ("810", "652", "248"))
        refused = 0
        for bad in ("abc", "800/900/248", 10, "800/644", (800, 644, 248, 1)):
            try:
                set_head("circled", bad)
            except ValueError:
                refused += 1
        try:
            set_head("nobody", 800)
        except ValueError:
            refused += 1
        check("head override: nonsense is refused (not a number, a notch longer than the head, a 10 % head, two or "
              "four numbers, an unknown style)", refused == 6)
    finally:
        set_head("circled", None)
        set_style("author")
    check("head override: cleared with None -- the circled-charge preset bytes are v46's again, and a page with a candidate head "
          "is no longer taken for circled-charge preset's",
          not HEAD_OVERRIDE and tuple(sha(s) for s in written("circled")) == _V46_BYTES["circled"]
          and audit(page(("800", "644", "248"), lw=0.6, style="circled"))["style"] == "author")


def selftest():
    ok = []

    def check(name, cond):
        ok.append(bool(cond))
        print(("  PASS  " if cond else "  FAIL  ") + name)

    sc = _toy()
    specs = [{"from": {"atom": 9}, "to": {"atom": 2}}, {"from": {"bond": [2, 3]}, "to": {"atom": 3}}]
    pl = place(sc, specs)
    a1, a2 = pl
    check("two arrows placed", len(pl) == 2)
    check("the tail starts outside its own label", box_dist(sc.atoms["9"]["box"], a1["tail"]) >= 1.5)
    check("a lone pair is drawn for the oxygen source, on a compass side of the O, clear of the label",
          a1["lp"] is not None and box_dist(sc.atoms["9"]["box"], a1["lp"]["centre"]) >= 2.0
          and a1["lp"]["dir"] in COMPASS and a1["lp"]["dir"][0] >= 0)
    up = [L for L in lone_pair_sites(sc, "9") if L["dir"] == (0.0, -1.0)]
    check("a lone pair above an atom sits the author's 8.3 pt from it, dots 4.4 pt apart and level",
          len(up) == 1 and abs(_dist(up[0]["centre"], sc.atoms["9"]["p"]) - LP_DIST) < 0.01
          and abs(up[0]["ends"][0][1] - up[0]["ends"][1][1]) < 1e-9 and abs(_dist(*up[0]["ends"]) - 4.4) < 0.01)
    check("the arrow leaves the lone pair away from its atom",
          a1["t_out"][0] * a1["lp"]["dir"][0] + a1["t_out"][1] * a1["lp"]["dir"][1] > 0.2)
    check("'HO-' written to the left of its O: no lone pair among the letters",
          all(not (L["dir"][0] < 0) for L in lone_pair_sites(sc, "9")))
    check("the head stops short of the bare carbon (>= 2.5 pt)", 2.5 <= _dist(a1["head"], sc.atoms["2"]["p"]) <= 4.5)
    check("the head stops outside the target label", box_dist(sc.atoms["3"]["box"], a2["head"]) >= 1.4)
    check("no arrow runs over a foreign label", a1["parts"]["label"] == 0 and a2["parts"]["label"] == 0)
    check("no arrow crosses a bond", a1["parts"]["bond_cross"] == 0 and a2["parts"]["bond_cross"] == 0)
    check("the two arrows do not cross", a1["parts"]["arrow_cross"] == 0)
    check("every arrow is longer than its head", all(c["length"] >= 2.0 * HEAD_LEN for c in pl))
    check("angles come from the author's set", all(c["angle"] in ANGLES for c in pl))
    # the elements, read back by the ruler, land where they were placed
    page = ET.Element("page")
    for e in elements(pl):
        page.append(e)
    arrows = page.findall("arrow")
    back = [read_arc(a) for a in arrows]
    check("elements: arrows read back onto their own tail and head (0.05 pt)",
          all(b and _dist(b[0], c["tail"]) < 0.05 and _dist(b[-1], c["head"]) < 0.05 for b, c in zip(back, pl)))
    check("elements: one lone-pair symbol, 4.4 pt between its dots",
          len(page.findall("graphic")) == 1 and abs(_dist(*a1["lp"]["ends"]) - 4.4) < 0.01)
    sc.arrows = arrows
    sc.symbols = [{"kind": "LonePair", "box": _norm_box(list(a1["lp"]["ends"][0]) + list(a1["lp"]["ends"][1]))}]
    rep = audit(sc)
    check("ruler: what place() drew has no flag", rep["arrows"] == 2 and rep["flagged"] == 0 and rep["unread"] == 0)
    # mutation controls: each defect the baseline had must be SEEN by the ruler
    def with_arrow(tail, head, angle=120, bulge=(0, -1)):
        s2 = _toy()
        s2.arrows = [M.curly(tail, head, angle, bulge)]
        return audit(s2)
    o9 = sc.atoms["9"]["p"]
    r = with_arrow(o9, (109.5, 91.0))
    check("control: a tail at the atom centre is seen as starting inside the label", r["flags"]["tail_in_label"] == 1)
    r = with_arrow((80.0, 86.0), sc.atoms["3"]["p"])
    check("control: a head on the O is seen as landing inside the label", r["flags"]["head_in_label"] == 1)
    r = with_arrow((106.0, 108.0), (106.0, 84.0), 60, (-1, 0))
    check("control: an arrow through the structure is seen crossing a bond", r["flags"]["crosses_bond"] == 1)
    r = with_arrow((118.0, 70.0), (132.0, 108.0), 60, (-1, 0))
    check("control: an arrow over the O- label is seen", r["flags"]["over_label"] == 1 or r["flags"]["head_in_label"] == 1)
    r = with_arrow((150.0, 60.0), (156.0, 60.0), 90, (0, -1))
    check("control: a 6 pt arrow is seen as all head, touching nothing", r["flags"]["all_head"] == 1 and r["flags"]["tail_touches_nothing"] == 1)
    s3 = _toy()
    s3.arrows = [M.curly((80.0, 70.0), (110.0, 70.0), 120, (0, -1)), M.curly((95.0, 55.0), (95.0, 75.0), 120, (1, 0))]
    check("control: two arrows that cross are both seen", audit(s3)["flags"]["crosses_arrow"] == 2)
    # the placement really used what it saw: with the foreign label moved onto the old path, the path changes
    s4 = _toy()
    mid = a1["arc"][len(a1["arc"]) // 2]
    s4.atoms["7"] = {"p": mid, "box": estimate_label_box(mid, "Cl", 10.0), "el": "17", "charge": 0}
    p4 = place(s4, specs)[0]
    check("control: a label put on the chosen path moves the arrow off it",
          p4["parts"]["label"] == 0 and not any(in_box(s4.atoms["7"]["box"], p, 0.5) for p in p4["arc"]))
    # fishhooks: the barb is outside on both senses
    s5 = _toy()
    hooks = place(s5, [{"from": {"bond": [1, 2]}, "to": {"atom": 1}, "kind": "1e"}, {"from": {"bond": [1, 2]}, "to": {"atom": 2}, "kind": "1e"}])
    els = [e for e in elements(hooks) if e.tag == "arrow"]
    check("fishhook: half head chosen by the sense of the arc",
          all(e.get("ArrowheadHead") == ("HalfLeft" if h["sweep"] > 0 else "HalfRight") for e, h in zip(els, hooks)))
    check("fishhook: no lone pair is added to a bond source", all(h["lp"] is None for h in hooks))
    # an ellipse ChemDraw could have written is followed to its head
    e = ET.Element("arrow", {"AngularSize": "90", "Center3D": "0 0 0", "MajorAxisEnd3D": "20 0 0", "MinorAxisEnd3D": "0 10 0",
                             "Tail3D": "20 0 0", "Head3D": "0 -10 0"})
    check("read_arc follows a stretched (elliptical) arc to its head", read_arc(e) is not None)
    e.set("Head3D", "0 -17 0")
    check("read_arc refuses an arc that does not reach its own head", read_arc(e) is None)
    # the head points at what it is about
    check("every head points at its target (within 40 degrees)",
          all(_angle_between(c["t_in"], _unit(_sub(c["B"]["pt"], c["head"]))) <= 40.5 for c in pl + hooks + [p4]))
    # charge symbols
    s6 = _toy()
    c4 = charge_site(s6, "4")
    check("charge symbol: upper right of the atom when that is free", abs(c4[0] - 124.94 - 5.4) < 0.01 and abs(c4[1] - 100.0 + 5.5) < 0.01)
    s6.atoms["8"] = {"p": (137.41, 92.8), "box": None, "el": "6", "charge": 0}
    s6.bonds.append({"a": "4", "b": "8", "order": 1})
    c4b = charge_site(s6, "4")
    check("control: a bond leaving to the upper right moves the charge off it",
          c4b != c4 and seg_dist(s6.atoms["4"]["p"], s6.atoms["8"]["p"], c4b) >= 3.2)
    s8 = _toy()
    s8.atoms["8"] = {"p": (138.0, 96.0), "box": estimate_label_box((138.0, 96.0), "HO", 10.0), "el": "8", "charge": 0}
    c4c = charge_site(s8, "4")
    s9 = _toy()
    c9 = charge_site(s9, "9", extra=[(s9.atoms["9"]["p"][0] + 5.4, s9.atoms["9"]["p"][1] - 5.5)])
    check("control: 'HO-' with its upper right taken: the minus does not go over the H",
          c9[0] > s9.atoms["9"]["p"][0])
    check("control: a neighbouring label within 5.5 pt moves the charge to the side of its own atom",
          c4c != c4 and box_dist(s8.atoms["8"]["box"], c4c) >= 5.5)
    ce = charge_element(c4, -1, "4", 777)
    check("charge symbol is tied to its atom the way ChemDraw writes it",
          ce.get("SymbolType") == "Minus" and ce.find("represent").get("object") == "4" and ce.find("represent").get("attribute") == "Charge")
    s7 = _toy()
    s7.symbols = [{"kind": "Minus", "box": (c4[0] - 2, c4[1] - 2, c4[0] + 2, c4[1] + 2)}]
    p7 = place(s7, [{"from": {"atom": 4}, "to": {"bond": [2, 4]}}])[0]
    check("a lone pair is not drawn on top of the charge symbol",
          p7["lp"] is not None and not any(in_box(s7.symbols[0]["box"], q, 1.0) for q in (p7["lp"]["centre"],) + p7["lp"]["ends"]))
    # the letter of an unbonded atom: "HO" and "H2O" keep their position under the H
    sA = _toy()
    sA.atoms["7"] = {"p": (86.0, 100.0), "g": (86.0, 100.0), "box": estimate_label_box((86.0, 100.0), "NH2", 10.0), "el": "7", "charge": 0}
    sA.bonds.append({"a": "1", "b": "7", "order": 1})
    # a half circle: both ways round end on the head, so only the sign of AngularSize says which side
    for bulge in ((0.0, -1.0), (0.0, 1.0)):
        e = M.curly((100.0, 100.0), (120.0, 100.0), angle=180, bulge=bulge)
        mid = read_arc(e)[len(read_arc(e)) // 2]
        check(f"a half circle drawn {'above' if bulge[1] < 0 else 'below'} its ends is read on that side",
              (mid[1] - 100.0) * bulge[1] > 8.0)
    sT = _toy()
    lone = M.curly((200.0, 200.0), sT.atoms["3"]["p"][0:2] if False else (220.0, 215.0), 120, (0, -1))
    sT.arrows = [lone]
    before = audit(sT)["flags"]["tail_touches_nothing"]
    sT.texts.append((188.0, 196.0, 199.0, 204.0))
    check("control: an arrow starting in empty space is flagged; the same arrow starting at a free text is not",
          before == 1 and audit(sT)["flags"]["tail_touches_nothing"] == 0)
    sR = _toy()
    rxn = ET.Element("arrow", {"Tail3D": "180 200 0", "Head3D": "260 200 0"})
    sR.arrows = [rxn, M.curly((205.0, 200.0), (225.0, 222.0), 90, (1, 0))]
    rr = audit(sR)
    check("a curved arrow that starts ON a straight reaction arrow is counted as a scheme arrow and not judged",
          rr["scheme_arrows"] == 1 and rr["flagged"] == 0 and rr["arrows"] == 1)
    # 1,2-shift: the head of "bond 3-4 -> between 4-1" goes along 3->1, not to the midpoint of 4-1
    sM = Scene(); sM.bl = 14.4
    for k, (x, y) in {"1": (100.0, 100.0), "3": (114.4, 100.0), "4": (121.6, 87.5), "5": (121.6, 112.5)}.items():
        sM.atoms[k] = {"p": (x, y), "g": (x, y), "box": None, "el": "6", "charge": 1 if k == "1" else 0}
    sM.bonds = [{"a": "1", "b": "3", "order": 1}, {"a": "3", "b": "4", "order": 1}, {"a": "3", "b": "5", "order": 1}]
    pt, dest = _forming_point(sM, "4", "1", {"bond": ["3", "4"]})
    mid = (110.8, 93.75)
    check("1,2-shift: the head aims along the bond to the cation (62 % of the way), not at the 4-1 midpoint",
          dest == "1" and abs(pt[0] - (114.4 - 0.62 * 14.4)) < 0.01 and abs(pt[1] - 100.0) < 0.01 and _dist(pt, mid) > 4.0)
    pt2, dest2 = _forming_point(sM, "4", "1", {"atom": "5"})
    check("control: with neither atom in the source the forming point stays the midpoint", dest2 is None and _dist(pt2, mid) < 0.01)
    # v45: an "NH" label whose usual places are all taken gets its charge AFTER the H ("NH(+)"), never
    # above or below the H; with the circled-charge preset circle the same
    for style in ("author", "circled"):
        set_style(style)
        sN = Scene(); sN.bl = 14.4
        sN.atoms = {"1": {"p": (100.0, 100.0), "g": (100.0, 100.0), "box": (97.2, 96.4, 110.0, 103.6), "el": "7", "charge": 1}}
        sN.bonds = []
        # block every place around the N except the far side of the label
        sN.symbols = [{"kind": "Blocker", "box": (x - 3.0, y - 3.0, x + 3.0, y + 3.0)}
                      for x, y in ((100, 90), (100, 110), (92, 100), (93, 93), (93, 107), (106, 92), (106, 108), (108, 91), (108, 109), (91, 91), (91, 109))]
        cN = charge_site(sN, "1")
        check(f"{style}: a charge with its usual places taken goes after the end of 'NH', not over the H",
              cN[0] > 110.0 + 1.5 and abs(cN[1] - 100.0) <= 5.0)
    set_style("author")
    # v45: the circled-charge style -- every candidate angle has a prior, an anion gets no lone pair, charges are circled
    st = set_style("circled")
    ok_prior = all(a in tbl for _, tbl in st["prior"] for a in st["angles"])
    sF = _toy()
    no_lp = not _wants_lone_pair(sF, {"atom": 9}, {"lone_pairs": True})
    circ = charge_element((0.0, 0.0), -1, 9, 1).get("SymbolType") == "CircleMinus"
    set_style("author")
    back = charge_element((0.0, 0.0), -1, 9, 1).get("SymbolType") == "Minus" and _wants_lone_pair(_toy(), {"atom": 9}, {"lone_pairs": True})
    check("circled-charge style: priors cover its angles, an anion gets no lone pair, the charge is circled; author style restored",
          ok_prior and no_lp and circ and back)
    sC = _toy()
    sC.atoms["7"] = {"p": (60.0, 130.0), "g": (60.0, 130.0), "box": estimate_label_box((60.0, 130.0), "CH3", 10.0, "Right"), "el": "6", "charge": 0}
    pc = place(sC, [{"from": {"atom": 9}, "to": {"atom": 7}}])[0]
    check("an arrow to the C of 'H3C' ends over the C, not over the H3",
          abs(pc["head"][0] - 60.0) <= 4.6)
    check("free side of an 'NH2' bonded from the right is to the left; as an arrow SOURCE it is above or below, never among the letters",
          sA.free_direction("7")[0] < -0.9 and sA.free_direction("9") == (1.0, 0.0))
    sB = _toy()
    sB.atoms["7"] = {"p": (86.0, 100.0), "g": (86.0, 100.0), "box": estimate_label_box((86.0, 100.0), "NH2", 10.0, "Right"), "el": "7", "charge": 0}
    sB.bonds.append({"a": "1", "b": "7", "order": 1})
    check("control: with the label running the free way, the source direction turns to a compass side",
          sB.free_direction("7")[0] < -0.9 and sB.free_direction("7", label_aware=True)[0] == 0.0)
    g1 = glyph_centre((10.0, 50.0), (6.4, 46.0, 21.4, 54.0), [("HO", False)], "8")
    g2 = glyph_centre((10.0, 50.0), (6.4, 46.0, 25.6, 54.0), [("H", False), ("2", True), ("O", False)], "8")
    g3 = glyph_centre((10.0, 50.0), (6.4, 46.0, 21.4, 54.0), [("OH", False)], "8")
    g4 = glyph_centre((10.0, 50.0), (6.4, 46.0, 15.8, 54.0), [("Cl", False)], "6")
    check("letter of the atom: the O of 'HO' and of 'H2O' is found to the right of the stored position",
          g1[0] > 15.0 and g2[0] > 18.0 and g1[1] == 50.0)
    check("control: 'OH' (O first) and a C that is only the C of 'Cl' leave the position alone", g3 == (10.0, 50.0) and g4 == (10.0, 50.0))
    try:
        place(_toy(), [{"from": {"atom": 2}, "to": {"atom": 2}}])
        check("an arrow from an atom to itself is refused", False)
    except ValueError:
        check("an arrow from an atom to itself is refused", True)
    # ---- o-arrows (2026-12-12)
    # the planner's head is ChemDraw's: ArrowheadWidth is the half-width in % of the line width (vector PDF)
    check("head model: each style's length and HALF-width are its HeadSize and ArrowheadWidth x line width / 100",
          all(abs(st_["head_len"] - int(st_["head"][0]) / 100.0 * LINE_W) < 0.01 and abs(st_["head_half_w"] - int(st_["head"][2]) / 100.0 * LINE_W) < 0.01
              for st_ in STYLES.values()))

    # the circled-charge preset prior is an AngularSize: drawn by ChemDraw (head on the chord notch -> tip, c = 3.85 pt, less on
    # an arc under 11.9 pt) each row's cost-0 arc shows the book's turn at that row's median chord (book, measured)
    def drawn_turn(X, chord, c=3.85):
        r = chord / (2.0 * math.sin(math.radians(X) / 2.0))
        c = c * min(1.0, math.radians(X) * r / 11.9)
        return X - math.degrees(math.asin(min(1.0, c / (2.0 * r))))
    fp = STYLES["circled"]["prior"]
    zero = [min(t, key=t.get) for _, t in fp]
    book_rows = ((0.44, 153.8), (0.55, 149.6), (0.64, 146.3), (0.76, 142.5), (0.85, 137.5), (1.01, 129.8), (1.18, 122.6), (1.31, 115.4), (1.95, 110.8))
    check("circled-charge preset prior: its cost-0 arcs, drawn the way ChemDraw draws them, turn as far as the book's (within 3 deg)",
          len(zero) == len(book_rows) and all(abs(drawn_turn(X, cbl * 14.4) - book) <= 3.0 for X, (cbl, book) in zip(zero, book_rows))
          and all(cbl < lim for (cbl, _), (lim, _t) in zip(book_rows, fp)))
    set_style("circled")
    sF2 = _toy()
    pF = place(sF2, [{"from": {"bond": [2, 3]}, "to": {"atom": 3}}])[0]
    AF, BF = _anchor(sF2, {"bond": [2, 3]}, "from"), _anchor(sF2, {"atom": 3}, "to")
    shortF = [c for c in (_candidate(sF2, AF, BF, a_, s_, "2e", None, m_) for a_ in ANGLES for s_ in (1, -1) for m_ in aims(sF2, BF))
              if c and 11.0 <= c["length"] < 12.9]
    check(f"circled-charge preset: arcs of 11-13 pt, as long as the book's own short arrows (median 13.0, P25 11.8), are not 'short' ({len(shortF)} tried)",
          shortF and all(_score(sF2, c, [])[1]["short"] == 0 for c in shortF))
    sQ = _toy()
    site = charge_site(sQ, "9", toward=sQ.atoms["2"]["p"])
    sQ.symbols = [{"kind": "Reserved", "box": (site[0] - CIRCLE_R, site[1] - CIRCLE_R, site[0] + CIRCLE_R, site[1] + CIRCLE_R)}]
    AQ, BQ = _anchor(sQ, {"atom": 9, "from_charge": site}, "from"), _anchor(sQ, {"atom": 2}, "to")
    candQ = [c for c in (_candidate(sQ, AQ, BQ, a_, s_, "2e") for a_ in ANGLES for s_ in (1, -1)) if c]
    sQ0 = _toy()                                                  # the same scene without the reserved place
    check(f"circled-charge preset: an arc leaving its own circled charge is not charged for that charge's reserved place ({len(candQ)} arcs)",
          candQ and all(_score(sQ, c, [])[1]["label"] == _score(sQ0, c, [])[1]["label"] for c in candQ))
    lpF = [L for L in lone_pair_sites(sF2, "3") if L["dir"] == (0.0, -1.0)]
    gapF = _anchor(sF2, {"bond": [1, 2]}, "from")["gap"], _anchor(sF2, {"bond": [1, 2]}, "to")["gap"]
    set_style("author")
    lpA = [L for L in lone_pair_sites(_toy(), "3") if L["dir"] == (0.0, -1.0)]
    gapA = _anchor(_toy(), {"bond": [1, 2]}, "from")["gap"]
    check(f"circled-charge preset: a C=O -> O arrow (chord {pF['chord_bl']:.2f} bond lengths) is drawn near a half circle ({pF['angle']} deg), "
          f"which ChemDraw shows turning ~{drawn_turn(pF['angle'], pF['chord_bl'] * 14.4):.0f} deg like the book's 146-153 there",
          pF["angle"] >= 160 and abs(drawn_turn(pF["angle"], pF["chord_bl"] * 14.4) - 147.6) <= 12.0)
    check("circled-charge preset lone pair: dots 3.73 pt apart, 7.0 pt from the atom (the book); author style still 4.4 and 8.3",
          len(lpF) == 1 and abs(_dist(*lpF[0]["ends"]) - 3.73) < 0.01 and abs(_dist(lpF[0]["centre"], sF2.atoms["3"]["p"]) - 7.0) < 0.01
          and len(lpA) == 1 and abs(_dist(*lpA[0]["ends"]) - 4.4) < 0.01 and abs(_dist(lpA[0]["centre"], sc.atoms["3"]["p"]) - 8.3) < 0.01)
    check("circled-charge preset: a tail on a single bond starts 1.85 pt from its middle (the book); a head on a bond and the author style keep 2.4",
          abs(gapF[0] - 1.85) < 1e-9 and abs(gapF[1] - 2.4) < 1e-9 and abs(gapA - 2.4) < 1e-9)
    # the ruler: a crossing near an end is a crossing, unless that end sits ON the bond it cuts
    m12 = ((100.0 + 112.47) / 2.0, (100.0 + 92.8) / 2.0)
    nrm, along = (0.5, 0.866), (0.866, -0.5)

    def cross_flag(tail, head):
        s_ = _toy()
        s_.arrows = [M.curly(tail, head, 60, (-along[0], -along[1]))]
        return audit(s_)["flags"]["crosses_bond"]
    off = lambda d: (m12[0] + nrm[0] * d, m12[1] + nrm[1] * d)
    far = (m12[0] - nrm[0] * 12.0, m12[1] - nrm[1] * 12.0)
    check("ruler: an arc that cuts a bond 1.6 pt after its tail, or 1.6 pt before its head, is seen crossing it",
          cross_flag(off(1.6), far) == 1 and cross_flag(far, off(1.6)) == 1)
    check("ruler: a tail that starts ON its bond (0.4 pt) and leaves across it is touching, not crossing",
          cross_flag(off(0.4), far) == 0)
    # the ruler: a fishhook's barb inside its arc
    sH = _toy()
    sH.arrows = [e for e in elements(hooks) if e.tag == "arrow"]
    good = audit(sH)["flags"]["half_head_concave"]
    for e in sH.arrows:
        e.set("ArrowheadHead", "HalfRight" if e.get("ArrowheadHead") == "HalfLeft" else "HalfLeft")
    check("ruler: fishhooks as elements() writes them have the barb outside; with the halves swapped both are seen inside",
          good == 0 and audit(sH)["flags"]["half_head_concave"] == 2)
    # the ruler: a lone pair on an anion is one convention too many in the circled-charge style only
    sL = _toy()
    up9 = lone_pair_sites(sL, "9")[0]
    sL.symbols = [{"kind": "LonePair", "box": _norm_box(list(up9["ends"][0]) + list(up9["ends"][1])), "of": "9"}]
    rF, rA = audit(sL, style="circled"), audit(sL, style="author")
    sL.symbols[0]["of"] = None                                    # a generator's file: no link, the nearest atom
    rN = audit(sL, style="circled")
    up3 = lone_pair_sites(sL, "3")[0]
    sL.symbols = [{"kind": "LonePair", "box": _norm_box(list(up3["ends"][0]) + list(up3["ends"][1])), "of": "3"}]
    rO = audit(sL, style="circled")
    check("ruler (circled-charge preset): a lone pair on an anion is reported, linked or nearest; not in the author style, not on a neutral O",
          rF["page_flags"]["redundant_anion_lone_pair"] == 1 and rN["page_flags"]["redundant_anion_lone_pair"] == 1
          and rA["page_flags"]["redundant_anion_lone_pair"] == 0 and rO["page_flags"]["redundant_anion_lone_pair"] == 0)
    sL.arrows = [M.curly((150.0, 60.0), (170.0, 60.0), 150, (0, -1))]
    for k_, v_ in zip(("HeadSize", "ArrowheadCenterSize", "ArrowheadWidth"), STYLES["circled"]["head"]):
        sL.arrows[0].set(k_, v_)
    check("lone_pair=no / yes written on the arrow (as parse_arrow writes it) reaches the planner",
          place(_toy(), [{"from": {"atom": 9}, "to": {"atom": 2}, "lone_pair": False}])[0]["lp"] is None
          and place(_toy(), [{"from": {"atom": 9}, "to": {"atom": 2}}])[0]["lp"] is not None)
    check("ruler: a page whose curved arrows all carry the circled-charge preset head is judged in that style; one with the author's head is not",
          audit(sL)["style"] == "circled" and audit(_toy())["style"] == "author")
    for style in ("author", "circled"):
        set_style(style)
        print(f"  -- S-shaped arrows, {style} style")
        _selftest_s(check, sys.modules[__name__])
    set_style("author")
    # v46: an arrow from one bond of a labelled O to its other bond (Claisen: C-O sigma onto the forming
    # O=C) must not go round the far side of the letter -- it reads as a circled atom
    sW = Scene(); sW.bl = 14.4
    sW.atoms = {"2": {"p": (87.53, 107.2), "g": (87.53, 107.2), "box": None, "el": "6", "charge": 0},
                "3": {"p": (100.0, 100.0), "g": (100.0, 100.0), "box": estimate_label_box((100.0, 100.0), "O", 10.0), "el": "8", "charge": 0},
                "4": {"p": (112.47, 107.2), "g": (112.47, 107.2), "box": None, "el": "6", "charge": 0}}
    sW.bonds = [{"a": "2", "b": "3", "order": 1}, {"a": "3", "b": "4", "order": 1}]
    wspec = {"from": {"bond": [2, 3]}, "to": {"bond": [3, 4]}}
    pw = place(sW, [wspec])[0]
    A_, B_ = _anchor(sW, wspec["from"], "from"), _anchor(sW, wspec["to"], "to", source=wspec["from"])
    round_o = [c for c in (_candidate(sW, A_, B_, ang, side, "2e") for ang in (270, 300) for side in (1, -1)) if c]
    round_o = [c for c in round_o if min(p[1] for p in c["arc"]) < 94.0]          # the ones over the top of the O
    check("C-O-C: the arrow from one bond of the O to the other stays on the open side, not round the letter",
          pw["parts"].get("wrap", 0.0) == 0.0 and min(p[1] for p in pw["arc"]) > 96.0)
    check("control: an arc round the far side of the O is scored as encircling it",
          bool(round_o) and all(_score(sW, c, [])[1].get("wrap", 0.0) > 0 for c in round_o))
    # v46: a charge never sits inside the loop of an arrow (it reads as circled)
    sL = _toy()
    p4c = sL.atoms["4"]["p"]
    first = (p4c[0] + 5.4, p4c[1] - 5.5)
    loop = [(first[0] + 6.0 * math.cos(math.radians(t)), first[1] + 6.0 * math.sin(math.radians(t))) for t in range(-60, 241, 5)]
    cL = charge_site(sL, "4", loops=[loop])
    check("control: the charge's usual place inside an arrow's loop is refused; another one is taken",
          charge_site(_toy(), "4") == first and cL != first and not _inside(loop, cL))
    # v46: radicals and fishhooks. An H-atom abstraction laid out as it was drawn on 2026-12-12: an aryl-O radical
    # and the C-H of a tert-butyl group, the H between them.
    sR = Scene(); sR.bl = 14.4
    for k, x, y, lab, el in (("o", 73.1, 70.1, "O", "8"), ("ar", 85.5, 62.9, None, "6"), ("c", 43.4, 92.8, None, "6"),
                             ("h", 55.8, 100.0, "H", "1"), ("m1", 36.2, 105.3, None, "6"), ("m2", 30.9, 85.7, None, "6"),
                             ("m3", 50.5, 80.4, None, "6")):
        sR.atoms[k] = {"p": (x, y), "g": (x, y), "box": estimate_label_box((x, y), lab, 10.0, "Left") if lab else None,
                       "el": el, "charge": 0, "runs": [(lab, False)] if lab else []}
    sR.bonds = [{"a": "o", "b": "ar", "order": 1}, {"a": "c", "b": "h", "order": 1}, {"a": "c", "b": "m1", "order": 1},
                {"a": "c", "b": "m2", "order": 1}, {"a": "c", "b": "m3", "order": 1}]
    mid_oh = ((73.1 + 55.8) / 2.0, (70.1 + 100.0) / 2.0)
    check("fishhook: its head goes to the MIDDLE of the bond it forms (the other electron comes from the partner)",
          _dist(_forming_point(sR, "o", "h", {"atom": "o"}, kind="1e")[0], mid_oh) < 1e-6)
    check("control: a two-electron arrow from the same atom still goes toward the far atom",
          _dist(_forming_point(sR, "o", "h", {"atom": "o"})[0], mid_oh) > 3.0)
    dot = radical_site(sR, "o", toward=mid_oh)
    check("radical dot: outside the O, nearer the O than any other atom, on the side the fishhook leaves toward",
          box_dist(sR.atoms["o"]["box"], dot) > 1.0 and all(_dist(dot, a["p"]) > _dist(dot, sR.atoms["o"]["p"]) for k, a in sR.atoms.items() if k != "o")
          and (dot[0] - 73.1) * (mid_oh[0] - 73.1) + (dot[1] - 70.1) * (mid_oh[1] - 70.1) > 0)
    sR.symbols.append({"kind": "Reserved", "box": (dot[0] - 2.2, dot[1] - 2.2, dot[0] + 2.2, dot[1] + 2.2), "owner": "o"})
    specR = [{"from": {"atom": "o", "from_dot": dot}, "to": {"between": ["o", "h"]}, "kind": "1e"},
             {"from": {"bond": ["c", "h"]}, "to": {"between": ["h", "o"]}, "kind": "1e"},
             {"from": {"bond": ["c", "h"]}, "to": {"atom": "c"}, "kind": "1e"}]
    plR = place(sR, specR)
    pairs = fishhook_pairs(specR)
    check("fishhooks: the two that make the O-H bond are paired, and their heads meet there",
          pairs == [(0, 1)] and fishhooks_apart(plR, pairs) == [])
    far = [dict(c) for c in plR]
    far[1]["head"] = (far[1]["head"][0] + 6.0, far[1]["head"][1])
    check("control: a fishhook head 6 pt off its partner's is reported apart", fishhooks_apart(far, pairs) == [(0, 1)])
    sR.symbols = [s for s in sR.symbols if s["kind"] != "Reserved"] + [{"kind": "Electron", "box": (dot[0] - 2.2, dot[1] - 2.2, dot[0] + 2.2, dot[1] + 2.2)}]
    elsR = [e for e in elements(plR) if e.tag == "arrow"]
    check("fishhook barbs: every one on the convex side of its arc", [barb_outside(e) for e in elsR] == [True, True, True])
    flipped = copy.deepcopy(elsR[0])
    flipped.set("ArrowheadHead", "HalfRight" if flipped.get("ArrowheadHead") == "HalfLeft" else "HalfLeft")
    check("control: the other barb is read as inside (flag half_head_concave); a full head is not a fishhook",
          barb_outside(flipped) is False and barb_outside(elements(place(_toy(), [{"from": {"atom": 9}, "to": {"atom": 2}}]))[-1]) is None)
    sR.arrows = elsR
    repR = audit(sR)
    check("H-atom abstraction: the ruler finds nothing (no arc over the H it moves, no head pointing at nothing)",
          repR["arrows"] == 3 and repR["unread"] == 0 and repR["flagged"] == 0)
    # the arc from the C-H bond: an arc over the letter of its own H is charged like any other label
    AR = _anchor(sR, specR[1]["from"], "from", kind="1e")
    BR = _anchor(sR, specR[1]["to"], "to", source=specR[1]["from"], kind="1e")
    hbox = sR.atoms["h"]["box"]
    over = []
    for ang in ANGLES:
        for side in (1, -1):
            c = _candidate(sR, AR, BR, ang, side, "1e")
            if c and any(in_box(hbox, p, -1.0) for p in c["arc"] if _dist(p, c["tail"]) > 1.5 and _dist(p, c["head"]) > 1.5):
                over.append(_score(sR, c, [o for o in plR if o is not plR[1]])[1]["label"])
    check("an arc over the letter of an atom of its OWN bond is charged (it was not, through v45)", over and min(over) >= 60.0)
    # a fishhook from a C=C to the carbon that keeps the electron: arriving there is not crossing the bond
    sD = Scene(); sD.bl = 14.4
    for k, x, y in (("1", 66.2, 104.0), ("2", 78.7, 111.2), ("3", 91.1, 104.0)):
        sD.atoms[k] = {"p": (x, y), "g": (x, y), "box": None, "el": "6", "charge": 0, "runs": []}
    sD.bonds = [{"a": "1", "b": "2", "order": 2}, {"a": "2", "b": "3", "order": 1}]
    specD = [{"from": {"bond": ["1", "2"]}, "to": {"atom": "2"}, "kind": "1e"}]
    AD, BD = _anchor(sD, specD[0]["from"], "from", kind="1e"), _anchor(sD, specD[0]["to"], "to", source=specD[0]["from"], kind="1e")
    ob = [_score(sD, c, [])[1]["own_bond"] for c in (_candidate(sD, AD, BD, a, s, "1e") for a in ANGLES for s in (1, -1)) if c]
    check("fishhook from a C=C to its own carbon: placed without 'crosses its own bond' (every candidate had it, v45)",
          place(sD, specD)[0]["parts"]["own_bond"] == 0.0 and min(ob) == 0.0)
    cut = dict(place(sD, specD)[0])
    cut["arc"] = [cut["tail"], (71.0, 104.5), (72.0, 101.0), (76.0, 104.0), (78.0, 108.5)]
    check("control: an arc that cuts across the middle of that C=C on its way is still charged for it",
          _score(sD, cut, [])[1]["own_bond"] == 60.0)
    # a lone pair on a ring N whose usual places all face away from where the electrons go (NADH)
    sN = Scene(); sN.bl = 14.4
    for k, x, y, lab in (("n", 0.0, 0.0, "N"), ("a", 0.0, -14.4, None), ("c", 12.47, -21.6, None), ("d", 24.94, -14.4, None),
                         ("e", 24.94, 0.0, None), ("b", 12.47, 7.2, None), ("me", -12.47, 7.2, None)):
        sN.atoms[k] = {"p": (x, y), "g": (x, y), "box": estimate_label_box((x, y), lab, 10.0, "Left") if lab else None,
                       "el": "7" if lab else "6", "charge": 0, "runs": [(lab, False)] if lab else []}
    sN.bonds = [{"a": u, "b": v, "order": 1} for u, v in (("n", "a"), ("a", "c"), ("c", "d"), ("d", "e"), ("e", "b"), ("b", "n"), ("n", "me"))]
    gap = [L for L in lone_pair_sites(sN, "n", toward=(0.0, -7.2)) if L.get("gap")]
    check("lone pair: with only 'below' free and the electrons going up, the free gap upper left is offered (not inside the ring)",
          len(gap) == 1 and gap[0]["dir"][0] < -0.5 and gap[0]["dir"][1] < 0)
    check("control: when a usual place faces the target, no gap place is added; without a target, none either",
          not any(L.get("gap") for L in lone_pair_sites(sN, "n", toward=(0.0, 20.0))) and not any(L.get("gap") for L in lone_pair_sites(sN, "n")))
    aud_scope = audit(_toy())
    check("v53: audit returns explicit checks_covered and not_checked scope list",
          "straight_reaction_arrows" in (aud_scope.get("not_checked") or []) and bool(aud_scope.get("checks_covered")))
    _selftest_heads(check)
    print(f"== curly_arrows selftest: {sum(ok)}/{len(ok)} ==")
    return 0 if all(ok) else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--audit", nargs="+", metavar="CDXML")
    ap.add_argument("--json", metavar="OUT")
    ap.add_argument("--style", choices=tuple(STYLES), help="house style the page is judged in (default: from its heads)")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    if not a.audit:
        ap.error("nothing to do: --selftest or --audit FILE")
    out, bad = {}, 0
    for p in a.audit:
        try:
            r = audit_file(p, style=a.style)
        except Exception as e:  # a file that cannot be read is said, not skipped
            print(f"{p}: NOT READ ({type(e).__name__})")
            continue
        out[p] = {k: v for k, v in r.items() if k != "per_arrow"}
        said = ", ".join(f"{k} {v}" for k, v in list(r["flags"].items()) + list(r["page_flags"].items()) if v) or "no flag"
        s_said = f" ({r['s_curves']} of them S-shaped)" if r.get("s_curves") else ""
        print(f"{p}: {r['arrows']} curved arrows{s_said}, {r['unread']} not followed, {r['scheme_arrows']} on a reaction arrow (not judged), {r['flagged']} flagged, flagged={r['flagged']} ({said}); "
              f"{r['heads']} head style(s), {r['colours']} colour(s); judged as {r['style']} style")
        print(f"  scope note: curved arrows only; not checked: {', '.join(r.get('not_checked') or [])}")
        bad += r["flagged"] + sum(r["page_flags"].values())
    if a.json:
        json.dump(out, open(a.json, "w"), indent=1)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
