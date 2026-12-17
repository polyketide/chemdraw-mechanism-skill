#!/usr/bin/env python3
"""normalize_bond_length — bring a LIFTED fragment to the document's bond length, and MEASURE it.

🔴 WHY THIS EXISTS (R1's second failure path, measured 2026-10-15)
R1 says one bond length for the whole figure. The failure the row composer taught us was a
renderer sizing molecules by HEIGHT. This is the other one, and it is quieter: a fragment
composed in from ANOTHER ChemDraw document keeps the bond length it was drawn at, while the
header keeps declaring the right number — so a gate that reads `BondLength="14.40"` is green on a
figure that has two bond lengths.

    frag 11532   (lifted from figure A)   median 14.399 pt   <- agrees with the header
    frag 9429    (lifted from figure A)   median 14.400 pt   <- agrees with the header
    frag 113301  (lifted from figure B)   median 17.145 pt   <- x1.1906, drawn oversize

Knock-on for that one fragment, both ACS Document 1996 invariants broken at once:
    LineWidth/bond = 0.60/17.145 = 0.0350   (ACS 0.0417)
    label/bond     = 10.0/17.145 = 0.583    (ACS 0.694)
Scaling that fragment's COORDINATES to 14.40 pt fixes all three numbers at once, because the
line width and the label size are document-level and stay put: 0.60/14.40 = 0.0417 and
10/14.40 = 0.694.

WHY THIS IS STILL THE AUTHOR'S OWN DRAWING AND NOT A REDRAW
A uniform scale is a similarity transform: connectivity, wedge/hash direction, label text and
every angle are untouched, so the chemistry cannot move. `--selftest` proves it per fragment —
every pairwise node distance changes by the SAME factor, and the InChIKey is unchanged.

WHAT IS SCALED AND WHAT IS NOT (the whole point of being element-aware)
    <n p>                  scaled         atom centre = a coordinate
    <t p>                  scaled         label anchor follows its atom
    <t BoundingBox>        TRANSLATED     glyph box keeps its size: the font is still 10 pt
    <graphic BoundingBox>  TRANSLATED     charge symbol +/- keeps its size, same reason
    <s size=...>           untouched      font size is document-level, not geometry
    <fragment BoundingBox> recomputed     from the result, AFTER the old box is stripped
A naive `p *= k` over the whole file shrinks the label boxes and the charge symbols below their
own glyphs; that is why this is not a one-line sed. Full derivation and the measured numbers:
`references/journal-scheme-contract.md` §4.

USAGE
    normalize_bond_length.py --gate <doc.cdxml>            measure EVERY top-level fragment; exit 1 if any is off
    normalize_bond_length.py --write <frag.xml> <out.xml>   uniform-scale one fragment onto the target
    normalize_bond_length.py --selftest                     13 cases, 8 of them mutation controls
    optional: --target <pt>    (default: the preset's bond length)
              --preset <name>  (v47; acs1996 | slide | print75, default acs1996) the preset the document was
                               made with: its bond length is the target, and with --gate the header's line,
                               bold, hash and label size are judged by ITS ratios and count in the verdict.
                               Without --preset the style lines are printed but the verdict is the bond
                               length alone, as before. The gate always says which preset it checked against.
"""
import json
import math
import os
import re
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
import acs1996                                                          # noqa: E402

TARGET_PT = acs1996.FIXED_LENGTH_PT     # never a literal: R2's single machine-readable source
TOL_PT = 0.02
# The gate's tolerance. Through v45 it was 0.05 -- exactly the 1/20 pt step ChemDraw's own Clean Up
# lands on (measured 2026-12-12: 78 fragments in 52 ChemDraw-saved files have medians of 14.40 or
# 14.35, nothing else), and ChemDraw writes each coordinate to 0.01 pt, which moves a bond by up to
# sqrt(2) x 0.01 = 0.014 pt (-0.0104 pt measured on a real ChemDraw bond, mannich fragment 1004).
# So a figure ChemDraw itself had tidied passed or failed on rounding: 14.3497 failed by 0.0003, and
# 14.349999999999994 failed by float error while 14.350000000000001 passed (8 of the 52 files refused).
# 0.065 = that step + the coordinate rounding (a lone 14.3396 pt ChemDraw bond is 0.0604 off; 0.06
# refused it); one more step (14.33 / 14.47) is still refused, a lifted fragment (17.145 pt) is 2.7 pt off.
GATE_TOL_PT = 0.065


# ---- finding the right object to measure ---------------------------------------
def first_fragment_span(s):
    """(start, end) of the FIRST TOP-LEVEL <fragment>, counting nesting.

    🔴 `<fragment\\b.*?</fragment>` (non-greedy) stops at the first closing tag, and in a
    ChemDraw-authored file that tag belongs to a NESTED condensed-label sub-fragment. Measured
    2026-10-15 on a side chain whose own geometry is 8 bonds (11 counting the label's expansion):
    the non-greedy span reported 3 bonds at 14.35 pt — the wrong object, and it AGREED with the
    target, so the error was invisible. Counting depth keeps the exact bytes (an ElementTree
    round-trip would rewrite them) and returns the whole element.
    """
    start, depth = None, 0
    for t in re.finditer(r"<fragment\b[^>]*?(/?)>|</fragment\s*>", s):
        closing = t.group(0).startswith("</")
        if start is None:
            if closing:
                continue                    # a stray close before any open
            start = t.start()
            if t.group(1) == "/":
                return start, t.end()       # self-closing: the whole element
            depth = 1
            continue
        depth += -1 if closing else (0 if t.group(1) == "/" else 1)
        if depth == 0:
            return start, t.end()
    sys.exit("ERROR: no balanced top-level <fragment> ... </fragment> in this CDXML")


def strip_nested_fragments(frag):
    """`frag` with every nested <fragment>...</fragment> removed, so only its OWN geometry is left."""
    body_start = frag.index(">") + 1
    head, body = frag[:body_start], frag[body_start:]
    while True:
        m = re.search(r"<fragment\b", body)
        if not m:
            return head + body
        i, j = first_fragment_span(body[m.start():])
        body = body[: m.start() + i] + body[m.start() + j:]


# ---- measurement ---------------------------------------------------------------
def bond_lengths(xml):
    """Every bond's drawn length, in pt, from the node coordinates it joins."""
    pos = {}
    for m in re.finditer(r'<n\b[^>]*?\bid="(\d+)"[^>]*?>', xml, re.S):
        p = re.search(r'\bp="(-?[\d.]+)\s+(-?[\d.]+)"', m.group(0))
        if p:
            pos[m.group(1)] = (float(p.group(1)), float(p.group(2)))
    out = []
    for m in re.finditer(r'<b\b[^>]*?>', xml, re.S):
        b = re.search(r'\bB="(\d+)"', m.group(0))
        e = re.search(r'\bE="(\d+)"', m.group(0))
        if b and e and b.group(1) in pos and e.group(1) in pos:
            out.append(math.dist(pos[b.group(1)], pos[e.group(1)]))
    return out


def median(v):
    s = sorted(v)
    n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2


def fragment_bond_median(frag):
    """The fragment's own bond length: median over ITS OWN bonds, nested labels excluded.

    Median, not mean or max: a bond that ends on a condensed label (`Ado`, `CO2H`) is placed by
    the label box, not by the bond length — one such bond measured 18.72 pt where the figure's
    bond length was 14.40. A median is not moved by it; a mean or a max is.
    """
    L = bond_lengths(strip_nested_fragments(frag))
    return median(L) if L else 0.0


def ring_bond_median(xml):
    """Alias kept for callers that measure a single-fragment text (compose_* scripts)."""
    return fragment_bond_median(xml)


def ink_bbox(frag):
    """Node centres UNION every glyph box — the same measurement the composer uses."""
    xs, ys = [], []
    for m in re.finditer(r'\bp="(-?[\d.]+)\s+(-?[\d.]+)"', frag):
        xs.append(float(m.group(1)))
        ys.append(float(m.group(2)))
    for m in re.finditer(r'\bBoundingBox="(-?[\d.]+) (-?[\d.]+) (-?[\d.]+) (-?[\d.]+)"', frag):
        xs += [float(m.group(1)), float(m.group(3))]
        ys += [float(m.group(2)), float(m.group(4))]
    return min(xs), min(ys), max(xs), max(ys)


# ---- the transform -------------------------------------------------------------
def _translate_bb(tag_text, dx, dy):
    def _bb(m):
        v = [float(m.group(i)) for i in range(1, 5)]
        return (f'BoundingBox="{v[0] + dx:.4f} {v[1] + dy:.4f} '
                f'{v[2] + dx:.4f} {v[3] + dy:.4f}"')
    return re.sub(r'\bBoundingBox="(-?[\d.]+) (-?[\d.]+) (-?[\d.]+) (-?[\d.]+)"', _bb, tag_text)


def rescale(xml, k, strip_own_box=True):
    """Uniform scale about the ORIGIN, element-aware (see the module docstring's table).

    `strip_own_box=False` is the SABOTAGE SWITCH case 7 needs, not an option to use in anger.
    """
    def fix_tag(m):
        tag, body = m.group(1), m.group(0)
        pm = re.search(r'\bp="(-?[\d.]+\s+-?[\d.]+)"', body)
        if tag in ("n", "t") and pm:
            ox, oy = (float(v) for v in pm.group(1).split())
            nx, ny = ox * k, oy * k
            body = body.replace(pm.group(0), f'p="{nx:.4f} {ny:.4f}"')
            if tag == "t":                      # glyph box: move, do not resize
                body = _translate_bb(body, nx - ox, ny - oy)
        elif tag == "graphic":                  # charge symbol: move its centre, keep its size
            bm = re.search(r'\bBoundingBox="(-?[\d.]+) (-?[\d.]+) (-?[\d.]+) (-?[\d.]+)"', body)
            if bm:
                v = [float(bm.group(i)) for i in range(1, 5)]
                cx, cy = (v[0] + v[2]) / 2, (v[1] + v[3]) / 2
                body = _translate_bb(body, cx * k - cx, cy * k - cy)
        return body

    out = re.sub(r'<(n|t|graphic)\b[^>]*?>', fix_tag, xml, flags=re.S)

    # 🔴 Strip the fragment's OWN box BEFORE measuring. `ink_bbox` unions every BoundingBox in the
    # text, so measuring first leaves the stale pre-scale box in the union and the result keeps the
    # old bottom-right corner: measured 161.16 x 92.16 pt for a fragment that is really
    # 58.9 x 46.0 pt after a 0.84x scale -- the BOX GREW while the drawing shrank.
    if strip_own_box:
        out = re.sub(r'(<fragment\b[^>]*?)\s*\bBoundingBox="[^"]*"', r'\1', out,
                     count=1, flags=re.S)
    x0, y0, x1, y1 = ink_bbox(out)
    box = f'BoundingBox="{x0:.4f} {y0:.4f} {x1:.4f} {y1:.4f}"'
    if re.search(r'<fragment\b[^>]*?\bBoundingBox="', out, re.S):
        # one box, never two: a second attribute makes the file unparseable, which would turn a
        # measurable defect into a crash somewhere else.
        return re.sub(r'(<fragment\b[^>]*?)\bBoundingBox="[^"]*"', r'\1' + box, out,
                      count=1, flags=re.S)
    return re.sub(r'<fragment\b', '<fragment ' + box, out, count=1)


def normalize(xml, target=None):
    """Scale one fragment so its MEDIAN bond length is `target`. -> (xml, k, before, after)."""
    target = TARGET_PT if target is None else target
    before = fragment_bond_median(xml)
    if not before:
        sys.exit("ERROR: this fragment has no measurable bond")
    k = target / before
    out = rescale(xml, k)
    after = fragment_bond_median(out)
    if abs(after - target) > TOL_PT:
        sys.exit(f"ERROR: normalize landed at {after:.4f} pt, not {target} pt")
    return out, k, before, after


# ---- the gate the composer must call -------------------------------------------
def gate(doc_path, target=None, tol=GATE_TOL_PT):
    """FAIL unless EVERY top-level fragment in a composed document MEASURES `target`.

    This is the check whose absence shipped the defect: the composer read the DECLARED
    `BondLength` and never measured a bond.

    🔴 Parsed with ElementTree, NOT with a regex, and only the DIRECT children of a top-level
    <fragment> are its own geometry — see `first_fragment_span` for what a regex measures instead.
    """
    import xml.etree.ElementTree as ET
    target = TARGET_PT if target is None else target
    root = ET.parse(doc_path).getroot()
    rows = []

    def drawn_fragments(el):
        # v45b: every structure on the page, also one inside a <group> (or any other container) --
        # through v45 `page.findall('fragment')` saw only the page's direct children, and a grouped
        # fragment at 17.145 pt gave ([], []). Never the inside of a node: a fragment nested in an
        # <n> is a condensed label's expansion, not drawn geometry (see first_fragment_span).
        for ch in el:
            if ch.tag == 'fragment':
                yield ch
            elif ch.tag != 'n':
                yield from drawn_fragments(ch)

    for page in root.iter('page'):
        for frag in drawn_fragments(page):
            pos = {n.get('id'): tuple(float(v) for v in n.get('p').split())
                   for n in frag.findall('n') if n.get('p')}
            L = [math.dist(pos[b.get('B')], pos[b.get('E')]) for b in frag.findall('b')
                 if b.get('B') in pos and b.get('E') in pos]
            if L:
                rows.append((frag.get('id'), len(L), median(L)))
    bad = [r for r in rows if abs(r[2] - target) > tol]
    return rows, bad


def gate_preset(doc_path, preset=None, tol=GATE_TOL_PT):
    """v47: the gate for a document made with a named preset (acs1996.PRESETS; None = the active one, ACS
    Document 1996). -> dict(preset, target, rows, bad, style_ok, style) where rows/bad are `gate` against the
    preset's OWN bond length, and style is the header's line / bold / label / hash over the bond length the
    structures are DRAWN at (the median of the fragment medians), each judged by the preset's own ratio.

    Through v46 both judgements were absolute to ACS: a document drawn at 10.8 pt was 156 of 156 fragments
    OFF, and a 1.19 pt line OUT OF SPEC, however correct for what it was made for."""
    P = acs1996.preset(preset)
    rows, bad = gate(doc_path, target=P.FIXED_LENGTH_PT, tol=tol)
    drawn = median([r[2] for r in rows]) if rows else None
    with open(doc_path, encoding="utf-8", errors="replace") as f:
        ok, msgs, _ = acs1996.check_document(f.read(), preset=P.NAME, bond=drawn)
    return dict(preset=P.NAME, target=P.FIXED_LENGTH_PT, rows=rows, bad=bad, style_ok=ok, style=msgs)


# ---- fixtures: SYNTHETIC, so the selftest needs no figure and no network --------
FIXTURE_HDR = ('<?xml version="1.0" encoding="UTF-8" ?>\n'
               '<!DOCTYPE CDXML SYSTEM "https://static.chemistry.revvitycloud.com/cdxml/'
               'CDXML.dtd" >\n'
               '<CDXML BondLength="14.40" LineWidth="0.60" LabelSize="10"><page>\n')
FIXTURE_FTR = '</page></CDXML>\n'

# propan-1-ol drawn at 17.142 pt on a 120-degree chain (the real defect was 17.145): a LIFTED
# fragment that disagrees with the header above. It carries one labelled node (<t> + glyph box),
# one charge-symbol <graphic>, and a stale <fragment BoundingBox> -- the three things a naive
# `p *= k` ruins.
FIXTURE_OFF = (
    '<fragment id="1" BoundingBox="0.00 -14.00 52.00 0.00">\n'
    '  <n id="11" p="0.0000 0.0000" Element="6"/>\n'
    '  <n id="12" p="14.8449 -8.5725" Element="6"/>\n'
    '  <n id="13" p="29.6898 0.0000" Element="6"/>\n'
    '  <n id="14" p="44.5347 -8.5725" Element="8" NumHydrogens="1">\n'
    '    <t p="44.5347 -5.5725" BoundingBox="42.0000 -13.5000 52.0000 -3.5000">'
    '<s font="2" size="10" face="96">OH</s></t>\n'
    '  </n>\n'
    '  <graphic BoundingBox="26.0000 -20.0000 34.0000 -12.0000" GraphicType="Symbol"'
    ' SymbolType="Plus"/>\n'
    '  <b id="21" B="11" E="12"/>\n'
    '  <b id="22" B="12" E="13"/>\n'
    '  <b id="23" B="13" E="14"/>\n'
    '</fragment>\n')

# Same geometry, but node 33 carries a CONDENSED LABEL whose expansion is a NESTED <fragment>
# drawn at 14.35 pt. The nested part is ON target; the fragment's own geometry is not. This is the
# shape that made the non-greedy regex agree with the target while measuring the wrong object.
FIXTURE_NESTED = (
    '<fragment id="2" BoundingBox="0.00 -14.00 52.00 0.00">\n'
    '  <n id="31" p="0.0000 0.0000" Element="6"/>\n'
    '  <n id="32" p="14.8449 -8.5725" Element="6"/>\n'
    '  <n id="33" p="29.6898 0.0000" NodeType="Nickname">\n'
    '    <fragment id="3">\n'
    '      <n id="41" p="29.6898 0.0000" Element="6"/>\n'
    '      <n id="42" p="44.0398 0.0000" Element="6"/>\n'
    '      <n id="43" p="58.3898 0.0000" Element="8"/>\n'
    '      <b id="51" B="41" E="42"/>\n'
    '      <b id="52" B="42" E="43"/>\n'
    '    </fragment>\n'
    '    <t p="29.6898 3.0000" BoundingBox="27.0000 -4.0000 41.0000 6.0000">'
    '<s font="2" size="10">CO2H</s></t>\n'
    '  </n>\n'
    '  <n id="34" p="44.5347 -8.5725" Element="6"/>\n'
    '  <n id="35" p="59.3796 0.0000" Element="6"/>\n'
    '  <n id="36" p="74.2245 -8.5725" Element="6"/>\n'
    '  <b id="61" B="31" E="32"/>\n'
    '  <b id="62" B="32" E="33"/>\n'
    '  <b id="63" B="33" E="34"/>\n'
    '  <b id="64" B="34" E="35"/>\n'
    '  <b id="65" B="35" E="36"/>\n'
    '</fragment>\n')


def _node_points(xml):
    pts = []
    for m in re.finditer(r'<n\b[^>]*?>', xml, re.S):
        p = re.search(r'\bp="(-?[\d.]+)\s+(-?[\d.]+)"', m.group(0))
        if p:
            pts.append((float(p.group(1)), float(p.group(2))))
    return pts


def _glyph_box_sizes(xml):
    out = []
    for m in re.finditer(r'<(t|graphic)\b[^>]*?>', xml, re.S):
        bm = re.search(r'\bBoundingBox="(-?[\d.]+) (-?[\d.]+) (-?[\d.]+) (-?[\d.]+)"', m.group(0))
        if bm:
            v = [float(bm.group(i)) for i in range(1, 5)]
            out.append((round(abs(v[2] - v[0]), 3), round(abs(v[3] - v[1]), 3)))
    return out


def _inchikeys(frag, d):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    p = os.path.join(d, "probe.cdxml")
    with open(p, "w", encoding="utf-8") as f:
        f.write(FIXTURE_HDR + frag + FIXTURE_FTR)
    return [Chem.MolToInchiKey(m) for m in Chem.MolsFromCDXMLFile(p, sanitize=True, removeHs=True)]


def selftest():
    from stereo_gate import _reexec_with_rdkit      # the copy in stereo_gate.py of "find a real RDKit"
    # 🔴 The script path is NOT optional: that helper re-execs `__file__`, which inside
    # stereo_gate.py is stereo_gate.py. Measured 2026-10-15 -- a bare call made this selftest print
    # stereo_gate's `SELFTEST OK — 5/5` and exit 0 with nothing here tested.
    _reexec_with_rdkit(os.path.abspath(__file__))
    import shutil
    import tempfile
    fails, n = [], 0
    d = tempfile.mkdtemp(prefix="nbl_")
    try:
        out, k, before, after = normalize(FIXTURE_OFF)

        n += 1
        if abs(after - TARGET_PT) > TOL_PT:
            fails.append(f"1: bond length {after:.4f} != {TARGET_PT}")

        # 2. SIMILARITY: every pairwise node distance scaled by the SAME k (shape preserved).
        # Tolerance 1e-4, not 0: coordinates are WRITTEN with 4 decimals, so each is rounded by
        # <=1e-4 pt and the shortest distance picks up ~1e-5 of relative spread. Measured 6.3e-07 on the shipped synthetic fixture (5.15e-06 on the real fragment it was ported from).
        # 1e-4 of 14.4 pt is 1.4 nm on the page.
        n += 1
        a, b = _node_points(FIXTURE_OFF), _node_points(out)
        if len(a) != len(b):
            fails.append(f"2: node count changed {len(a)} -> {len(b)}")
        else:
            ratios = [math.dist(b[i], b[j]) / math.dist(a[i], a[j])
                      for i in range(len(a)) for j in range(i + 1, len(a))
                      if math.dist(a[i], a[j]) > 1e-6]
            if ratios and (max(ratios) - min(ratios)) > 1e-4:
                fails.append(f"2: NOT uniform: ratio spread {max(ratios) - min(ratios):.2e}")
            elif ratios and abs(median(ratios) - k) > 1e-4:
                fails.append(f"2: ratio {median(ratios):.6f} != k {k:.6f}")

        n += 1
        if _glyph_box_sizes(FIXTURE_OFF) != _glyph_box_sizes(out):
            fails.append("3: a label / charge-symbol box changed size (the font followed the scale)")

        n += 1
        keys_before, keys_after = _inchikeys(FIXTURE_OFF, d), _inchikeys(out, d)
        if not keys_before or keys_before != keys_after:
            fails.append(f"4: InChIKey changed: {keys_before} -> {keys_after}")

        # 5. MUTATION CONTROL: the fixture must be OFF target, or 1-2 pass for free.
        n += 1
        if abs(before - TARGET_PT) < 1.0:
            fails.append(f"5: the fixture measures {before:.3f} pt, already on target — "
                         f"cases 1-2 would prove nothing")

        # 6. MUTATION CONTROL: the non-greedy regex measures the NESTED sub-fragment and AGREES
        # with the target, while the fragment's own geometry does not. The wrong method is the one
        # that looks right.
        n += 1
        i, j = first_fragment_span(FIXTURE_NESTED)
        own = fragment_bond_median(FIXTURE_NESTED[i:j])
        naive = re.search(r"<fragment\b.*?</fragment>", FIXTURE_NESTED, re.S).group(0)
        naive_med = median(bond_lengths(naive))
        n_own = len(bond_lengths(strip_nested_fragments(FIXTURE_NESTED[i:j])))
        n_naive = len(bond_lengths(naive))
        if not (n_own == 5 and n_naive == 2
                and abs(own - TARGET_PT) > 1.0 and abs(naive_med - TARGET_PT) < 0.1):
            fails.append(f"6: the nesting trap is not reproduced — own={n_own} bonds "
                         f"{own:.3f} pt, non-greedy={n_naive} bonds {naive_med:.3f} pt")

        # 7. MUTATION CONTROL: without stripping the fragment's own stale box, the recomputed box
        # keeps the old corner and comes out LARGER although the drawing shrank.
        n += 1
        bad = rescale(FIXTURE_OFF, k, strip_own_box=False)
        gx = ink_bbox(re.search(r"<fragment\b[^>]*?>", out).group(0))
        bx = ink_bbox(re.search(r"<fragment\b[^>]*?>", bad).group(0))
        if not ((bx[2] - bx[0]) > (gx[2] - gx[0]) + 1.0):
            fails.append(f"7: skipping the strip did NOT inflate the box "
                         f"(stripped {gx[2] - gx[0]:.2f} pt wide, unstripped {bx[2] - bx[0]:.2f})")

        # 8. the GATE fires on a mixed document and passes on the normalized one. An equality
        # judgement needs its inequality partner, or a gate that always returns [] would pass.
        n += 1
        mixed = os.path.join(d, "mixed.cdxml")
        fixed = os.path.join(d, "fixed.cdxml")
        on_target, _k2, _b2, _a2 = normalize(FIXTURE_NESTED)
        with open(mixed, "w", encoding="utf-8") as f:
            f.write(FIXTURE_HDR + FIXTURE_OFF + FIXTURE_NESTED + FIXTURE_FTR)
        with open(fixed, "w", encoding="utf-8") as f:
            f.write(FIXTURE_HDR + out + on_target + FIXTURE_FTR)
        rows_m, bad_m = gate(mixed)
        rows_f, bad_f = gate(fixed)
        if not (len(rows_m) == 2 and len(bad_m) == 2):
            fails.append(f"8: the gate did not fire on the un-normalized document: {rows_m}")
        elif not (len(rows_f) == 2 and not bad_f):
            fails.append(f"8: the gate fires on the normalized document: {rows_f}")

        # 9. the target is BOUND to acs1996, not copied from it. A literal `14.4` has the right
        # value, so a value check alone passes a drifting copy -- the binding is what is asserted.
        n += 1
        import inspect
        bind = [ln for ln in inspect.getsource(sys.modules[__name__]).splitlines()
                if ln.startswith("TARGET_PT")]
        if not bind or "acs1996.FIXED_LENGTH_PT" not in bind[0]:
            fails.append(f"9: TARGET_PT is a literal, not acs1996.FIXED_LENGTH_PT: {bind}")
        elif abs(TARGET_PT - 14.4) > 1e-9:
            fails.append(f"9: acs1996.FIXED_LENGTH_PT is {TARGET_PT} pt, not the ACS 14.4")

        # 10 (v45b). ChemDraw's own Clean Up output passes: it lands on 14.35 pt and writes coordinates to
        # 0.01 pt, so its medians read 14.3497 or, by float error, 14.349999999999994 (43.20 -> 57.55, the
        # coordinates of a real ChemDraw-saved file). Both were refused at 0.05. MUTATION: one step further
        # (14.33) and the other way (14.47) must still be refused, or a gate that passes everything would pass.
        n += 1

        def zigzag(fid, L, n_atoms=5, decimals=2, x0=88.82, y0=87.75):
            ns, bs = [], []
            for i in range(n_atoms):
                x = round(x0 + i * L * math.cos(math.radians(30)), decimals)
                y = round(y0 - (L / 2 if i % 2 else 0.0), decimals)
                ns.append(f'<n id="{fid * 100 + i}" p="{x:.{decimals}f} {y:.{decimals}f}"/>')
                if i:
                    bs.append(f'<b id="{fid * 100 + 50 + i}" B="{fid * 100 + i - 1}" E="{fid * 100 + i}"/>')
            return f'<fragment id="{fid}">' + "".join(ns) + "".join(bs) + '</fragment>\n'
        flat = ('<fragment id="9"><n id="901" p="43.20 41.30"/><n id="902" p="57.55 41.30"/>'
                '<b id="951" B="901" E="902"/></fragment>\n')
        # a lone real ChemDraw bond whose 2-decimal coordinates read 14.3396 pt (0.0604 off): refused at 0.06
        lone = ('<fragment id="8"><n id="801" p="58.15 54.38"/><n id="802" p="66.58 42.78"/>'
                '<b id="851" B="801" E="802"/></fragment>\n')
        cd_like = os.path.join(d, "cd_like.cdxml")
        with open(cd_like, "w", encoding="utf-8") as f:
            f.write(FIXTURE_HDR + zigzag(7, 14.35) + flat + lone + FIXTURE_FTR)
        rows10, bad10 = gate(cd_like)
        meds10 = [r[2] for r in rows10]
        off10 = os.path.join(d, "off_step.cdxml")
        with open(off10, "w", encoding="utf-8") as f:
            f.write(FIXTURE_HDR + zigzag(5, 14.33) + zigzag(6, 14.47) + FIXTURE_FTR)
        rows10b, bad10b = gate(off10)
        if (len(rows10) != 3 or bad10 or not all(abs(m - TARGET_PT) > 0.05 for m in meds10)
                or not any(abs(m - 14.35) > 1e-4 for m in meds10)):
            fails.append(f"10: ChemDraw-like 14.35 pt fragments (2-decimal coordinates) refused or not on the "
                         f"rounding edge: rows {rows10}, bad {bad10}")
        if len(bad10b) != 2:
            fails.append(f"10: fragments at 14.33 / 14.47 pt passed the gate: {rows10b}")

        # 11 (v45b). A fragment inside a <group> is measured (through v45 it was invisible: ([], [])), and a
        # condensed label's nested fragment inside that group still is not.
        n += 1
        grp = os.path.join(d, "group.cdxml")
        with open(grp, "w", encoding="utf-8") as f:
            f.write(FIXTURE_HDR + '<group id="90">' + FIXTURE_OFF + '<group id="91">' + FIXTURE_NESTED
                    + '</group></group>' + FIXTURE_FTR)
        rows11, bad11 = gate(grp)
        if sorted((r[0], r[1]) for r in rows11) != [("1", 3), ("2", 5)] or len(bad11) != 2:
            fails.append(f"11: grouped fragments measured as {rows11} (want fragment 1 with 3 bonds and "
                         f"fragment 2 with its OWN 5 bonds, both off target)")

        # 12 (v47). --preset: a document drawn at 10.8 pt under the print75 header passes its own preset's gate,
        # which says which preset it checked against. MUTATION: the same file without --preset is judged by ACS,
        # as every file was through v46, and is refused.
        n += 1

        def cli(*args):
            import subprocess
            r = subprocess.run([sys.executable, os.path.abspath(__file__)] + list(args), capture_output=True, text=True)
            return r.returncode, r.stdout + r.stderr

        def doc(name, pname, length):
            P = acs1996.preset(pname)
            path = os.path.join(d, name)
            with open(path, "w", encoding="utf-8") as f:
                f.write('<?xml version="1.0" encoding="UTF-8" ?>\n'
                        f'<CDXML BondLength="{P.FIXED_LENGTH_PT:.2f}" LineWidth="{P.LINE_WIDTH_PT:.2f}" '
                        f'BoldWidth="{P.BOLD_WIDTH_PT:.2f}" HashSpacing="{P.HASH_SPACING_PT:.2f}" '
                        f'LabelSize="{P.FONT_SIZE_PT:g}"><page>\n'
                        + zigzag(3, length, decimals=4) + zigzag(4, length, decimals=4) + FIXTURE_FTR)
            return path
        p75 = doc("print75.cdxml", "print75", 10.8)
        rc_p, out_p = cli("--gate", p75, "--preset", "print75")
        rc_d, out_d = cli("--gate", p75)
        if rc_p != 0 or "checked against preset print75" not in out_p or "OUT OF SPEC" in out_p:
            fails.append(f"12: a 10.8 pt document was refused by --preset print75: exit {rc_p}: {out_p[-200:]}")
        if rc_d == 0 or out_d.count("<-- OFF") != 2 or "checked against preset acs1996" not in out_d:
            fails.append(f"12: control -- the 10.8 pt document passed the default (ACS) gate: exit {rc_d}: {out_d[-200:]}")

        # 13 (v47). The style half: a slide document (bonds 14.4 pt, line 1.19 pt) passes --preset slide.
        # MUTATION: judged as ACS on request (--preset acs1996) its line is OUT OF SPEC and the gate fails.
        # Without --preset the verdict is the bond length alone, as in v46 (exit 0), and the line is reported.
        n += 1
        sl = doc("slide.cdxml", "slide", 14.4)
        rc_s, out_s = cli("--gate", sl, "--preset", "slide")
        rc_a, out_a = cli("--gate", sl, "--preset", "acs1996")
        rc_n, out_n = cli("--gate", sl)
        g13 = gate_preset(sl, "slide")
        if rc_s != 0 or "vs slide 0.0826" not in out_s or not g13["style_ok"] or g13["bad"] or g13["preset"] != "slide":
            fails.append(f"13: a slide document was refused by its own preset: exit {rc_s}: {out_s[-200:]}")
        if rc_a == 0 or "line/bond: 0.0826 vs ACS 0.0417" not in out_a or "OUT OF SPEC" not in out_a:
            fails.append(f"13: control -- a 1.19 pt line passed the ACS style gate: exit {rc_a}: {out_a[-200:]}")
        if rc_n != 0 or "OUT OF SPEC" not in out_n or "GATE OK" not in out_n:
            fails.append(f"13: without --preset the verdict is not the bond length alone: exit {rc_n}: {out_n[-200:]}")

        # 14 (post-v47). The file may stand before --gate (reported 2026-12-13: it raised IndexError). Same verdict
        # either way; CONTROL: no file at all is a usage error (exit 2), never a pass.
        n += 1
        rc_f, out_f = cli(p75, "--gate", "--preset", "print75")
        rc_0, out_0 = cli("--gate", "--preset", "print75")
        if rc_f != rc_p or "checked against preset print75" not in out_f:
            fails.append(f"14: FILE --gate does not give the --gate FILE verdict: exit {rc_f} vs {rc_p}: {out_f[-200:]}")
        if rc_0 != 2:
            fails.append(f"14: control -- --gate without a file did not exit 2: exit {rc_0}: {out_0[-200:]}")

        print(f"  scale k = {k:.6f}   bond {before:.3f} -> {after:.3f} pt")
        print(f"  line/bond {acs1996.LINE_WIDTH_PT / after:.4f} (ACS {acs1996.LINE_TO_BOND:.4f})"
              f"   label/bond {acs1996.FONT_SIZE_PT / after:.4f} (ACS {acs1996.LABEL_TO_BOND:.4f})")
        if keys_before:
            print(f"  InChIKey unchanged: {keys_before[0]}")
    finally:
        shutil.rmtree(d, ignore_errors=True)
    for f in fails:
        print("  [FAIL]", f)
    if fails:
        print(f"SELFTEST FAILED — {len(fails)} of {n}")
        return 1
    print(f"SELFTEST OK — {n}/{n} (incl. 9 mutation controls)")
    return 0


def _arg(flag, default=None):
    return sys.argv[sys.argv.index(flag) + 1] if flag in sys.argv else default


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        sys.exit(selftest())
    # v47: --preset names the preset the document was made with (acs1996.PRESETS; refused when unknown)
    PRESET = acs1996.preset(_arg("--preset"))
    by_preset = "--preset" in sys.argv
    target = float(_arg("--target", PRESET.FIXED_LENGTH_PT if by_preset else TARGET_PT))
    if "--gate" in sys.argv:
        # post-v47: `--gate FILE` as documented, and also `FILE --gate` (reported 2026-12-13: that spelling raised
        # IndexError from _arg). No file at all is a usage error, exit 2 -- never a pass.
        nxt = sys.argv.index("--gate") + 1
        doc_path = sys.argv[nxt] if nxt < len(sys.argv) and not sys.argv[nxt].startswith("--") else None
        if doc_path is None:
            values = {sys.argv[i + 1] for i, t in enumerate(sys.argv[:-1]) if t in ("--preset", "--target")}
            cands = [t for t in sys.argv[1:] if not t.startswith("--") and t not in values]
            doc_path = cands[0] if len(cands) == 1 else None
        if doc_path is None or not os.path.exists(doc_path):
            sys.stderr.write(f"usage: normalize_bond_length.py --gate <doc.cdxml> [--preset NAME] "
                             f"({'no file given' if doc_path is None else 'no such file: ' + doc_path})\n")
            sys.exit(2)
        rows, bad = gate(doc_path, target=target)
        for fid, nb, med in rows:
            flag = "" if abs(med - target) <= GATE_TOL_PT else "   <-- OFF"
            print(f"  fragment {fid:>7}  {nb:3} bonds  median {med:7.3f} pt{flag}")
        style = gate_preset(doc_path, PRESET.NAME)
        for msg in style["style"]:
            print("  style  " + msg)
        fail = bool(bad) or (by_preset and not style["style_ok"])
        print("GATE FAIL" if fail
              else "GATE OK — one bond length for the whole figure")
        print(f"checked against preset {PRESET.NAME} ({PRESET.TITLE}): bond {target:g} pt"
              + ("; line, bold, label and hash by this preset's ratios" if by_preset else
                 "; the style lines are reported only (--preset <name> makes them part of the verdict)"))
        sys.exit(1 if fail else 0)
    if "--write" in sys.argv:
        i = sys.argv.index("--write")
        src, dst = sys.argv[i + 1], sys.argv[i + 2]
        out, k, before, after = normalize(open(src, encoding="utf-8").read(), target=target)
        with open(dst, "w", encoding="utf-8") as f:
            f.write(out)
        print(json.dumps({"src": src, "dst": dst, "k": round(k, 6),
                          "bond_before_pt": round(before, 3),
                          "bond_after_pt": round(after, 3),
                          "ink_bbox": [round(v, 2) for v in ink_bbox(out)]}, indent=2))
        sys.exit(0)
    print(__doc__)
