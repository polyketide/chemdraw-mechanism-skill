#!/usr/bin/env python3
"""ACS Document 1996 — the drawing preset, as ONE machine-readable source.

Verbatim from the ACS author guidelines (Chemical Reviews, "Structural Drawings",
read directly at researcher-resources.acs.org 2026-10-09) -> evidence tier [M]:

    As drawing settings, select:
      chain angle, 120o
      bond spacing, 18% of width
      fixed length, 14.4 pt (0.508 cm, 0.2 in.)
      bold width,   2.0 pt (0.071 cm, 0.0278 in.)
      line width,   0.6 pt (0.021 cm, 0.0084 in.)
      margin width, 1.6 pt (0.056 cm, 0.0222 in.)
      hash spacing, 2.5 pt (0.088 cm, 0.0347 in.)
    As text settings, select:
      font, Arial/Helvetica
      size, 10 pt
    Under the preferences, choose: units, points; tolerances, 5 pixels
    Under page setup, choose: paper, US Letter; scale, 100%

WHY A MODULE AND NOT A COMMENT. These values are RATIOS in disguise. A renderer
that scales a drawing must keep line/bond and label/bond fixed, and the way to
make that checkable is to have one place that states them and one gate that
measures the output against it. Before this file existed the two renderers in
this toolbox disagreed about what their own scale factor meant, and one of them
drew bonds at 24% line-to-bond against the 4.2% here.

Not asserted here: how ACS's "margin width" maps onto RDKit's
`additionalAtomLabelPadding` -- the two options are documented in different
units and the correspondence has NOT been verified. Do not translate 1.6 pt
into that option without checking it.
"""

# --- the spec, in points, exactly as ACS writes it -------------------------
CHAIN_ANGLE_DEG   = 120.0
BOND_SPACING_FRAC = 0.18      # of bond width
FIXED_LENGTH_PT   = 14.4      # 0.508 cm, 0.2 in
BOLD_WIDTH_PT     = 2.0
LINE_WIDTH_PT     = 0.6
MARGIN_WIDTH_PT   = 1.6
HASH_SPACING_PT   = 2.5
FONT_FAMILY       = ("Arial", "Helvetica")   # ACS gives both, either is correct
FONT_SIZE_PT      = 10.0

# --- the ratios a renderer must preserve at ANY output scale ---------------
LINE_TO_BOND  = LINE_WIDTH_PT / FIXED_LENGTH_PT    # 0.0417
BOLD_TO_BOND  = BOLD_WIDTH_PT / FIXED_LENGTH_PT    # 0.1389
LABEL_TO_BOND = FONT_SIZE_PT / FIXED_LENGTH_PT     # 0.6944
HASH_TO_BOND  = HASH_SPACING_PT / FIXED_LENGTH_PT  # 0.1736

# Tolerance for the output gates. Rasterization, autocrop and stroke rounding
# move the measured ratio by a few percent of itself; anything outside this is
# a real deviation, not noise. (Measured spread on five label-free molecules:
# line/bond 4.2-4.3% against the 4.17% above.)
RATIO_TOL = 0.30     # +/-30% of the ratio's own value

# --- named presets (v47) -----------------------------------------------------
# ACS Document 1996 above is the DEFAULT and stays the target for a manuscript. The others are opt-in
# (`--preset` in cdxml_scheme / chemdraw_render / normalize_bond_length), and a gate judges a drawing by
# the ratios of the preset it was made with, not by the ACS ones:
#   slide    a structure that goes onto a slide. ACS geometry with the line doubled (the reason is an
#            ESTIMATE, not an observation: scaled to about 0.8 on a 16:9 slide, a 0.6 pt line would be
#            under 0.5 pt). Read 2026-12-12 from the
#            document settings of slide-deck ChemDraw files (bond 14.40, line 1.19 = 2 x 0.595, bold 2.01,
#            hash 2.49, margin 1.59; plain 10 pt labels as drawn). ChemDraw keeps widths in 1/20 pt and
#            saves these back as 1.20 / 2.00 / 2.50 / 1.60.
#   print75  a figure drawn at its final printed size: bonds at 75 % of ACS. The drawing settings of
#            ChemDraw 22's own "Nature Research" stationery (bond 10.80, line 0.5953, bold 1.5591, hash
#            1.7008, margin 1.1905, read from the installed .cds 2026-12-12) with 7 pt labels (the
#            stationery's own are 6 pt). It is NOT a journal's official template under another name.
# Chain angle, bond spacing and the font family are the same in all three.
_PRESET_KEYS = ("FIXED_LENGTH_PT", "LINE_WIDTH_PT", "BOLD_WIDTH_PT", "HASH_SPACING_PT", "MARGIN_WIDTH_PT",
                "FONT_SIZE_PT")
DEFAULT_PRESET = "acs1996"
PRESETS = {
    "acs1996": dict(title="ACS Document 1996", short="ACS",
                    FIXED_LENGTH_PT=FIXED_LENGTH_PT, LINE_WIDTH_PT=LINE_WIDTH_PT, BOLD_WIDTH_PT=BOLD_WIDTH_PT,
                    HASH_SPACING_PT=HASH_SPACING_PT, MARGIN_WIDTH_PT=MARGIN_WIDTH_PT, FONT_SIZE_PT=FONT_SIZE_PT),
    "slide":   dict(title="slide: ACS geometry, line 1.19 pt", short="slide",
                    FIXED_LENGTH_PT=14.4, LINE_WIDTH_PT=1.19, BOLD_WIDTH_PT=2.01,
                    HASH_SPACING_PT=2.49, MARGIN_WIDTH_PT=1.59, FONT_SIZE_PT=10.0),
    "print75": dict(title="print at final size: bond 10.8 pt, 7 pt labels", short="print75",
                    FIXED_LENGTH_PT=10.8, LINE_WIDTH_PT=0.60, BOLD_WIDTH_PT=1.56,
                    HASH_SPACING_PT=1.70, MARGIN_WIDTH_PT=1.19, FONT_SIZE_PT=7.0),
}
ACTIVE = DEFAULT_PRESET      # the preset this module's constants hold; changed only by use()
_RATIOS = (("line/bond", "LINE_TO_BOND", "LINE_WIDTH_PT"), ("bold/bond", "BOLD_TO_BOND", "BOLD_WIDTH_PT"),
           ("label/bond", "LABEL_TO_BOND", "FONT_SIZE_PT"), ("hash/bond", "HASH_TO_BOND", "HASH_SPACING_PT"))


def preset(name=None):
    """-> the values of a named preset, under THIS module's attribute names (FIXED_LENGTH_PT, LINE_WIDTH_PT,
    ..., LINE_TO_BOND, ...) plus NAME / TITLE / SHORT, so code written against `acs1996` reads a preset the
    same way. None = the active one (acs1996 unless use() was called). An unknown name is refused."""
    import types
    name = ACTIVE if name is None else str(name)
    if name not in PRESETS:
        raise SystemExit(f"ERROR: unknown preset {name!r}; the presets are {', '.join(PRESETS)}")
    v = PRESETS[name]
    ns = types.SimpleNamespace(NAME=name, TITLE=v["title"], SHORT=v["short"], CHAIN_ANGLE_DEG=CHAIN_ANGLE_DEG,
                               BOND_SPACING_FRAC=BOND_SPACING_FRAC, FONT_FAMILY=FONT_FAMILY,
                               **{k: float(v[k]) for k in _PRESET_KEYS})
    for _label, ratio, width in _RATIOS:
        setattr(ns, ratio, getattr(ns, width) / ns.FIXED_LENGTH_PT)
    return ns


def use(name):
    """Make a preset the one THIS PROCESS draws and checks by: the module's constants and ratios are rebound
    to its values, so every reader of `acs1996.X` follows (chemdraw_render's ChemDraw settings, its scale
    target and its bond-length check). -> the name that was active before. For a command-line tool at
    start-up; a module that copied a constant at import time keeps its copy (cdxml_scheme swaps its own
    copies per figure instead and does not call this). None or the active name changes nothing."""
    global ACTIVE
    before = ACTIVE
    if name is None or name == ACTIVE:
        return before
    p = preset(name)
    g = globals()
    for k in _PRESET_KEYS + tuple(r[1] for r in _RATIOS):
        g[k] = getattr(p, k)
    ACTIVE = p.NAME
    return before


def conforms(name, measured, expected=None, tol=RATIO_TOL, preset=None):
    """-> (ok, message). Used by the renderers' self-tests and by the document gate below.

    v47: a drawing is judged by the ratios of the preset it was made with. `preset` names it (default: the
    active one, i.e. ACS Document 1996), and `expected` may be left out when `name` starts with line/bond,
    bold/bond, label/bond or hash/bond -- the preset's own ratio is then the target. Through v46 the target
    was always the ACS one, so a correct slide or final-size document was OUT OF SPEC by construction
    (line/bond 0.0826 and 0.0556 against an ACS window of 0.0292-0.0542)."""
    p = _preset(preset)
    if expected is None:
        key = str(name).split()[0] if str(name).split() else ""
        ratio = {r[0]: r[1] for r in _RATIOS}.get(key)
        if ratio is None:
            raise SystemExit(f"ERROR: conforms({name!r}): no expected value given and the name does not start "
                             f"with one of {', '.join(r[0] for r in _RATIOS)}")
        expected = getattr(p, ratio)
    lo, hi = expected * (1 - tol), expected * (1 + tol)
    ok = lo <= measured <= hi
    return ok, (f"{name}: {measured:.4f} vs {p.SHORT} {expected:.4f} "
                f"(allowed {lo:.4f}-{hi:.4f}) {'OK' if ok else 'OUT OF SPEC'}")


_preset = preset      # conforms() and check_document() take a `preset=` argument of their own


def document_settings(xml):
    """The drawing settings a CDXML DECLARES in its header -> {attribute: float}; an attribute it does not
    write is absent. A declaration, not a measurement: the bond length a fragment is drawn at is measured
    by normalize_bond_length."""
    import re
    m = re.search(r"<CDXML\b[^>]*>", xml, re.S)
    head = m.group(0) if m else ""
    out = {}
    for k in ("BondLength", "LineWidth", "BoldWidth", "HashSpacing", "MarginWidth", "LabelSize", "CaptionSize"):
        v = re.search(r'\b%s="([-\d.]+)"' % k, head)
        if v:
            out[k] = float(v.group(1))
    return out


def document_preset(xml, tol=0.03):
    """-> the name of the preset whose bond, line, bold, hash and label size a CDXML declares, or None.
    0.03 pt: ChemDraw keeps widths in 1/20 pt, so the slide preset's 1.19 / 2.01 / 2.49 come back as
    1.20 / 2.00 / 2.50. The margin width is not compared: it is the one setting ChemDraw's scripting cannot
    set, and a document that never went through this tool keeps ChemDraw's own 2."""
    d = document_settings(xml)
    if "BondLength" not in d or "LineWidth" not in d:
        return None
    for name in PRESETS:
        p = preset(name)
        pairs = (("BondLength", p.FIXED_LENGTH_PT), ("LineWidth", p.LINE_WIDTH_PT), ("BoldWidth", p.BOLD_WIDTH_PT),
                 ("HashSpacing", p.HASH_SPACING_PT), ("LabelSize", p.FONT_SIZE_PT))
        if all(abs(d[k] - want) <= tol for k, want in pairs if k in d):
            return name
    return None


def check_document(xml, preset=None, bond=None):
    """The style gate on a CDXML document -> (ok, [message, ...], preset name). The widths and the label size
    the header declares, over `bond` (the bond length the structures are DRAWN at when the caller has
    measured it; else the declared BondLength), each judged by the named preset's own ratio."""
    p = _preset(preset)
    d = document_settings(xml)
    bl = bond or d.get("BondLength")
    if not bl:
        return False, ["no BondLength in the document header and no measured bond length given"], p.NAME
    msgs, ok_all = [], True
    for (label, _ratio, _w), attr in zip(_RATIOS, ("LineWidth", "BoldWidth", "LabelSize", "HashSpacing")):
        if attr not in d:
            continue
        ok, msg = conforms(label, d[attr] / bl, preset=p.NAME)
        msgs.append(msg)
        ok_all &= ok
    return ok_all, msgs, p.NAME


def apply_to_rdkit(o, mean_bond, acs_scale=1.0, font_scale=LABEL_TO_BOND, _legacy_pinned_font=False):
    """Switch an RDKit `MolDrawOptions` to ACS Document 1996 and scale it UNIFORMLY.

    The ONE place where this toolbox turns the preset on (smi2img single + grid,
    reaction_scheme). Each renderer used to carry its own copy of these lines, and
    every copy had the same hole:

    🔴 `SetACS1996Mode` PINS the atom label: it sets `fixedFontSize = 10` (pixels).
       A pinned size ignores `baseFontSize`, `maxFontSize` and every scale factor, so
       multiplying `fixedBondLength` / `scalingFactor` / `bondLineWidth` by acs_scale
       grew the skeleton and left the labels at 10 px. Measured from pixels 2026-11-18
       (RDKit 2026.03.3, cap height of the F in CF against the drawn bond):
           acs_scale 1 -> label/bond 0.718     acs_scale 4 -> 0.178     6 -> 0.119
       against the ACS ratio 0.694. The old code set `baseFontSize = 0.694` and its
       comment said that made the labels proportionate; the option was never read.
       Scale 4 is smi2img's DEFAULT, so the default output had the defect.
    Fix: scale the pinned size with everything else.

    font_scale = label size as a fraction of the bond length (default: the ACS ratio).
                 0 / None = let RDKit choose (the pin is removed).
    `_legacy_pinned_font` reproduces the defect; only the self-test uses it, as the
    mutation control that proves the gate below can fail.
    """
    from rdkit.Chem.Draw import rdMolDraw2D
    rdMolDraw2D.SetACS1996Mode(o, mean_bond)
    s = float(acs_scale) if acs_scale else 1.0
    if s != 1.0:
        o.fixedBondLength = o.fixedBondLength * s
        o.scalingFactor = o.scalingFactor * s
        o.bondLineWidth = max(o.bondLineWidth * s, 1.0)
        o.maxFontSize = -1
    if _legacy_pinned_font:
        return o
    if font_scale:
        o.fixedFontSize = max(1, int(round(font_scale * FIXED_LENGTH_PT * s)))
    else:
        o.fixedFontSize = -1
    return o


CAP_HEIGHT_EM = 0.72     # cap height / font size of the face RDKit draws with (DejaVu Sans 0.729, Arial 0.716)


def measured_label_to_bond(acs_scale, legacy=False):
    """-> (ratio, cap_px, bond_px), measured FROM THE RASTER, not read back from the options.

    Draws CF. Bond length = distance between the two atoms' draw coordinates; label size =
    height of the ink around the F atom (the bond is horizontal and lies inside that span, so
    the span is the cap height of 'F'), divided by CAP_HEIGHT_EM."""
    import io
    import math
    import numpy as np
    from PIL import Image
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem.Draw import rdMolDraw2D
    m = Chem.MolFromSmiles("CF"); AllChem.Compute2DCoords(m)
    d = rdMolDraw2D.MolDraw2DCairo(-1, -1)
    apply_to_rdkit(d.drawOptions(), rdMolDraw2D.MeanBondLength(m), acs_scale, LABEL_TO_BOND, _legacy_pinned_font=legacy)
    rdMolDraw2D.PrepareAndDrawMolecule(d, m); d.FinishDrawing()
    a = np.asarray(Image.open(io.BytesIO(d.GetDrawingText())).convert("L")) < 128
    c, f = d.GetDrawCoords(0), d.GetDrawCoords(1)
    bond = math.hypot(c.x - f.x, c.y - f.y)
    x0, x1 = int(max(0, f.x - 0.35 * bond)), int(min(a.shape[1], f.x + 0.35 * bond))
    ys = np.where(a[:, x0:x1].any(1))[0]
    cap = int(ys.max() - ys.min() + 1)
    return (cap / CAP_HEIGHT_EM) / bond, cap, bond


def selftest_rdkit(scales=(1.0, 4.0, 6.0)):
    """Label/bond measured from pixels at several scales, plus the mutation control. -> True/False."""
    ok_all = True
    for s in scales:
        r, cap, bond = measured_label_to_bond(s)
        ok, msg = conforms("label/bond @ acs_scale %g (cap %d px, bond %.1f px)" % (s, cap, bond), r, LABEL_TO_BOND)
        print("  " + msg); ok_all &= ok
    r, cap, bond = measured_label_to_bond(4.0, legacy=True)
    caught = not conforms("x", r, LABEL_TO_BOND)[0]
    print("  mutation control (label left pinned at 10 px, acs_scale 4): ratio %.3f -> %s"
          % (r, "caught" if caught else "NOT CAUGHT: the gate cannot fail"))
    return ok_all and caught


def summary(name=None):
    """One line saying which preset a drawing was set to and checked against (v47: `name`, default the
    active preset; for ACS Document 1996 the line is what it always was)."""
    p = preset(name)
    head = "ACS Document 1996 [M]" if p.NAME == DEFAULT_PRESET else f"preset {p.NAME} ({p.TITLE})"
    return (f"{head}: bond {p.FIXED_LENGTH_PT} pt - line {p.LINE_WIDTH_PT} pt "
            f"- bold {p.BOLD_WIDTH_PT} pt - hash {p.HASH_SPACING_PT} pt - margin {p.MARGIN_WIDTH_PT} pt "
            f"- spacing {p.BOND_SPACING_FRAC:.0%} - chain {p.CHAIN_ANGLE_DEG:.0f} deg "
            f"- {'/'.join(p.FONT_FAMILY)} {p.FONT_SIZE_PT} pt  "
            f"=> line/bond {p.LINE_TO_BOND:.4f}, label/bond {p.LABEL_TO_BOND:.4f}")


def selftest():
    """v47: the presets and the gate that judges by them. No RDKit, no ChemDraw. -> exit code."""
    fails, n, n_ctl = [], 0, 0

    def check(what, ok, control=False):
        nonlocal n, n_ctl
        n += 1
        n_ctl += 1 if control else 0
        if not ok:
            fails.append(f"{n}: {what}")

    def header(p, **over):
        v = dict(BondLength=p.FIXED_LENGTH_PT, LineWidth=p.LINE_WIDTH_PT, BoldWidth=p.BOLD_WIDTH_PT,
                 HashSpacing=p.HASH_SPACING_PT, MarginWidth=p.MARGIN_WIDTH_PT, LabelSize=p.FONT_SIZE_PT)
        v.update(over)
        return "<CDXML " + " ".join(f'{k}="{x:.2f}"' for k, x in v.items()) + "><page/></CDXML>"

    vals = lambda p: (p.FIXED_LENGTH_PT, p.LINE_WIDTH_PT, p.BOLD_WIDTH_PT, p.HASH_SPACING_PT, p.MARGIN_WIDTH_PT,
                      p.FONT_SIZE_PT)
    acs, slide, pr = preset("acs1996"), preset("slide"), preset("print75")
    # the default preset IS the ACS text above, bound to the module's constants and not a second copy
    check("the acs1996 preset is not the ACS numbers / not the default",
          vals(acs) == (14.4, 0.6, 2.0, 2.5, 1.6, 10.0) and DEFAULT_PRESET == "acs1996" and ACTIVE == "acs1996"
          and vals(preset()) == vals(acs)
          and vals(acs) == (FIXED_LENGTH_PT, LINE_WIDTH_PT, BOLD_WIDTH_PT, HASH_SPACING_PT, MARGIN_WIDTH_PT, FONT_SIZE_PT))
    check(f"slide / print75 values: {vals(slide)} {vals(pr)}",
          vals(slide) == (14.4, 1.19, 2.01, 2.49, 1.59, 10.0) and vals(pr) == (10.8, 0.60, 1.56, 1.70, 1.19, 7.0)
          and slide.CHAIN_ANGLE_DEG == 120.0 and pr.BOND_SPACING_FRAC == 0.18)
    # a drawing is judged by ITS preset's ratio ...
    check("a slide or final-size drawing is out of spec under its own preset",
          conforms("line/bond", 1.19 / 14.4, preset="slide")[0] and conforms("line/bond", 0.60 / 10.8, preset="print75")[0]
          and conforms("label/bond", 7.0 / 10.8, preset="print75")[0])
    # ... MUTATION CONTROL: by the ACS ratio (all v46 had) the same two numbers are refused, and the slide
    # ratio is refused under print75 -- a gate that passed everything under any preset would pass the line above
    check("control: the slide / final-size line widths pass the ACS ratio, so the preset changes nothing",
          not conforms("line/bond", 1.19 / 14.4)[0] and not conforms("line/bond", 0.60 / 10.8, preset="acs1996")[0]
          and not conforms("line/bond", 1.19 / 14.4, preset="print75")[0], control=True)
    # the default call and its message are what they were
    msg = conforms("line/bond", LINE_TO_BOND, LINE_TO_BOND)[1]
    check(f"the default message changed: {msg!r}",
          msg == "line/bond: 0.0417 vs ACS 0.0417 (allowed 0.0292-0.0542) OK"
          and summary().startswith("ACS Document 1996 [M]: bond 14.4 pt - line 0.6 pt - bold 2.0 pt - hash 2.5 pt "
                                   "- margin 1.6 pt - spacing 18% - chain 120 deg - Arial/Helvetica 10.0 pt"))
    check("a preset's message / summary does not name the preset",
          " vs slide 0.0826 " in conforms("line/bond", 0.08, preset="slide")[1]
          and summary("print75").startswith("preset print75 (") and "bond 10.8 pt - line 0.6 pt" in summary("print75"))
    # use(): the module's constants follow, and come back
    g = globals()
    before = use("slide")
    during = (g["LINE_WIDTH_PT"], round(g["LINE_TO_BOND"], 4), g["FIXED_LENGTH_PT"], ACTIVE, summary()[:12])
    use("print75")
    during2 = (g["FIXED_LENGTH_PT"], g["FONT_SIZE_PT"], round(g["LABEL_TO_BOND"], 4))
    use(before)
    check(f"use() did not rebind the constants: {during} {during2}",
          before == "acs1996" and during == (1.19, 0.0826, 14.4, "slide", "preset slide")
          and during2 == (10.8, 7.0, 0.6481))
    check("control: after use(<previous>) the constants are not the ACS ones again",
          (g["LINE_WIDTH_PT"], g["FIXED_LENGTH_PT"], g["FONT_SIZE_PT"], ACTIVE) == (0.6, 14.4, 10.0, "acs1996")
          and abs(g["LINE_TO_BOND"] - 0.6 / 14.4) < 1e-12 and use(None) == "acs1996" and ACTIVE == "acs1996",
          control=True)
    # which preset a document declares: each one, the slide values as ChemDraw saves them (1/20 pt), none
    got = [document_preset(header(p)) for p in (acs, slide, pr)]
    cd_slide = header(slide, LineWidth=1.20, BoldWidth=2.00, HashSpacing=2.50, MarginWidth=1.60)
    check(f"document_preset: {got}, ChemDraw-rounded slide {document_preset(cd_slide)}",
          got == ["acs1996", "slide", "print75"] and document_preset(cd_slide) == "slide"
          and document_preset(header(acs, MarginWidth=2.0)) == "acs1996")
    check("control: a header that is no preset (bond 17.0, line 0.75) was given a preset's name",
          document_preset(header(acs, BondLength=17.0, LineWidth=0.75)) is None
          and document_preset("<CDXML><page/></CDXML>") is None, control=True)
    # the document gate: by its own preset OK, by another one refused; a measured bond length is used when given
    ok_s, msgs_s, name_s = check_document(header(slide), preset="slide")
    ok_a, msgs_a, _ = check_document(header(slide))
    check(f"check_document(slide header): by slide {ok_s} {msgs_s[:1]}, by default {ok_a}",
          ok_s and name_s == "slide" and len(msgs_s) == 4 and not ok_a and "OUT OF SPEC" in msgs_a[0])
    ok_m, msgs_m, _ = check_document(header(acs), bond=30.0)
    check("control: an ACS header over structures drawn at 30 pt passed the document gate",
          not ok_m and check_document(header(acs))[0], control=True)
    try:
        preset("nature")
        check("an unknown preset name was accepted", False)
    except SystemExit:
        check("", True)
    for f in fails:
        print("  [FAIL]", f)
    if fails:
        print(f"SELFTEST FAILED — {len(fails)} of {n}")
        return 1
    print(f"SELFTEST OK — {n}/{n} (incl. {n_ctl} mutation controls)")
    return 0


if __name__ == "__main__":
    import sys as _sys
    if "--selftest" in _sys.argv:
        _sys.exit(selftest())
    if "--selftest-rdkit" in _sys.argv:
        _sys.exit(0 if selftest_rdkit() else 1)
    print(summary())
    for n, m, e in (("line/bond", LINE_TO_BOND, LINE_TO_BOND),
                    ("label/bond", LABEL_TO_BOND, LABEL_TO_BOND)):
        print("  " + conforms(n, m, e)[1])
