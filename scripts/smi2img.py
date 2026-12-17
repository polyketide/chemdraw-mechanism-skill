#!/usr/bin/env python3
"""smi2img — SMILES → 2D structure image (PNG/SVG), ACS-1996 style by default.

Offline. Part of the chem-structure-studio skill.

Examples:
  python smi2img.py --smiles "O=C1CCC(CC(=O)O)C1C/C=C\\CC" --out ja.png
  python smi2img.py --smiles "<smi>" --out x.svg --svg --acs --legend "JA-Ile" --atom-index
  python smi2img.py --grid "smi1;smi2;smi3" --legends "A;B;C" --out grid.png --per-row 3
  python smi2img.py --smiles "<smi>" --atom-index --out ix.png          # read atom indices
  python smi2img.py --smiles "<smi>" --highlight-bonds "1-2,1-9" \
      --highlight-color "200,30,30|30,90,200" --out hl.png              # mark named bonds
"""
import argparse, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import acs1996
import png_margin                                 # v47: a PNG's margins (measured, padded to 28.8 pt, printed)
from acs1996 import LABEL_TO_BOND, LINE_TO_BOND   # the ACS Document 1996 preset, one source
from rdkit import Chem
from rdkit.Chem import AllChem, Draw
from rdkit.Chem.Draw import rdMolDraw2D


def prep(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        sys.exit(f"ERROR: could not parse SMILES: {smi}")
    AllChem.Compute2DCoords(m)
    return m


# --- Unicode text in figures -------------------------------------------------
# MEASURED (RDKit 2026.03.3, 2026-10-09): legend text outside ASCII renders as EMPTY
# BOXES with no warning, and setting drawOptions().fontFile to a full-coverage TTF
# (DejaVuSans) does NOT fix it -- the path was tried, the option read back correctly,
# and the output was still boxes. So the only safe behaviour is to REFUSE: a legend
# that silently loses "(4''S)" or an arrow is a wrong figure that still looks finished.
# Put typographic text in the figure CAPTION (manuscript text), not in the artwork.
def check_text_ascii(texts, font_file="", allow=False):
    """Raise on non-ASCII drawn text unless the caller opts in. Returns a font path
    to set (only when one was explicitly given -- never auto-substituted, because
    substitution was measured not to work)."""
    bad = sorted({c for t in texts for c in (t or "") if ord(c) > 127})
    if bad and not allow:
        sys.exit("ERROR: drawn text contains non-ASCII characters " + repr("".join(bad)) +
                 ", which this RDKit build renders as EMPTY BOXES (measured: setting "
                 "--font-file does not fix it). Rewrite the legend in ASCII and put the "
                 "typography in the figure caption, or pass --allow-nonascii to override "
                 "and then LOOK at the output.")
    if font_file and font_file != "auto":
        if not os.path.exists(font_file):
            sys.exit(f"ERROR: --font-file not found: {font_file}")
        return font_file
    return ""


def parse_colour(txt):
    """'200,30,30' or '0.78,0.12,0.12' -> RDKit RGB floats. Accepts 0-255 or 0-1."""
    parts = [float(x) for x in txt.replace(" ", "").split(",")]
    if len(parts) != 3:
        sys.exit(f"ERROR: --highlight-color wants 'r,g,b', got {txt!r}")
    if max(parts) > 1.0:
        parts = [x / 255.0 for x in parts]
    return tuple(parts)


def parse_bonds(mol, spec):
    """'4-5,7-9' (ATOM-index pairs, as printed by --atom-index) -> list of bond indices.

    A pair that is not an actual bond is a hard error, never silently dropped: a
    silently-skipped highlight would publish a figure that marks the wrong bond."""
    out = []
    for tok in [t for t in spec.replace(" ", "").split(",") if t]:
        if "-" not in tok:
            sys.exit(f"ERROR: --highlight-bonds wants 'i-j' atom pairs, got {tok!r}")
        i, j = tok.split("-", 1)
        try:
            i, j = int(i), int(j)
        except ValueError:
            sys.exit(f"ERROR: --highlight-bonds pair not integers: {tok!r}")
        n = mol.GetNumAtoms()
        if not (0 <= i < n and 0 <= j < n):
            sys.exit(f"ERROR: atom index out of range in {tok!r} (molecule has {n} atoms 0..{n-1})")
        b = mol.GetBondBetweenAtoms(i, j)
        if b is None:
            sys.exit(f"ERROR: atoms {i} and {j} are not bonded — run --atom-index and re-read the indices")
        out.append(b.GetIdx())
    return out


def apply_opts(d, mol, acs=True, stereo=True, atom_index=False, acs_scale=4.0,
               font_scale=LABEL_TO_BOND):
    """ACS-1996 mode, scaled uniformly by acs_scale: bonds, line width AND atom labels.
    The work is done by `acs1996.apply_to_rdkit` (one implementation for this function,
    draw_grid and reaction_scheme). 🔴 Until 2026-11-18 the labels did not scale: RDKit's
    ACS mode pins them at 10 px and this function only set `baseFontSize`, which a pinned
    size ignores. At the default acs_scale 4 the label/bond ratio was 0.178 against the ACS
    0.694 (measured from pixels; the numbers are in the helper's docstring).
    font_scale = label size as a fraction of bond length; default 0.694 = ACS Document 1996
    (10 pt label on a 14.4 pt bond). 0 = RDKit chooses."""
    o = d.drawOptions()
    if acs:
        try:
            acs1996.apply_to_rdkit(o, rdMolDraw2D.MeanBondLength(mol), acs_scale, font_scale)
        except Exception as e:
            sys.stderr.write(f"[warn] ACS1996 mode unavailable ({e}); using default style\n")
    o.addStereoAnnotation = stereo
    o.addAtomIndices = atom_index
    return o


def draw_single(smi, out, svg=False, acs=True, stereo=True, atom_index=False,
                legend="", w=-1, h=-1, acs_scale=4.0, font_scale=0.694,
                hl_bonds="", hl_colors="", hl_width=2.0, font_file="", allow_nonascii=False, pad=True):
    mol = prep(smi)
    # ACS mode flexes canvas with w=h=-1; for non-ACS give a real size
    if not acs and (w < 0 or h < 0):
        w, h = 900, 650
    D = rdMolDraw2D.MolDraw2DSVG if svg else rdMolDraw2D.MolDraw2DCairo
    d = D(w, h)
    o = apply_opts(d, mol, acs, stereo, atom_index, acs_scale, font_scale)
    ff = check_text_ascii([legend], font_file, allow_nonascii)
    if ff:
        o.fontFile = ff
    bonds, bcols = None, None
    if hl_bonds:
        bonds = parse_bonds(mol, hl_bonds)
        o.highlightBondWidthMultiplier = int(max(hl_width, 1))
        if hl_colors:
            cols = [parse_colour(c) for c in hl_colors.split("|") if c.strip()]
            bcols = {b: cols[k % len(cols)] for k, b in enumerate(bonds)}
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol, legend=legend,
                                       highlightBonds=bonds,
                                       highlightBondColors=bcols)
    d.FinishDrawing()
    data = d.GetDrawingText()
    mode = "w" if svg else "wb"
    with open(out, mode) as f:
        f.write(data)
    # v47: RDKit's canvas ends 1.4-3.8 pt from the drawing (measured, read at 300 dpi). The file states no
    # resolution: in ACS mode one pt is acs_scale px; png_margin counts at that or at 300 dpi, whichever is finer
    note = "" if svg else "  " + png_margin.padded_report(out, pad=pad, assume_dpi=72.0 * acs_scale if acs else None)
    print(f"wrote {out}  ({Chem.MolToSmiles(mol)})" + note)


def draw_grid(smis, legends, out, per_row=3, acs=True, stereo=True, sub=(450, 350),
              acs_scale=4.0, font_scale=0.694, hl_bonds="", hl_colors="", hl_width=2.0,
              font_file="", allow_nonascii=False, pad=True):
    mols = [prep(s) for s in smis]
    legs = legends + [""] * (len(mols) - len(legends))
    dopts = rdMolDraw2D.MolDrawOptions()
    if acs:
        try:
            acs1996.apply_to_rdkit(dopts, rdMolDraw2D.MeanBondLength(mols[0]), acs_scale, font_scale)
        except Exception:
            pass
    dopts.addStereoAnnotation = stereo
    ff = check_text_ascii(legs, font_file, allow_nonascii)
    if ff:
        dopts.fontFile = ff
    hl = None
    if hl_bonds:
        # ';'-separated, one group per --grid entry (empty group = no highlight)
        groups = hl_bonds.split(";")
        if len(groups) != len(mols):
            sys.exit(f"ERROR: --highlight-bonds has {len(groups)} ';'-groups but --grid has "
                     f"{len(mols)} molecules — they must line up one-to-one")
        hl = [parse_bonds(m, g) for m, g in zip(mols, groups)]
        dopts.highlightBondWidthMultiplier = int(max(hl_width, 1))
        if hl_colors:
            dopts.setHighlightColour(parse_colour(hl_colors.split("|")[0]))
    img = Draw.MolsToGridImage(mols, molsPerRow=per_row, subImgSize=sub,
                               legends=legs, useSVG=False, drawOptions=dopts,
                               highlightBondLists=hl)
    img.save(out)
    note = png_margin.padded_report(out, pad=pad, assume_dpi=72.0 * acs_scale if acs else None)      # v47
    print(f"wrote {out}  ({len(mols)} mols)  {note}")


sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _resolve import resolve
# Indigo venv: $CHEM_INDIGO_PY override, else <CHEM_SKILL_HOME>/.indigovenv
INDIGO_PY = resolve("CHEM_INDIGO_PY", ".indigovenv", "bin", "python")


def render_indigo(out, cdxml=None, kekule=False, smiles=None, rxn=None, infile=None, pad=True):
    """ChemDraw-aesthetic render via the isolated Indigo venv (subprocess).

    One of smiles / rxn / infile:
      - smiles  : a single molecule         (SMILES -> PNG [+CDXML])
      - rxn     : a reaction SMILES 'A.B>>C' (reaction -> PNG [+CDXML])
      - infile  : a CDXML/CDX/MOL/RXN/SDF    (format conversion -> PNG [+CDXML])
    """
    import subprocess
    if not os.path.exists(INDIGO_PY):
        sys.exit(f"Indigo venv not found at {INDIGO_PY}. Set $CHEM_INDIGO_PY or "
                 f"$CHEM_SKILL_HOME, or set up: python3 -m venv .indigovenv && "
                 f".indigovenv/bin/pip install epam.indigo")
    here = os.path.dirname(os.path.abspath(__file__))
    cmd = [INDIGO_PY, os.path.join(here, "indigo_render.py"), "--out", out]
    if infile:
        cmd += ["--infile", infile]
    elif rxn:
        cmd += ["--rxn", rxn]
    elif smiles:
        cmd += ["--smiles", smiles]
    else:
        sys.exit("render_indigo needs smiles, rxn, or infile")
    if cdxml:
        cmd += ["--cdxml", cdxml]
    if kekule:
        cmd.append("--kekule")
    if not pad:
        cmd.append("--no-pad")                    # v47: indigo_render pads its own PNG
    r = subprocess.run(cmd, capture_output=True, text=True)
    sys.stdout.write(r.stdout)
    if r.returncode != 0:
        sys.exit(r.stderr or "indigo render failed")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smiles")
    ap.add_argument("--grid", help="';'-separated SMILES for a grid")
    ap.add_argument("--legends", default="", help="';'-separated legends for --grid")
    ap.add_argument("--legend", default="")
    ap.add_argument("--out", required=True)
    ap.add_argument("--svg", action="store_true")
    ap.add_argument("--no-acs", dest="acs", action="store_false", help="disable ACS-1996 style")
    ap.add_argument("--no-stereo", dest="stereo", action="store_false")
    ap.add_argument("--atom-index", action="store_true", help="label atom indices (for arrow-pushing specs)")
    ap.add_argument("--per-row", type=int, default=3)
    ap.add_argument("--width", type=int, default=-1)
    ap.add_argument("--height", type=int, default=-1)
    ap.add_argument("--acs-scale", type=float, default=4.0,
                    help="uniform upscale of ACS-1996 geometry (default 4.0)")
    ap.add_argument("--font-scale", type=float, default=LABEL_TO_BOND,
                    help="atom-label font as a fraction of bond length. Default 0.694 = the ACS "
                         "Document 1996 ratio (10 pt label on a 14.4 pt bond); 0 = RDKit auto. "
                         "Value comes from scripts/acs1996.py, not a literal here. It was 0.8 "
                         "until 2026-10-09, i.e. 15%% oversized against the spec")
    ap.add_argument("--engine", choices=["rdkit", "indigo"], default="rdkit",
                    help="rdkit = ACS-1996 (default); indigo = ChemDraw-aesthetic")
    ap.add_argument("--rxn", help="(indigo) reaction SMILES 'A.B>>C' -> ChemDraw-style reaction")
    ap.add_argument("--infile", help="(indigo) load a CDXML/CDX/MOL/RXN/SDF file and render (format conversion)")
    ap.add_argument("--cdxml", help="(indigo only) also write a ChemDraw-openable CDXML")
    ap.add_argument("--kekule", action="store_true", help="(indigo only) localized double bonds")
    ap.add_argument("--highlight-bonds", default="",
                    help="(rdkit) ATOM-index pairs to highlight, e.g. '4-5,7-9'. Run --atom-index "
                         "first to read the indices. With --grid, ';'-separate one group per molecule "
                         "(empty group = none). A pair that is not a bond is an error, not a skip")
    ap.add_argument("--highlight-color", dest="highlight_colors", default="",
                    help="'r,g,b' (0-255 or 0-1); '|'-separate several to colour each highlighted bond "
                         "differently (single-molecule mode; --grid takes the first colour only)")
    ap.add_argument("--highlight-width", type=float, default=2.0,
                    help="highlight stroke width multiplier (default 2.0)")
    ap.add_argument("--font-file", default="",
                    help="explicit TTF for drawn text. NOTE (measured, RDKit 2026.03.3): this does NOT "
                         "give the legend glyph coverage for Greek/arrows/primes -- they still render "
                         "as empty boxes. Kept as an escape hatch for other builds")
    ap.add_argument("--no-pad", dest="pad", action="store_false",
                    help="v47: do NOT pad the PNG. By default its canvas is padded until all four margins are >= 28.8 pt "
                         "(the drawing rule) and the four numbers are printed; with --no-pad they are only measured and "
                         "printed. For a caller that tiles PNGs itself")
    ap.add_argument("--allow-nonascii", action="store_true",
                    help="render non-ASCII drawn text anyway (default: hard error, because this build "
                         "turns it into empty boxes with no warning). If you pass it, LOOK at the output")
    a = ap.parse_args()

    if a.highlight_bonds and (a.engine == "indigo" or a.rxn or a.infile):
        sys.exit("--highlight-bonds is an rdkit-engine feature; drop --engine indigo/--rxn/--infile")

    # Indigo is implied when a reaction / metafile is requested, or asked for explicitly.
    if a.engine == "indigo" or a.rxn or a.infile:
        if not (a.smiles or a.rxn or a.infile):
            sys.exit("indigo engine needs --smiles, --rxn, or --infile")
        render_indigo(a.out, cdxml=a.cdxml, kekule=a.kekule,
                      smiles=a.smiles, rxn=a.rxn, infile=a.infile, pad=a.pad)
        return

    if a.grid:
        smis = [s.strip() for s in a.grid.split(";") if s.strip()]
        legs = [s.strip() for s in a.legends.split(";")] if a.legends else []
        draw_grid(smis, legs, a.out, a.per_row, a.acs, a.stereo,
                  acs_scale=a.acs_scale, font_scale=a.font_scale,
                  hl_bonds=a.highlight_bonds, hl_colors=a.highlight_colors,
                  hl_width=a.highlight_width, font_file=a.font_file,
                  allow_nonascii=a.allow_nonascii, pad=a.pad)
    elif a.smiles:
        draw_single(a.smiles, a.out, a.svg, a.acs, a.stereo, a.atom_index,
                    a.legend, a.width, a.height, a.acs_scale, a.font_scale,
                    hl_bonds=a.highlight_bonds, hl_colors=a.highlight_colors,
                    hl_width=a.highlight_width, font_file=a.font_file,
                    allow_nonascii=a.allow_nonascii, pad=a.pad)
    else:
        sys.exit("provide --smiles or --grid")


if __name__ == "__main__":
    main()
