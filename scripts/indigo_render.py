#!/usr/bin/env python3
"""indigo_render — ChemDraw-aesthetic rendering backend via Indigo (open-source). Offline.

Runs in the ISOLATED Indigo venv (epam.indigo), quarantined from the RDKit venv:
  <CHEM_SKILL_HOME>/.indigovenv/bin/python indigo_render.py ...
smi2img.py resolves that interpreter (see _resolve.py / $CHEM_INDIGO_PY) and
shells into this when --engine indigo is requested.

  indigo_render.py --smiles "COc1ccc(CC(=O)Cl)cc1" --out x.png [--cdxml x.cdxml] [--kekule]
  indigo_render.py --rxn "CC(=O)Cl.c1ccccc1>>CC(=O)c1ccccc1" --out r.png [--cdxml r.cdxml]
  indigo_render.py --infile drawing.cdxml --out drawing.png        # CDXML/MOL/RXN -> PNG (format conversion)

CDXML output opens directly in ChemDraw (CDX/CDXML is ChemDraw's native format).
"""
import argparse, sys
from indigo import Indigo
from indigo.renderer import IndigoRenderer


def chemdraw_style(ind, size="900,650"):
    """Indigo options tuned toward a clean ChemDraw look."""
    ind.setOption("render-output-format", "png")
    ind.setOption("render-image-size", size)
    ind.setOption("render-background-color", "1,1,1")
    ind.setOption("render-coloring", True)            # colored heteroatoms like ChemDraw
    ind.setOption("render-bond-line-width", 2.0)
    ind.setOption("render-relative-thickness", 1.3)
    ind.setOption("render-implicit-hydrogens-visible", True)
    ind.setOption("render-label-mode", "terminal-hetero")
    ind.setOption("render-stereo-style", "old")       # wedges, no 'abs/rel' text labels
    ind.setOption("render-margins", "16,16")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smiles")
    ap.add_argument("--rxn", help="reaction SMILES 'A.B>>C' (or with agents 'A>cat>C')")
    ap.add_argument("--infile", help="load a CDXML/CDX/MOL/RXN/SDF file and render (format conversion); "
                                     "existing coordinates are preserved (no relayout)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--cdxml", help="also write a ChemDraw-openable CDXML to this path")
    ap.add_argument("--kekule", action="store_true", help="localized double bonds (no aromatic circle)")
    ap.add_argument("--size", default="900,650")
    ap.add_argument("--no-pad", dest="pad", action="store_false",
                    help="v47: do NOT pad the PNG. By default its canvas is padded until all four margins are >= 28.8 pt "
                         "(the drawing rule) and the four numbers are printed; with --no-pad they are only measured and "
                         "printed. For a caller that tiles PNGs itself")
    a = ap.parse_args()

    ind = Indigo()
    rnd = IndigoRenderer(ind)
    chemdraw_style(ind, a.size)

    if a.infile:
        # Format conversion: load a drawing file. MOLECULE FIRST, reaction as the
        # fallback -- the other order is a silent-wrong-output trap (2026-10-16):
        # loadReactionFromFile SUCCEEDS on a CDXML holding a plain molecule, but
        # assigns it no role (0 reactants / 0 products / 0 catalysts), so the
        # renderer draws a bare arrow and nothing else -- no error, no warning.
        # loadMoleculeFromFile fails LOUDLY on a real reaction ("Not a molecule.
        # Found 11 arrows"), so molecule-first turns a silent defect into a caught one.
        # Preserve embedded coordinates (a ChemDraw-drawn layout); only lay out if
        # the file carries none, else we would discard the author's arrangement.
        try:
            obj = ind.loadMoleculeFromFile(a.infile); is_rxn = False
        except Exception:
            obj = ind.loadReactionFromFile(a.infile); is_rxn = True
        mols = list(obj.iterateMolecules()) if is_rxn else [obj]
        has_xyz = False
        for m in mols:
            (m.dearomatize() if a.kekule else m.aromatize())
            try:
                has_xyz = has_xyz or any(any(m.getAtom(i).xyz()[:2]) for i in range(m.countAtoms()))
            except Exception:
                pass
        if not has_xyz:
            obj.layout()
        # Gate: whatever we are about to draw must actually carry atoms. A render
        # with zero atoms is the blank-output failure above; fail rather than ship it.
        drawn = sum(m.countAtoms() for m in (
            list(obj.iterateReactants()) + list(obj.iterateProducts())
            + list(obj.iterateCatalysts()) if is_rxn else mols))
        if drawn == 0:
            sys.exit(f"indigo_render: {a.infile} yielded 0 atoms to draw "
                     f"({'reaction' if is_rxn else 'molecule'} path). Refusing to write a blank image.")
    elif a.rxn:
        obj = ind.loadReaction(a.rxn)
        for m in obj.iterateMolecules():
            (m.dearomatize() if a.kekule else m.aromatize())
        obj.layout()
    elif a.smiles:
        obj = ind.loadMolecule(a.smiles)
        (obj.dearomatize() if a.kekule else obj.aromatize())
        obj.layout()
    else:
        sys.exit("provide --smiles, --rxn, or --infile")

    rnd.renderToFile(obj, a.out)
    # v47: Indigo fits the drawing into its fixed canvas (21 px left at the tight sides, measured); the file states
    # no resolution and the scale follows the molecule, so the margin is counted at png_margin's 300 dpi ("ASSUMED")
    import png_margin                               # same directory; Pillow is looked for only inside
    print(f"wrote {a.out}  (indigo / ChemDraw-style)  {png_margin.padded_report(a.out, pad=a.pad)}")

    if a.cdxml:
        with open(a.cdxml, "w") as f:
            f.write(obj.cdxml())
        print(f"wrote {a.cdxml}  (opens in ChemDraw)")


if __name__ == "__main__":
    main()
