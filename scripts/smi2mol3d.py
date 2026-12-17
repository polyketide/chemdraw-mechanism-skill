#!/usr/bin/env python3
"""smi2mol3d — SMILES -> 3D model (for stereochemistry), offline.

Embeds 3D coords with RDKit ETKDGv3 + MMFF, writes SDF/MOL/PDB, and (if PyMOL is
present) ray-traces a PNG. Use when 2D can't show the stereochemistry clearly.

  python smi2mol3d.py --smiles "C[C@@H](O)[C@H](N)C(=O)O" --out thr --png
  # -> thr.sdf (+ thr.png via PyMOL).  --confs N for a small conformer ensemble.
"""
import argparse, os, subprocess, sys, tempfile
from rdkit import Chem
from rdkit.Chem import AllChem

PYMOL = "/opt/homebrew/bin/pymol"


def embed(smi, confs=1, seed=42):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        sys.exit(f"ERROR: bad SMILES: {smi}")
    m = Chem.AddHs(m)
    p = AllChem.ETKDGv3()
    p.randomSeed = seed
    if confs > 1:
        ids = AllChem.EmbedMultipleConfs(m, numConfs=confs, params=p)
    else:
        ids = [AllChem.EmbedMolecule(m, p)]
    if not ids or ids[0] == -1:
        # fallback to plain embedding
        AllChem.EmbedMolecule(m, useRandomCoords=True, randomSeed=seed)
    try:
        AllChem.MMFFOptimizeMoleculeConfs(m)
    except Exception:
        AllChem.UFFOptimizeMolecule(m)
    return m


def write_files(m, stem):
    sdf = stem + ".sdf"
    w = Chem.SDWriter(sdf)
    for cid in range(m.GetNumConformers()):
        w.write(m, confId=cid)
    w.close()
    Chem.MolToMolFile(m, stem + ".mol")
    try:
        Chem.MolToPDBFile(m, stem + ".pdb")
    except Exception:
        pass
    return sdf


def pymol_png(sdf, png, style="sticks", pad=True):
    if not os.path.exists(PYMOL):
        sys.stderr.write(f"[warn] PyMOL not at {PYMOL}; skipping PNG (SDF written)\n")
        return False
    script = f"""
load {sdf}, mol
hide everything
show {style}, mol
set stick_radius, 0.14
util.cbaw('mol')
set valence, 1
bg_color white
set ray_opaque_background, 1
set ray_shadows, 0
orient mol
zoom mol, 1.5
ray 1200, 900
png {png}, dpi=150
"""
    with tempfile.NamedTemporaryFile("w", suffix=".pml", delete=False) as f:
        f.write(script); pml = f.name
    try:
        r = subprocess.run([PYMOL, "-cq", pml], capture_output=True, text=True, timeout=120)
        if r.returncode != 0:
            sys.stderr.write(f"[warn] PyMOL error:\n{r.stderr[:500]}\n")
        ok = os.path.exists(png)
        if ok:
            # v47: the ray-traced picture states 150 dpi; its margins are measured, and padded if short
            sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
            import png_margin
            print(f"wrote {png}  {png_margin.padded_report(png, pad=pad, assume_dpi=150)}")
        return ok
    finally:
        os.unlink(pml)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smiles", required=True)
    ap.add_argument("--out", required=True, help="output stem (no extension)")
    ap.add_argument("--png", action="store_true", help="also ray-trace a PNG via PyMOL")
    ap.add_argument("--confs", type=int, default=1)
    ap.add_argument("--style", default="sticks", choices=["sticks", "ball_and_stick", "spheres"])
    ap.add_argument("--no-pad", dest="pad", action="store_false",
                    help="v47: do NOT pad the PNG. By default its canvas is padded until all four margins are >= 28.8 pt "
                         "(the drawing rule) and the four numbers are printed; with --no-pad they are only measured and "
                         "printed. For a caller that tiles PNGs itself")
    a = ap.parse_args()
    m = embed(a.smiles, a.confs)
    sdf = write_files(m, a.out)
    print(f"wrote {sdf}  ({m.GetNumConformers()} conf, {m.GetNumAtoms()} atoms)")
    if a.png:
        st = "sticks" if a.style == "ball_and_stick" else a.style
        pymol_png(sdf, a.out + ".png", st, pad=a.pad)


if __name__ == "__main__":
    main()
