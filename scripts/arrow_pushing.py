#!/usr/bin/env python3
"""arrow_pushing — publication-quality electron-pushing mechanism figures, offline.

Renders the structure with RDKit, then overlays SMOOTH curly arrows (matplotlib
FancyArrowPatch / anti-aliased bezier) whose endpoints land exactly on atoms / bond
midpoints (via drawer.GetDrawCoords). Follows the circled-charge curved-arrow house convention:
  * 2-electron (heterolytic) = full DOUBLE-barbed arrow with a FILLED triangular head
  * 1-electron (radical/SET)  = single-barbed FISHHOOK (half head)
  * tail = a lone pair (atom anchor) or a bond midpoint (bond anchor)
  * optional ⊕/⊖ formal-charge and lone-pair (:) labels

Spec JSON:
{
 "smiles": "CC(=O)OC",
 "title": "B: nucleophilic addition",
 "arrows": [
   {"from": {"atom": 3}, "to": {"bond": [1,3]}, "kind": "2e", "curve": 0.35, "color": "crimson"},
   {"from": {"bond": [1,2]}, "to": {"atom": 2}, "kind": "2e", "curve": -0.3,  "color": "royalblue"}
 ],
 "labels": [ {"atom": 2, "text": "⊟", "color": "black", "dx": 0.0, "dy": -0.04} ]
}
  python arrow_pushing.py --spec step.json --out step.png
Tip: run `smi2img.py --smiles ... --atom-index` first to read atom indices.
"""
import argparse, io, json, math, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["font.family"] = "Arial Unicode MS"   # CJK + symbols (⊖/⊕/δ)
matplotlib.rcParams["axes.unicode_minus"] = False
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
from matplotlib.path import Path
import matplotlib.patches as mpatches
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D
from PIL import Image

COLORS = {"red": "#C81E1E", "crimson": "#C81E1E", "blue": "#1E4FC8",
          "royalblue": "#1E4FC8", "green": "#0E8A0E", "black": "#111111",
          "purple": "#8A1EA0", "orange": "#D2691E"}


def base_render(mol, w, h, atom_index):
    AllChem.Compute2DCoords(mol)
    d = rdMolDraw2D.MolDraw2DCairo(w, h)
    o = d.drawOptions()
    o.addStereoAnnotation = True
    o.addAtomIndices = atom_index
    o.bondLineWidth = 2
    o.padding = 0.12
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol)
    d.FinishDrawing()
    img = Image.open(io.BytesIO(d.GetDrawingText())).convert("RGB")
    coords = [d.GetDrawCoords(i) for i in range(mol.GetNumAtoms())]
    return img, [(p.x, p.y) for p in coords]


def anchor(coords, spec):
    if "atom" in spec:
        return coords[int(spec["atom"])]
    if "bond" in spec:
        i, j = spec["bond"]
        return ((coords[int(i)][0] + coords[int(j)][0]) / 2.0,
                (coords[int(i)][1] + coords[int(j)][1]) / 2.0)
    sys.exit(f"bad endpoint spec: {spec}")


def bezier_pts(p0, p3, curve, n=60):
    """Quadratic-ish bow: control point offset perpendicular to the chord by `curve`*len."""
    x0, y0 = p0; x3, y3 = p3
    dx, dy = x3 - x0, y3 - y0
    L = math.hypot(dx, dy) or 1.0
    px, py = -dy / L, dx / L
    cx = (x0 + x3) / 2 + px * curve * L
    cy = (y0 + y3) / 2 + py * curve * L
    t = np.linspace(0, 1, n)
    xs = (1 - t) ** 2 * x0 + 2 * (1 - t) * t * cx + t ** 2 * x3
    ys = (1 - t) ** 2 * y0 + 2 * (1 - t) * t * cy + t ** 2 * y3
    return xs, ys


def draw_arrow(ax, p_from, p_to, kind="2e", curve=0.32, color="#C81E1E", lw=2.6):
    # shrink endpoints slightly off the atoms so the arrow doesn't sit on a label
    def shrink(a, b, d):
        ax_, ay = a; bx, by = b
        L = math.hypot(bx - ax_, by - ay) or 1.0
        return (ax_ + (bx - ax_) * d / L, ay + (by - ay) * d / L)
    p0 = shrink(p_from, p_to, 11)
    p3 = shrink(p_to, p_from, 11)
    xs, ys = bezier_pts(p0, p3, curve)
    ax.plot(xs, ys, color=color, lw=lw, solid_capstyle="round", zorder=5)
    # arrowhead from terminal tangent
    tx, ty = xs[-1] - xs[-6], ys[-1] - ys[-6]
    ang = math.atan2(ty, tx)
    hl, hw = 15, 6.2
    tip = (xs[-1], ys[-1])
    left = (tip[0] - hl * math.cos(ang - math.radians(22)),
            tip[1] - hl * math.sin(ang - math.radians(22)))
    right = (tip[0] - hl * math.cos(ang + math.radians(22)),
             tip[1] - hl * math.sin(ang + math.radians(22)))
    if kind in ("1e", "fishhook", "radical"):
        ax.plot([tip[0], left[0]], [tip[1], left[1]], color=color, lw=lw,
                solid_capstyle="round", zorder=6)   # single barb = fishhook
    else:
        ax.add_patch(mpatches.Polygon([tip, left, right], closed=True,
                                      facecolor=color, edgecolor=color, zorder=6))


def render_step(spec, width=820, height=640, atom_index=False, dpi=200):
    """Render one mechanism step (structure + curly arrows + charge/lone-pair labels)
    and return a PIL.Image. Reused by the mechanism-cascade composer."""
    if "[H]" in spec["smiles"]:
        # an H written out in the SMILES is an atom of the step (the proton that moves): RDKit drops
        # it by default, every later atom index then points one atom off or off the end -- through
        # v43 a proton transfer could not be drawn at all (IndexError, seen 2026-12-12 on 2 of 10
        # textbook steps)
        ps = Chem.SmilesParserParams()
        ps.removeHs = False
        mol = Chem.MolFromSmiles(spec["smiles"], ps)
    else:
        mol = Chem.MolFromSmiles(spec["smiles"])
    if mol is None:
        sys.exit(f"bad SMILES: {spec['smiles']}")
    ai = atom_index or spec.get("atom_index", False)
    img, coords = base_render(mol, width, height, ai)
    arr = np.asarray(img)
    H, W = arr.shape[:2]
    extra = 60 if spec.get("title") else 6
    fig, ax = plt.subplots(figsize=(W / 100, (H + extra) / 100), dpi=dpi)
    ax.imshow(arr)
    ax.set_xlim(0, W); ax.set_ylim(H, 0)
    ax.axis("off")
    for ar in spec.get("arrows", []):
        col = COLORS.get(ar.get("color", "red"), ar.get("color", "#C81E1E"))
        draw_arrow(ax, anchor(coords, ar["from"]), anchor(coords, ar["to"]),
                   kind=ar.get("kind", "2e"), curve=float(ar.get("curve", 0.32)),
                   color=col, lw=float(ar.get("lw", 2.6)))
    for lb in spec.get("labels", []):
        x, y = anchor(coords, lb)
        ax.annotate(lb.get("text", ""),
                    (x + lb.get("dx", 0) * W, y + lb.get("dy", 0) * H),
                    color=COLORS.get(lb.get("color", "black"), lb.get("color", "#111111")),
                    fontsize=lb.get("size", 17), fontweight="bold",
                    ha="center", va="center", zorder=7)
    if spec.get("title"):
        ax.set_title(spec["title"], fontsize=14, fontweight="bold", pad=8)
    plt.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
    buf = io.BytesIO()
    plt.savefig(buf, format="png", dpi=dpi, bbox_inches="tight", pad_inches=0.04,
                facecolor="white")
    plt.close()
    buf.seek(0)
    return Image.open(buf).convert("RGB")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--width", type=int, default=820)
    ap.add_argument("--height", type=int, default=640)
    ap.add_argument("--atom-index", action="store_true")
    ap.add_argument("--dpi", type=int, default=200)
    ap.add_argument("--no-pad", dest="pad", action="store_false",
                    help="v47: do NOT pad the PNG. By default its canvas is padded until all four margins are >= 28.8 pt "
                         "(the drawing rule) and the four numbers are printed; with --no-pad they are only measured and "
                         "printed. For a caller that tiles PNGs itself")
    a = ap.parse_args()
    spec = json.load(open(a.spec))
    img = render_step(spec, a.width, a.height, a.atom_index, a.dpi)
    img.save(a.out)
    # v47: the file states no resolution; the figure was drawn at --dpi (png_margin counts the margin at that
    # or at 300 dpi, whichever is finer)
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import png_margin
    note = png_margin.padded_report(a.out, pad=a.pad, assume_dpi=a.dpi) if png_margin.is_png(a.out) else ""
    print(f"wrote {a.out}  ({len(spec.get('arrows', []))} arrow(s), "
          f"{len(spec.get('labels', []))} label(s))" + (f"  {note}" if note else ""))


if __name__ == "__main__":
    main()
