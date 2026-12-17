#!/usr/bin/env python3
"""explain_arrow_placement -- show HOW one curved arrow was chosen, from the real pipeline's own record.

    open_examples.json entry  ->  mechanism_step.py --explain-json   (ChemDraw pass 1 -> place() -> pass 2)
                              ->  assets/explain/<id>_arrow<N>.png   (four panels, below)

    1  the scene place() sees: ChemDraw's pass-1 geometry -- atoms (SMILES index), label boxes,
       reserved charge / lone-pair places
    2  every candidate arc place() scored for this arrow (arc angle x bow side x lone-pair site x aim
       point), coloured by score; the drawn one in red
    3  why it won: the score of the best candidates, broken into the parts _score() adds up
       (lower is better; every part is something a reader would see)
    4  the finished ChemDraw drawing (pass 2, audited by the ruler)

Nothing here re-implements the placement: panels 1-3 are read from the JSON that
`curly_arrows.place(..., trace=[])` filled in during the actual run, and panel 4 is that run's PNG.
Needs licensed macOS ChemDraw 22. Not run in CI.

    CHEM_PY=.venv/bin/python python3 examples/explain_arrow_placement.py --example orgsyn_benzoin_step1 --arrow 1
"""
import argparse
import json
import math
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PY = os.environ.get("CHEM_PY", sys.executable)
ELEMENT = {"1": "H", "6": "C", "7": "N", "8": "O", "9": "F", "12": "Mg", "15": "P", "16": "S", "17": "Cl",
           "35": "Br", "53": "I"}
PART_COLOURS = {   # one hue per family of cost, so the bars read at a glance
    "label": "#c0392b", "own_label": "#e74c3c", "own_letter": "#e57373",
    "bond_cross": "#8e44ad", "bond_near": "#b39ddb", "along_bond": "#9575cd", "own_bond": "#5e35b1",
    "atom_near": "#7f8c8d", "arrow_cross": "#d35400", "arrow_near": "#f0a060",
    "angle": "#2980b9", "short": "#16a085", "wrap": "#1abc9c", "head_misses": "#27ae60",
    "wrong_end": "#f1c40f", "wrong_target": "#b7950b", "lone_pair": "#34495e", "room": "#95a5a6",
}


def run_pipeline(ex, workdir):
    png = os.path.join(workdir, ex["id"] + ".png")
    js = os.path.join(workdir, ex["id"] + ".explain.json")
    cmd = [PY, os.path.join(ROOT, "scripts", "mechanism_step.py"), "--smiles", ex["smiles"], "--out", png,
           "--explain-json", js]
    for a in ex["arrows"]:
        cmd += ["--arrow", a]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if not os.path.exists(js):
        sys.exit(f"mechanism_step.py wrote no explain JSON (exit {p.returncode}):\n{p.stdout[-2000:]}{p.stderr[-2000:]}")
    return png, json.load(open(js, encoding="utf-8")), p.returncode


def draw_scene(ax, d, faint=False):
    from matplotlib.patches import Rectangle
    atoms, idx = d["atoms"], d.get("smiles_index_of_node", {})
    col = "#bbbbbb" if faint else "#222222"
    for b in d["bonds"]:
        p, q = atoms[b["a"]]["p"], atoms[b["b"]]["p"]
        ax.plot([p[0], q[0]], [p[1], q[1]], color=col, lw=1.0 + 0.6 * (b["order"] > 1), zorder=1,
                solid_capstyle="round")
    for k, a in atoms.items():
        if a["box"]:
            x0, y0, x1, y1 = a["box"]
            ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=True, fc="white",
                                   ec="#1f77b4" if not faint else "#cccccc", lw=0.8, zorder=2))
            ax.text(a["p"][0], a["p"][1], ELEMENT.get(a["el"], a["el"]), ha="center", va="center", fontsize=8,
                    color=col, zorder=3)
        if not faint and k in idx:
            dx, dy = _away(d, k)
            r = 7.5 if a["box"] else 4.8
            ax.text(a["p"][0] + dx * r, a["p"][1] + dy * r, str(idx[k]), fontsize=6.5, color="#d62728", zorder=4,
                    ha="center", va="center")
    for s in d["symbols"]:
        x0, y0, x1, y1 = s["box"]
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec="#ff7f0e", ls="--", lw=0.8, zorder=2))


def _away(d, k):
    """Unit vector pointing away from an atom's bonds (where its index can sit without touching ink)."""
    atoms = d["atoms"]
    p = atoms[k]["p"]
    vs = []
    for b in d["bonds"]:
        if k in (b["a"], b["b"]):
            q = atoms[b["b"] if b["a"] == k else b["a"]]["p"]
            n = math.hypot(q[0] - p[0], q[1] - p[1]) or 1.0
            vs.append(((q[0] - p[0]) / n, (q[1] - p[1]) / n))
    if not vs:
        return (0.7, -0.7)
    sx, sy = -sum(v[0] for v in vs), -sum(v[1] for v in vs)
    n = math.hypot(sx, sy)
    if n < 1e-6:                      # bonds cancel (a straight chain): go perpendicular
        return (-vs[0][1], vs[0][0])
    return (sx / n, sy / n)


def frame(ax, d, pad=12.0, arcs=()):
    xs = [a["p"][0] for a in d["atoms"].values()]
    ys = [a["p"][1] for a in d["atoms"].values()]
    for c in arcs:
        xs += [p[0] for p in c["arc"]]
        ys += [p[1] for p in c["arc"]]
    ax.set_xlim(min(xs) - pad, max(xs) + pad)
    ax.set_ylim(max(ys) + pad, min(ys) - pad)       # CDXML y grows downward
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color("#dddddd")


def label_of(c):
    if c["shape"] == "s":
        return "S-curve"
    side = "+" if c["side"] > 0 else "-"
    return f"{c['angle']}° {side}" + (" lp" if c["lone_pair"] else "")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--example", default="orgsyn_benzoin_step1")
    ap.add_argument("--arrow", type=int, default=1, help="1-based arrow number in that example")
    ap.add_argument("--top", type=int, default=8, help="candidates shown in the score panel")
    ap.add_argument("--out", help="default assets/explain/<id>_arrow<N>.png")
    a = ap.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import cm, colors
    from PIL import Image

    examples = {e["id"]: e for e in json.load(open(os.path.join(ROOT, "examples", "open_examples.json"),
                                                   encoding="utf-8"))["examples"]}
    ex = examples[a.example]
    with tempfile.TemporaryDirectory() as tmp:
        png, d, code = run_pipeline(ex, tmp)
        final = Image.open(png).convert("RGBA")
        bg = Image.new("RGBA", final.size, (255, 255, 255, 255))
        final = Image.alpha_composite(bg, final).convert("RGB")
    arr = d["arrows"][a.arrow - 1]
    cands = sorted(arr["candidates"], key=lambda c: c["score"])
    chosen = next(c for c in cands if c["chosen"])

    fig = plt.figure(figsize=(13.5, 10.0), dpi=150)
    gs = fig.add_gridspec(2, 2, width_ratios=(1, 1.05), hspace=0.34, wspace=0.16,
                          left=0.10, right=0.93, top=0.86, bottom=0.08)
    ax1, ax2 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    ax3, ax4 = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

    # 1. scene
    draw_scene(ax1, d)
    frame(ax1, d)
    ax1.set_title("1  What place() sees: ChemDraw's pass-1 geometry\n"
                  "red = SMILES atom index · blue box = label ink\n"
                  "orange dashed = place reserved for a charge or lone pair", fontsize=9, loc="left")

    # 2. candidates
    draw_scene(ax2, d, faint=True)
    lo, hi = cands[0]["score"], cands[-1]["score"]
    norm = colors.LogNorm(vmin=1.0, vmax=max(2.0, hi - lo + 1.0))
    cmap = matplotlib.colormaps["viridis_r"]
    for c in reversed(cands):
        if c["chosen"]:
            continue
        xs, ys = zip(*c["arc"])
        ax2.plot(xs, ys, color=cmap(norm(c["score"] - lo + 1.0)), lw=0.7, alpha=0.55, zorder=3)
    xs, ys = zip(*chosen["arc"])
    ax2.plot(xs, ys, color="#d62728", lw=2.4, zorder=5)
    ax2.fill(*zip(*chosen["head_poly"]), color="#d62728", zorder=6)
    ax2.plot(*chosen["tail"], "o", ms=4, color="#d62728", zorder=6)
    frame(ax2, d, pad=26.0, arcs=[chosen])
    sm = cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, ax=ax2, fraction=0.035, pad=0.01)
    cb.set_label("score − best + 1  (log)", fontsize=7.5)
    cb.ax.tick_params(labelsize=7)
    spec = ex["arrows"][a.arrow - 1]
    ax2.set_title(f"2  All {len(cands)} candidates scored for arrow {a.arrow} ({spec})\n"
                  f"arc angle × bow side (±) × lone-pair site × aim point\n"
                  f"drawn = red: {label_of(chosen)}, score {chosen['score']:.1f}", fontsize=9, loc="left")

    # 3. score breakdown
    shown = cands[:a.top]
    if chosen not in shown:
        shown = shown[:-1] + [chosen]
    parts = sorted({k for c in shown for k, v in c["parts"].items() if abs(v) > 1e-9})
    y = list(range(len(shown)))[::-1]
    for yy, c in zip(y, shown):
        left_pos, left_neg = 0.0, 0.0
        for k in parts:
            v = c["parts"].get(k, 0.0)
            if abs(v) < 1e-9:
                continue
            if v >= 0:
                ax3.barh(yy, v, left=left_pos, color=PART_COLOURS.get(k, "#999999"), height=0.62, edgecolor="white",
                         lw=0.5)
                left_pos += v
            else:
                ax3.barh(yy, v, left=left_neg, color=PART_COLOURS.get(k, "#999999"), height=0.62, edgecolor="white",
                         lw=0.5, hatch="//")
                left_neg += v
        ax3.text(left_pos + 0.8, yy, f"{c['score']:.1f}", va="center", fontsize=7.5,
                 fontweight="bold" if c["chosen"] else "normal", color="#d62728" if c["chosen"] else "#333333")
    ax3.set_yticks(y)
    ax3.set_yticklabels([("▶ " if c["chosen"] else "") + label_of(c) for c in shown], fontsize=8)
    for t, c in zip(ax3.get_yticklabels(), shown):
        if c["chosen"]:
            t.set_color("#d62728")
    ax3.axvline(0, color="#555555", lw=0.6)
    ax3.set_xlabel("score parts (lower total wins; hatched = bonus for room around the arc)", fontsize=8)
    ax3.tick_params(axis="x", labelsize=7.5)
    handles = [plt.Rectangle((0, 0), 1, 1, color=PART_COLOURS.get(k, "#999999")) for k in parts]
    xmax = max(sum(v for v in c["parts"].values() if v > 0) for c in shown)
    ax3.set_xlim(min(-10.0, min(sum(v for v in c["parts"].values() if v < 0) for c in shown) - 2), xmax * 1.55)
    ax3.legend(handles, parts, fontsize=7, ncol=1, loc="center right", frameon=False, title="cost part",
               title_fontsize=7.5)
    for s in ("top", "right"):
        ax3.spines[s].set_visible(False)
    ax3.set_title(f"3  Why it won: the {len(shown)} lowest-scoring candidates, cost by cost (curly_arrows._score)",
                  fontsize=9, loc="left")

    # 4. final
    ax4.imshow(final)
    ax4.axis("off")
    ax4.set_title("4  Pass 2: arrows written into ChemDraw's own document, audited by the ruler\n"
                  f"(mechanism_step.py exit {code}; editable .cdxml kept beside the PNG)", fontsize=9, loc="left")

    fig.suptitle(f"How an arrow is placed — {ex['title']}", fontsize=12, x=0.05, ha="left", y=0.965)
    fig.text(0.05, 0.93, f"SMILES {ex['smiles']}   ·   arrows {'  |  '.join(ex['arrows'])}", fontsize=8,
             family="monospace", color="#444444")
    out = a.out or os.path.join(ROOT, "assets", "explain", f"{a.example}_arrow{a.arrow}.png")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    fig.savefig(out, facecolor="white", bbox_inches="tight", pad_inches=0.45)
    print(f"wrote {out}  ({len(cands)} candidates; drawn {label_of(chosen)} score {chosen['score']:.2f}; "
          f"runner-up {cands[1]['score'] if len(cands) > 1 and cands[0] is chosen else cands[0]['score']:.2f})")


if __name__ == "__main__":
    main()
