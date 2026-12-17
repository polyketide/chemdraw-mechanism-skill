#!/usr/bin/env python3
"""render_gallery -- draw every example in open_examples.json through the real ChemDraw route.

    examples/open_examples.json  ->  assets/gallery/<id>.png + <id>.cdxml   (one per example)
                                 ->  assets/gallery/README_gallery.json      (what each run reported)
                                 ->  assets/gallery_overview.png             (all of them on one sheet)

Each figure is made by `scripts/studio.py mechanism` exactly as a user would run it: ChemDraw pass 1 lays
out the structures, `curly_arrows.place()` places the arrows on ChemDraw's own geometry, pass 2 draws
them, the ruler audits what ChemDraw saved, and the PNG is padded to >= 28.8 pt on every side.

Needs licensed macOS ChemDraw 22 (`studio.py chemdraw --check`). Not run in CI.

    CHEM_PY=.venv/bin/python python3 examples/render_gallery.py            # all examples
    CHEM_PY=.venv/bin/python python3 examples/render_gallery.py --only canonical_diels_alder
"""
import argparse
import json
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PY = os.environ.get("CHEM_PY", sys.executable)
OUT = os.path.join(ROOT, "assets", "gallery")
MARGIN_RE = re.compile(r"margins left ([\d.]+), top ([\d.]+), right ([\d.]+), bottom ([\d.]+) pt")


def flatten_white(png):
    """ChemDraw writes a transparent PNG; on GitHub's dark theme black ink on transparent is invisible.
    The gallery copy is put on white (same size, so the measured margins are unchanged)."""
    from PIL import Image
    im = Image.open(png)
    if im.mode in ("RGBA", "LA", "P"):
        dpi = im.info.get("dpi")
        im = im.convert("RGBA")
        bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
        Image.alpha_composite(bg, im).convert("RGB").save(png, dpi=dpi) if dpi else \
            Image.alpha_composite(bg, im).convert("RGB").save(png)


def render(ex):
    png = os.path.join(OUT, ex["id"] + ".png")
    cmd = [PY, os.path.join(ROOT, "scripts", "studio.py"), "mechanism", "--smiles", ex["smiles"], "--out", png]
    for a in ex["arrows"]:
        cmd += ["--arrow", a]
    p = subprocess.run(cmd, capture_output=True, text=True)
    log = p.stdout + p.stderr
    margins = [tuple(map(float, m)) for m in MARGIN_RE.findall(log)]
    if os.path.exists(png):
        flatten_white(png)
    flags = re.search(r"ruler on the finished drawing: .*flags: (.*)", log)
    ident = re.search(r"identity of the drawn species against the SMILES: (\S+)", log)
    return {"id": ex["id"], "exit": p.returncode, "png": os.path.relpath(png, ROOT),
            "cdxml": os.path.relpath(png[:-4] + ".cdxml", ROOT),
            "min_margin_pt": min(margins[-1]) if margins else None,
            "ruler_flags": flags.group(1).strip() if flags else None,
            "identity": ident.group(1) if ident else None,
            "arrows": re.findall(r"arrow \d+: (.*)", log)}


def overview(results, examples):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image
    by = {e["id"]: e for e in examples}
    ok = [r for r in results if os.path.exists(os.path.join(ROOT, r["png"]))]
    cols = 4
    rows = (len(ok) + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(4.2 * cols, 4.0 * rows), dpi=110)
    for ax in axes.flat:
        ax.axis("off")
    for ax, r in zip(axes.flat, ok):
        ax.imshow(Image.open(os.path.join(ROOT, r["png"])).convert("RGB"))
        t = by[r["id"]]["title"]
        ax.set_title(t if len(t) < 52 else t[:50] + "...", fontsize=8.5, wrap=True)
        ax.text(0.5, -0.02, r["id"], transform=ax.transAxes, ha="center", va="top", fontsize=7, color="#555",
                family="monospace")
    fig.suptitle("chemdraw-mechanism-skill: open examples drawn through ChemDraw 22 (curly_arrows.place)",
                 fontsize=11)
    fig.tight_layout(rect=(0.02, 0.02, 0.98, 0.95))
    dst = os.path.join(ROOT, "assets", "gallery_overview.png")
    fig.savefig(dst, facecolor="white", pad_inches=0.6, bbox_inches="tight")
    return dst


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", action="append", default=[], help="example id (repeatable)")
    ap.add_argument("--no-overview", action="store_true")
    a = ap.parse_args()
    examples = json.load(open(os.path.join(ROOT, "examples", "open_examples.json"), encoding="utf-8"))["examples"]
    todo = [e for e in examples if not a.only or e["id"] in a.only]
    os.makedirs(OUT, exist_ok=True)
    results = []
    for ex in todo:
        r = render(ex)
        results.append(r)
        print(f"{r['id']:40s} exit={r['exit']} margin_min={r['min_margin_pt']} identity={r['identity']} "
              f"ruler_flags={r['ruler_flags']}")
    rep = os.path.join(OUT, "README_gallery.json")
    old = {}
    if a.only and os.path.exists(rep):
        old = {r["id"]: r for r in json.load(open(rep, encoding="utf-8"))}
    old.update({r["id"]: r for r in results})
    merged = [old[e["id"]] for e in examples if e["id"] in old]
    with open(rep, "w", encoding="utf-8") as fh:
        json.dump(merged, fh, indent=1, ensure_ascii=False)
        fh.write("\n")
    if not a.no_overview:
        print("overview:", overview(merged, examples))
    sys.exit(1 if any(r["exit"] != 0 for r in results) else 0)


if __name__ == "__main__":
    main()
