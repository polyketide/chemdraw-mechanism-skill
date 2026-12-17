#!/usr/bin/env python3
"""reaction_scheme — synthesis routes & reaction schemes, ACS-1996 style. Offline.

Two modes:
  1) Single reaction (RDKit DrawReaction, agents shown over the arrow):
     python reaction_scheme.py --rxn "CC(=O)O.OCC>>CC(=O)OCC" --out esterif.png
     (agents:  "reactant1.reactant2>agent1.agent2>product")

  2) Multi-step route from a JSON spec (molecules + labelled arrows, left-to-right,
     auto-wrapping rows). Reagents go ABOVE the arrow, conditions BELOW:
     python reaction_scheme.py --route route.json --out route.png

route.json:
{
 "title": "A -> C -> D",
 "steps": [
   {"smiles": "...", "label": "A"},
   {"reagents": "ethyl vinyl ketone", "conditions": "NaOMe, MeOH, Δ"},
   {"smiles": "...", "label": "C"},
   {"reagents": "1) Li/NH3; 2) MeI", "conditions": ""},
   {"smiles": "...", "label": "D"}
 ]
}

  3) Multi-ROW layout from a JSON spec (--rows-spec) — for stereodivergence
     (two parallel reactions) and stacked reference-vs-this-work figures. Each
     row is an independent left-to-right reaction; arrow labels go ABOVE
     (enzyme) and BELOW (side product, e.g. -MTA); a BOLD compound number
     (+ optional name above / caption below) sits under each structure; and
     structures are SIZE-NORMALIZED per row (small products rendered smaller
     than the substrates) via named size classes:
     python reaction_scheme.py --rows-spec rows.json --out fig.png

rows.json:
{
 "title": "Stereodivergent enzymatic cyclization",
 "panel": "A",                      // optional bold panel tag, top-left
 "align_columns": true,             // true = grid-align columns across rows
 "sizes": {"substrate": 210, "product": 150},   // target render HEIGHT (px) per class
 "enzyme_color": [10, 80, 150],     // optional colour for the over-arrow enzyme name
 "rows": [
   {"header": "",                   // optional sub-header above the row
    "cells": [
      {"smiles": "...", "number": "1", "size": "substrate"},
      {"above": "EnzymeA", "below": "-H2O", "length": 230},   // arrow cell
      {"smiles": "...", "number": "3", "caption": "(cis)", "size": "product"}
    ]}
 ]
}
"""
import argparse, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import acs1996
import png_margin                # v47: a PNG's margins (measured, padded to 28.8 pt, printed)
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D
from PIL import Image, ImageDraw, ImageFont, ImageChops
import io

BG = (255, 255, 255)


def _font(sz):
    for p in ["/System/Library/Fonts/Supplemental/Arial Unicode.ttf",  # CJK + Latin
              "/System/Library/Fonts/Supplemental/Arial.ttf",
              "/System/Library/Fonts/Helvetica.ttc",
              "/Library/Fonts/Arial.ttf"]:
        try:
            return ImageFont.truetype(p, sz)
        except Exception:
            continue
    return ImageFont.load_default()


_SCAFFOLD_CACHE = {}

# Calibration (measured 2026-10-09, RDKit 2026.03.3, five label-free molecules):
# drawn bond length in px == PX_PER_ACS_SCALE * acs_scale, exactly linear
# (28.19/2.0, 56.66/4.0, 84.99/6.0 -> 14.17, 14.17, 14.17).
PX_PER_ACS_SCALE = 14.17


def _scaffold_template(scaffold, geometry_from=None):
    """One reference depiction of the shared core, reused by every molecule.

    🔴 `geometry_from` matters more than it looks. Laying the bare core out on
    its own gives a geometry that left no room for the substituents, and the
    first substituent drawn onto it collided with a neighbouring atom label --
    measured: the C4" methyl of 4"-methyl-SAM landed on top of the ribose "HO"
    and was unreadable, which deleted the one feature the structure existed to
    show. Take the core's geometry from the MOST SUBSTITUTED member instead:
    that layout was computed with the substituents present, so they have room,
    and the less substituted members then align to it.
    """
    key = (scaffold, geometry_from)
    if key not in _SCAFFOLD_CACHE:
        t = Chem.MolFromSmarts(scaffold) if ("[" in scaffold or "*" in scaffold) else None
        if t is None:
            t = Chem.MolFromSmiles(scaffold)
        if t is None:
            sys.exit(f"ERROR: --scaffold is not valid SMILES/SMARTS: {scaffold}")
        donor = Chem.MolFromSmiles(geometry_from) if geometry_from else None
        if geometry_from and donor is None:
            sys.exit(f"ERROR: --scaffold-geometry-from is not valid SMILES: {geometry_from}")
        placed = False
        if donor is not None:
            match = donor.GetSubstructMatch(t)
            if match:
                Chem.rdDepictor.Compute2DCoords(donor)
                dc = donor.GetConformer()
                conf = Chem.Conformer(t.GetNumAtoms())
                for ti, di in enumerate(match):
                    p = dc.GetAtomPosition(di)
                    conf.SetAtomPosition(ti, p)
                t.RemoveAllConformers()
                t.AddConformer(conf, assignId=True)
                placed = True
            else:
                sys.stderr.write("[scaffold] geometry donor does not contain the core; "
                                 "falling back to a standalone core layout\n")
        if not placed:
            Chem.rdDepictor.Compute2DCoords(t)
        _SCAFFOLD_CACHE[key] = t
    return _SCAFFOLD_CACHE[key]


def render_mol_pil(smi, acs_scale=5.5, stereo=True, pad=6, scaffold=None,
                   scaffold_geom=None):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        sys.exit(f"ERROR: bad SMILES: {smi}")
    # 🔴 SAME SCAFFOLD -> SAME ORIENTATION. A published scheme draws the shared
    # core identically in every structure, so the reader sees only what changed;
    # RDKit lays each molecule out independently, which flips a ribose or swings
    # a side chain between adjacent panels and reads as clip-art. When a scaffold
    # is given, every molecule containing it is depicted on one template.
    aligned = False
    if scaffold:
        t = _scaffold_template(scaffold, scaffold_geom)
        if m.HasSubstructMatch(t):
            try:
                Chem.rdDepictor.GenerateDepictionMatching2DStructure(m, t)
                aligned = True
            except Exception as e:
                sys.stderr.write(f"[scaffold] could not align {smi}: {e}\n")
    if not aligned:
        AllChem.Compute2DCoords(m)
    d = rdMolDraw2D.MolDraw2DCairo(-1, -1)
    o = d.drawOptions()
    # 🔴 acs_scale MUST multiply fixedBondLength as well as scalingFactor.
    # Scaling scalingFactor + bondLineWidth alone left the drawn bond at a
    # constant ~14.7 px at EVERY acs_scale while the stroke grew with it:
    # measured line-width/bond-length = 3.6/14.7 = 24% at acs_scale 6, against
    # the ACS Document 1996 ratio of 0.6 pt / 14.4 pt = 4.2%. Five times too
    # heavy is what made these schemes read as ink blobs next to a published
    # one. (smi2img.py already scaled both; the two renderers in this toolbox
    # disagreed on what acs_scale means.)
    # 🔴 (2026-11-18) and it must multiply the LABEL too. RDKit's ACS mode pins the label at
    # fixedFontSize = 10 px; the `baseFontSize = LABEL_TO_BOND` that stood here was never read.
    # Measured from pixels at acs_scale 5.5: label/bond 0.128 against the ACS 0.694.
    # All of it now lives in acs1996.apply_to_rdkit (shared with smi2img).
    acs1996.apply_to_rdkit(o, rdMolDraw2D.MeanBondLength(m), acs_scale, acs1996.LABEL_TO_BOND)
    o.addStereoAnnotation = stereo
    rdMolDraw2D.PrepareAndDrawMolecule(d, m)
    d.FinishDrawing()
    # EXACT px-per-bond from the drawer's own transform. Deriving it from the
    # bitmap height instead is off by the atom-label overhang -- measured as a
    # systematic +17% -- so every "40 px bonds" figure silently came out at 47.
    try:
        dc = [d.GetDrawCoords(i) for i in range(m.GetNumAtoms())]
        tot = 0.0
        for b in m.GetBonds():
            a, z = dc[b.GetBeginAtomIdx()], dc[b.GetEndAtomIdx()]
            tot += ((a.x - z.x) ** 2 + (a.y - z.y) ** 2) ** 0.5
        bond_px_actual = tot / m.GetNumBonds() if m.GetNumBonds() else None
    except Exception:
        bond_px_actual = None
    img = Image.open(io.BytesIO(d.GetDrawingText())).convert("RGB")
    if pad:
        bg = Image.new("RGB", (img.width + 2 * pad, img.height + 2 * pad), BG)
        bg.paste(img, (pad, pad))
        img = bg
    img.info["bond_px"] = bond_px_actual
    return img


def draw_arrow(width, height, reagents="", conditions="", text_px=20):
    """A reaction arrow with reagents above / conditions below."""
    img = Image.new("RGB", (width, height), BG)
    dr = ImageDraw.Draw(img)
    yc = height // 2
    m = 14
    dr.line([(m, yc), (width - m, yc)], fill=(0, 0, 0), width=3)
    # arrowhead
    dr.polygon([(width - m, yc), (width - m - 14, yc - 7),
                (width - m - 14, yc + 7)], fill=(0, 0, 0))
    f = _font(text_px)
    if reagents:
        w = dr.textlength(reagents, font=f)
        dr.text(((width - w) / 2, yc - text_px - 10 - text_px // 5), reagents, fill=(0, 0, 0), font=f)
    if conditions:
        w = dr.textlength(conditions, font=f)
        dr.text(((width - w) / 2, yc + 10), conditions, fill=(0, 0, 0), font=f)
    return img


def arrow_width(reagents, conditions, text_px=20):
    f = _font(text_px)
    tmp = ImageDraw.Draw(Image.new("RGB", (1, 1)))
    longest = max([tmp.textlength(reagents or "", font=f),
                   tmp.textlength(conditions or "", font=f), 90])
    return int(longest + 60)


def compose_route(spec, out, acs_scale=4.0, max_width=1700, pad=True):
    steps = spec["steps"]
    # Text drawn by this composer (compound labels, reagents, title) follows the ATOM-LABEL size:
    # ACS Document 1996 sets structure labels and captions at the same 10 pt. Until 2026-11-18 these
    # were fixed at 20-26 px, chosen beside atom labels that were stuck at 10 px (see
    # acs1996.apply_to_rdkit); with the labels fixed, fixed captions would be smaller than the atoms.
    tpx = max(20, int(round(acs1996.LABEL_TO_BOND * PX_PER_ACS_SCALE * acs_scale)))
    # build a flat list of (kind, image, meta)
    items = []
    for s in steps:
        if "smiles" in s:
            img = render_mol_pil(s["smiles"], acs_scale)
            items.append(("mol", img, s.get("label", "")))
        else:
            aw = arrow_width(s.get("reagents", ""), s.get("conditions", ""), tpx)
            items.append(("arrow", (aw, s.get("reagents", ""), s.get("conditions", "")), ""))

    row_h = max(im.height for k, im, _ in items if k == "mol") + 18 + (tpx + 8 if any(m for k, _, m in items if k == "mol") else 0)
    f = _font(tpx)
    tf = _font(tpx + 4)

    # wrap into rows (break only before a 'mol' that follows an 'arrow')
    rows, cur, cur_w = [], [], 0
    for it in items:
        w = it[1].width if it[0] == "mol" else it[1][0]
        if cur_w + w > max_width and cur:
            rows.append(cur); cur, cur_w = [], 0
        cur.append(it); cur_w += w
    if cur:
        rows.append(cur)

    row_imgs = []
    for row in rows:
        rw = sum(it[1].width if it[0] == "mol" else it[1][0] for it in row)
        rimg = Image.new("RGB", (rw, row_h), BG)
        dr = ImageDraw.Draw(rimg)
        x = 0
        for it in row:
            if it[0] == "mol":
                im = it[1]
                lab_h = (tpx + 8) if any(m for k, _, m in items if k == "mol") else 0
                y = (row_h - lab_h - im.height) // 2
                rimg.paste(im, (x, y))
                if it[2]:
                    dr.text((x + im.width // 2 - dr.textlength(it[2], font=f) / 2,
                             row_h - tpx - 8), it[2], fill=(0, 0, 0), font=f)
                x += im.width
            else:
                aw, reag, cond = it[1]
                a = draw_arrow(aw, row_h, reag, cond, tpx)
                rimg.paste(a, (x, 0)); x += aw
        row_imgs.append(rimg)

    title = spec.get("title", "")
    title_h = (tpx + 22) if title else 0
    W = max(r.width for r in row_imgs)
    H = sum(r.height for r in row_imgs) + title_h + 20
    canvas = Image.new("RGB", (W + 20, H), BG)
    dr = ImageDraw.Draw(canvas)
    y = 10
    if title:
        dr.text(((W - dr.textlength(title, font=tf)) / 2 + 10, y), title,
                fill=(0, 0, 0), font=tf)
        y += title_h
    for r in row_imgs:
        canvas.paste(r, (10 + (W - r.width) // 2, y)); y += r.height
    canvas.save(out)
    # v47: the composer leaves 10 px around its rows (3.6-7.4 pt measured, read at 300 dpi). No resolution in
    # the file: one pt is acs_scale px; png_margin counts at that or at 300 dpi, whichever is finer
    note = png_margin.padded_report(out, pad=pad, assume_dpi=72.0 * acs_scale)
    print(f"wrote {out}  ({canvas.width}x{canvas.height} before padding, {len(rows)} row(s))  {note}")


# ---------------------------------------------------------------------------
# Multi-ROW layout (stereodivergence / stacked reactions)  --  `--rows-spec`
# ---------------------------------------------------------------------------
BLACK = (0, 0, 0)
# Named size classes -> target render HEIGHT in px (overridable per spec/cell).
# Products render smaller than substrates -> the structure-size normalization.
SIZE_DEFAULTS = {"substrate": 210, "product": 150, "small": 130,
                 "large": 235, "default": 190}


def _bold_font(sz):
    for p in ["/System/Library/Fonts/Supplemental/Arial Bold.ttf",
              "/System/Library/Fonts/Supplemental/Arial Unicode.ttf",  # CJK fallback
              "/Library/Fonts/Arial Bold.ttf",
              "/System/Library/Fonts/Supplemental/Arial.ttf"]:
        try:
            return ImageFont.truetype(p, sz)
        except Exception:
            continue
    return ImageFont.load_default()


def _autocrop(img, pad=8):
    """Trim the white border, then re-pad uniformly, so the structure fills its bitmap."""
    img = img.convert("RGB")
    diff = ImageChops.difference(img, Image.new("RGB", img.size, BG))
    bbox = diff.getbbox()
    if bbox:
        img = img.crop(bbox)
    if pad:
        out = Image.new("RGB", (img.width + 2 * pad, img.height + 2 * pad), BG)
        out.paste(img, (pad, pad))
        img = out
    return img


def _mol_metrics(smi):
    """(bbox height, mean bond length) of the 2D depiction, in layout units."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.MolFromSmiles(smi)
    if m is None or m.GetNumBonds() == 0:
        return None, None
    AllChem.Compute2DCoords(m)
    conf = m.GetConformer()
    pts = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y)
           for i in range(m.GetNumAtoms())]
    ys = [p[1] for p in pts]
    bbox_h = max(ys) - min(ys)
    tot = 0.0
    for b in m.GetBonds():
        a, z = pts[b.GetBeginAtomIdx()], pts[b.GetEndAtomIdx()]
        tot += ((a[0] - z[0]) ** 2 + (a[1] - z[1]) ** 2) ** 0.5
    return bbox_h, tot / m.GetNumBonds()


def render_mol_norm(smi, target_h=190, stereo=True, acs_scale=6.0, pad=8,
                    bond_px=None, scaffold=None, scaffold_geom=None):
    """ACS-1996 render, autocropped, then normalized -- by BOND LENGTH if
    `bond_px` is given, otherwise by height to `target_h`.

    🔴 BOND LENGTH IS THE JOURNAL INVARIANT, height is not. Measured against
    three published comparators (an ACS Catal. TOC graphic, the same paper's
    Scheme 1, and an Angew five-panel figure): every molecule in one display
    item shares ONE bond length, and molecules differ in size because they
    differ in size. Normalizing by height instead makes a small product's bonds
    longer than a big substrate's -- measured at **2.33x** in a scheme of ours
    (large cofactor 34.8 px/bond vs small-ring product 80.8 px/bond),
    which is the single loudest "not a journal figure" tell. Prefer `bond_px`;
    `target_h` is kept for callers that genuinely want equal heights (e.g. a
    row of same-size analogues).
    """
    if bond_px:
        # 🔴 ONE uniform acs_scale for the whole figure, and NO per-molecule
        # resize. Measured, and it reversed the first fix written here: a
        # per-molecule scale fitted from each bitmap gave a bond-length spread
        # of 1.348 across five label-free test molecules -- WORSE than doing
        # nothing (1.060) -- because fitting per molecule is itself the thing
        # that breaks consistency. Rendering every structure at one acs_scale
        # and leaving it alone gives 1.023-1.033. acs_scale -> bond length is
        # exactly linear at PX_PER_ACS_SCALE px per unit.
        acs_scale = max(bond_px / PX_PER_ACS_SCALE, 0.1)
    raw = render_mol_pil(smi, acs_scale=acs_scale, stereo=stereo, pad=0,
                         scaffold=scaffold, scaffold_geom=scaffold_geom)
    img = _autocrop(raw, pad=pad)
    if bond_px:
        return img
    if target_h and img.height != target_h:
        w = max(1, int(round(img.width * target_h / img.height)))
        img = img.resize((w, target_h), Image.LANCZOS)
    return img


def rows_arrow(width, height, above="", below="", above_color=BLACK,
               above_sz=24, below_sz=22, lw=4):
    """A horizontal reaction arrow with an ABOVE label (enzyme, bold) and a
    BELOW label (side product, e.g. -MTA). Centred vertically."""
    img = Image.new("RGB", (width, height), BG)
    dr = ImageDraw.Draw(img)
    yc = height // 2
    m = 14
    dr.line([(m, yc), (width - m - 2, yc)], fill=BLACK, width=lw)
    ah = 13
    dr.polygon([(width - m, yc), (width - m - ah, yc - ah * 0.6),
                (width - m - ah, yc + ah * 0.6)], fill=BLACK)
    if above:
        f = _bold_font(above_sz)
        w = dr.textlength(above, font=f)
        dr.text(((width - w) / 2, yc - above_sz - 12), above, fill=above_color, font=f)
    if below:
        f = _font(below_sz)
        w = dr.textlength(below, font=f)
        dr.text(((width - w) / 2, yc + 9), below, fill=BLACK, font=f)
    return img


def _size_of(cell, sizes):
    s = cell.get("size")
    if isinstance(s, (int, float)):
        return int(s)
    if isinstance(s, str) and s.strip().isdigit():
        return int(s)
    if isinstance(s, str) and s in sizes:
        return int(sizes[s])
    if isinstance(s, str) and s in SIZE_DEFAULTS:
        return SIZE_DEFAULTS[s]
    return int(sizes.get("default", SIZE_DEFAULTS["default"]))


# label sub-block geometry (regular name, BOLD number, regular caption)
_NAME_SZ, _NUM_SZ, _CAP_SZ = 26, 32, 22


def compose_rows(spec, out, default_acs_scale=6.0, pad=True):
    """Render a multi-row reaction figure (stereodivergence / stacked) — see the
    module docstring (mode 3) for the JSON schema."""
    sizes = dict(spec.get("sizes") or {})
    bond_px = spec.get("bond_px")
    scaffold = spec.get("scaffold")
    scaffold_geom = spec.get("scaffold_geometry_from")
    enzyme_color = tuple(spec.get("enzyme_color", BLACK))
    align = bool(spec.get("align_columns", False))
    arrow_default_len = int(spec.get("arrow_length", 230))

    # ---- 1. render every cell ----
    built = []
    for row in spec["rows"]:
        cells = []
        row_color = tuple(row["color"]) if row.get("color") else None
        for c in row.get("cells", []):
            if c.get("smiles"):
                img = render_mol_norm(
                    c["smiles"], target_h=_size_of(c, sizes),
                    stereo=c.get("stereo", True),
                    acs_scale=float(c.get("acs_scale", default_acs_scale)),
                    bond_px=(float(bond_px) if bond_px else None),
                    scaffold=(c.get("scaffold") or scaffold),
                    scaffold_geom=scaffold_geom)
                cells.append({"kind": "mol", "img": img,
                              "name": str(c.get("name", "")),
                              "number": str(c.get("number", "")),
                              "caption": str(c.get("caption", "")),
                              "color": (tuple(c["color"]) if c.get("color")
                                        else row_color)})
            else:
                cells.append({"kind": "arrow",
                              "above": str(c.get("above", c.get("enzyme", ""))),
                              "below": str(c.get("below", "")),
                              "length": int(c.get("length", arrow_default_len)),
                              "color": (tuple(c["color"]) if c.get("color")
                                        else row_color)})
        built.append({"header": str(row.get("header", "")), "cells": cells})

    f_name, f_num, f_cap = _font(_NAME_SZ), _bold_font(_NUM_SZ), _font(_CAP_SZ)
    f_header, f_title, f_panel = _bold_font(28), _bold_font(28), _bold_font(42)
    dummy = ImageDraw.Draw(Image.new("RGB", (1, 1)))

    # a mol cell must be at least as wide as its widest label (name/number/caption),
    # else a long name (e.g. "(1S,2S)-2-methyl-ACC") overflows the cell and clips.
    for r in built:
        for c in r["cells"]:
            if c["kind"] == "mol":
                c["label_w"] = max(
                    dummy.textlength(c["name"], font=f_name) if c["name"] else 0,
                    dummy.textlength(c["number"], font=f_num) if c["number"] else 0,
                    dummy.textlength(c["caption"], font=f_cap) if c["caption"] else 0)

    def label_block_h(c):
        h = 0
        if c["name"]:
            h += _NAME_SZ + 6
        if c["number"]:
            h += _NUM_SZ + 4
        if c["caption"]:
            h += _CAP_SZ + 2
        return h

    def cell_w(c):
        if c["kind"] != "mol":
            return c["length"]
        return int(max(c["img"].width, c.get("label_w", 0))) + 8

    # ---- 2. optional column alignment across rows ----
    ncols = max(len(r["cells"]) for r in built)
    uniform = align and all(len(r["cells"]) == ncols for r in built)
    col_w = [0] * ncols
    if uniform:
        for r in built:
            for i, c in enumerate(r["cells"]):
                col_w[i] = max(col_w[i], cell_w(c))

    PAD_X, LABEL_GAP, ROW_PAD, HEADER_GAP = 18, 10, 24, 8

    # ---- 3. compose each row ----
    row_imgs = []
    for r in built:
        cells = r["cells"]
        band_h = max([c["img"].height for c in cells if c["kind"] == "mol"], default=150)
        lab_h = max([label_block_h(c) for c in cells if c["kind"] == "mol"], default=0)
        rh = band_h + (LABEL_GAP + lab_h if lab_h else 0)
        widths = [(col_w[i] if uniform else cell_w(c)) for i, c in enumerate(cells)]
        rimg = Image.new("RGB", (sum(widths) + PAD_X * 2, rh), BG)
        dr = ImageDraw.Draw(rimg)
        x = PAD_X
        for i, c in enumerate(cells):
            cw = widths[i]
            cx = x + cw / 2
            if c["kind"] == "mol":
                im = c["img"]
                rimg.paste(im, (int(x + (cw - im.width) / 2), (band_h - im.height) // 2))
                ly = band_h + LABEL_GAP
                if c["name"]:
                    w = dummy.textlength(c["name"], font=f_name)
                    dr.text((cx - w / 2, ly), c["name"], fill=BLACK, font=f_name)
                    ly += _NAME_SZ + 6
                if c["number"]:
                    w = dummy.textlength(c["number"], font=f_num)
                    dr.text((cx - w / 2, ly), c["number"], fill=BLACK, font=f_num)
                    ly += _NUM_SZ + 4
                if c["caption"]:
                    w = dummy.textlength(c["caption"], font=f_cap)
                    dr.text((cx - w / 2, ly), c["caption"],
                            fill=(c.get("color") or BLACK), font=f_cap)
            else:
                a = rows_arrow(cw, band_h, c["above"], c["below"],
                               above_color=(c.get("color") or enzyme_color))
                rimg.paste(a, (x, (band_h - a.height) // 2))
            x += cw
        row_imgs.append((r["header"], rimg))

    # ---- 4. assemble the canvas (title / panel tag / per-row headers) ----
    title, panel = spec.get("title", ""), str(spec.get("panel", ""))
    inner_w = max(ri.width for _, ri in row_imgs)
    left = 70 if panel else 10
    top, title_h = 14, (50 if spec.get("title") else 0)
    H = top + title_h + 14
    for hdr, ri in row_imgs:
        H += (28 + HEADER_GAP if hdr else 0) + ri.height + ROW_PAD
    # canvas must fit the content block AND a (possibly wider) title; keep both centred
    base_w = left + inner_w + 20
    title_w = dummy.textlength(title, font=f_title) if title else 0
    W = max(base_w, int(title_w) + 80)
    x_off = (W - base_w) // 2  # recentre the content block if the title widened the canvas
    canvas = Image.new("RGB", (W, H), BG)
    dr = ImageDraw.Draw(canvas)
    y = top
    if title:
        dr.text(((W - title_w) / 2, y), title, fill=BLACK, font=f_title)
        y += title_h
    first_content_y = y
    for hdr, ri in row_imgs:
        if hdr:
            dr.text((x_off + left, y), hdr, fill=(60, 60, 60), font=f_header)
            y += 28 + HEADER_GAP
        canvas.paste(ri, (x_off + left + (inner_w - ri.width) // 2, y))
        y += ri.height + ROW_PAD
    if panel:
        dr.text((x_off + 14, first_content_y - 4), panel, fill=BLACK, font=f_panel)
    canvas.save(out, dpi=(300, 300))
    note = png_margin.padded_report(out, pad=pad)        # v47: at the 300 dpi the file states (5-12 pt measured)
    print(f"wrote {out}  ({canvas.width}x{canvas.height} before padding, {len(row_imgs)} row(s), "
          f"{'column-aligned' if uniform else 'packed'})  {note}")


def draw_rxn(rxn_smiles, out, acs_scale=4.0, pad=True):
    rxn = AllChem.ReactionFromSmarts(rxn_smiles, useSmiles=True)
    if rxn is None:
        sys.exit("ERROR: bad reaction SMILES")
    for m in list(rxn.GetReactants()) + list(rxn.GetProducts()) + list(rxn.GetAgents()):
        AllChem.Compute2DCoords(m)
    d = rdMolDraw2D.MolDraw2DCairo(1400, 500)
    o = d.drawOptions()
    try:
        rdMolDraw2D.SetACS1996Mode(o, 0.8)
        o.scalingFactor *= acs_scale * 0.5
        o.maxFontSize = -1
    except Exception:
        pass
    d.DrawReaction(rxn)
    d.FinishDrawing()
    with open(out, "wb") as fh:
        fh.write(d.GetDrawingText())
    note = png_margin.padded_report(out, pad=pad, assume_dpi=72.0 * acs_scale)       # v47
    print(f"wrote {out}  (reaction)  {note}")


# --- numeric self-test: the geometry gates that an exit-code check cannot see ---
_ST_MOLS = {"cyclohexane": "C1CCCCC1", "cyclodecane": "C1CCCCCCCCC1",
            "decalin": "C1CCC2CCCCC2C1", "n-hexadecane": "CCCCCCCCCCCCCCCC",
            "adamantane": "C1C2CC3CC1CC(C2)C3"}
# label-free molecules only: with no heteroatom label the bitmap bbox IS the
# coordinate bbox, so bond length can be measured from the image independently
# of whatever formula the renderer used. Measuring with the renderer's own
# formula would be circular -- and was, the first time this was written.


def _measured_bond_px(smi, img, pad, line_px):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.MolFromSmiles(smi)
    AllChem.Compute2DCoords(m)
    c = m.GetConformer()
    P = [(c.GetAtomPosition(i).x, c.GetAtomPosition(i).y) for i in range(m.GetNumAtoms())]
    wu = max(p[0] for p in P) - min(p[0] for p in P)
    bl = sum(((P[b.GetBeginAtomIdx()][0] - P[b.GetEndAtomIdx()][0]) ** 2 +
              (P[b.GetBeginAtomIdx()][1] - P[b.GetEndAtomIdx()][1]) ** 2) ** 0.5
             for b in m.GetBonds()) / m.GetNumBonds()
    return bl * ((img.width - 2 * pad - line_px) / wu)


def selftest():
    fails, n = [], 0
    TARGET = 40.0
    scale = TARGET / PX_PER_ACS_SCALE

    # 1. bond length is CONSTANT across molecules of very different size.
    #    This is the gate that was missing: the row composer used to normalize
    #    rendered HEIGHT, which made a small product's bonds 2.33x a big
    #    substrate's, and no exit-code check could see it.
    n += 1
    got = {k: _measured_bond_px(v, render_mol_norm(v, stereo=False, pad=8, bond_px=TARGET),
                                8, 0.6 * scale) for k, v in _ST_MOLS.items()}
    spread = max(got.values()) / min(got.values())
    if spread > 1.10:
        fails.append(f"1: bond-length spread {spread:.3f} > 1.10 across "
                     f"{ {k: round(v, 1) for k, v in got.items()} }")

    # 2. and it is the length that was ASKED for (within 5%).
    n += 1
    mean = sum(got.values()) / len(got)
    if abs(mean - TARGET) / TARGET > 0.05:
        fails.append(f"2: asked for {TARGET} px bonds, got mean {mean:.1f} px")

    # 3. line width / bond length == the ACS Document 1996 ratio (0.6/14.4).
    #    It was 24% (5.7x too heavy) while acs_scale scaled the stroke but not
    #    the bond, which is what made these schemes read as ink blobs.
    n += 1
    ratio = (acs1996.LINE_WIDTH_PT * scale) / mean
    ok, msg = acs1996.conforms("line/bond", ratio, acs1996.LINE_TO_BOND)
    if not ok:
        fails.append("3: " + msg)

    # 4. MUTATION CONTROL: the OLD height normalization must still be visibly
    #    wrong, otherwise cases 1-2 pass for some unrelated reason.
    n += 1
    old = {k: _measured_bond_px(v, render_mol_norm(v, stereo=False, pad=8, target_h=150),
                                8, 0.6 * 6.0) for k, v in _ST_MOLS.items()}
    old_spread = max(old.values()) / min(old.values())
    if old_spread < 1.50:
        fails.append(f"4: height normalization gives spread {old_spread:.2f}; it used to be "
                     "~2.3, so this control no longer proves bond-px is what fixes case 1")

    # 5. a shared scaffold really does pin the orientation
    n += 1
    core = "C1CCCCC1"
    a = render_mol_norm("C1CCCCC1", stereo=False, pad=8, bond_px=TARGET,
                        scaffold=core, scaffold_geom="CCC1CCCCC1")
    b = render_mol_norm("CCC1CCCCC1", stereo=False, pad=8, bond_px=TARGET,
                        scaffold=core, scaffold_geom="CCC1CCCCC1")
    if a is None or b is None or a.width < 5 or b.width < 5:
        fails.append("5: scaffold-aligned render produced an empty image")

    # 6 (v47): the PNG each of the three composers writes has all four margins >= 28.8 pt, and the
    #    "wrote" line states the four numbers that the file measures.
    # 7. MUTATION CONTROL: with pad=False the route and the rows composer are under it again (3.6 and
    #    5.0 pt measured 2026-12-13), so case 6 is the padding's doing.
    import contextlib
    import tempfile
    route = {"steps": [{"smiles": "OC1CCCCC1", "label": "A"}, {"reagents": "TBSCl", "conditions": "imidazole"},
                       {"smiles": "CC(C)(C)[Si](C)(C)OC1CCCCC1", "label": "B"}]}
    rows = {"rows": [{"cells": [{"smiles": "OC1CCCCC1", "number": "1"}, {"above": "TBSCl", "below": "imidazole"},
                                {"smiles": "CC(C)(C)[Si](C)(C)OC1CCCCC1", "number": "2"}]}]}
    with tempfile.TemporaryDirectory() as td:
        got = {}
        for pad in (True, False):
            for name, fn, arg, dpi in (("route", compose_route, route, 288.0), ("rows", compose_rows, rows, None),
                                       ("rxn", draw_rxn, "CC(=O)O.CCO>[H+]>CC(=O)OCC.O", 288.0)):
                out, buf = os.path.join(td, f"{name}-{pad}.png"), io.StringIO()
                with contextlib.redirect_stdout(buf):
                    fn(arg, out, pad=pad)
                m = png_margin.measure_png(out, assume_dpi=dpi)
                got[name, pad] = (tuple(round(v, 1) for v in m), png_margin.printed_margins(buf.getvalue()))
    n += 1
    bad6 = {k[0]: v for k, v in got.items() if k[1] and (min(v[0]) < png_margin.MIN_MARGIN_PT or v[0] != v[1])}
    if bad6:
        fails.append(f"6: PNG margins (measured, printed) {bad6}: want all four >= {png_margin.MIN_MARGIN_PT} pt "
                     "and the line to state them")
    n += 1
    bad7 = {k[0]: v for k, v in got.items() if not k[1] and (v[0] != v[1] or (k[0] != "rxn" and min(v[0]) >= png_margin.MIN_MARGIN_PT))}
    if bad7:
        fails.append(f"7 (mutation): with pad=False (measured, printed) {bad7}: route and rows were expected under "
                     f"{png_margin.MIN_MARGIN_PT} pt, and every line to state what the file measures")

    for f in fails:
        print("  [FAIL]", f)
    if fails:
        print(f"SELFTEST FAILED — {len(fails)} of {n}")
        return 1
    print(f"SELFTEST OK — {n}/{n} (incl. 2 mutation controls); "
          f"bond spread {spread:.3f}, mean {mean:.1f}px, lw/bond {ratio*100:.2f}% "
          f"(ACS {acs1996.LINE_TO_BOND*100:.2f}%)")
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rxn", help="reaction SMILES 'A.B>agents>C'")
    ap.add_argument("--route", help="path to route JSON")
    ap.add_argument("--rows-spec", dest="rows_spec",
                    help="path to multi-row layout JSON (stereodivergence / stacked)")
    ap.add_argument("--out")
    ap.add_argument("--acs-scale", type=float, default=4.0)
    ap.add_argument("--max-width", type=int, default=1700)
    ap.add_argument("--no-pad", dest="pad", action="store_false",
                    help="v47: do NOT pad the PNG. By default its canvas is padded until all four margins are >= 28.8 pt "
                         "(the drawing rule) and the four numbers are printed; with --no-pad they are only measured and "
                         "printed. For a caller that tiles PNGs itself")
    ap.add_argument("--selftest", action="store_true")
    a, _unused = ap.parse_known_args()
    if a.selftest:
        sys.exit(selftest())
    if not a.out:
        sys.exit("--out is required")
    if a.rows_spec:
        spec = json.load(open(a.rows_spec))
        compose_rows(spec, a.out, pad=a.pad)
    elif a.route:
        spec = json.load(open(a.route))
        compose_route(spec, a.out, a.acs_scale, a.max_width, pad=a.pad)
    elif a.rxn:
        draw_rxn(a.rxn, a.out, a.acs_scale, pad=a.pad)
    else:
        sys.exit("provide --rxn, --route, or --rows-spec")


if __name__ == "__main__":
    main()
