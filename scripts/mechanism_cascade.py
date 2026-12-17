#!/usr/bin/env python3
"""mechanism_cascade — full Circled-charge style arrow-pushing CASCADE.

A left-to-right (row-wrapping) sequence of structure panels -- each with its own curly arrows,
charges and lone pairs -- joined by LETTERED reaction arrows (A, B, C...) with reagents above
and the letter and conditions below, like the worked answers of 『organic reaction mechanism convention』. A step
legend ("A: ... / B: ...") is printed beneath.

Two routes (2026-12-12):

  ChemDraw (default when ChemDraw is installed and answers)
      every panel is drawn by `mechanism_step.build` (ChemDraw lays out and tidies the structures,
      the arrows are placed on ChemDraw's own label boxes, the panel is measured and its species
      are checked against its SMILES); the panels, the lettered reaction arrows, their texts, the
      title and the legend are then put into ONE ChemDraw document (ACS 1996 header, bond length
      14.40 pt, >= 28.8 pt from every page edge) that ChemDraw renders without tidying again.
      What ChemDraw saved is measured once more: the species of every panel against its SMILES,
      the ruler on every curved arrow, things drawn on top of each other, the four margins and
      the drawn bond length. Any problem -> reported, exit status 2 (the figure is still written).
      ChemDraw calls: one per panel (its pass 1; the panel gets no render of its own) + one for the
      cascade. With --panels-dir a panel drawn there before from the same input by the same code is
      reused without calling ChemDraw (a changed title, legend or reaction-arrow text redraws nothing).
  overlay (`--overlay`, a machine without ChemDraw, or a spec using what only it has)
      the old PNG composition: each panel an RDKit picture with matplotlib arrows
      (`arrow_pushing.render_step`), pasted side by side. Nothing measures it.

JSON spec:
{
 "title": "A036  intramolecular Friedel-Crafts -> 6-methoxy-2-tetralone",
 "style": "author" | "circled",         (ChemDraw route; default author)
 "colour": "black" | "blue" | "red",     (ChemDraw route; default black)
 "max_width_pt": 537.4,                  (ChemDraw route; the row width, default A4 portrait - margins)
 "panel_w": 360, "panel_h": 300, "max_width": 1700,     (overlay route, pixels)
 "steps": [
   {"smiles": "...", "arrows": [{"from": {"atom": 0}, "to": {"bond": [1, 2]}, "kind": "2e"}, ...],
    "abbrev": ["SCoA"], "caption": "..."},
   {"arrow": "A", "reagents": "AlCl_{3}", "conditions": "CH_{2}Cl_{2}"},
   {"smiles": "...", "arrows": ["from=atom:3,to=bond:1-3", ...]},
   ...
 ],
 "legend": [{"letter": "A", "text": "ionization to the acylium"}, ...]
}
Arrow ends and atom indices are those of `mechanism_step` (SMILES order, explicit H counted).
  python mechanism_cascade.py --spec cascade.json --out mech.png [--overlay] [--format PDF]
  python mechanism_cascade.py --selftest           # the ChemDraw checks run only where ChemDraw is
"""
import argparse
import hashlib
import json
import math
import os
import re
import shutil
import sys
import tempfile
import textwrap
import xml.etree.ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

BG = (255, 255, 255)


# ============================================================================ overlay route (as through v45)
def font(sz):
    from PIL import ImageFont
    for p in ["/System/Library/Fonts/Supplemental/Arial Unicode.ttf",
              "/System/Library/Fonts/Supplemental/Arial.ttf"]:
        try:
            return ImageFont.truetype(p, sz)
        except Exception:
            continue
    return ImageFont.load_default()


def autocrop(img, pad=6):
    from PIL import ImageOps
    g = img.convert("L")
    inv = ImageOps.invert(g)
    bb = inv.getbbox()
    if not bb:
        return img
    l, t, r, b = bb
    l, t = max(0, l - pad), max(0, t - pad)
    r, b = min(img.width, r + pad), min(img.height, b + pad)
    return img.crop((l, t, r, b))


def render_arrow(letter, reagents, conditions, height):
    from PIL import Image, ImageDraw
    f = font(20); fb = font(24)
    tmp = ImageDraw.Draw(Image.new("RGB", (1, 1)))
    w = int(max(tmp.textlength(reagents or "", font=f),
               tmp.textlength(conditions or "", font=f), 90) + 70)
    img = Image.new("RGB", (w, height), BG)
    dr = ImageDraw.Draw(img)
    yc = height // 2
    m = 12
    dr.line([(m, yc), (w - m, yc)], fill=(0, 0, 0), width=3)
    dr.polygon([(w - m, yc), (w - m - 13, yc - 7), (w - m - 13, yc + 7)], fill=(0, 0, 0))
    if reagents:
        dr.text(((w - tmp.textlength(reagents, font=f)) / 2, yc - 30), reagents,
                fill=(0, 0, 0), font=f)
    if letter:
        dr.text(((w - tmp.textlength(letter, font=fb)) / 2, yc + 8), letter,
                fill=(0, 0, 0), font=fb)
    if conditions:
        dr.text(((w - tmp.textlength(conditions, font=f)) / 2, yc + 34), conditions,
                fill=(90, 90, 90), font=f)
    return img


def is_arrow_step(s):
    return "arrow" in s or "reagents" in s


def overlay_step(step):
    """A panel as the overlay (arrow_pushing.render_step) reads it: arrows written as strings
    ("from=atom:0,to=bond:1-2", the ChemDraw route's form) become dicts, and a "between" end -- where a
    bond forms -- becomes the midpoint of its two atoms, the only place the overlay can aim at."""
    import mechanism_step as MS
    arrows = []
    for a in step.get("arrows", []):
        d = MS.parse_arrow(a) if isinstance(a, str) else dict(a)
        for end in ("from", "to"):
            if isinstance(d.get(end), dict) and "between" in d[end]:
                d[end] = {"bond": list(d[end]["between"])}
        arrows.append(d)
    return dict(step, arrows=arrows)


SUB = str.maketrans("0123456789+-−=()aehklmnopstx", "₀₁₂₃₄₅₆₇₈₉₊₋₋₌₍₎ₐₑₕₖₗₘₙₒₚₛₜₓ")
SUP = str.maketrans("0123456789+-−=()in", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁻⁼⁽⁾ⁱⁿ")


def plain_text(text):
    """The ChemDraw route's text markup (`H_{2}O`, `HO^{-}`, `**A**`; cdxml_scheme.runs_from_markup) as plain
    text for the overlay, which draws with PIL: Unicode sub- and superscripts where they exist, bold dropped."""
    import cdxml_scheme as S
    if not text or ("_{" not in text and "^{" not in text and "**" not in text):
        return text
    return "".join(t.translate(SUB) if face & 32 else t.translate(SUP) if face & 64 else t
                   for t, face in S.runs_from_markup(str(text)))


def overlay_cascade(spec, out, pad=True):
    """The PNG overlay composition as through v45 (2026-12-12: the ChemDraw route's text markup and string
    arrows are read too)."""
    from PIL import Image, ImageDraw
    import arrow_pushing  # same dir; exposes render_step()
    spec = dict(spec, title=plain_text(spec.get("title", "")),
                steps=[dict(s, **{k: plain_text(s[k]) for k in ("reagents", "conditions") if s.get(k)})
                       for s in spec["steps"]],
                legend=[dict(e, text=plain_text(e.get("text", ""))) for e in spec.get("legend", [])])
    pw, ph = spec.get("panel_w", 360), spec.get("panel_h", 300)
    max_w = spec.get("max_width", 1700)

    items = []
    for s in spec["steps"]:
        if is_arrow_step(s):
            items.append(("arrow", s))
        else:
            panel = autocrop(arrow_pushing.render_step(overlay_step(s), pw, ph, dpi=170))
            items.append(("mol", panel))

    row_h = max((im.height for k, im in items if k == "mol"), default=ph) + 12
    laid = []
    for kind, payload in items:
        if kind == "mol":
            laid.append(("mol", payload, payload.width))
        else:
            ar = render_arrow(payload.get("arrow", ""), payload.get("reagents", ""),
                              payload.get("conditions", ""), row_h)
            laid.append(("arrow", ar, ar.width))

    # wrap into rows
    rows, cur, cw = [], [], 0
    for it in laid:
        if cw + it[2] > max_w and cur:
            rows.append(cur); cur, cw = [], 0
        cur.append(it); cw += it[2]
    if cur:
        rows.append(cur)

    row_imgs = []
    for row in rows:
        rw = sum(it[2] for it in row)
        rimg = Image.new("RGB", (rw, row_h), BG)
        x = 0
        for kind, im, w in row:
            rimg.paste(im, (x, (row_h - im.height) // 2)); x += w
        row_imgs.append(rimg)

    # legend
    legend = spec.get("legend", [])
    lf = font(19)
    leg_lines = [f"{e.get('letter','')}: {e.get('text','')}" for e in legend]
    leg_h = (len(leg_lines) * 26 + 16) if leg_lines else 0
    title = spec.get("title", "")
    tf = font(26)
    title_h = 44 if title else 0

    W = max([r.width for r in row_imgs] + [600])
    H = sum(r.height for r in row_imgs) + title_h + leg_h + 24
    canvas = Image.new("RGB", (W + 24, H), BG)
    dr = ImageDraw.Draw(canvas)
    y = 10
    if title:
        dr.text((12, y), title, fill=(0, 0, 0), font=tf); y += title_h
    for r in row_imgs:
        canvas.paste(r, (12, y)); y += r.height
    if leg_lines:
        y += 8
        for ln in leg_lines:
            dr.text((16, y), ln, fill=(0, 0, 0), font=lf); y += 26
    canvas.save(out)
    # v47: the composer leaves 10-12 px around its rows (4.3-6.5 pt measured, read at 300 dpi). The file states
    # no resolution; the panels were drawn at 170 dpi, and png_margin counts at that or at 300 dpi, whichever is finer
    import png_margin
    note = png_margin.padded_report(out, pad=pad, assume_dpi=170) if png_margin.is_png(out) else ""
    print(f"wrote {out}  ({canvas.width}x{canvas.height} before padding, "
          f"{len(rows)} row(s), {sum(1 for k,_ in items if k=='mol')} structures)" + (f"  {note}" if note else ""))


# ============================================================================ ChemDraw route (2026-12-12)
BL = 14.4                     # ACS 1996 bond length
MARGIN = 28.8                 # AGENT-CONDUCT discipline 13: never closer to a page edge
PAGE_W = {"portrait": 595.0, "landscape": 842.0}     # cdxml_scheme writes PrintMargins 0: the whole paper
GAP = 1.0 * BL                # ink of a panel to the end of a reaction arrow
ARROW_MIN = 3.5 * BL          # shortest reaction arrow
ROW_GAP = 2.0 * BL            # ink of one row to the ink of the next
TEXT_SIZE = 10.0
TITLE_SIZE = 12.0
ID_STRIDE = 100000            # every panel's ids are moved into a block of their own
ARROW_ID0 = 90000000          # the reaction arrows' ids, clear of every panel's block
COLOUR_OF = {"black": "black", "red": "red", "crimson": "red", "blue": "blue", "royalblue": "blue"}
# a label of the overlay route that the ChemDraw route draws by itself: a charge (from the SMILES) or
# the lone pair an arrow starts from
DRAWN_ANYWAY = {"+", "-", "−", "⊕", "⊖", "⊝", "⊞", "⁺", "⁻",
                ":", "••", "··", ".."}
ARROW_KEYS = ("from", "to", "kind", "angle", "side", "lone_pair")
OVERLAY_ONLY_KEYS = ("curve", "lw")       # overlay drawing hints; the ChemDraw route places arcs itself
# ids that point at other ids (one, or a list) -- renumbered with the panel
ID_ONE = ("id", "B", "E", "object", "SupersededBy")
ID_LIST = ("BondOrdering", "BondCircularOrdering", "ConnectionOrder", "AttachmentPoints", "BasisObjects",
           "BracketedObjectIDs", "CrossingBonds", "ReactionStepReactants", "ReactionStepProducts",
           "ReactionStepArrows", "ReactionStepObjectsAboveArrow", "ReactionStepObjectsBelowArrow",
           "ReactionStepAtomMap")


def _panel_arrows(step):
    """The arrows of a panel as mechanism_step specs (string or dict form)."""
    import mechanism_step as MS
    out = []
    for a in step.get("arrows", []):
        if isinstance(a, str):
            out.append(MS.parse_arrow(a))
            continue
        d = {k: v for k, v in a.items() if k in ARROW_KEYS}
        kind = str(d.get("kind", "2e"))
        d["kind"] = "1e" if kind in ("1e", "fishhook", "radical") else "2e"
        out.append(d)
    return out


def chemdraw_obstacles(spec):
    """What in a spec only the overlay route can draw. -> [reason] ([] = the ChemDraw route can)."""
    why = []
    for n, s in enumerate(spec.get("steps", [])):
        if is_arrow_step(s):
            continue
        if not s.get("smiles"):
            why.append(f"panel {n + 1} has no SMILES")
            continue
        texts = [str(lb.get("text", "")).strip() for lb in s.get("labels", [])]
        other = [t for t in texts if t and t not in DRAWN_ANYWAY]
        if other:
            why.append(f"panel {n + 1} has text label(s) {other} (labels exist only in the overlay route; "
                       f"charges and lone pairs ChemDraw draws by itself)")
        cols = {str(a.get("color")).lower() for a in s.get("arrows", []) if isinstance(a, dict) and a.get("color")}
        bad = sorted(c for c in cols if c not in COLOUR_OF)
        if bad:
            why.append(f"panel {n + 1} asks for arrow colour(s) {bad}; the ChemDraw route has black, blue and red")
        elif len({COLOUR_OF[c] for c in cols}) > 1:
            why.append(f"panel {n + 1} has arrows of different colours (one colour per panel in the ChemDraw route)")
        for a in s.get("arrows", []):
            if isinstance(a, dict) and ("from" not in a or "to" not in a):
                why.append(f"panel {n + 1} has an arrow without from/to")
                break
    return why


def panel_colour(step, default):
    cols = {COLOUR_OF[str(a.get("color")).lower()] for a in step.get("arrows", [])
            if isinstance(a, dict) and str(a.get("color", "")).lower() in COLOUR_OF}
    return step.get("colour") or (cols.pop() if len(cols) == 1 else default)


def renumber(elem, off):
    """Move every id an element uses (and every reference to one) up by `off`."""
    for x in elem.iter():
        for k in ID_ONE:
            v = x.get(k)
            if v is not None and v.strip().lstrip("-").isdigit():
                x.set(k, str(int(v) + off))
        for k in ID_LIST:
            v = x.get(k)
            if v:
                x.set(k, " ".join(t if t == "0" or not t.isdigit() else str(int(t) + off) for t in v.split()))
        if x.get("Z") and x.get("Z").isdigit():
            x.set("Z", str(int(x.get("Z")) + off))


def _colour_table(root):
    ct = root.find("colortable")
    return [tuple(float(c.get(q, "0")) for q in "rgb") for c in ct.findall("color")] if ct is not None else []


def remap_colours(elem, table, merged):
    """`color`/`bgcolor` indices of a panel (into its own colour table) -> indices into `merged`, which
    grows when a colour is new. Index 0 and 1 are fixed (black / white) and stay."""
    def index(rgb):
        for i, c in enumerate(merged):
            if all(abs(a - b) <= 0.02 for a, b in zip(c, rgb)):
                return i + 2
        merged.append(rgb)
        return len(merged) + 1
    for x in elem.iter():
        for k in ("color", "bgcolor"):
            v = x.get(k)
            if v and v.isdigit() and int(v) >= 2 and int(v) - 2 < len(table):
                x.set(k, str(index(table[int(v) - 2])))


def remap_fonts(elem, fonts, merged):
    """`font` ids of a panel (its own font table: id -> (name, charset)) -> ids of `merged`
    (name -> (id, charset)), which grows when a font is new."""
    for x in elem.iter():
        for k in ("font", "LabelFont", "CaptionFont"):
            v = x.get(k)
            if v is None or v not in fonts:
                continue
            name, cs = fonts[v]
            if name not in merged:
                merged[name] = (str(max(int(i) for i, _ in merged.values()) + 1), cs)
            x.set(k, merged[name][0])


def _text_left(x, y, runs, size=TEXT_SIZE):
    """A left-justified text anchored at its baseline start, with a box of its own estimated width
    (cdxml_scheme.text_obj's box is centred on its anchor)."""
    import cdxml_scheme as S
    inner = "".join(f'<s font="{S.FONT_ID}" size="{size:g}" face="{face}" color="{S.BLACK}">{S._esc(t)}</s>'
                    for t, face in runs)
    n_ch = len("".join(t for t, _ in runs))
    w = max(n_ch * size * 0.56 + 4.0, 12.0)
    wrap = max(n_ch * size * 1.05, 60.0)
    # the box ChemDraw itself saves is ink-tight: measured 2026-12-12 on 10 pt Arial, 7.3 pt above the
    # baseline and 2.1 below; a box as tall as the line pitch (1.2 x size) would overlap the next line
    return (f'<t p="{x:.4f} {y:.4f}" BoundingBox="{x:.4f} {y - 0.8 * size:.4f} {x + w:.4f} {y + 0.25 * size:.4f}" '
            f'WrapWidth="{int(wrap * 100)}" InterpretChemically="no" Justification="Left" '
            f'LineHeight="auto">{inner}</t>')


def _sized(text_xml, size):
    return re.sub(r'size="[\d.]+"', f'size="{size:g}"', text_xml)


def load_panel(path, k, colours, fonts):
    """A panel ChemDraw saved -> dict(items=[xml], ink, atoms, off, abbrev ids). Its ids go to block k;
    the legacy <graphic> twin of each arrow and the empty reaction <scheme> ChemDraw adds are left out."""
    import cdxml_mechanism as M
    import chemdraw_render as C
    _, root = M.load(path)
    page = root.find("page")
    table = _colour_table(root)
    ftab = {f.get("id"): (f.get("name"), f.get("charset") or "utf-8") for f in root.iter("font")}
    off = (k + 1) * ID_STRIDE
    items = []
    for ch in list(page):
        if ch.tag == "scheme" or (ch.tag == "graphic" and ch.get("SupersededBy")):
            continue
        renumber(ch, off)
        remap_colours(ch, table, colours)
        remap_fonts(ch, ftab, fonts)
        items.append(ET.tostring(ch, encoding="unicode"))
    unknown = C.cdxml_unknown_position_attrs("".join(items))
    if unknown:
        sys.exit(f"ERROR: panel {k + 1} holds position-like attribute(s) this tool has not classified: {unknown}. "
                 f"Moving the rest would pull the panel apart; nothing drawn.")
    tmp = tempfile.mkdtemp(prefix="cascade_ink_")
    try:
        p = os.path.join(tmp, "panel.cdxml")
        open(p, "w", encoding="utf-8").write("<CDXML><page>" + "".join(items) + "</page></CDXML>")
        ink = C.cdxml_extent(p)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    pts = []
    for it in items:
        el = ET.fromstring(it)
        if el.tag == "fragment":
            pts += [tuple(float(v) for v in n.get("p").split()[:2]) for n in el.findall("n") if n.get("p")]
    if not pts or ink is None:
        sys.exit(f"ERROR: panel {k + 1}: ChemDraw's document holds no structure; nothing drawn.")
    atoms = (min(p[0] for p in pts), min(p[1] for p in pts), max(p[0] for p in pts), max(p[1] for p in pts))
    # a charge symbol is drawn AROUND the first point of its box (curly_arrows.scene_from_cdxml), so the box
    # under-reports it by its radius; a little air all round covers that
    ink = (ink[0] - 4.0, ink[1] - 4.0, ink[2] + 4.0, ink[3] + 4.0)
    # labels ChemDraw itself stacked over two lines on pass 1 ("OH" as O over H): the baseline for the cascade
    multi = C.wrapped_labels("<CDXML><page>" + "".join(items) + "</page></CDXML>")
    return {"items": items, "ink": ink, "atoms": atoms, "off": off, "multi_line": multi}


def layout_rows(widths, kinds, max_w):
    """Greedy rows of items of the given widths -> [[index]].  A row never ENDS with a reaction arrow
    (that arrow starts the next row, so it leads into the structure it makes) and never holds an
    arrow without the structure it points at; a panel wider than `max_w` gets a row of its own.
    (Through v45 the overlay wrapped by width alone and could end a row on an arrow.)"""
    rows, cur, cw = [], [], 0.0
    i, n = 0, len(widths)
    while i < n:
        unit = [i]                                      # an arrow travels with the panel after it
        if kinds[i] == "arrow" and i + 1 < n and kinds[i + 1] == "panel":
            unit = [i, i + 1]
        w = sum(widths[j] for j in unit)
        if cur and cw + w > max_w:
            rows.append(cur)
            cur, cw = [], 0.0
        cur += unit
        cw += w
        i += len(unit)
    if cur:
        rows.append(cur)
    return rows


def _box_hit(a, b, tol=0.5):
    return min(a[2], b[2]) - max(a[0], b[0]) > tol and min(a[3], b[3]) - max(a[1], b[1]) > tol


def assembly_overlaps(saved_path, panel_boxes):
    """What the assembly could have put on top of what -- counted in the CDXML ChemDraw saved, with the
    panels' ink boxes (in its coordinates). -> {"text_on_panel", "arrow_on_panel", "panel_on_panel", "text_on_text"}.
    `chemdraw_render.overlap_report` counts texts on BONDS and arrows near ATOMS; a reagent written over a
    curved arrow, a charge or a lone pair of a panel it does not see. This does."""
    root = ET.parse(saved_path).getroot()
    page = root.find("page")
    texts, arrows = [], []
    for ch in page:
        if ch.tag == "t" and ch.get("BoundingBox"):
            v = [float(q) for q in ch.get("BoundingBox").split()]
            texts.append((min(v[0], v[2]), min(v[1], v[3]), max(v[0], v[2]), max(v[1], v[3])))
        elif ch.tag == "arrow" and not ch.get("AngularSize") and ch.get("Head3D") and ch.get("Tail3D"):
            t = [float(q) for q in ch.get("Tail3D").split()[:2]]
            h = [float(q) for q in ch.get("Head3D").split()[:2]]
            arrows.append((min(t[0], h[0]), min(t[1], h[1]) - 2.0, max(t[0], h[0]), max(t[1], h[1]) + 2.0))
    out = {"text_on_panel": sum(1 for t in texts for b in panel_boxes if _box_hit(t, b)),
           "arrow_on_panel": sum(1 for a in arrows for b in panel_boxes if _box_hit(a, b)),
           "panel_on_panel": sum(1 for i in range(len(panel_boxes)) for j in range(i + 1, len(panel_boxes))
                                 if _box_hit(panel_boxes[i], panel_boxes[j])),
           "text_on_text": sum(1 for i in range(len(texts)) for j in range(i + 1, len(texts)) if _box_hit(texts[i], texts[j]))}
    return out


def panel_identity(saved_path, off, smiles, abbrev=()):
    """The species of ONE panel, read from the whole cascade ChemDraw saved, against the panel's SMILES.
    The panel's fragments are the ones holding its node ids (ChemDraw keeps the ids of the nodes it is
    sent). -> (status, n_fragments)."""
    import cdxml_mechanism as M
    import chemdraw_render as C
    import mechanism_step as MS
    prolog, root = M.load(saved_path)
    page = root.find("page")
    mine = []
    for ch in list(page):
        ids = [int(n.get("id")) for n in ch.iter("n") if (n.get("id") or "").isdigit()] if ch.tag == "fragment" else []
        if ids and off <= min(ids) < off + ID_STRIDE:
            mine.append(ch)
        page.remove(ch)
    for ch in mine:
        page.append(ch)
    tmp = tempfile.mkdtemp(prefix="cascade_id_")
    try:
        p = os.path.join(tmp, "panel.cdxml")
        M.save(p, prolog, root)
        if MS.DUMMY.search(smiles):
            parsed = [MS.parse_abbrev(a) for a in (abbrev or ())]
            by_label = {t: g for t, g, _ in parsed}
            by_id = {n.get("id"): n for ch in mine for n in ch.findall("n")}
            drop, expand, groups_by_label = [], [], {}
            for nid, n in by_id.items():
                if n.find("t") is None:
                    continue
                lbl = "".join(s.text or "" for s in n.find("t").iter("s")).strip()
                if lbl in by_label:
                    grp = by_label[lbl]
                    if grp and n.find("fragment") is not None:
                        expand.append(nid)
                        groups_by_label[lbl] = grp
                    else:
                        drop.append(nid)
                        groups_by_label[lbl] = None
            groups = [groups_by_label.get(t, g) for t, g, _ in parsed]
            if len(groups) == len(MS.DUMMY.findall(smiles)):
                keys = MS.read_keys_expanded(p, drop_ids=drop, group_ids=expand)
                expected = C.expected_identities(smiles=MS.expand_smiles(smiles, groups))
            else:
                keys = MS.read_keys_without(p, drop + expand)
                expected = C.expected_identities(smiles=MS.placeholder_smiles(smiles))
        else:
            rd = C.offline_read(p)
            keys = rd["keys"] if rd.get("ok") else []
            expected = C.expected_identities(smiles=smiles)
        if not keys or not expected:
            return "unread", len(mine)
        cmp = C.compare_keys(keys, expected)
        status = cmp["status"]
        if status == "same" and cmp["extra"]:
            status = "extra"            # something drawn in the panel that its SMILES does not have
        return status, len(mine)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def multi_line_texts(path):
    """The texts ChemDraw holds on more than one line (`LineStarts` with two or more entries), as text.
    A text inside an abbreviation's hidden expansion (a <fragment> held by an <n>: SCoA's CoA) is never drawn
    and is not counted (cascade verifier, 2026-12-12: a real SCoA panel gave a false 'ChemDraw broke 2
    label(s) [NH, NH]' and exit 2)."""
    out = []
    root = ET.parse(path).getroot()
    hidden = {id(t) for nd in root.iter("n") for sub in nd.findall("fragment") for t in sub.iter("t")}
    for t in root.iter("t"):
        if id(t) not in hidden and len((t.get("LineStarts") or "").split()) > 1:
            out.append("".join(s.text or "" for s in t.iter("s")))
    return out


def _node_shift(sent_path, saved_path):
    """How far the whole drawing moved between the document sent and the one ChemDraw saved (the render
    may move it clear of the page corner): the median over the nodes both hold."""
    def nodes(p):
        out = {}
        for n in ET.parse(p).getroot().iter("n"):
            if n.get("id") and n.get("p"):
                out[n.get("id")] = tuple(float(v) for v in n.get("p").split()[:2])
        return out
    a, b = nodes(sent_path), nodes(saved_path)
    d = sorted((b[k][0] - a[k][0], b[k][1] - a[k][1]) for k in a if k in b)
    if not d:
        return None
    return (sorted(x for x, _ in d)[len(d) // 2], sorted(y for _, y in d)[len(d) // 2])


# ---- panels drawn before (2026-12-12). A cascade whose title, legend or reaction-arrow texts change, or
# whose assembly is fixed, needs no panel drawn again: ChemDraw was seen redrawing the same structures for
# hours. A panel is reused only for the same input drawn by the same code.
PANEL_RECIPE = "mechanism_step.build(final_render=False) v1"    # change it when the build call changes


def drawing_code_hash(folder=HERE):
    """sha256 over every script in `folder` except this one (which only assembles): a panel drawn by other
    code -- mechanism_step, curly_arrows, chemdraw_render, cdxml_scheme ... -- is not reused."""
    h = hashlib.sha256()
    for f in sorted(os.listdir(folder)):
        if f.endswith(".py") and f != "mechanism_cascade.py":
            h.update(f.encode())
            with open(os.path.join(folder, f), "rb") as fh:
                h.update(fh.read())
    return h.hexdigest()


def panel_input(smiles, arrows, style, colour, lone_pairs, abbrev, no_clean=False):
    """Everything a panel's drawing depends on, apart from the code."""
    out = {"recipe": PANEL_RECIPE, "smiles": smiles, "arrows": json.loads(json.dumps(arrows)), "style": style,
           "colour": colour,
           "lone_pairs": bool(lone_pairs), "abbrev": list(abbrev or [])}
    if no_clean:
        out["no_clean"] = True
    return out


def panel_key(inp, code):
    return hashlib.sha256(json.dumps(dict(inp, code=code), sort_keys=True).encode()).hexdigest()[:20]


def cache_get(folder, key, inp):
    """-> (document, report) of a panel drawn before into `folder` from the same input, or None."""
    doc, meta = os.path.join(folder, f"panel-{key}.cdxml"), os.path.join(folder, f"panel-{key}.json")
    if not (os.path.exists(doc) and os.path.exists(meta)):
        return None
    try:
        rec = json.load(open(meta, encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if rec.get("input") != json.loads(json.dumps(inp)) or "report" not in rec:
        return None
    return doc, rec["report"]


def cache_put(folder, key, inp, doc, report):
    """Keep a panel's document and its report in `folder`; -> the kept document's path."""
    os.makedirs(folder, exist_ok=True)
    dst = os.path.join(folder, f"panel-{key}.cdxml")
    shutil.copy(doc, dst)
    rep = dict(report, cdxml=dst)
    with open(os.path.join(folder, f"panel-{key}.json"), "w", encoding="utf-8") as fh:
        json.dump({"input": inp, "report": rep}, fh, indent=1, ensure_ascii=False)
    return dst


def chemdraw_cascade(spec, out, fmt="PNG", style=None, colour=None, keep=None, panels_dir=None,
                     verbose=True, timeout=600):
    """-> report dict. Writes `out` and the ChemDraw document of the whole cascade (`keep`, default
    `<out stem>.cdxml`)."""
    import cdxml_scheme as S
    import chemdraw_render as C
    import curly_arrows as CA
    import mechanism_step as MS
    style = style or spec.get("style") or "author"
    colour = colour or spec.get("colour") or "black"
    orient = spec.get("page", "portrait")
    max_w = float(spec.get("max_width_pt") or (PAGE_W.get(orient, PAGE_W["portrait"]) - 2 * MARGIN))
    tmp = tempfile.mkdtemp(prefix="cascade_")
    try:
        # ---- 1. every panel through mechanism_step (ChemDraw pass 1 and the arrows; no render of its own:
        #         the cascade is rendered once, below), unless the same panel was drawn before
        steps, panels = spec["steps"], []
        colours, fonts = list(S.BASE_COLORS), {S.A.FONT_FAMILY[0]: (str(S.FONT_ID), "utf-8")}
        code = drawing_code_hash()
        drawn = {}                  # key -> (document, report): a panel twice in one cascade is drawn once
        for n, s in enumerate(steps):
            if is_arrow_step(s):
                continue
            k = len(panels)
            arrows = _panel_arrows(s)
            no_clean = bool(s.get("no_clean", False) or spec.get("no_clean", False))
            inp = panel_input(s["smiles"], arrows, style, panel_colour(s, colour), spec.get("lone_pairs", True),
                              s.get("abbrev"), no_clean=no_clean)
            key = panel_key(inp, code)
            got = drawn.get(key) or (cache_get(panels_dir, key, inp) if panels_dir else None)
            if got:
                cdx, rep, reused = got[0], got[1], ("this run" if key in drawn else "panels-dir")
                if verbose:
                    print(f"  panel {k + 1}: {s['smiles']}  ({len(arrows)} arrow(s)) -- the same panel drawn before "
                          f"({reused}: {cdx}); ChemDraw not called for it")
            else:
                if verbose:
                    print(f"  panel {k + 1}: {s['smiles']}  ({len(arrows)} arrow(s))")
                cdx = os.path.join(tmp, f"panel{k + 1}.cdxml")
                rep = MS.build(s["smiles"], arrows, None, colour=inp["colour"], lone_pairs=inp["lone_pairs"],
                               keep=cdx, verbose=False, timeout=timeout, abbrev=s.get("abbrev"), style=style,
                               final_render=False, no_clean=no_clean)
                if panels_dir:
                    cdx = cache_put(panels_dir, key, inp, cdx, rep)
                reused = False
            drawn[key] = (cdx, rep)
            pan = load_panel(cdx, k, colours, fonts)
            pan.update(step=n, smiles=s["smiles"], abbrev=s.get("abbrev") or [], report=rep, document=cdx,
                       reused=reused, caption=s.get("caption") or s.get("title") or "")
            panels.append(pan)
        if not panels:
            sys.exit("ERROR: the cascade has no structure panel")

        # ---- 2. widths, then rows
        seq = []                    # (kind, payload)
        pk = 0
        for s in steps:
            if is_arrow_step(s):
                letter, reag, cond = str(s.get("arrow", "") or ""), s.get("reagents", "") or "", s.get("conditions", "") or ""
                w = max(ARROW_MIN, S._text_w(reag) + BL, S._text_w(cond) + BL, S._text_w(letter) + BL)
                seq.append(("arrow", {"letter": letter, "reagents": reag, "conditions": cond, "w": w}))
            else:
                p = panels[pk]
                pk += 1
                ink_w = p["ink"][2] - p["ink"][0]
                p["w"] = max(ink_w, S._text_w(p["caption"])) if p["caption"] else ink_w
                seq.append(("panel", p))
        widths = []
        for i, (kind, it) in enumerate(seq):
            w = it["w"]
            if kind == "arrow":
                w += 2 * GAP
            elif i + 1 < len(seq) and seq[i + 1][0] == "panel":
                w += 1.5 * BL                     # two panels with no arrow between them
            widths.append(w)
        rows = layout_rows(widths, [k for k, _ in seq], max_w)
        too_wide = [n + 1 for n, (kind, it) in enumerate(seq) if kind == "panel" and it["w"] > max_w]

        # ---- 3. place: rows top to bottom, each centred on the middle of its structures
        body, placed_boxes = [], {}
        y_top = 0.0
        title = spec.get("title", "")
        if title:
            body.append(_sized(_text_left(0.0, TITLE_SIZE, S.runs_from_markup(f"**{title}**")), TITLE_SIZE))
            y_top = TITLE_SIZE + 1.0 * BL
        widest = 0.0
        for row in rows:
            up = down = 0.0
            for i in row:
                kind, it = seq[i]
                if kind == "panel":
                    cy = (it["atoms"][1] + it["atoms"][3]) / 2.0
                    up = max(up, cy - it["ink"][1])
                    down = max(down, it["ink"][3] - cy + ((1.0 * BL + 3.0) if it["caption"] else 0.0))
                else:
                    up = max(up, 0.75 * BL + TEXT_SIZE if it["reagents"] else 6.0)
                    below = (1 if it["letter"] else 0) + (1 if it["conditions"] else 0)
                    down = max(down, 1.1 * BL + (below - 1) * 1.2 * TEXT_SIZE + 4.0 if below else 6.0)
            yc = y_top + up
            x = 0.0
            for i in row:
                kind, it = seq[i]
                if kind == "panel":
                    cy = (it["atoms"][1] + it["atoms"][3]) / 2.0
                    pad = (it["w"] - (it["ink"][2] - it["ink"][0])) / 2.0
                    dx, dy = x + pad - it["ink"][0], yc - cy
                    for xml in it["items"]:
                        body.append(C._translate_cdxml_text(xml, dx, dy))
                    box = (it["ink"][0] + dx, it["ink"][1] + dy, it["ink"][2] + dx, it["ink"][3] + dy)
                    placed_boxes[id(it)] = box
                    if it["caption"]:
                        body.append(S.text_obj(x + it["w"] / 2.0, box[3] + 1.0 * BL, S.runs_from_markup(it["caption"]),
                                               S.FONT_ID))
                    x += it["w"]
                    if row.index(i) + 1 < len(row) and seq[i + 1][0] == "panel":
                        x += 1.5 * BL
                else:
                    lead = GAP if row.index(i) else 0.0       # a row that starts with an arrow starts AT it
                    x0, x1 = x + lead, x + lead + it["w"]
                    body.append(S.arrow_obj(x0, yc, x1, ARROW_ID0 + i))
                    xm = (x0 + x1) / 2.0
                    if it["reagents"]:
                        body.append(S.text_obj(xm, yc - 0.75 * BL, S.runs_from_markup(it["reagents"]), S.FONT_ID))
                    yb = yc + 1.1 * BL
                    if it["letter"]:
                        body.append(S.text_obj(xm, yb, S.runs_from_markup(f"**{it['letter']}**"), S.FONT_ID))
                        yb += 1.2 * TEXT_SIZE
                    if it["conditions"]:
                        body.append(S.text_obj(xm, yb, S.runs_from_markup(it["conditions"]), S.FONT_ID))
                    x = x1 + GAP
            widest = max(widest, x)
            y_top = yc + down + ROW_GAP
        legend = spec.get("legend", [])
        if legend:
            y = y_top - ROW_GAP + 1.5 * BL
            per_line = max(20, int(max(max_w, widest) / (TEXT_SIZE * 0.56)))
            for e in legend:
                head = f"{e.get('letter', '')}: " if e.get("letter") else ""
                lines = textwrap.wrap(head + str(e.get("text", "")), per_line) or [head]
                parsed_lines = [
                    ([(head, 1)] + S.runs_from_markup(ln[len(head):])) if (m == 0 and head and ln.startswith(head))
                    else S.runs_from_markup(ln)
                    for m, ln in enumerate(lines)
                ]
                for m, runs in enumerate(parsed_lines):
                    body.append(_text_left(0.0, y, runs))
                    next_sup = m + 1 < len(parsed_lines) and any(f & 64 for _, f in parsed_lines[m + 1])
                    cur_sub = any(f & 32 for _, f in runs)
                    y += (1.45 if (next_sup or cur_sub) else 1.2) * TEXT_SIZE

        # ---- 4. one document, on the page, rendered by ChemDraw without tidying again
        body, placed = S.place_on_page(body, margin=MARGIN)
        shift0 = (placed["dx"], placed["dy"])
        doc = S.wrap_document(body, colours)
        extra = "".join(f'<font id="{fid}" charset="{cs}" name="{name}"/>' for name, (fid, cs) in fonts.items()
                        if name != S.A.FONT_FAMILY[0])
        if extra:
            doc = doc.replace("</fonttable>", extra + "</fonttable>", 1)
        doc = doc.replace('CreationProgram="chem-structure-studio cdxml_scheme"',
                          'CreationProgram="chem-structure-studio mechanism_cascade"', 1)
        sent = os.path.join(tmp, "cascade.cdxml")
        open(sent, "w", encoding="utf-8").write(doc)
        out = os.path.abspath(out)
        keep = os.path.abspath(keep or os.path.splitext(out)[0] + ".cdxml")
        C.render(cdxml_in=sent, out=out, fmt=fmt, clean=False, verbose=verbose, readback="off",
                 keep_chemdraw_cdxml=keep, timeout=timeout)
        if not os.path.exists(keep):
            sys.exit("ERROR: ChemDraw did not save the cascade's document back; nothing could be measured.")

        # ---- 5. measured on what ChemDraw saved
        mv = _node_shift(sent, keep) or (0.0, 0.0)
        boxes = []
        for p in panels:
            b = placed_boxes[id(p)]
            boxes.append((b[0] + shift0[0] + mv[0], b[1] + shift0[1] + mv[1], b[2] + shift0[0] + mv[0], b[3] + shift0[1] + mv[1]))
        per_panel = []
        for k, p in enumerate(panels):
            ident, n_frag = panel_identity(keep, p["off"], p["smiles"], p["abbrev"])
            r = p["report"]
            per_panel.append({
                "panel": k + 1, "smiles": p["smiles"], "arrows": r["arrows"],
                "identity_in_panel": r["identity"], "identity_in_cascade": ident, "fragments": n_frag,
                "ruler_flags": r["ruler"]["flagged"], "ruler_unread": r["ruler"]["unread"],
                "layout_miss_bl": r["layout_miss_bl"], "intent": r["intent"], "turned": r["turned"],
                "crossed_double_bonds": r["crossed_double_bonds"], "abbreviations": r["abbreviations"],
                "reused": p["reused"], "document": p["document"] if p["reused"] or panels_dir else None})
        ruler = CA.audit_file(keep)
        over_text, over_n = C.overlap_report(keep)
        asm = assembly_overlaps(keep, boxes)
        edge_text, edge_short = C.edge_report(keep)
        bl = C.drawn_bond_lengths(keep)
        bl_off = [v for v in bl if abs(v - BL) > 0.02 * BL]
        stacked = multi_line_texts(keep)
        ml_panels = sum(p["multi_line"] for p in panels)
        n_arrows = sum(1 for kind, _ in seq if kind == "arrow")
        problems = []
        for pp in per_panel:
            if pp["identity_in_cascade"] != "same":
                problems.append(f"panel {pp['panel']}: species read from the cascade are '{pp['identity_in_cascade']}' against its SMILES")
            if pp["ruler_flags"] or pp["ruler_unread"]:
                problems.append(f"panel {pp['panel']}: the ruler flagged {pp['ruler_flags']} arrow(s), {pp['ruler_unread']} not followed")
            if pp["layout_miss_bl"] > 0.8:
                problems.append(f"panel {pp['panel']}: reacting atoms not face to face ({pp['layout_miss_bl']} bond lengths off; "
                                f"a ring closing inside one chain needs a folded, hand-drawn layout)")
            if pp["intent"]["points_at_another_atom"] or pp["intent"]["crosses_its_own_bond"]:
                problems.append(f"panel {pp['panel']}: INTENT {pp['intent']}")
        if ruler["flagged"] > sum(pp["ruler_flags"] for pp in per_panel) or ruler["unread"] > sum(pp["ruler_unread"] for pp in per_panel):
            problems.append(f"the whole cascade has more ruler flags ({ruler['flagged']}) or unread arrows ({ruler['unread']}) "
                            f"than its panels had before ChemDraw rendered the cascade: the assembly (or the render) put "
                            f"something near an arrow")
        if ruler["arrows"] != sum(pp["arrows"] for pp in per_panel):
            problems.append(f"{ruler['arrows']} curved arrows in the cascade, {sum(pp['arrows'] for pp in per_panel)} drawn in the panels")
        if over_n:
            problems.append("ChemDraw's overlap count: " + over_text)
        if any(asm.values()):
            problems.append("assembly overlaps: " + ", ".join(f"{k} {v}" for k, v in asm.items() if v))
        if edge_short:
            problems.append("drawn at the edge: " + (edge_text or ""))
        if bl_off:
            problems.append(f"{len(bl_off)} structure(s) not at the ACS bond length: {sorted(bl_off)}")
        if too_wide:
            problems.append(f"panel(s) at step(s) {too_wide} wider than the row width {max_w:.0f} pt")
        if len(stacked) > ml_panels:
            problems.append(f"ChemDraw broke {len(stacked) - ml_panels} label(s) over two lines in the cascade that were on "
                            f"one line in the panels (a label across a page boundary?): {stacked}")
        report = {"route": "chemdraw", "out": out, "cdxml": keep, "style": style, "panels": per_panel,
                  "reaction_arrows": n_arrows, "rows": len(rows), "row_width_pt": round(max_w, 1),
                  "widest_row_pt": round(widest, 1),
                  "ruler": {k: v for k, v in ruler.items() if k != "per_arrow"},
                  "overlap_report": over_text, "assembly_overlaps": asm, "edge": edge_text,
                  "bond_lengths_pt": [round(v, 2) for v in bl],
                  "multi_line_labels": {"panels": ml_panels, "cascade": stacked}, "problems": problems}
        if verbose:
            print(f"  cascade: {len(panels)} panel(s), {n_arrows} lettered arrow(s), {len(rows)} row(s) of at most "
                  f"{max_w:.0f} pt, style {style}; one ChemDraw document: {keep}")
            for pp in per_panel:
                print(f"    panel {pp['panel']}: {pp['arrows']} arrow(s); species {pp['identity_in_cascade']} "
                      f"(alone: {pp['identity_in_panel']}); ruler flags {pp['ruler_flags']}; layout miss {pp['layout_miss_bl']}"
                      + (f"; drawn before ({pp['reused']})" if pp["reused"] else ""))
            print(f"  ruler on the whole cascade: {ruler['arrows']} curved arrows, {ruler['unread']} not followed, "
                  f"{ruler['flagged']} flagged")
            print(f"  assembly overlaps (texts and reaction arrows against the panels' ink): "
                  + ", ".join(f"{k} {v}" for k, v in asm.items()))
            if stacked and len(stacked) <= ml_panels:
                print(f"  LOOK: {len(stacked)} label(s) ChemDraw stacked over two lines in the panels, as drawn: {stacked}. "
                      f"A charge beside a stacked label can read as sitting on its H (seen 2026-12-12: an oxonium "
                      f"O over H, the plus beside the H).")
            for pr in problems:
                print(f"  PROBLEM: {pr}")
            if problems:
                print("  The cascade was drawn; the problems above are why the exit status is 2.")
        return report
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def choose_route(spec, overlay=False):
    """-> (route, why). The ChemDraw route by default (like `studio.py mechanism`); the overlay when it is
    asked for, when the spec uses what only the overlay has, or when ChemDraw is not there."""
    if overlay:
        return "overlay", "--overlay was asked for"
    obst = chemdraw_obstacles(spec)
    if obst:
        return "overlay", "; ".join(obst)
    import chemdraw_render as C
    ok, detail = C.chemdraw_available()
    if not ok:
        return "overlay", f"ChemDraw is not available ({detail})"
    return "chemdraw", None


# ============================================================================ selftest
def selftest(offline=False):
    """`offline`: only the checks that need no ChemDraw (for quick mutation runs)."""
    ok = []

    def check(name, cond):
        ok.append(bool(cond))
        print(("  PASS  " if cond else "  FAIL  ") + name)

    # rows: never end a row on an arrow, never split an arrow from its product
    kinds = ["panel", "arrow", "panel", "arrow", "panel", "arrow", "panel"]
    rows = layout_rows([200, 80, 200, 80, 200, 80, 200], kinds, 540)
    check("rows: no row ends with a reaction arrow, every arrow sits in front of its product",
          all(kinds[r[-1]] == "panel" for r in rows) and all(kinds[r[0]] == "panel" or kinds[r[1]] == "panel" for r in rows)
          and sorted(i for r in rows for i in r) == list(range(7)))
    check("rows: the overlay's width-only wrap WOULD end a row on an arrow here (control)",
          any(kinds[r[-1]] == "arrow" for r in _overlay_rows([200, 80, 200, 80, 200, 80, 200], 540)))
    rows2 = layout_rows([600, 80, 100], ["panel", "arrow", "panel"], 540)
    check("rows: a panel wider than the row gets a row of its own", rows2 == [[0], [1, 2]])
    # route: what only the overlay can draw keeps the overlay
    sp = {"steps": [{"smiles": "CC=O", "labels": [{"atom": 2, "text": "δ-"}]}]}
    check("route: a text label (not a charge) keeps the overlay route", chemdraw_obstacles(sp))
    sp = {"steps": [{"smiles": "C[O-]", "labels": [{"atom": 1, "text": "⊖"}]}]}
    check("route: a charge label alone does not (ChemDraw draws the charge from the SMILES)", not chemdraw_obstacles(sp))
    sp = {"steps": [{"smiles": "CC=O", "arrows": [{"from": {"atom": 2}, "to": {"atom": 1}, "color": "crimson"},
                                                  {"from": {"bond": [1, 2]}, "to": {"atom": 2}, "color": "royalblue"}]}]}
    check("route: two arrow colours in one panel keep the overlay route", chemdraw_obstacles(sp))
    check("route: --overlay is honoured", choose_route({"steps": []}, overlay=True)[0] == "overlay")
    # the overlay fallback reads a spec written for the ChemDraw route
    ov = overlay_step({"smiles": "C=C[O-].CC=O", "arrows": ["from=bond:0-1,to=between:0-4",
                                                          {"from": {"atom": 2}, "to": {"bond": [1, 2]}, "color": "red"}]})
    check("overlay: string arrows become dicts, a 'between' end the midpoint of its atoms, dict arrows kept",
          ov["arrows"] == [{"kind": "2e", "from": {"bond": [0, 1]}, "to": {"bond": [0, 4]}},
                           {"from": {"atom": 2}, "to": {"bond": [1, 2]}, "color": "red"}])
    check("overlay: text markup as plain text (H_{3}O^{+} -> H\u2083O\u207a, **A** -> A); plain text untouched",
          plain_text("- H_{3}O^{+}") == "- H\u2083O\u207a" and plain_text("**A** step") == "A step"
          and plain_text("-H+ (base, beta-H)") == "-H+ (base, beta-H)")
    check("arrow specs: overlay hints dropped, 'fishhook' is 1e",
          _panel_arrows({"arrows": [{"from": {"atom": 0}, "to": {"atom": 1}, "kind": "fishhook", "curve": 0.3, "color": "red"}]})
          == [{"from": {"atom": 0}, "to": {"atom": 1}, "kind": "1e"}])
    # v46 (cascade verifier): a panel whose label holds a hidden expansion far away (ChemDraw's SCoA keeps its
    # CoA as a <fragment> inside the <n>) -- the panel's ink box and its stacked-label baseline are what is
    # drawn, and a two-line text inside the expansion is no broken label. [control] the same text drawn on the
    # page IS counted
    import chemdraw_render as _C
    hid = ('<page><fragment id="1"><n id="2" p="60 60"/><n id="3" p="74.4 60" NodeType="Fragment">'
           '<fragment id="10"><n id="11" p="400 380" Element="7" NumHydrogens="1"><t p="397 383" LineStarts="1 2">'
           '<s>NH</s></t></n><n id="12" p="414 380"/><b id="13" B="11" E="12"/></fragment>'
           '<t p="72 64" BoundingBox="72 56 98 64"><s>SCoA</s></t></n><b id="4" B="2" E="3"/></fragment>{extra}</page>')
    vis = '<t id="20" p="60 90" LineStarts="1 2"><s>NH</s></t>'
    tmp_h = tempfile.mkdtemp(prefix="cascade_hid_")
    try:
        ph, pv = os.path.join(tmp_h, "h.cdxml"), os.path.join(tmp_h, "v.cdxml")
        open(ph, "w", encoding="utf-8").write('<CDXML>' + hid.format(extra="") + '</CDXML>')
        open(pv, "w", encoding="utf-8").write('<CDXML>' + hid.format(extra=vis) + '</CDXML>')
        lp = load_panel(ph, 0, [], [])
        check("panel with a hidden expansion: ink box and stacked-label count are of what is drawn (the CoA 300 pt "
              "away is not ink, its two-line NH is not counted); [control] a drawn two-line NH is",
              lp["ink"][2] < 150 and lp["ink"][3] < 150 and lp["multi_line"] == 0 and multi_line_texts(ph) == []
              and multi_line_texts(pv) == ["NH"] and _C.wrapped_labels(pv) == 1)
    finally:
        shutil.rmtree(tmp_h, ignore_errors=True)
    # ids: a panel's ids and every reference to them move together
    frag = ET.fromstring('<fragment id="4"><n id="5" p="0 0"/><n id="6" p="14.4 0"/><b id="7" B="5" E="6" '
                         'BondCircularOrdering="7 0 0 0"/><graphic id="8"><represent attribute="Charge" object="5"/>'
                         '</graphic></fragment>')
    renumber(frag, 200000)
    rep = frag.find("graphic").find("represent")
    b = frag.find("b")
    check("ids: nodes, bonds, bond ordering and the charge's 'represent' all move to the panel's block",
          rep.get("object") == "200005" and b.get("B") == "200005" and b.get("E") == "200006"
          and b.get("BondCircularOrdering") == "200007 0 0 0" and frag.get("id") == "200004")
    # colours and fonts: a panel's own table indices become the cascade's
    merged = [(1, 1, 1), (0, 0, 0)]
    el = ET.fromstring('<arrow color="4"/>')
    remap_colours(el, [(1, 1, 1), (0, 0, 0), (0, 0, 1)], merged)
    check("colours: a panel's blue (its index 4) is found or added in the cascade's table",
          0 <= int(el.get("color")) - 2 < len(merged) and merged[int(el.get("color")) - 2] == (0, 0, 1))
    fm = {"Arial": ("2", "utf-8")}
    el = ET.fromstring('<t><s font="60">O</s><s font="61">x</s></t>')
    remap_fonts(el, {"60": ("Arial", "x-mac-roman"), "61": ("Symbol", "x-mac-roman")}, fm)
    check("fonts: ChemDraw's Arial (60) becomes the cascade's Arial (2), a new font gets a new id",
          [s.get("font") for s in el] == ["2", "3"] and fm["Symbol"][0] == "3")
    # the assembly check sees a reagent text on a panel
    tmp = tempfile.mkdtemp(prefix="cascade_st_")
    try:
        p = os.path.join(tmp, "a.cdxml")
        open(p, "w").write('<CDXML><page><t BoundingBox="100 40 130 50"/><t BoundingBox="300 40 330 50"/>'
                           '<arrow Head3D="250 60 0" Tail3D="200 60 0"/></page></CDXML>')
        a1 = assembly_overlaps(p, [(0, 0, 120, 100), (260, 0, 400, 100)])
        a2 = assembly_overlaps(p, [(0, 0, 90, 100), (340, 0, 400, 100)])
        check("assembly: a text over a panel's ink and a text clear of it are told apart",
              a1["text_on_panel"] == 2 and a2["text_on_panel"] == 0 and a1["arrow_on_panel"] == 0)
        open(p, "w").write('<CDXML><page><t LineStarts="2 3"><s>OH</s></t><t LineStarts="2"><s>HO</s></t>'
                           '<t><s>A</s></t></page></CDXML>')
        check("labels: a label stacked over two lines is found, one-line texts are not",
              multi_line_texts(p) == ["OH"])
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # panels drawn before: reused only for the same input drawn by the same code
    a1 = _panel_arrows({"arrows": ["from=atom:0,to=atom:3"]})
    a2 = _panel_arrows({"arrows": ["from=atom:0,to=atom:4"]})
    i1 = panel_input("[C-]#N.CC=O", a1, "author", "black", True, None)
    check("reuse: the same input gives the same key; another arrow, style or colour another key",
          panel_key(i1, "c") == panel_key(panel_input("[C-]#N.CC=O", a1, "author", "black", True, []), "c")
          and len({panel_key(i1, "c"), panel_key(panel_input("[C-]#N.CC=O", a2, "author", "black", True, None), "c"),
                   panel_key(panel_input("[C-]#N.CC=O", a1, "circled", "black", True, None), "c"),
                   panel_key(panel_input("[C-]#N.CC=O", a1, "author", "red", True, None), "c"),
                   panel_key(i1, "d"),
                   panel_key(panel_input("[C-]#N.CC=O", a1, "author", "black", True, None, no_clean=True), "c")}) == 6)
    tmp = tempfile.mkdtemp(prefix="cascade_reuse_")
    try:
        code = os.path.join(tmp, "code")
        os.makedirs(code)
        for f, body in (("mechanism_step.py", "A = 1\n"), ("mechanism_cascade.py", "B = 1\n")):
            open(os.path.join(code, f), "w").write(body)
        h0 = drawing_code_hash(code)
        open(os.path.join(code, "mechanism_cascade.py"), "w").write("B = 2\n")
        h1 = drawing_code_hash(code)
        open(os.path.join(code, "mechanism_step.py"), "w").write("A = 2\n")
        h2 = drawing_code_hash(code)
        check("reuse: an edit to a drawing script changes the code hash, an edit to the assembly does not",
              h0 == h1 and h1 != h2)
        doc = os.path.join(tmp, "p.cdxml")
        open(doc, "w").write("<CDXML/>")
        k1 = panel_key(i1, h0)
        kept = cache_put(os.path.join(tmp, "panels"), k1, i1, doc, {"identity": "same", "cdxml": doc})
        got = cache_get(os.path.join(tmp, "panels"), k1, i1)
        other = dict(i1, smiles="CC=O")
        check("reuse: a kept panel comes back with its report; another input under the same key does not",
              got is not None and got[0] == kept and got[1]["identity"] == "same" and got[1]["cdxml"] == kept
              and cache_get(os.path.join(tmp, "panels"), k1, other) is None
              and cache_get(os.path.join(tmp, "panels"), panel_key(other, h0), other) is None)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    # v47: the overlay's PNG has all four margins >= 28.8 pt and the "wrote" line states them; without the
    # padding it is under (4.3 pt measured 2026-12-13, read at 300 dpi)
    import contextlib
    import io
    import png_margin
    tmp = tempfile.mkdtemp(prefix="cascade_pad_")
    try:
        ospec = {"title": "", "steps": [{"smiles": "CC(=O)OC", "arrows": []}, {"arrow": "->", "reagents": "H2O"},
                                        {"smiles": "CC(=O)O", "arrows": []}]}
        got = {}
        for pad in (True, False):
            buf, out = io.StringIO(), os.path.join(tmp, f"o{pad}.png")
            with contextlib.redirect_stdout(buf):
                overlay_cascade(ospec, out, pad=pad)
            m = png_margin.measure_png(out, assume_dpi=170)
            got[pad] = (tuple(round(v, 1) for v in m), png_margin.printed_margins(buf.getvalue()))
        check(f"overlay PNG: all four margins >= {png_margin.MIN_MARGIN_PT} pt and printed on the 'wrote' line {got[True][0]}",
              min(got[True][0]) >= png_margin.MIN_MARGIN_PT and got[True][0] == got[True][1])
        check(f"control: with pad=False the overlay PNG is under it, and the line says its numbers {got[False][0]}",
              min(got[False][0]) < png_margin.MIN_MARGIN_PT and got[False][0] == got[False][1])
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    import chemdraw_render as C
    have, detail = (False, "--offline") if offline else C.chemdraw_available()
    if not have:
        print(f"  NOT RUN  the checks that draw with ChemDraw ({detail})")
    else:
        tmp = tempfile.mkdtemp(prefix="cascade_cd_")
        try:
            spec = {"title": "cyanohydrin", "steps": [
                {"smiles": "[C-]#N.CC=O", "arrows": ["from=atom:0,to=atom:3", "from=bond:3-4,to=atom:4"]},
                {"arrow": "A", "reagents": "HCN", "conditions": ""},
                {"smiles": "CC([O-])C#N.[H]C#N", "arrows": ["from=atom:2,to=atom:5", "from=bond:5-6,to=atom:6"]},
                {"arrow": "B", "reagents": "- CN^{-}"},
                {"smiles": "CC(O)C#N"}],
                "legend": [{"letter": "A", "text": "addition of cyanide"}, {"letter": "B", "text": "proton transfer"}]}
            # every ChemDraw call counted (ChemDraw was seen redrawing the same structures for hours)
            calls, real_render = [], C.render

            def counting(*args, **kw):
                calls.append(kw.get("cdxml_in"))
                return real_render(*args, **kw)
            C.render = counting
            try:
                r = chemdraw_cascade(spec, os.path.join(tmp, "c.png"), verbose=False,
                                     panels_dir=os.path.join(tmp, "panels"))
                n1 = len(calls)
                spec2 = dict(spec, legend=[{"letter": "A", "text": "cyanide adds to the carbonyl"},
                                           {"letter": "B", "text": "the alkoxide takes the proton of HCN"}])
                r2 = chemdraw_cascade(spec2, os.path.join(tmp, "c2.png"), verbose=False,
                                      panels_dir=os.path.join(tmp, "panels"))
                n2 = len(calls) - n1
            finally:
                C.render = real_render
            check(f"ChemDraw calls: one per panel and one for the cascade ({n1}, expected 4); the same cascade with "
                  f"another legend reuses every panel ({n2}, expected 1)",
                  n1 == 4 and n2 == 1 and [pp["reused"] for pp in r2["panels"]] == ["panels-dir"] * 3
                  and [pp["identity_in_cascade"] for pp in r2["panels"]] == ["same"] * 3)
            check("cascade: three panels in ONE ChemDraw document, each panel's species read back as its SMILES",
                  [pp["identity_in_cascade"] for pp in r["panels"]] == ["same"] * 3)
            check("cascade: every curved arrow drawn is in the document, none flagged",
                  r["ruler"]["arrows"] == 4 and r["ruler"]["flagged"] == 0 and r["ruler"]["unread"] == 0)
            check("cascade: nothing on top of anything (ChemDraw's count and the assembly's)",
                  "0 text/text, 0 text/bond, 0 arrow, 0 structure/structure" in (r["overlap_report"] or "")
                  and not any(r["assembly_overlaps"].values()))
            check("cascade: bond length 14.40 pt everywhere, >= 28.8 pt from every edge",
                  r["bond_lengths_pt"] and all(abs(v - BL) < 0.05 for v in r["bond_lengths_pt"])
                  and "smallest" in (r["edge"] or "") and not [x for x in r["problems"] if "edge" in x])
            root = ET.parse(r["cdxml"]).getroot()
            straight = [a for a in root.iter("arrow") if not a.get("AngularSize")]
            check("cascade: two lettered reaction arrows, the letters bold", len(straight) == 2 and
                  sum(1 for s in root.iter("s") if (s.text or "").strip() in ("A", "B") and int(s.get("face", "0")) & 1) == 2)
            check("cascade: no problem reported", r["problems"] == [])
            # mutation control: the per-panel identity check on the cascade document must see a wrong SMILES
            bad = panel_identity(r["cdxml"], 2 * ID_STRIDE, "CC(=O)C#N")[0]
            check("control: panel 2 read against another compound's SMILES is NOT 'same'", bad != "same")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    print(f"== mechanism_cascade selftest: {sum(ok)}/{len(ok)} ==")
    return 0 if all(ok) else 1


def _overlay_rows(widths, max_w):
    """The overlay route's wrap (width only), for the selftest's control."""
    rows, cur, cw = [], [], 0
    for i, w in enumerate(widths):
        if cw + w > max_w and cur:
            rows.append(cur); cur, cw = [], 0
        cur.append(i); cw += w
    if cur:
        rows.append(cur)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--spec")
    ap.add_argument("--out")
    ap.add_argument("--overlay", action="store_true", help="the old PNG overlay instead of ChemDraw")
    ap.add_argument("--format", help="PNG (default; from --out's extension) | PDF | SVG | TIFF (ChemDraw route)")
    ap.add_argument("--style", choices=("author", "circled"), help="arrow house style (ChemDraw route; default author)")
    ap.add_argument("--colour", "--color", dest="colour", choices=("black", "blue", "red"),
                    help="arrow colour (ChemDraw route; default black)")
    ap.add_argument("--keep-cdxml", help="the cascade's ChemDraw document (default <out stem>.cdxml)")
    ap.add_argument("--panels-dir", help="keep each panel's ChemDraw document and report here (panel-<key>.cdxml/.json), "
                                         "and reuse a panel kept there from the same input by the same code")
    ap.add_argument("--report", help="write the measurements as JSON here")
    ap.add_argument("--no-pad", action="store_true",
                    help="v47: do NOT pad the PNG (either route). By default its canvas is padded until all four "
                         "margins are >= 28.8 pt and the four numbers are printed; with --no-pad they are only "
                         "measured and printed. For a caller that tiles PNGs itself")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--offline", action="store_true", help="with --selftest: only the checks that need no ChemDraw")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest(offline=a.offline))
    if not a.spec or not a.out:
        ap.error("give --spec and --out")
    spec = json.load(open(a.spec, encoding="utf-8"))
    if a.no_pad:                # v47: by the environment, so that it reaches chemdraw_render on the ChemDraw route too
        import png_margin
        os.environ[png_margin.NO_PAD_ENV] = "1"
    route, why = choose_route(spec, a.overlay)
    if route == "overlay":
        print(f"[cascade] PNG overlay route (arrow_pushing.py) -- {why}. Its arrows are NOT placed against labels "
              f"and bonds and nothing measures them: look at the picture before using it.")
        overlay_cascade(spec, a.out)
        return
    print("[cascade] drawn by ChemDraw: each panel by mechanism_step.py, the whole cascade as one ChemDraw "
          "document (--overlay gives the old PNG overlay)")
    ext = os.path.splitext(a.out)[1].lstrip(".").upper()
    fmt = (a.format or {"PDF": "PDF", "SVG": "SVG", "TIF": "TIFF", "TIFF": "TIFF"}.get(ext, "PNG")).upper()
    r = chemdraw_cascade(spec, a.out, fmt=fmt, style=a.style, colour=a.colour, keep=a.keep_cdxml,
                         panels_dir=a.panels_dir)
    if a.report:
        json.dump(r, open(a.report, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    sys.exit(2 if r["problems"] else 0)


if __name__ == "__main__":
    main()
