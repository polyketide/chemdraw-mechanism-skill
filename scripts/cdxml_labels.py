#!/usr/bin/env python
"""cdxml_labels — a ChemDraw drawing's free-standing captions, OUT to PowerPoint and BACK.

Why both directions live in ONE file: the CDXML page <-> slide mapping is a single affine
transform, and the forward and reverse paths must use the SAME one. Written twice, they drift,
and nothing fails loudly when they do -- the labels just land a little off and someone nudges
them by hand forever. `Transform` below is the only definition; `--selftest` asserts it inverts.

The author's workflow (2026-10-16): the .pptx is the MASTER for the finished figure -- that is
where the aesthetic adjustment happens. So `merge` carries back position, size, weight, slope,
colour and the text itself, and the .cdxml is regenerated from it.

    split   drawing.cdxml            -> structures-only .cdxml  +  labels .json
    deck    structures .emf + .json  -> .pptx (one picture + one movable text box per label)
    merge   drawing.cdxml + .pptx    -> drawing with the labels where PowerPoint left them

What moves and what does not:
  * a <t> directly under <page>                 -> movable text box  (compound / enzyme names)
  * a <fragment> of ONE atom carrying a <t>     -> movable text box  (a caption drawn as a node)
  * a <t> under an <n>                          -> stays in the drawing (NH, OH, CH3 ... are
                                                   part of the structure; moving one is a lie)

The origin of the mapping is MEASURED once at `deck` time and written into the picture's `descr`,
so `merge` reads it off the artifact instead of being told again (a number retyped at the second
call is a number that can disagree with the first).

Usage:
    python cdxml_labels.py split --cdxml in.cdxml --out-cdxml bare.cdxml --out-json labels.json
    python cdxml_labels.py deck  --emf fig.emf --labels labels.json --origin 21.88,21.88 \
                                 --bare-cdxml bare.cdxml --out deck.pptx
    python cdxml_labels.py merge --cdxml in.cdxml --pptx deck.pptx --out out.cdxml
    python cdxml_labels.py --selftest
"""

from __future__ import annotations

import argparse
import json
import os
import re
import struct
import sys
import xml.etree.ElementTree as ET
import zipfile

PT_MM = 25.4 / 72.0
EMU_PER_PT = 12700
PRINT_MARGIN_PT = 36.0        # CDXML page coords -> ChemDraw's PDF coords (PrintMargins)
CROP_MARGIN_PT = 2.0          # chemdraw_render._crop_pdf_to_ink(margin_pt=2.0)
LO_RIGHT_PAD_PT = 24.0        # chemdraw_render.LO_RIGHT_PAD_PT
FACE_BOLD, FACE_ITALIC = 1, 2
# CDXML colortable index -> RRGGBB, for the indices ChemDraw's default table fixes.
COLOR_HEX = {"0": "000000", "2": "FF0000", "3": "FFFF00", "4": "00FF00",
             "5": "00FFFF", "6": "0000FF", "7": "FF00FF", "8": "990000", "10": "BEBEBE"}
HEX_COLOR = {v: k for k, v in COLOR_HEX.items()}
NAME_RE = re.compile(r"^label#([^|]+)\|")

A = "http://schemas.openxmlformats.org/drawingml/2006/main"
P = "http://schemas.openxmlformats.org/presentationml/2006/main"


class Transform:
    """CDXML page point  <->  slide point. The ONLY definition of the mapping.

    The slide's point grid is the CDXML's, shifted so that the EMF's left/top edge is 0.
    `origin` is that shift, in CDXML points: ink_bbox_min - PRINT_MARGIN - CROP_MARGIN.
    `pic` lets the picture be moved or resized in PowerPoint without breaking the mapping:
    everything is read relative to the picture's own frame.
    """

    def __init__(self, ox, oy, pic=(0.0, 0.0, 1.0, 1.0)):
        self.ox, self.oy = float(ox), float(oy)
        self.px, self.py, self.sx, self.sy = pic      # picture offset (slide pt) and scale

    def to_slide(self, x, y):
        return (self.px + (x - self.ox) * self.sx,
                self.py + (y - self.oy) * self.sy)

    def to_cdxml(self, x, y):
        return ((x - self.px) / self.sx + self.ox,
                (y - self.py) / self.sy + self.oy)


# --------------------------------------------------------------------------- CDXML side

def _runs_of(t):
    out = []
    for s in t.findall("s"):
        face = int(s.get("face") or 0)
        out.append({"text": s.text or "", "size": float(s.get("size") or 10),
                    "bold": bool(face & FACE_BOLD), "italic": bool(face & FACE_ITALIC),
                    "color": s.get("color") or "0",
                    "hex": COLOR_HEX.get(s.get("color") or "0", "000000"),
                    "font": s.get("font")})
    return out


def free_labels(root):
    """[(key, holder_element, t_element)] for every caption that is NOT an atom label."""
    page = root.find("page")
    out = []
    for ch in list(page):
        if ch.tag == "t":
            out.append((f"t{ch.get('id')}", ch, ch))
        elif ch.tag == "fragment":
            ns = ch.findall("n")
            if len(ns) == 1 and not ch.findall("b") and ns[0].findall("t"):
                out.append((f"f{ch.get('id')}", ch, ns[0].findall("t")[0]))
    return out


def cmd_split(a):
    tree = ET.parse(a.cdxml)
    root = tree.getroot()
    page = root.find("page")
    labels = []
    for key, holder, t in free_labels(root):
        bb = [float(v) for v in t.get("BoundingBox").split()]
        labels.append({"key": key, "kind": holder.tag, "bbox": bb, "runs": _runs_of(t)})
        page.remove(holder)
    parent = {c: p for p in root.iter() for c in p}
    left = [t for t in root.iter("t") if parent[t].tag != "n"]
    if left:
        sys.exit(f"ERROR: {len(left)} free <t> left after the split")
    tree.write(a.out_cdxml, encoding="UTF-8", xml_declaration=True)
    json.dump(labels, open(a.out_json, "w"), ensure_ascii=False, indent=1)
    print(f"  lifted {len(labels)} caption(s); "
          f"{len(list(ET.parse(a.out_cdxml).getroot().iter('t')))} atom label(s) stay in the drawing")
    for L in labels:
        print(f"    {L['kind']:<9} {L['key']:<10} {''.join(r['text'] for r in L['runs'])!r}")
    return 0


# --------------------------------------------------------------------------- geometry

def emf_mm(path):
    d = open(path, "rb").read()
    l, t, r, b = struct.unpack("<4i", d[24:40])
    return (r - l) / 100.0, (b - t) / 100.0


def content_box(cdxml):
    xs, ys = [], []
    for e in ET.parse(cdxml).getroot().iter():
        bb = e.get("BoundingBox")
        if bb and e.tag in ("t", "graphic", "arrow", "fragment"):
            v = [float(x) for x in bb.split()]
            xs += [v[0], v[2]]; ys += [v[1], v[3]]
    return min(xs), min(ys), max(xs), max(ys)


def check_origin(emf, bare_cdxml, origin, tol_pt=1.5):
    """The origin is only right if the EMF is as wide as the crop model says. Measure, don't trust."""
    w_mm, h_mm = emf_mm(emf)
    x0, y0, x1, y1 = content_box(bare_cdxml)
    want_w = (x1 - x0) + 2 * CROP_MARGIN_PT + LO_RIGHT_PAD_PT
    got_w = w_mm / PT_MM
    if abs(got_w - want_w) > tol_pt:
        sys.exit(f"ERROR: EMF is {got_w:.2f} pt wide, the crop model says {want_w:.2f} pt "
                 f"(content {x1 - x0:.2f} + 2x{CROP_MARGIN_PT} + {LO_RIGHT_PAD_PT}). "
                 f"The origin {origin} cannot be trusted; re-measure the ink box.")
    print(f"  origin gate: EMF {got_w:.2f} pt vs model {want_w:.2f} pt  (diff {got_w - want_w:+.2f})")
    return w_mm, h_mm


# --------------------------------------------------------------------------- deck

def cmd_deck(a):
    sys.path.insert(0, os.path.expanduser("~/.claude/skills/chem-figure/scripts"))
    from figure_pptx import Slide, write_figure_deck, audit_deck

    labels = json.load(open(a.labels))
    ox, oy = (float(v) for v in a.origin.split(","))
    w_mm, h_mm = check_origin(a.emf, a.bare_cdxml, a.origin)
    tr = Transform(ox, oy)

    bot = max(tr.to_slide(0, L["bbox"][3])[1] for L in labels) * PT_MM
    right = max(tr.to_slide(L["bbox"][2], 0)[0] for L in labels) * PT_MM
    sw, sh = max(w_mm, right + 2.0), max(h_mm, bot + 2.0)

    s = Slide()
    s.picture("figure (ChemDraw EMF, captions lifted out)", a.emf, 0, 0, w_mm / PT_MM, h_mm / PT_MM,
              descr=f"cdxml_labels origin_pt={ox},{oy} natural_pt={w_mm / PT_MM:.4f},{h_mm / PT_MM:.4f}")
    for L in labels:
        x, y = tr.to_slide(L["bbox"][0], L["bbox"][1])
        plain = "".join(r["text"] for r in L["runs"])
        s.rich_text(L["runs"], x, y, name=f"label#{L['key']}|{plain}")
    write_figure_deck(a.out, [s], sw, sh)
    bad = audit_deck(a.out)
    print(f"  slide {sw:.2f} x {sh:.2f} mm; picture + {len(labels)} movable text box(es)")
    print(f"  audit_deck: {'clean' if not bad else bad}")
    print(f"  wrote {a.out}")
    return 0 if not bad else 1


# --------------------------------------------------------------------------- merge

def read_deck(pptx):
    z = zipfile.ZipFile(pptx)
    root = ET.fromstring(z.read("ppt/slides/slide1.xml"))
    pic = root.find(f".//{{{P}}}pic")
    if pic is None:
        sys.exit("ERROR: slide 1 has no picture; this is not a cdxml_labels deck")
    descr = pic.find(f".//{{{P}}}cNvPr").get("descr") or ""
    m = re.search(r"origin_pt=([\d.-]+),([\d.-]+)\s+natural_pt=([\d.-]+),([\d.-]+)", descr)
    if not m:
        sys.exit("ERROR: the picture carries no cdxml_labels origin; "
                 "this deck was not made by `deck` (or the picture was replaced)")
    ox, oy, nw, nh = (float(g) for g in m.groups())
    xf = pic.find(f".//{{{A}}}xfrm")
    off, ext = xf.find(f"{{{A}}}off"), xf.find(f"{{{A}}}ext")
    px, py = int(off.get("x")) / EMU_PER_PT, int(off.get("y")) / EMU_PER_PT
    pw, ph = int(ext.get("cx")) / EMU_PER_PT, int(ext.get("cy")) / EMU_PER_PT
    tr = Transform(ox, oy, (px, py, pw / nw, ph / nh))

    boxes = []
    for sp in root.iter(f"{{{P}}}sp"):
        nv = sp.find(f".//{{{P}}}cNvPr")
        mm = NAME_RE.match(nv.get("name") or "")
        xf = sp.find(f".//{{{A}}}xfrm")
        if xf is None:
            continue
        off = xf.find(f"{{{A}}}off")
        # 🔴 Walk the paragraph's children IN ORDER: <a:br/> is a line break and
        # `iter(a:r)` skips it, so reading only the runs loses a two-line caption and the
        # merge would then flatten the author's layout back into the drawing.
        runs = []
        for para in sp.iter(f"{{{A}}}p"):
            for child in para:
                if child.tag == f"{{{A}}}br":
                    if runs:
                        runs[-1]["text"] += "\n"
                    continue
                if child.tag != f"{{{A}}}r":
                    continue
                rpr = child.find(f"{{{A}}}rPr")
                t = child.find(f"{{{A}}}t")
                if t is None:
                    continue
                clr = rpr.find(f".//{{{A}}}srgbClr") if rpr is not None else None
                runs.append({"text": t.text or "",
                             "size": (float(rpr.get("sz")) / 100 if rpr is not None and rpr.get("sz") else 10.0),
                             "bold": bool(rpr is not None and rpr.get("b") == "1"),
                             "italic": bool(rpr is not None and rpr.get("i") == "1"),
                             "hex": (clr.get("val") if clr is not None else "000000")})
        if not runs:
            continue
        boxes.append({"key": mm.group(1) if mm else None,
                      "x": int(off.get("x")) / EMU_PER_PT, "y": int(off.get("y")) / EMU_PER_PT,
                      "runs": runs})
    return tr, boxes, (pw / nw, ph / nh)


def cmd_merge(a):
    tr, boxes, scale = read_deck(a.pptx)
    print(f"  picture scale in the deck: {scale[0]:.4f} x {scale[1]:.4f}"
          f"{'  (resized -- positions are read relative to the picture)' if abs(scale[0] - 1) > 1e-4 else ''}")
    tree = ET.parse(a.cdxml)
    root = tree.getroot()
    by_key = {k: (holder, t) for k, holder, t in free_labels(root)}
    fonts = font_ids(root)
    seen, moved, restyled = set(), 0, 0

    for b in boxes:
        if b["key"] is None:
            print(f"  ! new text box {''.join(r['text'] for r in b['runs'])!r} -- "
                  f"not in the drawing, NOT merged (add it in ChemDraw)")
            continue
        if b["key"] not in by_key:
            print(f"  ! text box {b['key']} has no match in the drawing -- skipped")
            continue
        seen.add(b["key"])
        holder, t = by_key[b["key"]]
        bb = [float(v) for v in t.get("BoundingBox").split()]
        nx, ny = tr.to_cdxml(b["x"], b["y"])
        dx, dy = nx - bb[0], ny - bb[1]
        if abs(dx) > 0.01 or abs(dy) > 0.01:
            moved += 1
        _translate(holder, t, dx, dy)
        if _restyle(t, b["runs"], fonts):
            restyled += 1
        print(f"    {b['key']:<10} {''.join(r['text'] for r in b['runs'])!r:<26} "
              f"move ({dx:+7.2f}, {dy:+7.2f}) pt")

    for k in by_key:
        if k not in seen:
            print(f"  ! {k} is in the drawing but not in the deck -- left where it was")
    tree.write(a.out, encoding="UTF-8", xml_declaration=True)
    print(f"  {len(seen)} caption(s) merged, {moved} moved, {restyled} restyled -> {a.out}")
    return 0


def _translate(holder, t, dx, dy):
    """Move the caption. A one-atom fragment moves whole; a page <t> moves by itself."""
    targets = [t] if holder is t else list(holder.iter())
    for e in targets:
        p = e.get("p")
        if p:
            v = [float(x) for x in p.split()]
            e.set("p", f"{v[0] + dx:.2f} {v[1] + dy:.2f}")
        bb = e.get("BoundingBox")
        if bb:
            v = [float(x) for x in bb.split()]
            e.set("BoundingBox", " ".join(f"{q:.2f}" for q in
                                          (v[0] + dx, v[1] + dy, v[2] + dx, v[3] + dy)))


def font_ids(root):
    """(upright id, italic id) from the CDXML's own <fonttable>.

    🔴 ChemDraw says 'italic' TWICE: a separate font-table entry ("Arial Italic") AND the
    face bit 2. The drawing here uses both together. Rewriting a run with only the face bit
    would still render italic, but it would no longer match what the rest of the file does --
    and an identity merge (nothing moved) must leave the file alone, or every round trip
    quietly rewrites a part of the drawing it was not asked to touch.
    """
    up = it = None
    for f in root.iter("font"):
        nm = (f.get("name") or "")
        if "Italic" in nm:
            it = it or f.get("id")
        else:
            up = up or f.get("id")
    return up, it


def _line_starts(text):
    """ChemDraw's `LineStarts`: the index each line after the first begins at, then the
    total character count. "Orf29 / \nBnvC" -> "9 13". Recomputed, never carried over."""
    if "\n" not in text:
        return None
    starts, pos = [], 0
    for line in text.split("\n")[:-1]:
        pos += len(line) + 1
        starts.append(pos)
    return " ".join(str(v) for v in starts + [len(text)])


def _restyle(t, runs, fonts):
    """Rewrite the <s> children from the deck's runs. Returns True if anything changed."""
    before = ET.tostring(t, encoding="unicode")
    # 🔴 Coalesce neighbours that share a style. A line break arrives from the deck as
    # <a:br/> BETWEEN two runs, so a caption ChemDraw wrote as ONE <s> containing "\n"
    # would come back as two identical <s> elements -- same rendering, but an identity
    # merge would report a change every single time, and a gate that always fires is a
    # gate nobody reads.
    merged = []
    for r in runs:
        k = (r["size"], r["bold"], r["italic"], r["hex"].upper())
        if merged and merged[-1][0] == k:
            merged[-1][1]["text"] += r["text"]
        else:
            merged.append((k, dict(r)))
    runs = [r for _, r in merged]
    full = "".join(r["text"] for r in runs)
    ls = _line_starts(full)
    if ls:
        t.set("LineStarts", ls)
    else:
        t.attrib.pop("LineStarts", None)
    up, italic = fonts
    up = up or (t.findall("s")[0].get("font") if t.findall("s") else None)
    for s in list(t.findall("s")):
        t.remove(s)
    for r in runs:
        face = (FACE_BOLD if r["bold"] else 0) | (FACE_ITALIC if r["italic"] else 0)
        s = ET.SubElement(t, "s")
        fid = (italic if (r["italic"] and italic) else up)
        if fid:
            s.set("font", fid)
        s.set("size", f"{r['size']:g}")
        s.set("color", HEX_COLOR.get(r["hex"].upper(), "0"))
        if face:
            s.set("face", str(face))
        s.text = r["text"]
    return ET.tostring(t, encoding="unicode") != before


# --------------------------------------------------------------------------- selftest

def selftest():
    ok = True
    t = Transform(21.88, 21.88)
    for x, y in ((0, 0), (24.0, 451.1), (740.11, 24.0), (-5.5, 1000.25)):
        bx, by = t.to_slide(x, y)
        rx, ry = t.to_cdxml(bx, by)
        if abs(rx - x) > 1e-9 or abs(ry - y) > 1e-9:
            print(f"FAIL: transform does not invert at ({x}, {y})"); ok = False
    t2 = Transform(21.88, 21.88, (10.0, -4.0, 0.5, 0.5))
    for x, y in ((0, 0), (300.0, 200.0)):
        rx, ry = t2.to_cdxml(*t2.to_slide(x, y))
        if abs(rx - x) > 1e-9 or abs(ry - y) > 1e-9:
            print(f"FAIL: moved/resized picture does not invert at ({x}, {y})"); ok = False
    # a resized picture must actually change where a slide point lands
    if abs(Transform(0, 0, (0, 0, 1.0, 1.0)).to_cdxml(100, 0)[0]
           - Transform(0, 0, (0, 0, 0.5, 0.5)).to_cdxml(100, 0)[0]) < 1:
        print("FAIL: picture scale is ignored"); ok = False
    if HEX_COLOR.get("FF0000") != "2":
        print("FAIL: colour table does not round-trip"); ok = False
    for text, want in (("Orf29 / \nBnvC", "9 13"), ("abc", None), ("a\nb\nc", "2 4 5")):
        got = _line_starts(text)
        if got != want:
            print(f"FAIL: LineStarts({text!r}) = {got!r}, expected {want!r}"); ok = False
    print(f"selftest: {'OK' if ok else 'FAILED'}")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--selftest", action="store_true")
    sub = ap.add_subparsers(dest="cmd")
    p = sub.add_parser("split"); p.add_argument("--cdxml", required=True)
    p.add_argument("--out-cdxml", required=True); p.add_argument("--out-json", required=True)
    p = sub.add_parser("deck"); p.add_argument("--emf", required=True)
    p.add_argument("--labels", required=True); p.add_argument("--origin", required=True)
    p.add_argument("--bare-cdxml", required=True); p.add_argument("--out", required=True)
    p = sub.add_parser("merge"); p.add_argument("--cdxml", required=True)
    p.add_argument("--pptx", required=True); p.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    if a.cmd == "split":
        sys.exit(cmd_split(a))
    if a.cmd == "deck":
        sys.exit(cmd_deck(a))
    if a.cmd == "merge":
        sys.exit(cmd_merge(a))
    ap.error("give a subcommand or --selftest")


if __name__ == "__main__":
    main()
