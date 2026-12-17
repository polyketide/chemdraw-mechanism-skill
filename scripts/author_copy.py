#!/usr/bin/env python3
"""author_copy -- a corrected COPY of a drawing the author made in ChemDraw; the original is never written.

WHY (author, 2026-12-08: 出副本). The author's own figures were measured, not changed: of 86 hand-drawn
CDXML files 67 start closer than 28.8 pt to the page corner and 3 carry a non-ACS line width in their
header. A copy is made by sending the file through `chemdraw_render` WITHOUT Clean Up -- everything drawn is
moved clear of the page corner, the page is made large enough, ChemDraw's ACS Document 1996 settings are
applied -- and keeping the CDXML ChemDraw saves back.

WHAT A COPY MAY CHANGE, AND WHAT IT MAY NOT. Position on the page, the page size, the document settings.
Nothing else. That is checked on every file, original against copy, and a copy that fails is DELETED:
    identity   every structure RDKit can read, by InChIKey, as a multiset (and the count it cannot read)
    objects    the number of atoms, bonds, texts, arrows, graphics, curves
    text       every text's characters, and the font of every run (a Symbol run forced to Arial is
               another letter -- measured: 13 such runs in 8 of the author's files)
    layout     no pair of atoms moves relative to each other (a rigid move: spans equal within 0.05 pt)
    labels     no label broken over two lines that was on one (found by LOOKING at a pilot copy: moving a
               figure 21 pt to the right put a "COOH" across x = 523 pt and ChemDraw wrote it CO over OH;
               every count, every character and every InChIKey were unchanged)
    overlaps   not more than the original had
    margins    all four >= 28.8 pt in the copy

WHAT IT DOES NOT DO, on purpose. It does not rescale bonds. Measured over the same 86 files: 12 are drawn
at 17.0 pt bonds with 12 pt text -- a self-consistent other document style (the Wiley one), not a wrong
ACS drawing -- and 7 hold fragments of two bond lengths. Converting the first is a restyle and fixing the
second moves parts of a layout the author arranged; both are reported with their numbers and left to the
author.

USAGE
    author_copy.py --out-dir DIR FILE.cdxml [FILE.cdxml ...]      [--manifest out.json] [--root PREFIX]
    author_copy.py --selftest
Names in DIR are the path below --root with "/" written "__". The manifest holds numbers and paths only.
"""
import argparse, collections, contextlib, hashlib, io, json, math, os, re, statistics, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import chemdraw_render as C  # noqa: E402

SPAN_TOL_PT = 0.05
OBJECT_TOL_PT = 2.0
ATOM_TOL_PT = 0.06


def _font_table(xml):
    return dict(re.findall(r'<font id="(\d+)"[^>]*name="([^"]*)"', xml))


def _unescape(t):
    return (t.replace("&lt;", "<").replace("&gt;", ">").replace("&quot;", '"').replace("&apos;", "'")
            .replace("&amp;", "&"))


def _font_key(name, face):
    """(family, bold, italic). ChemDraw writes one bold run as font "Arial" + face bit 1 in one save and as
    font "Arial Bold" in another (measured 2026-12-08: 35 characters of one figure moved between the two
    spellings on a re-save); both are the same glyphs."""
    try:
        f = int(face or 0)
    except ValueError:
        f = 0
    bold = bool(re.search(r"\bBold\b", name)) or bool(f & 1)
    ital = bool(re.search(r"\b(Italic|Oblique)\b", name)) or bool(f & 2)
    fam = re.sub(r"\s+(Bold|Italic|Oblique)\b", "", name).strip()
    return f"{fam}{' bold' if bold else ''}{' italic' if ital else ''}"


def fingerprint(path):
    """What a copy must leave as it is. -> dict (counts, text multiset, per-font character counts,
    structure keys, atom span). Only what is DRAWN is counted: a fragment nested inside a node is the
    expansion of an abbreviation (CO2H, OMe ...) and is not on the page -- ChemDraw writes labels for its
    atoms on one save and not on another (measured: 6 such labels appeared on a re-save)."""
    import xml.etree.ElementTree as ET
    xml = open(path, encoding="utf-8", errors="replace").read()
    ft = _font_table(xml)
    root = ET.fromstring(re.sub(r"<!DOCTYPE[^>]*>", "", xml).encode("utf-8"))
    counts = collections.Counter({tag: 0 for tag in ("n", "b", "t", "arrow", "graphic", "curve")})
    texts, font_chars, pts = collections.Counter(), collections.Counter(), []
    anchors = []                 # (kind, x, y) of every text, arrow, graphic and curve that is drawn
    atom_sig, bonds_raw, atom_of = collections.Counter(), [], {}

    def centre(el):
        h, t = el.get("Head3D"), el.get("Tail3D")
        if h and t:
            h, t = [float(v) for v in h.split()], [float(v) for v in t.split()]
            return (h[0] + t[0]) / 2, (h[1] + t[1]) / 2
        bb = el.get("BoundingBox")
        if not bb:
            return None
        v = [float(x) for x in bb.split()]
        return (v[0] + v[2]) / 2, (v[1] + v[3]) / 2

    def walk(el, parent_tag):
        if el.tag == "fragment" and parent_tag == "n":
            return                                           # the hidden expansion of an abbreviation
        if el.tag == "graphic" and el.get("SupersededBy"):
            return           # the old-format twin of an <arrow>, not drawn: ChemDraw writes one per arrow on
            #                  one save and none on another (measured 2026-12-08: 15 arrows, graphics 21 -> 36)
        if el.tag in counts:
            counts[el.tag] += 1
        if el.tag == "n" and el.get("p"):
            x, y = el.get("p").split()[:2]
            pts.append((float(x), float(y)))
        if el.tag == "n":
            # what the atom IS, as the file states it (not what a reader derives): element, charge, isotope,
            # radical, node type, and the characters of its label. Computed annotations ChemDraw rewrites on
            # every save (AS, Geometry, BS, NumHydrogens) are left out.
            lab = re.sub(r"\s+", "", "".join(sx.text or "" for t in el.findall("t") for sx in t.iter("s")))
            sig = (el.get("Element") or "6", el.get("Charge") or "0", el.get("Isotope"), el.get("Radical") or "None",
                   el.get("NodeType") or "Element", lab)
            atom_sig[sig] += 1
            atom_of[el.get("id")] = sig
        if el.tag == "b":
            bonds_raw.append((el.get("B"), el.get("E"), el.get("Order") or "1", el.get("Display"), el.get("Display2")))
        if el.tag == "t":
            chunk = ""
            for sx in el.findall("s"):
                txt = sx.text or ""
                chunk += txt
                font_chars[_font_key(ft.get(sx.get("font"), "?"), sx.get("face"))] += len(re.sub(r"\s", "", txt))
            key = re.sub(r"\s+", " ", chunk).strip()
            texts[key] += 1
            if el.get("p"):
                x, y = el.get("p").split()[:2]
                anchors.append(("t:" + key, float(x), float(y)))
            return
        if el.tag in ("arrow", "graphic", "curve"):
            c = centre(el)
            if c:
                anchors.append((el.tag, c[0], c[1]))
        for ch in el:
            walk(ch, el.tag)

    walk(root, None)
    span = (max(p[0] for p in pts) - min(p[0] for p in pts), max(p[1] for p in pts) - min(p[1] for p in pts)) \
        if pts else (0.0, 0.0)
    # a label ChemDraw placed `PositioningType="absolute"` carries its position a second time, in
    # PositioningOffset; (that point - the label's own p) must be the same in the copy
    bond_sig = collections.Counter()
    for b, e, order, d1, d2 in bonds_raw:
        ends = (str(atom_of.get(b)), str(atom_of.get(e)))
        if d1 is None and d2 is None:                        # a plain bond has no direction; a wedge has
            ends = tuple(sorted(ends))
        bond_sig[(ends, order, d1, d2)] += 1
    by_id = {el.get("id"): el for el in root.iter() if el.get("id")}
    pinned = []
    for cp in root.iter("chemicalproperty"):
        lab = by_id.get(cp.get("ChemicalPropertyDisplayID"))
        if cp.get("PositioningType") == "absolute" and cp.get("PositioningOffset") and lab is not None and lab.get("p"):
            o, p = [float(v) for v in cp.get("PositioningOffset").split()[:2]], [float(v) for v in lab.get("p").split()[:2]]
            pinned.append((round(o[0] - p[0], 2), round(o[1] - p[1], 2)))
    rd = C.offline_read(path)
    keys = sorted(k or "" for k in (rd.get("keys") or [])) if rd.get("ok") else None
    return dict(counts=dict(counts), texts=texts, font_chars=font_chars, span=span, n_pts=len(pts),
                keys=keys, n_frag=rd.get("n_frag"), read_ok=bool(rd.get("ok")), pts=pts, anchors=anchors,
                pinned=pinned, atom_sig=atom_sig, bond_sig=bond_sig)


def _unmatched(pts, others, tol):
    """How many of `pts` have none of `others` within `tol` (largest of |dx|, |dy|)."""
    cell = max(tol, 0.5)
    grid = collections.defaultdict(list)
    for x, y in others:
        grid[(math.floor(x / cell), math.floor(y / cell))].append((x, y))
    n = 0
    for x, y in pts:
        cx, cy = math.floor(x / cell), math.floor(y / cell)
        if not any(abs(q[0] - x) <= tol and abs(q[1] - y) <= tol
                   for i in (-1, 0, 1) for j in (-1, 0, 1) for q in grid.get((cx + i, cy + j), ())):
            n += 1
    return n


def compare(a, b):
    """-> list of reasons the copy is NOT the same drawing ([] == same). `a` original, `b` copy."""
    why = []
    for tag in ("n", "b", "t", "arrow", "graphic", "curve"):
        if a["counts"][tag] != b["counts"][tag]:
            why.append(f"number of <{tag}> {a['counts'][tag]} -> {b['counts'][tag]}")
    if a["texts"] != b["texts"]:
        gone = sum((a["texts"] - b["texts"]).values())
        new = sum((b["texts"] - a["texts"]).values())
        why.append(f"text content differs: {gone} text(s) of the original not in the copy, {new} new")
    if a["font_chars"] != b["font_chars"]:
        diff = {k: (a["font_chars"].get(k, 0), b["font_chars"].get(k, 0))
                for k in set(a["font_chars"]) | set(b["font_chars"])
                if a["font_chars"].get(k, 0) != b["font_chars"].get(k, 0)}
        why.append(f"characters per font differ (font: original, copy): {diff}")
    if a["read_ok"] != b["read_ok"]:
        why.append(f"structures readable: {a['read_ok']} -> {b['read_ok']}")
    elif a["read_ok"] and a["keys"] != b["keys"]:
        ca, cb = collections.Counter(a["keys"]), collections.Counter(b["keys"])
        why.append(f"structure identities differ: {sum((ca - cb).values())} of the original's "
                   f"{len(a['keys'])} InChIKey(s) not in the copy, {sum((cb - ca).values())} new")
    if a["n_pts"] == b["n_pts"] and (abs(a["span"][0] - b["span"][0]) > SPAN_TOL_PT
                                     or abs(a["span"][1] - b["span"][1]) > SPAN_TOL_PT):
        why.append(f"not a rigid move: the atoms span {a['span'][0]:.2f} x {a['span'][1]:.2f} pt in the "
                   f"original and {b['span'][0]:.2f} x {b['span'][1]:.2f} pt in the copy")
    # the atoms and bonds as the FILE states them. The InChIKey comparison above covers only what RDKit can
    # read (in one of the author's files 18 of 85 structures it cannot), and a reader derives; this counts.
    # Measured 2026-12-08: an atom carrying Charge="1" under a label that does not show the charge (the
    # "+" was a separate symbol) came back from ChemDraw without the charge -- same picture, same label,
    # another compound.
    if a.get("atom_sig") is not None and b.get("atom_sig") is not None:
        da, db = a["atom_sig"] - b["atom_sig"], b["atom_sig"] - a["atom_sig"]
        if da or db:
            why.append(f"atoms as stated in the file differ (element / charge / isotope / radical / type / label): "
                       f"{sum(da.values())} of the original's not in the copy, {sum(db.values())} new")
        da, db = a["bond_sig"] - b["bond_sig"], b["bond_sig"] - a["bond_sig"]
        if da or db:
            why.append(f"bonds as stated in the file differ (order / wedge / ends): {sum(da.values())} of the "
                       f"original's not in the copy, {sum(db.values())} new")
    # every drawn object, not only the atoms, must have made the SAME move. Through the first batch only
    # the atoms' span was compared; a caption left behind while its structure moved would have passed.
    # Nothing here relies on the ORDER of objects in the file: ChemDraw re-orders them on a save (seen
    # 2026-12-08: 22 of 84 atoms kept their place in the file). Tolerance for texts, arrows and graphics:
    # ChemDraw re-measures them (largest seen over 39 copies of the author's files: 1.4 pt).
    if a["n_pts"] == b["n_pts"] and a.get("anchors") is not None and b.get("anchors") is not None:
        pa, pb = (a["pts"], b["pts"]) if a["pts"] else ([x[1:] for x in a["anchors"]], [x[1:] for x in b["anchors"]])
        if pa and len(pa) == len(pb):
            dx = sum(p[0] for p in pb) / len(pb) - sum(p[0] for p in pa) / len(pa)
            dy = sum(p[1] for p in pb) / len(pb) - sum(p[1] for p in pa) / len(pa)
            if a["pts"]:
                off = _unmatched([(x + dx, y + dy) for x, y in a["pts"]], b["pts"], ATOM_TOL_PT)
                if off:
                    why.append(f"not a rigid move: {off} atom(s) are not where the others' move ({dx:.1f}, {dy:.1f} pt) "
                               "puts them")
            ga, gb = collections.defaultdict(list), collections.defaultdict(list)
            for k, x, y in a["anchors"]:
                ga[k].append((x + dx, y + dy))
            for k, x, y in b["anchors"]:
                gb[k].append((x, y))
            off = sum(_unmatched(ga[k], gb[k], OBJECT_TOL_PT) + _unmatched(gb[k], ga[k], OBJECT_TOL_PT)
                      for k in ga if len(ga[k]) == len(gb.get(k, ())))
            if off:
                why.append(f"{off} text(s)/arrow(s)/graphic(s) did not move with the structures "
                           f"(the structures moved {dx:.1f}, {dy:.1f} pt)")
    if len(a.get("pinned") or []) == len(b.get("pinned") or []):
        left = sum(1 for p, q in zip(a.get("pinned") or [], b.get("pinned") or [])
                   if abs(p[0] - q[0]) > 0.05 or abs(p[1] - q[1]) > 0.05)
        if left:
            why.append(f"{left} absolutely positioned label(s): the second copy of the position "
                       "(PositioningOffset) was not moved with the label")
    return why


def texts_without_box(xml):
    """How many <t> carry no BoundingBox. Such a text has no stated size: chemdraw_render estimates one (on
    the generous side) and overlap_report cannot see it at all."""
    return sum(1 for m in re.finditer(r"<t\b[^>]*>", xml) if "BoundingBox=" not in m.group(0))


def line_breaks(xml):
    """Where every text of more than one line is broken: sorted [[hash of its characters, LineStarts]].
    The hash stands for the text, so the manifest carries no wording.

    v44. `wrapped` only COUNTS such texts. A caption of three lines that is still three lines in the
    copy, broken at other words, counted the same and passed without a word (noticed 2026-12-12 when
    the copies were compared as pictures)."""
    out = []
    for m in re.finditer(r"<t\b([^>]*)>(.*?)</t>", xml, re.S):
        ls = re.search(r'\bLineStarts="([^"]*)"', m.group(1))
        if ls and len(ls.group(1).split()) >= 2:
            chars = "".join(re.findall(r"<s\b[^>]*>(.*?)</s>", m.group(2), re.S))
            out.append([hashlib.md5(chars.encode("utf-8")).hexdigest()[:10], ls.group(1).strip()])
    return sorted(out)


def rebroken(a, b):
    """How many multi-line texts of `a` are in `b` with the same characters but OTHER line starts."""
    left = [x for x in a if x not in b]
    there = {}
    for h, ls in b:
        there.setdefault(h, []).append(ls)
    return sum(1 for h, ls in left if h in there and ls not in there[h])


def measure(path):
    """-> dict of what is reported per file (numbers only)."""
    et, short = C.edge_report(path)
    ot, on = C.overlap_report(path)
    try:
        bl = C.drawn_bond_lengths(path)
        meds = sorted(round(r, 2) for r in bl) if bl else []
    except Exception:
        meds = []
    m = re.search(r"left (-?[\d.]+) pt, top (-?[\d.]+) pt, right (-?[\d.]+) pt, bottom (-?[\d.]+) pt", et or "")
    xml = open(path, encoding="utf-8", errors="replace").read()
    hdr = {k: (re.search(r'<CDXML\b[^>]*?\b%s="([^"]*)"' % k, xml, re.S) or [None, None])[1]
           for k in ("BondLength", "LineWidth", "BoldWidth", "HashSpacing", "MarginWidth", "BondSpacing")}
    return dict(margins=[float(v) for v in m.groups()] if m else None, short=short, overlaps=on,
                wrapped=C.wrapped_labels(xml), breaks=line_breaks(xml),
                bond_min=meds[0] if meds else None, bond_max=meds[-1] if meds else None,
                bond_median=meds[len(meds) // 2] if meds else None, header=hdr,
                page=C.sheet_page(xml)[2])


def bond_class(m):
    """How the drawn bond lengths sit against ACS 14.4 pt. -> 'acs' | 'other-style' | 'mixed' | 'none'."""
    if m["bond_median"] is None:
        return "none"
    if (m["bond_max"] - m["bond_min"]) / m["bond_median"] > 0.08:
        return "mixed"
    return "acs" if abs(m["bond_median"] - 14.4) / 14.4 <= 0.02 else "other-style"


def make_copy(src, out_dir, name):
    """-> manifest row. The original is opened for reading only."""
    row = dict(source=src, name=name, made=False)
    out_png, out_cdx = os.path.join(out_dir, name + ".png"), os.path.join(out_dir, name + ".cdxml")
    for p in (out_png, out_cdx):
        if os.path.exists(p):
            os.remove(p)
    before_md5 = C_md5(src)
    try:
        fa, ma = fingerprint(src), measure(src)
    except Exception as e:                                   # a file this tool cannot even measure
        row["refused"] = [f"the original could not be measured: {type(e).__name__}"]
        return row
    buf, err = io.StringIO(), io.StringIO()
    # A file whose texts have no boxes cannot be measured as it stands. Measured 2026-12-08 on one of the
    # author's files (10 of 142 texts without a box): "left 16.3 pt, 0 overlaps" in the file, left 68.3 pt
    # and 5 overlaps once ChemDraw had opened and saved it WITHOUT anything being moved -- and the copy,
    # which has the same 5, was refused for "more overlaps than the original". For such a file the
    # original's margins, broken labels and overlaps are read from that unmoved pass. What the original IS
    # (structures, atoms, bonds, texts, fonts) is still read from the original itself.
    nobox = texts_without_box(open(src, encoding="utf-8", errors="replace").read())
    if nobox:
        base = os.path.join(out_dir, name + ".unmoved-baseline.cdxml")
        base_png = os.path.join(out_dir, name + ".unmoved-baseline.png")
        try:
            with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(err):
                C.render(cdxml_in=src, out=base_png, fmt="PNG", clean=False, readback="off", place=False,
                         auto_page=False, keep_chemdraw_cdxml=base)
            if os.path.exists(base) and os.path.getsize(base) > 0:
                ma = measure(base)
                row["before_measured_in"] = (f"the original as ChemDraw saves it without moving anything "
                                             f"({nobox} text(s) in the file have no box)")
        except (SystemExit, Exception):
            pass
        finally:
            for p in (base, base_png):
                if os.path.exists(p):
                    os.remove(p)
    row["before"] = ma
    row["bond_class"] = bond_class(ma)
    try:
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(err):
            C.render(cdxml_in=src, out=out_png, fmt="PNG", clean=False, readback="off",
                     keep_chemdraw_cdxml=out_cdx, flatten=True)
    except SystemExit as e:
        row["refused"] = ["the render was refused: " + re.sub(r"\s+", " ", str(e))[:240]]
    except Exception as e:
        row["refused"] = [f"the render failed: {type(e).__name__}"]
    if C_md5(src) != before_md5:
        row.setdefault("refused", []).append("THE ORIGINAL CHANGED ON DISK DURING THE RUN")
    if "refused" not in row:
        if not (os.path.exists(out_cdx) and os.path.getsize(out_cdx) > 0):
            row["refused"] = ["ChemDraw saved no CDXML back"]
        else:
            fb, mb = fingerprint(out_cdx), measure(out_cdx)
            row["after"] = mb
            why = compare(fa, fb)
            if mb["short"]:
                why.append(f"still at the edge ({', '.join(mb['short'])}): margins {mb['margins']}")
            if mb["wrapped"] > ma["wrapped"]:
                why.append(f"ChemDraw broke {mb['wrapped'] - ma['wrapped']} label(s) over two lines in the copy "
                           f"({ma['wrapped']} -> {mb['wrapped']}): a label lies across a page boundary")
            if mb["overlaps"] > ma["overlaps"]:
                why.append(f"more overlaps than the original: {ma['overlaps']} -> {mb['overlaps']}")
            if mb["wrapped"] < ma["wrapped"]:
                row["notes"] = [f"{ma['wrapped'] - mb['wrapped']} label(s) ChemDraw had broken over more lines in the "
                                "original (they reached past a page boundary there) are on fewer lines in the copy"]
            moved = rebroken(ma.get("breaks") or [], mb.get("breaks") or [])
            if moved:
                row.setdefault("notes", []).append(
                    f"{moved} text(s) of more than one line are broken at OTHER places in the copy than in the "
                    "original (the same number of lines is not the same lines): read them in the copy")
            if why:
                row["refused"] = why
            row["structures_read"] = (len(fa["keys"]) if fa["keys"] is not None else None)
            row["structures_unread"] = (fa["keys"].count("") if fa["keys"] is not None else None)
    if "refused" in row:
        for p in (out_png, out_cdx):                         # a copy that is not the same drawing does not stay
            if os.path.exists(p):
                os.remove(p)
    else:
        row["made"] = True
    return row


def _selftest_breaks():
    """-> list of failures. Pure text, no ChemDraw."""
    a = '<t LineStarts="12 30 41" p="1 1"><s>one two three four five six seven</s></t><t LineStarts="4"><s>COOH</s></t>'
    same = line_breaks("<CDXML>" + a + "</CDXML>")
    other = line_breaks("<CDXML>" + a.replace("12 30 41", "8 30 41") + "</CDXML>")
    fewer = line_breaks("<CDXML>" + a.replace("12 30 41", "30 41") + "</CDXML>")
    fails = []
    if len(same) != 1 or "one" in json.dumps(same):
        fails.append(f"breaks: a three-line text read as {same}")
    if rebroken(same, same) != 0 or rebroken(same, other) != 1:
        fails.append(f"breaks: the same lines counted {rebroken(same, same)}, other lines {rebroken(same, other)} (want 0, 1)")
    if rebroken(same, fewer) != 1 or rebroken(same, []) != 0:
        fails.append("breaks: a text on fewer lines, or one that is gone, is not counted as it should be (want 1, 0)")
    return fails


def C_md5(path):
    import hashlib
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def selftest():
    import tempfile
    fails, n = [], 0
    d = tempfile.mkdtemp(prefix="author-copy-")
    base = ('<CDXML CreationProgram="ChemDraw 22.0.0.22" BondLength="14.4" LineWidth="0.6"><fonttable id="1">'
            '<font id="3" charset="iso-8859-1" name="Arial"/><font id="7" charset="x" name="Symbol"/></fonttable>'
            '<page HeightPages="1" WidthPages="1"><fragment><n id="1" p="{x1} 100"/><n id="2" p="{x2} 100"/>'
            '<n id="3" p="{x3} {y3}" Element="8" NumHydrogens="1"><t p="{x3} {y3}"><s font="3" size="10">OH</s>'
            '</t></n><b B="1" E="2"/><b B="2" E="3"/></fragment><t p="{tx} 150"><s font="{f}" size="10">a</s>'
            '<s font="3" size="10">-form</s></t></page></CDXML>')
    def w(name, **k):
        p = os.path.join(d, name)
        kw = dict(x1=10.0, x2=24.4, x3=31.6, y3=112.47, f=7, tx=50)
        kw.update(k)
        open(p, "w").write(base.format(**kw))
        return p
    try:
        a = fingerprint(w("a.cdxml"))
        # 1: a rigid move is the same drawing
        n += 1
        same = compare(a, fingerprint(w("moved.cdxml", x1=60.0, x2=74.4, x3=81.6, tx=100)))
        if same:
            fails.append(f"1: a rigid move was refused: {same}")
        # 2 [mutation]: the Symbol run forced to Arial -- same characters, another font
        n += 1
        r2 = compare(a, fingerprint(w("font.cdxml", f=3)))
        if not any("per font" in x for x in r2):
            fails.append(f"2: a Symbol run turned into Arial passed: {r2}")
        # 3 [mutation]: one atom moved relative to the others (not rigid)
        n += 1
        r3 = compare(a, fingerprint(w("bent.cdxml", x3=41.6)))
        if not any("rigid" in x for x in r3):
            fails.append(f"3: a non-rigid change passed: {r3}")
        # 4 [mutation]: a text dropped
        n += 1
        p4 = w("drop.cdxml")
        s4 = open(p4).read()
        open(p4, "w").write(re.sub(r'<t p="50 150">.*?</t>', "", s4, flags=re.S))
        r4 = compare(a, fingerprint(p4))
        if not any("number of <t>" in x for x in r4) or not any("text content" in x for x in r4):
            fails.append(f"4: a dropped caption passed: {r4}")
        # 5: with RDKit, another molecule is refused by identity even when every count is equal
        n += 1
        try:
            import rdkit  # noqa: F401
            p5 = w("elem.cdxml")
            s5 = open(p5).read().replace('Element="8"', 'Element="16"').replace(">OH<", ">SH<")
            open(p5, "w").write(s5)
            r5 = compare(a, fingerprint(p5))
            if not a["read_ok"]:
                fails.append("5: the fixture is not readable as a structure, so the identity case tests nothing")
            elif not any("identit" in x for x in r5):
                fails.append(f"5: O -> S passed the identity comparison: {r5}")
        except ImportError:
            print("  [SKIP] no RDKit; identity comparison not exercised (case 5)")
        # 7: what ChemDraw legitimately rewrites on a re-save is NOT a difference: bold spelled as a font
        # name instead of a face bit, and a label written for an atom inside an abbreviation's hidden
        # expansion. [mutation] the same label on a DRAWN atom is a difference.
        n += 1
        t7 = ('<CDXML CreationProgram="ChemDraw 22.0.0.22"><fonttable id="1"><font id="3" charset="x" name="Arial"/>'
              '<font id="9" charset="x" name="Arial Bold"/></fonttable><page><fragment><n id="1" p="10 10"/>'
              '<n id="2" p="24.4 10" NodeType="Nickname"><fragment><n id="5" p="24.4 10" Element="8">{hid}</n>'
              '</fragment><t p="24.4 10"><s font="3" size="10">CO2H</s></t></n><b B="1" E="2"/>{drawn}</fragment>'
              '<t p="50 50"><s font="{bf}" size="10" face="{face}">Title</s></t></page></CDXML>')
        def w7(name, **k):
            p = os.path.join(d, name)
            open(p, "w").write(t7.format(**k))
            return p
        lab = '<t p="24.4 10"><s font="3" size="10">O</s></t>'
        o7 = fingerprint(w7("o7.cdxml", hid="", drawn="", bf=3, face=1))
        ok7 = compare(o7, fingerprint(w7("r7.cdxml", hid=lab, drawn="", bf=9, face=0)))
        bad7 = compare(o7, fingerprint(w7("m7.cdxml", hid="", drawn='<n id="8" p="30 30" Element="8">' + lab + "</n>",
                                          bf=3, face=1)))
        if ok7 or not any("text content" in x for x in bad7):
            fails.append(f"7: re-save spellings refused ({ok7}) or a new drawn label passed ({bad7})")
        # 10: the old-format twin ChemDraw writes for an arrow is not a new object; [mutation] a graphic
        # that supersedes nothing is
        n += 1
        t10 = ('<CDXML CreationProgram="ChemDraw 22.0.0.22"><page><fragment><n id="1" p="10 10"/><n id="2" p="24.4 10"/>'
               '<b B="1" E="2"/></fragment><arrow id="5" Head3D="80 10 0" Tail3D="40 10 0"/>{g}</page></CDXML>')
        def w10(name, g):
            p = os.path.join(d, name)
            open(p, "w").write(t10.format(g=g))
            return p
        o10 = fingerprint(w10("o10.cdxml", ""))
        ok10 = compare(o10, fingerprint(w10("r10.cdxml", '<graphic id="6" SupersededBy="5" BoundingBox="80 10 40 10" GraphicType="Line"/>')))
        bad10 = compare(o10, fingerprint(w10("m10.cdxml", '<graphic id="6" BoundingBox="80 10 40 10" GraphicType="Line"/>')))
        if ok10 or not any("number of <graphic>" in x for x in bad10):
            fails.append(f"10: an arrow's old-format twin was refused ({ok10}) or a new graphic passed ({bad10})")
        # 8 [mutation]: the caption stays where it was while the structure moves 50 pt
        n += 1
        r8 = compare(a, fingerprint(w("left-behind.cdxml", x1=60.0, x2=74.4, x3=81.6)))
        r8b = compare(a, fingerprint(w("label-re-measured.cdxml", x1=60.0, x2=74.4, x3=81.6, tx=101.4)))
        if not any("did not move with" in x for x in r8) or r8b:
            fails.append(f"8: a caption left behind passed ({r8}) or one that moved with the structure was refused ({r8b})")
        # 9 [mutation]: an absolutely positioned label whose second position was left behind
        n += 1
        t9 = ('<CDXML CreationProgram="ChemDraw 22.0.0.22"><fonttable id="1"><font id="3" charset="x" name="Arial"/>'
              '</fonttable><page><fragment id="4"><n id="1" p="{x} 10"/><n id="2" p="{x2} 10"/><b B="1" E="2"/></fragment>'
              '<t id="6" p="{x} 40"><s font="3" size="10">name</s></t><chemicalproperty id="7" '
              'ChemicalPropertyDisplayID="6" ChemicalPropertyType="1" PositioningType="absolute" '
              'PositioningOffset="{ox} 40" BasisObjects="4"/></page></CDXML>')
        def w9(name, **k):
            p = os.path.join(d, name)
            open(p, "w").write(t9.format(**k))
            return p
        o9 = fingerprint(w9("o9.cdxml", x=10.0, x2=24.4, ox=10.0))
        ok9 = compare(o9, fingerprint(w9("ok9.cdxml", x=40.0, x2=54.4, ox=40.0)))
        bad9 = compare(o9, fingerprint(w9("bad9.cdxml", x=40.0, x2=54.4, ox=10.0)))
        if ok9 or not any("PositioningOffset" in x for x in bad9):
            fails.append(f"9: a label moved with its second position was refused ({ok9}) or one left behind passed ({bad9})")
        # 11 [mutation]: a charge the label does not show is dropped -- same picture, same characters;
        # and [control] the same objects written in another ORDER are the same drawing
        n += 1
        t11 = ('<CDXML CreationProgram="ChemDraw 22.0.0.22"><fonttable id="1"><font id="3" charset="x" name="Arial"/>'
               '</fonttable><page>{body}</page></CDXML>')
        f11 = ('<fragment><n id="1" p="10 10"/><n id="2" p="24.4 10" Element="7" NumHydrogens="1"{ch}>'
               '<t p="24.4 10"><s font="3" size="10">NH</s></t></n><b B="1" E="2"/></fragment>')
        c11a, c11b = '<t p="60 40"><s font="3" size="10">one</s></t>', '<t p="90 40"><s font="3" size="10">one</s></t>'
        def w11(name, body):
            p = os.path.join(d, name)
            open(p, "w").write(t11.format(body=body))
            return p
        o11 = fingerprint(w11("o11.cdxml", f11.format(ch=' Charge="1"') + c11a + c11b))
        bad11 = compare(o11, fingerprint(w11("m11.cdxml", f11.format(ch="") + c11a + c11b)))
        ok11 = compare(o11, fingerprint(w11("r11.cdxml", c11b + c11a + f11.format(ch=' Charge="1"'))))
        if ok11 or not any("atoms as stated" in x for x in bad11):
            fails.append(f"11: a re-ordered file was refused ({ok11}) or a dropped charge passed ({bad11})")
        # 12: a text without a box is counted (it is what makes a file unmeasurable as it stands)
        n += 1
        if texts_without_box('<t p="1 1"><s>a</s></t><t p="1 1" BoundingBox="0 0 2 2"><s>b</s></t><n><t><s>c</s></t></n>') != 2:
            fails.append("12: texts without a box miscounted")
        # 6: bond classes
        n += 1
        got = [bond_class(dict(bond_median=m, bond_min=lo, bond_max=hi)) for m, lo, hi in
               ((14.4, 14.3, 14.45), (17.0, 16.9, 17.1), (14.4, 14.4, 17.1), (None, None, None))]
        if got != ["acs", "other-style", "mixed", "none"]:
            fails.append(f"6: bond classes {got}")
        # 13 (v44) [mutation]: a multi-line text broken at other places is counted; the same lines are not
        n += 1
        fails += ["13: " + f for f in _selftest_breaks()]
    finally:
        import shutil
        shutil.rmtree(d, ignore_errors=True)
    if fails:
        for f in fails:
            print("  [FAIL] " + f)
        print(f"SELFTEST FAILED — {len(fails)} of {n}")
        return 1
    print(f"SELFTEST OK — {n}/{n} (incl. 9 mutation controls)")
    return 0


def main():
    ap = argparse.ArgumentParser(description="corrected copies of the author's own ChemDraw files")
    ap.add_argument("files", nargs="*")
    ap.add_argument("--list", help="a text file with one CDXML path per line")
    ap.add_argument("--out-dir")
    ap.add_argument("--root", default="", help="path prefix removed from each file to make its copy's name")
    ap.add_argument("--manifest")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    files = list(a.files)
    if a.list:
        files += [l.rstrip("\n") for l in open(a.list, encoding="utf-8") if l.strip()]
    if not files or not a.out_dir:
        sys.exit("give --out-dir and at least one CDXML")
    out_dir = os.path.abspath(a.out_dir)
    os.makedirs(out_dir, exist_ok=True)
    for f in files:
        if os.path.abspath(os.path.dirname(f)) == out_dir:
            sys.exit(f"refusing: {f} is inside --out-dir; a copy must never be able to land on its original")
    rows, t0 = [], time.time()
    names = set()
    for i, f in enumerate(files, 1):
        rel = os.path.abspath(f)
        if a.root and rel.startswith(os.path.abspath(a.root)):
            rel = rel[len(os.path.abspath(a.root)):]
        name = re.sub(r"\.cdxml$", "", rel.strip("/").replace("/", "__"), flags=re.I)
        while name in names:
            name += "_"
        names.add(name)
        row = make_copy(f, out_dir, name)
        rows.append(row)
        m = (row.get("after") or {}).get("margins")
        print(f"[{i}/{len(files)}] {'copy made' if row['made'] else 'NO COPY'}"
              + (f" | margins {m} | bonds {row.get('bond_class')}" if row["made"] else
                 f" | {len(row.get('refused', []))} reason(s)") + f" | {time.time() - t0:.0f} s", flush=True)
        if a.manifest:
            json.dump(rows, open(a.manifest, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    made = sum(r["made"] for r in rows)
    print(f"copies made {made} of {len(rows)}; refused {len(rows) - made}; "
          f"bond classes {dict(collections.Counter(r.get('bond_class') for r in rows))}")


if __name__ == "__main__":
    main()
