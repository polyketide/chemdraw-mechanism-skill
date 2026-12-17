#!/usr/bin/env python3
"""chemdraw_render — render through the REAL ChemDraw engine, in ACS Document 1996.

Not an imitation of ChemDraw: this drives the user's installed ChemDraw 22 over
AppleScript, so the output IS ChemDraw output. Everything else in this toolbox
approximates the ACS look with RDKit or Indigo; this is the ground truth those
approximations are measured against.

Why it works: ChemDraw 22 ships `NSAppleScriptEnabled = true` and a real
`ChemDraw.sdef`, and its `document` class exposes every ACS drawing setting as a
WRITABLE property -- fixed length, line width, bold width, hash spacing, bond
spacing, chain angle, label font/size, caption font/size. So the ACS preset is
set numerically, not by hunting through menus. Values come from acs1996.py, the
one source; this module only converts units.

    ChemDraw units: lengths in 1/1440 in  -> pt * 20
                    font sizes in 1/20 pt -> pt * 20   (same factor, different reason)

PIPELINE   SMILES --Indigo--> CDXML --normalize--> ChemDraw --> PNG/TIFF/PDF

🔴 The normalize step is not optional. Indigo's CDXML, opened as-is in ChemDraw,
renders with three defects that are OURS, not ChemDraw's (all measured):
  1. aromatic rings as `Order="1.5"` + `Display="Dash"` -> dashed circles instead
     of Kekule bonds. Fixed upstream by asking Indigo for `--kekule`.
  2. every text run hard-codes `<s font="3">` = Times New Roman, which overrides
     the document's LabelFont, so atom labels come out serif however the document
     is set. Fixed by pointing every run at the Arial entry in the font table.
  3. `EnhancedStereoType="Absolute"` on each stereocentre plus a
     `<graphic SymbolType="Absolute">` -> an "abs" beside every centre and an
     "Abs" box in the corner. Fixed by removing both.

LIMITS, stated rather than discovered later:
  * macOS only, and ChemDraw must be INSTALLED AND LICENSED. It is a GUI app:
    this launches it.
  * `margin width` (ACS 1.6 pt) IS in the AppleScript dictionary and is writable
    (ChemDraw.sdef, `document` class; read 40 and set to 32 on 2026-12-08). Until
    v38 this docstring said it was not, and the tool printed "margin 1.6 pt" while
    leaving the document's own value in place -- an Indigo CDXML declares none, so
    ChemDraw used its default 2.0 pt. v38-v42 left it off by default so that earlier
    figures re-rendered unchanged; v43 applies it by default (author, 2026-12-08:
    fix everything that is short of a submission figure) and `--no-acs-margin`
    keeps the document's own. The report line states the value the document had.
  * Save formats: PNG, TIFF, PDF, SVG, EPS (SAVE_TYPES). 🔴 `save ... as` takes the
    CFBundleTypeName from ChemDraw's Info.plist, NOT the extension: "SVG" is refused
    with error -50, "Scalable Vector Graphics (SVG)" works (both measured
    2026-12-08). From v11 to v37 this tool recorded "ChemDraw on macOS cannot write
    SVG or EPS" on the strength of the two literal strings alone -- a negative
    result that was never checked against the application's own type list. The
    selftest now compares SAVE_TYPES with that list.
  * Slower than the RDKit path by roughly a second per structure, and it steals
    focus. Use it for final artwork, not for iterating.
  * 🔴 It never closes a document it did not open (v38). Through v37 it began by
    closing EVERY open ChemDraw document `saving no`, to get a clean slate for
    `front document` -- an unsaved drawing of the user's was discarded without a
    word. Its own document now has a unique name (DOC_PREFIX) and is found by that
    name; only leftovers carrying the prefix are closed.
  * 🔴 The PDF is ALWAYS A4 portrait (595 x 842 pt) and is cut by that page; the PNG is
    cropped to the content and is not. A drawing whose coordinates leave the page loses
    the part outside in the PDF (and in the EMF made from it) while the PNG stays whole;
    a drawing wider than the page is split over two pages. Neither the page's
    `DrawingSpace` / `Width` / `Height` nor `WidthPages` changes this (measured
    2026-10-16), and the AppleScript dictionary has no page setting; the page comes
    from the document's `MacPrintInfo` (File > Page Setup, saved by ChemDraw), which
    can be copied into a generated CDXML. The PDF gate (`pdf_page_problems`) refuses
    such a file. v43: a drawing that leaves less than 28.8 pt on the right or at the
    bottom of the portrait sheet is given the landscape record by itself when one
    landscape sheet holds it, else more sheets (`choose_page`). `WidthPages` does change
    the DOCUMENT page, which is what ChemDraw's label placement follows (measured
    2026-12-08), though not the PDF sheet.
  * EMF has two routes (v39). `--emf-via pdf` (default): that PDF -> LibreOffice, so the
    drawing must fit the page. `--emf-via svg`: ChemDraw's SVG -> svg2emf.py, no page. They
    give DIFFERENT frames (the PDF route pads right and bottom), which is why the default
    was not changed.
  * 🔴 A PDF can be cut INSIDE the page (found in v39, fixed in v40). A CDXML that is not
    DrawingSpace="Poster" -- every --smiles render, Indigo writes them -- is confined to the
    printable area (clip x 36..559, y 24.5..794.5 pt) with its origin at that rectangle's
    corner, so L-alanine from --smiles lost the top of its O and the left of its wedge in the
    PDF and in the EMF made from it, and passed the v24 gate, which checks that every label is
    present as text, not that its ink is whole. Since v40: (1) a --smiles drawing is moved to
    28.8 pt from the origin (`--no-place` restores the old position); (2) every PDF is compared
    with the PNG saved from the same open document, ink box and coverage, in both directions
    (`pdf_ink_problems`); (3) an author's non-poster CDXML near its origin gets a WARNING.
    ⚠ (1) changes how a --smiles render looks when it has a label at its left edge: "H2N" is
    drawn on one line again instead of stacked -- the stacking was an effect of the corner.
"""
import argparse, math, os, re, shutil, subprocess, sys, tempfile, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import acs1996
import png_margin                       # v47: the PNG's own margins (measured, padded to 28.8 pt, printed)
from _resolve import resolve

BUNDLE_ID = "com.perkinelmer.ChemDraw.22"
APP_GLOB = "/Applications/ChemDraw*.app"
PT_TO_CD = 20            # 1 pt = 20 units of 1/1440 in; font sizes are in 1/20 pt too

# 🔴 What AppleScript's `save ... as` wants is the CFBundleTypeName in ChemDraw's Info.plist,
# not the extension and not the name on the Save As popup. `--selftest` checks every value
# here against the installed application's own list, so a typo or a renamed type in another
# ChemDraw version fails the selftest instead of becoming "ChemDraw cannot write X".
SAVE_TYPES = {
    "PNG": "PNG",
    "TIFF": "TIFF",
    "PDF": "PDF",
    "SVG": "Scalable Vector Graphics (SVG)",
    "EPS": "Encapsulated PostScript",
}

# SVG-vs-PNG size agreement, in points. See svg_problems(); the value is measured, in CHANGELOG v38.
SVG_PNG_TOL_PT = 3.0     # measured difference: 1.0 pt on both figures tried (the SVG rounds to whole px)

# Every document this tool opens in ChemDraw is a temp file whose name starts with this.
# It is how the tool finds ITS document among the user's, and the only kind it ever closes.
DOC_PREFIX = "cssrender-"


# v46: the lock lives at a FIXED path. Through v45 it lived under tempfile.gettempdir(), which is $TMPDIR
# when that is set and /tmp when it is not, so a process started without TMPDIR (a scheduler job, another
# window) took a DIFFERENT lock and could drive ChemDraw at the same time (measured 2026-12-12: the other
# window's processes shared ours only because they happened to inherit TMPDIR). Older copies of this
# script still take the legacy location, so a v46 run takes the fixed lock AND every legacy location, all
# in one sorted order (two v46 runs can therefore never deadlock; an old run holds one legacy lock only).
LOCKDIR = os.path.join(os.path.expanduser("~"), ".cache", "chem-structure-studio", "chemdraw.lock")
_LEGACY_LOCK_NAME = "chem-structure-studio-chemdraw.lock"


def _legacy_lockdirs():
    parents = {tempfile.gettempdir(), os.environ.get("TMPDIR") or "/tmp", "/tmp"}
    try:                                   # macOS per-user temp dir, even when TMPDIR is unset here
        parents.add(os.confstr("CS_DARWIN_USER_TEMP_DIR"))
    except (ValueError, OSError, AttributeError, TypeError):
        pass
    return sorted({os.path.join(os.path.realpath(p), _LEGACY_LOCK_NAME) for p in parents if p})


LEGACY_LOCKDIRS = _legacy_lockdirs()


def _lock_paths():
    return sorted({LOCKDIR, *LEGACY_LOCKDIRS})


def _lock_owner(path=None):
    try:
        return int(open(os.path.join(path or LOCKDIR, "pid")).read().strip())
    except (OSError, ValueError):
        return None


def _pid_alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


class _ChemDrawLock:
    """🔴 ChemDraw is ONE GUI application; two AppleScript sessions driving it at
    the same time interleave their `open` and `front document`, and one run saves
    the OTHER run's document under its own filename. Measured: a Figure 2 render
    came back at Figure 4's exact dimensions because a background job still had
    Figure 4 open. Discipline did not prevent that (I had already written down
    "do not drive it concurrently" and then did); a lock does. mkdir is the atomic
    primitive available on macOS without flock(1)."""

    def __init__(self, timeout=900):
        self.timeout = timeout
        self.held = []

    def _take(self, path, t0):
        while True:
            try:
                os.mkdir(path)
                try:
                    open(os.path.join(path, "pid"), "w").write(str(os.getpid()))
                except OSError:
                    pass
                return
            except FileExistsError:
                try:
                    age = time.time() - os.path.getmtime(path)
                except OSError:                 # released between the mkdir and this line
                    continue
                # v43c: a run that was killed while holding the lock left it behind, and the next run
                # then waited out the timeout (measured 2026-12-08: a stopped probe blocked a batch).
                # The owner's PID is in the lock; an owner that no longer exists holds nothing.
                owner = _lock_owner(path)
                if owner is not None and not _pid_alive(owner) and age > 3:
                    sys.stderr.write(f"[lock] breaking a lock whose owner (pid {owner}) is gone\n")
                    shutil.rmtree(path, ignore_errors=True)
                    continue
                if age > self.timeout:          # a crashed run left it behind
                    sys.stderr.write(f"[lock] breaking a stale lock ({age:.0f}s old)\n")
                    shutil.rmtree(path, ignore_errors=True)
                    continue
                if time.time() - t0 > self.timeout:
                    sys.exit(f"ERROR: another ChemDraw render has held {path} for "
                             f"{self.timeout}s. Check for a stuck osascript.")
                time.sleep(2)

    def __enter__(self):
        t0 = time.time()
        self.held = []
        try:
            for path in _lock_paths():
                os.makedirs(os.path.dirname(path), exist_ok=True)
                self._take(path, t0)
                self.held.append(path)
        except BaseException:
            for path in reversed(self.held):
                shutil.rmtree(path, ignore_errors=True)
            self.held = []
            raise
        return self

    def __exit__(self, *a):
        for path in reversed(self.held):
            shutil.rmtree(path, ignore_errors=True)
        self.held = []


def cdxml_page_aspect(path):
    """Aspect ratio of the CDXML page, for checking what came back is what we sent."""
    try:
        txt = open(path, encoding="utf-8").read()
        m = re.search(r'<page[^>]*BoundingBox="([-\d.]+) ([-\d.]+) ([-\d.]+) ([-\d.]+)"', txt)
        if not m:
            return None
        x0, y0, x1, y1 = (float(m.group(i)) for i in range(1, 5))
        w, h = abs(x1 - x0), abs(y1 - y0)
        return (w / h) if h else None
    except Exception:
        return None


SOFFICE = "/Applications/LibreOffice.app/Contents/MacOS/soffice"


def _emf_text_records(path):
    """Count EMR_EXTTEXTOUTW/A records in an EMF. The gate for 'still editable'.

    An EMF whose text was flattened to outlines still opens and still ungroups in
    PowerPoint, so it LOOKS like a win — but the labels can no longer be retyped,
    which is the whole reason for shipping EMF instead of a picture. Count the
    text records rather than trusting the conversion."""
    import struct
    d = open(path, "rb").read()
    if d[40:44] != b" EMF":
        return -1
    off, n = 0, 0
    while off < len(d) - 8:
        t, sz = struct.unpack_from("<II", d, off)
        if sz < 8 or off + sz > len(d):
            break
        if t in (83, 84):          # EMR_EXTTEXTOUTA / EMR_EXTTEXTOUTW
            n += 1
        off += sz
    return n


def _cdxml_labels(cdxml):
    """Every text the CDXML asks ChemDraw to draw (atom labels, captions), whitespace removed."""
    import html
    s = open(cdxml, encoding="utf-8").read()
    out = []
    for t in re.findall(r"<t\b[^>]*>(.*?)</t>", s, re.S):
        txt = re.sub(r"\s", "", html.unescape("".join(re.findall(r"<s\b[^>]*>(.*?)</s>", t, re.S))))
        if txt:
            out.append(txt)
    return out


def pdf_page_problems(pdf, cdxml, tol=0.5):
    """-> list of reasons the PDF is not the whole drawing ([] == whole). Compares the PRODUCT
    with the SOURCE: a gate that compares two conversions of the same PDF cannot see a part
    that was already missing from that PDF (2026-10-16: four review figures passed the EMF
    crop gate with labels cut away by the A4 page).

    1. one page only: ChemDraw puts whatever passes the right edge on a second page;
    2. no drawn path and no glyph outside the page (ChemDraw's white paper polygon, fill only,
       is ignored: it overhangs the page by design and cannot be seen);
    3. every character of every CDXML label is among the page's visible text, counted, so a
       third "NH2" missing next to two that are present still fails. This catches what (2)
       cannot: ChemDraw drops a text whose box crosses the page edge without writing any of
       its glyphs (a header row 3.5 pt above the page, measured)."""
    from collections import Counter
    import pymupdf
    doc = pymupdf.open(pdf)
    bad = []
    if len(doc) != 1:
        bad.append(f"the drawing was split over {len(doc)} pages; ChemDraw paginates whatever passes "
                   "the page edge, so it is wider or taller than the page")
    page = doc[0]
    W, H = page.rect.width, page.rect.height

    def off(r):
        return r.x0 < -tol or r.y0 < -tol or r.x1 > W + tol or r.y1 > H + tol
    ink = [d for d in page.get_drawings()
           if not (d.get("type") == "f" and d.get("fill") == (1.0, 1.0, 1.0) and not d.get("color"))]
    rects = [d["rect"] for d in ink]
    glyphs = []
    raw = page.get_text("rawdict", clip=pymupdf.INFINITE_RECT())
    for b in raw["blocks"]:
        for ln in b.get("lines", []):
            for sp in ln["spans"]:
                glyphs += [(c["c"], pymupdf.Rect(c["bbox"])) for c in sp["chars"] if c["c"].strip()]
    out_paths = [r for r in rects if off(r)]
    out_glyphs = [c for c, r in glyphs if off(r)]
    if out_paths or out_glyphs:
        allr = rects + [r for _, r in glyphs]
        u = pymupdf.Rect(allr[0])
        for r in allr:
            u |= r
        bad.append(f"content leaves the {W:.0f} x {H:.0f} pt page: {len(out_paths)} path(s), "
                   f"{len(out_glyphs)} glyph(s) {''.join(out_glyphs)[:40]!r}; drawn extent "
                   f"x {u.x0:.1f}..{u.x1:.1f}, y {u.y0:.1f}..{u.y1:.1f}")
    # v46: the labels ChemDraw DRAWS. The atoms inside an abbreviation's expansion carry labels of their own
    # that are never drawn; counted, they refused every PDF with "SCoA" in it (measured 2026-12-12: "52 of
    # the CDXML's 58 labels are not on the page", all 52 inside the two SCoA labels of one Claisen step).
    labels = _cdxml_drawn_labels(cdxml)
    seen = re.sub(r"\s", "", page.get_text())
    # 🔴 Per LABEL, with multiplicity -- NOT a character multiset over the whole page.
    # The multiset test was unsound here (2026-10-16): it reported 16 missing characters
    # on a figure in which every one of 123 labels was present and visible, because a
    # character short in one place is cancelled by a spare of the same character
    # anywhere else on the page. Worse, it cannot be satisfied by a correct figure --
    # it has no term for a glyph the text layer does not carry.
    # 🔴 And ChemDraw renders a RIGHT-JUSTIFIED label with its chemical groups REVERSED:
    # "CO2H" is drawn "HO2C", "OCH3" is drawn "H3CO" (measured). That is a group-order
    # reversal, not a character reversal -- "CO2H"[::-1] is "H2OC", which is not there.
    # Accept the group-reversed form, or every right-justified label reads as missing.
    def _group_reverse(s):
        return "".join(reversed(re.findall(r"[A-Z][a-z]?\d*|\d+|.", s)))
    # v46: an ABBREVIATION label is reversed by ChemDraw's own reading of its groups, which keeps a nickname
    # whole: "SCoA" right-justified is drawn "CoAS", "SEnz" "EnzS" (measured 2026-12-12; the rule above
    # gives "ACoS" and refused that PDF). For such a label every reversal of its capital-initial pieces,
    # grouped any way, is accepted: the check is that the label is ON the page, not how it is spelled.
    abbrev_labels = _cdxml_abbreviation_labels(cdxml)
    missing = []
    for lab, need in Counter(labels).items():
        flat = re.sub(r"\s", "", lab)
        forms = {flat, _group_reverse(flat)}
        if lab in abbrev_labels:
            forms |= _label_reversals(flat)
        got = sum(seen.count(f) for f in forms)
        if got < need:
            missing.append((lab, need, got))
    if missing:
        bad.append(f"{sum(n - g for _, n, g in missing)} of the CDXML's {len(labels)} labels are not on "
                   f"the page (label, drawn, found): {missing[:12]}")
    return bad


def _cdxml_abbreviation_labels(cdxml):
    """The texts of the abbreviation labels in a CDXML: the <t> of an <n> that holds an expansion (a
    <fragment>) or is a nickname, fragment, generic or unspecified label. Empty if it does not parse."""
    import xml.etree.ElementTree as ET
    try:
        root = ET.parse(cdxml).getroot()
    except ET.ParseError:
        return set()
    out = set()
    for n in root.iter("n"):
        if n.find("fragment") is not None or n.get("NodeType") in ("Nickname", "Fragment", "GenericNickname", "Unspecified"):
            for t in n.findall("t"):
                txt = re.sub(r"\s", "", "".join((s.text or "") for s in t.iter("s")))
                if txt:
                    out.add(txt)
    return out


def _label_reversals(s, most=10):
    """Every order a right-justified label can be drawn in: its capital-initial pieces ("S", "Co", "A")
    grouped in every way that keeps their order ("S" + "CoA", "SCo" + "A" ...), the groups reversed."""
    pieces = re.findall(r"[A-Z][^A-Z]*|[^A-Z]+", s)
    if len(pieces) < 2 or len(pieces) > most:
        return {s}
    out = set()
    for cuts in range(1 << (len(pieces) - 1)):
        groups, cur = [], pieces[0]
        for i, p in enumerate(pieces[1:]):
            if cuts >> i & 1:
                groups.append(cur)
                cur = p
            else:
                cur += p
        groups.append(cur)
        out.add("".join(reversed(groups)))
    return out


def _cdxml_drawn_labels(cdxml):
    """Like _cdxml_labels, minus the text ChemDraw does not draw: the labels of atoms INSIDE a
    contracted abbreviation. A nickname node (`<n>` holding a `<fragment>`) stores its expansion
    with every inner atom's own `<t>`, and draws only its own "Tyr". Measured 2026-12-08 on a
    23-structure figure: 157 `<t>` hold 532 characters, three contracted "Tyr" account for 15 of
    them (N 3, H 6, O 6), and the SVG carries the other 517 -- exactly.
    Falls back to _cdxml_labels if the file does not parse as XML."""
    import xml.etree.ElementTree as ET
    try:
        root = ET.parse(cdxml).getroot()
    except ET.ParseError:
        return _cdxml_labels(cdxml)
    parent = {c: p for p in root.iter() for c in p}
    out = []
    for t in root.iter("t"):
        hidden, e = False, t
        while e in parent:
            p = parent[e]
            if e.tag == "fragment" and p.tag == "n":
                hidden = True
                break
            e = p
        if hidden:
            continue
        txt = re.sub(r"\s", "", "".join((s.text or "") for s in t.iter("s")))
        if txt:
            out.append(txt)
    return out


def _svg_texts(svg):
    """The characters ChemDraw wrote as real <text> in an SVG, whitespace removed."""
    import html
    s = open(svg, encoding="utf-8", errors="replace").read()
    return re.sub(r"\s", "", html.unescape("".join(
        re.sub(r"<[^>]+>", "", t) for t in re.findall(r"<text\b[^>]*>(.*?)</text>", s, re.S))))


def _svg_size_pt(svg):
    """(width, height) the SVG declares. ChemDraw writes them in px at 72 per inch, i.e. points."""
    head = open(svg, encoding="utf-8", errors="replace").read(2000)
    m = re.search(r'<svg\b[^>]*?\bwidth="([\d.]+)(?:px|pt)?"[^>]*?\bheight="([\d.]+)(?:px|pt)?"', head, re.S)
    return (float(m.group(1)), float(m.group(2))) if m else None


def _png_size_pt(png):
    from PIL import Image
    im = Image.open(png)
    dx, dy = im.info.get("dpi", (300, 300))
    return im.size[0] / dx * 72, im.size[1] / dy * 72


def svg_problems(svg, cdxml, png=None, size_tol_pt=None):
    """-> list of reasons the SVG is not the whole drawing, as text ([] == whole).

    Same principle as the PDF gate: compare the PRODUCT with the SOURCE, and with the PNG
    of the same session, which crops to content and cannot clip.
    1. it contains drawing elements at all;
    2. every character of the CDXML's labels is present as <text> (a multiset: ChemDraw
       writes one <text> per run, so labels cannot be matched whole; a label converted to
       outlines, or dropped, leaves the multiset short);
    3. its declared size matches the PNG's content size within `size_tol_pt`.
    """
    from collections import Counter
    if size_tol_pt is None:
        size_tol_pt = SVG_PNG_TOL_PT
    bad = []
    s = open(svg, encoding="utf-8", errors="replace").read()
    if not re.search(r"<(path|line|polyline|polygon|rect|circle|ellipse|text)\b", s):
        return ["the SVG contains no drawing element"]
    want = Counter("".join(_cdxml_drawn_labels(cdxml)))
    have = Counter(_svg_texts(svg))
    short = {c: (n, have.get(c, 0)) for c, n in want.items() if have.get(c, 0) < n}
    if short:
        bad.append(f"{sum(n - g for n, g in short.values())} label character(s) of the CDXML are not "
                   f"<text> in the SVG (char: wanted, found): "
                   f"{dict(list(short.items())[:12])} -- outlined or dropped, either way not editable text")
    if png:
        a, b = _svg_size_pt(svg), _png_size_pt(png)
        if a is None:
            bad.append("the SVG declares no width/height")
        elif abs(a[0] - b[0]) > size_tol_pt or abs(a[1] - b[1]) > size_tol_pt:
            bad.append(f"the SVG is {a[0]:.1f} x {a[1]:.1f} pt but the PNG of the same document is "
                       f"{b[0]:.1f} x {b[1]:.1f} pt; one of them is not the whole drawing")
    return bad


# 🔴 v40. For a CDXML whose <page> does NOT say DrawingSpace="Poster" -- which is what Indigo writes,
# i.e. every --smiles render -- ChemDraw's PDF is cut by a clip path INSIDE the page, not by the
# page: the content stream begins `36 817.5 m 559 817.5 l 559 47.5 l 36 47.5 l h W n` -- x 36..559,
# y 24.5..794.5 pt from the top, the printable area -- and CDXML (0, 0) is drawn AT that rectangle's
# top-left corner (measured 2026-12-08: an atom at p="60 0" has its label centred on y = 24.6 pt).
# So an atom near the CDXML origin has half its label outside the clip.
# A DrawingSpace="Poster" document (cdxml_scheme writes these) is different: its clip is the whole
# page and its origin is the page corner (four such PDFs read the same day: clip 0..595 or 0..842
# wide; a figure starting 4.9 pt from the origin was whole). The v24/v26 rules are about those.
# Near the corner of a non-poster document ChemDraw is also unstable in what it draws at all:
#   min coordinate  0  -> PDF ink starts at exactly (36.00, 24.48); PNG larger by 2.24 x 3.92 pt
#                  10  -> amine drawn stacked ("H2" over "N") in both; PDF and PNG agree
#                  15  -> PDF draws "H2N" on one line; the PNG has lost the "H2" (9.5 pt narrower)
#                 28.8 -> "H2N" on one line in both; they agree to 0.4 pt
# Hence two things: a drawing this tool lays out itself (--smiles) is moved to 2 bond lengths from
# the origin (the margin cdxml_scheme.place_on_page has used since v26), and every PDF is compared
# with the PNG saved from the same open document, in BOTH directions -- at 15 pt it was the PNG
# that was wrong.
PLACE_MARGIN_PT = 28.8
MAX_EXTRA_PASSES = 4
PDF_PNG_TOL_PT = 1.0     # agreeing renders (5 figures, 84..716 pt wide) differ by <= 0.24 pt, one pixel, at
                         # the PNG's true resolution (see _png_true_dpi); the cut one by 2.16 x 3.84 pt
PDF_PNG_MIN_COVER = 0.985


# v43 -- every attribute of a CDXML that holds an ABSOLUTE position. Not written from memory of the
# format: counted over the 216 distinct CDXML files on this Mac (ChemDraw 20-25.5, Indigo, this
# tool's own generators; CHANGELOG v43). Anything multi-number that is in neither set makes a file
# "not known well enough to move", and it is then left where it is and reported.
_ABS_PAIRS = ("p", "CurvePoints")                                   # x y [x y ...]
_ABS_TRIPLES = ("xyz", "Head3D", "Tail3D", "Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D", "CurvePoints3D")
_ABS_BOX = ("BoundingBox",)                                         # x0 y0 x1 y1
_NOT_POSITIONS = {"BondOrdering", "BondCircularOrdering", "PrintMargins", "WindowPosition", "WindowSize",
                  "LineStarts", "ReactionStepReactants", "ReactionStepProducts", "ReactionStepArrows",
                  "ReactionStepObjectsAboveArrow", "ReactionStepObjectsBelowArrow", "ReactionStepAtomMap",
                  "PositioningOffset",          # moved when PositioningType="absolute" (see _translate_cdxml_text)
                  "CrossingBonds", "BasisObjects", "BracketedObjectIDs",
                  "ConnectionOrder", "ChemicalPropertyType", "SupersededBy", "AttachmentPoints",
                  "GenericNickname", "AltGroupID", "LabelAlignment", "MacPrintInfo", "color", "bgcolor"}
# Positions that are MOVED with the drawing but are not part of it: the centre and axis ends of the
# ellipse an arrow is constructed on. For a straight arrow ChemDraw puts them far from the shaft
# (measured 2026-12-08: 195 pt to the right of the last atom of a scheme, which made its "right
# margin" -181.9 pt on a page it fits).
_NOT_INK = ("Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D")
_NUM = r"-?\d+(?:\.\d+)?(?:[eE]-?\d+)?"
_MULTI_NUM_ATTR = re.compile(r'\s([A-Za-z0-9]+)="\s*(%s(?:\s+%s)+)\s*"' % (_NUM, _NUM))


def cdxml_unknown_position_attrs(xml):
    """Attribute names holding two or more numbers that this tool has not classified. [] = safe to move."""
    known = set(_ABS_PAIRS) | set(_ABS_TRIPLES) | set(_ABS_BOX) | _NOT_POSITIONS
    return sorted({m.group(1) for m in _MULTI_NUM_ATTR.finditer(xml)} - known)


def _translate_cdxml_text(xml, dx, dy):
    """Move every absolute position by (dx, dy): points, 3D points (z kept), boxes and curve points."""
    def f(v, d):
        return f"{float(v) + d:.4f}"
    def pairs(m):
        v = m.group(2).split()
        return m.group(1) + '="' + " ".join(f(x, dx if k % 2 == 0 else dy) for k, x in enumerate(v)) + '"'
    def triples(m):
        v = m.group(2).split()
        return m.group(1) + '="' + " ".join(x if k % 3 == 2 else f(x, dx if k % 3 == 0 else dy)
                                            for k, x in enumerate(v)) + '"'
    def box(m):
        v = m.group(2).split()
        return m.group(1) + '="' + " ".join(f(x, dx if k % 2 == 0 else dy) for k, x in enumerate(v)) + '"'
    body = r'="\s*((?:%s)(?:\s+(?:%s))*)\s*"' % (_NUM, _NUM)
    page0 = re.search(r"<page\b[^>]*>", xml)
    for names, fn in ((_ABS_PAIRS, pairs), (_ABS_TRIPLES, triples), (_ABS_BOX, box)):
        xml = re.sub(r"(\s(?:%s))%s" % ("|".join(names), body), fn, xml)
    # v43c. (1) The <page>'s own box is the PAGE, not something drawn on it: it stays. Moved with the
    # drawing (through v43b) it stopped starting at 0 0, sheet_page then did not believe it, and a
    # US Letter document (540 x 720 per sheet) was given A4's sheet -- three of the author's files got a
    # third COLUMN of paper when it was the bottom that was short (measured 2026-12-08).
    if page0:
        xml = re.sub(r"<page\b[^>]*>", lambda m: page0.group(0), xml, count=1)
    # (2) `PositioningOffset` of an object placed `PositioningType="absolute"` IS a position: ChemDraw
    # writes there the same point as the `p` of the label it belongs to (83 of 85 in the author's 86
    # files; 17 files have one). Left behind, the copy says its label is somewhere it is not.
    def anchored(m):
        tag = m.group(0)
        if 'PositioningType="absolute"' not in tag:
            return tag
        return re.sub(r'(\sPositioningOffset)="\s*(%s)\s+(%s)\s*"' % (_NUM, _NUM),
                      lambda k: f'{k.group(1)}="{f(k.group(2), dx)} {f(k.group(3), dy)}"', tag)
    xml = re.sub(r"<[A-Za-z]+\b[^>]*\sPositioningOffset=[^>]*>", anchored, xml)
    return xml


def _scale_cdxml_text(xml, k):
    """Uniform scale about the origin of every absolute position. ONLY for a CDXML this tool built
    from a SMILES (Indigo): such a file has no measured glyph boxes, so nothing in it has a size of
    its own that a scale would spoil. (A ChemDraw-saved file does; normalize_bond_length.py is the
    element-aware tool for those.)"""
    def f(v):
        return f"{float(v) * k:.4f}"
    def pairs(m):
        return m.group(1) + '="' + " ".join(f(x) for x in m.group(2).split()) + '"'
    def triples(m):
        v = m.group(2).split()
        return m.group(1) + '="' + " ".join(x if i % 3 == 2 else f(x) for i, x in enumerate(v)) + '"'
    body = r'="\s*((?:%s)(?:\s+(?:%s))*)\s*"' % (_NUM, _NUM)
    for names, fn in ((_ABS_PAIRS + _ABS_BOX, pairs), (_ABS_TRIPLES, triples)):
        xml = re.sub(r"(\s(?:%s))%s" % ("|".join(names), body), fn, xml)
    return xml


def drawn_bond_lengths(path):
    """[median drawn bond length, pt] per top-level fragment that has bonds -- MEASURED from the atom
    positions, never read from the header's BondLength (which is a default, not a measurement)."""
    import normalize_bond_length as nbl
    try:
        rows, _ = nbl.gate(path)
    except Exception:
        return []
    return [r[2] for r in rows]


def scale_own_cdxml(path):
    """Bring a CDXML built from a SMILES to the ACS bond length. -> (before, after) or None.

    🔴 Through v42 the `--smiles` route never did this. Indigo draws at 30.000 pt and ChemDraw's
    `set fixed length` is a setting for NEW bonds; Clean Up does not resize either. So every
    single-structure render went out at 30.0 pt bonds under a header saying 14.40, with the 0.6 pt
    line -- line/bond 0.0200 against ACS 0.0417, a structure 2.08x the size a journal expects
    (measured 2026-12-08 on S-adenosyl-L-methionine: 30.0 pt drawn, 14.40 declared). cdxml_scheme
    scales its fragments itself, which is why schemes were right and nobody looked here."""
    L = drawn_bond_lengths(path)
    if not L:
        return None
    before = sorted(L)[len(L) // 2]
    target = acs1996.FIXED_LENGTH_PT
    if abs(before - target) <= 0.05:
        return before, before
    s = open(path, encoding="utf-8", errors="replace").read()
    s = _scale_cdxml_text(s, target / before)
    s = re.sub(r'(<CDXML\b[^>]*?\bBondLength=")[^"]*(")', r"\g<1>%.2f\2" % target, s, count=1)
    open(path, "w", encoding="utf-8").write(s)
    after = drawn_bond_lengths(path)
    return before, (sorted(after)[len(after) // 2] if after else 0.0)


def scale_generator_cdxml(path):
    """`--cdxml-in` with a file that a GENERATOR wrote (Indigo, RDKit, a script) at its own bond
    length: brought to the ACS bond length like a `--smiles` drawing. -> (before, after), or None
    when the file is left as it is, or a str saying why a too-large drawing was NOT scaled.

    v44. Through v43 only `--smiles` was scaled, so the same 30 pt drawing went out at ACS size by
    one door and at 2.08x by the other (found 2026-12-08: 26 old files of this tool's own making).

    Never touched: a file ChemDraw wrote (the author's own document: its size is the author's
    decision, and its labels carry measured boxes a uniform scale would spoil), and a drawing that
    is not clearly oversized (median bond under 1.5x ACS)."""
    xml = open(path, encoding="utf-8", errors="replace").read()
    if _written_by_chemdraw(xml):
        return None
    L = drawn_bond_lengths(path)
    if not L:
        return None
    med = sorted(L)[len(L) // 2]
    if med < 1.5 * acs1996.FIXED_LENGTH_PT:
        return None
    if re.search(r"<t\b[^>]*\bBoundingBox=", xml):
        return (f"drawn at {med:.1f} pt bonds by a generator, NOT scaled: its labels carry measured boxes, "
                f"which a uniform scale would leave wrong (normalize_bond_length.py is the tool for such a file)")
    unknown = cdxml_unknown_position_attrs(xml)
    if unknown:
        return f"drawn at {med:.1f} pt bonds by a generator, NOT scaled: position-like attribute(s) not classified: {unknown}"
    return scale_own_cdxml(path)


def _hidden_fragment_spans(s):
    """[(start, end)] character spans of every <fragment> nested inside an <n>: the expansion ChemDraw keeps
    behind a condensed label or nickname (SCoA, Ad, OPP ...). ChemDraw draws the label, never these atoms:
    its own fragment box leaves them out, and so does its PNG (measured 2026-12-12 on a Claisen step with
    SCoA: the expansion sat at x = 30.8 pt, the drawing started at 173.9)."""
    spans, stack, start = [], [], None
    for m in re.finditer(r"<(/?)([A-Za-z][\w.-]*)\b[^<>]*?(/?)>", s):
        closing, tag, selfclosing = m.group(1) == "/", m.group(2), m.group(3) == "/"
        if closing:
            while stack:
                if stack.pop() == tag:
                    break
            if start is not None and tag == "fragment" and len(stack) == start[1]:
                spans.append((start[0], m.end()))
                start = None
            continue
        if start is None and tag == "fragment" and "n" in stack:
            if selfclosing:
                spans.append((m.start(), m.end()))
                continue
            start = (m.start(), len(stack))
        if not selfclosing:
            stack.append(tag)
    return spans


def cdxml_extent(path):
    """(x0, y0, x1, y1) of everything DRAWN: atom and text positions, and the box of every object that
    declares one (labels, captions, arrows, graphics, curves). The document's and the page's own
    boxes are not drawing and are left out. None for a file with no position in it.

    v45b, two kinds of position that are not ink are left out too: the atoms and labels of a condensed
    label's hidden expansion (see _hidden_fragment_spans; it put a Claisen step's left margin at 30.8 pt
    where ChemDraw's own boxes start at 173.9), and an object ChemDraw keeps only for older readers,
    marked SupersededBy= an object that IS in the file (every one seen is a curved-arrow <graphic
    GraphicType="Arc"> whose BoundingBox holds the arrow head and the arc's CENTRE: 6.3 pt of height
    that no ink fills, in 2 of 52 ChemDraw-saved files).

    Through v42 only p="x y" was read, i.e. atom CENTRES and text anchors: a caption reached
    x = -15.5 pt on a page whose "smallest position" was fine, and the edge warning said nothing.

    A text with NO box (Indigo writes atom labels that way) is given one from its characters, on
    the generous side: the label may run to either side of its atom. Measured 2026-12-08 on five
    renders placed by atom centres alone: ChemDraw's own boxes then started 25.1-25.6 pt from the
    top, 3.2-3.7 pt inside the margin."""
    xs, ys = [], []
    s = open(path, encoding="utf-8", errors="replace").read()
    hidden = _hidden_fragment_spans(s)
    ids = set(re.findall(r'<[A-Za-z]+\b[^<>]*?\sid="([^"]+)"', s))
    for tm in re.finditer(r"<([A-Za-z]+)\b([^<>]*)>", s):
        tag, attrs = tm.group(1), " " + tm.group(2)
        if tag in ("CDXML", "page"):
            continue
        if any(a <= tm.start() < b for a, b in hidden):
            continue
        sup = re.search(r'\sSupersededBy="([^"]+)"', attrs)
        if sup and sup.group(1) in ids:
            continue
        has_box = False
        for m in re.finditer(r'\s(%s)="\s*([^"]*?)\s*"' % "|".join(_ABS_PAIRS + _ABS_TRIPLES + _ABS_BOX), attrs):
            try:
                v = [float(x) for x in m.group(2).split()]
            except ValueError:
                continue
            has_box = has_box or m.group(1) in _ABS_BOX
            if m.group(1) in _NOT_INK:
                continue
            step = 3 if m.group(1) in _ABS_TRIPLES else 2
            xs += v[0::step]; ys += v[1::step]
        if tag == "t" and not has_box and not attrs.rstrip().endswith("/"):
            pm = re.search(r'\sp="\s*(%s)\s+(%s)\s*"' % (_NUM, _NUM), attrs)
            end = s.find("</t>", tm.end())
            if pm and end > 0:
                inner = s[tm.end():end]
                # the characters of the runs only: Indigo breaks the line between two <s> runs
                chars = len("".join(re.findall(r"<s\b[^>]*>([^<]*)</s>", inner)).strip())
                sizes = [float(z) for z in re.findall(r'\bsize="(%s)"' % _NUM, inner)]
                size = max(sizes) if sizes else acs1996.FONT_SIZE_PT
                x, y = float(pm.group(1)), float(pm.group(2))
                half = max(chars, 1) * size * 0.62
                xs += [x - half, x + half]; ys += [y - size * 1.05, y + size * 0.45]
    return (min(xs), min(ys), max(xs), max(ys)) if xs and ys else None


def cdxml_min_xy(path):
    """Smallest x and smallest y of everything drawn (see cdxml_extent), or None."""
    e = cdxml_extent(path)
    return (e[0], e[1]) if e else None


def cdxml_is_poster(path):
    """True for a page ChemDraw opens as poster space: the LOWER-CASE value only (see sheet_size). v45b:
    through v45 this matched the capital-P spelling, which ChemDraw ignores (re-measured 2026-12-12:
    `DrawingSpace="Poster" Width="900" Height="600"` saved back as "0 0 523 770" with no DrawingSpace,
    exactly as the same page without the attribute; the lower-case one as "0 0 900 600")."""
    m = re.search(r"<page\b[^>]*>", open(path, encoding="utf-8", errors="replace").read())
    return bool(m and re.search(r'\bDrawingSpace="poster"', m.group(0)))


def corner_warning(path):
    """-> a warning for a CDXML whose drawing starts closer than PLACE_MARGIN_PT to its origin, else None.

    v40 gave it to non-poster documents only (there ChemDraw cuts the PDF). v42: every document --
    the author's rule of 2026-12-08, AGENT-CONDUCT discipline 13: never draw at the edge. A
    poster-space figure at the page edge is not cut, but ChemDraw re-places its labels there."""
    lo = cdxml_min_xy(path)
    if lo is None or min(lo) >= PLACE_MARGIN_PT - 0.5:
        return None
    if cdxml_is_poster(path):
        return (f"WARNING: drawn at the edge -- the drawing starts {lo[0]:.1f} pt (x) / {lo[1]:.1f} pt (y) from the "
                f"page corner; keep at least {PLACE_MARGIN_PT} pt (author rule 2026-12-08, AGENT-CONDUCT "
                f"discipline 13: never draw at the edge). At the edge ChemDraw re-places labels: the '-' of "
                f"three carboxylates went on top of their O at x = 4.9 pt (measured 2026-12-04). Lay the figure "
                f"out narrower or give it a landscape page (--landscape) so that the margin fits. Only the "
                f"left and top are measured here; look at the right and bottom yourself.")
    return (f"WARNING: the drawing starts {lo[0]:.1f} pt (x) / {lo[1]:.1f} pt (y) from the CDXML origin, and "
            f"the document is not DrawingSpace=\"poster\". ChemDraw draws such a document's origin at the "
            f"corner of the PDF's clip rectangle, and within about {PLACE_MARGIN_PT:.0f} pt of it it has cut "
            f"labels in the PDF, stacked 'H2N' as 'H2' over 'N', and dropped part of a label from the PNG "
            f"(measured 2026-12-08). Move every coordinate by one (dx, dy) so the smallest is "
            f">= {PLACE_MARGIN_PT} pt, and compare the PNG with the SVG or PDF.")


def place_cdxml(path, margin=None, only_if_short=False):
    """Move the whole drawing by one (dx, dy) so nothing in it is closer than `margin` to the page
    corner. -> (dx, dy), or None when the file holds a position attribute this tool does not know
    (then nothing is moved: moving some objects and not others would be worse than the edge).

    only_if_short=False (a drawing this tool laid out): the smallest x and y become exactly `margin`.
    only_if_short=True  (anyone else's CDXML, v43): each axis is moved only if it is short of `margin`
    and only by the shortfall, so a figure the author placed with room to spare is not touched.
    Either way it is the TEMP COPY sent to ChemDraw that is moved, never the file it came from.

    Through v42 an author's CDXML was never moved, only warned about. Author, 2026-12-08, looking at
    such a document open in ChemDraw with its top and left cut off: the habit is still there. A
    warning the tool then renders past is the habit."""
    margin = PLACE_MARGIN_PT if margin is None else margin
    s = open(path, encoding="utf-8", errors="replace").read()
    if cdxml_unknown_position_attrs(s):
        return None
    lo = cdxml_min_xy(path)
    if lo is None:
        return 0.0, 0.0
    dx, dy = margin - lo[0], margin - lo[1]
    if only_if_short:
        dx, dy = max(0.0, dx), max(0.0, dy)
    if abs(dx) < 1e-6 and abs(dy) < 1e-6:
        return 0.0, 0.0
    open(path, "w", encoding="utf-8").write(_translate_cdxml_text(s, dx, dy))
    return dx, dy


# ChemDraw 22's PDF page for a document that is not poster space: A4 portrait (measured 2026-10-16)
A4_W_PT, A4_H_PT = 595.0, 842.0


def wrapped_labels(path_or_xml):
    """How many texts ChemDraw holds on MORE THAN ONE LINE (`LineStarts` with two or more entries).
    v43b: the direct sign that ChemDraw re-placed a label -- "COOH" written as CO over OH, "OH" as O
    over H. A count that is higher in the CDXML ChemDraw saved than in the one it was sent means a
    label was broken by where the drawing sits on the page (measured 2026-12-08: a label straddling
    x = 523 pt of a one-sheet document is broken; 4 pt to either side it is not)."""
    xml = path_or_xml
    if "<" not in xml[:200]:
        xml = open(path_or_xml, encoding="utf-8", errors="replace").read()
    # v45b: a text inside a condensed label's hidden expansion is never drawn. Once the extent stopped counting
    # those atoms, the expansion of an SCoA could lie across the page's corner while the drawing sat 40 pt
    # clear of it, and ChemDraw broke one of its (invisible) texts: "BROKE 1 LABEL" for a figure with none.
    hidden = _hidden_fragment_spans(xml)
    return sum(1 for m in re.finditer(r'<t\b[^>]*\bLineStarts="\d+ \d+[^"]*"', xml)
               if not any(a <= m.start() < b for a, b in hidden))


PRINT_W_PT, PRINT_H_PT = 523.0, 770.0


def _written_by_chemdraw(xml):
    return bool(re.search(r'<CDXML\b[^>]*\bCreationProgram="ChemDraw', xml))


def sheet_size(xml, landscape=False):
    """ONE sheet of the document in CDXML points -> (w, h, full_paper).

    🔴 The sheet is the PAPER MINUS THE DOCUMENT'S PRINT MARGINS, and CDXML (0, 0) is the corner of that
    area. Measured 2026-12-08 on ChemDraw 22.0.0.22 (v43b), reading the page box ChemDraw saves:
      * margins 36 pt (ChemDraw's default, and what an Indigo file gets): "0 0 523 770" for one A4 sheet
        (595 - 72, 842 - 72), "0 0 1046 770" for two, "0 0 770 523" for the landscape record; the author's
        own files, drawn on US Letter, say 540 x 720 per sheet;
      * `PrintMargins="0 0 0 0"` (cdxml_scheme writes this): "0 0 1190 842" for two sheets, "0 0 842 595"
        landscape -- the whole paper.
      * `DrawingSpace="poster"` -- LOWER CASE, which is how ChemDraw itself writes it (5 of the author's
        86 files) -- with `Width` and `Height`: the page IS Width x Height, whatever the page counts and
        the print margins say (v43c probe: 900 x 600 declared -> "0 0 900 600" saved, with 1 x 1 or 2 x 1
        counts, with margins 36 or 0, with or without a page box in the file; glycine's OH broken at 904
        pt only, not at 526).
      * `DrawingSpace="Poster"` with a capital P is NOT that value and ChemDraw ignores it: the same file
        was opened 523 wide and saved back without the attribute. cdxml_scheme has written the capital
        form since v40, so its figures have always been ordinary paged documents with zero margins; what
        v40-v43b recorded as "a poster page does nothing" was this spelling (corrected 2026-12-08).
    A label lying ACROSS the right boundary is broken over two lines, and only there. Probe: glycine's OH,
    its right edge moved in 4 pt steps -- one portrait sheet: broken at 526 and 530 pt, not at 522 or 534
    (48 positions, 470..658); two sheets: none broken from 470 to 894 (the boundary at 523 is gone); one
    landscape sheet: broken at 774 only (54 positions).
    Through the first v43 every page was taken to be 595 wide, so a right margin on a default-margin
    document was overstated by 72 pt -- found by LOOKING at a pilot copy, where a COOH came out as CO
    over OH while every measured margin was above the rule."""
    m = re.search(r'<CDXML\b[^>]*?\bPrintMargins="(%s) (%s) (%s) (%s)"' % ((_NUM,) * 4), xml, re.S)
    mg = [float(v) for v in m.groups()] if m else [36.0] * 4
    w, h = A4_W_PT - (mg[1] + mg[3]), A4_H_PT - (mg[0] + mg[2])
    if landscape:
        w, h = A4_H_PT - (mg[1] + mg[3]), A4_W_PT - (mg[0] + mg[2])
    return w, h, not any(mg)


def poster_page(xml):
    """(Width, Height) of a page ChemDraw will open as a poster page, else None. See sheet_size: only the
    lower-case value counts."""
    pm = re.search(r"<page\b[^>]*>", xml)
    pg = pm.group(0) if pm else ""
    if not re.search(r'\bDrawingSpace="poster"', pg):
        return None
    w = re.search(r'\bWidth="(%s)"' % _NUM, pg)
    h = re.search(r'\bHeight="(%s)"' % _NUM, pg)
    if not (w and h and float(w.group(1)) > 50 and float(h.group(1)) > 50):
        return None
    return float(w.group(1)), float(h.group(1))


def _set_poster_page(path, w, h):
    s = open(path, encoding="utf-8", errors="replace").read()
    pm = re.search(r"<page\b[^>]*>", s)
    tag = pm.group(0)
    for name, val in (("Width", w), ("Height", h)):
        tag = re.sub(r'\b%s="[^"]*"' % name, f'{name}="{val:g}"', tag, count=1)
    if re.search(r'\bBoundingBox="[^"]*"', tag):
        tag = re.sub(r'\bBoundingBox="[^"]*"', f'BoundingBox="0 0 {w:g} {h:g}"', tag, count=1)
    open(path, "w", encoding="utf-8").write(s[:pm.start()] + tag + s[pm.end():])


def sheet_page(xml):
    """-> (width, height, description, landscape) of the document's whole page, in CDXML points.
    The page box ChemDraw wrote is believed when there is one: it is ChemDraw's own statement, and the
    only place a landscape page set in Page Setup shows (the orientation lives in MacPrintInfo). A box
    in a file ChemDraw did not write is a generator's content box and is believed only when it is a
    whole number of known sheets. Without a believable box: sheet_size x the page counts."""
    pm = re.search(r"<page\b[^>]*>", xml)
    pg = pm.group(0) if pm else ""
    post = poster_page(xml)
    if post:
        return post[0], post[1], f"poster page {post[0]:.0f} x {post[1]:.0f} pt", False
    wp, hp = page_counts(xml) or (1, 1)
    ours = f'MacPrintInfo="{_LANDSCAPE_MPI}"' in xml
    sw, sh, full = sheet_size(xml, ours)
    w, h, land = sw * wp, sh * hp, ours
    what = "paper" if full else "printable area"
    kind = f"A4 {'landscape ' if land else ''}{what}" + (f" x {wp} x {hp} pages" if (wp, hp) != (1, 1) else "")
    pb = re.search(r'\bBoundingBox="(%s) (%s) (%s) (%s)"' % ((_NUM,) * 4), pg)
    if pb and abs(float(pb.group(1))) < 0.5 and abs(float(pb.group(2))) < 0.5:
        bw, bh = float(pb.group(3)), float(pb.group(4))
        known = None
        for kw, kh, name, is_land in ((A4_W_PT, A4_H_PT, "A4", False), (A4_H_PT, A4_W_PT, "A4 landscape", True),
                                      (PRINT_W_PT, PRINT_H_PT, "A4 printable area", False),
                                      (PRINT_H_PT, PRINT_W_PT, "A4 landscape printable area", True)):
            nx, ny = round(bw / kw), round(bh / kh)
            if nx >= 1 and ny >= 1 and abs(bw - nx * kw) < 2.0 and abs(bh - ny * kh) < 2.0:
                known = (name + (f" x {nx} x {ny} pages" if (nx, ny) != (1, 1) else ""), is_land)
                break
        box_land = (bw / wp) > (bh / hp)
        stale = ours and not box_land          # the landscape record was written after this box was saved
        declared = bool(re.search(r'\bWidth="', pg))      # a page size written INTO the file: ChemDraw 22
        #                                                    on this Mac opened 21 such files on a full sheet
        if bw > 50 and bh > 50 and not stale and (known or (_written_by_chemdraw(xml) and not declared)):
            w, h = bw, bh
            kind, land = known if known else (f"ChemDraw's page box {bw:.0f} x {bh:.0f} pt", box_land)
    return w, h, kind, land


def edge_report(path):
    """-> (text, short). The four margins of what is drawn, measured in a CDXML -- meant for the one
    ChemDraw saved back, whose boxes are ChemDraw's own measurement of every label and caption.
    Left/top against the page corner; right/bottom against the page when its size is known (a
    poster-space page declares it; any other document is A4 x its page counts).
    `short` lists the sides under PLACE_MARGIN_PT (AGENT-CONDUCT discipline 13: measure and report)."""
    e = cdxml_extent(path)
    if e is None:
        return None, []
    s = open(path, encoding="utf-8", errors="replace").read()
    # v45b: the page is the one ChemDraw opens (sheet_page), also for the capital-P DrawingSpace="Poster".
    # Through v45 this report alone took that spelling as a Width x Height poster page, while sheet_page,
    # poster_page and ChemDraw itself open it on the paper sheet (re-measured 2026-12-12: 900 x 600 declared,
    # "0 0 523 770" saved): a drawing reaching x = 554.8 was "145.2 pt from the right" when it was 31.8 pt
    # PAST the right edge of the page ChemDraw uses.
    w, h, kind, _ = sheet_page(s)
    left, top = e[0], e[1]
    sides = dict(left=left, top=top, right=w - e[2], bottom=h - e[3])
    short = [k for k, v in sides.items() if v < PLACE_MARGIN_PT - 0.05]
    where = "the CDXML ChemDraw saved" if _written_by_chemdraw(s) else "a CDXML ChemDraw did not write"
    text = (f"edge check (in {where}): " + ", ".join(f"{k} {v:.1f} pt" for k, v in sides.items())
            + f" -- smallest {min(sides.values()):.1f} pt against {kind}; the rule is >= {PLACE_MARGIN_PT} pt")
    return text, short


def page_counts(xml):
    """-> (WidthPages, HeightPages) of the first <page>, 1 where it is not written; None without a <page>."""
    pm = re.search(r"<page\b[^>]*>", xml)
    if not pm:
        return None
    def n(name):
        m = re.search(r'\b%s="(\d+)"' % name, pm.group(0))
        return int(m.group(1)) if m else 1
    return n("WidthPages"), n("HeightPages")


def _set_page_counts(path, wp, hp):
    s = open(path, encoding="utf-8", errors="replace").read()
    pm = re.search(r"<page\b[^>]*>", s)
    tag = pm.group(0)
    for name, val in (("WidthPages", wp), ("HeightPages", hp)):
        if re.search(r'\b%s="\d+"' % name, tag):
            tag = re.sub(r'\b%s="\d+"' % name, f'{name}="{val}"', tag, count=1)
        else:
            tag = tag.replace("<page", f'<page {name}="{val}"', 1)
    open(path, "w", encoding="utf-8").write(s[:pm.start()] + tag + s[pm.end():])


def fit_pages(path, landscape=False, keep_existing=True):
    """Give the document enough page for what is drawn PLUS the margin on the right and at the bottom.
    -> dict(wp, hp, was, changed, right, bottom, sheet) or None (nothing drawn / no <page>).

    v43 -- author, 2026-12-08: "the habit of drawing at the edge is still there". Left and top are
    handled by moving the drawing; right and bottom cannot be, so the page is made larger instead.
    It is not cosmetic: ChemDraw BREAKS a label that lies across the page's right boundary (see
    sheet_size for the two page models and the probe). Only the page COUNT is written -- the sheet stays
    the sheet, so a PDF of a 2-sheet document has two pages and the PDF gate refuses it; PNG and SVG are
    cropped to the drawing. The sheet is the one the document has (sheet_page / its counts)."""
    e = cdxml_extent(path)
    s = open(path, encoding="utf-8", errors="replace").read()
    was = page_counts(s)
    if e is None or was is None:
        return None
    cw, ch, _, land = sheet_page(s)
    sw, sh = cw / was[0], ch / was[1]
    if landscape and not land and sw < sh:
        sw, sh = sh, sw
    wp = max(1, int(math.ceil((e[2] + PLACE_MARGIN_PT) / sw - 1e-9)))
    hp = max(1, int(math.ceil((e[3] + PLACE_MARGIN_PT) / sh - 1e-9)))
    if keep_existing:
        wp, hp = max(wp, was[0]), max(hp, was[1])
    out = dict(wp=wp, hp=hp, was=was, changed=(wp, hp) != was, right=sw * wp - e[2], bottom=sh * hp - e[3],
               sheet=(sw, sh))
    if out["changed"]:
        _set_page_counts(path, wp, hp)
    return out


def choose_page(path, landscape=False, auto=True):
    """Decide the page for a document about to be sent to ChemDraw. -> (landscape, pages, note).
    A page that already holds the drawing with the margin is left exactly as it is (an author's
    2 x 2-sheet canvas: 37 of the author's 86 files are multi-sheet). A one-sheet document that needs
    more than its portrait sheet and fits the landscape one gets the landscape sheet (one PDF page);
    anything larger gets more sheets (see fit_pages). The page counts of a file this tool's own
    generators wrote are not a statement by anybody and are decided afresh."""
    e = cdxml_extent(path)
    if not auto or e is None:
        return landscape, None, None
    xml0 = open(path, encoding="utf-8", errors="replace").read()
    if page_counts(xml0) is None:
        return landscape, None, None
    if not _written_by_chemdraw(xml0) and page_counts(xml0) != (1, 1):
        _set_page_counts(path, 1, 1)
        xml0 = open(path, encoding="utf-8", errors="replace").read()
    note = None
    cw, ch, _, cland = sheet_page(xml0)
    need_w, need_h = e[2] + PLACE_MARGIN_PT, e[3] + PLACE_MARGIN_PT
    if need_w <= cw and need_h <= ch:
        return (landscape or cland), None, None
    # v43c: only for a generator's file. force_landscape REPLACES the print record, and an author's
    # document has its own (US Letter in the author's files); such a document gets more of its own
    # sheets instead. Measured 2026-12-08: an author's 540 x 720 page given the A4 landscape record came
    # back with its left margin 99.2 -> 20.6 pt and 10 overlaps it did not have.
    if not landscape and not cland and page_counts(xml0) == (1, 1) and not _written_by_chemdraw(xml0):
        pw, ph, _ = sheet_size(xml0, False)
        lw, lh, _ = sheet_size(xml0, True)
        if need_w <= lw and need_h <= lh:
            force_landscape(path)
            landscape = True
            note = (f"page: A4 LANDSCAPE chosen automatically -- the drawing reaches x = {e[2]:.1f}, y = {e[3]:.1f} "
                    f"pt and this document's portrait sheet is {pw:.0f} x {ph:.0f} pt, which leaves "
                    f"{pw - e[2]:.1f} pt on the right and {ph - e[3]:.1f} pt at the bottom; the rule is >= "
                    f"{PLACE_MARGIN_PT} pt (--no-auto-page keeps the page as it comes)")
            return landscape, None, note
    if poster_page(xml0):
        # a poster page has no sheets to add: the page itself is made larger (whole points, never smaller)
        nw, nh = max(cw, float(math.ceil(need_w))), max(ch, float(math.ceil(need_h)))
        _set_poster_page(path, nw, nh)
        was = page_counts(xml0)
        pages = dict(wp=was[0], hp=was[1], was=was, changed=True, right=nw - e[2], bottom=nh - e[3],
                     sheet=(nw, nh), poster=True)
        return landscape, pages, (f"page: the poster page was {cw:.0f} x {ch:.0f} pt and is now {nw:.0f} x {nh:.0f} pt, "
                                  f"so that {nw - e[2]:.1f} pt is left on the right and {nh - e[3]:.1f} pt at the bottom")
    landscape = landscape or cland
    pages = fit_pages(path, landscape=landscape)
    if pages and pages["changed"]:
        note = (f"page: widened to {pages['wp']} x {pages['hp']} sheet(s) of {pages['sheet'][0]:.0f} x "
                f"{pages['sheet'][1]:.0f} pt (was {pages['was'][0]} x {pages['was'][1]}) so that "
                f"{pages['right']:.1f} pt is left on the right and {pages['bottom']:.1f} pt at the bottom. "
                "A PDF of this document has more than one page and the PDF gate refuses it; PNG and SVG "
                "are cropped to the drawing.")
    return landscape, pages, note


def duplicate_id_report(path):
    """-> (text, n). Object ids used more than once in a CDXML (post-v47). Two objects with one id make a
    document that ChemDraw opens but that a later tool cannot address (a bond's B/E, a step's reactant list,
    an arrow's head object may point at the wrong one). Reported by a parallel window on 2026-12-13: a builder
    that placed panels in blocks 100000 apart, on top of mechanism_cascade's own panel blocks 100000 apart,
    delivered pages with 15 and 44 repeated ids. Counted on the text: every id="N" attribute; n = how many ids
    occur more than once. Warning only."""
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            s = fh.read()
    except OSError:
        return None, 0
    seen = {}
    for m in re.finditer(r'\sid="(\d+)"', s):
        seen[m.group(1)] = seen.get(m.group(1), 0) + 1
    dup = sorted((int(k) for k, v in seen.items() if v > 1))
    if not dup:
        return f"object ids: {len(seen)} distinct, none used twice", 0
    show = ", ".join(str(i) for i in dup[:6]) + (", ..." if len(dup) > 6 else "")
    return (f"OBJECT IDS USED MORE THAN ONCE: {len(dup)} id(s) of {len(seen)} ({show}) -- a tool that follows "
            f"one of them may reach the wrong object; renumber the document before delivering it"), len(dup)


def overlap_report(path):
    """-> (text, n). Things drawn on top of each other, counted in a CDXML -- meant for the one ChemDraw
    saved back, where every label and caption carries the box ChemDraw measured for it.
      text/text       two labels or captions whose boxes overlap
      text/bond       a label or caption with a bond running through it (not a bond of its own atom)
      arrow           a STRAIGHT arrow's shaft through a text, or within 2 pt of an atom
      structure/structure   an atom of one structure within 3 pt of an atom of another
    Author, 2026-12-08: "text covering things" is one of the three ways these figures fall short of a
    submission figure. Through v42 nothing measured it; a figure was looked at, or it was not."""
    import xml.etree.ElementTree as ET
    try:
        root = ET.parse(path).getroot()
    except Exception:
        return None, 0
    def box(el, shrink=0.0):
        b = el.get("BoundingBox")
        if not b:
            return None
        v = [float(x) for x in b.split()]
        x0, y0, x1, y1 = min(v[0], v[2]), min(v[1], v[3]), max(v[0], v[2]), max(v[1], v[3])
        if x1 - x0 <= 2 * shrink or y1 - y0 <= 2 * shrink:
            return None
        return (x0 + shrink, y0 + shrink, x1 - shrink, y1 - shrink)
    def hit(a, b):
        return a and b and min(a[2], b[2]) - max(a[0], b[0]) > 0 and min(a[3], b[3]) - max(a[1], b[1]) > 0
    def seg_in_box(p, q, b, lo=0.12, hi=0.88, n=24):
        # the middle of the segment only: a bond legitimately ends AT a label
        for i in range(n + 1):
            t = lo + (hi - lo) * i / n
            x, y = p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t
            if b[0] < x < b[2] and b[1] < y < b[3]:
                return True
        return False
    structs, texts, arrows = [], [], []          # texts: (box, owner atom id or None)
    unboxed = [0]                                 # v45b: labels with no BoundingBox -- NOT measured, and said so
    def walk(el, in_node):
        for ch in el:
            if ch.tag == "fragment" and not in_node:
                pos = {n.get("id"): tuple(float(v) for v in n.get("p").split()[:2])
                       for n in ch.findall("n") if n.get("p")}
                bonds = [(b.get("B"), b.get("E")) for b in ch.findall("b") if b.get("B") in pos and b.get("E") in pos]
                xs, ys = [v[0] for v in pos.values()], [v[1] for v in pos.values()]
                for n in ch.findall("n"):
                    for t in n.findall("t"):
                        bb = box(t, 0.8)
                        if bb:
                            texts.append((bb, n.get("id")))
                            xs += [bb[0], bb[2]]; ys += [bb[1], bb[3]]
                        elif not t.get("BoundingBox"):
                            unboxed[0] += 1
                if xs:
                    structs.append(dict(pos=pos, bonds=bonds, box=(min(xs), min(ys), max(xs), max(ys))))
                continue
            if ch.tag == "t" and not in_node:
                bb = box(ch, 0.8)
                if bb:
                    texts.append((bb, None))
                elif not ch.get("BoundingBox"):
                    unboxed[0] += 1
            # straight arrows only: a curved one is an electron-pushing arrow and BELONGS on a structure
            if (ch.tag == "arrow" and ch.get("Head3D") and ch.get("Tail3D")
                    and abs(float(ch.get("AngularSize") or 0)) < 1e-6):
                h, t = [float(v) for v in ch.get("Head3D").split()], [float(v) for v in ch.get("Tail3D").split()]
                arrows.append(((t[0], t[1]), (h[0], h[1])))
            walk(ch, in_node or ch.tag == "n")
    walk(root, False)
    # v45b: two texts count when their boxes overlap by more than 0.5 pt in both directions (each box 0.25 pt in,
    # i.e. the 0.8 pt shrink given back by 0.55). Through v45 it took more than 1.6 pt. ChemDraw's label box
    # carries NO air: it is the union of the glyph outlines to within 0.06 pt (measured 2026-12-12 against
    # Arial's own outlines, 136 one-run labels in 36 ChemDraw-saved files: O, N, S, P, OH, NH, Br, SCoA ...),
    # so two labels on one line whose boxes overlap by 1.5 pt have strokes 1.5 pt into each other, and passed.
    # 0.5 pt still lets two round letters meet corner to corner without their ink touching.
    def give_back(b):
        return (b[0] - 0.55, b[1] - 0.55, b[2] + 0.55, b[3] + 0.55)
    tt = sum(1 for i in range(len(texts)) for j in range(i + 1, len(texts))
             if hit(give_back(texts[i][0]), give_back(texts[j][0])))
    # v1.1.1: a bond that is NOT the label's own is looked at along its WHOLE length (only the 1 pt round each
    # of its own end atoms is left out) and against the label's box as ChemDraw measured it, not shrunk. Before,
    # the bond's end eighths were skipped and the box taken 0.8 pt in -- both meant for a bond that ends AT its
    # own label, which is skipped above anyway -- and a ring CH2 bond grazing the H of an "NH" 0.13 of the way
    # along (centre line 0.11 pt into the box, ~0.4 pt of ink on the glyph) read "0 text/bond". The box is the
    # glyph outline to within 0.06 pt (see give_back below), so a centre line inside it is ink on ink.
    def seg_in_box_full(p, q, b, skip=1.0, n=96):
        L = math.hypot(q[0] - p[0], q[1] - p[1]) or 1.0
        for i in range(n + 1):
            t = i / n
            if t * L < skip or (1.0 - t) * L < skip:
                continue
            x, y = p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t
            if b[0] < x < b[2] and b[1] < y < b[3]:
                return True
        return False
    tb = 0
    for bb, owner in texts:
        full = (bb[0] - 0.8, bb[1] - 0.8, bb[2] + 0.8, bb[3] + 0.8)     # the box as ChemDraw saved it
        for st in structs:
            for a, b in st["bonds"]:
                if owner is not None and owner in (a, b):
                    continue
                if seg_in_box_full(st["pos"][a], st["pos"][b], full):
                    tb += 1
    ar = 0
    for p_, q_ in arrows:
        ar += sum(1 for bb, _ in texts if seg_in_box(p_, q_, bb, 0.0, 1.0))
        # ...or over the INK of a structure: within 2 pt of an atom (boxes of two structures may
        # overlap with nothing touching, and a box says nothing about where the bonds are)
        L2 = (q_[0] - p_[0]) ** 2 + (q_[1] - p_[1]) ** 2 or 1.0
        for st in structs:
            near = False
            for a_ in st["pos"].values():
                t_ = max(0.0, min(1.0, ((a_[0] - p_[0]) * (q_[0] - p_[0]) + (a_[1] - p_[1]) * (q_[1] - p_[1])) / L2))
                if (a_[0] - p_[0] - t_ * (q_[0] - p_[0])) ** 2 + (a_[1] - p_[1] - t_ * (q_[1] - p_[1])) ** 2 < 4.0:
                    near = True
                    break
            ar += near
    # two structures: an atom of one within 3 pt of an atom of the other (not their boxes). v45b: the boxes
    # are only a shortcut, so both are grown by those 3 pt first -- through v45 the boxes had to OVERLAP, and
    # two structures end to end or on one line (atoms 1.5 pt apart, boxes 1.5 pt apart; a straight vertical
    # chain's box has no width at all) were never examined.
    def grown(b):
        return (b[0] - 3.0, b[1] - 3.0, b[2] + 3.0, b[3] + 3.0)
    def touch(u, w):
        if not hit(grown(u["box"]), grown(w["box"])):
            return False
        return any((a_[0] - b_[0]) ** 2 + (a_[1] - b_[1]) ** 2 < 9.0 for a_ in u["pos"].values() for b_ in w["pos"].values())
    ss = sum(1 for i in range(len(structs)) for j in range(i + 1, len(structs)) if touch(structs[i], structs[j]))
    n = tt + tb + ar + ss
    # v45b: say whose file this is and what was NOT measured. Through v45 a generator's file (its labels carry
    # no box) read "in the CDXML ChemDraw saved ... 0 text/text, 0 text/bond": only "0 text(s)" told that no
    # label had been looked at.
    where = ("the CDXML ChemDraw saved" if _written_by_chemdraw(open(path, encoding="utf-8", errors="replace").read())
             else "a CDXML ChemDraw did not write")
    blind = f"; {unboxed[0]} label(s) without a box NOT measured" if unboxed[0] else ""
    return (f"overlap check (in {where}, {len(structs)} structure(s), {len(texts)} text(s), "
            f"{len(arrows)} arrow(s){blind}): {tt} text/text, {tb} text/bond, {ar} arrow, {ss} structure/structure"), n


def near_report(path, gap=2.0):
    """-> (text, n). What overlap_report does not count and a reader still sees as touching (v47), counted in
    a CDXML -- like overlap_report meant for the one ChemDraw saved back, whose labels carry their boxes.
      near      two labels or captions whose boxes are less than `gap` pt apart, or overlap by less than the
                0.5 pt overlap_report asks of a text/text overlap; and a bare atom less than `gap` pt from the
                label of an atom it is not bonded to, or from another atom of its structure it is not bonded to
      symbol    a charge, radical or lone-pair symbol (<graphic GraphicType="Symbol">) on the label of an atom
                that is not its own, on another symbol, or with a bond of another atom running through it
      frame     the line of a frame (<graphic GraphicType="Rectangle">, a bracket or a pair of brackets) through
                a label or caption, or less than `gap` pt from an atom
    A reason to LOOK, not an overlap: n is not part of overlap_report's count. Measured 2026-12-12 on hand-drawn
    schemes: two substituent labels 1.59 pt apart, and a label whose box was 0.38 pt into its neighbour's,
    each read "0 text/text"; charge symbols and frames were not looked at by any check."""
    import xml.etree.ElementTree as ET
    try:
        root = ET.parse(path).getroot()
    except Exception:
        return None, 0

    def box(el):
        b = el.get("BoundingBox")
        if not b:
            return None
        v = [float(x) for x in b.split()]
        return (min(v[0], v[2]), min(v[1], v[3]), max(v[0], v[2]), max(v[1], v[3]))

    def apart(a, b):                  # distance between two boxes (0 when they touch or overlap)
        return math.hypot(max(0.0, a[0] - b[2], b[0] - a[2]), max(0.0, a[1] - b[3], b[1] - a[3]))

    def into(a, b):                   # how far two boxes are into each other (the smaller of the two directions)
        return min(min(a[2], b[2]) - max(a[0], b[0]), min(a[3], b[3]) - max(a[1], b[1]))

    def pt_box(p, b):
        return math.hypot(max(0.0, b[0] - p[0], p[0] - b[2]), max(0.0, b[1] - p[1], p[1] - b[3]))

    def pt_seg(p, a, b):
        L2 = (b[0] - a[0]) ** 2 + (b[1] - a[1]) ** 2 or 1.0
        t = max(0.0, min(1.0, ((p[0] - a[0]) * (b[0] - a[0]) + (p[1] - a[1]) * (b[1] - a[1])) / L2))
        return math.hypot(p[0] - a[0] - t * (b[0] - a[0]), p[1] - a[1] - t * (b[1] - a[1]))

    def seg_box(a, b, bx, n=48):      # does the segment pass through the box?
        return any(bx[0] < a[0] + (b[0] - a[0]) * i / n < bx[2] and bx[1] < a[1] + (b[1] - a[1]) * i / n < bx[3]
                   for i in range(n + 1))
    texts, atoms, bonds, symbols, frames = [], {}, [], [], []     # texts: (box, owner atom id or None)
    labelled, struct_of = set(), {}

    def walk(el, in_node, k):
        for ch in el:
            if ch.tag == "fragment" and not in_node:
                k[0] += 1
                for nd in ch.findall("n"):
                    if not nd.get("p"):
                        continue
                    atoms[nd.get("id")] = tuple(float(v) for v in nd.get("p").split()[:2])
                    struct_of[nd.get("id")] = k[0]
                    for t in nd.findall("t"):
                        labelled.add(nd.get("id"))
                        if box(t):
                            texts.append((box(t), nd.get("id")))
                bonds.extend((b.get("B"), b.get("E")) for b in ch.findall("b"))
            elif ch.tag == "t" and not in_node and box(ch):
                texts.append((box(ch), None))
            elif ch.tag == "graphic" and not ch.get("SupersededBy") and ch.get("BoundingBox"):
                v = [float(x) for x in ch.get("BoundingBox").split()]
                kind = ch.get("GraphicType")
                if kind == "Symbol" and ch.get("SymbolType") != "Absolute":
                    if ch.get("SymbolType") == "LonePair":             # its two dots are the two ends
                        bx = (min(v[0], v[2]) - 0.8, min(v[1], v[3]) - 0.8, max(v[0], v[2]) + 0.8, max(v[1], v[3]) + 0.8)
                    else:                                              # drawn AT the first point; a circled one is wider
                        r = 3.6 if (ch.get("SymbolType") or "").startswith("Circle") else 2.2
                        bx = (v[0] - r, v[1] - r, v[0] + r, v[1] + r)
                    rp = ch.find("represent")
                    symbols.append((bx, rp.get("object") if rp is not None else None))
                elif kind == "Rectangle":
                    x0, y0, x1, y1 = min(v[0], v[2]), min(v[1], v[3]), max(v[0], v[2]), max(v[1], v[3])
                    frames.append([((x0, y0), (x1, y0)), ((x1, y0), (x1, y1)), ((x1, y1), (x0, y1)), ((x0, y1), (x0, y0))])
                elif kind == "Bracket":
                    if (ch.get("BracketType") or "").endswith("Pair"):  # the box holds both: its two upright sides
                        x0, y0, x1, y1 = min(v[0], v[2]), min(v[1], v[3]), max(v[0], v[2]), max(v[1], v[3])
                        frames.append([((x0, y0), (x0, y1)), ((x1, y0), (x1, y1))])
                    else:                                              # one bracket: from its first point to its second
                        frames.append([((v[0], v[1]), (v[2], v[3]))])
            walk(ch, in_node or ch.tag == "n", k)
    walk(root, False, [0])
    bset = {frozenset(b) for b in bonds if b[0] in atoms and b[1] in atoms}
    near = 0
    for i in range(len(texts)):
        for j in range(i + 1, len(texts)):
            a, b = texts[i][0], texts[j][0]
            d = apart(a, b)
            if d >= gap or (d == 0.0 and into(a, b) > 0.5):            # clear, or already a text/text overlap
                continue
            near += 1
    ids = list(atoms)
    for i in ids:
        if i in labelled:
            continue
        for bx, owner in texts:                                        # a bare atom beside another atom's label
            if owner is not None and owner != i and frozenset((i, owner)) not in bset and pt_box(atoms[i], bx) < gap:
                near += 1
    for x in range(len(ids)):                                          # two atoms of one structure, not bonded
        for y in range(x + 1, len(ids)):
            i, j = ids[x], ids[y]
            if struct_of[i] == struct_of[j] and frozenset((i, j)) not in bset and math.dist(atoms[i], atoms[j]) < gap:
                near += 1
    sym = 0
    for x, (bx, owner) in enumerate(symbols):
        sym += sum(1 for tb, town in texts if (town is None or town != owner) and apart(bx, tb) == 0.0 and into(bx, tb) > 0.3)
        sym += sum(1 for ob, _ in symbols[x + 1:] if apart(bx, ob) == 0.0 and into(bx, ob) > 0.3)
        sym += sum(1 for a, b in map(tuple, bset) if owner not in (a, b) and seg_box(atoms[a], atoms[b], bx))
    fr = 0
    for sides in frames:
        hit_t = sum(1 for tb, _ in texts if any(seg_box(p, q, tb) for p, q in sides))
        hit_a = sum(1 for i in ids if any(pt_seg(atoms[i], p, q) < gap for p, q in sides))
        fr += hit_t + hit_a
    n = near + sym + fr
    return (f"near check ({len(texts)} text(s), {len(symbols)} symbol(s), {len(frames)} frame(s)): {near} label or atom "
            f"pair(s) under {gap:g} pt apart, {sym} symbol hit(s), {fr} frame hit(s)"), n


# -- v45b: three checks adopted from a parallel prototype's CDXML lint (2026-12-12 alignment), each run on any
# CDXML and reported in the style of the edge and overlap checks: (text, n), n = how many things to look at.
def poster_spelling_report(path):
    """-> (text, n), or (None, 0) when there is nothing to say. DrawingSpace="Poster" with a CAPITAL P on the
    <CDXML> or a <page>. ChemDraw ignores that spelling (see sheet_size; re-measured 2026-12-12: a page sent
    as `DrawingSpace="Poster" Width="900" Height="600"` was saved back as "0 0 523 770" without the attribute,
    the same as with no DrawingSpace at all; the lower-case value gave "0 0 900 600"). A file carrying it
    is an ordinary paged document whose Width x Height means nothing. Meant for the CDXML SENT to ChemDraw:
    the one ChemDraw saves never carries it."""
    s = open(path, encoding="utf-8", errors="replace").read()
    places = []
    root = re.search(r"<CDXML\b[^>]*>", s)
    if root and re.search(r'\bDrawingSpace="Poster"', root.group(0)):
        places.append("<CDXML>")
    pages = list(re.finditer(r"<page\b[^>]*>", s))
    places += ["<page>" for pm in pages if re.search(r'\bDrawingSpace="Poster"', pm.group(0))]
    if not places:
        return None, 0
    w, h, kind, _ = sheet_page(s)
    pg = pages[0].group(0) if pages else ""
    dw, dh = (re.search(r'\b%s="(%s)"' % (k, _NUM), pg) for k in ("Width", "Height"))
    declared = (f"; the Width x Height it declares ({float(dw.group(1)):g} x {float(dh.group(1)):g} pt) is NOT "
                f"the page" if dw and dh else "")
    where = "the CDXML ChemDraw saved" if _written_by_chemdraw(s) else "the CDXML sent to ChemDraw"
    return (f"page spelling check (in {where}): DrawingSpace=\"Poster\" with a capital P on "
            f"{' and '.join(places)} -- ChemDraw ignores that spelling and opens the document on its sheets, "
            f"{kind}, {w:.0f} x {h:.0f} pt{declared}. Only the lower-case \"poster\" makes a poster page"), len(places)


def label_trap_report(path):
    """-> (text, n), or (None, 0) for a file that cannot be parsed. What ChemDraw made of each label, read
    from the CDXML it saved; n counts the traps:
      'Ad'            a label 'Ad' on a nickname node whose stored group is ChemDraw's ADAMANTYL (a C10 cage,
                      or no group stored: ChemDraw reads the text as adamantyl); in a biosynthetic scheme Ad is
                      adenosyl -- write 'Ado' (CHANGELOG v45 item 9). v46: an 'Ad' whose stored group holds N or
                      O (mechanism_step sends 'Ad' as a Nickname holding 5'-deoxyadenosyl) is NOT a trap
      invalid valence ChemDraw's Warning "An atom in this label has an invalid valence": it parsed the text
                      into atoms ('OPP' became O, P, P)
      other Warning   any other Warning ChemDraw attached to a node, quoted
    Listed but NOT counted: "ChemDraw can't interpret this label" -- the label stays plain text, which is
    what an abbreviation such as 'Ado' is meant to do (the prototype flagged it as 'parsed into atoms');
    v46: "Formula cannot be computed for queries" on a nickname -- its group holds an unspecified R (SEnz,
    a carrier protein: mechanism_step's registry), which is what such a label means.
    mechanism_step reports the abbreviations its spec names; this reads any CDXML, without a spec.
    Labels inside a condensed label's hidden expansion are not read (they are not drawn)."""
    import xml.etree.ElementTree as ET
    try:
        root = ET.parse(path).getroot()
    except Exception:
        return None, 0
    traps, kept, noted, n_labels = [], [], [], 0

    def label(nd):
        t = nd.find("t")
        return "".join((x.text or "") for x in t.iter("s")).strip() if t is not None else ""

    def walk(el, in_node):
        nonlocal n_labels
        for ch in el:
            if ch.tag == "n" and not in_node:
                text = ch.get("GenericNickname") or label(ch)
                n_labels += bool(text)
                warn = ch.get("Warning") or ""
                inner = ch.find("fragment")
                hetero = inner is not None and any(x.get("Element") in ("7", "8") for x in inner.iter("n"))
                if text == "Ad" and hetero:
                    noted.append(f"'Ad' (node {ch.get('id')}) holds a group with N/O atoms -- 5'-deoxyadenosyl as "
                                 "mechanism_step sends it, not ChemDraw's adamantyl")
                elif text == "Ad" and (ch.get("GenericNickname") or ch.get("NodeType") in
                                       ("Nickname", "GenericNickname", "Unspecified", "Fragment")):
                    traps.append(f"node {ch.get('id')} 'Ad' is ChemDraw's nickname for ADAMANTYL (a C10 cage)"
                                 + (", and ChemDraw stores that cage behind the label" if ch.find("fragment") is not None
                                    else "") + " -- for adenosyl write 'Ado'")
                elif "invalid valence" in warn:
                    traps.append(f"node {ch.get('id')} '{text}': ChemDraw parsed the label into atoms and marks an "
                                 f"invalid valence -- the picture shows the text, the file holds those atoms")
                elif "interpret" in warn.lower():
                    kept.append(f"'{text}'")
                elif "formula cannot be computed" in warn.lower() and ch.get("NodeType") == "Nickname":
                    noted.append(f"'{text}' (node {ch.get('id')}) holds an unspecified group R; ChemDraw cannot "
                                 "compute its formula")
                elif warn:
                    traps.append(f"node {ch.get('id')} '{text}': ChemDraw says \"{warn}\"")
            walk(ch, in_node or ch.tag == "n")
    walk(root, False)
    s = open(path, encoding="utf-8", errors="replace").read()
    where = "the CDXML ChemDraw saved" if _written_by_chemdraw(s) else "a CDXML ChemDraw did not write"
    text = (f"label check (in {where}, {n_labels} label(s)): {len(traps)} label trap(s)"
            + (" -- " + "; ".join(traps) if traps else "")
            + (f"; kept as plain text, as an abbreviation is meant to be: {', '.join(kept)}" if kept else "")
            + (f"; noted, not traps: {'; '.join(noted)}" if noted else ""))
    return text, len(traps)


def crossed_bond_report(path):
    """-> (text, n), or (None, 0) for a file that cannot be parsed. Double bonds the CDXML draws CROSSED:
    Order="2" with Display="Wavy" (how the 'either E or Z' bond is stored; ChemDraw drew both such bonds of an
    ascomycin CDXML as two crossing lines, PNG looked at 2026-12-12) or DoublePosition="Crossed". The crossed
    bond is the sign for 'geometry not known'; in a mechanism it reads as a strike-through. Through v45 only
    a SMILES was asked (unspecified_double_bonds), so a --cdxml-in drawing was never checked. Bonds of a
    condensed label's hidden expansion are not read."""
    import xml.etree.ElementTree as ET
    try:
        root = ET.parse(path).getroot()
    except Exception:
        return None, 0
    crossed = []

    def walk(el, in_node):
        for ch in el:
            if ch.tag == "b" and not in_node and ch.get("Order") == "2" and (
                    ch.get("Display") == "Wavy" or ch.get("DoublePosition") == "Crossed"):
                crossed.append(f"{ch.get('B')}={ch.get('E')}")
            walk(ch, in_node or ch.tag == "n")
    walk(root, False)
    s = open(path, encoding="utf-8", errors="replace").read()
    where = "the CDXML ChemDraw saved" if _written_by_chemdraw(s) else "a CDXML ChemDraw did not write"
    return (f"crossed-bond check (in {where}): {len(crossed)} double bond(s) drawn CROSSED"
            + (f" (nodes {', '.join(crossed)}) -- the sign for 'E or Z not known'; in a mechanism it reads as a "
               f"strike-through. If the geometry is known, give it (/ and \\ in the SMILES)" if crossed else "")), len(crossed)


def _png_true_dpi(meta):
    """ChemDraw's PNG is drawn at its nominal resolution, but the dpi it WRITES into the file is not
    that number: on seven figures the metadata read 300.00..304.01 (different in x and y) while the
    pixels, measured against the PDF of the same document, were at 299.87..300.32 dpi. Taking the
    metadata at its word put a 0.96 pt 'difference' on a 608 pt wide figure whose two renders agree
    to 0.00 pt. So: the nearest multiple of 25 dpi, when the metadata is within 3 % of one."""
    nominal = 25.0 * round(float(meta) / 25.0)
    return nominal if nominal > 0 and abs(float(meta) - nominal) / nominal <= 0.03 else float(meta)


def pdf_ink_problems(pdf, png, tol_pt=None, min_cover=None, info=None):
    """-> list of reasons the PDF's ink is not the PNG's ink ([] == the same drawing).

    `png` is the PNG ChemDraw saved from the SAME open document. `pdf_page_problems` asks whether
    every label is on the page as text; it cannot see a glyph that is present and half cut (the
    carbonyl O of a --smiles render lost its top 3.5 pt and passed, 2026-12-08). This compares
    what was painted:
      1. the two ink boxes have the same size (PDF_PNG_TOL_PT) -- in both directions, because
         near the page corner the PNG has been the incomplete one;
      2. cropped to their ink and overlaid, each covers the other's ink (6 px slack at the PNG's
         resolution), so a part lost in the interior, which leaves the box alone, is seen too.
    The message names the PDF's own clip rectangle and the sides on which the ink runs into it.
    `info` (a dict) receives the measured sizes and coverages, for the report line."""
    import io
    import numpy as np
    import pymupdf
    from PIL import Image
    tol = PDF_PNG_TOL_PT if tol_pt is None else tol_pt
    cover_min = PDF_PNG_MIN_COVER if min_cover is None else min_cover
    pim = Image.open(png)
    dpx, dpy = (_png_true_dpi(v) for v in pim.info.get("dpi", (300, 300)))
    pim = pim.convert("RGBA")
    png_l = Image.alpha_composite(Image.new("RGBA", pim.size, "white"), pim).convert("L")
    page = pymupdf.open(pdf)[0]
    pix = page.get_pixmap(matrix=pymupdf.Matrix(dpx / 72.0, dpy / 72.0), alpha=False)
    pdf_l = Image.open(io.BytesIO(pix.tobytes("png"))).convert("L")

    def box(im):
        a = np.asarray(im) < 128
        ys, xs = np.where(a)
        return (int(xs.min()), int(ys.min()), int(xs.max()) + 1, int(ys.max()) + 1) if len(xs) else None
    bp, bd = box(png_l), box(pdf_l)
    if bp is None or bd is None:
        return [f"nothing drawn in the {'PNG' if bp is None else 'PDF'}"]
    wp, hp = (bp[2] - bp[0]) / dpx * 72, (bp[3] - bp[1]) / dpy * 72
    wd, hd = (bd[2] - bd[0]) / dpx * 72, (bd[3] - bd[1]) / dpy * 72
    clip = None
    try:
        for d in page.get_drawings(extended=True):
            if d.get("type") == "clip" and d.get("scissor") is not None:
                r = d["scissor"]
                if r.width < page.rect.width - 1 or r.height < page.rect.height - 1:
                    clip = r
                    break
    except Exception:
        clip = None
    where = ""
    if clip is not None:
        ink = (bd[0] / dpx * 72, bd[1] / dpy * 72, bd[2] / dpx * 72, bd[3] / dpy * 72)
        sides = [n for n, a, b in (("left", ink[0], clip.x0), ("top", ink[1], clip.y0),
                                   ("right", ink[2], clip.x1), ("bottom", ink[3], clip.y1)) if abs(a - b) <= 0.5]
        where = (f" ChemDraw's PDF clips at x {clip.x0:.1f}..{clip.x1:.1f}, y {clip.y0:.1f}..{clip.y1:.1f} pt"
                 + (f", and the PDF's ink runs into its {' and '.join(sides)} edge" if sides else
                    "; the PDF's ink does not touch it") + ".")
    if info is not None:
        info.update(pdf_pt=(wd, hd), png_pt=(wp, hp))
    bad = []
    if abs(wp - wd) > tol or abs(hp - hd) > tol:
        short = "PDF" if (wd < wp - tol or hd < hp - tol) else "PNG"
        bad.append(f"the PDF's ink is {wd:.2f} x {hd:.2f} pt and the PNG's, from the same open document, "
                   f"{wp:.2f} x {hp:.2f} pt (they must agree within {tol} pt): the {short} is missing a part "
                   f"of the drawing, or the two were laid out differently." + where)
        return bad
    a = np.asarray(png_l.crop(bp)) < 128
    b = np.asarray(pdf_l.crop(bd).resize((bp[2] - bp[0], bp[3] - bp[1]))) < 128
    from PIL import ImageFilter

    def grow(m):
        return np.asarray(Image.fromarray((m * 255).astype("uint8")).filter(ImageFilter.MaxFilter(13))) > 0
    ca, cb = float((a & grow(b)).sum() / a.sum()), float((b & grow(a)).sum() / b.sum())
    if info is not None:
        info.update(cover=(ca, cb))
    if ca < cover_min or cb < cover_min:
        bad.append(f"the ink boxes agree, but the PDF covers {ca:.4f} of the PNG's ink and {cb:.4f} of its "
                   f"own ink lies on the PNG's (both must be >= {cover_min}): something inside the drawing "
                   f"is in one and not in the other." + where)
    return bad


def installed_font_families():
    """Font family names macOS has, via AppKit (no third-party dependency). [] if it cannot tell."""
    js = ('ObjC.import("AppKit"); '
          '$.NSFontManager.sharedFontManager.availableFontFamilies.js.map(function(x){return x.js}).join("\\n")')
    try:
        r = subprocess.run(["osascript", "-l", "JavaScript", "-e", js],
                           capture_output=True, text=True, timeout=30)
    except Exception:
        return []
    return [x for x in r.stdout.splitlines() if x.strip()] if r.returncode == 0 else []


def cdxml_missing_fonts(cdxml, families=None):
    """Font-table names in the CDXML that this Mac does not have ([] == all present, or unknown).

    A name counts as present when it is a family, or a family followed by a face
    ("Arial Italic", "Helvetica Oblique" -- what ChemDraw itself writes)."""
    fams = installed_font_families() if families is None else families
    if not fams:
        return []
    low = [f.lower() for f in fams]
    s = open(cdxml, encoding="utf-8", errors="replace").read()
    out = []
    for name in dict.fromkeys(re.findall(r'<font\b[^>]*\bname="([^"]+)"', s)):
        n = name.lower()
        if not any(n == f or n.startswith(f + " ") for f in low):
            out.append(name)
    return out


# 🔴 LibreOffice writes the EMF frame about 10.02 mm SHORTER than the PDF page it imports and drops
# whatever falls in that strip (measured 2026-10-16 at three page heights: 40.88 -> 30.86, 54.99 -> 44.98,
# 76.16 -> 66.14 mm; the lost strip held a bottom caption line: 36 text records -> 30). On ChemDraw's A4 page
# the strip is empty paper, which is why the uncropped route never showed it. Pad the cropped page by this.
LO_HEIGHT_LOSS_PAD_PT = 30.0
# 🔴 And a RIGHT pad, for a different LibreOffice behaviour found 2026-10-16 on a 160 x 102 mm scheme:
# it drops a whole text record whose *record bounds* (advance width, not visible ink) fall outside the
# cropped page, even though every visible pixel is inside. Measured on that figure: right pad 2 pt ->
# 109 of 110 records (a subscript "3" at the right edge, the largest x of all of them), 20 pt -> 110/110,
# 40 pt -> 110/110. Neither a bigger all-round margin (4/6/10 pt made it 108) nor a bigger bottom pad
# (45/60/90 pt stayed 109) nor switching the crop from show_pdf_page to set_mediabox changed it --
# only padding the right edge did. Kept above the measured threshold.
LO_RIGHT_PAD_PT = 24.0


def _crop_pdf_to_ink(pdf, out_pdf, margin_pt=2.0, dpi=600):
    """ChemDraw on macOS always writes an A4 page; an EMF of that page lands in PowerPoint as a picture one
    page tall with the drawing in a corner. Cut the page to the drawn ink (+ margin), then pad the bottom
    for LibreOffice's height loss. Returns the content size in mm (without the pad)."""
    import io
    import pymupdf
    from PIL import Image, ImageChops
    src = pymupdf.open(pdf)
    pix = src[0].get_pixmap(dpi=dpi)
    im = Image.open(io.BytesIO(pix.tobytes("png"))).convert("RGB")
    box = ImageChops.difference(im, Image.new("RGB", im.size, "white")).getbbox()
    if box is None:
        sys.exit("ERROR: the PDF page is blank; nothing to crop")
    k = 72 / dpi
    r = pymupdf.Rect(box[0] * k - margin_pt, box[1] * k - margin_pt,
                     box[2] * k + margin_pt + LO_RIGHT_PAD_PT, box[3] * k + margin_pt) & src[0].rect
    out = pymupdf.open()
    pg = out.new_page(width=r.width, height=r.height + LO_HEIGHT_LOSS_PAD_PT)
    pg.show_pdf_page(pymupdf.Rect(0, 0, r.width, r.height), src, 0, clip=r)
    out.save(out_pdf)
    return r.width / 72 * 25.4, r.height / 72 * 25.4


def _drop_page_background(emf):
    """Remove the ONE white, outline-less polygon that covers the whole frame (ChemDraw's paper).

    In PowerPoint it shows as a faint grey hairline on the picture's top and left edges (measured
    2026-10-16: edge minimum 202/255 vs 254-255 for a PNG of the same figure), and after Ungroup it is a
    stray white rectangle under everything. Returns how many were removed (0 or 1); more than one
    candidate is refused rather than guessed."""
    import struct
    d = bytearray(open(emf, "rb").read())
    off, objs, brush_white, pen_null, hits = 0, {}, False, False, []
    while off + 8 <= len(d):
        t, sz = struct.unpack_from("<II", d, off)
        if sz < 8 or off + sz > len(d):
            break
        if t == 39:                                             # EMR_CREATEBRUSHINDIRECT
            ih, style, col = struct.unpack_from("<III", d, off + 8)
            objs[ih] = ("brush", style == 0 and col == 0xFFFFFF)
        elif t == 38:                                           # EMR_CREATEPEN
            ih, style = struct.unpack_from("<II", d, off + 8)
            objs[ih] = ("pen", style == 5)                      # PS_NULL
        elif t == 37:                                           # EMR_SELECTOBJECT
            kind, flag = objs.get(struct.unpack_from("<I", d, off + 8)[0], (None, False))
            if kind == "brush":
                brush_white = flag
            elif kind == "pen":
                pen_null = flag
        elif t == 3 and brush_white and pen_null:               # EMR_POLYGON
            b = struct.unpack_from("<iiii", d, off + 8)
            npts = struct.unpack_from("<I", d, off + 24)[0]
            pts = [struct.unpack_from("<ii", d, off + 28 + 8 * i) for i in range(npts)]
            if b[0] == 0 and b[1] == 0 and len({p[0] for p in pts}) == 2 and len({p[1] for p in pts}) == 2:
                hits.append((off, sz))
        off += sz
    if len(hits) > 1:
        sys.exit(f"ERROR: {len(hits)} full-frame white polygons; refusing to guess which is the paper")
    if not hits:
        return 0
    off, sz = hits[0]
    del d[off:off + sz]
    struct.pack_into("<I", d, 48, struct.unpack_from("<I", d, 48)[0] - sz)     # header nBytes
    struct.pack_into("<I", d, 52, struct.unpack_from("<I", d, 52)[0] - 1)      # header nRecords
    open(emf, "wb").write(bytes(d))
    return 1


def _soffice_emf(pdf, workdir):
    stem = os.path.splitext(os.path.basename(pdf))[0]
    r = subprocess.run([SOFFICE, "--headless", "--convert-to", "emf", "--outdir", workdir, pdf],
                       capture_output=True, text=True)
    made = os.path.join(workdir, stem + ".emf")
    if not os.path.exists(made) or os.path.getsize(made) == 0:
        sys.exit(f"ERROR: LibreOffice produced no EMF: {r.stderr or r.stdout}")
    return made


def pdf_to_emf(pdf, out_emf, verbose=True, crop=True):
    """PDF -> EMF via LibreOffice, for a figure that will be EDITED IN POWERPOINT.

    🔴 Why this detour exists: ChemDraw on macOS does NOT export EMF or WMF (its
    Info.plist lists no such type). It DOES export SVG and EPS -- the "all four
    were refused" recorded here through v37 was wrong for those two (see SAVE_TYPES).
    EMF is the vector format PowerPoint places as a picture; it does NOT Ungroup into real
    shapes, so the chain is ChemDraw -> PDF -> LibreOffice -> EMF. The other chain,
    ChemDraw -> SVG -> EMF, is `svg_to_emf` (v39, `--emf-via svg`): SVG -> LibreOffice -> EMF
    lost 20.63 mm of frame (CHANGELOG v38), so that one writes the records itself.
    `pdftocairo -svg` is NOT a substitute: it produces honest vector output but
    converts every label to outlines (measured: 136 paths, zero <text>), so the
    atom labels stop being text.

    crop=True (v21, default): the page is cut to the drawing (see _crop_pdf_to_ink) and ChemDraw's white
    paper polygon is removed, so the EMF is the figure's own size. GATE: the cropped EMF must keep exactly
    as many text records as the uncropped one — a crop that loses a label is refused, not shipped.
    """
    if not os.path.exists(SOFFICE):
        sys.exit(f"ERROR: LibreOffice not found at {SOFFICE}; it is what converts PDF -> EMF "
                 "(ChemDraw on macOS cannot export EMF itself)")
    d = tempfile.mkdtemp(prefix="emfconv_")
    try:
        stem = os.path.splitext(os.path.basename(pdf))[0]
        src = os.path.join(d, stem + ".pdf")
        shutil.copy(pdf, src)
        made = _soffice_emf(src, d)
        n_full = _emf_text_records(made)
        if n_full == 0:
            sys.exit("ERROR: the EMF contains no text records — every label was flattened to "
                     "outlines, so it would ungroup in PowerPoint but the text could not be "
                     "edited. That defeats the purpose; not shipping it.")
        ntext, size = n_full, None
        if crop:
            cdir = os.path.join(d, "crop")
            os.mkdir(cdir)
            cpdf = os.path.join(cdir, stem + ".pdf")
            size = _crop_pdf_to_ink(src, cpdf)
            made = _soffice_emf(cpdf, cdir)
            _drop_page_background(made)
            ntext = _emf_text_records(made)
            if ntext != n_full:
                sys.exit(f"ERROR: cropping lost text: {ntext} text records vs {n_full} on the full page. "
                         "Not shipping a figure with missing labels (see LO_HEIGHT_LOSS_PAD_PT).")
        if os.path.exists(out_emf):
            os.remove(out_emf)
        shutil.move(made, out_emf)
        n_cjk = emf_cjk_records(out_emf)
        if n_cjk:
            sys.stderr.write(CJK_EMF_WARNING.format(n=n_cjk))
        if verbose:
            extra = f", cropped to {size[0]:.2f} x {size[1]:.2f} mm" if size else ""
            print(f"wrote {out_emf}  ({os.path.getsize(out_emf)} bytes, EMF, "
                  f"{ntext} text records kept{extra})")
            print("  PowerPoint: Insert > Picture. It stays a vector picture, sharp at any zoom.")
            print("  NOTE: Ungroup does NOT convert it to shapes on PowerPoint for Mac 16.114 "
                  "(measured 2026-10-16, skill v23) -- the prompt appears, Yes does nothing.")
        return out_emf
    finally:
        shutil.rmtree(d, ignore_errors=True)


def svg_to_emf(svg, png, out_emf, verbose=True):
    """ChemDraw's SVG -> EMF, written record by record by svg2emf.py (v39). No page, no LibreOffice.

    The route for a drawing the A4 PDF cannot hold. Refuses, and deletes the file, unless
      * the EMF's text records are the SVG's <text> strings and its frame is the SVG's size
        (svg2emf.emf_problems);
      * drawn by emf2png's reader -- a separate piece of code from the writer -- it puts ink
        where ChemDraw's own PNG of the same open document has it, and nowhere else;
      * this file's own text-record counter (`_emf_text_records`, written for the PDF route in
        v21) counts as many records as the SVG has labels.
    An SVG element svg2emf does not reproduce is a refusal as well, never a thinner figure."""
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)
    import svg2emf
    if os.path.exists(out_emf):
        os.remove(out_emf)                      # existence must be evidence of THIS run
    try:
        _, st = svg2emf.convert(svg, out_emf)
    except svg2emf.Unsupported as ex:
        sys.exit(f"ERROR: ChemDraw's SVG uses something the SVG -> EMF writer does not reproduce: {ex}. "
                 "No EMF written (a figure without that element would be a different figure). "
                 "Ship the SVG, or use --emf-via pdf if the drawing fits an A4 page.")
    problems = svg2emf.emf_problems(out_emf, svg, png=png)
    n_labels = len(svg2emf.svg_strings(svg))
    if not problems and _emf_text_records(out_emf) != n_labels:
        problems.append(f"{_emf_text_records(out_emf)} text records counted, the SVG has {n_labels} labels")
    if problems:
        if os.path.exists(out_emf):
            os.remove(out_emf)
        hint = ""
        if any(_is_cjk(c) for t in svg2emf.svg_strings(svg) for c in t):
            hint = ("\n  (The SVG has CJK label characters. Neither EMF route is known to carry them: on "
                    "this route the comparison above fails, on --emf-via pdf PowerPoint overlaps them "
                    "(measured 2026-12-08). Ship the SVG / PDF, or type the CJK caption in PowerPoint.)")
        if st.get("rotated_text"):
            hint += (f"\n  ({st['rotated_text']} label(s) are rotated; if only the ink comparison failed, "
                    "look at the SVG -- the reader used for the comparison places rotated text approximately.)")
        sys.exit("ERROR: the EMF written from the SVG is not the drawing; not shipping it:\n  - "
                 + "\n  - ".join(problems) + hint)
    if verbose:
        print(f"wrote {out_emf}  ({st['bytes']} bytes, EMF written directly from ChemDraw's SVG)")
        print(f"  EMF gate: {st['text']} text records = the SVG's {n_labels} labels; frame "
              f"{st['width_mm']:.2f} x {st['height_mm']:.2f} mm = the SVG's size; drawn by a separate EMF "
              f"reader it covers the ink of ChemDraw's own PNG and has none outside it")
        print(f"  {st['paths']} shapes ({st['polygons']} polygon, {st['polylines']} polyline, "
              f"{st['brackets']} curved-path records); cropped to the drawing, no page, no LibreOffice")
        if st.get("rotated_text"):
            print(f"  NOTE: {st['rotated_text']} rotated label(s). A fixture with rotated labels was drawn "
                  "the same by PowerPoint, LibreOffice and emf2png; this is the first real figure with one "
                  "-- look at it in PowerPoint")
        if st.get("fonts_unmeasured"):
            print(f"  WARNING: no font file found for {st['fonts_unmeasured']}; the spacing of those labels' "
                  "letters is an estimate")
    return out_emf


def chemdraw_available():
    """-> (ok, detail). Checks platform, bundle, and that it answers AppleScript.
    v46: CSS_NO_CHEMDRAW=1 in the environment makes every caller take its no-ChemDraw path (parallel
    agents' and CI selftests); the shared GUI app is then never driven (2026-12-12: 32 full selftest runs by
    parallel agents redrew the same structures for hours)."""
    if os.environ.get("CSS_NO_CHEMDRAW", "").strip() not in ("", "0"):
        return False, "ChemDraw disabled by CSS_NO_CHEMDRAW"
    if sys.platform != "darwin":
        return False, "ChemDraw automation is macOS-only (AppleScript)"
    import glob
    apps = glob.glob(APP_GLOB)
    if not apps:
        return False, f"no ChemDraw app found at {APP_GLOB}"
    r = subprocess.run(["osascript", "-e",
                        f'tell application id "{BUNDLE_ID}" to return version'],
                       capture_output=True, text=True)
    if r.returncode != 0:
        return False, f"ChemDraw did not answer AppleScript: {(r.stderr or '').strip()}"
    return True, r.stdout.strip()


# A4 LANDSCAPE `MacPrintInfo`, from this Mac's own portrait record with the two page
# rectangles transposed (measured 2026-10-16: ChemDraw then writes one 842 x 595 pt page).
# The classic Mac TPrint record is big-endian 16-bit: bytes 8..15 are rPage
# (top, left, bottom, right) and 16..23 rPaper; a second copy of rPage sits at 44..47.
# Portrait here is rPage 567 x 814 / rPaper 595 x 842; swapping bottom<->right in each
# makes it landscape. The record is per-machine print data and CDX calls it deprecated,
# so this constant travels WITH the figure rather than being recomputed.
_LANDSCAPE_MPI = (
    "000300000048004800000000023703" "2EFFF2FFF20245033C0367057B03DF"
    "000200000048004800000000023703" "2E000100000064000000010001010100000001270F"
    "000100010000000000000000000000000002001901900000000000400000000000000000000100"
    "000000000000000000000000000000").replace(" ", "")


def force_landscape(path):
    """Give a CDXML an A4-landscape page, for a drawing wider than 595 pt.

    🔴 ChemDraw PAGINATES a drawing wider than the page (the overflow goes to page 2 and
    the PDF gate refuses it). The page comes from `MacPrintInfo`, not from <page>, so this
    is the only way to widen it without re-laying out the figure. `WidthPages` is forced
    back to 1: ChemDraw's own save writes the overflow-widened 2 and that yields an empty
    second page.
    """
    s = open(path, encoding="utf-8").read()
    if re.search(r'MacPrintInfo="[0-9A-Fa-f]+"', s):
        s = re.sub(r'MacPrintInfo="[0-9A-Fa-f]+"', f'MacPrintInfo="{_LANDSCAPE_MPI}"', s, count=1)
    else:
        # 🔴 ChemDraw writes `<CDXML\n CreationProgram=...`, Indigo writes `<CDXML BondLength=...`
        # on ONE line. A literal `"<CDXML\n"` replace matches the first and SILENTLY does
        # nothing on the second -- the page stays portrait and the gate's refusal looks
        # like the flag not working (measured 2026-10-16).
        s, n = re.subn(r"<CDXML(?=[\s>])", f'<CDXML MacPrintInfo="{_LANDSCAPE_MPI}"', s, count=1)
        if n != 1:
            raise SystemExit(f"force_landscape: no <CDXML element in {path}")
    s = re.sub(r'WidthPages="\d+"', 'WidthPages="1"', s)
    open(path, "w", encoding="utf-8").write(s)
    if f'MacPrintInfo="{_LANDSCAPE_MPI}"' not in open(path, encoding="utf-8").read():
        raise SystemExit(f"force_landscape: the landscape page record did not land in {path}")


def normalize_cdxml(src, dst):
    """Make an Indigo-written CDXML render the way ACS wants. -> dict of counts."""
    s = open(src, encoding="utf-8").read()
    # An XML declaration spelled `encoding="utf8"` (no hyphen) is reported upstream
    # (cdxml-toolkit, lessons) to make ChemDraw's native open fail with no output. NOT
    # reproduced here; "UTF-8" is the registered name either way, so write that.
    s, n_decl = re.subn(r'(<\?xml[^>]*\bencoding=)(["\'])utf8\2', r'\1\2UTF-8\2', s, count=1, flags=re.I)
    # v43b: a document ChemDraw itself wrote is the author's drawing. Its fonts are part of it --
    # measured over the author's 86 files: 13 runs in Symbol (8 files; in Arial those are other
    # letters), 5 in Hiragino, 98 "Arial Italic", 51 "Arial Bold" -- and so are its stereo flags.
    # Only a generator's file (Indigo, cdxml_scheme) is rewritten to Arial below.
    if re.search(r'<CDXML\b[^>]*\bCreationProgram="ChemDraw', s):
        open(dst, "w", encoding="utf-8").write(s)
        return {"arial_id": None, "xml_decl_fixed": n_decl, "runs": 0, "abs_attrs": 0, "abs_symbols": 0,
                "author_document": len(re.findall(r'<s font="\d+"', s))}
    m = re.search(r'<font id="(\d+)"[^>]*name="Arial"', s)
    if not m:                      # no Arial in the table -> add one
        tid = str(max([int(x) for x in re.findall(r'<font id="(\d+)"', s)] or [1]) + 1)
        s = s.replace("<fonttable id=\"1\">",
                      f'<fonttable id="1">\n        <font id="{tid}" charset="utf-8" name="Arial"/>', 1)
        arial = tid
    else:
        arial = m.group(1)
    out = {"arial_id": arial, "xml_decl_fixed": n_decl}
    out["runs"] = len(re.findall(r'<s font="\d+"', s))
    s = re.sub(r'(<s )font="\d+"', r'\1font="%s"' % arial, s)
    for attr in ("LabelFont", "CaptionFont"):
        s = re.sub(r'%s="\d+"' % attr, '%s="%s"' % (attr, arial), s, count=1)
    out["abs_attrs"] = len(re.findall(r'\s*EnhancedStereoType="Absolute"', s))
    s = re.sub(r'\s*EnhancedStereoType="Absolute"', "", s)
    out["abs_symbols"] = len(re.findall(r'<graphic[^>]*SymbolType="Absolute"', s))
    s = re.sub(r'\s*<graphic[^>]*SymbolType="Absolute"[^>]*/>', "", s)
    s = re.sub(r'\s*<graphic[^>]*SymbolType="Absolute"[^>]*>.*?</graphic>', "", s, flags=re.S)
    s, out["isotope_labels"] = _label_hydrogen_isotopes(s)
    s, out["radical_symbols"] = _add_radical_symbols(s)
    open(dst, "w", encoding="utf-8").write(s)
    return out


def _add_radical_symbols(s):
    """v52: Indigo writes radical atoms ([NH], [CH2], [C]) with Radical="Doublet" (or Triplet/Singlet)
    and no <graphic GraphicType="Symbol" SymbolType="Electron"><represent object=".." attribute="Radical"/></graphic>.
    On heteroatom radicals carrying a <t> label (e.g. [NH] in REF-037__Fig5 node 7006), ChemDraw 22 flags
    "invalid valence (radical)" and omits the dot unless the Electron symbol is present.
    -> (text, n_symbols_added)."""
    if "Radical=" not in s:
        return s, 0
    import math
    import xml.etree.ElementTree as ET
    next_gid = max([int(x) for x in re.findall(r'\bid="(\d+)"', s)] or [100]) + 1
    added = 0

    def fix_frag(m):
        nonlocal next_gid, added
        frag_xml = m.group(0)
        if "Radical=" not in frag_xml:
            return frag_xml
        try:
            el = ET.fromstring(frag_xml)
        except ET.ParseError:
            return frag_xml
        represented = set()
        for g in el.findall("graphic"):
            for rep in g.findall("represent"):
                if rep.get("attribute") == "Radical" and rep.get("object"):
                    represented.add(rep.get("object"))
        nodes = {}
        for nd in el.findall("n"):
            nid = nd.get("id")
            p_str = nd.get("p")
            if nid and p_str:
                parts = p_str.split()
                if len(parts) >= 2:
                    nodes[nid] = (float(parts[0]), float(parts[1]))
        adj = {nid: [] for nid in nodes}
        for bd in el.findall("b"):
            b_id, e_id = bd.get("B"), bd.get("E")
            if b_id in nodes and e_id in nodes:
                adj[b_id].append(e_id)
                adj[e_id].append(b_id)
        new_graphics = []
        for nd in el.findall("n"):
            if not nd.get("Radical"):
                continue
            nid = nd.get("id")
            if not nid or nid in represented or nid not in nodes:
                continue
            px, py = nodes[nid]
            nbs = adj.get(nid, [])
            angles = sorted(math.atan2(nodes[nb][1] - py, nodes[nb][0] - px) for nb in nbs)
            if not angles:
                best_ang = -math.pi / 2.0
            elif len(angles) == 1:
                best_ang = angles[0] + math.pi
            else:
                best_gap, best_ang = -1.0, -math.pi / 2.0
                for a0, a1 in zip(angles, angles[1:] + [angles[0] + 2.0 * math.pi]):
                    gap = a1 - a0
                    if gap > best_gap + 1e-6:
                        best_gap = gap
                        best_ang = a0 + gap / 2.0
            dx, dy = math.cos(best_ang), math.sin(best_ang)
            has_label = nd.find("t") is not None
            r = 6.0 if has_label else 3.5
            nearest_other = min(
                (math.hypot(ox - px, oy - py) for oid, (ox, oy) in nodes.items() if oid != nid),
                default=1e9,
            )
            if r >= 0.45 * nearest_other:
                r = max(2.2, 0.40 * nearest_other)
            cx, cy = px + r * dx, py + r * dy
            col_attr = f' color="{nd.get("color")}"' if nd.get("color") else ""
            gid = next_gid
            next_gid += 1
            added += 1
            new_graphics.append(
                f'<graphic id="{gid}" BoundingBox="{cx:.2f} {cy:.2f} {cx - 9.0:.2f} {cy:.2f}" '
                f'GraphicType="Symbol" SymbolType="Electron"{col_attr}>'
                f'<represent object="{nid}" attribute="Radical"/></graphic>'
            )
        if not new_graphics:
            return frag_xml
        cut = frag_xml.rindex("</fragment>")
        return frag_xml[:cut] + "".join(new_graphics) + frag_xml[cut:]

    s = re.sub(r'<fragment\b[^>]*>.*?</fragment>', fix_frag, s, flags=re.S)
    return s, added


def _label_hydrogen_isotopes(s):
    """v46/v52: Indigo writes a deuterium ([2H]) as Element="1" Isotope="2" labelled "H", and writes a heavy
    isotopic atom label ([15NH2], [18OH]) as e.g. Element="7" Isotope="15" labelled "NH2" (without "15" in <t>).
    ChemDraw 22 reads the LABEL on open/save: for D/T it dropped the H node; for heavy-atom <t> without a
    mass prefix it dropped Isotope="15" (REF-037__Fig6: 3/6 DIFFERENT ISOTOPOLOGUE).
    -> (text, nodes relabelled): "D"/"T" for Element="1" Isotope 2/3, and superscript mass prefix (<s face="64">)
    on any other isotopic <n> carrying a <t> label whose text does not already show the mass number."""
    n = 0
    def _face64(attrs):
        if re.search(r'\bface="\d+"', attrs):
            return re.sub(r'\bface="\d+"', 'face="64"', attrs, count=1)
        return attrs + ' face="64"'
    def fix(m):
        nonlocal n
        node = m.group(0)
        head, _, body = node.partition(">")
        iso_m = re.search(r'\bIsotope="(\d+)"', head)
        if not iso_m:
            return node
        iso = iso_m.group(1)
        if iso == "0":
            return node
        el_m = re.search(r'\bElement="(\d+)"', head)
        el = el_m.group(1) if el_m else "6"
        if el == "1" and iso in ("2", "3"):
            new = re.sub(r'(<s\b[^>]*>)H(</s>)', r'\g<1>%s\g<2>' % ("D" if iso == "2" else "T"), node, count=1)
            n += new != node
            return new
        tm = re.search(r'(<t\b[^>]*>)(.*?)(</t>)', body, flags=re.S)
        if not tm:
            return node
        t_open, t_body, t_close = tm.group(1), tm.group(2), tm.group(3)
        plain = re.sub(r'<[^>]+>', '', t_body).strip()
        if not plain or re.match(r'^' + re.escape(iso) + r'(?=\D|$)', plain):
            return node
        if re.search(r'<s\b[^>]*\bface="64"[^>]*>\s*' + re.escape(iso) + r'\s*</s>', t_body):
            return node
        first_s = re.search(r'<s\b([^>]*)>', t_body)
        if not first_s:
            return node
        iso_run = f'<s{_face64(first_s.group(1))}>{iso}</s>'
        # If hydrogen-first heavy-atom label (e.g. HO, H2N, H3C), place superscript mass before the heavy atom
        if el != "1" and re.match(r'^H\d*[A-Z]', plain):
            parts = list(re.finditer(r'(<s\b([^>]*)>)([^<]*)(</s>)', t_body))
            new_t = None
            seen_h = False
            for idx, pm in enumerate(parts):
                txt = pm.group(3)
                if not seen_h and txt.startswith("H"):
                    seen_h = True
                    mm = re.match(r'^(H\d*)([A-Z].*)$', txt)
                    if mm:
                        sa = pm.group(2)
                        rep = f'<s{sa}>{mm.group(1)}</s>{iso_run}<s{sa}>{mm.group(2)}</s>'
                        new_t = t_body[:pm.start()] + rep + t_body[pm.end():]
                        break
                    continue
                if seen_h and re.match(r'^[A-Z]', txt):
                    new_t = t_body[:pm.start()] + iso_run + t_body[pm.start():]
                    break
            if new_t is None:
                new_t = iso_run + t_body
        else:
            new_t = iso_run + t_body
        new_body = body[:tm.start()] + t_open + new_t + t_close + body[tm.end():]
        n += 1
        return head + ">" + new_body
    s = re.sub(r'<n\b[^>]*\bIsotope="\d+"[^>]*(?<!/)>(?:(?!</n>).)*?</n>', fix, s, flags=re.S)
    return s, n


def _as_str(s):
    """A Python string as an AppleScript string literal body."""
    return str(s).replace("\\", "\\\\").replace('"', '\\"')


# v41. ChemDraw's own dictionary (ChemDraw.sdef) declares `SMILES` on the selection object; a
# molecule has no such property and `set selection of d to molecule i` is refused (measured
# 2026-12-08, 22.0.0.22: 36 of 36 molecules in 7 documents), so the reading is of the whole document.
# 🔴 And the whole document is NOT always what comes back: a page with reaction arrows is read as a
# REACTION, and the string then holds only some of the molecules (measured: 2 components for a
# 12-molecule page, 2 for 5, 3 for 11). So the molecule count travels with the string, and a
# reading shorter than the page can never say that a compound is "missing" -- the first version of
# this gate did say so, and refused two delivered figures that are right.
#
# 🔴 The selection is made with ChemDraw's SCRIPTABLE COMMAND "selectAll" (the `command` class of
# ChemDraw.sdef: 1,686 commands on 22.0.0.22, `enabled of command "selectAll"` = true; the name is
# declared in the app bundle's CommandDefinitions.xml and bound to the same handler as Edit > Select
# All, Menus.xml MenuItem_SelectAll), not with
# `do menu item "Select All" of menu "Edit"`. The menu route answered error 727 ("This menu item is
# not available") one afternoon of 2026-12-08 (17 of 17, CHANGELOG v43) and again on 2026-12-12 on
# every document tried -- 70 of 70 in the v45 run, ethanol and L-alanine here -- with ChemDraw in the
# background AND after `activate` (measured 2026-12-12). Each of the Edit menu's 36 items answers
# -10000 when asked its name or enabled state (in both states below), so the menu cannot say why. It is a state of a long-
# running ChemDraw session, not of the document: after ChemDraw was restarted (same day, 13:41) the
# menu route selected again; the command selected in BOTH states (measured on the same ethanol file).
# The command acts on the same document the menu did (document 1: measured with two documents open,
# only the front one was selected), needs no activation, does not touch the clipboard, and a
# selection is not written into a saved CDXML (saved with and without one: they differ only in Name).
# The menu is kept as a fallback for a ChemDraw that has no such command; when both fail, both
# error numbers are reported.
#
# v47 (2026-12-13): what 727 IS, read in the installed binary (otool -tV of ChemDrawUI / ChemDrawBase,
# 22.0.0.22) and then measured (20 ChemDraw round-trips; public molecules). It is ChemDraw's own "not
# available" and has exactly two sources, with one number:
#   * `do menu item` (-[NSMenuItem(CDScriptability) handleDoScriptCommand:]) answers 727 "This menu item
#     is not available" when the menu item's STORED enabled flag is off. That flag is written when the
#     menu is validated (-[CDMenuManager validateMenuItem:]), from the state of the document in front AT
#     THAT MOMENT; AppKit validates a menu when a person pulls it down or presses a shortcut (AppKit's
#     documented behaviour, not measured here), and of ChemDraw's own code only the open / new / close /
#     save / print / quit / undo / redo commands update the menus. Select All is registered with
#     EnableIfSelectionIncomplete: it is off when there is no document, when the page is empty, and when
#     EVERYTHING IS ALREADY SELECTED (and every item is off while a dialog is up). Once the menu was last
#     validated in such a state -- for example with ChemDraw's empty "Untitled" page in front, or after a
#     Select All -- the flag stays off and every scripted Select All through the menu is refused, on any
#     document, until the menu is validated again with something left to select; a restart resets it.
#     Measured: fresh aspirin, nothing selected, `enabled of command "selectAll"` true -> the menu route
#     answers 727 and selects 0 atoms, while the only other open document was an empty page. NOT
#     reproduced: which action in the app set the flag on 12-08 and 12-12 (that needs the Edit menu
#     pulled down in the author's ChemDraw; `do command "undo"` would force the validation but sends
#     undo: down the responder chain, which may end in the author's document -- not run).
#   * `do command` (-[CDScriptableCommand handleDoScriptCommand:]) asks the same question LIVE, of the
#     document in front now, and answers 727 "This command is not available" when it is truly so:
#     measured on an empty page, and on aspirin with all 13 atoms selected already. The second case is
#     no failure -- the selection is what was wanted -- so after both routes refuse, the selection is
#     counted, and a complete one is read.
# `SMILES of selection` never answers 727 (its errors are -1728); with nothing selected it is "".
#
# v47, the reading itself. ChemDraw reads a page with reaction arrows as a REACTION and its SMILES then
# holds only some of the molecules (v41; measured again 2026-12-13: 3 of 6 on a two-row page). The
# command "selectNextStructure" selects ONE structure at a time, in a cycle over all of them (measured:
# 6 steps = 6 molecules, atom counts adding up to the page's 87, the 7th step back at the first), so on
# a page of several structures each one is also read on its own: `EACH:<atoms selected by Select
# All>: <atoms>@<bounds of the selection>=<SMILES> ...` on a second line of the field.
# per_structure_field() uses it only when it is complete and the whole-page SMILES is not. Cost,
# measured: 6 structures, with the CDXML save-back, within 1 s of a 6 s render. Whatever goes wrong in
# that pass (a structure with no SMILES, another document in front) leaves the whole-page field as it was.
EACH_MAX = 80            # structures read one at a time (4 AppleEvents each); a larger page keeps the whole-page reading
_READBACK_SCRIPT = '''        try
            if (name of document 1) is theName then
                set selErr to ""
                try
                    do command "selectAll"
                on error errMsg number errNum
                    set selErr to (errNum as text) & " (command selectAll)"
                    try
                        do menu item "Select All" of menu "Edit"
                        set selErr to ""
                    on error errMsg2 number errNum2
                        set selErr to selErr & "; " & errNum2 & " (Edit menu)"
                    end try
                end try
                if (name of document 1) is theName then
                    set nAll to count of atoms of selection of d
                    if selErr is not "" then
                        set nAt to count of atoms of d
                        if nAt is 0 or nAll is not nAt then error selErr & "; " & nAll & " of " & nAt & " atoms selected" number 727
                    end if
                    set nMol to count of molecules of d
                    set rb to "SMILES:" & nMol & ":" & (SMILES of selection of d)
                    if nMol > 1 and nMol < __EACH_LIMIT__ then
                        try
                            set acc to ""
                            do command "invertSelection"
                            repeat nMol times
                                if (name of document 1) is not theName then error "another document came to the front"
                                do command "selectNextStructure"
                                set bs to "?"
                                try
                                    set bb to bounds of selection of d
                                    set bs to (item 1 of bb as text) & "/" & (item 2 of bb) & "/" & (item 3 of bb) & "/" & (item 4 of bb)
                                end try
                                set acc to acc & " " & (count of atoms of selection of d) & "@" & bs & "=" & (SMILES of selection of d)
                            end repeat
                            set rb to rb & linefeed & "EACH:" & nAll & ":" & acc
                        end try
                    end if
                else
                    set rb to "SKIP:front"
                end if
            else
                set rb to "SKIP:front"
            end if
        on error errMsg number errNum
            if errMsg contains "(command selectAll)" then
                set rb to "ERR:" & errMsg
            else
                set rb to "ERR:" & errNum
            end if
        end try'''.replace("__EACH_LIMIT__", str(EACH_MAX + 1))


def _applescript(cdxml, saves, clean=True, timeout=600, acs_margin=False, readback=True, cdxml_out=None):
    """`saves` = [(absolute path, FORMAT key of SAVE_TYPES), ...], all written from ONE open
    of the document, so two formats of one figure are the same layout by construction.

    Returns (tab-separated): document name, how many OTHER documents were open before,
    how many documents are open after, the margin width the document had (ChemDraw units),
    and (v41) the readback: `SMILES:<what ChemDraw reads>` | `SKIP:<why>` | `ERR:<number>` (e727: when
    the selectAll command AND the Edit menu both fail, `ERR:<n> (command selectAll); <m> (Edit menu)`).

    The readback is asked for AFTER the saves, so a selection can never be in a saved file, and
    only while OUR document is the front one: Select All (the scriptable command "selectAll", like
    the Edit menu item it replaced) acts on whatever is in front, and a selection in a document of
    the user's is not ours to change."""
    A = acs1996
    doc = os.path.basename(cdxml)
    stem = os.path.splitext(doc)[0]
    if not doc.startswith(DOC_PREFIX):
        raise SystemExit(f"_applescript: refusing to drive ChemDraw on {doc!r}; the document must be a "
                         f"{DOC_PREFIX}* temp copy, because that name is how it is found and closed")
    sets = [
        ("fixed length", round(A.FIXED_LENGTH_PT * PT_TO_CD)),
        ("line width",   round(A.LINE_WIDTH_PT  * PT_TO_CD)),
        ("bold width",   round(A.BOLD_WIDTH_PT  * PT_TO_CD)),
        ("hash spacing", round(A.HASH_SPACING_PT * PT_TO_CD)),
        ("bond spacing", round(A.BOND_SPACING_FRAC * 100)),
        ("chain angle",  round(A.CHAIN_ANGLE_DEG)),
        ("label size",   round(A.FONT_SIZE_PT * PT_TO_CD)),
        ("caption size", round(A.FONT_SIZE_PT * PT_TO_CD)),
    ]
    if acs_margin:
        sets.append(("margin width", round(A.MARGIN_WIDTH_PT * PT_TO_CD)))
    body = "\n".join(f"        set {k} of d to {v}" for k, v in sets)
    font = A.FONT_FAMILY[0]
    # `POSIX file` must be resolved OUTSIDE the tell block: inside it ChemDraw is asked for
    # the file object and answers -1728 (measured 2026-12-08).
    outs = "\n".join(f'set outF{i} to POSIX file "{_as_str(p)}"' for i, (p, _) in enumerate(saves))
    save_lines = "\n".join(f'        save d in outF{i} as "{_as_str(SAVE_TYPES[f])}"\n        delay 1'
                           for i, (_, f) in enumerate(saves))
    # v43: the open document, as ChemDraw holds it AFTER its Clean Up, for the offline reader. Saved
    # LAST: a document saved as CDXML takes that file's name, and both the name check and the
    # readback's front-document guard are done by name before this line.
    keep_x = (f'''        try
            save d in cdxF as "ChemDraw XML"
        end try''' if cdxml_out else "")
    if cdxml_out:
        if not os.path.basename(cdxml_out).startswith(DOC_PREFIX):
            raise SystemExit("_applescript: the CDXML ChemDraw saves back must be a " + DOC_PREFIX + "* file: "
                             "the open document takes its name, and that prefix is how a leftover is closed")
        outs += f'\nset cdxF to POSIX file "{_as_str(cdxml_out)}"'
    return f'''
set inF to POSIX file "{_as_str(cdxml)}"
{outs}
-- 🔴 `with timeout` is not decoration. The default AppleEvent timeout is 60 s, and a
-- multi-structure page takes longer than that to lay out and export; when it fires,
-- the script dies BEFORE `close`, leaving documents open in the user's ChemDraw that
-- the next run then stacks on top of. Measured: one timed-out scheme left 2 stale
-- documents behind.
with timeout of {timeout} seconds
    tell application id "{BUNDLE_ID}"
        -- 🔴 Close ONLY leftovers of this tool's own earlier runs (name prefix). Every
        -- other document belongs to the user and is not touched: through v37 this loop
        -- closed all of them `saving no`.
        set others to 0
        repeat with i from (count of documents) to 1 by -1
            if (name of document i) starts with "{DOC_PREFIX}" then
                close document i saving no
            else
                set others to others + 1
            end if
        end repeat
        open inF
        delay 1
        -- find OUR document by name; `front document` is whatever the user clicked last
        set d to missing value
        repeat with i from 1 to (count of documents)
            if (name of document i) starts with "{_as_str(stem)}" then
                set d to document i
                exit repeat
            end if
        end repeat
        if d is missing value then error "ChemDraw did not open {_as_str(doc)}"
        set marginWas to margin width of d
{body}
        set label font of d to "{font}"
        set caption font of d to "{font}"
{"        clean d" if clean else ""}
        delay 1
        set theName to name of d
{save_lines}
        set rb to "SKIP:off"
{_READBACK_SCRIPT if readback else ""}
{keep_x}
        close d saving no
        set leftOpen to count of documents
    end tell
end timeout
return theName & tab & others & tab & leftOpen & tab & marginWas & tab & rb
'''



# ---- v41: what the upstream cdxml-toolkit guards and this tool did not ---------------------------
# Each was reproduced on this Mac before it was written (CHANGELOG v41); nothing is copied from it.

_OSA_CODES = {
    "-1743": "macOS has not let this program control ChemDraw (Automation permission). System Settings > "
             "Privacy & Security > Automation: allow the terminal / app this runs from to control ChemDraw, "
             "then run again.",
    "-1712": "the AppleEvent timed out. ChemDraw is most likely waiting on a dialog (a missing-font or "
             "licence alert), or the figure needs longer than --timeout. Look at ChemDraw; a "
             f"{DOC_PREFIX}* document may still be open there (the next run closes it).",
    "-600": "ChemDraw was not running and could not be started.",
    "-609": "the connection to ChemDraw broke: it quit or crashed during the render.",
    "-10004": "macOS refused the request as a privilege violation (Automation permission, as for -1743).",
    "-128": "the request was cancelled in ChemDraw (a dialog was answered Cancel).",
}


def explain_osascript_error(text):
    """osascript's stderr -> one plain sentence, or "". The codes are Apple's (AppleEvent Manager);
    -1743 and -600 were not provoked here, because provoking them means revoking the user's
    permission or killing their ChemDraw."""
    text = text or ""
    for code in re.findall(r"\((-\d+)\)", text):
        if code in _OSA_CODES:
            return _OSA_CODES[code]
    if re.search(r"licen[sc]e|activation", text, re.I):
        return "ChemDraw answered with a licence / activation message; open ChemDraw and deal with it first."
    return ""


def raster_problems(path):
    """A PNG / TIFF that does not decode, or decodes to an empty sheet, is not a figure. Through v40
    the only check on a raster was "the file exists and is not empty"."""
    try:
        from PIL import Image
    except ImportError:
        return []
    try:
        with Image.open(path) as im:
            im.load()
            rgba = im.convert("RGBA")
    except Exception as ex:
        return [f"the file does not decode as an image ({type(ex).__name__}: {ex})"]
    white = Image.new("RGBA", rgba.size, (255, 255, 255, 255))
    lo, hi = Image.alpha_composite(white, rgba).convert("L").getextrema()
    if lo > 200:
        return [f"the image is blank: on white, its darkest pixel is {lo}/255 ({rgba.size[0]} x {rgba.size[1]} px)"]
    return []


def png_is_transparent(path):
    """ChemDraw's PNG on this Mac is RGBA with a fully transparent background whose hidden colour is
    BLACK (measured 2026-12-08: corner pixel (0, 0, 0, 0)). Anything that drops the alpha channel --
    a JPEG, `Image.convert("RGB")`, some TIFF and submission pipelines -- shows black ink on black."""
    try:
        from PIL import Image
    except ImportError:
        return False
    with Image.open(path) as im:
        if im.mode not in ("RGBA", "LA", "PA") and "transparency" not in im.info:
            return False
        return im.convert("RGBA").getchannel("A").getextrema()[0] < 255


def flatten_png(path):
    """Composite onto white, write RGB, and write the TRUE resolution (see _png_true_dpi). Pixels of
    the drawing are not resampled."""
    from PIL import Image
    with Image.open(path) as im:
        dpi = tuple(_png_true_dpi(v) for v in im.info.get("dpi", (300, 300)))
        rgba = im.convert("RGBA")
    white = Image.new("RGBA", rgba.size, (255, 255, 255, 255))
    Image.alpha_composite(white, rgba).convert("RGB").save(path, dpi=dpi)
    return dpi


def _selftest_png_margin(d, n, fails):
    """Case 73 (v47): the PNG that render() ships has its four margins >= 28.8 pt and the "wrote" line states
    them. ChemDraw is not called: osascript is replaced by a stand-in that writes what ChemDraw 22 writes (RGBA,
    clear background with hidden black, 7-9 px of border, pHYs 300.36 x 300.10 dpi, sRGB, EXIF with the pixel
    size -- measured on five exports, 2026-12-12) and saves the document back unchanged."""
    import contextlib
    import io
    import json
    from unittest import mock
    try:
        from PIL import Image
    except ImportError:
        print("  [SKIP] 73: PIL missing; the PNG margin cases are not run")
        return n, fails
    real_run = subprocess.run

    def fake_script(doc, saves, clean=True, timeout=600, acs_margin=False, readback=True, cdxml_out=None):
        return json.dumps(dict(doc=doc, saves=saves, back=cdxml_out))

    def fake_run(cmd, *a, **k):
        if not (isinstance(cmd, (list, tuple)) and cmd and cmd[0] == "osascript"):
            return real_run(cmd, *a, **k)
        job = json.loads(cmd[-1])
        for path, kind in job["saves"]:
            if kind == "PNG":
                png_margin.synthetic_png(path, (300.355, 300.101), border_pt=(1.7, 1.7, 2.2, 1.9), ink=(120, 60),
                                         mode="RGBA", chemdraw_like=True)
        if job["back"]:
            shutil.copy(job["doc"], job["back"])
        return subprocess.CompletedProcess(cmd, 0, stdout=f"{os.path.basename(job['doc'])}\t0\t0\t40\tSKIP:stand-in\n", stderr="")

    def export(name, **kw):
        out, buf = os.path.join(d, name), io.StringIO()
        with mock.patch.dict(globals(), {"_applescript": fake_script, "chemdraw_available": lambda: (True, "stand-in"),
                                         "_ChemDrawLock": contextlib.nullcontext}), \
                mock.patch.object(subprocess, "run", fake_run), contextlib.redirect_stdout(buf), \
                contextlib.redirect_stderr(io.StringIO()):
            render(cdxml_in=src, out=out, readback="off", **kw)
        line = next((ln for ln in buf.getvalue().splitlines() if ln.startswith("wrote ")), "")
        return out, line

    src = os.path.join(d, "pm47.cdxml")
    build_from_smiles("CC(=O)Oc1ccccc1C(=O)O", src, d, tag="pm47")
    # 73a: padded, measured by two rulers, still what ChemDraw wrote (RGBA, clear, its own pHYs), and printed
    out, line = export("pm47.png")
    m = png_margin.measure_png(out)
    other = png_margin.other_ruler(out, m.info["dpi"])
    im = Image.open(out)
    n += 1
    if min(m) < PLACE_MARGIN_PT or min(other) < PLACE_MARGIN_PT:
        fails.append(f"73a: the PNG render() shipped has margins {tuple(round(v, 2) for v in m)} pt "
                     f"(second ruler {tuple(round(v, 2) for v in other)}), want all four >= {PLACE_MARGIN_PT}")
    n += 1
    if not (im.mode == "RGBA" and im.getpixel((0, 0)) == (0, 0, 0, 0) and png_is_transparent(out)
            and abs(im.info["dpi"][0] - 300.355) < 0.02 and abs(im.info["dpi"][1] - 300.101) < 0.02 and im.info.get("srgb") == 0):
        fails.append(f"73a: padding changed the file's kind: mode {im.mode}, corner {im.getpixel((0, 0))}, info {im.info.get('dpi')}")
    n += 1
    if png_margin.printed_margins(line) != tuple(round(v, 1) for v in m) or "padded from" not in line:
        fails.append(f"73a: the 'wrote' line does not state the four measured margins {tuple(m)}: {line!r}")
    # 73b MUTATION CONTROL: without the padding the same file fails the same check, and the line says so
    out0, line0 = export("pm47-off.png", pad_png=False)
    m0 = png_margin.measure_png(out0)
    n += 1
    if min(m0) >= PLACE_MARGIN_PT or max(m0) > 3.0 or "UNDER" not in line0 \
            or png_margin.printed_margins(line0) != tuple(round(v, 1) for v in m0):
        fails.append(f"73b (mutation): pad_png=False left margins {tuple(round(v, 2) for v in m0)} and the line {line0!r}; "
                     "73a cannot fail")
    # 73c: --flatten first, then the padding: white all the way out, RGB, the nominal resolution
    outf, linef = export("pm47-flat.png", flatten=True)
    mf, imf = png_margin.measure_png(outf), Image.open(outf)
    n += 1
    if not (imf.mode == "RGB" and imf.getpixel((0, 0)) == (255, 255, 255) and min(mf) >= PLACE_MARGIN_PT
            and mf.info["background"] == "white" and png_margin.printed_margins(linef) == tuple(round(v, 1) for v in mf)):
        fails.append(f"73c: flattened PNG: mode {imf.mode}, corner {imf.getpixel((0, 0))}, margins {tuple(mf)}, line {linef!r}")
    # 73d: --no-pad reaches render() from the command line; without it the padding is on
    g = globals()
    real_render, real_argv, calls = g["render"], sys.argv, []
    g["render"] = lambda **k: calls.append(k)
    try:
        for extra in ([], ["--no-pad"]):
            sys.argv = ["x", "--smiles", "C", "--out", os.path.join(d, "np47.png")] + extra
            main()
    finally:
        g["render"], sys.argv = real_render, real_argv
    n += 1
    if [c.get("pad_png") for c in calls] != [True, False]:
        fails.append(f"73d: pad_png reached render() as {[c.get('pad_png') for c in calls]}, want [True, False]")
    # 73e: one number in two places
    n += 1
    if abs(png_margin.MIN_MARGIN_PT - PLACE_MARGIN_PT) > 1e-9:
        fails.append(f"73e: png_margin pads to {png_margin.MIN_MARGIN_PT} pt, the page rule is {PLACE_MARGIN_PT} pt")
    return n, fails


def _is_cjk(ch):
    o = ord(ch)
    return 0x2E80 <= o <= 0x9FFF or 0xAC00 <= o <= 0xD7AF or 0xF900 <= o <= 0xFAFF or 0xFF00 <= o <= 0xFFEF


CJK_EMF_WARNING = (
    "WARNING: {n} text record(s) of this EMF hold CJK characters. Measured 2026-12-08 (v41) on a test "
    "caption made through the PDF route: PowerPoint for Mac drew them in a substituted font with two "
    "characters on top of each other and the Latin text after them pushed away, and LibreOffice drew none "
    "of them. No gate here checks this. Look at the slide before it ships, or leave the CJK caption out "
    "of the ChemDraw file and type it in PowerPoint.\n")


def emf_cjk_records(emf_path):
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)
    try:
        import svg2emf
        return sum(1 for t in svg2emf.emf_strings(open(emf_path, "rb").read()) if any(_is_cjk(c) for c in t))
    except Exception:
        return 0


# -- readback: what ChemDraw itself reads from the drawing, against the identity that was pinned ----
def readback_components(text):
    """ChemDraw's SMILES of a whole document: '.' between molecules, '>' between the sides of a reaction."""
    return [x for x in re.split(r"[.>\s]+", text or "") if x]


def split_readback_field(field):
    """The AppleScript readback field -> (main, each). main: the v41 field (`SMILES:<n>:<text>` | SKIP |
    ERR). each: None, or dict(atoms_all, items=[(atoms, SMILES), ...]) -- the same document read ONE
    structure at a time (v47), with the atom count of each selection and of Select All; and
    boxes=[the selection's bounds as text, or "?"], one per item, which tell two structures apart."""
    main, sep, tail = (field or "").partition("\nEACH:")
    if not sep:
        return main, None
    m = re.match(r"(\d+):(.*)$", tail.strip(), re.S)
    if not m:
        return main, None
    items, boxes = [], []
    for tok in m.group(2).split():
        head, eq, smi = tok.partition("=")
        a, _, box = head.partition("@")
        if not eq or not a.isdigit():
            return main, None
        items.append((int(a), smi))
        boxes.append(box or "?")
    return main, dict(atoms_all=int(m.group(1)), items=items, boxes=boxes)


def per_structure_field(field):
    """-> (the field to judge, per_structure). When ChemDraw's SMILES of the whole page holds fewer molecules
    than the page has (a page with reaction arrows is read as a reaction) and the per-structure reading
    is COMPLETE -- one SMILES for every molecule, each selection non-empty, no two selections in the same
    place, the atom counts adding up to what Select All selected -- the per-structure reading is judged
    instead. In every other case the whole-page field is returned unchanged, so a short or odd
    per-structure reading can never add a claim."""
    main, each = split_readback_field(field)
    m = re.match(r"SMILES:(\d+):(.*)$", main, re.S)
    if not m or not each:
        return main, False
    n_mol, items = int(m.group(1)), each["items"]
    if len(readback_components(m.group(2))) >= n_mol:
        return main, False
    known = [b for b in each.get("boxes", []) if b != "?"]
    if (len(items) != n_mol or any(a <= 0 or not s for a, s in items)
            or sum(a for a, _ in items) != each["atoms_all"] or len(set(known)) != len(known)):
        return main, False
    return "SMILES:%d:%s" % (n_mol, ".".join(s for _, s in items)), True


def _identity_key(smiles):
    """-> the InChIKey of what a SMILES draws, through the project's ONE validator, or None."""
    import stereo_gate
    try:
        from rdkit import RDLogger          # a label ChemDraw writes as a pseudo-atom is expected here,
        RDLogger.DisableLog("rdApp.*")      # and is reported as "could not be compared", not as a parse error
    except Exception:
        pass
    try:
        r = stereo_gate._validate(smiles)
    except SystemExit:
        return None
    if not r.get("valid"):
        return None
    key = r.get("inchikey") or r.get("inchikey_drawn_enantiomer")
    if key and key not in _INCHI_OF_KEY:
        try:                                # the key stays the validator's; this only records its InChI
            from rdkit import Chem
            m = Chem.MolFromSmiles(smiles)
            if m is not None:
                _note_inchi(m)
        except Exception:
            pass
    return key


# v45b: the InChI behind each InChIKey this module computes. An isotopic label (13C, 2H, 15N, 18O) and a
# stereo difference both change only the SECOND block of a key, so from keys alone a 13C-labelled
# drawing of acetic acid was "a DIFFERENT STEREOISOMER" (measured 2026-12-12). A key is a hash of its
# InChI, so this map is a memo, never a guess; a key not in it is judged as before.
_INCHI_OF_KEY = {}


def _note_inchi(mol):
    """-> the standard InChIKey of an RDKit molecule (None if it has none), remembering its InChI."""
    from rdkit import Chem
    from rdkit.Chem import inchi
    # v52: a double bond drawn CROSSED is read as STEREOANY ("either"); its InChI then differs from the one of the
    # same molecule written with the geometry simply left out of the SMILES, so a correct crossed bond failed the
    # identity check (LTA4, 2026-12-15). Both mean "not given": read alike.
    # Clearing the flag is not enough: InChI is also handed the 2D coordinates and reads the geometry off them again.
    # So such a molecule goes through its own SMILES (stereo as perceived from wedges and bond flags, no
    # coordinates), as the expected side is computed from a SMILES.
    if any(b.GetStereo() == Chem.BondStereo.STEREOANY or b.GetBondDir() == Chem.BondDir.EITHERDOUBLE
           for b in mol.GetBonds()):
        try:
            rt = Chem.MolFromSmiles(Chem.MolToSmiles(mol))
            if rt is not None:
                mol = rt
        except Exception:  # noqa: BLE001
            pass
    s = inchi.MolToInchi(mol)
    k = (inchi.InchiToInchiKey(s) or None) if s else None
    if k:
        _INCHI_OF_KEY[k] = s
    return k


def _isotope_only(k1, k2):
    """Two keys with the same first block: True when their InChIs differ ONLY in the isotopic labels
    (the /i layer: which atoms are 13C, 2H, 15N, 18O ...), False when the stereo layers differ, None
    when the InChI behind either key is not known here. Protonation (/p) is left to the key's last
    character. Layers after /i's atom list (/b /t /m /s) are stereo that exists BECAUSE of a label:
    they count as stereo only when the labels themselves agree."""
    a, b = _INCHI_OF_KEY.get(k1), _INCHI_OF_KEY.get(k2)
    if not a or not b:
        return None
    def layers(s):
        main, _, iso = s.partition("/i")
        labels = re.split(r"/[btms]", iso, maxsplit=1)[0]
        return re.sub(r"/p[^/]*", "", main), labels
    (ma, la), (mb, lb) = layers(a), layers(b)
    return ma == mb and la != lb


def open_bond_aliases(smiles_part, limit=6):
    """v53 (2026-12-15, the author's ruling: the gate takes a wavy mark as 'geometry not given').
    -> frozenset of the InChIKeys the pinned compound has when each double bond its SMILES leaves open
    (unspecified_double_bonds) is given E or Z, every combination, the pinned key itself left out. Empty when no bond
    is open or more than `limit` are (2**limit keys at most): then nothing is relaxed.
    Why: ChemDraw 22.0.0.22 reads a double bond with a wavy SINGLE bond beside it as E or Z in its own SMILES
    (measured 2026-12-15: C/C=N/C, C/C=C/C=C/C ...), though the mark means 'not given'; only a crossed double bond reads
    as unknown. A drawing whose only difference from the pinned compound is the E/Z of such bonds therefore counts as
    the pinned compound. Nothing else is relaxed: a stereocentre, an E/Z the SMILES DOES give, an extra or missing
    atom still gives another key (compare_keys' `open_aliases`)."""
    try:
        from rdkit import Chem, rdBase
        from itertools import product
        ud = unspecified_double_bonds(smiles_part)
        if not ud or len(ud) > limit:
            return frozenset()
        with rdBase.BlockLogs():
            m = Chem.MolFromSmiles(smiles_part.split("|")[0].strip())
            if m is None:
                return frozenset()
            ends = []
            for i, j in ud:
                bi = [n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() != j]
                bj = [n.GetIdx() for n in m.GetAtomWithIdx(j).GetNeighbors() if n.GetIdx() != i]
                if not bi or not bj:
                    return frozenset()
                ends.append((min(bi), min(bj)))
            pinned = _note_inchi(m)
            out = set()
            for combo in product((Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ), repeat=len(ud)):
                mm = Chem.RWMol(m)
                for (i, j), (a, b), st in zip(ud, ends, combo):
                    bd = mm.GetBondBetweenAtoms(i, j)
                    bd.SetStereoAtoms(a, b)
                    bd.SetStereo(st)
                k = _note_inchi(mm.GetMol())
                if k and k != pinned:
                    out.add(k)
        return frozenset(out)
    except Exception:
        return frozenset()


def expected_identities(smiles=None, identity_json=None, open_ok=False):
    """-> [(name, InChIKey)] per COMPONENT of each pinned compound, or None when nothing is pinned.
    `open_ok` (v53): the drawing was marked with a WAVY bond beside each double bond the SMILES leaves open (render()),
    so a reading that gives those bonds an E or Z is still the pinned compound: each PinnedComponent then carries
    `open_aliases` (open_bond_aliases). False (default): the pinned key alone, as through v52.
    A key that cannot be computed is kept as None: it counts as "could not be compared".
    Each item is a PinnedComponent: the same pair, plus the component's stereogenic axes (biaryl, allene)
    with the configuration the expectation gives them -- from a CXSMILES that carries the atropisomer, an
    allene written with @/@@, or an "axial" entry of the identity file ("P" | "M" | {"i-j": "P"}) -- or
    None when nothing does. The InChIKey cannot hold any of that."""
    comps, groups = [], []
    if identity_json:
        import json
        with open(identity_json, encoding="utf-8") as f:
            doc = json.load(f)
        for i, c in enumerate(doc.get("compounds", [])):
            smi = (c.get("canonical_smiles") or c.get("input_smiles") or "").split("|")[0].strip()
            label, idx = c.get("name") or f"compound {i + 1}", []
            for part in smi.split("."):
                if part:
                    idx.append(len(comps))
                    comps.append((label, part))
            groups.append((_axial_string(c), c.get("axial"), label, idx))
    elif smiles:
        comps = [("the --smiles input", part) for part in smiles.split("|")[0].strip().split(".") if part]
        groups.append((smiles.strip(), None, "the --smiles input", list(range(len(comps)))))
    else:
        return None
    out = [PinnedComponent(name, _identity_key(part)) for name, part in comps]
    for (_, key), (_, part) in zip(out, comps):
        _remember_pinned_inchi(key, part)
    for smi_full, decl, label, idx in groups:
        for k, item in zip(idx, _attach_axes([out[k] for k in idx], smi_full, decl, label)):
            out[k] = item
    if open_ok:
        for k, (_, part) in enumerate(comps):
            al = open_bond_aliases(part)
            if al:
                out[k] = PinnedComponent(out[k][0], out[k][1], out[k].axes, out[k].axis_mol, al)
    return out


# v46: InChIKey -> the InChI it hashes, for pinned compounds. Only an InChI whose key RDKit computes to the
# SAME key the validator gave is kept, so the pair is the pinned compound and nothing else.
_PINNED_INCHI = {}


def _remember_pinned_inchi(key, smiles_part):
    if not key or key in _PINNED_INCHI:
        return
    try:
        from rdkit import Chem, rdBase
        from rdkit.Chem import inchi
        with rdBase.BlockLogs():
            m = Chem.MolFromSmiles(smiles_part)
            s = inchi.MolToInchi(m) if m is not None else None
        if s and inchi.InchiToInchiKey(s) == key:
            _PINNED_INCHI[key] = s
    except Exception:
        pass


def _inchi_segments(s):
    """An InChI cut at its isotopic layer: [(non-/b layers, {atom pair: parity})] for the main part and for
    the isotopic part (which carries /b, /t ... of its own)."""
    parts = s.split("/")
    segs, cur = [], []
    for p in parts:
        if p.startswith("i") and cur:
            segs.append(cur)
            cur = []
        cur.append(p)
    segs.append(cur)
    out = []
    for seg in segs:
        rest, par = [], {}
        for p in seg:
            if p.startswith("b") and p[1:2].isdigit():
                for e in p[1:].split(","):
                    mm = re.match(r"(\d+)-(\d+)(.)$", e)
                    if mm:
                        par[frozenset((int(mm.group(1)), int(mm.group(2))))] = mm.group(3)
            else:
                rest.append(p)
        out.append((rest, par))
    return out


def tetrapyrrole_open_geometry(drawn_inchi, core_atoms, pinned_inchi):
    """True when a drawing differs from the pinned compound ONLY in the geometry of double bonds inside a
    tetrapyrrole macrocycle that the pinned SMILES leaves open (no parity, or '?').

    v46, measured 2026-12-12: InChI reads E/Z of a double bond in a ring of 8 or more atoms from 2D
    coordinates. A porphyrin drawn in any way (by hand, by Indigo, on a template) therefore carries eight
    meso-bond parities a SMILES without / and \\ does not: 47 of the lab's 71 drawable tetrapyrroles
    (47 of the 50 with a double bond at a meso carbon) and porphine itself read as a DIFFERENT STEREOISOMER, and the gate refused porphine
    through ChemDraw. In a closed porphyrin-type macrocycle those bonds have the one geometry the ring
    allows. A parity the SMILES DOES give must still match, and anything outside the macrocycle is compared
    as before. `core_atoms`: InChI atom numbers of the macrocycle's 24 atoms in the drawing."""
    if not (drawn_inchi and pinned_inchi and core_atoms):
        return False
    d, p = _inchi_segments(drawn_inchi), _inchi_segments(pinned_inchi)
    if len(d) != len(p):
        return False
    opened = False
    for (dr, dpar), (pr, ppar) in zip(d, p):
        if dr != pr:
            return False
        for pair in set(dpar) | set(ppar):
            dv, pv = dpar.get(pair), ppar.get(pair)
            if dv == pv:
                continue
            if pv in ("+", "-") or not pair <= core_atoms:
                return False
            opened = True
    return opened


def _tetrapyrrole_inchi_core(mol):
    """(InChI, InChI numbers of the tetrapyrrole macrocycle's atoms) for a drawn molecule, or None."""
    try:
        from rdkit import Chem
        from rdkit.Chem import inchi
        mt = mol.GetSubstructMatch(Chem.MolFromSmarts(_TETRAPYRROLE_Q))
        if not mt:
            return None
        s, aux = inchi.MolToInchiAndAuxInfo(mol)
        nm = re.search(r"/N:([\d,]+)", aux or "")
        if not s or not nm:
            return None
        order = [int(x) - 1 for x in nm.group(1).split(",")]
        core = set(mt)
        return s, frozenset(k + 1 for k, orig in enumerate(order) if orig in core)
    except Exception:
        return None


def readback_compare(cd_text, expected):
    """Compare by InChIKey. Positions in a key: [0:14] skeleton, [15:25] stereo AND isotopic labels +
    flags, [26] protonation.

    -> dict(status, same, proton, stereo, isotope, missing, unreadable, extra, n_drawn); the lists /
       counts are the result, `status` is the worst of them: unread | stereo (same skeleton, another
       stereoisomer) | isotope (same skeleton and stereo, other isotopic labels: 13C, 2H, 15N ...) |
       missing (not among what was read) | proton (same but for H+) | same.
       Whether "missing" MEANS anything depends on whether the reading covers the page: that is
       readback_verdict's business, not this function's."""
    comps = readback_components(cd_text)
    return compare_keys([_identity_key(c) for c in comps], expected)


def compare_keys(keys, expected, axes=None, open_core=None):
    """The comparison itself, on InChIKeys (None = a drawn structure whose key cannot be computed).
    Shared by both readers: ChemDraw's SMILES (readback_compare) and the offline reading of the
    CDXML (offline_read), so the two can only differ in what they READ, never in how it is judged.
    `axes` (the offline reading's, one entry per key) adds what the key cannot see: the configuration of
    each stereogenic axis, in out["axial"]; a pinned axis drawn the other way or not drawn makes the
    status "stereo". Without `axes` (ChemDraw's SMILES) nothing changes.
    `open_core` (v46, the offline reading only): per drawn key, (InChI, macrocycle atoms) of a drawn
    tetrapyrrole; a drawing that differs from the pinned compound only by macrocycle double-bond geometry
    the SMILES leaves open counts as the pinned compound (tetrapyrrole_open_geometry) and is listed in
    `open_core` of the result.
    Status, worst first: stereo (a stereocentre, an E/Z or a pinned axis) > isotope > missing > proton > same."""
    import collections
    out = dict(status="unread", same=0, proton=[], stereo=[], isotope=[], missing=[], unreadable=0, extra=0,
               n_drawn=len(keys), open_core=[], axial=None, same_idx=[], open_either=[])
    if not keys:
        return out
    drawn_info = {k: oc for k, oc in zip(keys, open_core or ()) if k and oc}
    out["unreadable"] = sum(1 for k in keys if k is None)
    pool = collections.Counter(k for k in keys if k)
    rest, rest_idx = [], []
    for i, item in enumerate(expected):
        name, key = item
        alias = next((a for a in getattr(item, "open_aliases", ()) if pool[a] > 0), None) if key is not None else None
        if key is None:
            out["unreadable"] += 1
        elif pool[key] > 0:
            pool[key] -= 1
            out["same"] += 1
            out["same_idx"].append(i)           # v47: WHICH pinned compounds this reader found (witness_summary)
        elif alias:
            # v53: the reading differs from the pinned compound only by the E/Z of double bonds the SMILES leaves
            # open and the drawing marks wavy (ChemDraw's SMILES gives them an E or Z): the pinned compound
            pool[alias] -= 1
            out["same"] += 1
            out["same_idx"].append(i)
            out["open_either"].append(name)
        else:
            rest_idx.append(i)
            rest.append((name, key))
    for j, (name, key) in enumerate(rest):
        hit = next((k for k in pool if pool[k] > 0 and k[:25] == key[:25]), None)
        if hit:
            pool[hit] -= 1
            out["proton"].append(name)
            continue
        # v45b: the second block holds the isotopic labels as well as the stereo; a drawing that
        # differs only in its labels is another ISOTOPOLOGUE, not another stereoisomer
        hit = next((k for k in pool if pool[k] > 0 and k[:14] == key[:14] and _isotope_only(k, key)), None)
        if hit:
            pool[hit] -= 1
            out["isotope"].append(name)
            continue
        # v46: a tetrapyrrole that differs only by macrocycle double-bond geometry the SMILES leaves open
        # (the two tests exclude each other: _isotope_only needs equal stereo layers, this one equal labels)
        hit = next((k for k in pool if pool[k] > 0 and k[:14] == key[:14] and k in drawn_info
                    and tetrapyrrole_open_geometry(drawn_info[k][0], drawn_info[k][1], _PINNED_INCHI.get(key))),
                   None)
        if hit:
            pool[hit] -= 1
            out["same"] += 1
            out["same_idx"].append(rest_idx[j])
            out["open_core"].append(name)
            continue
        hit = next((k for k in pool if pool[k] > 0 and k[:14] == key[:14]), None)
        if hit:
            pool[hit] -= 1
            out["stereo"].append(name)
        else:
            out["missing"].append(name)
    out["extra"] = sum(pool.values())
    if axes is not None:
        out["axial"] = _compare_axes(keys, axes, expected)
    axial_bad = bool(out["axial"] and (out["axial"]["wrong"] or out["axial"]["undrawn"]))
    out["status"] = ("stereo" if out["stereo"] or axial_bad else "isotope" if out["isotope"] else
                     "missing" if out["missing"] else "proton" if out["proton"] else "same")
    return out


def _another_species(r, a="as a"):
    """The stereo and isotope findings of compare_keys in words. A stereo-only finding reads exactly as it
    did before v45b (other code looks for "DIFFERENT STEREOISOMER")."""
    bits = ([f"{len(r['stereo'])} drawn structure(s) {a} DIFFERENT STEREOISOMER of what is pinned: "
             f"{', '.join(r['stereo'])}"] if r["stereo"] else [])
    bits += ([f"{len(r['isotope'])} drawn structure(s) {a} DIFFERENT ISOTOPOLOGUE of what is pinned (same "
              f"skeleton and stereo, other isotopic labels -- 13C, 2H, 15N, 18O ...): {', '.join(r['isotope'])}"]
             if r.get("isotope") else [])
    return "; ".join(bits)


# v47: error 727 in words (the two sources are in the comment above _READBACK_SCRIPT).
E727_PLAIN = ("Error 727 is ChemDraw's own 'not available' answer to Select All. The command gives it when there "
              "is nothing left to select (an empty page; everything selected already; a dialog open); the Edit-menu "
              "item gives it when it was greyed out the last time a person had that menu in ChemDraw, whatever "
              "document a script has opened since.")


def readback_not_done_reason(field, plain=True):
    """Why ChemDraw's own reading did not happen, in words, or "" when it did (a `SMILES:` field).
    `plain`: add what error 727 means."""
    field = field or ""
    if field.startswith("SKIP:off"):
        return "--readback off"
    if field.startswith("SKIP:"):
        return "another ChemDraw document was in front, and Select All would have acted on it"
    if field.startswith("ERR:"):
        return (f"ChemDraw answered error {field[4:]} when asked for the SMILES of the drawing"
                + (". " + E727_PLAIN if plain and re.search(r"(?<!\d)727(?!\d)", field) else ""))
    if not re.match(r"SMILES:(\d+):", field):
        return "no answer from ChemDraw"
    return ""


def readback_verdict(field, expected, source, per_structure=False):
    """The AppleScript readback field + what was pinned -> (level, message). level: ok | note | warn | refuse.
    `per_structure` (v47): `field` is per_structure_field()'s reading, one structure at a time, taken because
    ChemDraw's SMILES of the whole page was short. It covers the page, so a pinned compound it does not
    hold is said; it never REFUSES (a whole-page reading of the same page never did either: v46 judged it
    as partial)."""
    field = field or ""
    if field.startswith("SKIP:off"):
        return "note", "readback: off (--readback off)"
    why = readback_not_done_reason(field)
    if why:
        return "note", ("readback: NOT done -- " + why.rstrip(".") + ". The drawing was not compared with its "
                        "identity.")
    m = re.match(r"SMILES:(\d+):(.*)$", field, re.S)
    n_mol, text = int(m.group(1)), m.group(2)
    n = len(readback_components(text))
    partial = n < n_mol
    strict = not partial and not per_structure
    each = (f" (ChemDraw's SMILES of the whole page was short of its {n_mol} molecules -- it reads a page with "
            "reaction arrows as a reaction -- so each structure was read on its own.)" if per_structure else "")
    if expected is None:
        return "note", (f"readback: ChemDraw reads {n} of the {n_mol} molecule(s) on the page; no identity file "
                        "beside the CDXML to compare them with (--identity FILE names one)" + each)
    r = readback_compare(text, expected)
    tot = len(expected)
    head = f"readback ({source}): "
    if r["status"] == "unread":
        return "note", (head + "NOT comparable -- ChemDraw gives no SMILES for this document as a whole (it "
                        f"does that for some multi-structure pages). {tot} pinned compound(s) not compared.")
    cover = (f" ChemDraw read this page as a reaction and returned {n} of its {n_mol} molecules, so the rest "
             "are NOT compared." if partial else "")
    if r["status"] in ("stereo", "isotope"):
        msg = (head + f"ChemDraw reads {_another_species(r)}. ({r['same']} of {tot} agree.)")
        # on a partial reading the pinned isomer may simply be among the molecules not returned
        return ("refuse", msg) if strict else ("warn", msg + cover + each + " Check these by eye.")
    tail = (f"; {r['unreadable']} could not be compared (an abbreviation or generic label ChemDraw writes as a "
            "pseudo-atom, or a key that cannot be computed)" if r["unreadable"] else "")
    pro = (f" {len(r['proton'])} drawn structure(s) differ from the pinned identity by PROTONATION only (same "
           f"skeleton, same stereo, another number of H+): {', '.join(r['proton'])}. The identity file and the "
           "drawing do not say the same charge state; fix whichever is not meant." if r["proton"] else "")
    if r["missing"] and strict and not r["unreadable"]:
        return "refuse", (head + f"{len(r['missing'])} pinned compound(s) are not in what ChemDraw reads from "
                          f"the drawing: {', '.join(r['missing'])}. ({r['same']} of {tot} agree; ChemDraw reads "
                          f"all {n_mol} molecule(s) on the page, all of them readable.)" + pro)
    if r["missing"]:
        if partial:
            level, body = "note", (f"{r['same']} of {tot} pinned compound(s) agree exactly with ChemDraw's "
                                   "reading" + ("" if pro else ", none contradicted"))
        else:
            level, body = "warn", (f"{r['same']} of {tot} pinned compound(s) agree exactly with ChemDraw's "
                                   f"reading; NOT found: {', '.join(r['missing'])}")
    else:
        level, body = "ok", (f"ChemDraw's own reading of the drawing is the pinned identity for {r['same']} of "
                             f"{tot} compound(s), compared by InChIKey")
        if r["unreadable"] and not r["same"] and not pro:
            level = "note"
    if pro:
        level = "warn"
    return level, head + body + tail + "." + pro + cover + each


# -- v47: how many witnesses. Since v43 a figure ships when ONE reader compared it (the gate refuses only
# when a reader refuses, or when none compared), and when ChemDraw's own reading failed -- error 727 on
# 17, 70 and 26 renders in a row -- the only sign was a "readback: NOT done" line among a dozen notes.
# The count is now a line of its own on every identity check, and a WARNING when ChemDraw's reading did
# not run at all.
LAST_IDENTITY = {}       # witness_summary() of the latest render() that checked an identity (for callers)


def witness_summary(field, expected, off_reading, per_structure=False):
    """Per pinned compound, how many of the two independent readers found it EXACTLY (by InChIKey):
    witness 1 = ChemDraw's own SMILES of the open drawing (`field`, as judged: per_structure_field()'s),
    witness 2 = RDKit's reading of the CDXML (`off_reading`, offline_read()'s).
    -> dict(level, line, total, both, rdkit_only, chemdraw_only, none, chemdraw_ran, why_chemdraw, why_rdkit).
    level: "ok" (two for every pinned compound) | "note" | "warn" (ChemDraw's reading did not run, or a
    pinned compound has no witness at all). A stereogenic axis is not in an InChIKey: axial_report says
    that part."""
    out = dict(level="note", line="", total=0, both=0, rdkit_only=0, chemdraw_only=0, none=0,
               chemdraw_ran=False, why_chemdraw="", why_rdkit="")
    field = field or ""
    m = re.match(r"SMILES:(\d+):(.*)$", field, re.S)
    out["chemdraw_ran"] = bool(m)
    if expected is None:
        out["line"] = ("identity witnesses: none -- no identity is pinned for this drawing (no --smiles, no "
                       "identity file), so no reader could compare it with anything")
        return out
    keyed = [i for i, (_, key) in enumerate(expected) if key is not None]
    out["total"] = tot = len(keyed)
    if not tot:
        out["line"] = ("identity witnesses: none -- no InChIKey could be computed for what is pinned, so no "
                       "reader could compare the drawing with it")
        out["level"] = "warn"
        return out
    cd, off = set(), set()
    if m:
        cd = set(readback_compare(m.group(2), expected)["same_idx"])
        n_mol, n = int(m.group(1)), len(readback_components(m.group(2)))
        if n < n_mol:
            out["why_chemdraw"] = (f"its SMILES of the whole page held {n} of the {n_mol} molecules (a page with "
                                   "reaction arrows is read as a reaction) and a reading one structure at a time "
                                   "was not available")
        elif len(cd) < tot:
            out["why_chemdraw"] = "it reads the other pinned compound(s) differently, or not at all (the readback line says how)"
    else:
        out["why_chemdraw"] = "its reading was NOT done: " + readback_not_done_reason(field, plain=False)
    if off_reading and off_reading.get("ok"):
        off = set(compare_keys(off_reading["keys"], expected, open_core=off_reading.get("open"))["same_idx"])
        if len(off) < tot:
            out["why_rdkit"] = ("it does not find the other pinned compound(s) as drawn, or cannot expand a label in "
                                "them (the offline readback line says how)")
    else:
        out["why_rdkit"] = "its reading was NOT done: " + str((off_reading or {}).get("why") or "no reading")
    out["both"] = sum(1 for i in keyed if i in cd and i in off)
    out["rdkit_only"] = sum(1 for i in keyed if i in off and i not in cd)
    out["chemdraw_only"] = sum(1 for i in keyed if i in cd and i not in off)
    out["none"] = tot - out["both"] - out["rdkit_only"] - out["chemdraw_only"]
    segs = ([f"2 of 2 for {out['both']}"] if out["both"] else [])
    segs += ([f"1 of 2 (RDKit only) for {out['rdkit_only']}"] if out["rdkit_only"] else [])
    segs += ([f"1 of 2 (ChemDraw only) for {out['chemdraw_only']}"] if out["chemdraw_only"] else [])
    segs += ([f"0 of 2 for {out['none']}"] if out["none"] else [])
    line = "identity witnesses: " + "; ".join(segs) + f" of the {tot} pinned compound(s)"
    if out["both"] == tot:
        out["level"] = "ok"
        line += (": ChemDraw's own SMILES of the open drawing" + (", read one structure at a time," if per_structure else "")
                 + " and RDKit's reading of the CDXML each find them, by InChIKey")
    else:
        short = out["rdkit_only"] + out["none"], out["chemdraw_only"] + out["none"]
        why = ([f"ChemDraw: {out['why_chemdraw']}"] if short[0] and out["why_chemdraw"] else [])
        why += ([f"RDKit: {out['why_rdkit']}"] if short[1] and out["why_rdkit"] else [])
        line += (" -- " + "; ".join(why) if why else "")
        if not m or out["none"]:
            out["level"] = "warn"
    if len(keyed) < len(expected):
        line += f". {len(expected) - len(keyed)} more pinned compound(s) have no computable InChIKey and are not counted"
    out["line"] = line
    return out


def _says_witnesses(text):
    """Does the output of an identity check SAY how many witnesses agreed? -> [(witnesses, compounds), ...]
    as printed, or None when it does not say. The selftests judge render()'s output with this."""
    m = re.search(r"identity witnesses: ([^\n]*)", text or "")
    if not m:
        return None
    return [(int(a), int(b)) for a, b in re.findall(r"(\d) of 2(?: \([^)]*\))? for (\d+)", m.group(1))] or None


# -- v47 selftest material for the read-back (cases 65, 73, 74). Hand-written CDXML, public molecules.
# L-alanine, hashed wedge to N (the case 65 fixture since v46).
_ST_ALA = (
    '<?xml version="1.0" encoding="UTF-8" ?>\n<CDXML><page id="1"><fragment id="2">'
    '<n id="3" p="100 100"/><n id="4" p="87.53 107.2"/><n id="5" p="112.47 107.2"/>'
    '<n id="6" p="100 85.6" Element="7" NumHydrogens="2"/><n id="7" p="112.47 121.6" Element="8"/>'
    '<n id="8" p="124.94 100" Element="8" NumHydrogens="1"/>'
    '<b id="9" B="3" E="6" Display="WedgedHashBegin"/><b id="10" B="3" E="4"/><b id="11" B="3" E="5"/>'
    '<b id="12" B="5" E="7" Order="2"/><b id="13" B="5" E="8"/></fragment></page></CDXML>\n')
# Two reaction rows: ethanol -> acetaldehyde; L-alanine -> pyruvic acid. Smallest distance from the page
# corner 40.0 pt (x), 54.0 pt (y).
_ST_TWO_ROWS = (
    '<?xml version="1.0" encoding="UTF-8" ?>\n<CDXML><page id="1">'
    '<fragment id="10"><n id="11" p="40 64"/><n id="12" p="52.47 56.8"/>'
    '<n id="13" p="64.94 64" Element="8" NumHydrogens="1"/><b id="14" B="11" E="12"/><b id="15" B="12" E="13"/></fragment>'
    '<fragment id="20"><n id="21" p="145 64"/><n id="22" p="157.47 56.8"/><n id="23" p="169.94 64" Element="8"/>'
    '<b id="24" B="21" E="22"/><b id="25" B="22" E="23" Order="2"/></fragment>'
    '<arrow id="30" BoundingBox="80 54 130 66" FillType="None" ArrowheadHead="Full" ArrowheadType="Solid" '
    'HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250" Head3D="130 60 0" Tail3D="80 60 0"/>'
    '<fragment id="40"><n id="41" p="53 150"/><n id="42" p="40.53 157.2"/><n id="43" p="65.47 157.2"/>'
    '<n id="44" p="53 135.6" Element="7" NumHydrogens="2"/><n id="45" p="65.47 171.6" Element="8"/>'
    '<n id="46" p="77.94 150" Element="8" NumHydrogens="1"/>'
    '<b id="47" B="41" E="44" Display="WedgedHashBegin"/><b id="48" B="41" E="42"/><b id="49" B="41" E="43"/>'
    '<b id="50" B="43" E="45" Order="2"/><b id="51" B="43" E="46"/></fragment>'
    '<fragment id="60"><n id="61" p="150 157.2"/><n id="62" p="162.47 150"/><n id="63" p="162.47 135.6" Element="8"/>'
    '<n id="64" p="174.94 157.2"/><n id="65" p="174.94 171.6" Element="8"/>'
    '<n id="66" p="187.41 150" Element="8" NumHydrogens="1"/>'
    '<b id="67" B="61" E="62"/><b id="68" B="62" E="63" Order="2"/><b id="69" B="62" E="64"/>'
    '<b id="70" B="64" E="65" Order="2"/><b id="71" B="64" E="66"/></fragment>'
    '<arrow id="80" BoundingBox="92 146 138 158" FillType="None" ArrowheadHead="Full" ArrowheadType="Solid" '
    'HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250" Head3D="138 152 0" Tail3D="92 152 0"/>'
    '</page></CDXML>\n')
_ST_TWO_ROWS_PINNED = "CCO.CC=O.C[C@H](N)C(=O)O.CC(=O)C(=O)O"
# What ChemDraw 22.0.0.22 answered for _ST_TWO_ROWS through the v47 production script (measured 2026-12-13):
# its SMILES of the whole page is the first row only; one structure at a time it reads all four.
_ST_TWO_ROWS_ANSWER = ("SMILES:4:CCO>>CC=O\nEACH:18: 3@25/42/90/82=CCO 3@130/42/187/83=CC=O "
                       "6@26/118/103/190=C[C@@H](C(O)=O)N 6@135/117/212/190=CC(C(O)=O)=O")
_ST_727 = "ERR:727 (command selectAll); 727 (Edit menu); 0 of 18 atoms selected"


def _selftest_witnesses(d, n, fails):
    """Cases 73-74 (v47): error 727 in words, the reading one structure at a time, and the witness count every
    identity check prints. No ChemDraw: its answers here are the ones recorded live; case 74 runs render()
    end to end with ChemDraw's side stubbed. -> n."""
    import contextlib, io, json, struct, zlib
    if _identity_key("CCO") is None:
        print("  [SKIP] 73-74: no InChIKey provider here")
        return n
    exp4 = expected_identities(smiles=_ST_TWO_ROWS_PINNED)
    exp_d = expected_identities(smiles=_ST_TWO_ROWS_PINNED.replace("[C@H]", "[C@@H]"))      # D-alanine pinned
    two = os.path.join(d, "two73.cdxml")
    open(two, "w").write(_ST_TWO_ROWS)
    off4 = offline_read(two)
    if not off4["ok"]:
        print(f"  [SKIP] 73-74: {off4['why']}")
        return n
    # 73a: error 727 is said in words, with what was selected; another error number gets no such sentence
    n += 1
    lv, msg = readback_verdict(_ST_727, exp4, "t")
    if lv != "note" or "NOT done" not in msg or "'not available'" not in msg or "0 of 18 atoms" not in msg:
        fails.append(f"73a: error 727 is not explained: {lv} {msg[:160]}")
    n += 1
    if any("'not available'" in readback_verdict(f, exp4, "t")[1] for f in ("ERR:-1728", "ERR:-17270", "SKIP:front")):
        fails.append("73a control: an error that is not 727 gets the 727 explanation")
    # 73b: ChemDraw's SMILES of the two-row page holds 2 of its 4 molecules; one structure at a time, all 4
    fld, each = per_structure_field(_ST_TWO_ROWS_ANSWER)
    main = split_readback_field(_ST_TWO_ROWS_ANSWER)[0]
    lv, msg = readback_verdict(fld, exp4, "t", per_structure=each)
    n += 1
    if not each or lv != "ok" or "4 of 4" not in msg or "on its own" not in msg:
        fails.append(f"73b: the per-structure reading of the two-row page: used={each} {lv} {msg[:160]}")
    n += 1
    lv0, msg0 = readback_verdict(main, exp4, "t")
    if lv0 != "note" or "2 of 4" not in msg0 or "NOT compared" not in msg0:
        fails.append(f"73b: the whole-page SMILES alone should compare 2 of the 4: {lv0} {msg0[:160]}")
    # control: a per-structure reading that does not cover the page is never used -- the atoms do not add
    # up, a structure was visited twice (same box), one is missing, one gave no SMILES
    n += 1
    bad = [_ST_TWO_ROWS_ANSWER.replace("EACH:18:", "EACH:19:"),
           _ST_TWO_ROWS_ANSWER.replace("3@130/42/187/83=", "3@25/42/90/82="),
           _ST_TWO_ROWS_ANSWER.rsplit(" ", 1)[0],
           _ST_TWO_ROWS_ANSWER.replace("6@26/118/103/190=C[C@@H](C(O)=O)N", "6@26/118/103/190=")]
    used = [per_structure_field(b)[1] for b in bad]
    if any(used) or any(b == _ST_TWO_ROWS_ANSWER for b in bad):
        fails.append(f"73b control: an incomplete per-structure reading was used: {used}")
    # the other enantiomer pinned: said (ChemDraw's whole-page SMILES never held alanine), and never a
    # refusal on a page ChemDraw did not read whole; control: judged as a whole-page reading it refuses
    n += 1
    lv_d, msg_d = readback_verdict(fld, exp_d, "t", per_structure=each)
    msg_d0 = readback_verdict(main, exp_d, "t")[1]
    if lv_d != "warn" or "DIFFERENT STEREOISOMER" not in msg_d or "DIFFERENT STEREOISOMER" in msg_d0:
        fails.append(f"73b: D-alanine pinned, L drawn, read per structure: {lv_d} {msg_d[:160]} | whole page: {msg_d0[:80]}")
    n += 1
    if readback_verdict(fld, exp_d, "t")[0] != "refuse":
        fails.append("73b control: the same reading judged as a whole-page reading does not refuse D-alanine")
    # 73c: the witness count
    w2 = witness_summary(fld, exp4, off4, per_structure=each)
    w1 = witness_summary(_ST_727, exp4, off4)
    w0 = witness_summary(main, exp4, off4)
    n += 1
    if (w2["level"], w2["both"], _says_witnesses(w2["line"])) != ("ok", 4, [(2, 4)]):
        fails.append(f"73c: two readers, four compounds: {w2['level']} {w2['line'][:160]}")
    n += 1
    if ((w1["level"], w1["rdkit_only"], w1["chemdraw_ran"], _says_witnesses(w1["line"])) != ("warn", 4, False, [(1, 4)])
            or "RDKit only" not in w1["line"] or "727" not in w1["line"]):
        fails.append(f"73c: ChemDraw's reading failed with 727: {w1['level']} {w1['line'][:200]}")
    n += 1
    if (w0["level"], w0["both"], w0["rdkit_only"], _says_witnesses(w0["line"])) != ("note", 2, 2, [(2, 2), (1, 2)]):
        fails.append(f"73c: the whole-page SMILES alone: {w0['level']} {w0['line'][:200]}")
    n += 1
    wn = witness_summary(_ST_727, exp4, dict(ok=False, why="no RDKit"))
    if (wn["level"], wn["none"], _says_witnesses(wn["line"])) != ("warn", 4, [(0, 4)]):
        fails.append(f"73c: no reader at all: {wn['level']} {wn['line'][:200]}")
    n += 1
    if "none" not in witness_summary("SMILES:1:CCO", None, off4)["line"]:
        fails.append("73c: nothing pinned is not said")
    # control: what v46 printed for the 727 case -- the two readers' lines, no count -- does not pass
    n += 1
    if _says_witnesses(readback_verdict(_ST_727, exp4, "t")[1] + "\n" + offline_verdict(off4, exp4, "t")[1]) is not None:
        fails.append("73c control: two reader lines without a count pass the 'says how many witnesses' check")
    # 74: END TO END. render() on L-alanine with ChemDraw's side stubbed: the stub writes the PNG and the
    # saved CDXML and answers the read-back field under test. The figure ships on RDKit's reading alone
    # (v43 gate), and the output must SAY that it is one witness, as a WARNING, to a quiet caller too.
    g = globals()
    keep = (g["chemdraw_available"], g["_applescript"], g["_ChemDrawLock"], subprocess.run, g["witness_summary"])
    ala, idf = os.path.join(d, "ala74.cdxml"), os.path.join(d, "ala74.identity.json")
    open(ala, "w").write(_ST_ALA)
    with open(idf, "w") as f:
        json.dump({"compounds": [{"name": "L-alanine", "canonical_smiles": "C[C@H](N)C(=O)O"}]}, f)
    answer = {"rb": ""}

    def png_bytes():                 # 16 x 16, opaque black: a raster that decodes and is not blank
        def chunk(tag, body):
            return struct.pack(">I", len(body)) + tag + body + struct.pack(">I", zlib.crc32(tag + body) & 0xFFFFFFFF)
        rows = b"".join(b"\x00" + b"\x00\x00\x00\xff" * 16 for _ in range(16))
        return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", 16, 16, 8, 6, 0, 0, 0))
                + chunk(b"IDAT", zlib.compress(rows)) + chunk(b"IEND", b""))

    def fake_run(argv, *a, **k):
        if list(argv[:2]) != ["osascript", "-e"]:
            return keep[3](argv, *a, **k)
        spec = json.loads(argv[2])
        for pth, _ in spec["saves"]:
            with open(pth, "wb") as fh:
                fh.write(png_bytes())
        if spec["back"]:
            shutil.copy(spec["doc"], spec["back"])
        return subprocess.CompletedProcess(argv, 0, stderr="", stdout="\t".join(
            [os.path.basename(spec["doc"]), "0", "0", "0", answer["rb"]]) + "\n")

    class _NoLock:
        def __init__(self, *a, **k):
            pass

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

    def run74(rb, verbose=True, src=ala, pinned=idf):
        answer["rb"] = rb
        so, se, status = io.StringIO(), io.StringIO(), "shipped"
        try:
            with contextlib.redirect_stdout(so), contextlib.redirect_stderr(se):
                render(cdxml_in=src, identity=pinned, out=os.path.join(d, "o74.png"), clean=False, verbose=verbose)
        except SystemExit as ex:
            status = "exit: " + str(ex)[:200]
        return status, so.getvalue(), se.getvalue()
    try:
        g["chemdraw_available"] = lambda: (True, "stub")
        g["_applescript"] = lambda doc, saves, *a, **k: json.dumps(dict(doc=doc, saves=saves, back=k.get("cdxml_out")))
        g["_ChemDrawLock"] = _NoLock
        subprocess.run = fake_run
        st, so, se = run74("ERR:727 (command selectAll); 727 (Edit menu); 0 of 6 atoms selected")
        n += 1
        if (st != "shipped" or _says_witnesses(so + se) != [(1, 1)] or "WARNING: identity witnesses" not in se
                or "RDKit only" not in se or LAST_IDENTITY.get("rdkit_only") != 1):
            fails.append(f"74: ChemDraw's reading failed with 727 and render() did not say 'one witness': {st} | "
                         f"{se.strip()[-200:]!r}")
        st, so, se = run74("SMILES:1:C[C@@H](C(O)=O)N")
        n += 1
        if st != "shipped" or _says_witnesses(so) != [(2, 1)] or "identity witnesses" in se:
            fails.append(f"74: both readers agree and render() does not print '2 of 2': {st} | {so.strip()[-200:]!r}")
        st, so, se = run74("ERR:727 (command selectAll); 727 (Edit menu); 0 of 6 atoms selected", verbose=False)
        n += 1
        if st != "shipped" or _says_witnesses(se) != [(1, 1)]:
            fails.append(f"74: a quiet caller (verbose=False) is not told that ChemDraw's reading is missing: {se[-200:]!r}")
        # the two-row page: render() judges the reading one structure at a time, and says two witnesses for
        # all four (on the whole-page SMILES alone it is two for 2 and one for 2: the 73c case above)
        two_id = os.path.join(d, "two74.identity.json")
        with open(two_id, "w") as f:
            json.dump({"compounds": [{"name": f"compound {i + 1}", "canonical_smiles": smi}
                                     for i, smi in enumerate(_ST_TWO_ROWS_PINNED.split("."))]}, f)
        st, so, se = run74(_ST_TWO_ROWS_ANSWER, src=two, pinned=two_id)
        n += 1
        if st != "shipped" or _says_witnesses(so) != [(2, 4)] or "on its own" not in so:
            fails.append(f"74: the two-row page through render(): {st} | {(so + se).strip()[-300:]!r}")
        # MUTATION CONTROL: v46's behaviour -- no witness line -- must fail the same check
        g["witness_summary"] = lambda *a, **k: dict(level="note", line="", rdkit_only=0)
        st, so, se = run74("ERR:727 (command selectAll); 727 (Edit menu); 0 of 6 atoms selected")
        n += 1
        if st != "shipped" or _says_witnesses(so + se) is not None:
            fails.append("74 control: with the witness line removed (v46) the check still passes; it proves nothing")
    finally:
        (g["chemdraw_available"], g["_applescript"], g["_ChemDrawLock"], subprocess.run, g["witness_summary"]) = keep
    return n


def _selftest_live_readback(d, n, fails, ok):
    """Case 65 (LIVE, only when ChemDraw is here; 2 round-trips): the production read-back script on
    hand-written public molecules must bring back ChemDraw's own reading, so that an identity check has
    TWO witnesses. Through v45 the first of these answered ERR:727. -> n."""
    if not ok or _identity_key("C[C@H](N)C(=O)O") is None:
        return n

    def live(tag, text):
        src = os.path.join(d, DOC_PREFIX + f"selftest{tag}-{os.getpid()}.cdxml")
        open(src, "w").write(text)
        try:
            with _ChemDrawLock():
                r = subprocess.run(["osascript", "-e", _applescript(src, [(os.path.join(d, f"o{tag}.png"), "PNG")],
                                                                    clean=False, timeout=120)],
                                   capture_output=True, text=True, timeout=300)
        except (SystemExit, subprocess.TimeoutExpired) as ex:
            print(f"  [SKIP] 65: ChemDraw could not be reached for the live readback ({str(ex)[:120]})")
            return src, None, ""
        f = (r.stdout or "").rstrip("\n").split("\t")
        field = f[4] if len(f) > 4 else ""
        if r.returncode != 0 and not field and re.search(r"\((-1712|-600|-609|-1743)\)", r.stderr or ""):
            # ChemDraw did not answer at all (-1712: hung, behind a dialog, or -- measured 2026-12-13 --
            # the display is off / the screen locked: `open` then opens the document and never replies;
            # 6 of 6 opens with the display off, 0 of 7 with it on).
            # That is not the readback route failing, and is said, not counted.
            print("  [SKIP] 65: ChemDraw gave no answer to the live readback: "
                  + ((r.stderr or "").strip()[-160:] or "no output"))
            return src, None, ""
        if field.startswith("SKIP:front"):
            print("  [SKIP] 65: another ChemDraw document came to the front during the live readback")
            return src, None, ""
        return src, field, (r.stderr or "").strip()

    # 65: L-alanine (hashed wedge to N) must agree with L-Ala and REFUSE D-Ala
    src48, field48, err48 = live("48", _ST_ALA)
    if field48 is None:
        return n                     # no answer: the second document is not sent either
    exp_l = expected_identities(smiles="C[C@H](N)C(=O)O")
    n += 1
    lv_l, m_l = readback_verdict(field48, exp_l, "t")
    lv_d, m_d = readback_verdict(field48, expected_identities(smiles="C[C@@H](N)C(=O)O"), "t")
    if lv_l != "ok" or lv_d != "refuse" or "DIFFERENT STEREOISOMER" not in m_d:
        fails.append(f"65: live readback of L-alanine: ChemDraw answered {field48!r} "
                     f"(osascript: {err48[:80]!r}); vs L-Ala {lv_l}, vs D-Ala {lv_d}. {m_l[:400]}")
    # 65b (v47): ... and that makes two witnesses
    n += 1
    w48 = witness_summary(field48, exp_l, offline_read(src48))
    if (w48["level"], w48["both"]) != ("ok", 1):
        fails.append(f"65b: live, L-alanine does not have two witnesses: {w48['line'][:400]}")
    print("  65 live, one structure: " + w48["line"][:110])
    # 65c (v47, the second round-trip): two reaction rows. ChemDraw's SMILES of the page is short (2 of 4
    # when measured); read one structure at a time, all four pinned compounds have two witnesses.
    src49, field49, err49 = live("49", _ST_TWO_ROWS)
    if field49 is None:
        return n
    exp4 = expected_identities(smiles=_ST_TWO_ROWS_PINNED)
    fld, each = per_structure_field(field49)
    each49 = split_readback_field(field49)[1]
    lv49, m49 = readback_verdict(fld, exp4, "t", per_structure=each)
    w49 = witness_summary(fld, exp4, offline_read(src49), per_structure=each)
    n += 1
    if (lv49 != "ok" or w49["both"] != 4 or not each49 or len(each49["items"]) != 4
            or sum(a for a, _ in each49["items"]) != each49["atoms_all"]):
        fails.append(f"65c: live, the two-row page: ChemDraw answered {field49!r} (osascript: {err49[:80]!r}); "
                     f"{lv49}; {w49['line'][:300]}")
    n += 1
    exp_d4 = expected_identities(smiles=_ST_TWO_ROWS_PINNED.replace("[C@H]", "[C@@H]"))
    if readback_verdict(fld, exp_d4, "t", per_structure=each)[0] not in ("warn", "refuse"):
        fails.append("65c control: live, D-alanine pinned is not held against ChemDraw's reading of the L drawing")
    print(f"  65 live, two reaction rows ({'one structure at a time' if each else 'whole-page SMILES'}): "
          + w49["line"][:110])
    return n


# -- v43: the offline reader. The same question as the readback above -- is the drawing the pinned
# identity? -- asked of the CDXML FILE, by a program that needs nothing from ChemDraw's window.
# Why a second reader (measured 2026-12-08, CHANGELOG v43):
#   * the ChemDraw readback goes through the Edit menu, and that menu can be disabled: one afternoon
#     every render answered error 727 ("This menu item is not available"), 17 figures of 17, L-alanine
#     included, and the gate printed "NOT done" and shipped each of them;
#   * on a page with reaction arrows ChemDraw returns only some of the molecules;
#   * the layout engine drew an in-ring E double bond as Z in 2 of 238 structures (18- and 21-membered
#     rings). stereo_gate reads the SMILES, not the drawing, so nothing but a reading of the drawing
#     can see that.
def cdxml_top_fragments(path):
    """How many structures the page holds: <fragment> elements that are not the inside of a node
    (a condensed label / nickname is a <fragment> nested in an <n>, and is not a structure)."""
    import xml.etree.ElementTree as ET
    root = ET.parse(path).getroot()
    n = 0
    def walk(el, in_node):
        nonlocal n
        for ch in el:
            if ch.tag == "fragment" and not in_node:
                n += 1
            walk(ch, in_node or ch.tag in ("n", "fragment"))
    walk(root, False)
    return n


def offline_read(path):
    """-> dict(ok, why, n_frag, keys, open, axes). keys: one InChIKey (or None) per molecule RDKit reads from
    the CDXML; open: one entry per key -- None, or (InChI, macrocycle atoms) of a drawn tetrapyrrole (v46,
    compare_keys' open_core); axes: one entry per key -- None, or dict(mol, atoms, axes) with the stereogenic
    axes of that molecule and the configuration its wedges give them (see drawn_axes). Nothing here talks to
    ChemDraw."""
    out = dict(ok=False, why="", n_frag=0, keys=[], open=[], axes=[])
    try:
        from rdkit import Chem, rdBase
        from rdkit.Chem import inchi
    except Exception as ex:
        out["why"] = f"this interpreter has no RDKit ({ex.__class__.__name__})"
        return out
    try:
        out["n_frag"] = cdxml_top_fragments(path)
        with rdBase.BlockLogs():
            mols = list(Chem.MolsFromCDXMLFile(path, sanitize=False, removeHs=False))
    except Exception as ex:
        out["why"] = f"the CDXML could not be read ({ex})"
        return out
    def axes_of(mm, frag, mm0, dax):
        if mm0 is None:
            return None
        orig = frozenset(mm.GetAtomWithIdx(i).GetIntProp("_axo") for i in frag)
        return dict(mol=mm0, atoms=orig, axes=[ax for ax in dax if set(ax["atoms"]) <= orig])
    for m in mols:
        key, open_entry, ax_entry = None, None, None
        try:
            with rdBase.BlockLogs():
                # an atom with no element is a label RDKit could not expand (R group, nickname): the
                # structure is then "not readable", never "a different molecule"
                if m is not None and m.GetNumAtoms() and all(a.GetAtomicNum() > 0 for a in m.GetAtoms()):
                    mm = Chem.Mol(m)
                    Chem.SanitizeMol(mm)
                    # the axes, on the drawing as read (an H drawn as an atom may carry an allene's wedge)
                    try:
                        mm0 = Chem.Mol(mm)
                        dax = drawn_axes(mm0)
                    except Exception:
                        mm0, dax = None, []
                    for a in mm.GetAtoms():
                        a.SetIntProp("_axo", a.GetIdx())
                    mm = Chem.RemoveHs(mm)
                    Chem.AssignChiralTypesFromBondDirs(mm)      # the wedges as drawn
                    Chem.AssignStereochemistry(mm, cleanIt=True, force=True)
                    # v45: one drawn fragment may hold several species -- a salt as sold (drug + Na+, a
                    # phosphate counter-ion), a metal and its ligand. The SMILES side is split at "." and
                    # was compared piece by piece with ONE key for the whole drawing: 9 of 956 textbook
                    # compounds read as "missing", every one a salt, a mixture or a metal complex
                    # (measured 2026-12-12). The reading is split the same way.
                    parts = Chem.GetMolFrags(mm, asMols=True, sanitizeFrags=False)
                    if len(parts) > 1:
                        rows = [(_note_inchi(part), _tetrapyrrole_inchi_core(part), axes_of(mm, frag, mm0, dax))
                                for part, frag in zip(parts, Chem.GetMolFrags(mm))]
                        for k_, o_, a_ in rows:                 # the three lists stay one entry per key
                            out["keys"].append(k_)
                            out["open"].append(o_)
                            out["axes"].append(a_)
                        continue
                    key = _note_inchi(mm)
                    open_entry = _tetrapyrrole_inchi_core(mm)
                    ax_entry = axes_of(mm, range(mm.GetNumAtoms()), mm0, dax)
        except Exception:
            key, open_entry, ax_entry = None, None, None
        out["keys"].append(key)
        out["open"].append(open_entry)
        out["axes"].append(ax_entry)
    out["ok"] = True
    return out


_INDIGO_READER = r"""
import sys, json
from indigo import Indigo
from indigo.inchi import IndigoInchi
ind = Indigo(); ii = IndigoInchi(ind)
keys = []
try:
    mol = ind.loadMoleculeFromFile(sys.argv[1])
    for c in mol.iterateComponents():
        try:
            keys.append(ii.getInchiKey(ii.getInchi(c.clone())))
        except Exception:
            keys.append(None)
    print(json.dumps({"ok": True, "keys": keys}))
except Exception as ex:
    print(json.dumps({"ok": False, "why": str(ex)[:200], "keys": []}))
"""


def indigo_read(path):
    """A THIRD reading of a CDXML: Indigo's own perception of the drawing and Indigo's own InChI --
    no RDKit, no ChemDraw. -> dict(ok, why, keys). Used only to settle a disagreement between the
    other two readers; it runs in the Indigo interpreter smi2img already uses."""
    import json
    try:
        import smi2img
        py = smi2img.INDIGO_PY
    except Exception:
        py = resolve("CHEM_INDIGO_PY", ".indigovenv", "bin", "python")
    if not os.path.exists(py):
        return dict(ok=False, why="no Indigo interpreter", keys=[])
    r = subprocess.run([py, "-c", _INDIGO_READER, path], capture_output=True, text=True)
    try:
        return json.loads(r.stdout.strip().splitlines()[-1])
    except Exception:
        return dict(ok=False, why=(r.stderr or "no answer")[-200:], keys=[])


# Measured ways in which ChemDraw's SMILES of a drawing differs from what RDKit AND Indigo read in the
# file ChemDraw saved (stereo only; same skeleton). Said with every settled dispute, so the warning
# names what to look at.
_CD_STEREO_DISPUTES = (
    "Measured ways ChemDraw's SMILES differs from such a drawing: it leaves out the E/Z of double bonds "
    "inside large rings (v43); it marks one wedged stereocentre 'unspecified' in its own file (vitamin "
    "B12, eribulin, 2026-12-12; in both the wedge is about 50 degrees from another bond at that atom), "
    "and in the corrin of vitamin B12 it also reads the next centre (C18) as the other configuration "
    "although that one is drawn at a clean trigonal geometry -- check both; "
    "it reads a configuration into a bridged ring system drawn in perspective without wedges, which "
    "the pinned identity leaves unspecified (borneol). Look at the stereocentres and ring double bonds "
    "of the figure once.")


def _two_of_three(cd_text, third_keys, expected):
    """-> (settled, n_indigo_unread). Every pinned compound is read EXACTLY as pinned by ChemDraw or
    by Indigo (one drawn structure per pinned compound), and Indigo calls nothing another stereoisomer.
    Only called when RDKit already reads every pinned compound as pinned, so `settled` means that
    each pinned compound has two of the three readers behind it."""
    import collections
    cd_pool = collections.Counter(k for k in (_identity_key(c) for c in readback_components(cd_text)) if k)
    ind_pool = collections.Counter(k for k in third_keys if k)
    if not ind_pool or compare_keys(third_keys, expected)["stereo"]:
        return False, 0
    # Per pinned KEY, not per drawn copy: the pools cannot say which drawn copy each reader read. With
    # A pinned twice, ChemDraw reading A + A' and Indigo [A, None], Indigo's A may be the copy ChemDraw
    # already agrees with, and the disputed copy would have RDKit alone behind it. So a key ChemDraw
    # does not read on every pinned copy must be read by Indigo on every pinned copy.
    for key, need in collections.Counter(k for _, k in expected).items():
        if key is None:
            return False, 0
        if cd_pool[key] >= need or ind_pool[key] >= need:
            continue
        return False, 0
    return True, sum(1 for k in third_keys if not k)


def settle_readers(rb_level, rb_msg, off_level, off_msg, off_compared, saved_cdxml, expected, cd_text=None,
                   off_keys=None, off_key_level=None):
    """ChemDraw's reading refuses, the offline reading of the SAME document says every pinned compound
    is drawn as pinned. One of the two is wrong about the drawing; ask a third. -> (rb_level, rb_msg).

    Why this exists (measured 2026-12-08, CHANGELOG v43): ChemDraw 22's SMILES of a large ring does
    not carry the E/Z of its ring double bonds -- 0 bond-direction marks where the pinned SMILES has
    6 -- so the key computed from ChemDraw's SMILES is that of an UNSPECIFIED double bond and the
    v41 gate called a right drawing "a different stereoisomer" (2 of 6 macrocycles). RDKit and
    Indigo, reading the saved CDXML independently, both found the pinned structure.

    e727 (2026-12-12): `cd_text` (ChemDraw's SMILES) lets the third reader be asked about the
    compound(s) ChemDraw DISPUTES rather than about every piece of the page. Measured on vitamin B12
    and coenzyme B12 (corrin + cyanide / 5'-deoxyadenosyl + Co3+): ChemDraw's SMILES leaves one corrin
    stereocentre unspecified and inverts a neighbouring one; RDKit and Indigo both read the corrin
    exactly as pinned, but Indigo writes no InChIKey for the carbanion ([C-]#N, [CH2-]), which
    ChemDraw and RDKit both read as pinned -- and the whole-page test above then refused both.

    `off_key_level` (v46): the offline verdict on the InChIKeys alone, without the axial part. An unpinned
    hindered axis makes the offline verdict "warn" (AXIS NOT CHECKED) although every key agrees; that warning
    still stands, but it must not keep the third reader from being asked (through the first v46 draft a
    macrocycle with such an axis went from warn to refuse)."""
    off_ok = off_level == "ok" or (off_level == "warn" and off_key_level == "ok")
    # v45b: an isotope-only disagreement was worded as a stereoisomer until v45b and came here; it still does
    if not (rb_level == "refuse" and any(w in (rb_msg or "") for w in ("DIFFERENT STEREOISOMER", "DIFFERENT ISOTOPOLOGUE"))
            and off_ok and off_compared and expected):
        return rb_level, rb_msg
    third = indigo_read(saved_cdxml)
    # v46: or Indigo reads the very structures RDKit read, and RDKit's reading was accepted because a
    # tetrapyrrole drawing fixes macrocycle double-bond geometry the SMILES leaves open (a SMILES that gives
    # SOME of those parities: ChemDraw's own SMILES gives none of them, so its key is not the pinned one)
    same_as_offline = bool(off_keys) and sorted(k for k in third.get("keys", []) if k) == sorted(k for k in off_keys if k)
    if third.get("ok") and (compare_keys(third["keys"], expected)["status"] == "same" or same_as_offline):
        if "DIFFERENT STEREOISOMER" not in rb_msg:
            return "warn", (rb_msg + " -- NOT counted as a refusal: two independent readings of the document "
                            "ChemDraw saved (RDKit, Indigo) both find every pinned compound drawn as pinned, "
                            "isotopic labels included. Look at the isotope labels in the figure once.")
        return "warn", (rb_msg + " -- NOT counted as a refusal: two independent readings of the document "
                        "ChemDraw saved (RDKit, Indigo) both find every pinned compound drawn as pinned. "
                        + _CD_STEREO_DISPUTES)
    settled, n_unread = (_two_of_three(cd_text, third["keys"], expected) if third.get("ok") and cd_text
                         else (False, 0))
    if settled:
        return "warn", (rb_msg + " -- NOT counted as a refusal: RDKit and Indigo, reading the document ChemDraw "
                        "saved independently, both find the disputed compound(s) drawn exactly as pinned"
                        + (f"; Indigo could not key {n_unread} piece(s), and each pinned compound Indigo did "
                           "not confirm is confirmed by ChemDraw and RDKit" if n_unread else "")
                        + ". Every pinned compound has two of the three readers behind it. " + _CD_STEREO_DISPUTES)
    return rb_level, (rb_msg + " (The offline reading of the same document disagrees with ChemDraw's; a third "
                      "reading by Indigo " + ("did not settle it in the drawing's favour" if third.get("ok")
                                              else "was not available: " + str(third.get("why"))) + ".)")


def offline_verdict(reading, expected, source, what="the CDXML ChemDraw saved"):
    """-> (level, message, compared). `compared` is True only when the offline reader READ the page
    and there was an identity to hold it against -- the one thing the gate may count as a check."""
    head = f"offline readback ({source}): "
    if not reading["ok"]:
        return "note", "offline readback: NOT done -- " + reading["why"] + ".", False
    n_frag, keys = reading["n_frag"], reading["keys"]
    n_key = sum(1 for k in keys if k)
    if expected is None:
        drawn_ax = [ax for e in (reading.get("axes") or []) if e for ax in e["axes"]]
        return "note", (f"offline readback: RDKit reads {n_key} of the {n_frag} structure(s) in {what}; no "
                        "identity file to compare them with"
                        + (f". The drawing has {len(drawn_ax)} stereogenic axis/axes ("
                           + "; ".join(f"{_axis_where(ax, 'the drawing')}, drawn " + (ax['config'] if ax['config'] in ('P', 'M')
                                                                        else 'without a readable wedge')
                                       for ax in drawn_ax)
                           + "): an InChIKey would not hold them either" if drawn_ax else "")), False
    if not keys:
        return "note", head + f"NOT comparable -- RDKit reads no molecule from {what}.", False
    r = compare_keys(keys, expected, axes=reading.get("axes"), open_core=reading.get("open"))
    ax_level, ax_text = axial_report(r.get("axial"))
    ax_text = (" " + ax_text) if ax_text else ""
    tot = len(expected)
    unread_drawn = sum(1 for k in keys if k is None) + max(0, n_frag - len(keys))
    whole = unread_drawn == 0
    cover = ("" if whole else f" {unread_drawn} of the {max(n_frag, len(keys))} drawn structure(s) carry an "
             "abbreviation, an R group or a label RDKit cannot expand, and are NOT compared.")
    if r["stereo"] or r["status"] == "isotope":
        msg = (head + _another_species(r, a="are a") + f" ({r['same']} of {tot} agree). The reading is of the "
               "drawing's own atoms, " + ("bonds and wedges, so this is what a reader of the figure gets -- for a "
               "double bond inside a large ring, check E/Z first." if r["stereo"] else "isotope labels and "
               "bonds, so this is what a reader of the figure gets -- check that each label (13C, D, 15N, 18O) "
               "is drawn, and on the atom it is meant for."))
        return ("refuse" if whole else "warn"), msg + ax_text + cover, True
    pro = (f" {len(r['proton'])} drawn structure(s) differ from the pinned identity by PROTONATION only: "
           f"{', '.join(r['proton'])}." if r["proton"] else "")
    miss = (f"{len(r['missing'])} pinned compound(s) are not among the structures drawn: "
            f"{', '.join(r['missing'])} ({r['same']} of {tot} agree)." if r["missing"] else "")
    if r["status"] == "stereo":                         # every key agrees; a pinned axis does not
        # (a compound missing as well is said too: the axial finding takes the status, not the report;
        # likewise an isotopologue)
        iso = (" " + _another_species(r, a="are a") + ".") if r.get("isotope") else ""
        return (("refuse" if whole else "warn"), head + ax_text.strip() + iso + (" " + miss if miss else "") + pro
                + cover, True)
    if r["missing"]:
        return ("refuse" if whole else "warn"), head + miss + pro + ax_text + cover, True
    level = "warn" if pro or ax_level == "warn" else "ok" if r["same"] else "note"
    oc = (f" {len(r['open_core'])} of them fix the double-bond geometry inside a tetrapyrrole macrocycle, which "
          "the SMILES leaves open (the one geometry the closed ring allows); every parity the SMILES gives agrees."
          if r.get("open_core") else "")
    return level, (head + f"all {n_frag} structure(s) of {what} read without ChemDraw's window; "
                   f"{r['same']} of {tot} pinned compound(s) are drawn as pinned, compared by InChIKey."
                   + oc + pro + ax_text + cover), bool(r["same"] or r["proton"])


# -- axial chirality: the stereo element the InChIKey does not hold --------------------------------
# A hindered biaryl (gossypol, BINOL, colchicine's A/C rings) or an allene (fucoxanthin) and its mirror
# image get ONE standard InChIKey: InChI has no layer for an atropisomer, and an allene's configuration
# never reaches it through RDKit, which keeps no allene stereo (measured 2026-12-12: penta-2,3-diene drawn
# with a wedge, its mirror image and the plain drawing -- one key for all three through RDKit; three keys
# when the InChI library reads the MOL file itself). compare_keys therefore calls a drawing of the wrong
# atropisomer "same". Here the axis is found in the graph, its configuration is read from the drawing's
# wedges and from the expectation -- a CXSMILES that carries the atropisomer, an allene written with @/@@
# on its central atom, or an "axial" declaration in the identity file -- and compared. An axis nobody
# pinned is reported as NOT checked; it is never passed in silence.
AXIS_MIN_ORTHO = 3   # substituted ortho positions (a fused ring counts) for a biaryl to be configurationally stable
AXIS_MIN_RING = 7    # a biaryl bond inside a smaller ring (fluorene, a 6-ring lactone as in ellagic acid) is no axis
# v46: RDKit perceives no atropisomer from a wedge on a biaryl bond inside a 7-membered ring (colchicine's
# A/C axis; measured 2026-12-12 on dibenzo 7-, 8- and 9-rings and an open chain: '?' for the 7-ring only),
# and a CXSMILES wU/wD on it is dropped. Its configuration is read from the drawing's wedges by the torsion
# of the higher-ranked ortho atoms (_biaryl_config_torsion), and it cannot be pinned through a SMILES.
AXIS_UNPINNABLE_RING = 7
_SMI_TOKEN = re.compile(r"(\[[^\]]+\])|(Br|Cl|B|C|N|O|P|S|F|I|b|c|n|o|p|s|\*)|(%\d\d|\d)|([-=#$:/\\.~])|(\()|(\))")


class PinnedComponent(tuple):
    """One pinned component as expected_identities returns it: unpacks, compares and prints as the plain
    (name, InChIKey) pair every caller already uses, and carries what the key cannot hold -- the
    component's stereogenic axes (`axes`: dicts with kind, atoms, config, source, where) and the graph they
    are numbered in (`axis_mol`)."""
    def __new__(cls, name, key, axes=None, axis_mol=None, open_aliases=None):
        t = super().__new__(cls, (name, key))
        t.axes, t.axis_mol = list(axes or []), axis_mol
        t.open_aliases = frozenset(open_aliases or ())     # v53: see open_bond_aliases
        return t

    def __getnewargs__(self):          # copy, deepcopy and pickle rebuild it with its axes
        return (self[0], self[1], self.axes, self.axis_mol, self.open_aliases)


def smiles_neighbour_slots(smiles):
    """The OpenSMILES neighbour order of every atom of a SMILES as written. -> (slots, apos):
    slots[i] = [(pos, j)] for atom i (atoms numbered in the order of their tokens, as RDKit numbers them),
    pos = the character offset that orders neighbour j -- j's own token, or the ring-closure digit written
    on atom i; apos[i] = the offset of atom i's token. An implicit or bracket H is not listed: it comes
    right after the preceding atom (OpenSMILES), i.e. at apos[i]. Checked on the 5,317 tetrahedral centres of
    the 1,263 textbook compounds (CHANGELOG v45): this order with the written @/@@ gives RDKit's own
    CIP label for every one of them."""
    s = smiles.split("|")[0].strip().split(" ")[0]
    slots, apos, prev, stack, rings, i = [], [], None, [], {}, 0
    while i < len(s):
        m = _SMI_TOKEN.match(s, i)
        if not m:
            raise ValueError(f"cannot read the SMILES at offset {i}: {s[i:i + 10]!r}")
        tok = m.group(0)
        if m.group(1) or m.group(2):
            a = len(slots)
            slots.append([])
            apos.append(i)
            if prev is not None:
                slots[a].append((apos[prev], prev))
                slots[prev].append((i, a))
            prev = a
        elif m.group(3):
            if tok in rings:
                b, bpos, k = rings.pop(tok)
                slots[prev].append((i, b))
                slots[b][k] = (bpos, prev)
            else:
                rings[tok] = (prev, i, len(slots[prev]))
                slots[prev].append(None)
        elif m.group(5):
            stack.append(prev)
        elif m.group(6):
            prev = stack.pop()
        elif tok == ".":
            prev = None
        i = m.end()
    return slots, apos


def _signed_volume(p0, p1, p2, p3):
    a, b, c = ([q[k] - p0[k] for k in range(3)] for q in (p1, p2, p3))
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


# Neighbours n0..n3 of a centre written `@@` (clockwise seen from n0) have det[n1-n0, n2-n0, n3-n0] > 0.
# Measured on an RDKit 3D embedding of N[C@@H](C)C(=O)O (order N, H, CH3, CO2H); the selftest measures it again.
_CW_VOLUME_SIGN = 1.0


def _torsion(p0, p1, p2, p3):
    """Torsion angle p0-p1-p2-p3 in degrees, IUPAC sign: positive when, seen along p1 -> p2, the front bond
    turns clockwise to eclipse the back one. Positive = P, negative = M (helicity rule)."""
    b0 = [p0[k] - p1[k] for k in range(3)]
    b1 = [p2[k] - p1[k] for k in range(3)]
    b2 = [p3[k] - p2[k] for k in range(3)]
    n = math.sqrt(sum(x * x for x in b1)) or 1.0
    b1 = [x / n for x in b1]
    d0, d2 = sum(b0[k] * b1[k] for k in range(3)), sum(b2[k] * b1[k] for k in range(3))
    v = [b0[k] - d0 * b1[k] for k in range(3)]
    w = [b2[k] - d2 * b1[k] for k in range(3)]
    x = sum(v[k] * w[k] for k in range(3))
    c = (b1[1] * v[2] - b1[2] * v[1], b1[2] * v[0] - b1[0] * v[2], b1[0] * v[1] - b1[1] * v[0])
    return math.degrees(math.atan2(sum(c[k] * w[k] for k in range(3)), x))


def _is_h(mol, i):
    return i < 0 or (mol.GetAtomWithIdx(i).GetAtomicNum() == 1 and not mol.GetAtomWithIdx(i).GetIsotope())


def stereo_axes(mol, min_ortho=AXIS_MIN_ORTHO):
    """The configurationally stable stereogenic axes of a sanitized mol (explicit H atoms allowed).
    -> [dict(kind, atoms, bond | center, ortho, subs)]; atoms = the two axis atoms (biaryl: the two bonded
    ring atoms; allene: the two terminal carbons), subs = the two substituents at each end (-1 = an H that is
    not an atom of the graph).
      biaryl: a single, non-aromatic bond between two ring atoms that are aromatic (or a ring carbon with a
        ring double bond, e.g. a tropolone), each with exactly two other heavy neighbours; not inside a ring
        of fewer than AXIS_MIN_RING atoms; at least `min_ortho` of the four ortho atoms substituted (a third
        heavy neighbour: a substituent or a fused ring); and the two ortho atoms of EACH end different
        (symmetry classes) -- else the axis is not stereogenic. Biphenyl and 4,4'-bipyridine have none.
      allene: C=C=C whose two terminal carbons each carry two different substituents."""
    from rdkit import Chem
    out = []
    try:
        ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False, includeChirality=False))
    except Exception:
        return out
    ri = mol.GetRingInfo()
    def heavy(a, skip=-1):
        return [n for n in a.GetNeighbors() if n.GetAtomicNum() > 1 and n.GetIdx() != skip]
    def arylish(a):
        if not a.IsInRing() or a.GetAtomicNum() not in (6, 7):
            return False
        if a.GetIsAromatic():
            return True
        return a.GetAtomicNum() == 6 and any(b.GetBondType() == Chem.BondType.DOUBLE and b.IsInRing()
                                             for b in a.GetBonds())
    for b in mol.GetBonds():
        if b.GetBondType() != Chem.BondType.SINGLE or b.GetIsAromatic():
            continue
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        ends = []
        for a, other in ((a1, a2), (a2, a1)):
            orth = heavy(a, other.GetIdx())
            if not arylish(a) or len(orth) != 2 or a.GetTotalNumHs() or len(heavy(a)) != 3:
                break
            ends.append(orth)
        if len(ends) != 2 or (b.IsInRing() and ri.MinBondRingSize(b.GetIdx()) < AXIS_MIN_RING):
            continue
        n_sub = sum(1 for orth in ends for o in orth if len(heavy(o)) >= 3)
        if n_sub < min_ortho or any(ranks[o1.GetIdx()] == ranks[o2.GetIdx()] for o1, o2 in ends):
            continue
        out.append(dict(kind="biaryl", atoms=(a1.GetIdx(), a2.GetIdx()), bond=b.GetIdx(), ortho=n_sub,
                        subs=tuple(tuple(o.GetIdx() for o in orth) for orth in ends),
                        ring=ri.MinBondRingSize(b.GetIdx()) if b.IsInRing() else 0))
    for a in mol.GetAtoms():
        dbl = [b for b in a.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE]
        if a.GetAtomicNum() != 6 or a.GetDegree() != 2 or len(dbl) != 2:
            continue
        ts = [b.GetOtherAtom(a) for b in dbl]
        subs = []
        for t in ts:
            if t.GetAtomicNum() != 6 or sum(1 for b in t.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE) != 1:
                break                                   # a longer cumulene, or C=C=N: not handled here
            nb = [n.GetIdx() for n in t.GetNeighbors() if n.GetIdx() != a.GetIdx()] + [-1] * t.GetTotalNumHs()
            if len(nb) != 2:
                break
            k = ["H" if _is_h(mol, x) else ranks[x] for x in nb]
            if k[0] == k[1]:
                break                                   # two like substituents: no stereo at this end
            subs.append(tuple(nb))
        if len(subs) == 2:
            out.append(dict(kind="allene", atoms=(ts[0].GetIdx(), ts[1].GetIdx()), center=a.GetIdx(),
                            subs=tuple(subs)))
    return out


def _cip_ranks(mol):
    """RDKit's (legacy) CIP ranks, used to pick the higher-priority substituent at each allene end."""
    from rdkit import Chem
    m = Chem.Mol(mol)
    try:
        Chem.ComputeAtomCIPRanks(m)       # AssignStereochemistry ranks only molecules with a candidate centre
    except Exception:
        return [None] * m.GetNumAtoms()
    return [int(a.GetProp("_CIPRank")) if a.HasProp("_CIPRank") else None for a in m.GetAtoms()]


def _wedge_at(mol, bond, at):
    """+1 / -1 when `bond` is drawn as a wedge / a hashed wedge with its narrow end at atom `at`, else 0.
    Read from what the CDXML or MOL reader kept (_MolFileBondCfg 1 / 3, the reader's begin atom being the
    narrow end), or from a bond direction still set."""
    from rdkit import Chem
    if bond is None or bond.GetBeginAtomIdx() != at:
        return 0
    if bond.HasProp("_MolFileBondCfg"):
        return {1: 1, 3: -1}.get(bond.GetIntProp("_MolFileBondCfg"), 0)
    if bond.HasProp("_MolFileBondStereo"):
        return {1: 1, 6: -1}.get(bond.GetIntProp("_MolFileBondStereo"), 0)
    return {Chem.BondDir.BEGINWEDGE: 1, Chem.BondDir.BEGINDASH: -1}.get(bond.GetBondDir(), 0)


def _wedge_near(mol, ax):
    """Is a wedge drawn with its narrow end on an axis atom or on one of their substituents (ortho atoms)?
    (A wedge of a neighbouring stereocentre has its narrow end on that centre and does not count.)"""
    near = set(ax["atoms"]) | {s for ss in ax["subs"] for s in ss if s >= 0}
    return any(b.GetBeginAtomIdx() in near and _wedge_at(mol, b, b.GetBeginAtomIdx()) for b in mol.GetBonds())


def _biaryl_config(mol, ax):
    """'P' / 'M' (RDKit's CIP labeller on the atropisomer RDKit perceived from wedges or a CXSMILES),
    '?' when there is a wedge at the axis that does not make an atropisomer RDKit can read, None when nothing
    says which."""
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler
    b = mol.GetBondWithIdx(ax["bond"])
    if b.GetStereo() in (Chem.BondStereo.STEREOATROPCW, Chem.BondStereo.STEREOATROPCCW):
        m2 = Chem.Mol(mol)
        try:
            rdCIPLabeler.AssignCIPLabels(m2, bondsToLabel=[b.GetIdx()], maxRecursiveIterations=2000000)
        except Exception:
            return "?"
        b2 = m2.GetBondWithIdx(b.GetIdx())
        lab = b2.GetProp("_CIPCode") if b2.HasProp("_CIPCode") else None
        return lab if lab in ("P", "M") else "?"
    t = _biaryl_config_torsion(mol, ax)                  # v46: a wedge RDKit perceives no atropisomer from
    if t in ("P", "M"):
        return t
    return "?" if _wedge_near(mol, ax) else None


def _biaryl_config_torsion(mol, ax):
    """'P' / 'M' of a drawn biaryl axis from its wedges alone, without RDKit's atropisomer perception: a ring bond
    drawn as a wedge (hashed wedge) with its narrow end on an axis atom puts that ortho atom in front of (behind)
    the plane, the other ortho atom of that end the other way; the sign of the torsion between the higher-ranked
    ortho atoms of the two ends is the helicity (positive = P). The same reading RDKit's CIP label gives where
    RDKit perceives the atropisomer (selftest: BINOL, both wedges). None when no such wedge is drawn; '?' when the
    ranks tie or the wedges leave the twist open (torsion within 10 degrees of 0 or 180)."""
    if not mol.GetNumConformers():
        return None
    cf = mol.GetConformer()
    xy = lambda i: (cf.GetAtomPosition(i).x, cf.GetAtomPosition(i).y)
    pos, wedged = {}, False
    for a, subs in zip(ax["atoms"], ax["subs"]):
        z = {s: _wedge_at(mol, mol.GetBondBetweenAtoms(a, s), a) for s in subs}
        wedged = wedged or any(z.values())
        for s in subs:
            z[s] = z[s] or -sum(z[o] for o in subs if o != s)
            pos[s] = xy(s) + (0.8 * z[s] * math.dist(xy(a), xy(s)),)
    if not wedged:
        return None
    cip = _cip_ranks(mol)
    h = []
    for subs in ax["subs"]:
        r = [cip[s] for s in subs]
        if any(v is None for v in r) or r[0] == r[1]:
            return "?"
        h.append(subs[0] if r[0] > r[1] else subs[1])
    t = _torsion(pos[h[0]], xy(ax["atoms"][0]) + (0.0,), xy(ax["atoms"][1]) + (0.0,), pos[h[1]])
    if abs(math.sin(math.radians(t))) < 0.17:
        return "?"
    return "P" if t > 0 else "M"


def _allene_config_drawn(mol, ax, cip=None):
    """'P' / 'M' from the drawing: x, y as drawn; a substituent on a wedge whose narrow end is at its allene
    end is in front (z > 0), on a hashed wedge behind; an end with one such substituent has its other one
    on the opposite side; an implicit H sits where the third bond of a trigonal carbon points. The sign of
    the torsion between the higher-ranked substituents of the two ends is the helicity. None when neither
    end carries a wedge; '?' when the wedges do not fix the twist (torsion within 10 degrees of 0 or 180)."""
    if not mol.GetNumConformers():
        return None
    conf = mol.GetConformer()
    xy = lambda i: (conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y)
    t1, t2 = ax["atoms"]
    blen = [math.dist(xy(b.GetBeginAtomIdx()), xy(b.GetEndAtomIdx())) for b in mol.GetBonds()]
    L = sorted(blen)[len(blen) // 2] if blen else 1.0
    pos, wedged = {}, False
    for t, subs in zip((t1, t2), ax["subs"]):
        z = {s: _wedge_at(mol, mol.GetBondBetweenAtoms(t, s), t) for s in subs if s >= 0}
        wedged = wedged or any(z.values())
        for s in subs:
            if s >= 0 and not z.get(s):
                other = [z[o] for o in subs if o != s and o >= 0 and z.get(o)]
                z[s] = -other[0] if other else 0
        for s in subs:
            if s >= 0:
                pos[(t, s)] = xy(s) + (0.8 * L * z[s],)
            else:                                       # implicit H: the third trigonal direction
                drawn = [n.GetIdx() for n in mol.GetAtomWithIdx(t).GetNeighbors()]
                ux = uy = 0.0
                for n in drawn:
                    dx, dy = xy(n)[0] - xy(t)[0], xy(n)[1] - xy(t)[1]
                    d = math.hypot(dx, dy) or 1.0
                    ux, uy = ux + dx / d, uy + dy / d
                d = math.hypot(ux, uy) or 1.0
                zo = [z[o] for o in subs if o >= 0 and z.get(o)]
                pos[(t, s)] = (xy(t)[0] - L * ux / d, xy(t)[1] - L * uy / d, -0.8 * L * zo[0] if zo else 0.0)
    if not wedged:
        return None
    cip = cip if cip is not None else _cip_ranks(mol)
    def hi(subs):
        r = [(-1 if _is_h(mol, s) else (cip[s] if cip[s] is not None else None), s) for s in subs]
        if any(v is None for v, _ in r) or r[0][0] == r[1][0]:
            return None
        return max(r)[1]
    h1, h2 = hi(ax["subs"][0]), hi(ax["subs"][1])
    if h1 is None or h2 is None:
        return "?"
    tor = _torsion(pos[(t1, h1)], xy(t1) + (0.0,), xy(t2) + (0.0,), pos[(t2, h2)])
    if abs(math.sin(math.radians(tor))) < 0.17:
        return "?"
    return "P" if tor > 0 else "M"


def _allene_config_smiles(smiles, mol, ax, cip=None):
    """'P' / 'M' for an allene written with @ / @@ on its central atom (OpenSMILES extended tetrahedral: the
    four substituents of the two ends, in the order they are written, read like those of one tetrahedral
    centre); None when the central atom carries no mark. RDKit drops this mark when it sanitizes, so it is
    read from an unsanitized parse; the four are put on an elongated tetrahedron of the written handedness
    and the torsion between the higher-ranked substituents of the two ends gives the helicity."""
    from rdkit import Chem, rdBase
    core = smiles.split("|")[0].strip().split(" ")[0]
    try:
        with rdBase.BlockLogs():
            raw = Chem.MolFromSmiles(core, sanitize=False)
        slots, apos = smiles_neighbour_slots(core)
    except Exception:
        return "?"
    if raw is None or raw.GetNumAtoms() != mol.GetNumAtoms() or len(slots) != mol.GetNumAtoms():
        return "?"
    tag = raw.GetAtomWithIdx(ax["center"]).GetChiralTag()
    if tag not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
        return None
    t1, t2 = ax["atoms"]
    entries, owner = [], {}
    for t in (t1, t2):
        for p, nb in slots[t]:
            if nb != ax["center"]:
                entries.append((p, nb))
                owner[nb] = t
                if p != apos[nb]:                         # this neighbour is reached through a ring-closure digit
                    ax["ring_closure_end"] = True
        for k in range(mol.GetAtomWithIdx(t).GetTotalNumHs()):
            hid = -1 - t * 4 - k                          # an H that is not an atom: one id per end
            entries.append((apos[t] + 0.5, hid))
            owner[hid] = t
    if len(entries) != 4 or sum(1 for v in owner.values() if v == t1) != 2:
        return "?"
    order = [nb for _, nb in sorted(entries)]
    s1 = [nb for nb in order if owner[nb] == t1]
    s2 = [nb for nb in order if owner[nb] == t2]
    T1, T2 = (0.0, 0.0, 1.0), (0.0, 0.0, -1.0)
    pos = {s1[0]: (1.0, 0.0, 1.5), s1[1]: (-1.0, 0.0, 1.5), s2[0]: (0.0, 1.0, -1.5), s2[1]: (0.0, -1.0, -1.5)}
    want = _CW_VOLUME_SIGN if tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW else -_CW_VOLUME_SIGN
    if _signed_volume(*(pos[n] for n in order)) * want < 0:
        pos[s2[0]], pos[s2[1]] = pos[s2[1]], pos[s2[0]]
    cip = cip if cip is not None else _cip_ranks(mol)
    def hi(subs):
        r = [(-1 if _is_h(mol, s) else cip[s], s) for s in subs]
        if any(v is None for v, _ in r) or r[0][0] == r[1][0]:
            return None
        return max(r)[1]
    h1, h2 = hi(s1), hi(s2)
    if h1 is None or h2 is None:
        return "?"
    return "P" if _torsion(pos[h1], T1, T2, pos[h2]) > 0 else "M"


def _axis_where(ax, label=None):
    i, j = ax["atoms"]
    return (f"{'biaryl' if ax['kind'] == 'biaryl' else 'allene'} axis at atoms {i}-{j}"
            + (f" ({ax['ortho']} ortho substituents)" if ax["kind"] == "biaryl" else "")
            + (f" of {label}" if label else ""))


def drawn_axes(mol, min_ortho=AXIS_MIN_ORTHO):
    """-> the stereogenic axes of a drawn (sanitized) mol, each with config 'P' / 'M' / '?' / None, read from
    the drawing's own wedges. `min_ortho=0` (v46): every biaryl axis, for an axis pinned below the stability
    threshold."""
    axes = stereo_axes(mol, min_ortho=min_ortho)
    if not axes:
        return []
    cip = None
    for ax in axes:
        if ax["kind"] == "biaryl":
            ax["config"] = _biaryl_config(mol, ax)
        else:
            cip = cip if cip is not None else _cip_ranks(mol)
            ax["config"] = _allene_config_drawn(mol, ax, cip)
    return axes


def _declared_axial(decl, axes, mol, label):
    """Apply an "axial" declaration of an identity file: "P" / "M" (also "Ra" -> M, "Sa" -> P, the IUPAC
    equivalence) for a compound with ONE stereogenic axis, or {"i-j": "P", ...} keyed by the axis atoms in
    the compound's SMILES. -> (axes, problem or None)."""
    norm = {"P": "P", "M": "M", "RA": "M", "AR": "M", "SA": "P", "AS": "P"}
    if isinstance(decl, str):
        decl = {None: decl}
    if not isinstance(decl, dict):
        return axes, f"the \"axial\" declaration of {label} is neither a string nor an object"
    if not axes:
        # a declared axis is checked even where the stability rule does not call it hindered
        axes = stereo_axes(mol, min_ortho=0) if mol is not None else []
        for ax in axes:
            ax.setdefault("config", None)
            ax.setdefault("source", None)
    for k, v in decl.items():
        cfg = norm.get(str(v).replace("(", "").replace(")", "").strip().upper())
        if cfg is None:
            return axes, f"\"axial\": {v!r} of {label} is not P, M, Ra or Sa"
        if k is None:
            if len(axes) != 1:
                return axes, (f"\"axial\": {v!r} of {label} names no single axis ({len(axes)} found); key it by the "
                              "axis atoms, {\"i-j\": \"P\"}")
            hit = axes
        else:
            try:
                i, j = (int(x) for x in str(k).split("-"))
            except ValueError:
                return axes, f"\"axial\" key {k!r} of {label} is not 'i-j'"
            hit = [ax for ax in axes if set(ax["atoms"]) == {i, j}]
            if not hit:
                return axes, f"\"axial\" key {k!r} of {label} is not a stereogenic axis of its SMILES"
        ax = hit[0]
        if ax.get("config") in ("P", "M") and ax["config"] != cfg:
            ax["config"], ax["source"] = "?", f"the SMILES says {ax['config']}, the declaration {cfg}"
        else:
            ax["config"], ax["source"] = cfg, "declared"
    return axes, None


def _expected_axes(smi_full, decl=None, label=""):
    """-> [(InChIKey of the fragment or None when the string has one fragment, axes, mol, atoms of the
    fragment)] for one pinned compound string (a CXSMILES may carry the atropisomer; an allene may carry
    @/@@, or coordinates and a wedge), configs 'P' / 'M' / None."""
    from rdkit import Chem, rdBase
    try:
        ps = Chem.SmilesParserParams()
        ps.removeHs = False                             # atom numbers stay those of the string, [H] included
        with rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(smi_full, ps)
    except Exception:
        mol = None
    if mol is None:
        return []
    axes = stereo_axes(mol)
    # v46: an atropisomer RDKit perceives in the string (a CXSMILES wU/wD) is pinned even below the stability
    # threshold -- through the first v46 draft 1,1'-binaphthyl pinned that way passed with no axis text
    from rdkit.Chem import BondStereo as _BS
    have = {ax["bond"] for ax in axes if ax["kind"] == "biaryl"}
    axes += [ax for ax in stereo_axes(mol, min_ortho=0) if ax["kind"] == "biaryl" and ax["bond"] not in have
             and mol.GetBondWithIdx(ax["bond"]).GetStereo() in (_BS.STEREOATROPCW, _BS.STEREOATROPCCW)]
    cip = None
    for ax in axes:
        if ax["kind"] == "biaryl":
            c = _biaryl_config(mol, ax)
            ax["config"] = c if c in ("P", "M") else None
            ax["source"] = "CXSMILES" if ax["config"] else None
        else:
            cip = cip if cip is not None else _cip_ranks(mol)
            c = _allene_config_smiles(smi_full, mol, ax, cip)
            if c not in ("P", "M") and mol.GetNumConformers():
                # a CXSMILES with coordinates and a wedge at an allene end (RDKit keeps it as _MolFileBondCfg)
                c2 = _allene_config_drawn(mol, ax, cip)
                if c2 in ("P", "M"):
                    ax["config"], ax["source"] = c2, "CXSMILES coordinates and wedge"
                    continue
            ax["config"] = c if c in ("P", "M") else None
            ax["source"] = (None if not ax["config"] else
                            "SMILES @/@@" + ("; a ring-closure digit sits on an allene end, read in the OpenSMILES "
                                             "order as for a tetrahedral centre (the ring bond counted where its digit "
                                             "is written) -- Indigo counts it the other way (measured 2026-12-12, both "
                                             "marks, two strings; the two agree when no digit sits on an end), so by "
                                             "this reading a drawing Indigo makes from this string shows the other "
                                             "enantiomer. No third reader settles it here; writing the string with the "
                                             "allene end inside the ring path, not on a digit, avoids the question"
                                             if ax.get("ring_closure_end") else ""))
    problem = None
    if decl is not None:
        axes, problem = _declared_axial(decl, axes, mol, label)
    frags = Chem.GetMolFrags(mol)
    out = []
    for n, fr in enumerate(frags):
        fa = [ax for ax in axes if set(ax["atoms"]) <= set(fr)]
        if problem and n == 0:                          # a declaration that could not be applied is reported
            fa = [dict(kind="declared", atoms=(-1, -1), config="?", source=problem, subs=((), ()))] + fa
        key = None
        if len(frags) > 1:
            try:
                key = _identity_key(Chem.MolFragmentToSmiles(mol, atomsToUse=list(fr)))
            except Exception:
                key = None
        out.append((key, fa, mol, frozenset(fr)))
    return out


def _axial_string(c):
    """Of the strings an identity entry holds, the one that carries an axial configuration, else the first."""
    cands = [s for s in (c.get("canonical_smiles"), c.get("input_smiles")) if s]
    for s in cands:
        core = s.split("|")[0]
        if ("|" in s and re.search(r"\bw[UD]:", s)) or re.search(r"=\[C@@?\]=", core):
            return s.strip()
    return (cands[0].strip() if cands else "")


def _attach_axes(comps, smi_full, decl, label):
    """comps: [PinnedComponent] of ONE compound -> the same, with axes attached by fragment."""
    if not comps:
        return comps
    try:
        frags = _expected_axes(smi_full, decl, label)
    except Exception:
        return comps
    if not frags:
        return comps
    out = []
    if len(frags) == 1 and len(comps) == 1:
        key, axes, mol, fr = frags[0]
        return [PinnedComponent(comps[0][0], comps[0][1], axes, (mol, fr))]
    free = list(frags)
    for c in comps:
        hit = next((f for f in free if f[0] and f[0] == c[1]), None)
        if hit is None:
            out.append(c)
            continue
        free.remove(hit)
        out.append(PinnedComponent(c[0], c[1], hit[1], (hit[2], hit[3])))
    return out


def _axis_outcomes(item, drawn):
    """Compare the axes of one pinned component with those of the drawn molecule it matched by InChIKey.
    -> [(outcome, exp_axis, drawn_config)], outcome ok | wrong | undrawn | unchecked."""
    from rdkit import Chem
    exp = [ax for ax in getattr(item, "axes", []) if ax.get("kind") in ("biaryl", "allene")]
    bad_decl = [ax for ax in getattr(item, "axes", []) if ax.get("kind") == "declared"]
    res = [("unchecked", ax, None) for ax in bad_decl]
    if not exp:
        return res
    if not drawn or item.axis_mol is None:
        return res + [("unchecked", ax, "unmapped") for ax in exp]
    qmol, qatoms = item.axis_mol
    dmol, datoms = drawn["mol"], drawn["atoms"]
    try:
        q = Chem.RWMol(qmol)
        for a in q.GetAtoms():
            a.SetIntProp("_axo", a.GetIdx())
        for idx in sorted((a.GetIdx() for a in q.GetAtoms() if a.GetIdx() not in qatoms or a.GetAtomicNum() == 1),
                          reverse=True):
            q.RemoveAtom(idx)
        q = q.GetMol()
        back = {a.GetIntProp("_axo"): a.GetIdx() for a in q.GetAtoms()}
        matches = [mt for mt in dmol.GetSubstructMatches(q, uniquify=False, maxMatches=256, useChirality=False)
                   if set(mt) <= datoms]
    except Exception:
        matches = []
    if not matches:
        return res + [("unchecked", ax, "unmapped") for ax in exp]
    dax = {frozenset(ax["atoms"]): ax.get("config") for ax in drawn["axes"]}
    pinned_pairs = [frozenset(mt[back[i]] for i in ax["atoms"] if i in back) for mt in matches for ax in exp
                    if ax.get("config") in ("P", "M")]
    if any(p not in dax for p in pinned_pairs):
        # v46: an axis pinned below the stability threshold is looked up in the drawing with no threshold
        # (through the first v46 draft declared 1,1'-binaphthyl was refused NOT DRAWN either way)
        try:
            for ax in drawn_axes(dmol, min_ortho=0):
                dax.setdefault(frozenset(ax["atoms"]), ax.get("config"))
        except Exception:
            pass
    best = None
    for mt in matches:
        row = []
        for ax in exp:
            pair = frozenset(mt[back[i]] for i in ax["atoms"] if i in back)
            got = dax.get(pair)
            if ax.get("config") in ("P", "M"):
                if got in ("P", "M"):
                    row.append(("ok" if got == ax["config"] else "wrong", ax, got))
                elif got == "?":
                    # a wedge is drawn at the axis and cannot be read as it: said, never "NOT DRAWN"
                    row.append(("unchecked", ax, got))
                elif ax.get("kind") == "biaryl" and ax.get("ring") == AXIS_UNPINNABLE_RING:
                    # the SMILES route cannot draw a wedge on this axis: refusing would refuse every drawing
                    row.append(("unchecked", ax, "unpinnable"))
                else:
                    row.append(("undrawn", ax, got))
            else:
                row.append(("unchecked", ax, "unpinnable" if ax.get("kind") == "biaryl"
                            and ax.get("ring") == AXIS_UNPINNABLE_RING and got not in ("P", "M") else got))
        score = sum({"wrong": 10, "undrawn": 1}.get(o, 0) for o, _, _ in row)
        if best is None or score < best[0]:
            best = (score, row)
        if score == 0:
            break
    return res + best[1]


def _compare_axes(keys, axes, expected):
    """The axial part of compare_keys: each pinned component matched by key (exactly, else but for H+) is
    held against the drawn molecule of that key whose axes agree best. A component drawn as another
    stereoisomer or missing is the key comparison's finding and is not looked at here.
    -> dict(ok, wrong, undrawn, unchecked) of (name, exp_axis, drawn_config)."""
    res = dict(ok=[], wrong=[], undrawn=[], unchecked=[])
    used = set()
    for item in expected:
        name, key = item[0], item[1]
        if not getattr(item, "axes", None) or key is None:
            continue
        cands = [i for i, k in enumerate(keys) if k == key and i not in used]
        if not cands:                                   # the same but for H+: the axis is still compared
            cands = [i for i, k in enumerate(keys) if k and k[:25] == key[:25] and i not in used]
        if not cands:
            continue
        pick = None
        for i in cands:
            rows = _axis_outcomes(item, axes[i] if i < len(axes) else None)
            score = sum({"wrong": 10, "undrawn": 1}.get(o, 0) for o, _, _ in rows)
            if pick is None or score < pick[0]:
                pick = (score, i, rows)
        used.add(pick[1])
        for o, ax, got in pick[2]:
            res[o].append((name, ax, got))
    return res


def axial_report(ax_res):
    """-> (level or None, text) for the axial part of a comparison: refuse when a pinned axis is drawn the
    other way or not drawn, warn when an axis is not checked, ok when every axis was compared."""
    if not ax_res or not any(ax_res.values()):
        return None, ""
    def line(name, ax, got):
        if ax.get("kind") == "declared":
            return f"{name}: {ax.get('source')}"
        drawn = got if got in ("P", "M") else {"?": "with a wedge that cannot be read as this axis",
                                                "unmapped": "-- not located in the reading of the drawing",
                                                "unpinnable": "without a wedge that can be read"
                                                }.get(got, "without a wedge")
        pin = ax.get("config")
        s = f"{name}: {_axis_where(ax)} in its SMILES, drawn {drawn}"
        if pin in ("P", "M"):
            s += f", pinned {pin} ({ax.get('source')})"
        elif pin == "?":
            s += f", NOT pinned ({ax.get('source')})"
        return s
    parts, level = [], "ok"
    if ax_res["wrong"]:
        parts.append("AXIAL CONFIGURATION: the drawing shows the OTHER atropisomer / allene enantiomer of what is "
                     "pinned -- " + "; ".join(line(*r) for r in ax_res["wrong"]) + ". The InChIKey does not encode "
                     "axial chirality, so the key comparison cannot see this; the axis was read from the drawing's wedges.")
        level = "refuse"
    if ax_res["undrawn"]:
        parts.append("AXIAL CONFIGURATION NOT DRAWN: the identity pins the axis and the drawing does not say which way "
                     "it goes -- " + "; ".join(line(*r) for r in ax_res["undrawn"]) + ". Draw the atropisomer with a "
                     "wedge on a ring bond at the axis (narrow end on the axis atom), or the allene with a wedge at one end.")
        level = "refuse"
    if ax_res["unchecked"]:
        ring7 = [r for r in ax_res["unchecked"] if r[1].get("kind") == "biaryl"
                 and r[1].get("ring") == AXIS_UNPINNABLE_RING]
        rest = [r for r in ax_res["unchecked"] if r not in ring7]
        if rest:
            parts.append("AXIS NOT CHECKED: " + "; ".join(line(*r) for r in rest) + ". A biaryl or allene "
                         "and its mirror image share one InChIKey and nothing pinned which one is meant: give a CXSMILES "
                         "that carries the atropisomer (wU/wD), an allene with @/@@ on its central carbon, or "
                         "\"axial\": \"P\" | \"M\" in the identity file. Say which one in the caption.")
        if ring7:
            # v46: no advice to declare it -- a declaration cannot make the SMILES route draw this axis
            parts.append("AXIS CANNOT BE CHECKED HERE: " + "; ".join(line(*r) for r in ring7) + ". The axis lies in "
                         "a 7-membered ring (colchicine type): RDKit reads no atropisomer there and drops a CXSMILES "
                         "wU/wD on it, so this tool can neither pin it nor draw its wedge; a wedge an author drew at "
                         "the axis is read from the wedge geometry. Check the axis in the figure by eye.")
        level = level if level == "refuse" else "warn"
    if ax_res["ok"]:
        parts.append(f"axial configuration compared on {len(ax_res['ok'])} axis/axes, drawn as pinned ("
                     + "; ".join(line(*r) for r in ax_res["ok"]) + ")")
    return level, " ".join(parts)


# -- v43: which layout engine draws this structure. One engine was trusted through v42 (Indigo), and
# what it drew was never read. Measured 2026-12-08 on 238 distinct structures from the author's own
# ChemDraw files: Indigo drew 236 as pinned, drew a double bond inside a 21-membered ring with the
# wrong geometry in 1, and laid 4 large rings out as regular polygons. RDKit's depictor and CoordGen
# each fail on OTHER structures (CoordGen draws (E)-cyclooctene as Z; both leave bond lengths
# 16-31 % apart in the author's macrocycles). No engine is right every time, so the drawing is READ
# and the engines are ranked by what was read.
def layout_defects(cdxml, mols=None):
    """-> dict(overlap, crossing, onbond, polygon, spread) for the structures in a CDXML (or for `mols`, RDKit
    mols with 2D coordinates: a hand-drawn template's own drawing), or None.
    overlap: two atoms that are not bonded, closer than 0.45 bond; crossing: two bonds that cross;
    onbond: an atom within 0.25 bond (a labelled atom) or 0.10 bond (a plain carbon) of the INSIDE of a bond
    it is not an end of, and not within 0.45 bond of either end (that is an overlap); polygon: a ring of
    >= 10 atoms drawn with all its angles alike (a circle of bonds); spread: (longest - shortest bond) / median."""
    try:
        from rdkit import Chem, rdBase
        if mols is None:
            # v45b: measured on what is DRAWN. RDKit expands a condensed label from the <fragment> ChemDraw keeps
            # behind it -- 'Ad' became a 13-atom cage at its own coordinates, and a uniformly drawn SAM step read
            # as 1 overlap, 1 crossing and bond lengths 58 % apart (measured 2026-12-12). With the expansions cut
            # out the label is one atom where its text is, which is what a reader sees: 0 / 0 / 0.005 %.
            s = open(cdxml, encoding="utf-8", errors="replace").read()
            hidden = _hidden_fragment_spans(s)
            for a, b in reversed(hidden):
                s = s[:a] + s[b:]
            with rdBase.BlockLogs():
                raw = (Chem.MolsFromCDXML(s, sanitize=False, removeHs=False) if hidden
                       else Chem.MolsFromCDXMLFile(cdxml, sanitize=False, removeHs=False))
                mols = [m for m in raw if m is not None]
    except Exception:
        return None
    from cage_layout import mol_layout_defects           # v46: one copy of the measure, shared with the search
    tot = dict(overlap=0, crossing=0, onbond=0, polygon=0, spread=0.0)
    for m0 in mols:
        try:
            with rdBase.BlockLogs():
                m = Chem.Mol(m0)
                Chem.SanitizeMol(m)
                m = Chem.RemoveHs(m)
        except Exception:
            continue
        mol_layout_defects(m, tot)
    return tot


def _layout_score(defects, identity_ok):
    if defects is None:
        return 0 if identity_ok else 1000
    return ((0 if identity_ok else 1000) + 10 * defects["overlap"] + 10 * defects["crossing"]
            + 10 * defects.get("onbond", 0)
            + 3 * defects["polygon"] + (2 if defects["spread"] > 0.05 else 0) + (3 if defects["spread"] > 0.15 else 0))


def _clearly_worse(dt, du, own=None):
    """Is `dt` (a layout that keeps one orientation across a series: a hand-drawn --template, the customary
    steroid) CLEARLY worse than `du` (the usual layout)? Such a layout is preferred -- keeping the series in one
    orientation is what it is for -- unless it has more collisions (atom overlaps, crossings, atoms on a bond)
    than the usual one, or squeezes or stretches a bond by more than a quarter where the usual one does not.
    `own`: the defects of the hand drawing itself, which are the author's (a morphinan drawn with its bridge
    long and crossing): up to those, nothing counts against it. v45 (layout-B8): the template was kept whenever
    it read back, measured at 1 overlap, 6 crossings and bonds 478 % apart against 0 for the usual layout (a
    macrolide laid out on erythromycin A)."""
    if not dt or not du:
        return False
    hits = lambda d: d["overlap"] + d["crossing"] + d.get("onbond", 0)
    own_hits, own_spread = (hits(own), own["spread"]) if own else (0, 0.0)
    return (hits(dt) > max(hits(du), own_hits)
            or dt["spread"] > max(0.25, own_spread + 0.10) and dt["spread"] > du["spread"] + 0.10)


def _describe_defects(d):
    if not d:
        return "not measured"
    bits = ([f"{d['overlap']} atom overlap(s)"] if d["overlap"] else []) + \
           ([f"{d['crossing']} crossing bond pair(s)"] if d["crossing"] else []) + \
           ([f"{d['onbond']} atom(s) lying on a bond"] if d.get("onbond") else []) + \
           ([f"{d['polygon']} large ring(s) drawn as a regular polygon"] if d["polygon"] else []) + \
           ([f"bond lengths {d['spread'] * 100:.0f} % apart"] if d["spread"] > 0.05 else [])
    return ", ".join(bits) or "no defect measured"


def unspecified_double_bonds(smiles, keep_h=False):
    """[(i, j)] atom indices of double bonds that CAN be E or Z but whose geometry the SMILES does not
    give. v45: ChemDraw draws such a bond CROSSED (Display="Wavy"), the convention for "either"; in a
    mechanism it reads as a strike-through. Seen 2026-12-12 on the C=N of a PLP aldimine written without
    slashes. Counted in the compounds of a natural-product textbook resolved from PubChem (see CHANGELOG v45).

    v45b: FindPotentialStereo also lists two kinds of double bond that are NOT drawn crossed (generator
    and ChemDraw alike, measured 2026-12-12); they are left out:
      * a CUMULATED double bond (an end atom with a second double bond: allene, cumulene). An allene's
        stereo is axial chirality, not E/Z, and / and \\ cannot write it (Fucoxanthin's allene was
        reported as two E/Z bonds);
      * a double bond with an end that carries nothing but H (C=NH of an imine, amidine or guanidine,
        the side chain of arginine): the H is not drawn, so the drawing shows no geometry at all.
    A C=N whose E and Z have the same standard InChI (an amidine, guanidine or amidoxime with its N
    substituted) is still reported: the Indigo layout draws it plain, but the RDKit / CoordGen layouts
    write it as "either" and it comes out crossed (measured 2026-12-12).

    keep_h (v53): parse with the explicit H atoms kept, so that the indices are those of a mechanism species, whose
    atom order is the drawing's (mechanism_step.intended_cip). With the default parse an explicit [H] written before
    the double bond shifted every later index, and v52's restore_stereo silently missed that bond (it found no double
    bond between the shifted atoms) -- the bond stayed plain and the drawing claimed a geometry."""
    try:
        from rdkit import Chem
        if keep_h:
            ps = Chem.SmilesParserParams()
            ps.removeHs = False
            m = Chem.MolFromSmiles(smiles.split("|")[0].strip(), ps)
        else:
            m = Chem.MolFromSmiles(smiles.split("|")[0].strip())
        if m is None:
            return []
        out = []
        for si in Chem.FindPotentialStereo(m):
            if si.type == Chem.StereoType.Bond_Double and si.specified == Chem.StereoSpecified.Unspecified:
                b = m.GetBondWithIdx(si.centeredOn)
                ends = (b.GetBeginAtom(), b.GetEndAtom())
                if any(sum(1 for x in a.GetBonds() if x.GetBondType() == Chem.BondType.DOUBLE) > 1 for a in ends):
                    continue                    # cumulated
                if any(a.GetDegree() < 2 for a in ends):
                    continue                    # nothing on this end but implicit H
                out.append((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
        return out
    except Exception:
        return []


# v53 (2026-12-15): how a double bond whose E/Z is NOT given is drawn. IUPAC Recommendations 2006, "Graphical
# representation of stereochemical configuration", ST-4.4: a crossed double bond is "not considered acceptable for
# general use" (kept only for software that needs it); the preferred mark is a WAVY bond beside the double bond, never
# one that joins it to another stereocentre, and an end with two substituents preferably gets both. A plain double
# bond in 2D reads as a given geometry (ST-4.1/4.3). Default uses the IUPAC 2006 ST-4.4 wavy mark (
# arrow libraries).
# 🔴 v53 ships it OPT-IN (CSS_EITHER_STYLE=wavy): it is verified offline (RDKit reading, both layouts, the selftests)
# but not yet through ChemDraw itself -- ChemDraw was busy with another window's batch when v53 was written. The
# default flips to "wavy" once a live render shows ChemDraw keeps and draws the mark and its own reading agrees.
# Read back alike: RDKit reads a plain double bond with a wavy neighbour as STEREOANY, the same as a crossed one,
# and a plain one as E or Z (measured 2026-12-15 on CC=NC), so _note_inchi needs nothing new.
# v54: default flipped to "wavy" (author ruling 2026-12-15, for C=N and every open double bond). Caveat kept on
# record: ChemDraw draws and saves the mark, but its OWN SMILES of such a drawing claims an E or Z (v53-branch live).
EITHER_STYLE = os.environ.get("CSS_EITHER_STYLE", "wavy").strip().lower()


def iupac_wavy_either(root, doubles, stereo_nodes=(), avoid=()):
    """root: a CDXML document (ElementTree); doubles: [(node id, node id)] double bonds whose E/Z is not given.
    Each becomes a plain double bond with Display="Wavy" on an adjacent single bond (IUPAC 2006 ST-4.4):
      * the end with exactly ONE drawn substituent first (then both bonds of a two-substituent end);
      * never a bond to a node in `stereo_nodes` (a stereocentre), never a wedge/hash/bold or non-single bond,
        never a bond in `avoid` (where a curved arrow starts or ends), never a bond to the end of another such
        double bond (one wavy bond between two would speak for both), never a bond to the end of any other double
        bond that can have E/Z (v55: the reader then takes THAT bond's geometry as not given too);
      * a heavy atom before a drawn H, an acyclic bond before a ring bond.
    A double bond with no such neighbour is left (or put) CROSSED, the only other mark for "either".
    -> [{"double": [a, b], "wavy": [[x, y], ...]} | {"double": [a, b], "kept_crossed": why}]"""
    stereo_nodes = {str(x) for x in stereo_nodes}
    avoid = {frozenset(str(x) for x in p) for p in avoid}      # pairs or frozensets of two node ids
    bonds = [bd for bd in root.iter("b") if bd.get("B") is not None and bd.get("E") is not None]
    adj = {}
    for bd in bonds:
        adj.setdefault(bd.get("B"), []).append((bd.get("E"), bd))
        adj.setdefault(bd.get("E"), []).append((bd.get("B"), bd))
    hydrogens = {nd.get("id") for nd in root.iter("n") if nd.get("Element") == "1"}
    either_ends = {str(x) for p in doubles for x in p}

    def in_ring(x, y):
        seen, stack = {x}, [x]
        while stack:
            u = stack.pop()
            for v, _ in adj.get(u, []):
                if {u, v} == {x, y}:
                    continue
                if v == y:
                    return True
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        return False

    def small_ring(x, y, limit=7):
        """the bond x-y lies in a ring of at most `limit` atoms (such a double bond has no E/Z)"""
        frontier, seen = [(x, 1)], {x}
        while frontier:
            u, d = frontier.pop(0)
            for v, _ in adj.get(u, []):
                if {u, v} == {x, y}:
                    continue
                if v == y and d + 1 <= limit:
                    return True
                if v not in seen and d + 1 < limit:
                    seen.add(v)
                    frontier.append((v, d + 1))
        return False

    # v55 (measured on mechstage-db, 6 steps): a wavy single bond whose far end is on ANOTHER double bond that
    # can have E/Z makes the reader take that bond's geometry as "not given" too, so a Z the SMILES gives read as
    # open. Such neighbours are excluded; a double bond in a ring of <= 7 atoms (no E/Z) does not count.
    other_double_ends = {}
    for bd in bonds:
        if bd.get("Order") == "2" and not small_ring(bd.get("B"), bd.get("E")):
            for u in (bd.get("B"), bd.get("E")):
                other_double_ends.setdefault(u, set()).add(frozenset((bd.get("B"), bd.get("E"))))

    out = []
    for pair in doubles:
        a, b = str(pair[0]), str(pair[1])
        dbd = next((bd for bd in bonds if {bd.get("B"), bd.get("E")} == {a, b}), None)
        if dbd is None or dbd.get("Order") != "2":
            out.append({"double": [a, b], "kept_crossed": "no double bond between these nodes"})
            continue
        ends = []
        for x, other in ((a, b), (b, a)):
            subs = [(y, bd) for y, bd in adj.get(x, []) if y != other]
            ok = [(y, bd) for y, bd in subs
                  if bd.get("Order", "1") == "1" and not bd.get("Display")
                  and frozenset((x, y)) not in avoid and y not in stereo_nodes and y not in either_ends
                  and not (other_double_ends.get(y, set()) - {frozenset((a, b))})]
            ok.sort(key=lambda t: (t[0] in hydrogens, in_ring(x, t[0])))
            ends.append((x, subs, ok))
        ends.sort(key=lambda e: (not e[2], len(e[1]) != 1, all(y in hydrogens for y, _ in e[2]),
                                 all(in_ring(e[0], y) for y, _ in e[2])))
        x, subs, ok = ends[0]
        if not ok:
            if dbd.get("Display") != "Wavy":
                dbd.set("Display", "Wavy")
            out.append({"double": [a, b], "kept_crossed": "no single bond beside it may carry the wavy mark"})
            continue
        if dbd.get("Display") == "Wavy":
            dbd.attrib.pop("Display")
        if dbd.get("DoublePosition") == "Crossed":
            dbd.attrib.pop("DoublePosition")
        marked = ok if (len(subs) == 2 and len(ok) == 2) else ok[:1]
        for y, bd in marked:
            bd.set("Display", "Wavy")
        out.append({"double": [a, b], "wavy": [[x, y] for y, _ in marked]})
    return out


def either_to_wavy_file(path, smiles):
    """v53, render() from a SMILES: the double bonds the SMILES leaves open, found in the drawing by matching the
    SMILES onto what RDKit reads from it (the Indigo layout draws them PLAIN, RDKit / CoordGen crossed), get the
    IUPAC wavy mark (iupac_wavy_either). Rewrites `path`. -> (n wavy, n kept crossed), or (None, why) when the
    drawing could not be matched to the SMILES (then nothing is changed)."""
    ud = unspecified_double_bonds(smiles)
    if not ud:
        return 0, 0
    from rdkit import Chem, rdBase
    import cdxml_mechanism as _M
    ref = Chem.MolFromSmiles(smiles.split("|")[0].strip())
    prolog, root = _M.load(path)
    # RDKit's CDXML reader keeps no node ids (checked 2026-12-15, RDKit 2026.03). Its atoms come in the order of the
    # page's fragments' own <n> nodes; that order is trusted only when every element AND every bond agree with it.
    nodes = [nd for pg in root.iter("page") for fr in pg.findall("fragment") for nd in fr.findall("n")]
    try:
        with rdBase.BlockLogs():
            mols = [m for m in Chem.MolsFromCDXMLFile(path, sanitize=False, removeHs=False) if m is not None]
            if not mols:
                return None, "RDKit read no molecule from the drawing"
            cd = mols[0]
            for m in mols[1:]:
                cd = Chem.CombineMols(cd, m)
            cd = Chem.Mol(cd)
            if cd.GetNumAtoms() != len(nodes) or any(int(nd.get("Element", "6")) != a.GetAtomicNum()
                                                      for nd, a in zip(nodes, cd.GetAtoms())):
                return None, "the drawing's nodes do not line up with what RDKit read"
            ids = [nd.get("id") for nd in nodes]
            drawn = {frozenset((bd.get("B"), bd.get("E"))) for bd in root.iter("b")}
            if any(frozenset((ids[b.GetBeginAtomIdx()], ids[b.GetEndAtomIdx()])) not in drawn for b in cd.GetBonds()):
                return None, "the drawing's bonds do not line up with what RDKit read"
            Chem.SanitizeMol(cd)
            hit = cd.GetSubstructMatch(ref)
    except Exception as ex:  # noqa: BLE001
        return None, f"the drawing could not be read ({ex.__class__.__name__})"
    if len(hit) != ref.GetNumAtoms():
        return None, "the SMILES could not be matched onto the drawing"
    def node(i):
        return str(ids[hit[i]])
    doubles = [(node(i), node(j)) for i, j in ud]
    centres = [node(si.centeredOn) for si in Chem.FindPotentialStereo(ref)
               if si.type == Chem.StereoType.Atom_Tetrahedral]
    res = iupac_wavy_either(root, doubles, stereo_nodes=centres)
    _M.save(path, prolog, root)
    return sum(1 for r in res if "wavy" in r), sum(1 for r in res if "kept_crossed" in r)


def tidy_small_molecule(raw, smiles):
    """A molecule of one or two heavy atoms, written the way a chemist writes it. -> what was changed.

    Measured 2026-12-08 on a scheme rebuilt from the author's own: water came out as the label "OH2",
    hydrogen chloride as "ClH", and formaldehyde as a bare "=O" hanging off nothing -- correct
    skeletal notation, and not something a journal scheme shows. Only the LABELS change (H2O, HCl,
    H2C=O); atoms, bonds and the SMILES identity are untouched, and the readback checks that."""
    try:
        from rdkit import Chem
        m = Chem.MolFromSmiles(smiles.split("|")[0].strip())
    except Exception:
        return None
    if m is None or m.GetNumAtoms() > 2 or "." in smiles:
        return None
    s = open(raw, encoding="utf-8").read()
    done = []
    if m.GetNumAtoms() == 1:
        # X-H hydrides of groups 16 and 17 are written hydrogen first
        def flip(mm):
            sub = mm.group(4) or ""
            done.append("H" + (re.sub(r"<[^>]*>", "", sub).strip()) + mm.group(2))
            return f'<s{mm.group(1)}>H</s>{sub}<s{mm.group(1)}>{mm.group(2)}</s>'
        s = re.sub(r'<s([^>]*)>(O|S|Se|F|Cl|Br|I)H</s>(\s*)(<s[^>]*face="32"[^>]*>\d+</s>)?', flip, s, count=1)
    else:
        nodes = list(re.finditer(r'<n\s+id="\d+"([^>]*?)(/>|>)', s))
        if len(nodes) == m.GetNumAtoms():
            fm = re.search(r'<s font="(\d+)"', s)
            font = fm.group(1) if fm else "3"
            for a, nd in sorted(zip(m.GetAtoms(), nodes), key=lambda t: -t[1].start()):
                h = a.GetTotalNumHs()
                if a.GetSymbol() != "C" or h == 0 or nd.group(2) != "/>" or "Element=" in nd.group(1):
                    continue
                pm = re.search(r'\bp="([^"]*)"', nd.group(1))
                if not pm:
                    continue
                runs = f'<s font="{font}" size="10" face="96">CH</s>' + \
                       (f'<s font="{font}" size="10" face="32">{h}</s>' if h > 1 else "")
                new = (nd.group(0)[:-2] + f' NumHydrogens="{h}"><t p="{pm.group(1)}">{runs}</t></n>')
                s = s[:nd.start()] + new + s[nd.end():]
                done.append("CH" + (str(h) if h > 1 else ""))
    if done:
        open(raw, "w", encoding="utf-8").write(s)
    return done or None


_STEROID_Q = ("[#6]1~[#6]~[#6]~[#6]2~[#6](~[#6]~1)~[#6]~[#6]~[#6]1~[#6]~2~[#6]~[#6]~[#6]2~[#6]~[#6]~[#6]~[#6]~1~2")
_STEROID_CORE = None


def _steroid_core():
    """Coordinates of the gonane skeleton in the CUSTOMARY orientation (rings A and B on the bottom row,
    C above and to the right of B, D to the right of C; y up). -> [(x, y)] in the atom order of _STEROID_Q."""
    global _STEROID_CORE
    if _STEROID_CORE is None:
        import math
        from rdkit import Chem
        from rdkit.Chem import rdDepictor
        core = Chem.MolFromSmiles("C1CCC2C(C1)CCC1C2CCC2CCCC12")
        rdDepictor.Compute2DCoords(core)
        c = core.GetConformer()
        P = [(c.GetAtomPosition(i).x, c.GetAtomPosition(i).y) for i in range(core.GetNumAtoms())]
        rings = core.GetRingInfo().AtomRings()
        A = next(r for r in rings if 0 in r)
        D = next(r for r in rings if len(r) == 5)
        B = next(r for r in rings if r != A and len(r) == 6 and set(r) & set(A))
        Cr = next(r for r in rings if r not in (A, B, D))
        cen = lambda pts, r: (sum(pts[i][0] for i in r) / len(r), sum(pts[i][1] for i in r) / len(r))
        ca, cd = cen(P, A), cen(P, D)
        rot = math.radians(21) - math.atan2(cd[1] - ca[1], cd[0] - ca[0])
        Q = [((x - ca[0]) * math.cos(rot) - (y - ca[1]) * math.sin(rot),
              (x - ca[0]) * math.sin(rot) + (y - ca[1]) * math.cos(rot)) for x, y in P]
        cq, dq = cen(Q, Cr), cen(Q, D)
        if dq[0] * cq[1] - dq[1] * cq[0] < 0:                 # ring C below the A-D line: mirror across it
            t = math.radians(21)
            Q = [(x * math.cos(2 * t) + y * math.sin(2 * t), x * math.sin(2 * t) - y * math.cos(2 * t)) for x, y in Q]
        q = Chem.MolFromSmarts(_STEROID_Q)
        match = core.GetSubstructMatch(q)
        _STEROID_CORE = [Q[match[i]] for i in range(q.GetNumAtoms())]
    return _STEROID_CORE


def steroid_template_mol(smiles):
    """A mol with 2D coordinates whose steroid skeleton is in the customary orientation, or None when the
    SMILES has no steroid skeleton. Standard IUPAC steroid orientation -- alpha = below, beta = above the plane only in
    that orientation. Measured 2026-12-12: of 6 textbook steroids laid out automatically, 1 came out in
    the customary orientation (the others mirrored, upside down or turned)."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Geometry import Point2D
    # v46: an H written out in the SMILES ([C@@]12[H], a ring-fusion H copied from a drawing) stays an atom
    # of the returned mol, as in tetrapyrrole_template_mol: the drawing must have one node per SMILES atom,
    # or mechanism_step and cdxml_scheme stop with "the drawing's atoms do not follow the SMILES atom order"
    # (through v45 the H was dropped here). The skeleton is matched on the heavy-atom view.
    mh = _mol_keeping_written_h(smiles)
    if mh is None:
        return None
    m = Chem.RemoveHs(mh)
    match = m.GetSubstructMatch(Chem.MolFromSmarts(_STEROID_Q))
    if not match:
        return None
    core = _steroid_core()
    rdDepictor.SetPreferCoordGen(False)
    rdDepictor.Compute2DCoords(mh, coordMap={m.GetAtomWithIdx(match[i]).GetIntProp("_wh_idx"): Point2D(*core[i])
                                             for i in range(len(core))})
    for a in mh.GetAtoms():
        a.ClearProp("_wh_idx")
    return mh


def onto_steroid_core(m, tol=0.1):
    """Turn the 2D layout of `m` (rotation, shift, uniform scale, and its mirror image when that fits better)
    so that its steroid skeleton lies on the customary one. -> True when it then lies there (RMSD of the 17
    skeleton atoms < `tol` bond), else False and the coordinates are left as they were.

    v45 (stereo-B6): the template layout (steroid_template_mol) squeezes a side-chain bond by 34-47 % or
    makes one overlap or crossing on 21 of the 205 steroids of a natural-product textbook (acetates and
    propionates, acetonides, glycosides); RDKit's sampling options (random flips, ring templates) left 19 of
    the 21 defective, and through v45 all 21 were drawn by Indigo, none in that orientation. Each of the usual
    engines draws the skeleton as regular rings, so its layout can be turned into the customary orientation
    as a whole: the defects measured on a drawing do not change under a turn or a mirror image, and the
    wedges are recomputed from the SMILES for the new coordinates when the MOL file is written."""
    import math
    from rdkit import Chem
    from rdkit.Geometry import Point3D
    q = Chem.MolFromSmarts(_STEROID_Q)
    mt = m.GetSubstructMatch(q) if m is not None and m.GetNumConformers() else ()
    if not mt:
        return False
    core, c = _steroid_core(), m.GetConformer()
    P = [(c.GetAtomPosition(i).x, c.GetAtomPosition(i).y) for i in mt]
    bl = sorted(math.dist(P[b.GetBeginAtomIdx()], P[b.GetEndAtomIdx()]) for b in q.GetBonds())
    k = 1.5 / (bl[len(bl) // 2] or 1.0)                    # the customary skeleton is drawn at RDKit's 1.5
    cp = (sum(x for x, _ in P) / len(P), sum(y for _, y in P) / len(P))
    cq = (sum(x for x, _ in core) / len(core), sum(y for _, y in core) / len(core))
    B = [(x - cq[0], y - cq[1]) for x, y in core]
    best = None
    for f in (1, -1):                                       # -1: the mirror image
        A = [((x - cp[0]) * k, (y - cp[1]) * k * f) for x, y in P]
        th = math.atan2(sum(a[0] * b[1] - a[1] * b[0] for a, b in zip(A, B)),
                        sum(a[0] * b[0] + a[1] * b[1] for a, b in zip(A, B)))
        ct, st = math.cos(th), math.sin(th)
        rms = math.sqrt(sum((ct * a[0] - st * a[1] - b[0]) ** 2 + (st * a[0] + ct * a[1] - b[1]) ** 2
                            for a, b in zip(A, B)) / len(A))
        if best is None or rms < best[0]:
            best = (rms, f, ct, st)
    rms, f, ct, st = best
    if rms > tol * 1.5:
        return False
    for i in range(m.GetNumAtoms()):
        p = c.GetAtomPosition(i)
        x, y = (p.x - cp[0]) * k, (p.y - cp[1]) * k * f
        c.SetAtomPosition(i, Point3D(ct * x - st * y + cq[0], st * x + ct * y + cq[1], 0.0))
    return True


def _coords_from_drawing(path, smiles):
    """The SMILES as an RDKit mol (its own atom order) carrying the 2D coordinates of a drawing of it, or None
    when the drawing cannot be matched atom for atom. Used to turn Indigo's own layout (drawn from the SMILES)."""
    from rdkit import Chem, rdBase
    from rdkit.Geometry import Point3D
    keep_h = "[H" in smiles                                 # v49: explicit [H] kept on both sides (none: as before)
    ps = Chem.SmilesParserParams()
    ps.removeHs = not keep_h
    m = Chem.MolFromSmiles(smiles, ps)
    if m is None:
        return None
    with rdBase.BlockLogs():
        ms = [x for x in Chem.MolsFromCDXMLFile(path, sanitize=True, removeHs=not keep_h) if x is not None]
    if not ms:
        return None
    d = ms[0]
    for x in ms[1:]:
        d = Chem.CombineMols(d, x)
    if d.GetNumAtoms() != m.GetNumAtoms() or not d.GetNumConformers():
        return None
    mt = d.GetSubstructMatch(m, useChirality=True) or d.GetSubstructMatch(m)
    if len(mt) != m.GetNumAtoms():
        return None
    cd, conf = d.GetConformer(), Chem.Conformer(m.GetNumAtoms())
    for i, j in enumerate(mt):
        p = cd.GetAtomPosition(j)
        conf.SetAtomPosition(i, Point3D(p.x, p.y, 0.0))
    conf.Set3D(False)
    m.RemoveAllConformers()
    m.AddConformer(conf, assignId=True)
    return m


def _mol_block(m):
    """MOL text for Indigo. A CXSMILES's racemic / relative marks (&1, or1) live only in a V3000 block; the
    chiral flag keeps the centres outside them absolute (without it Indigo put them into &1 as well)."""
    from rdkit import Chem
    m.SetIntProp("_MolFileChiralFlag", 1)                  # without it Indigo reads the centres as a racemate (&1)
    return Chem.MolToV3KMolBlock(m) if m.GetStereoGroups() else Chem.MolToMolBlock(m)


def _enhanced_stereo(path):
    """Sorted sizes of the &/or stereo groups a CDXML carries, by type (Absolute marks are not counted)."""
    import collections
    g = collections.Counter(re.findall(r'EnhancedStereoType="(And|Or)"\s+EnhancedStereoGroupNum="(\d+)"',
                                       open(path, encoding="utf-8").read()))
    return sorted((t, n) for (t, _), n in g.items())


def _indigo_refusal(err):
    """Why Indigo would not draw a file, in one line. The LAST line of the traceback is the second attempt
    (the file read as a reaction: "RXN loader: bad header"); the cause is the FIRST Indigo exception, e.g.
    "stereocenters: angle between bonds is too small" (layout-B9, Ajmaline's RDKit layout)."""
    hits = re.findall(r"IndigoException:\s*(.+)", err or "")
    if hits:
        return hits[0].strip()
    lines = [x.strip() for x in (err or "").splitlines() if x.strip()]
    return lines[-1] if lines else "no reason given"


# -- tetrapyrroles (porphyrinogens, porphyrins, chlorins, their oxo/hydroxy derivatives). A hand drawing
# shows the macrocycle as a SQUARE: one pyrrole on each corner, its N pointing at the centre, a meso
# carbon in the middle of each edge. Laid out from a SMILES (2026-12-12, the lab's pathway of five
# porphyrinogens) the ring came out round, each member turned differently, the NH labels on ring bonds.
# The SMARTS matched all 73 tetrapyrroles in the lab's own files; reduced rings (chlorins, porphyrinogens)
# and oxo/hydroxy rings match too, because every bond is "~". A corrin (B12: rings A and D bonded
# directly, one meso missing) does NOT match and is left to the usual layout.
_TETRAPYRROLE_Q = ("[#6]1~[#6]2~[#6]~[#6]~[#6](~[#7]~2)~[#6]~[#6]2~[#6]~[#6]~[#6](~[#7]~2)~[#6]~[#6]2~[#6]~[#6]"
                   "~[#6](~[#7]~2)~[#6]~[#6]2~[#6]~[#6]~[#6]~1~[#7]~2")
_TETRAPYRROLE_CORE = None


def _tetrapyrrole_core():
    """The square, bond 1.5, y up, in the atom order of _TETRAPYRROLE_Q (meso, alpha, beta, beta, alpha, N
    for each of the four pyrroles, going round clockwise from the meso on the left edge). Regular pentagons
    (circumradius 1.276) on the corners at (+-s, +-s), N towards the origin, meso carbons at (+-h, 0) and
    (0, +-h) with 120 deg at each meso; s = 2.436 and h = 3.765 follow from those two conditions."""
    global _TETRAPYRROLE_CORE
    if _TETRAPYRROLE_CORE is None:
        import math
        R = 1.5 / (2 * math.sin(math.radians(36)))
        s = 1.5 * math.sin(math.radians(60)) - R * math.cos(math.radians(153))
        h = s + R * math.sin(math.radians(153)) + 0.75
        meso = [(-h, 0.0), (0.0, h), (h, 0.0), (0.0, -h)]
        pts = []
        for k in range(4):
            pts.append(meso[k])
            th = math.radians(135 - 90 * k)
            cx, cy = s * math.sqrt(2) * math.cos(th), s * math.sqrt(2) * math.sin(th)
            phi = th + math.pi                                   # the N points at the centre
            for off in (-72, -144, 144, 72, 0):                  # alpha, beta, beta, alpha, N
                a = phi + math.radians(off)
                pts.append((cx + R * math.cos(a), cy + R * math.sin(a)))
        _TETRAPYRROLE_CORE = pts
    return _TETRAPYRROLE_CORE


def tetrapyrrole_template_mol(smiles):
    """A mol with 2D coordinates whose tetrapyrrole macrocycle is drawn as a square (the hand-drawn way),
    or None when the SMILES has no porphyrin-type macrocycle. Of the eight ways the square fits the ring,
    the one chosen puts the heavier substituents at the bottom, then to the right (heme, protoporphyrin IX
    and chlorophyll a come out as textbooks draw them: propionates and ring E at the bottom), then the
    lowest canonical atom ranks: the same molecule, however its SMILES is written, is drawn the same way.
    A metal bonded to two or more of the four N goes in the centre."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Geometry import Point2D
    # An H written out in the SMILES ("N3[H]", the proton a mechanism shows leaving) stays an atom of the
    # returned mol: the drawing must have one node per SMILES atom, or mechanism_step and cdxml_scheme stop
    # with "the drawing's atoms do not follow the SMILES atom order" (through the first v46 draft the H was
    # dropped here). The choice of fit is made on the heavy-atom view, so a SMILES with and without [H]
    # gives the same square.
    ps = Chem.SmilesParserParams()
    ps.removeHs = False
    mh = Chem.MolFromSmiles(smiles, ps)
    if mh is None:
        return None
    for a in mh.GetAtoms():
        a.SetIntProp("_tp_idx", a.GetIdx())
    m = Chem.RemoveHs(mh)
    q = Chem.MolFromSmarts(_TETRAPYRROLE_Q)
    matches = m.GetSubstructMatches(q, uniquify=False, maxMatches=64)
    if not matches:
        return None
    ranks = list(Chem.CanonicalRankAtoms(m, breakTies=True))
    # one macrocycle: its eight symmetric fits. With two or more (a dimer) the one holding the lowest canonical
    # rank, not matches[0], which follows the order the SMILES was written in (a dimer written five ways came
    # out three ways)
    first = min({frozenset(mt) for mt in matches}, key=lambda st: min(ranks[i] for i in st))
    matches = [mt for mt in matches if frozenset(mt) == first]
    core = _tetrapyrrole_core()
    nset = {matches[0][5], matches[0][11], matches[0][17], matches[0][23]}
    metals = [a.GetIdx() for a in m.GetAtoms() if a.GetIdx() not in first and a.GetAtomicNum() not in (1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53)
              and sum(1 for nb in a.GetNeighbors() if nb.GetIdx() in nset) >= 2]
    # substituents: the pieces left when the macrocycle (and a central metal) is taken away
    rest = [a.GetIdx() for a in m.GetAtoms() if a.GetIdx() not in first and a.GetIdx() not in metals]
    seen, pieces = set(), []
    for st in rest:
        if st in seen:
            continue
        comp, stack = [], [st]
        seen.add(st)
        while stack:
            i = stack.pop()
            comp.append(i)
            for nb in m.GetAtomWithIdx(i).GetNeighbors():
                j = nb.GetIdx()
                if j not in seen and j not in first and j not in metals:
                    seen.add(j)
                    stack.append(j)
        att = sorted({nb.GetIdx() for i in comp for nb in m.GetAtomWithIdx(i).GetNeighbors() if nb.GetIdx() in first})
        if att:
            pieces.append((len(comp), att))
    def key(mt):
        pos = {mt[k]: core[k] for k in range(len(core))}
        wy = sum(w * sum(pos[a][1] for a in att) / len(att) for w, att in pieces)
        wx = sum(w * sum(pos[a][0] for a in att) / len(att) for w, att in pieces)
        return (round(wy, 6), -round(wx, 6), tuple(ranks[a] for a in mt))
    best = min(matches, key=key)
    cmap = {best[k]: Point2D(*core[k]) for k in range(len(core))}
    for i in metals[:1]:
        cmap[i] = Point2D(0.0, 0.0)
    # back to the atoms of the SMILES as written (heavy-atom indices -> indices with the written H)
    cmap = {m.GetAtomWithIdx(i).GetIntProp("_tp_idx"): pt for i, pt in cmap.items()}
    rdDepictor.SetPreferCoordGen(False)
    rdDepictor.Compute2DCoords(mh, coordMap=cmap)
    for a in mh.GetAtoms():
        a.ClearProp("_tp_idx")
    return mh


def _alike_embedding(m, q, t):
    """Of the ways the common substructure `q` pairs atoms of `m` with atoms of `t`, the one in which the
    paired atoms are most often ALIKE -- same number of heavy neighbours and of H: a methyl goes on a
    methyl, not on the CH2 of a propionate or the CH of a vinyl. -> (atoms of m, atoms of t) or None.
    v46, measured 2026-12-12 on the lab's porphyrins: with elements alone a tetramethyl compound laid out on
    its vinyl precursor took the first of several equally large matches and put two methyls where the
    vinyls had been, turning the square a quarter turn against the rest of the series. Every placement of
    `q` in `t` is tried (by atom set), each with every way `q` sits in `m`."""
    sm = [(a.GetDegree(), a.GetTotalNumHs()) for a in m.GetAtoms()]
    st = [(a.GetDegree(), a.GetTotalNumHs()) for a in t.GetAtoms()]
    mms = m.GetSubstructMatches(q, uniquify=False, maxMatches=1000)
    best, best_s = None, -1
    for tm in t.GetSubstructMatches(q, uniquify=True, maxMatches=200):
        sig_t = [st[j] for j in tm]
        for mm in mms:
            sc = sum(1 for i, g in zip(mm, sig_t) if sm[i] == g)
            if sc > best_s:
                best, best_s = (mm, tm), sc
    return best


def _template_match(m, template_path, timeout=10, alike=False):
    """The largest common substructure of `m` with any drawing in a template file (same elements, any bond
    order, rings only as whole rings). -> (cover, template mol, atoms of m, atoms of the template) or None.
    cover = shared atoms / atoms of `m` (v46: an atom written in the SMILES such as a D counts on both sides;
    it was counted in the shared atoms only and a deuterated compound came out at 104 %)."""
    from rdkit import Chem, rdBase
    from rdkit.Chem import rdFMCS
    with rdBase.BlockLogs():
        if template_path.lower().endswith(".cdxml"):
            tms = [t for t in Chem.MolsFromCDXMLFile(template_path, removeHs=False) if t is not None]
        else:
            t0 = Chem.MolFromMolFile(template_path, removeHs=False)
            tms = [t0] if t0 is not None else []
    best = None
    for t in tms:
        try:
            with rdBase.BlockLogs():
                Chem.SanitizeMol(t)
                t = Chem.RemoveHs(t)
        except Exception:
            continue
        if not t.GetNumConformers() or t.GetNumAtoms() < 6 or not t.GetNumBonds():
            continue
        res = rdFMCS.FindMCS([m, t], atomCompare=rdFMCS.AtomCompare.CompareElements,
                             bondCompare=rdFMCS.BondCompare.CompareAny, ringMatchesRingOnly=True,
                             completeRingsOnly=True, timeout=timeout)
        if res.numAtoms < 6:
            continue
        q = Chem.MolFromSmarts(res.smartsString)
        mm, tm = m.GetSubstructMatch(q), t.GetSubstructMatch(q)
        if not mm or not tm:
            continue
        if alike:                                   # v46 (series layout): like atoms on like atoms
            mm, tm = _alike_embedding(m, q, t) or (mm, tm)
        cover = res.numAtoms / max(1, m.GetNumAtoms())
        if best is None or cover > best[0]:
            best = (cover, t, mm, tm)
    return best


def template_layout(smiles, template_path, min_cover=0.6, timeout=10, alike=False):
    """2D coordinates for `smiles` taken from a HAND-DRAWN template (a ChemDraw file or a MOL file): the
    largest common substructure with any drawing in the template (same elements, any bond order, rings
    only as whole rings) keeps the template's coordinates; the rest is laid out around it.
    -> (mol with coordinates, cover = shared atoms / heavy atoms) or (None, best cover).

    v45, learnt from the lab's own figures (2026-12-12): a pathway drawn by hand keeps ONE scaffold in
    ONE orientation from compound to compound (a tetrapyrrole as a square, NH inward), which a layout
    from a SMILES does not -- five macrocycles from one pathway came out round, each turned differently,
    with NH labels on ring bonds. Given one hand drawing of the scaffold, every member of the series is
    laid out on it."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Geometry import Point2D
    import math
    mh = _mol_keeping_written_h(smiles.split("|")[0].strip())
    if mh is None:
        return None, 0.0
    m = Chem.RemoveHs(mh)        # the match and the cover are on the heavy atoms, as before v46
    best = _template_match(m, template_path, timeout, alike)
    if best is None or best[0] < min_cover:
        return None, (best[0] if best else 0.0)
    cover, t, mm, tm = best
    conf = t.GetConformer()
    L = sorted(math.dist((conf.GetAtomPosition(b.GetBeginAtomIdx()).x, conf.GetAtomPosition(b.GetBeginAtomIdx()).y),
                         (conf.GetAtomPosition(b.GetEndAtomIdx()).x, conf.GetAtomPosition(b.GetEndAtomIdx()).y))
               for b in t.GetBonds())
    k = 1.5 / (L[len(L) // 2] or 1.0)
    pairs = list(zip(mm, tm))
    if alike:
        # v46: an atom outside a ring that is not like its partner (=O on a C(OH)(D), CH2= on CH3-) is laid out
        # afresh. Seen 2026-12-12: a ketone laid out on its alcohol kept the OH's place -- the C=O 40 deg off the
        # bisector of the ring angle, which no defect count sees.
        def sig(a):
            return a.GetDegree(), a.GetTotalNumHs()
        partner = dict(pairs)
        def alike_here(mi, ti):
            a, b = m.GetAtomWithIdx(mi), t.GetAtomWithIdx(ti)
            # the atom and every neighbour it shares with the partner: a D on an sp2 ring carbon is not
            # put where the D of an sp3 CH(D) sat
            return sig(a) == sig(b) and all(sig(nb) == sig(t.GetAtomWithIdx(partner[nb.GetIdx()]))
                                            for nb in a.GetNeighbors() if nb.GetIdx() in partner)
        pairs = [(mi, ti) for mi, ti in pairs if m.GetAtomWithIdx(mi).IsInRing() or alike_here(mi, ti)]
    # placed on the SMILES as written: an H written out ([H], coloured in a figure) stays an atom of the drawing
    cmap = {m.GetAtomWithIdx(mi).GetIntProp("_wh_idx"): Point2D(conf.GetAtomPosition(ti).x * k, conf.GetAtomPosition(ti).y * k)
            for mi, ti in pairs}
    rdDepictor.SetPreferCoordGen(False)
    rdDepictor.Compute2DCoords(mh, coordMap=cmap)
    for a in mh.GetAtoms():
        a.ClearProp("_wh_idx")
    for key, val in (layout_defects(None, mols=[t]) or {}).items():
        mh.SetDoubleProp(f"_template_own_{key}", float(val))  # the hand drawing's own defects (_clearly_worse)
    return mh, cover


def _mol_keeping_written_h(smiles):
    """The SMILES as written, an H written out as [H] kept as an atom, every atom tagged with its index
    ("_wh_idx"), so that work done on Chem.RemoveHs(...) maps back. None when RDKit cannot read it. v46:
    through the first v46 draft the series and template layouts dropped such an H, and a figure that colours
    it (the lab's red H where a vinyl group was removed) could not be drawn."""
    from rdkit import Chem
    ps = Chem.SmilesParserParams()
    ps.removeHs = False
    mh = Chem.MolFromSmiles(smiles, ps)
    if mh is None:
        return None
    for a in mh.GetAtoms():
        a.SetIntProp("_wh_idx", a.GetIdx())
    return mh


def _indigo_build(args, dst, tmp, tag):
    """smi2img.py (Indigo) -> a Kekule CDXML at `dst`. -> (ok, stderr)."""
    here = os.path.dirname(os.path.abspath(__file__))
    r = subprocess.run([sys.executable, os.path.join(here, "smi2img.py")] + args +
                       ["--kekule", "--cdxml", dst, "--out", os.path.join(tmp, f"{tag}-throwaway.png")],
                       capture_output=True, text=True)
    return (r.returncode == 0 and os.path.exists(dst)), (r.stderr or r.stdout)


def _judge_layout(path, expected):
    """-> (drawn as pinned: True / False / None when not checkable here, measured layout defects)."""
    rd = offline_read(path)
    if not rd["ok"] or not expected or any(k is None for _, k in expected):
        return None, layout_defects(path)             # identity not checkable here
    return (compare_keys(rd["keys"], expected, axes=rd.get("axes"), open_core=rd.get("open"))["status"] == "same",
            layout_defects(path))


# v46: seconds the search for more layouts (cage_layout.py) may spend on ONE structure whose best stock layout
# still has a measured defect; 0 switches it off. Measured 2026-12-12 on the 133 such textbook compounds: see
# cage_layout.py and CHANGELOG. Structures without a defect never reach it, so their drawing does not change.
CAGE_LAYOUT_BUDGET_S = float(os.environ.get("CSS_CAGE_LAYOUT_BUDGET", "20"))


def _mol_from_cdxml(path):
    """The structures of a CDXML as ONE RDKit mol (sanitised, no H) with the drawing's coordinates, or None."""
    from rdkit import Chem, rdBase
    try:
        s = open(path, encoding="utf-8", errors="replace").read()
        hidden = _hidden_fragment_spans(s)              # a condensed label's expansion is not drawn
        for a, b in reversed(hidden):
            s = s[:a] + s[b:]
        with rdBase.BlockLogs():
            ms = [m for m in (Chem.MolsFromCDXML(s, removeHs=True) if hidden
                              else Chem.MolsFromCDXMLFile(path, removeHs=True)) if m is not None]
    except Exception:
        return None
    if not ms:
        return None
    m = ms[0]
    for x in ms[1:]:
        m = Chem.CombineMols(m, x)
    return m if m.GetNumConformers() else None


def more_layouts(smiles, best_path, best_defects, tmp, tag, indigo, judge, steroid=False, budget=None, tries=3):
    """v46: when the best stock layout still has a measured defect, ask cage_layout for more (a textbook
    class template, the stock layout itself relaxed, RDKit sampling, CoordGen at best precision, a planar
    embedding of the ring system, views of a 3D conformer, each relaxed), cheapest first, within
    `budget` seconds. The proposals that beat the current best in memory are drawn through Indigo and
    JUDGED like the stock engines (read back as the SMILES, defects measured on the CDXML); the first that
    still beats it is returned as (engine, path, identity, defects), else None. A steroid only gets its
    own customary-orientation layout relaxed."""
    import cage_layout
    budget = CAGE_LAYOUT_BUDGET_S if budget is None else budget
    if budget <= 0 or not cage_layout.is_defective(best_defects) or "|" in smiles:
        return None
    from rdkit import Chem as _Chem
    m0 = _Chem.MolFromSmiles(smiles)
    ps = _Chem.SmilesParserParams()
    ps.removeHs = False
    mh = _Chem.MolFromSmiles(smiles, ps)
    if m0 is None or mh is None or mh.GetNumAtoms() != m0.GetNumAtoms() or any(a.GetAtomicNum() == 0 for a in m0.GetAtoms()):
        # written H atoms (a proton that moves) or abbreviations (*): the caller counts on the SMILES atom
        # order and on every written atom being drawn (mechanism_step); the search re-parses the SMILES
        return None
    try:
        drawn = _mol_from_cdxml(best_path)
        start = None
        if drawn is not None and [a.GetAtomicNum() for a in drawn.GetAtoms()] == [a.GetAtomicNum() for a in m0.GetAtoms()]:
            start = _Chem.Mol(m0)                     # the stock drawing's coordinates on the SMILES atoms
            start.AddConformer(_Chem.Conformer(drawn.GetConformer()), assignId=True)
        if drawn is not None:                         # atoms sitting on a bond: a new layout may not add any
            best_defects = dict(best_defects, near=cage_layout.near_misses(drawn))
        found = cage_layout.search(smiles, budget=budget, start=start, steroid=steroid)
    except Exception as ex:
        sys.stderr.write(f"WARNING: more layouts not searched ({type(ex).__name__}: {ex})\n")
        return None
    judged = 0
    for k, (name, mol, dm) in enumerate(found):
        if judged >= tries:
            break
        if not cage_layout.better(dm, best_defects):
            continue
        judged += 1
        mol.SetIntProp("_MolFileChiralFlag", 1)
        mp, dst = os.path.join(tmp, f"{tag}-cage{k}.mol"), os.path.join(tmp, f"{tag}-cage{k}.cdxml")
        open(mp, "w").write(_Chem.MolToMolBlock(mol))
        if not indigo(["--infile", mp], dst)[0]:
            continue
        idn, dn = judge(dst)
        if idn is False or dn is None:
            continue
        drawn = _mol_from_cdxml(dst)
        dn = dict(dn, near=cage_layout.near_misses(drawn) if drawn is not None else dm.get("near", 0))
        if dm.get("by_design"):                      # a class template's short bonds are its design
            dn = dict(dn, spread_raw=dn["spread"], spread=dm["spread"], by_design=dm["by_design"])
        if dm.get("crossing_by_design"):             # ... and so is the crossing the textbook draws
            dn = dict(dn, crossing_raw=dn["crossing"], crossing=max(0, dn["crossing"] - dm["crossing_by_design"]),
                      crossing_by_design=dm["crossing_by_design"])
        if cage_layout.better(dn, best_defects):
            return name, dst, idn, dn
    return None


def _scheme_shape(path):
    """(structures, arrows) of a CDXML page, counted on its text: top-level-or-not <fragment> elements that hold a
    bond, and <arrow> elements. Used only to tell a laid-out SCHEME from a single structure."""
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            s = fh.read()
    except OSError:
        return 0, 0
    frags = sum(1 for f in re.findall(r"<fragment\b.*?</fragment>", s, flags=re.S) if "<b " in f or "<b\n" in f)
    return frags, len(re.findall(r"<arrow\b", s))


def clean_up_skip_reason(engine=None, n_wavy=0, scheme=None):
    """Why ChemDraw's Clean Up Structure is NOT run on this drawing, or None when it may run. One test for
    every v46 reason (`engine`: what build_from_smiles chose; None for an author's --cdxml-in file):
      * a layout from the v46 search (cage_layout): it was measured and judged AS DRAWN, and Clean Up lays it
        out again, unjudged. Measured 2026-12-12 on what ChemDraw saved: the bornane template (no crossing, no
        overlap) came back with 2 crossings and 1-2 atoms on atoms, a relaxed tropane with a crossing;
        morphinans on their template came back unchanged in count;
      * the tetrapyrrole square: Clean Up only TURNED it (measured 2026-12-12 on lab tetrapyrroles: by -15, -3
        and +3 deg, every atom otherwise within 0.001 bond of where it was sent), and a tilted square is what
        the template is there to prevent;
      * a WAVY bond (an R-group attachment, a cut bond): Clean Up turns it into a plain one (measured
        2026-12-12, 4 of 4 variants of an R-group definition), which then reads as a bond to a methyl."""
    if engine and (engine.startswith("cage:") or engine.endswith("+relax")):
        return ("ChemDraw's Clean Up is skipped for this layout (it was measured and judged as drawn; Clean Up "
                "would lay it out again unjudged)")
    if engine == "tetrapyrrole-template":
        return "ChemDraw's Clean Up is not run on it (on this square it only turns the drawing)"
    if n_wavy:
        return (f"{n_wavy} wavy bond(s) in the drawing: ChemDraw's Clean Up is not run (it turns a wavy bond into "
                "a plain one). Record --no-clean with this figure.")
    # v47, MEASURED 2026-12-13 on what ChemDraw saved (6 pages, public compounds): on a page of several
    # structures and an arrow, Clean Up TURNS single structures half a turn about their ring (2 of 3 on a
    # Suzuki scheme, hetero atom from the far side to the arrow side) without moving the arrow: the gap the
    # composer wrote (11.34 / 11.34 pt) came back -4.23 / 14.65 pt -- the arrow's tail inside the Br label --
    # and 23.04 / 23.04 came back 1.84 / 27.56. With Clean Up off: 10.98 / 10.99, nothing turned.
    if scheme and scheme[0] >= 2 and scheme[1] >= 1:
        return (f"a laid-out scheme ({scheme[0]} structures, {scheme[1]} arrow(s)): ChemDraw's Clean Up is not run "
                "(it turns single structures round and leaves the arrows where they were)")
    return None


def clean_up_for_layout(engine):
    """May ChemDraw's Clean Up run on a structure laid out by `engine`? (clean_up_skip_reason, layout only)"""
    return clean_up_skip_reason(engine) is None


def build_from_smiles(smiles, raw, tmp, tag="raw", template=None, series=None):
    """SMILES -> CDXML at `raw`, from the layout engine whose DRAWING reads back as the SMILES and has
    the fewest measured defects. -> (engine, note or None). Indigo first, and alone when it is clean:
    the look of every figure that was already right does not change. A layout that keeps one orientation
    across a series -- a hand-drawn `template`, the customary steroid -- is preferred unless it is clearly
    worse (_clearly_worse), and the note says which was used and why.
    `series` (v46): CDXML files of structures drawn EARLIER in the same figure; see series_layout. Not used
    when a hand-drawn `template` is given."""
    eng, note = _build_usual(smiles, raw, tmp, tag, template)
    if template or not series or "|" in smiles:
        return eng, note
    return series_layout(smiles, raw, tmp, tag, series, (eng, note))


def _build_usual(smiles, raw, tmp, tag, template):
    def indigo(args, dst):
        return _indigo_build(args, dst, tmp, tag)
    ok, err = indigo(["--smiles", smiles, "--engine", "indigo"], raw)
    if not ok:
        sys.exit(f"ERROR: could not build CDXML from SMILES: {err}")
    if "|" not in smiles:
        try:
            _raw_txt = open(raw, encoding="utf-8", errors="replace").read()
        except OSError:
            _raw_txt = ""
        if 'Order="1.5"' in _raw_txt:
            try:
                from rdkit import Chem
                _ps = Chem.SmilesParserParams()
                _ps.removeHs = False
                _km = Chem.MolFromSmiles(smiles, _ps)
                if _km is not None:
                    Chem.Kekulize(_km, clearAromaticFlags=True)
                    _indigo_smiles = Chem.MolToSmiles(_km, kekuleSmiles=True, isomericSmiles=True, canonical=False)
                    _km2 = Chem.MolFromSmiles(_indigo_smiles, _ps)
                    _same_order = (_km2 is not None and
                                   [a.GetAtomicNum() for a in _km.GetAtoms()] == [a.GetAtomicNum() for a in _km2.GetAtoms()])
                    _raw_k = os.path.join(tmp, f"{tag}-kekule-raw.cdxml")
                    _ok_k, _ = indigo(["--smiles", _indigo_smiles, "--engine", "indigo"], _raw_k)
                    if _ok_k and 'Order="1.5"' not in open(_raw_k, encoding="utf-8", errors="replace").read() and _same_order:
                        shutil.copy(_raw_k, raw)
                    else:
                        import xml.etree.ElementTree as _ET
                        _tree = _ET.parse(raw)
                        _root = _tree.getroot()
                        _nids = [n.get("id") for frag in _root.iter("fragment") for n in frag.findall("n") if n.get("id")]
                        if len(_nids) == _km.GetNumAtoms():
                            _idx = {nid: i for i, nid in enumerate(_nids)}
                            for _b in _root.iter("b"):
                                if _b.get("Order") == "1.5" and _b.get("B") in _idx and _b.get("E") in _idx:
                                    _rb = _km.GetBondBetweenAtoms(_idx[_b.get("B")], _idx[_b.get("E")])
                                    if _rb is not None:
                                        if _rb.GetBondType() == Chem.BondType.DOUBLE:
                                            _b.set("Order", "2")
                                        else:
                                            _b.attrib.pop("Order", None)
                                        _b.attrib.pop("Display", None)
                                        _b.attrib.pop("Display2", None)
                            _tree.write(raw, encoding="unicode")
            except Exception:
                pass
    try:
        expected = expected_identities(smiles=smiles)
    except Exception:
        expected = None
    def judge(path):
        return _judge_layout(path, expected)
    tidy_small_molecule(raw, smiles)
    cx = "|" in smiles
    refused = []                     # layout-B9: (layout, why it was not used) -- said in the note, never dropped
    def draw(m, name):
        """A mol with 2D coordinates -> CDXML through Indigo; None when Indigo refuses it (reason kept)."""
        mol, dst = os.path.join(tmp, f"{tag}-{name}.mol"), os.path.join(tmp, f"{tag}-{name}.cdxml")
        open(mol, "w").write(_mol_block(m))
        ok, err = indigo(["--infile", mol], dst)
        if not ok:
            refused.append((name, f"Indigo refused it: {_indigo_refusal(err)}"))
            return None
        if cx and _enhanced_stereo(dst) != _enhanced_stereo(raw):
            refused.append((name, "it lost the &/or stereo marks of the CXSMILES"))
            return None
        return dst
    # v45: a hand-drawn template (--template) comes first: kept when it reads back as the SMILES and is
    # not clearly worse than the usual layout (layout-B8: through v45 its defects were never compared)
    tpl = None
    if template:
        try:
            tmol, cover = template_layout(smiles, template)
            tdst = draw(tmol, "template") if tmol is not None else None
            if tdst:
                tid, td = judge(tdst)
                if tid is not False:
                    own = {k[len("_template_own_"):]: (v if k.endswith("spread") else int(v))
                           for k, v in tmol.GetPropsAsDict(includePrivate=True).items() if k.startswith("_template_own_")}
                    tpl = (tdst, td, cover, own if len(own) == 5 else None)
            if tpl is None:
                why = "".join(f"; {w}" for n, w in refused if n == "template")
                sys.stderr.write(f"WARNING: --template {os.path.basename(template)}: "
                                 + (f"shares only {cover * 100:.0f} % of the atoms (less than 60 %)" if cover < 0.6 else
                                    f"shares {cover * 100:.0f} % of the atoms, but the drawing laid out on it was not "
                                    f"usable (it did not read back as the SMILES{why})")
                                 + "; the usual layout is used.\n")
        except Exception as ex:
            sys.stderr.write(f"WARNING: --template could not be used ({type(ex).__name__}: {ex}); the usual layout is used.\n")
        if tpl is not None and _layout_score(tpl[1], True) == 0:
            shutil.copy(tpl[0], raw)
            return "template", (f"layout: {tpl[2] * 100:.0f} % of the atoms placed on the hand-drawn template "
                                f"{os.path.basename(template)} ({_describe_defects(tpl[1])})")
    eng, note = _usual_layout(smiles, raw, tmp, tag, cx, judge, draw, refused)
    if tpl is None:
        return eng, note
    tdst, td, cover, own = tpl
    # layout-B8 (v46): the template drawing READ BACK as the SMILES (tpl is None otherwise); it never loses to
    # a usual layout that does not -- that is exactly the case in which the author is told to supply a hand
    # drawing. Only a usual layout that reads back (or cannot be read here) may beat it on collisions.
    iu, du = judge(raw)
    tn = os.path.basename(template)
    if iu is not False and _clearly_worse(td, du, own):
        msg = (f"the hand-drawn template {tn} was NOT used: laid out on it ({cover * 100:.0f} % of the atoms), the "
               f"structure measured {_describe_defects(td)} (the drawing itself: {_describe_defects(own)}), clearly "
               f"worse than the usual layout ('{eng}': {_describe_defects(du)}); this structure is not in the "
               f"series' orientation.")
        sys.stderr.write(f"WARNING: --template {msg}\n")
        return eng, (f"{note} -- " if note else "layout: ") + msg
    shutil.copy(tdst, raw)
    return "template", (f"layout: {cover * 100:.0f} % of the atoms placed on the hand-drawn template {tn} "
                        f"({_describe_defects(td)})"
                        + ("" if _layout_score(td, True) <= _layout_score(du, True) else
                           f"; kept although the usual layout ('{eng}') measured {_describe_defects(du)}: one "
                           f"orientation across the series comes first, and the template's layout is not clearly worse"))


def _usual_layout(smiles, raw, tmp, tag, cx, judge, draw, refused):
    """build_from_smiles without a --template: -> (engine, note); the chosen drawing is left at `raw`."""
    # A steroid is drawn in the customary IUPAC orientation (alpha below, beta above the plane
    # only there). stereo-B6: through v45 the template layout was dropped whenever it measured more defects
    # than Indigo's (21 of 205 textbook steroids, none then in that orientation); the usual engines' layouts
    # are now turned into that orientation too, and the orientation gives way only to a clearly better layout.
    cands, steroid = [], False
    try:
        sm = steroid_template_mol(smiles)
        if sm is not None:
            steroid = True
            sdst = draw(sm, "steroid")
            if sdst:
                sid, sd = judge(sdst)
                if sid is not False and _layout_score(sd, True) == 0:
                    shutil.copy(sdst, raw)
                    return "steroid-template", "layout: steroid skeleton drawn in the customary orientation (rings A/B bottom left, D top right)"
                cands.append(("steroid-template", sdst, _layout_score(sd, sid is not False), sid, sd))
    except Exception:
        pass
    id0, d0 = judge(raw)
    # v46: a tetrapyrrole is drawn as a square (the hand-drawn way); kept when it reads back as the SMILES and
    # has no more defects than the generator's own layout
    if not steroid and not cx:
        try:
            tm = tetrapyrrole_template_mol(smiles)
            tdst = draw(tm, "tetrapyrrole-template") if tm is not None else None
            if tdst:
                tid, tdd = judge(tdst)
                if tid is not False and _layout_score(tdd, True) <= _layout_score(d0, id0 is not False):
                    shutil.copy(tdst, raw)
                    return "tetrapyrrole-template", ("layout: tetrapyrrole macrocycle drawn as a square (a pyrrole on "
                                                     "each corner, N inward, meso carbons mid-edge)")
        except Exception:
            pass
    if id0 is None and d0 is None and not cands:
        return "indigo", None                              # no RDKit: nothing can be read, nothing chosen
    s0 = _layout_score(d0, id0 is not False)
    # A CXSMILES keeps Indigo's drawing -- unless that drawing is NOT the pinned structure; then the RDKit
    # layouts may replace it, but only one that reads back as pinned. Measured 2026-12-12: Indigo puts a
    # coordinate-less wU/wD on its own layout and draws the OTHER atropisomer of the one RDKit reads from the
    # string (BINOL, wU and wD both; RDKit reads one atropisomer from 12 of 12 atom orders of the same string),
    # while RDKit's layout written as a MOL file and opened by Indigo keeps the pinned one. Not for a string
    # with enhanced-stereo groups, which the MOL file RDKit writes here would drop without the reading noticing.
    cx_fallback = False
    if cx and id0 is False:
        try:
            from rdkit import Chem
            m_cx = Chem.MolFromSmiles(smiles)
            cx_fallback = m_cx is not None and not m_cx.GetStereoGroups()
        except Exception:
            cx_fallback = False
    if not steroid and (s0 == 0 or (cx and not cx_fallback)):
        return "indigo", None
    cands.insert(0, ("indigo", raw, s0, id0, d0))
    def customary():                                       # equal scores: the bond lengths nearer alike
        return min((c for c in cands if c[0].startswith("steroid-") and c[3] is not False),
                   key=lambda c: (c[2], c[4]["spread"] if c[4] else 0.0), default=None)
    if steroid:
        try:                                               # Indigo's own layout, turned into the customary orientation
            im = _coords_from_drawing(raw, smiles)
            if im is not None and onto_steroid_core(im):
                p = draw(im, "steroid-indigo")
                if p:
                    ip, dp = judge(p)
                    cands.append(("steroid-indigo", p, _layout_score(dp, ip is not False), ip, dp))
        except Exception:
            pass
    run_engines = (not cx or cx_fallback) and (s0 > 0 or (steroid and (customary() or (0, 0, 1))[2] > 0))
    try:
        from rdkit import Chem
        from rdkit.Chem import rdCoordGen, rdDepictor
        # v45: a fourth engine -- RDKit with its library of ring-system templates. Measured 2026-12-12 on the
        # 62 textbook natural products whose layout had an overlap or a crossing: better on 7 (morphinans,
        # bornanes), worse on 3, the same on 52. It only competes; the reading decides.
        try:
            rdDepictor.LoadDefaultRingSystemTemplates()
            engines = ("rdkit", "coordgen", "rdkit-templates")
        except Exception:
            engines = ("rdkit", "coordgen")
        for name in (engines if run_engines else ()):
            # v49: explicit [H] stay atoms. Through v48 the default parse dropped them, so whenever Indigo's own
            # layout was refused (an iminium C=[N+] is enough) the drawing had fewer atoms than the SMILES and
            # mechanism_step refused to draw an arrow given by atom index (seen on a PLP quinonoid step).
            _ps = Chem.SmilesParserParams()
            _ps.removeHs = False
            m = Chem.MolFromSmiles(smiles, _ps)
            if m is None:
                break
            if name == "coordgen":
                rdCoordGen.AddCoords(m)
            elif name == "rdkit-templates":
                rdDepictor.SetPreferCoordGen(False)
                rdDepictor.Compute2DCoords(m, useRingTemplates=True)
            else:
                rdDepictor.SetPreferCoordGen(False)
                rdDepictor.Compute2DCoords(m)
            if steroid and onto_steroid_core(m):           # same defects, customary orientation
                name = "steroid-" + name
            dst = draw(m, name)
            if dst:
                idn, dn = judge(dst)
                if cx_fallback and idn is not True:
                    continue                                # a CXSMILES: only a drawing that reads as pinned
                cands.append((name, dst, _layout_score(dn, idn is not False), idn, dn))
    except Exception:
        pass
    best = min(cands, key=lambda c: c[2])                   # ties keep the earlier engine
    tail = ""
    if steroid:
        cb = customary()
        if cb is not None and not (cb[2] > best[2] and _clearly_worse(cb[4], best[4])):
            best = cb
        elif best[3] is not False:
            tail = (" The steroid skeleton is NOT in the customary orientation: " +
                    ("no layout in that orientation could be drawn as the SMILES." if cb is None else
                     f"the best layout in that orientation ('{cb[0]}': {_describe_defects(cb[4])}) is clearly worse."))
    # v46: still a measured defect -> more candidates (cage_layout.py), judged the same way (identity with the
    # axes, defects), taken only when strictly better. A layout in the customary steroid orientation is only
    # relaxed, so it keeps that orientation.
    if best[3] is not False:
        relax_only = best[0].startswith("steroid-")
        more = more_layouts(smiles, best[1], best[4], tmp, tag, lambda args, dst: _indigo_build(args, dst, tmp, tag),
                            judge, steroid=relax_only)
        if more is not None:
            name = (best[0] + "+relax") if relax_only else ("cage:" + more[0])
            cands.append((name, more[1], _layout_score(more[3], more[2] is not False), more[2], more[3]))
            best = cands[-1]
    if best[0] != "indigo":
        shutil.copy(best[1], raw)
    said = "; ".join(f"{n}: {'NOT the pinned structure, ' if i is False else ''}{_describe_defects(d)}"
                     for n, _, _, i, d in cands) + "".join(f"; {n}: not used, {why}" for n, why in refused)
    if best[3] is False:
        note = ("layout: NO engine drew the pinned structure (" + said + "). The readback gate will refuse this "
                "drawing; this structure needs coordinates drawn by hand.")
    else:
        note = (("layout: steroid skeleton drawn in the customary orientation (rings A/B bottom left, D top right); "
                 if best[0].startswith("steroid-") else "layout: ")
                + f"engine '{best[0]}' chosen by reading each drawing back (" + said + ")"
                + ("" if best[2] == 0 else ". What remains is a limit of automatic layout for this ring system: "
                   "for a submission figure, take the coordinates from a hand-drawn ChemDraw file. "
                   "(Measured on a natural-product textbook's 1,263 compounds: 134 had such a defect after the "
                   "stock engines -- bridged and caged polycycles, morphinans and large rings; ChemDraw's Clean Up "
                   "did not remove them; see cage_layout.py for what the v46 search left.)")
                + (f"; the bond-length spread leaves out {best[4]['by_design']} bond(s) a textbook template draws "
                   f"short on purpose (all bonds: {best[4]['spread_raw'] * 100:.0f} % apart)" if best[4] and best[4].get("by_design") else "")
                + (f"; {best[4]['crossing_by_design']} crossing drawn on purpose, as the textbook draws this skeleton "
                   f"(all crossings: {best[4]['crossing_raw']})" if best[4] and best[4].get("crossing_by_design") else ""))
    return best[0], note + tail


def off_bisector_bonds(cdxml, limit=20.0):
    """How many bonds leave a ring atom (two ring bonds, one more bond) more than `limit` degrees away from the
    bisector of the ring atom's outside angle. Not a layout defect (layout_defects): a drawing can be right
    with one. Used to keep the SERIES layout from making it worse. v46, measured 2026-12-12: laid out on an
    earlier drawing, 12 of the lab's 71 tetrapyrroles kept an earlier atom's place for a C=O or a D (40 deg
    off); the usual layouts had none."""
    import math
    try:
        from rdkit import Chem, rdBase
        with rdBase.BlockLogs():
            ms = [x for x in Chem.MolsFromCDXMLFile(cdxml, sanitize=False, removeHs=False) if x is not None]
    except Exception:
        return 0
    n = 0
    for m in ms:
        try:
            m.UpdatePropertyCache(False)
            Chem.FastFindRings(m)
            c = m.GetConformer()
        except Exception:
            continue
        ri = m.GetRingInfo()
        for a in m.GetAtoms():
            if not a.IsInRing() or a.GetDegree() != 3:
                continue
            nb = [x.GetIdx() for x in a.GetNeighbors()]
            ex = [j for j in nb if not ri.NumBondRings(m.GetBondBetweenAtoms(a.GetIdx(), j).GetIdx())]
            rg = [j for j in nb if j not in ex]
            if len(ex) != 1 or len(rg) != 2:
                continue
            p = c.GetAtomPosition(a.GetIdx())
            u = []
            for j in rg:
                q = c.GetAtomPosition(j)
                d = math.hypot(q.x - p.x, q.y - p.y) or 1.0
                u.append(((q.x - p.x) / d, (q.y - p.y) / d))
            bx, by = -(u[0][0] + u[1][0]), -(u[0][1] + u[1][1])
            q = c.GetAtomPosition(ex[0])
            ex_, ey = q.x - p.x, q.y - p.y
            if abs(math.degrees(math.atan2(bx * ey - by * ex_, bx * ex_ + by * ey))) > limit:
                n += 1
    return n


SERIES_MIN_COVER = 0.6


def series_layout(smiles, raw, tmp, tag, earlier, usual, min_cover=SERIES_MIN_COVER, timeout=2):
    """v46: lay a structure out on the drawing of one drawn EARLIER in the same figure when the two share
    >= `min_cover` of this structure's heavy atoms (template_layout: largest common substructure, the earlier
    drawing's coordinates kept). The earlier drawing sharing the most wins; a tie goes to the later one.
    Kept when it reads back as the SMILES and has no more measured defects (layout_defects) and no more bonds
    off the bisector of a ring angle (off_bisector_bonds) than the layout `raw` already holds (`usual` = what
    build_from_smiles chose for it); otherwise that layout, turned as a whole onto the earlier drawing, is
    tried. -> (engine, note).

    Why (2026-12-12, the lab's own figures): a pathway drawn by hand keeps one scaffold in one orientation
    from compound to compound; laid out one by one, each member is turned its own way."""
    import collections
    eng0, note0 = usual
    try:
        from rdkit import Chem, rdBase
        m = Chem.MolFromSmiles(smiles.split("|")[0].strip())
        if m is None:
            return usual
        n = m.GetNumAtoms()                      # the denominator of the cover (_template_match)
        mine = collections.Counter(a.GetSymbol() for a in m.GetAtoms())
        best = None
        for k, path in enumerate(earlier):
            if not path or not os.path.exists(path):
                continue
            # an upper bound before any MCS: shared atoms cannot outnumber the elements both have
            with rdBase.BlockLogs():
                ts = [t for t in Chem.MolsFromCDXMLFile(path, sanitize=False, removeHs=False) if t is not None]
            theirs = collections.Counter(a.GetSymbol() for t in ts for a in t.GetAtoms() if a.GetAtomicNum() > 0)
            if sum(min(c, theirs[e]) for e, c in mine.items()) < min_cover * n:
                continue
            tmol, cover = template_layout(smiles, path, min_cover=min_cover, timeout=timeout, alike=True)
            if tmol is not None and (best is None or cover >= best[0]):
                best = (cover, k, tmol)
        if best is None:
            return usual
        cover, k, tmol = best
        tmol.SetIntProp("_MolFileChiralFlag", 1)
        smol, sdst = os.path.join(tmp, f"{tag}-series.mol"), os.path.join(tmp, f"{tag}-series.cdxml")
        open(smol, "w").write(Chem.MolToMolBlock(tmol))
        if not _indigo_build(["--infile", smol], sdst, tmp, tag)[0]:
            return usual
        expected = expected_identities(smiles=smiles)
        sid, sd = _judge_layout(sdst, expected)
        id0, d0 = _judge_layout(raw, expected)
    except Exception as ex:
        return eng0, ((note0 + "; ") if note0 else "") + f"series layout not tried ({type(ex).__name__}: {ex})"
    ob_s, ob_0 = off_bisector_bonds(sdst), off_bisector_bonds(raw)
    if sid is not False and _layout_score(sd, True) <= _layout_score(d0, id0 is not False) and ob_s <= ob_0:
        shutil.copy(sdst, raw)
        return "series", (f"layout: {cover * 100:.0f} % of the atoms placed on the drawing of structure {k + 1} of this "
                          f"figure, so the series keeps one orientation ({_describe_defects(sd)})")
    why = ("it did not read back as the SMILES" if sid is False else
           f"{ob_s} bond(s) off the bisector of their ring angle against {ob_0}" if ob_s > ob_0 and
           _layout_score(sd, True) <= _layout_score(d0, id0 is not False) else
           f"{_describe_defects(sd)} against {_describe_defects(d0)}")
    # second way: the layout already chosen, turned (or mirrored) AS A WHOLE onto the earlier drawing. Nothing
    # moves relative to anything else, so it cannot add a defect; measured 2026-12-12 on the lab's
    # tetrapyrroles, the first way was refused for 12 of 58 (a bond between two shared atoms that the
    # earlier drawing does not have came out 1.09 bond long; an R group landed on another atom).
    try:
        rig = _rigid_onto(smiles, raw, earlier[k], min_cover, timeout)
        if rig is not None and rig[3] < rig[2] - 0.05:
            rmol, rcov, before, after = rig
            rmol.SetIntProp("_MolFileChiralFlag", 1)
            rpath, rdst = os.path.join(tmp, f"{tag}-series-rigid.mol"), os.path.join(tmp, f"{tag}-series-rigid.cdxml")
            open(rpath, "w").write(Chem.MolToMolBlock(rmol))
            if _indigo_build(["--infile", rpath], rdst, tmp, tag)[0]:
                rid, rd_ = _judge_layout(rdst, expected)
                if rid is not False and _layout_score(rd_, True) <= _layout_score(d0, id0 is not False):
                    shutil.copy(rdst, raw)
                    return "series", (f"layout: the usual layout turned as a whole onto the drawing of structure {k + 1} "
                                      f"of this figure ({rcov * 100:.0f} % shared atoms, {before:.2f} -> {after:.2f} bond "
                                      f"apart), so the series keeps one orientation; laid out on that drawing it had "
                                      f"{why}")
    except Exception:
        pass
    return eng0, (((note0 + "; ") if note0 else "") +
                  f"series: the layout on structure {k + 1} of this figure ({cover * 100:.0f} % shared) was not used -- "
                  + why)


def _rigid_onto(smiles, drawn_cdxml, template_path, min_cover=SERIES_MIN_COVER, timeout=2):
    """The layout in `drawn_cdxml` turned (or mirrored, when that fits better) as a whole so that the atoms
    it shares with the drawing in `template_path` lie as near as they can to where that drawing has them.
    -> (mol of the SMILES -- its own stereo -- carrying the turned coordinates, cover, RMSD before, RMSD
    after, in bond lengths) or None."""
    import math
    from rdkit import Chem, rdBase
    from rdkit.Chem import rdDepictor
    from rdkit.Geometry import Point3D
    m = Chem.MolFromSmiles(smiles.split("|")[0].strip())
    if m is None:
        return None
    mh = _mol_keeping_written_h(smiles.split("|")[0].strip())
    if mh is None or mh.GetNumAtoms() != m.GetNumAtoms():
        return None              # an H written out would be lost by turning the H-stripped drawing: not tried
    with rdBase.BlockLogs():
        ds = [x for x in Chem.MolsFromCDXMLFile(drawn_cdxml, sanitize=False, removeHs=False) if x is not None]
        if not ds:
            return None
        d = ds[0]
        for x in ds[1:]:
            d = Chem.CombineMols(d, x)
        try:
            Chem.SanitizeMol(d)
            d = Chem.RemoveHs(d)
        except Exception:
            return None
    match = d.GetSubstructMatch(m)
    if len(match) != m.GetNumAtoms() or not d.GetNumConformers():
        return None
    cd = d.GetConformer()
    P = [(cd.GetAtomPosition(j).x, cd.GetAtomPosition(j).y) for j in match]
    best = _template_match(m, template_path, timeout, alike=True)
    if best is None or best[0] < min_cover:
        return None
    cover, t, mm, tm = best
    ct = t.GetConformer()
    def median_bond(pts, mol, idx):
        L = sorted(math.dist(pts[idx(b.GetBeginAtomIdx())], pts[idx(b.GetEndAtomIdx())]) for b in mol.GetBonds())
        return L[len(L) // 2] if L else 1.0
    T = [(ct.GetAtomPosition(i).x, ct.GetAtomPosition(i).y) for i in range(t.GetNumAtoms())]
    kp, kt = 1.5 / (median_bond(P, m, lambda i: i) or 1.0), 1.5 / (median_bond(T, t, lambda i: i) or 1.0)
    P = [(x * kp, y * kp) for x, y in P]
    A, B = [P[i] for i in mm], [(T[j][0] * kt, T[j][1] * kt) for j in tm]
    cb = (sum(x for x, _ in B) / len(B), sum(y for _, y in B) / len(B))
    # the turn is rounded to the drawing's own grid: 30 deg (bonds stay horizontal / vertical / +-30 / +-60),
    # 90 deg for a tetrapyrrole square. Measured 2026-12-12: an unrounded fit of a tetrapyrrole carrying two
    # sugars tilted its square by about 15 deg (the sugars pulled the fit), and four later members of the
    # series were laid out on the tilted square.
    step = math.radians(90 if m.HasSubstructMatch(Chem.MolFromSmarts(_TETRAPYRROLE_Q)) else 30)
    def fit(pts):
        A_ = [pts[i] for i in mm]
        ca = (sum(x for x, _ in A_) / len(A_), sum(y for _, y in A_) / len(A_))
        sxx = sum((a[0] - ca[0]) * (b[0] - cb[0]) + (a[1] - ca[1]) * (b[1] - cb[1]) for a, b in zip(A_, B))
        sxy = sum((a[0] - ca[0]) * (b[1] - cb[1]) - (a[1] - ca[1]) * (b[0] - cb[0]) for a, b in zip(A_, B))
        th = round(math.atan2(sxy, sxx) / step) * step
        c, s_ = math.cos(th), math.sin(th)
        moved = [((x - ca[0]) * c - (y - ca[1]) * s_ + cb[0], (x - ca[0]) * s_ + (y - ca[1]) * c + cb[1]) for x, y in pts]
        r = math.sqrt(sum(math.dist(moved[i], b) ** 2 for i, b in zip(mm, B)) / len(B))
        return r, moved
    ca0 = (sum(x for x, _ in A) / len(A), sum(y for _, y in A) / len(A))
    before = math.sqrt(sum(math.dist((a[0] - ca0[0] + cb[0], a[1] - ca0[1] + cb[1]), b) ** 2 for a, b in zip(A, B)) / len(B))
    turned, mirrored = fit(P), fit([(-x, y) for x, y in P])
    after, pts = min(turned, mirrored, key=lambda z: z[0])
    rdDepictor.Compute2DCoords(m)
    conf = m.GetConformer()
    for i, (x, y) in enumerate(pts):
        conf.SetAtomPosition(i, Point3D(x, y, 0.0))
    return m, cover, before, after


def _count_wavy_bonds(cdxml_path):
    """Bonds drawn wavy (Display="Wavy"): an R-group's attachment, an undefined centre."""
    try:
        return len(re.findall(r'<b\b[^>]*\bDisplay="Wavy"', open(cdxml_path, encoding="utf-8", errors="replace").read()))
    except OSError:
        return 0


def render(smiles=None, cdxml_in=None, out="out.png", fmt="PNG", keep_cdxml=None,
           clean=True, verbose=True, timeout=600, landscape=False, acs_margin=True, auto_page=True,
           keep_png=None, pdf_refusal_hint="", place=True, readback="gate", identity=None,
           flatten=False, keep_chemdraw_cdxml=None, template=None, pad_png=True):
    """`keep_png` (SVG and PDF): also keep the PNG ChemDraw saved from the same open document --
    the gates' oracle -- at that path. The SVG -> EMF route needs it as its ink oracle.
    `pad_png` (v47, PNG only): ChemDraw's PNG is cropped to the drawing and keeps about 2 pt of border
    (measured 1.7-2.2 pt on five exports), so its canvas is padded until all four margins are >= 28.8 pt
    at the file's own resolution, and the four numbers are printed. False (`--no-pad`) only measures --
    for a caller that tiles PNGs itself. The oracle PNG (`keep_png`) is never padded: the gates measure it."""
    fmt = fmt.upper()
    if fmt not in SAVE_TYPES:
        sys.exit(f"ERROR: --format {fmt!r} is not one of {' | '.join(SAVE_TYPES)} (| EMF via the CLI)")
    ok, detail = chemdraw_available()
    if not ok:
        sys.exit(f"ERROR: {detail}")
    tmp = tempfile.mkdtemp(prefix="cdrender_")
    layout_note = layout_engine = None
    try:
        if cdxml_in:
            raw = cdxml_in
        else:
            if not smiles:
                sys.exit("ERROR: give --smiles or --cdxml-in")
            raw = os.path.join(tmp, "raw.cdxml")
            layout_engine, layout_note = build_from_smiles(smiles, raw, tmp, template=template)
            ud = unspecified_double_bonds(smiles)
            if ud:
                how = ("drawn with a WAVY bond beside it (IUPAC 2006 ST-4.4)" if EITHER_STYLE == "wavy"
                       else "drawn CROSSED (CSS_EITHER_STYLE=crossed)")
                sys.stderr.write(f"WARNING: {len(ud)} double bond(s) can be E or Z and the SMILES does not say which "
                                 f"(atoms {', '.join(f'{i}={j}' for i, j in ud)}): {how}, the sign for 'either'. "
                                 f"Write / and \\ in the SMILES if the geometry is known.\n")
        # a name no document of the user's will have: it is how ChemDraw is asked for OUR document
        norm = os.path.join(tmp, f"{DOC_PREFIX}{os.getpid()}-{int(time.time() * 1000) % 10 ** 9}.cdxml")
        counts = normalize_cdxml(raw, norm)
        # v53: an open double bond gets the IUPAC wavy mark before ChemDraw sees it (only a drawing this tool made
        # from a SMILES; an author's CDXML is never changed). The wavy bond keeps Clean Up off, as any wavy bond does.
        open_marked = 0
        if smiles and not cdxml_in and EITHER_STYLE == "wavy":
            n_w, n_x = either_to_wavy_file(norm, smiles)
            open_marked = n_w or 0
            if n_w:
                sys.stderr.write(f"NOTE: {n_w} open double bond(s) marked wavy: ChemDraw 22 gives such a bond an E or Z in its "
                                 f"own SMILES, so the identity check accepts that E/Z for those bonds only (nothing else is "
                                 f"relaxed). A SMILES or name copied out of ChemDraw for this drawing may say E or Z.\n")
            if n_w is None:
                sys.stderr.write(f"WARNING: open double bond(s) left as the layout drew them: {n_x}\n")
            elif n_x:
                sys.stderr.write(f"NOTE: {n_x} open double bond(s) kept CROSSED: no single bond beside them may carry "
                                 f"the wavy mark (a stereocentre or another open double bond on every side)\n")
        n_wavy = _count_wavy_bonds(norm)
        # v46: one test for every reason not to run ChemDraw's Clean Up (clean_up_skip_reason): a layout from the
        # search, the tetrapyrrole square, a wavy bond in the drawing
        why_no_clean = (clean_up_skip_reason(layout_engine, n_wavy, _scheme_shape(norm) if cdxml_in else None)
                        if clean else None)
        if why_no_clean:
            clean = False
            if clean_up_for_layout(layout_engine or ""):          # the drawing's wavy bonds, not its layout
                sys.stderr.write(f"NOTE: {why_no_clean}\n")
            else:
                layout_note = ((layout_note + "; ") if layout_note else "") + why_no_clean
        # v40: a drawing this tool laid out itself is moved clear of the CDXML origin (see
        # PLACE_MARGIN_PT). An author's CDXML is never moved; it gets a warning instead.
        # v43: a structure built from a SMILES is brought to the ACS bond length BEFORE it is placed
        scaled = scale_generator_cdxml(norm) if cdxml_in else scale_own_cdxml(norm)
        if isinstance(scaled, str):
            sys.stderr.write(f"WARNING: {scaled}\n")
            scaled = None
        elif cdxml_in and scaled and abs(scaled[0] - scaled[1]) > 0.05:
            print(f"  generator-written CDXML drawn at {scaled[0]:.2f} pt bonds: scaled to {scaled[1]:.2f} pt (ACS). "
                  f"A file ChemDraw wrote is never rescaled.")
        placed, not_moved = None, None
        if place:
            # 2 pt to spare: ChemDraw's tidying moves labels by a point or two, and a second pass costs a
            # second export
            placed = place_cdxml(norm, margin=PLACE_MARGIN_PT + 2.0, only_if_short=bool(cdxml_in))
            if placed is None:
                not_moved = cdxml_unknown_position_attrs(open(norm, encoding="utf-8", errors="replace").read())
                sys.stderr.write(f"WARNING: not moved clear of the page corner -- the CDXML holds position-like "
                                 f"attribute(s) this tool has not classified: {not_moved}. Moving only the "
                                 f"objects it knows would pull the figure apart.\n")
        warn = corner_warning(norm)
        if warn:
            sys.stderr.write(warn + "\n")
        # v45b: a capital-P DrawingSpace="Poster" is ignored by ChemDraw; said before ChemDraw opens the file
        spell_text, _ = poster_spelling_report(norm)
        if spell_text:
            sys.stderr.write("WARNING: " + spell_text + ".\n")
        if landscape:
            force_landscape(norm)
        # v43: right and bottom get their margin from the PAGE (left and top got theirs by moving)
        landscape, pages, page_note = choose_page(norm, landscape=landscape, auto=auto_page and place)
        if keep_cdxml:
            shutil.copy(norm, keep_cdxml)
        # Reported upstream (cdxml-toolkit, operations > macOS), NOT reproduced here because
        # reproducing it means leaving a modal alert in the user's ChemDraw: a document naming
        # a font this Mac lacks stops ChemDraw on a "font is not available" alert, and the
        # AppleEvent then waits out its whole timeout. Say so BEFORE launching, so that a hang
        # has its explanation on screen.
        missing_fonts = cdxml_missing_fonts(norm)
        if missing_fonts:
            sys.stderr.write(f"WARNING: the CDXML names font(s) this Mac does not have: {missing_fonts}. "
                             "ChemDraw for macOS is reported to stop on a 'font is not available' "
                             "alert for such a file; if this render hangs, dismiss the alert in "
                             "ChemDraw (or replace the font in the CDXML's <fonttable>).\n")
        out = os.path.abspath(out)
        saves = [(out, fmt)]
        oracle_png = None
        if fmt in ("SVG", "PDF"):
            # the PNG of the SAME open document: the size oracle for the SVG gate, the ink oracle
            # for the PDF gate (v40)
            oracle_png = os.path.join(tmp, "oracle.png")
            saves.append((oracle_png, "PNG"))
        # 🔴 Delete any existing file at the output path FIRST. The success check
        # below is "the file is there and non-empty", and a stale file from an
        # earlier run satisfies it even when ChemDraw wrote nothing at all.
        # Measured: a failed render reported "wrote … 33263 bytes" while the file
        # on disk was the previous RDKit render — an imitation about to ship
        # labelled as ChemDraw output. Existence is not evidence of this run.
        if os.path.exists(out):
            os.remove(out)
        saved_x = os.path.join(tmp, f"{DOC_PREFIX}saved-{os.getpid()}.cdxml")
        def drive(doc, do_clean, back):
            with _ChemDrawLock():
                return subprocess.run(["osascript", "-e",
                                       _applescript(doc, saves, do_clean, timeout, acs_margin,
                                                    readback=(readback != "off"), cdxml_out=back)],
                                      capture_output=True, text=True)
        # v43: ChemDraw always saves its own CDXML back -- the edge check and the offline readback
        # both read it
        r = drive(norm, clean, saved_x)
        # v43: Clean Up Structure can CHANGE the structure. Measured 2026-12-08: a 18-membered ring
        # went in with its E double bond drawn E (read back as pinned) and came out of Clean Up read
        # as another stereoisomer by ChemDraw and by RDKit alike. If the drawing was right before and
        # is not after, Clean Up is undone for this figure -- and said.
        clean_undone = False
        if clean and readback != "off" and os.path.exists(saved_x) and os.path.getsize(saved_x) > 0:
            try:
                id0 = identity
                if cdxml_in and not id0:
                    b0 = os.path.splitext(os.path.abspath(cdxml_in))[0] + ".identity.json"
                    id0 = b0 if os.path.exists(b0) else None
                exp0 = expected_identities(smiles=None if cdxml_in else smiles, identity_json=id0, open_ok=bool(open_marked))
            except Exception:
                exp0 = None
            if exp0:
                pre, post = offline_read(norm), offline_read(saved_x)
                if (pre["ok"] and post["ok"]
                        and compare_keys(pre["keys"], exp0, axes=pre.get("axes"), open_core=pre.get("open"))["status"] == "same"
                        and compare_keys(post["keys"], exp0, axes=post.get("axes"),
                                         open_core=post.get("open"))["status"] in ("stereo", "isotope", "missing")):
                    for pth, _ in saves:
                        if os.path.exists(pth):
                            os.remove(pth)
                    os.remove(saved_x)
                    r = drive(norm, False, saved_x)
                    clean_undone = True
        # v43, second pass. Placing the CDXML before ChemDraw sees it cannot promise the margin:
        # Clean Up and the ACS bond length move and resize the drawing (measured 2026-12-08: glutamic
        # acid placed at 28.8 pt came back with its left label at 24.7 pt, SAM with its top at 19.6 pt).
        # What ChemDraw saved carries ChemDraw's own box for every label, so the shortfall there is
        # exact: move THAT document by it and export again, this time with nothing left to tidy.
        sent_name = os.path.basename(norm)
        second_pass, extra_passes = None, 0
        # v43c: not once but until it holds (at most MAX_EXTRA_PASSES). A caption centred on its anchor
        # that reaches past the LEFT page boundary is broken into more lines by ChemDraw so that it fits;
        # moved clear, it is laid out wider and reaches left again. Measured 2026-12-08 on an author's
        # file: 157.8 pt wide with its centre at x = 100.3; 202.7 pt at 109.6; about 223 pt at 130.1.
        while (place and extra_passes < MAX_EXTRA_PASSES and os.path.exists(out) and os.path.exists(saved_x)
               and os.path.getsize(saved_x) > 0):
            e1 = cdxml_extent(saved_x)
            sx = open(saved_x, encoding="utf-8", errors="replace").read()
            if not e1 or cdxml_unknown_position_attrs(sx):
                break
            need = (max(0.0, PLACE_MARGIN_PT - e1[0]), max(0.0, PLACE_MARGIN_PT - e1[1]))
            move = need[0] > 0.05 or need[1] > 0.05
            need = tuple(v + 1.0 if v > 0.05 else 0.0 for v in need)
            norm2 = os.path.join(tmp, f"{DOC_PREFIX}{os.getpid()}-{int(time.time() * 1000) % 10 ** 9}"
                                      f"{'bcde'[extra_passes]}.cdxml")
            open(norm2, "w", encoding="utf-8").write(_translate_cdxml_text(sx, need[0], need[1]) if move else sx)
            # v43b: the page too is decided again HERE, on the page box ChemDraw wrote. What a file
            # says about its page is not what ChemDraw uses: 21 of the author's files declare a page
            # the size of their drawing (259 x 222 pt ...) and are opened on this Mac as a full sheet
            # taken from their print record (saved box "0 0 770 523").
            page2 = None
            if auto_page:
                landscape, p2, page2 = choose_page(norm2, landscape=landscape)
                pages = p2 or pages
                if page2:
                    page_note = (page_note + "\n  " if page_note else "") + page2 + " (decided on the page ChemDraw saved)"
            if not (move or page2):
                break
            saved_x2 = os.path.join(tmp, f"{DOC_PREFIX}saved{extra_passes + 2}-{os.getpid()}.cdxml")
            for pth, _ in saves:
                if os.path.exists(pth):
                    os.remove(pth)
            r = drive(norm2, False, saved_x2)
            sent_name = os.path.basename(norm2)
            extra_passes += 1
            second_pass = need if second_pass is None else (second_pass[0] + need[0], second_pass[1] + need[1])
            if os.path.exists(saved_x2) and os.path.getsize(saved_x2) > 0:
                saved_x = saved_x2
            else:
                break
        if not os.path.exists(out) or os.path.getsize(out) == 0:
            why = explain_osascript_error(r.stderr or r.stdout)
            sys.exit(f"ERROR: ChemDraw produced no output. osascript said: "
                     f"{(r.stderr or r.stdout).strip()}" + (f"\n  In plain words: {why}" if why else ""))
        fields = (r.stdout or "").rstrip("\n").split("\t")
        if os.environ.get("CSS_DEBUG_READBACK"):            # what ChemDraw answered, verbatim, for a post-mortem
            open(os.environ["CSS_DEBUG_READBACK"], "w", encoding="utf-8").write(fields[4] if len(fields) > 4 else "")
        others = left = margin_was = None
        if len(fields) >= 4:
            try:
                # an AppleScript real comes back with the locale's decimal mark
                others, left, margin_was = (int(fields[1]), int(fields[2]),
                                            float(fields[3].replace(",", ".")) / PT_TO_CD)
            except ValueError:
                pass
        if others is not None and left != others:
            # not fatal for the figure, but it is the one thing this tool promised not to do
            sys.stderr.write(f"WARNING: {others} other ChemDraw document(s) were open before this render "
                             f"and {left} are open after it. This tool closes only its own "
                             f"{DOC_PREFIX}* document; check ChemDraw.\n")
        # 🔴 Verify ChemDraw acted on OUR document, by name.
        # The first version of this check compared the PNG's aspect ratio with the
        # CDXML page box -- and fired a FALSE POSITIVE, because ChemDraw's PNG
        # export crops to CONTENT, not to the page rectangle, so the two aspects
        # are not supposed to match. The document name is exact evidence; a ratio
        # is a proxy, and the proxy was wrong about its own premise.
        got_name = fields[0] if fields else ""
        want_name = sent_name
        if got_name and got_name not in (want_name, os.path.splitext(want_name)[0]):
            if os.path.exists(out):
                os.remove(out)
            sys.exit(f"ERROR: ChemDraw reports it saved document {got_name!r}, but we opened "
                     f"{want_name!r} — it acted on a different document (a concurrent run, or a "
                     f"leftover front document). Output deleted.")
        # v43: the four margins, measured in what ChemDraw saved (its own label and caption boxes)
        edge_text, edge_short = (edge_report(saved_x) if os.path.exists(saved_x) and os.path.getsize(saved_x) > 0
                                 else (None, []))
        # v43: the bond length as DRAWN in what ChemDraw saved
        have_x = os.path.exists(saved_x) and os.path.getsize(saved_x) > 0
        bl = drawn_bond_lengths(saved_x if have_x else norm)
        bl_off = [v for v in bl if abs(v - acs1996.FIXED_LENGTH_PT) > 0.02 * acs1996.FIXED_LENGTH_PT]
        bl_gross = [v for v in bl if abs(v - acs1996.FIXED_LENGTH_PT) > 0.10 * acs1996.FIXED_LENGTH_PT]
        if bl and not cdxml_in and len(bl_gross) == len(bl):
            if os.path.exists(out):
                os.remove(out)
            sys.exit(f"ERROR: the structure is drawn at {sorted(bl)[len(bl) // 2]:.2f} pt bonds, not the ACS "
                     f"{acs1996.FIXED_LENGTH_PT} pt, after this tool scaled it; not shipping it under an ACS label.")
        over_text, over_n = (overlap_report(saved_x) if have_x else (None, 0))
        # v45b: what ChemDraw made of the labels, and double bonds drawn crossed -- in what it saved
        trap_text, trap_n = (label_trap_report(saved_x) if have_x else (None, 0))
        near_text, near_n = (near_report(saved_x) if have_x else (None, 0))      # v47: under 2 pt apart, symbols, frames
        # post-v47: repeated object ids, in what was SENT (ChemDraw may renumber on save and hide them) and in
        # what ChemDraw saved back
        dup_text, dup_n = duplicate_id_report(norm)
        if not dup_n and have_x:
            dup_text, dup_n = duplicate_id_report(saved_x)
        cross_text, cross_n = crossed_bond_report(saved_x if have_x else norm)
        # v43: the document as ChemDraw holds it (after Clean Up), for the author to open and edit
        if keep_chemdraw_cdxml:
            if os.path.exists(saved_x) and os.path.getsize(saved_x) > 0:
                shutil.copy(saved_x, keep_chemdraw_cdxml)
            else:
                sys.stderr.write("WARNING: ChemDraw did not save its CDXML back; --keep-chemdraw-cdxml wrote nothing\n")
        # v41: what ChemDraw itself reads from the drawing, against the identity that was pinned
        rb_level = rb_msg = None
        rb_extra = wit = None
        if readback != "off":
            # v47: the field ChemDraw's reading is judged by -- the whole-page SMILES, or, when that is short
            # of the page's molecules, the same document read one structure at a time
            rb_field, rb_each = per_structure_field(fields[4] if len(fields) > 4 else "")
            id_file = identity
            if cdxml_in and not id_file:
                beside = os.path.splitext(os.path.abspath(cdxml_in))[0] + ".identity.json"
                id_file = beside if os.path.exists(beside) else None
            try:
                expected = expected_identities(smiles=None if cdxml_in else smiles, identity_json=id_file,
                                               open_ok=bool(open_marked))
            except Exception as ex:
                expected, rb_level, rb_msg = None, "note", f"readback: NOT done -- the identity file could not be read ({ex})"
            if rb_level is None:
                rb_level, rb_msg = readback_verdict(rb_field, expected,
                                                    os.path.basename(id_file) if id_file else "--smiles",
                                                    per_structure=rb_each)
            # v43: the second reader -- the CDXML itself, read without ChemDraw's window
            have_saved = os.path.exists(saved_x) and os.path.getsize(saved_x) > 0
            off_reading = offline_read(saved_x if have_saved else norm)
            off_level, off_msg, off_compared = offline_verdict(
                off_reading, expected,
                os.path.basename(id_file) if id_file else "--smiles",
                what="the CDXML ChemDraw saved" if have_saved else
                     "the CDXML that was SENT to ChemDraw (ChemDraw did not save its own back)")
            m_cd = re.match(r"SMILES:\d+:(.*)$", rb_field, re.S)
            # v47: how many of the two readers found each pinned compound -- always said, never implied
            wit = witness_summary(rb_field, expected, off_reading, per_structure=rb_each)
            LAST_IDENTITY.clear()
            LAST_IDENTITY.update(wit)
            if not verbose and wit["level"] == "warn":      # a quiet caller still hears that a witness is missing
                sys.stderr.write("WARNING: " + wit["line"] + "\n")
            off_key_level = (offline_verdict(dict(off_reading, axes=None), expected, "keys")[0]
                             if off_level == "warn" and off_reading.get("ok") else off_level)
            rb_level, rb_msg = settle_readers(rb_level, rb_msg, off_level, off_msg, off_compared,
                                              saved_x if have_saved else norm, expected,
                                              cd_text=m_cd.group(1) if m_cd else None,
                                              off_keys=off_reading.get("keys"), off_key_level=off_key_level)
            refusals = [m for lv, m in ((rb_level, rb_msg), (off_level, off_msg)) if lv == "refuse"]
            if refusals and readback == "gate":
                if os.path.exists(out):
                    os.remove(out)
                sys.exit("ERROR: the drawing ChemDraw has is not the structure that was pinned; not shipping "
                         "it:\n  - " + "\n  - ".join(refusals) + "\n  Both readings are of the open document "
                         "(after its Clean Up, when that ran). If the drawing is right and the identity is out of date, "
                         "correct the identity file; --readback warn renders anyway and says so.")
            # v43: an identity was pinned and NEITHER reader held the drawing against it -> that is
            # not a pass. Through v42 this case printed "NOT done" and shipped the figure.
            cd_compared = rb_level in ("ok", "warn") or (rb_level == "note" and " agree exactly" in (rb_msg or ""))
            if expected is not None and not cd_compared and not off_compared and readback == "gate":
                if os.path.exists(out):
                    os.remove(out)
                sys.exit("ERROR: an identity is pinned for this drawing and nothing compared the drawing with "
                         "it; not shipping it:\n  - " + (rb_msg or "") + "\n  - " + off_msg + "\n  A figure that "
                         "was not checked is not a checked figure. --readback warn renders anyway and says so.")
            rb_extra = (off_level, off_msg)
        if fmt in ("PNG", "TIFF"):
            problems = raster_problems(out)
            if problems:
                os.remove(out)
                sys.exit(f"ERROR: ChemDraw's {fmt} is not a picture of the drawing; not shipping it:\n  - "
                         + "\n  - ".join(problems))
        transparent = flat_dpi = png_note = None
        if fmt == "PNG":
            transparent = png_is_transparent(out)
            if flatten and transparent:
                flat_dpi = flatten_png(out)
            png_note = png_margin.padded_report(out, pad=pad_png)       # v47, after --flatten: pads what ships
        if fmt.upper() == "PDF":
            problems = pdf_page_problems(out, norm)
            if problems:
                os.remove(out)
                sys.exit("ERROR: the PDF is not the whole drawing; not shipping it (the PNG would still "
                         "look complete, because PNG export crops to content and PDF export cuts at the "
                         "A4 page):\n  - " + "\n  - ".join(problems) + "\n  Fix: move every coordinate of "
                         "the CDXML by one (dx, dy) so the drawing sits inside the page (595 x 842 pt for a "
                         "DrawingSpace=\"Poster\" document; for any other, inside the clip rectangle the ink "
                         "check names, starting 28.8 pt from the origin); a drawing "
                         "wider than the page is laid out narrower, or given a landscape MacPrintInfo "
                         "copied from a CDXML ChemDraw saved after Page Setup > Landscape." + pdf_refusal_hint)
            if keep_png and oracle_png and os.path.exists(oracle_png):
                shutil.copy(oracle_png, keep_png)
            ink_info = {}
            ink = (pdf_ink_problems(out, oracle_png, info=ink_info) if oracle_png and os.path.exists(oracle_png)
                   else ["ChemDraw did not save the PNG the PDF is compared with"])
            if ink:
                os.remove(out)
                sys.exit("ERROR: the PDF and the PNG of the same ChemDraw document do not show the same "
                         "drawing; not shipping the PDF:\n  - " + "\n  - ".join(ink) + "\n  Fix: move every "
                         f"coordinate of the CDXML by one (dx, dy) so the smallest is >= {PLACE_MARGIN_PT} pt "
                         "(a --smiles render is placed there automatically unless --no-place), and keep the "
                         "drawing inside the clip rectangle named above." + pdf_refusal_hint)
        svg_note = None
        if fmt == "SVG":
            problems = svg_problems(out, norm, png=oracle_png)
            if problems:
                os.remove(out)
                sys.exit("ERROR: the SVG is not the whole drawing as editable text; not shipping it:\n  - "
                         + "\n  - ".join(problems))
            if keep_png:
                shutil.copy(oracle_png, keep_png)
            w, h = _svg_size_pt(out)
            svg_note = (f"  SVG gate: {len(_svg_texts(out))} label characters kept as <text>, "
                        f"{w:.1f} x {h:.1f} pt ({w / 72 * 25.4:.2f} x {h / 72 * 25.4:.2f} mm), "
                        f"size agrees with the PNG of the same document; cropped to content, no page")
        if verbose:
            print(f"wrote {out}  ({os.path.getsize(out)} bytes, {fmt}, ChemDraw {detail})"
                  + (f"  {png_note}" if png_note else ""))
            if fmt.upper() == "PDF":
                print("  PDF gate: one page, nothing outside it, every CDXML label on it; its ink is the ink "
                      "of the PNG saved from the same document (both directions)")
                if ink_info.get("cover"):
                    (wd, hd), (wp, hp), (ca, cb) = ink_info["pdf_pt"], ink_info["png_pt"], ink_info["cover"]
                    print(f"    ink PDF {wd:.2f} x {hd:.2f} pt, PNG {wp:.2f} x {hp:.2f} pt "
                          f"(limit {PDF_PNG_TOL_PT} pt); coverage {ca:.4f} / {cb:.4f} (limit {PDF_PNG_MIN_COVER})")
            if svg_note:
                print(svg_note)
            if wit and wit["line"]:                 # v47: the count first, then what each reader said
                if wit["level"] == "warn":
                    sys.stderr.write("WARNING: " + wit["line"] + "\n")
                else:
                    print("  " + wit["line"])
            if rb_msg:
                if rb_level in ("warn", "refuse"):
                    sys.stderr.write("WARNING: " + rb_msg + "\n")
                else:
                    print("  " + rb_msg)
            if rb_extra and rb_extra[1]:
                if rb_extra[0] in ("warn", "refuse"):
                    sys.stderr.write("WARNING: " + rb_extra[1] + "\n")
                else:
                    print("  " + rb_extra[1])
            if flat_dpi:
                print(f"  --flatten: transparent background put on white, RGB, {flat_dpi[0]:g} dpi written")
            elif transparent:
                print("  NOTE: this PNG has a TRANSPARENT background (ChemDraw's default; the hidden colour "
                      "is black). A JPEG / TIFF conversion that drops alpha shows a black rectangle; "
                      "--flatten writes it on white")
            if fmt == "EPS":
                print("  EPS: NO content gate (nothing here reads PostScript back); compare it with the "
                      "PNG by eye before it ships")
            if others:
                print(f"  left your {others} open ChemDraw document(s) untouched")
            if placed is not None and (placed[0] or placed[1] or not cdxml_in):
                print(f"  placed >= {PLACE_MARGIN_PT} pt from the page corner (whole drawing moved by "
                      f"{placed[0]:+.1f}, {placed[1]:+.1f} pt" + (" in the copy sent to ChemDraw; the input "
                      "file is not changed" if cdxml_in else "") + "); --no-place keeps the incoming position")
            if page_note:
                print("  " + page_note)
            if layout_note:
                (sys.stderr.write("WARNING: " + layout_note + "\n") if "NO engine" in layout_note or "limit of" in layout_note
                 else print("  " + layout_note))
            if n_wavy and os.path.exists(saved_x) and _count_wavy_bonds(saved_x) < n_wavy:
                sys.stderr.write(f"WARNING: {n_wavy} wavy bond(s) sent to ChemDraw, {_count_wavy_bonds(saved_x)} in "
                                 "what it saved: a wavy attachment now reads as a plain bond. Look at the figure.\n")
            if clean_undone:
                sys.stderr.write("WARNING: ChemDraw's Clean Up Structure CHANGED this structure (the drawing read "
                                 "back as pinned before it and as another isomer after it), so this figure was "
                                 "exported WITHOUT Clean Up. Bond lengths and angles are the layout engine's.\n")
            if second_pass and (second_pass[0] or second_pass[1]):
                print(f"  second pass: what ChemDraw laid out was {second_pass[0]:.1f} / {second_pass[1]:.1f} pt (x / y) "
                      "short of the margin after its own tidying; its document was moved by that and exported "
                      "again without Clean Up" + (f" ({extra_passes} extra passes: a caption grew wider each "
                                                  "time it was moved clear of the page boundary)" if extra_passes > 1 else ""))
            elif second_pass:
                print("  second pass: the page ChemDraw opened left less than the margin on the right or at the "
                      "bottom; its document was given the page named above and exported again without Clean Up")
            if over_text:
                if over_n:
                    sys.stderr.write("WARNING: DRAWN ON TOP OF EACH OTHER -- " + over_text + ". Look at the figure "
                                     "and move what collides (wider cells, a longer arrow, a shorter caption).\n")
                else:
                    print("  " + over_text)
            for chk_text, chk_n in ((trap_text, trap_n), (cross_text, cross_n), (near_text, near_n),
                                   (dup_text, dup_n)):
                if chk_text:
                    if chk_n:
                        sys.stderr.write("WARNING: " + chk_text + ".\n")
                    else:
                        print("  " + chk_text)
            # v43b: did ChemDraw break a label over two lines? Only a document ChemDraw itself wrote is a
            # baseline: a generator's file has no line breaks at all, and ChemDraw legitimately stacks
            # some labels (the H of a ring NH pointing up), so there the count is information.
            try:
                wl_sent, wl_saved = wrapped_labels(norm), wrapped_labels(saved_x)
                by_chemdraw = bool(re.search(r'<CDXML\b[^>]*\bCreationProgram="ChemDraw',
                                             open(norm, encoding="utf-8", errors="replace").read()))
            except Exception:
                wl_sent = wl_saved = None
            if wl_saved is not None and by_chemdraw and wl_saved > wl_sent:
                sys.stderr.write(f"WARNING: CHEMDRAW BROKE {wl_saved - wl_sent} LABEL(S) OVER TWO LINES -- the "
                                 f"document sent holds {wl_sent} multi-line text(s), the one ChemDraw saved "
                                 f"{wl_saved}. That happens to a label lying across a page boundary; look at "
                                 "the figure, and move the drawing or give it a larger page.\n")
            elif wl_saved is not None:
                print(f"  texts on more than one line in what ChemDraw saved: {wl_saved}"
                      + (f" (the document sent had {wl_sent})" if by_chemdraw else
                         " (a generated document has no baseline: look at them)" if wl_saved else ""))
            if edge_text:
                if edge_short:
                    sys.stderr.write("WARNING: DRAWN AT THE EDGE (" + ", ".join(edge_short) + ") -- " + edge_text
                                     + ". Lay it out narrower; do not ship it squeezed"
                                     + (" (the page was not adjusted: --no-auto-page or --no-place)"
                                        if not (auto_page and place) else "") + ".\n")
                else:
                    print("  " + edge_text)
            if margin_was is not None:
                print(f"  margin width: the document had {margin_was:.2f} pt; "
                      + (f"set to ACS {acs1996.MARGIN_WIDTH_PT} pt (--acs-margin)" if acs_margin else
                         f"NOT changed (ACS is {acs1996.MARGIN_WIDTH_PT} pt; --no-acs-margin was given)"))
            if counts.get("author_document") is not None:
                print(f"  a document ChemDraw wrote: its {counts['author_document']} text run(s) keep their "
                      f"fonts and its stereo flags stay (v43b); only a generator's file is rewritten to Arial")
            else:
                print(f"  CDXML normalized: {counts['runs']} text runs -> Arial(id "
                      f"{counts['arial_id']}), removed {counts['abs_attrs']} abs attrs "
                      f"+ {counts['abs_symbols']} Abs symbol(s)")
            print(f"  {acs1996.summary()}")
            if bl:
                lo_, hi_ = min(bl), max(bl)
                msg = (f"bond length as DRAWN (measured in {'what ChemDraw saved' if have_x else 'the CDXML sent'}, "
                       f"{len(bl)} structure(s)): {lo_:.2f}" + (f"-{hi_:.2f}" if hi_ - lo_ > 0.05 else "") + " pt"
                       + (f"; scaled from {scaled[0]:.2f} pt" if scaled and abs(scaled[0] - scaled[1]) > 0.05 else ""))
                if bl_off:
                    sys.stderr.write(f"WARNING: NOT ACS SIZE -- {msg}; {len(bl_off)} of {len(bl)} structure(s) are off "
                                     f"the ACS {acs1996.FIXED_LENGTH_PT} pt by more than 2 %. The header's BondLength "
                                     "is a default and says nothing about this. For a structure lifted from another "
                                     "document: normalize_bond_length.py.\n")
                else:
                    print("  " + msg + f" -- ACS {acs1996.FIXED_LENGTH_PT} pt")
            print("SELF-VERIFY: Read the image and confirm connectivity/stereochemistry "
                  "before delivering.")
        return out
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


# v46 selftest fixtures: public porphyrinogens / porphyrins (substitution patterns by IUPAC numbering)
_ST_PORPHINE = "C1=CC2=CC3=CC=C(N3)C=C4C=CC(=N4)C=C5C=CC(=N5)C=C1N2"
_ST_URO3 = ("C1c2c(CC(=O)O)c(CCC(=O)O)c([nH]2)Cc2c(CC(=O)O)c(CCC(=O)O)c([nH]2)Cc2c(CC(=O)O)c(CCC(=O)O)c([nH]2)"
            "Cc2c(CCC(=O)O)c(CC(=O)O)c1[nH]2")                     # uroporphyrinogen III
_ST_COPRO3 = ("C1c2c(C)c(CCC(=O)O)c([nH]2)Cc2c(C)c(CCC(=O)O)c([nH]2)Cc2c(C)c(CCC(=O)O)c([nH]2)"
              "Cc2c(CCC(=O)O)c(C)c1[nH]2")                           # coproporphyrinogen III
_ST_PROTO9 = "CC1=C(C=C)C2=CC3=C(C)C(C=C)=C(N3)C=C3C(C)=C(CCC(O)=O)C(=N3)C=C3C(CCC(O)=O)=C(C)C(N3)=CC1=N2"
_ST_CHLORIN = "C1CC2=NC1=CC1=CC=C(N1)C=C1C=CC(=N1)C=C1C=CC(=C2)N1"   # chlorin: porphine with one pyrrole ring reduced


def _shared_rmsd(a, b):
    """RMSD (bond lengths, translation only: a turned or mirrored drawing counts) of the atoms two drawings
    share (largest common substructure, best of its symmetric mappings). a, b: CDXML paths or mols."""
    import math
    from rdkit import Chem, rdBase
    from rdkit.Chem import rdFMCS
    with rdBase.BlockLogs():
        if isinstance(a, str):
            a = [x for x in Chem.MolsFromCDXMLFile(a) if x is not None][0]
        if isinstance(b, str):
            b = [x for x in Chem.MolsFromCDXMLFile(b) if x is not None][0]
    q = Chem.MolFromSmarts(rdFMCS.FindMCS([a, b], atomCompare=rdFMCS.AtomCompare.CompareElements,
                                          bondCompare=rdFMCS.BondCompare.CompareAny, ringMatchesRingOnly=True,
                                          completeRingsOnly=True, timeout=5).smartsString)
    def pts(m):
        c = m.GetConformer()
        P = [(c.GetAtomPosition(i).x, c.GetAtomPosition(i).y) for i in range(m.GetNumAtoms())]
        L = sorted(math.dist(P[x.GetBeginAtomIdx()], P[x.GetEndAtomIdx()]) for x in m.GetBonds())
        return [(x / L[len(L) // 2], y / L[len(L) // 2]) for x, y in P]
    A, B = pts(a), pts(b)
    tb = b.GetSubstructMatch(q)
    cb = (sum(B[j][0] for j in tb) / len(tb), sum(B[j][1] for j in tb) / len(tb))
    best = float("inf")
    for ta in a.GetSubstructMatches(q, uniquify=False, maxMatches=500):
        ca = (sum(A[i][0] for i in ta) / len(ta), sum(A[i][1] for i in ta) / len(ta))
        best = min(best, math.sqrt(sum((A[i][0] - ca[0] - B[j][0] + cb[0]) ** 2 + (A[i][1] - ca[1] - B[j][1] + cb[1]) ** 2
                                       for i, j in zip(ta, tb)) / len(ta)))
    return best


def _selftest_v46(d):
    """-> (checks run, failures). Tetrapyrrole template, the open macrocycle geometry in the identity check,
    series layout. Each check has its mutation control beside it."""
    import math
    from rdkit import Chem
    fails, n = [], 0
    # 70a: the square -- 1.5-unit bonds, 120 deg at every meso, every N nearer the centre than its alphas
    n += 1
    core, q = _tetrapyrrole_core(), Chem.MolFromSmarts(_TETRAPYRROLE_Q)
    bl = [math.dist(core[b.GetBeginAtomIdx()], core[b.GetEndAtomIdx()]) for b in q.GetBonds()]
    def meso_angle(P, k):
        u, w = [P[a.GetIdx()] for a in q.GetAtomWithIdx(k).GetNeighbors()]
        v1, v2 = (u[0] - P[k][0], u[1] - P[k][1]), (w[0] - P[k][0], w[1] - P[k][1])
        return math.degrees(math.acos((v1[0] * v2[0] + v1[1] * v2[1]) / (math.hypot(*v1) * math.hypot(*v2))))
    def n_inward(P):
        return sum(1 for k in (5, 11, 17, 23) if math.hypot(*P[k]) < min(math.hypot(*P[k - 1]), math.hypot(*P[k - 4])))
    if (max(abs(x - 1.5) for x in bl) > 1e-6 or any(abs(meso_angle(core, k) - 120) > 0.01 for k in (0, 6, 12, 18))
            or n_inward(core) != 4):
        fails.append(f"70a: tetrapyrrole square: bonds {min(bl):.3f}-{max(bl):.3f}, N inward {n_inward(core)}/4")
    # mutation: each pyrrole turned half a turn about its own centre -> N outward, the check must see it
    mut = list(core)
    for k in range(4):
        idx = range(6 * k + 1, 6 * k + 6)
        cx, cy = sum(core[i][0] for i in idx) / 5, sum(core[i][1] for i in idx) / 5
        for i in idx:
            mut[i] = (2 * cx - core[i][0], 2 * cy - core[i][1])
    if n_inward(mut) != 0:
        fails.append("70a mutation: pyrroles turned outward still counted as N inward")
    # 70b: the orientation is chosen, not drawn by lot -- heavier substituents at the bottom (the propionic
    # acids of protoporphyrin IX), and the same molecule written another way is drawn the same way
    n += 1
    tm = tetrapyrrole_template_mol(_ST_PROTO9)
    acid = Chem.MolFromSmarts("[CX4][CX3](=O)[OX2H1]")
    ys = [tm.GetConformer().GetAtomPosition(mt[1]).y for mt in tm.GetSubstructMatches(acid)] if tm is not None else []
    if len(ys) != 2 or max(ys) > -3.0:
        fails.append(f"70b: protoporphyrin IX: propionic acid carbons not at the bottom (y {ys})")
    base = Chem.MolFromSmiles(_ST_PROTO9)
    alt = Chem.MolToRandomSmilesVect(base, 3, randomSeed=46)
    def canon_xy(smi):
        mm = tetrapyrrole_template_mol(smi)
        rk = list(Chem.CanonicalRankAtoms(mm, breakTies=True))
        c = mm.GetConformer()
        return sorted((rk[i], round(c.GetAtomPosition(i).x, 4), round(c.GetAtomPosition(i).y, 4))
                      for i in mm.GetSubstructMatch(q))
    ref = canon_xy(_ST_PROTO9)
    if any(canon_xy(s) != ref for s in alt):
        fails.append("70b: the same molecule written three other ways was not drawn the same way")
    if (tetrapyrrole_template_mol("CCO") is not None or tetrapyrrole_template_mol("c1cc[nH]c1") is not None
            or tetrapyrrole_template_mol("OCc1[nH]c(Cc2[nH]c(Cc3[nH]c(Cc4[nH]ccc4)cc3)cc2)cc1") is not None):
        fails.append("70b: a non-macrocycle (ethanol, pyrrole, an open-chain bilane) got a tetrapyrrole template")
    # 70c: a porphyrin's drawing fixes its macrocycle double-bond geometry, which the SMILES leaves open; it
    # IS the pinned compound. Through v45 porphine read as a DIFFERENT STEREOISOMER and was refused.
    n += 1
    raw = os.path.join(d, "porphine.cdxml")
    eng = build_from_smiles(_ST_PORPHINE, raw, d, tag="p46")[0]
    rd, exp = offline_read(raw), expected_identities(smiles=_ST_PORPHINE)
    r_open, r_strict = compare_keys(rd["keys"], exp, open_core=rd["open"]), compare_keys(rd["keys"], exp)
    lv = offline_verdict(rd, exp, "t")[0]
    if eng != "tetrapyrrole-template" or r_open["status"] != "same" or not r_open["open_core"] or lv != "ok":
        fails.append(f"70c: porphine laid out by {eng}, read as {r_open['status']} ({lv})")
    if r_strict["status"] != "stereo":                       # mutation: without the rule, the v45 refusal
        fails.append(f"70c mutation: porphine without the open-geometry rule read as {r_strict['status']}")
    raw = os.path.join(d, "chlorin.cdxml")                   # one reduced ring: the same square, the same rule
    eng = build_from_smiles(_ST_CHLORIN, raw, d, tag="c46")[0]
    rd, exp = offline_read(raw), expected_identities(smiles=_ST_CHLORIN)
    if eng != "tetrapyrrole-template" or compare_keys(rd["keys"], exp, open_core=rd["open"])["status"] != "same":
        fails.append(f"70c: chlorin laid out by {eng}, read as {compare_keys(rd['keys'], exp, open_core=rd['open'])['status']}")
    pin = "InChI=1S/C4/c1-2-3-4/b2-3?"
    cases = [(("InChI=1S/C4/c1-2-3-4/b2-3-", frozenset({2, 3}), pin), True),
             (("InChI=1S/C4/c1-2-3-4/b2-3-", frozenset({1, 2}), pin), False),          # bond outside the macrocycle
             (("InChI=1S/C4/c1-2-3-4/b2-3-", frozenset({2, 3}), "InChI=1S/C4/c1-2-3-4/b2-3+"), False),  # SMILES gives E
             (("InChI=1S/C4/c1-2-3-4/b2-3-/t1-", frozenset({2, 3}), pin), False),     # another layer differs
             (("InChI=1S/C4/c1-2-3-4/b2-3?", frozenset({2, 3}), pin), False)]         # nothing opened
    bad = [c for c, want in cases if tetrapyrrole_open_geometry(*c) != want]
    if bad:
        fails.append(f"70c: open-geometry rule wrong on {bad}")
    # 70d: series -- a structure sharing >= 60 % of its atoms with one drawn earlier is laid out on it.
    # Uroporphyrinogen III -> coproporphyrinogen III: each laid out alone, the propionates move (the two
    # drawings' shared atoms > 1 bond apart); in series they stay put.
    n += 1
    pa, pb, pc = (os.path.join(d, f"series{i}.cdxml") for i in range(3))
    build_from_smiles(_ST_URO3, pa, d, tag="s0")
    eng_s = build_from_smiles(_ST_COPRO3, pb, d, tag="s1", series=[pa])[0]
    eng_a = build_from_smiles(_ST_COPRO3, pc, d, tag="s2")[0]            # mutation: no series (v45)
    r_s, r_a = _shared_rmsd(pa, pb), _shared_rmsd(pa, pc)
    if eng_s != "series" or r_s > 0.1:
        fails.append(f"70d: in series the second structure was laid out by {eng_s}, {r_s:.2f} bond off the first")
    if r_a < 1.0:
        fails.append(f"70d mutation: laid out alone, the fixture is already in the first's orientation ({r_a:.2f})")
    # an explicit template wins over the series
    tp = os.path.join(d, "tpl46.mol")
    Chem.MolToMolFile(tetrapyrrole_template_mol(_ST_URO3), tp)
    if build_from_smiles(_ST_COPRO3, os.path.join(d, "s3.cdxml"), d, tag="s3", template=tp, series=[pa])[0] != "template":
        fails.append("70d: a hand-drawn template given with a series was not the one used")
    # 70e: what keeps a series layout from making a drawing worse: a bond off the bisector of its ring angle
    # is counted; an atom written in the SMILES (D) counts in the cover on both sides (was 104 %)
    n += 1
    def ring_cdxml(angle):
        pth = os.path.join(d, f"bis{angle}.cdxml")
        pts = [(14.4 * math.cos(math.radians(90 + 60 * i)), 14.4 * math.sin(math.radians(90 + 60 * i))) for i in range(6)]
        ex = (pts[0][0] + 14.4 * math.cos(math.radians(90 + angle)), pts[0][1] + 14.4 * math.sin(math.radians(90 + angle)))
        nodes = "".join(f'<n id="{i + 1}" p="{x:.3f} {y:.3f}"/>' for i, (x, y) in enumerate(pts + [ex]))
        bonds = "".join(f'<b B="{i + 1}" E="{(i + 1) % 6 + 1}"/>' for i in range(6)) + '<b B="1" E="7"/>'
        open(pth, "w").write(f'<CDXML BondLength="14.4"><page><fragment>{nodes}{bonds}</fragment></page></CDXML>')
        return pth
    if off_bisector_bonds(ring_cdxml(0)) != 0 or off_bisector_bonds(ring_cdxml(40)) != 1:
        fails.append(f"70e: off-bisector count {off_bisector_bonds(ring_cdxml(0))} (want 0) / "
                     f"{off_bisector_bonds(ring_cdxml(40))} (want 1)")
    dd = os.path.join(d, "d46.cdxml")
    build_from_smiles("[2H]c1ccc(C)cc1C", dd, d, tag="d46")
    cov = template_layout("[2H]c1ccc(C)cc1C", dd, alike=True)[1]
    if abs(cov - 1.0) > 1e-9:
        fails.append(f"70e: a deuterated compound laid out on its own drawing covers {cov * 100:.0f} %")
    # 70f: ChemDraw's Clean Up is not run on a square tetrapyrrole (it only turned it) and still runs for
    # anything else. ChemDraw itself is not called: the script is caught before it is sent.
    n += 1
    import contextlib
    from unittest import mock
    rec = []
    def fake_script(doc, saves, clean=True, *a, **k):
        rec.append(clean)
        raise RuntimeError("stopped before ChemDraw")
    with mock.patch.dict(globals(), {"_applescript": fake_script, "chemdraw_available": lambda: (True, "test"),
                                     "_ChemDrawLock": contextlib.nullcontext}):
        for smi in (_ST_PORPHINE, "CCO"):
            try:
                render(smiles=smi, out=os.path.join(d, "k46.png"), verbose=False)
            except (RuntimeError, SystemExit):
                pass
    if rec != [False, True]:
        fails.append(f"70f: Clean Up asked for (porphine, ethanol) = {rec}, want [False, True]")
    # 70j: a deuterium Indigo labelled "H" is labelled "D" before ChemDraw sees it (ChemDraw dropped it as "H");
    # a plain written H keeps its "H" (control), and the node is still Element 1, Isotope 2 for every reader
    n += 1
    dsrc, ddst = os.path.join(d, "d46in.cdxml"), os.path.join(d, "d46out.cdxml")
    build_from_smiles("[2H]C(O)c1ccccc1[H]", dsrc, d, tag="dl46")
    normalize_cdxml(dsrc, ddst)
    labs = re.findall(r'<n\b[^>]*\bElement="1"([^>]*)>.*?<s\b[^>]*>([^<]*)</s>', open(ddst).read(), re.S)
    got = sorted((("Isotope=\"2\"" in a), t) for a, t in labs)
    if got != [(False, "H"), (True, "D")]:
        fails.append(f"70j: hydrogen labels after normalising (is D, text): {got}, want [(False, 'H'), (True, 'D')]")
    # 70k (v52): heavy-atom isotopic labels ([15NH2], [18OH]) get a superscript mass prefix <s face="64">
    # so ChemDraw 22 keeps Isotope="15"/"18", while skeletal [13C] without <t> stays untouched, and
    # hydrogen-first HO places mass before O (H^18O); idempotent on re-normalise.
    n += 1
    isrc, idst, idst2 = os.path.join(d, "iso52in.cdxml"), os.path.join(d, "iso52out.cdxml"), os.path.join(d, "iso52out2.cdxml")
    build_from_smiles("[15NH2][13C@@H]([13CH2]O)[13C](=O)[18OH]", isrc, d, tag="iso52")
    icnt = normalize_cdxml(isrc, idst)
    icnt2 = normalize_cdxml(idst, idst2)
    itxt = open(idst).read()
    itxt2 = open(idst2).read()
    n15 = re.findall(r'<n\b[^>]*\bElement="7"[^>]*\bIsotope="15"[^>]*>(.*?)</n>', itxt, re.S)
    o18 = re.findall(r'<n\b[^>]*\bElement="8"[^>]*\bIsotope="18"[^>]*>(.*?)</n>', itxt, re.S)
    c13_bare = re.findall(r'<n\b[^>]*\bIsotope="13"[^>]*/>', itxt)
    ho_xml = ('<CDXML BondLength="14.4"><fonttable id="1"><font id="2" name="Arial"/></fonttable>'
              '<page><fragment><n id="1" p="0 0"/><n id="2" Element="8" Isotope="18" NumHydrogens="1" p="-14.4 0">'
              '<t p="-14.4 0" LabelJustification="Right"><s font="2" size="10" face="96">HO</s></t></n>'
              '<b B="1" E="2"/></fragment></page></CDXML>')
    ho_in, ho_out = os.path.join(d, "ho52in.cdxml"), os.path.join(d, "ho52out.cdxml")
    open(ho_in, "w").write(ho_xml)
    normalize_cdxml(ho_in, ho_out)
    ho_t = "".join(re.findall(r'<s\b[^>]*>([^<]*)</s>', open(ho_out).read()))
    if (icnt.get("isotope_labels") != 2 or icnt2.get("isotope_labels") != 0
            or 'face="64">13</s>' in itxt
            or not n15 or '<s ' not in n15[0] or 'face="64">15</s>' not in n15[0]
            or not o18 or 'face="64">18</s>' not in o18[0]
            or len(c13_bare) != 3 or itxt != itxt2 or ho_t != "H18O"
            or offline_read(idst)["keys"] != [Chem.MolToInchiKey(Chem.MolFromSmiles("[15NH2][13C@@H]([13CH2]O)[13C](=O)[18OH]"))]):
        fails.append(f"70k: heavy-atom isotope labels failed: cnt={icnt} n15={n15!r} o18={o18!r} c13_bare={len(c13_bare)} ho_t={ho_t!r}")
    # 70l: radical atoms (<n Radical="Doublet">) get Electron <graphic> tied via <represent attribute="Radical">
    n += 1
    rad_in, rad_out, rad_out2 = os.path.join(d, "rad52in.cdxml"), os.path.join(d, "rad52out.cdxml"), os.path.join(d, "rad52out2.cdxml")
    build_from_smiles("[NH][C@@H](Cc1c[nH]c2ccccc12)C(=O)S", rad_in, d, tag="rad52nh")
    rcnt = normalize_cdxml(rad_in, rad_out)
    rcnt2 = normalize_cdxml(rad_out, rad_out2)
    rtxt = open(rad_out).read()
    rtxt2 = open(rad_out2).read()
    if (rcnt.get("radical_symbols") != 1 or rcnt2.get("radical_symbols") != 0
            or 'SymbolType="Electron"' not in rtxt or 'attribute="Radical"' not in rtxt or rtxt != rtxt2):
        fails.append(f"70l: radical symbol injection failed: cnt={rcnt} cnt2={rcnt2}")
    # 70g: a drawing with a WAVY bond (an R-group definition from cdxml_scheme) is not given to Clean Up, which
    # turns the wavy bond into a plain one; the same drawing with the bond plain still is (mutation control)
    n += 1
    plain = os.path.join(d, "wavy0.cdxml")
    build_from_smiles("CCCO", plain, d, tag="w46")
    txt = open(plain).read()
    wavy = os.path.join(d, "wavy1.cdxml")
    open(wavy, "w").write(re.sub(r"<b\b", '<b Display="Wavy"', txt, count=1))
    rec = []
    with mock.patch.dict(globals(), {"_applescript": fake_script, "chemdraw_available": lambda: (True, "test"),
                                     "_ChemDrawLock": contextlib.nullcontext}):
        for src in (wavy, plain):
            try:
                render(cdxml_in=src, out=os.path.join(d, "w46.png"), verbose=False, readback="off")
            except (RuntimeError, SystemExit):
                pass
    if rec != [False, True] or _count_wavy_bonds(wavy) != 1:
        fails.append(f"70g: Clean Up asked for (wavy, plain) = {rec}, want [False, True]")
    # 70h: an H written out in the SMILES (a mechanism's leaving proton, "N[H]") stays a node of the square
    # drawing, one node per SMILES atom, and the square is the one drawn without it. The first v46 draft parsed
    # with the H removed: mechanism_step then stopped ("24 drawn, 25 in the SMILES").
    n += 1
    pm = Chem.MolFromSmiles(_ST_PORPHINE)
    nh = [a.GetIdx() for a in pm.GetAtoms() if a.GetSymbol() == "N" and a.GetTotalNumHs() == 1][:1]
    smi_h = Chem.MolToSmiles(Chem.AddHs(pm, onlyOnAtoms=tuple(nh)))
    ps = Chem.SmilesParserParams()
    ps.removeHs = False
    n_kept, n_heavy = Chem.MolFromSmiles(smi_h, ps).GetNumAtoms(), Chem.MolFromSmiles(smi_h).GetNumAtoms()
    raw = os.path.join(d, "porphine-h.cdxml")
    eng = build_from_smiles(smi_h, raw, d, tag="ph46")[0]
    nodes = len(re.findall(r"<n\b", open(raw).read()))
    th, t0 = tetrapyrrole_template_mol(smi_h), tetrapyrrole_template_mol(_ST_PORPHINE)
    same_sq = False
    if th is not None and t0 is not None:
        ch, c0 = th.GetConformer(), t0.GetConformer()
        heavy = [a.GetIdx() for a in th.GetAtoms() if a.GetAtomicNum() != 1]
        mh_ = Chem.RemoveHs(th)                     # heavy atoms keep their order: compare like with like
        rk_h = list(Chem.CanonicalRankAtoms(mh_, breakTies=False))
        rk_0 = list(Chem.CanonicalRankAtoms(t0, breakTies=False))
        pos_h = sorted((rk_h[k], round(ch.GetAtomPosition(i).x, 3), round(ch.GetAtomPosition(i).y, 3))
                       for k, i in enumerate(heavy))
        pos_0 = sorted((rk_0[i], round(c0.GetAtomPosition(i).x, 3), round(c0.GetAtomPosition(i).y, 3))
                       for i in range(t0.GetNumAtoms()))
        same_sq = pos_h == pos_0
    if eng != "tetrapyrrole-template" or nodes != n_kept or not same_sq:
        fails.append(f"70h: porphine with a written N-H: engine {eng}, {nodes} nodes for {n_kept} SMILES atoms, "
                     f"same square as without the H: {same_sq}")
    if n_heavy == n_kept:                                     # control: the fixture must carry a written H
        fails.append("70h control: the fixture has no written H, so the node count proves nothing")
    # 70i (v46): the same for the steroid template -- cholesterol with its ring-fusion H written out keeps one
    # node per SMILES atom (through v45 steroid_template_mol dropped the H and mechanism_step stopped)
    n += 1
    chol0 = Chem.MolFromSmiles("C[C@H](CCCC(C)C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C")
    ring_ch = [a.GetIdx() for a in chol0.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
               and a.GetTotalNumHs() == 1 and chol0.GetRingInfo().NumAtomRings(a.GetIdx())]
    chol_h = Chem.MolToSmiles(Chem.AddHs(chol0, onlyOnAtoms=tuple(ring_ch)), rootedAtAtom=0)
    nk_c = Chem.MolFromSmiles(chol_h, ps).GetNumAtoms()
    st_c = steroid_template_mol(chol_h)
    rc = os.path.join(d, "chol-h.cdxml")
    eng_c = build_from_smiles(chol_h, rc, d, tag="ch46")[0]
    nodes_c = len(re.findall(r"<n\b", open(rc).read()))
    if st_c is None or st_c.GetNumAtoms() != nk_c or not eng_c.startswith("steroid-") or nodes_c != nk_c \
            or nk_c == chol0.GetNumAtoms():
        fails.append(f"70i: cholesterol with written ring-fusion H: template atoms "
                     f"{st_c.GetNumAtoms() if st_c is not None else None}, engine {eng_c}, {nodes_c} nodes for {nk_c} "
                     f"SMILES atoms (heavy {chol0.GetNumAtoms()})")
    return n, fails


def selftest():
    fails, n = [], 0
    n += 1
    ok, detail = chemdraw_available()
    if not ok:
        print(f"  [SKIP] ChemDraw not available here ({detail}); "
              "normalizer cases still run")
    # normalizer is pure text work and runs with or without ChemDraw
    sample = ('<?xml version="1.0"?>\n<CDXML BondLength="30" LabelFont="3" CaptionFont="4">\n'
              '    <fonttable id="1">\n        <font id="2" name="Arial"/>\n'
              '        <font id="3" name="Times New Roman"/>\n    </fonttable>\n'
              '<graphic BoundingBox="0 0 0 0" GraphicType="Symbol" SymbolType="Absolute" FrameType="None"/>\n'
              '<n id="5" EnhancedStereoType="Absolute"><t><s font="3" size="10">O</s></t></n>\n'
              '</CDXML>\n')
    d = tempfile.mkdtemp()
    try:
        a, b = os.path.join(d, "a.cdxml"), os.path.join(d, "b.cdxml")
        open(a, "w").write(sample)
        c = normalize_cdxml(a, b)
        got = open(b).read()
        n += 1
        if 'font="3"' in got:
            fails.append("1: a text run still points at the Times entry")
        n += 1
        if "SymbolType=\"Absolute\"" in got:
            fails.append("2: the Abs symbol survived")
        n += 1
        if "EnhancedStereoType" in got:
            fails.append("3: an EnhancedStereoType attribute survived")
        n += 1
        if c["runs"] != 1 or c["abs_symbols"] != 1 or c["abs_attrs"] != 1:
            fails.append(f"4: counts wrong: {c}")
        # MUTATION CONTROL: the untouched input must still be wrong, or cases
        # 1-3 are passing because the sample never had the defects.
        n += 1
        orig = open(a).read()
        if not ('font="3"' in orig and "SymbolType=\"Absolute\"" in orig
                and "EnhancedStereoType" in orig):
            fails.append("5: the fixture lacks the defects, so 1-3 prove nothing")
        # unit conversion must track acs1996, not a literal
        n += 1
        if round(acs1996.FIXED_LENGTH_PT * PT_TO_CD) != 288:
            fails.append(f"6: fixed length -> {acs1996.FIXED_LENGTH_PT * PT_TO_CD}, expected 288")
        n += 1
        if round(acs1996.LINE_WIDTH_PT * PT_TO_CD) != 12:
            fails.append(f"7: line width -> {acs1996.LINE_WIDTH_PT * PT_TO_CD}, expected 12")
        # v47: a preset reaches the numbers sent to ChemDraw -- asked for by name, or recorded by cdxml_scheme
        # in the figure's identity file. slide 1.19 / 2.01 pt -> 24 / 40 (ChemDraw keeps 1/20 pt);
        # print75 10.8 pt bonds, 7 pt labels -> 216 / 140.
        n += 1
        p47 = os.path.join(d, "p47.cdxml")
        open(p47, "w").write(sample)
        open(os.path.join(d, "p47.identity.json"), "w").write('{"preset": "print75"}')
        try:
            got47 = [_use_preset("slide", verbose=False), round(acs1996.LINE_WIDTH_PT * PT_TO_CD),
                     round(acs1996.BOLD_WIDTH_PT * PT_TO_CD)]
            acs1996.use(acs1996.DEFAULT_PRESET)
            got47 += [_use_preset(None, p47, verbose=False), round(acs1996.FIXED_LENGTH_PT * PT_TO_CD),
                      round(acs1996.FONT_SIZE_PT * PT_TO_CD)]
        finally:
            acs1996.use(acs1996.DEFAULT_PRESET)
        if got47 != ["slide", 24, 40, "print75", 216, 140]:
            fails.append(f"7b: preset -> ChemDraw units {got47}, want ['slide', 24, 40, 'print75', 216, 140]")
        # control: nothing asked for and nothing recorded (a.cdxml has no identity file) -> ACS, as before
        n += 1
        got47c = [_use_preset(None, a, verbose=False), _use_preset(None), round(acs1996.LINE_WIDTH_PT * PT_TO_CD),
                  round(acs1996.FIXED_LENGTH_PT * PT_TO_CD)]
        if got47c != ["acs1996", "acs1996", 12, 288]:
            fails.append(f"7c control: without a preset the settings are not ACS: {got47c}")
        # PDF gate (v24): source-vs-product, on synthetic A4 PDFs so it runs without ChemDraw
        try:
            import pymupdf
        except ImportError:
            pymupdf = None
            print("  [SKIP] pymupdf missing; PDF-gate cases 8-12 not run")
        if pymupdf:
            cx = os.path.join(d, "labels.cdxml")
            open(cx, "w").write('<CDXML><page><n><t p="0 0"><s font="2">N</s><s font="2">H</s>'
                                '<s font="2">2</s></t></n><t p="0 0"><s font="2">Ylide</s></t></page></CDXML>')

            def mk(name, items, pages=1, paper=False):
                doc = pymupdf.open()
                for i in range(pages):
                    pg = doc.new_page(width=595, height=842)
                    if paper and i == 0:      # ChemDraw's white paper polygon overhangs the page
                        pg.draw_rect(pymupdf.Rect(-0.05, -11.5, 595.05, 830.55), color=None, fill=(1, 1, 1))
                    if i == 0:
                        for xy, txt in items:
                            pg.insert_text(xy, txt, fontsize=10)
                        pg.draw_line((100, 100), (200, 120))
                f = os.path.join(d, name)
                doc.save(f)
                return f
            inside = [((100, 100), "NH2"), ((100, 200), "Ylide")]
            n += 1
            got8 = pdf_page_problems(mk("in.pdf", inside, paper=True), cx)
            if got8:
                fails.append(f"8: a whole drawing (with the paper polygon) was refused: {got8}")
            n += 1
            got9 = pdf_page_problems(mk("edge.pdf", [((100, 100), "NH2"), ((-12, 200), "Ylide")]), cx)
            if not any("leaves" in g for g in got9) or not any("not on" in g for g in got9):
                fails.append(f"9: a label half off the page passed: {got9}")
            n += 1
            got10 = pdf_page_problems(mk("gone.pdf", [((100, 100), "NH2")]), cx)
            if not got10 or any("leaves" in g for g in got10):
                fails.append(f"10: a label absent from the page (no glyph outside) was not caught by the "
                             f"text check alone: {got10}")
            n += 1
            got11 = pdf_page_problems(mk("two.pdf", inside, pages=2), cx)
            if not any("pages" in g for g in got11):
                fails.append(f"11: a two-page PDF passed: {got11}")
            n += 1
            got12 = pdf_page_problems(mk("dup.pdf", [((100, 100), "NH2"), ((100, 200), "Ylide"),
                                                     ((300, 300), "N2")]), cx)
            if got12:
                fails.append(f"12: extra text on the page was counted against the labels: {got12}")
        # --- v38 ---------------------------------------------------------------------------
        # 13: every `save ... as` type name must be one the INSTALLED ChemDraw declares. This is
        # the check whose absence let "cannot write SVG/EPS" stand from v11 to v37.
        import glob
        import plistlib
        apps = glob.glob(APP_GLOB)
        if apps:
            n += 1
            with open(os.path.join(apps[0], "Contents", "Info.plist"), "rb") as fh:
                declared = {t.get("CFBundleTypeName") for t in plistlib.load(fh).get("CFBundleDocumentTypes", [])}
            unknown = {k: v for k, v in SAVE_TYPES.items() if v not in declared}
            if unknown:
                fails.append(f"13: SAVE_TYPES names ChemDraw does not declare: {unknown}")
            n += 1          # control: the literal that was tried in v11 must be absent, or 13 cannot fail
            if "SVG" in declared or "EPS" in declared:
                fails.append("13c: the bare literals are declared after all; the control proves nothing")
        else:
            print("  [SKIP] no ChemDraw bundle; SAVE_TYPES not compared with Info.plist (case 13)")
        # 14: the script closes only its own documents, and refuses to run on a foreign name
        n += 1
        scr = _applescript(os.path.join(d, DOC_PREFIX + "1-2.cdxml"), [(os.path.join(d, "o.svg"), "SVG"),
                                                                     (os.path.join(d, "o.png"), "PNG")])
        if ("close document 1 saving no" in scr or f'starts with "{DOC_PREFIX}"' not in scr
                or "front document" in scr.replace("`front document`", "")
                or SAVE_TYPES["SVG"] not in scr or scr.count("save d in outF") != 2):
            fails.append("14: the AppleScript closes a document that is not its own, uses the front "
                         "document, or does not write both requested formats")
        n += 1
        try:
            _applescript(os.path.join(d, "acs.cdxml"), [(os.path.join(d, "o.png"), "PNG")])
            fails.append("14c: a document without the prefix was accepted")
        except SystemExit:
            pass
        # 15: --landscape and --acs-margin reach render() on BOTH call paths (through v37 neither
        # call passed landscape, so the flag was inert)
        g = globals()
        real_render, real_argv, calls = g["render"], sys.argv, []
        g["render"] = lambda **k: calls.append(k)
        try:
            for extra in ([], ["--format", "EMF"]):
                sys.argv = ["x", "--smiles", "C", "--out", os.path.join(d, "ls.png"),
                            "--landscape", "--acs-margin"] + extra
                try:
                    main()
                except BaseException:          # the EMF path goes on to convert a PDF that was never made
                    pass
        finally:
            g["render"], sys.argv = real_render, real_argv
        n += 1
        if len(calls) != 2 or not all(c.get("landscape") is True and c.get("acs_margin") is True for c in calls):
            fails.append(f"15: --landscape/--acs-margin did not reach render() on both paths: "
                         f"{[(c.get('landscape'), c.get('acs_margin')) for c in calls]}")
        # 73 (v47): the PNG export pads its canvas to the page rule and prints the four margins (ChemDraw stubbed)
        n, fails = _selftest_png_margin(d, n, fails)
        # 16: SVG gate. The nickname's inner label ("OH") is NOT drawn and must not be demanded.
        sx = os.path.join(d, "svg.cdxml")
        open(sx, "w").write('<CDXML><page><fragment><n id="1"><t><s font="2">NH</s><s font="2">2</s></t></n>'
                            '<n id="2" NodeType="Nickname"><fragment><n id="3"><t><s font="2">OH</s></t></n>'
                            '</fragment><t><s font="2">Tyr</s></t></n></fragment></page></CDXML>')

        def svg(name, texts, w=100, h=50, path=True):
            f = os.path.join(d, name)
            open(f, "w").write(f'<svg width="{w}px" height="{h}px" xmlns="http://www.w3.org/2000/svg">'
                               + ('<path d="M0 0L1 1"/>' if path else "")
                               + "".join(f'<text x="0" y="0">\n{t}</text>' for t in texts) + "</svg>")
            return f
        n += 1
        if _cdxml_drawn_labels(sx) != ["NH2", "Tyr"]:
            fails.append(f"16a: drawn labels read as {_cdxml_drawn_labels(sx)}, expected ['NH2', 'Tyr']")
        n += 1
        got = svg_problems(svg("ok.svg", ["N", "H", "2", "Tyr"]), sx)
        if got:
            fails.append(f"16b: a whole SVG was refused: {got}")
        n += 1                 # mutation: one run dropped
        if not svg_problems(svg("short.svg", ["N", "H", "Tyr"]), sx):
            fails.append("16c: an SVG missing a label character passed")
        n += 1                 # mutation: everything outlined (what pdftocairo -svg produces)
        if not svg_problems(svg("outl.svg", []), sx):
            fails.append("16d: an SVG with every label outlined passed")
        try:
            from PIL import Image
            pf = os.path.join(d, "o.png")
            Image.new("RGB", (417, 208), "white").save(pf, dpi=(300, 300))      # 100.1 x 49.9 pt
            n += 1
            if svg_problems(svg("ok.svg", ["N", "H", "2", "Tyr"]), sx, png=pf):
                fails.append("16e: an SVG the size of its PNG was refused")
            n += 1             # mutation: an SVG clipped to 60 % of the height
            if not svg_problems(svg("clip.svg", ["N", "H", "2", "Tyr"], h=30), sx, png=pf):
                fails.append("16f: an SVG 20 pt shorter than its PNG passed")
        except ImportError:
            print("  [SKIP] PIL missing; SVG size cases 16e-f not run")
        # 17: the XML declaration
        n += 1
        u = os.path.join(d, "u.cdxml")
        open(u, "w").write(sample.replace('<?xml version="1.0"?>', '<?xml version="1.0" encoding="utf8"?>'))
        c17 = normalize_cdxml(u, u + ".out")
        if c17["xml_decl_fixed"] != 1 or 'encoding="UTF-8"' not in open(u + ".out").read() or c["xml_decl_fixed"] != 0:
            fails.append(f"17: encoding=\"utf8\" was not rewritten (or a file without it was): {c17}, {c}")
        # 18: font presence is by family, a face name after the family counts
        n += 1
        fx = os.path.join(d, "f.cdxml")
        open(fx, "w").write('<CDXML><fonttable><font id="1" name="Arial"/><font id="2" name="Arial Italic"/>'
                            '<font id="3" name="SimSun"/></fonttable></CDXML>')
        if cdxml_missing_fonts(fx, families=["Arial", "Helvetica"]) != ["SimSun"]:
            fails.append(f"18: missing fonts read as {cdxml_missing_fonts(fx, families=['Arial', 'Helvetica'])}")
        # 19: --emf-via svg asks ChemDraw for the SVG (and keeps its PNG) and hands both to
        # svg_to_emf; without the flag the route is the PDF one, as since v21 (the control).
        g = globals()
        saved = {k: g[k] for k in ("render", "svg_to_emf", "pdf_to_emf")}
        real_argv, seen = sys.argv, []
        g["render"] = lambda **k: seen.append(("render", k.get("fmt"), bool(k.get("keep_png"))))
        g["svg_to_emf"] = lambda *a, **k: seen.append(("svg_to_emf",))
        g["pdf_to_emf"] = lambda *a, **k: seen.append(("pdf_to_emf",))
        try:
            for extra in (["--emf-via", "svg"], []):
                sys.argv = ["x", "--smiles", "C", "--out", os.path.join(d, "v.emf"), "--format", "EMF"] + extra
                main()
        finally:
            g.update(saved)
            sys.argv = real_argv
        n += 1
        if seen != [("render", "SVG", True), ("svg_to_emf",), ("render", "PDF", False), ("pdf_to_emf",)]:
            fails.append(f"19: EMF routes called {seen}")
        # 20: svg_to_emf writes an EMF from an SVG and its PNG, and refuses -- deleting the file --
        # when the PNG shows ink the EMF does not have (a part of the figure the SVG lost).
        try:
            here = os.path.dirname(os.path.abspath(__file__))
            if here not in sys.path:
                sys.path.insert(0, here)
            import svg2emf
            from PIL import Image, ImageDraw
            fsvg, femf, fpng = os.path.join(d, "s2e.svg"), os.path.join(d, "s2e.emf"), os.path.join(d, "s2e.png")
            open(fsvg, "w", encoding="utf-8").write(svg2emf._FIXTURE)
            svg2emf.convert(fsvg, femf)
            svg2emf.render_with_builtin_reader(femf, fpng, 300)       # stands in for ChemDraw's PNG
            os.remove(femf)
            n += 1
            try:
                svg_to_emf(fsvg, fpng, femf, verbose=False)
            except SystemExit as ex:
                fails.append(f"20a: an SVG with its own PNG was refused: {ex}")
            if not os.path.exists(femf) or _emf_text_records(femf) != 2:
                fails.append("20a: no EMF with the fixture's 2 text records was written")
            n += 1             # mutation: the PNG has a structure the SVG does not
            more = Image.open(fpng).convert("RGB")
            ImageDraw.Draw(more).rectangle([more.width * 0.42, more.height * 0.1,
                                            more.width * 0.5, more.height * 0.9], fill="black")
            more.save(os.path.join(d, "more.png"))
            try:
                svg_to_emf(fsvg, os.path.join(d, "more.png"), femf, verbose=False)
                fails.append("20b: an EMF missing ink that the PNG has was shipped")
            except SystemExit:
                if os.path.exists(femf):
                    fails.append("20b: the refused EMF was left on disk")
            n += 1             # mutation: an SVG element the writer does not reproduce
            open(fsvg, "w", encoding="utf-8").write(svg2emf._FIXTURE.replace(
                "</svg>", '<image width="5" height="5"/></svg>'))
            try:
                svg_to_emf(fsvg, fpng, femf, verbose=False)
                fails.append("20c: an SVG with an <image> was converted")
            except SystemExit:
                if os.path.exists(femf):
                    fails.append("20c: an EMF was left on disk after the refusal")
        except ImportError as ex:
            print(f"  [SKIP] SVG -> EMF cases 20a-c not run ({ex})")
        # 21: placement. v43: the smallest point of EVERYTHING drawn goes to PLACE_MARGIN_PT -- here the
        # box of the "O" label reaches y = -4.5, above the highest atom, so dy is 33.3 and not 28.8
        # (through v42 only atom positions were read and that label stayed 4.5 pt inside the margin).
        n += 1
        pc = os.path.join(d, "place.cdxml")
        open(pc, "w").write('<CDXML><page BoundingBox="-15 -26 45 26"><fragment BoundingBox="0 0 60 52">'
                            '<n id="1" p="0.000004 51.961525"/><n id="2" p="60.000000 -0.000000">'
                            '<t p="56.1 3.6" BoundingBox="56.1 -4.5 63.9 3.8"><s>O</s></t></n>'
                            '</fragment></page></CDXML>')
        mv = place_cdxml(pc)
        txt = open(pc).read()
        again = place_cdxml(pc)
        lo21 = cdxml_min_xy(pc)
        if (abs(mv[0] - PLACE_MARGIN_PT) > 1e-3 or abs(mv[1] - PLACE_MARGIN_PT - 4.5) > 1e-3
                or abs(lo21[0] - PLACE_MARGIN_PT) > 1e-3 or abs(lo21[1] - PLACE_MARGIN_PT) > 1e-3
                or 'p="88.8000 33.3000"' not in txt or 'BoundingBox="28.8000 33.3000 88.8000 85.3000"' not in txt
                or 'BoundingBox="84.9000 28.8000 92.7000 37.1000"' not in txt or again != (0.0, 0.0)):
            fails.append(f"21: placement moved by {mv}, smallest position now {lo21}, second call {again}")
        # 21b (v43): someone else's CDXML. Short on x only -> moved on x only, by the shortfall; a file
        # with room on both axes is not touched; curve points and 3D points move with the rest (z kept);
        # a position-like attribute nobody classified -> not moved at all, and named.
        n += 1
        pa = os.path.join(d, "author.cdxml")
        open(pa, "w").write('<CDXML BoundingBox="0 0 500 500"><page><fragment><n id="1" p="5 100"/>'
                            '<n id="2" p="19.4 100" xyz="19.4 100 7"/></fragment>'
                            '<curve id="3" CurvePoints="10 110 20 120 30 110"/>'
                            '<arrow id="4" Head3D="60 100 0" Tail3D="30 100 0" BoundingBox="30 96 60 104"/></page></CDXML>')
        mvb = place_cdxml(pa, only_if_short=True)
        tb = open(pa).read()
        if (mvb is None or abs(mvb[0] - 23.8) > 1e-3 or mvb[1] != 0.0 or 'p="28.8000 100.0000"' not in tb
                or 'xyz="43.2000 100.0000 7"' not in tb or 'CurvePoints="33.8000 110.0000 43.8000 120.0000 53.8000 110.0000"' not in tb
                or 'Head3D="83.8000 100.0000 0"' not in tb or place_cdxml(pa, only_if_short=True) != (0.0, 0.0)):
            fails.append(f"21b: an author's CDXML short on x was moved by {mvb}: {tb[:200]}")
        pu = os.path.join(d, "unknown.cdxml")
        open(pu, "w").write('<CDXML><page><fragment><n id="1" p="5 5" FancyAnchor="5 5"/></fragment></page></CDXML>')
        before = open(pu).read()
        if place_cdxml(pu, only_if_short=True) is not None or open(pu).read() != before \
                or cdxml_unknown_position_attrs(before) != ["FancyAnchor"]:
            fails.append("21b: a CDXML with an unclassified position attribute was moved, or the attribute was not named")
        # 21c (v43): the four margins, and which are short. A poster page 200 x 150 starting at (0, 0).
        # v45b: the LOWER-CASE value -- the one ChemDraw opens as a poster page. Through v45 this case wrote the
        # capital-P spelling and so locked in the wrong page; that spelling is now the control below.
        n += 1
        pe = os.path.join(d, "edge.cdxml")
        open(pe, "w").write('<CDXML BoundingBox="0 0 200 150"><page BoundingBox="0 0 200 150" Width="200" Height="150" '
                            'DrawingSpace="poster"><fragment BoundingBox="40 40 190 100"><n id="1" p="40 40"/>'
                            '<n id="2" p="190 100"/></fragment><t p="50 20" BoundingBox="30 12 80 22"><s>x</s></t></page></CDXML>')
        et, es = edge_report(pe)
        if es != ["top", "right"] or "left 30.0 pt, top 12.0 pt, right 10.0 pt, bottom 50.0 pt" not in (et or ""):
            fails.append(f"21c: edge report {es} / {et}")
        # 21d (v45b) [control]: the same file with DrawingSpace="Poster" (capital P) is measured on the sheet
        # ChemDraw opens -- the A4 printable area, 523 x 770 -- and the page spelling check names it; the
        # lower-case file has nothing to say there
        n += 1
        pc_ = os.path.join(d, "edge-capP.cdxml")
        open(pc_, "w").write(open(pe).read().replace('DrawingSpace="poster"', 'DrawingSpace="Poster"'))
        ec, esc = edge_report(pc_)
        sp_c, sp_l = poster_spelling_report(pc_), poster_spelling_report(pe)
        if (esc != ["top"] or "right 333.0 pt, bottom 670.0 pt" not in (ec or "") or "A4 printable area" not in (ec or "")
                or sp_c[1] != 1 or "capital P" not in (sp_c[0] or "") or "200 x 150" not in (sp_c[0] or "")
                or sp_l != (None, 0)):
            fails.append(f"21d: capital-P poster page measured as {esc} / {ec}; spelling check {sp_c} / {sp_l}")
        # ---- v53 --------------------------------------------------------------------------------
        # 36: an open double bond gets the IUPAC wavy mark (ST-4.4). The Indigo layout draws CC=NC PLAIN, which
        #     reads as E [control: the drawing claimed a geometry]; after either_to_wavy_file it reads as 'not
        #     given', the double bond is plain, one single bond beside it is wavy. On C[C@H](O)C=CC the wavy bond
        #     must not touch the stereocentre; on CC=CC=CC the bond between the two open double bonds stays plain.
        try:
            from rdkit import Chem as _C36, rdBase as _rb36
            def st36(pth):
                with _rb36.BlockLogs():
                    m36 = list(_C36.MolsFromCDXMLFile(pth))[0]
                return sorted(str(bb.GetStereo()) for bb in m36.GetBonds()
                              if bb.GetBondType() == _C36.BondType.DOUBLE and bb.GetStereo() != _C36.BondStereo.STEREONONE)
            p36 = os.path.join(d, "v53-imine.cdxml")
            ok36, _err36 = _indigo_build(["--smiles", "CC=NC", "--engine", "indigo"], p36, d, "v53")
            if not ok36:
                print("  [SKIP] 36: Indigo layout not available")
            else:
                n += 1
                before36 = st36(p36)
                r36 = either_to_wavy_file(p36, "CC=NC")
                x36 = open(p36).read()
                crossed36 = re.findall(r'<b\b[^>]*Order="2"[^>]*Display="Wavy"', x36)
                wavy36 = re.findall(r'<b\b(?![^>]*Order="2")[^>]*Display="Wavy"', x36)
                if not (before36 == ["STEREOE"] and r36 == (1, 0) and st36(p36) == ["STEREOANY"]
                        and not crossed36 and len(wavy36) == 1):
                    fails.append(f"36: CC=NC {before36} -> {r36} -> {st36(p36)}, crossed {len(crossed36)}, wavy {len(wavy36)}")
                p36b = os.path.join(d, "v53-centre.cdxml")
                _indigo_build(["--smiles", "C[C@H](O)C=CC", "--engine", "indigo"], p36b, d, "v53b")
                either_to_wavy_file(p36b, "C[C@H](O)C=CC")
                pr36, rt36 = __import__("cdxml_mechanism").load(p36b)
                nodes36 = [nd.get("id") for pg in rt36.iter("page") for fr in pg.findall("fragment") for nd in fr.findall("n")]
                w36 = [(bb.get("B"), bb.get("E")) for bb in rt36.iter("b") if bb.get("Display") == "Wavy"]
                if len(w36) != 1 or nodes36[1] in w36[0]:
                    fails.append(f"36: C[C@H](O)C=CC wavy bonds {w36}; stereocentre node {nodes36[1]} must not be on one")
                p36c = os.path.join(d, "v53-diene.cdxml")
                _indigo_build(["--smiles", "CC=CC=CC", "--engine", "indigo"], p36c, d, "v53c")
                r36c = either_to_wavy_file(p36c, "CC=CC=CC")
                pr36c, rt36c = __import__("cdxml_mechanism").load(p36c)
                dbl36 = [{bb.get("B"), bb.get("E")} for bb in rt36c.iter("b") if bb.get("Order") == "2"]
                mid36 = [bb for bb in rt36c.iter("b") if bb.get("Order", "1") == "1"
                         and all({bb.get("B"), bb.get("E")} & x for x in dbl36)]
                if r36c != (2, 0) or st36(p36c) != ["STEREOANY", "STEREOANY"] or any(bb.get("Display") for bb in mid36):
                    fails.append(f"36: CC=CC=CC -> {r36c}, {st36(p36c)}, middle bond {[bb.attrib for bb in mid36]}")
        except Exception as ex36:  # noqa: BLE001
            fails.append(f"36: v53 either checks raised {ex36.__class__.__name__}: {ex36}")
        # 36b (v55, 6 mechstage-db steps): the wavy mark never goes on a single bond whose far end is on another
        #     double bond that can have E/Z (the reader would take THAT geometry as not given). Open 1=2; end 2's only
        #     neighbour 3 is on the double bond 3=4, end 1 has two plain neighbours -> the mark goes on 1-6 / 1-7.
        #     Control: with 3=4 inside a 5-membered ring (no E/Z) the 2-3 side is no longer excluded.
        n += 1
        try:
            import xml.etree.ElementTree as ET
            x36b = ('<CDXML><page><fragment>' + ''.join(f'<n id="{i}"/>' for i in range(1, 8)) +
                    '<b B="6" E="1"/><b B="7" E="1"/><b B="1" E="2" Order="2"/><b B="2" E="3"/>'
                    '<b B="3" E="4" Order="2"/><b B="4" E="5"/></fragment></page></CDXML>')
            r36b = iupac_wavy_either(ET.fromstring(x36b), [("1", "2")])
            ring36b = ('<CDXML><page><fragment>' + ''.join(f'<n id="{i}"/>' for i in range(1, 7)) +
                       '<b B="1" E="2" Order="2"/><b B="2" E="3"/><b B="3" E="4" Order="2"/><b B="4" E="5"/>'
                       '<b B="5" E="6"/><b B="6" E="3"/></fragment></page></CDXML>')
            r36r = iupac_wavy_either(ET.fromstring(ring36b), [("1", "2")])
            marks = {frozenset(w) for w in (r36b[0].get("wavy") or [])}
            if (frozenset(("2", "3")) in marks or not marks
                    or [frozenset(w) for w in (r36r[0].get("wavy") or [])] != [frozenset(("2", "3"))]):
                fails.append(f"36b: wavy next to another E/Z double bond: chain {r36b}, ring control {r36r}")
        except Exception as ex36b:  # noqa: BLE001
            fails.append(f"36b: raised {ex36b.__class__.__name__}: {ex36b}")
        # 37 (v53, the author's ruling 2026-12-15): the identity gate takes a WAVY mark as 'geometry not given'. ChemDraw's
        #    own SMILES gives such a bond an E or Z (measured: C/C=N/C), so with open_ok a drawing that differs from the
        #    pinned compound ONLY by the E/Z of the bonds its SMILES leaves open is the pinned compound -- and nothing
        #    else is relaxed: a stereocentre, an E/Z the SMILES gives, too many open bonds, another skeleton [controls].
        try:
            def st37(smi_pinned, drawn, open_ok):
                return compare_keys([_identity_key(drawn)], expected_identities(smiles=smi_pinned, open_ok=open_ok))
            r_ctl = st37("CC=NC", "C/C=N/C", False)["status"]                       # v52 behaviour: another stereoisomer
            r_e, r_z, r_any = (st37("CC=NC", d, True)["status"] for d in ("C/C=N/C", "C/C=N\\C", "CC=NC"))
            r_dien = [st37("CC=CC=CC", d, True)["status"] for d in ("C/C=C/C=C/C", "C/C=C\\C=C/C", "C/C=C/C=C\\C", "C/C=C\\C=C\\C")]
            r_cen_ok = st37("C[C@H](O)C=CC", "C[C@H](O)/C=C/C", True)["status"]
            r_cen_bad = st37("C[C@H](O)C=CC", "C[C@@H](O)/C=C/C", True)["status"]     # a real stereocentre error
            r_given = st37("C/C=N/C", "C/C=N\\C", True)["status"]                    # an E/Z the SMILES gives: not relaxed
            r_skel = st37("CC=CC=CC", "CC=CC=CCC", True)["status"]                    # another skeleton
            many = "C" + "C=C" * 7 + "C"                                              # 7 open bonds: over the limit
            n_many = len(open_bond_aliases(many))
            n += 1
            ok37 = (r_ctl == "stereo" and r_e == "same" and r_z == "same" and r_any == "same"
                    and r_dien == ["same"] * 4 and r_cen_ok == "same" and r_cen_bad == "stereo"
                    and r_given == "stereo" and r_skel != "same" and n_many == 0
                    and st37("CC=NC", "C/C=N/C", True)["open_either"] == ["the --smiles input"])
            if not ok37:
                fails.append(f"37: open_ok gate: control {r_ctl}, E {r_e}, Z {r_z}, open {r_any}, diene {r_dien}, "
                             f"centre ok {r_cen_ok} / wrong {r_cen_bad}, given E/Z {r_given}, skeleton {r_skel}, "
                             f"aliases over the limit {n_many}")
        except Exception as ex37:  # noqa: BLE001
            fails.append(f"37: v53 open-bond gate checks raised {ex37.__class__.__name__}: {ex37}")
        # ---- v43 --------------------------------------------------------------------------------
        # 32: the offline reader. L-alanine drawn as a CDXML; the same file with its wedge turned
        #     into a hash is D-alanine (MUTATION), and a file whose atom is an R group is "not read".
        def ala(display, extra=""):
            pth = os.path.join(d, f"ala-{display}{len(extra)}.cdxml")
            open(pth, "w").write('<CDXML><page><fragment>'
                                 '<n id="1" p="0 14.4"/><n id="2" p="12.47 7.2"/>'
                                 '<n id="3" Element="7" NumHydrogens="2" p="12.47 -7.2"/>'
                                 '<n id="4" p="24.94 14.4"/><n id="5" Element="8" p="24.94 28.8"/>'
                                 '<n id="6" Element="8" NumHydrogens="1" p="37.41 7.2"/>'
                                 f'<b B="2" E="1"/><b B="2" E="3" Display="{display}"/><b B="2" E="4"/>'
                                 f'<b B="4" E="5" Order="2"/><b B="4" E="6"/>{extra}</fragment></page></CDXML>')
            return pth
        if _identity_key("C[C@H](N)C(=O)O") is None or not offline_read(ala("WedgeBegin"))["ok"]:
            print("  [SKIP] no RDKit in this interpreter; offline reader not exercised (cases 32-35)")
        else:
            exp_l = expected_identities(smiles="C[C@H](N)C(=O)O")
            exp_d = expected_identities(smiles="C[C@@H](N)C(=O)O")
            rw, rh = offline_read(ala("WedgeBegin")), offline_read(ala("WedgedHashBegin"))
            kw, kh = rw["keys"][0], rh["keys"][0]
            n += 1
            want_w = exp_l if kw == exp_l[0][1] else exp_d            # which enantiomer the wedge fixture is
            want_h = exp_d if want_w is exp_l else exp_l
            if not kw or not kh or kw == kh or kw[:14] != kh[:14] or kh != want_h[0][1]:
                fails.append(f"32: wedge and hash read as {kw} / {kh}: not the two enantiomers of alanine")
            for reading, exp, want, word in ((rw, want_w, "ok", "are drawn as pinned"),
                                             (rh, want_w, "refuse", "DIFFERENT STEREOISOMER"),      # mutation
                                             (rw, expected_identities(smiles="CCO"), "refuse", "not among the structures drawn"),
                                             (rw, None, "note", "no identity file"),
                                             (dict(ok=False, why="x", n_frag=0, keys=[]), want_w, "note", "NOT done")):
                n += 1
                lv, msg, cmp_ = offline_verdict(reading, exp, "t")
                if lv != want or word not in msg or (cmp_ is True) != (lv in ("ok", "refuse")):
                    fails.append(f"32: offline verdict {lv}/{cmp_} ({msg[:80]}...), want {want} with {word!r}")
            # an unreadable structure on the page turns a refusal into a warning: the page was not all read
            n += 1
            part = dict(ok=True, why="", n_frag=2, keys=[kh, None])
            if offline_verdict(part, want_w, "t")[0] != "warn":
                fails.append(f"32: a partial offline reading still refuses: {offline_verdict(part, want_w, 't')[:2]}")
            # 33: ChemDraw's stereo refusal against an offline 'all as pinned' -> settled by the third reader
            n += 1
            rb = ("refuse", "readback (t): ChemDraw reads 1 drawn structure(s) as a DIFFERENT STEREOISOMER of what is pinned: x.")
            g = globals()
            keep = g["indigo_read"]
            try:
                g["indigo_read"] = lambda pth: dict(ok=True, keys=[kw])
                a33 = settle_readers(rb[0], rb[1], "ok", "m", True, "f", want_w)
                g["indigo_read"] = lambda pth: dict(ok=True, keys=[kh])          # mutation: the third reader disagrees
                b33 = settle_readers(rb[0], rb[1], "ok", "m", True, "f", want_w)
                g["indigo_read"] = lambda pth: dict(ok=False, why="none", keys=[])
                c33 = settle_readers(rb[0], rb[1], "ok", "m", True, "f", want_w)
                d33 = settle_readers(rb[0], rb[1], "refuse", "m", True, "f", want_w)   # offline refuses too: no appeal
            finally:
                g["indigo_read"] = keep
            if (a33[0], b33[0], c33[0], d33[0]) != ("warn", "refuse", "refuse", "refuse") or "NOT counted" not in a33[1]:
                fails.append(f"33: reader disagreement settled as {(a33[0], b33[0], c33[0], d33[0])}")
            # 33b (e727): the third reader is asked about the DISPUTED compound. Page = L-Ala + ethanol,
            #     both pinned; ChemDraw reads D-Ala + ethanol; Indigo reads L-Ala and cannot key the
            #     ethanol (as it cannot key the cyanide of vitamin B12, measured). Two of three readers
            #     stand behind each pinned compound -> warn. [controls: Indigo agrees with ChemDraw;
            #     ChemDraw does not read the ethanol either; no ChemDraw text -> all still refuse]
            n += 1
            exp_b = expected_identities(smiles="C[C@H](N)C(=O)O.CCO")
            kL, kD = exp_b[0][1], _identity_key("C[C@@H](N)C(=O)O")
            try:
                g["indigo_read"] = lambda pth: dict(ok=True, keys=[kL, None])
                a33b = settle_readers(rb[0], rb[1], "ok", "m", True, "f", exp_b, cd_text="C[C@H](C(O)=O)N.CCO")
                b33b = settle_readers(rb[0], rb[1], "ok", "m", True, "f", exp_b, cd_text="C[C@H](C(O)=O)N")
                c33b = settle_readers(rb[0], rb[1], "ok", "m", True, "f", exp_b, cd_text=None)
                g["indigo_read"] = lambda pth: dict(ok=True, keys=[kD, None])
                d33b = settle_readers(rb[0], rb[1], "ok", "m", True, "f", exp_b, cd_text="C[C@H](C(O)=O)N.CCO")
            finally:
                g["indigo_read"] = keep
            got33b = (a33b[0], b33b[0], c33b[0], d33b[0])
            if got33b != ("warn", "refuse", "refuse", "refuse") or "two of the three" not in a33b[1]:
                fails.append(f"33b: disputed-compound settling gave {got33b} (want warn, refuse, refuse, refuse)")
            # 33c (v46): one compound pinned TWICE. ChemDraw reads L-Ala + D-Ala, Indigo [L-Ala, unkeyed]:
            #     Indigo's L-Ala may be the copy ChemDraw already agrees with, so the disputed copy has RDKit
            #     alone behind it -> refuse. [control: Indigo keys both copies as L-Ala -> warn]
            n += 1
            exp_c = expected_identities(smiles="C[C@H](N)C(=O)O.C[C@H](N)C(=O)O")
            try:
                g["indigo_read"] = lambda pth: dict(ok=True, keys=[kL, None])
                a33c = settle_readers(rb[0], rb[1], "ok", "m", True, "f", exp_c,
                                      cd_text="C[C@H](C(O)=O)N.C[C@@H](C(O)=O)N")
                g["indigo_read"] = lambda pth: dict(ok=True, keys=[kL, kL])
                b33c = settle_readers(rb[0], rb[1], "ok", "m", True, "f", exp_c,
                                      cd_text="C[C@H](C(O)=O)N.C[C@@H](C(O)=O)N")
            finally:
                g["indigo_read"] = keep
            if (a33c[0], b33c[0]) != ("refuse", "warn"):
                fails.append(f"33c: a twice-pinned compound settled as {(a33c[0], b33c[0])} (want refuse, warn)")
            # 34: layout defects are MEASURED. Two bonds drawn across each other; a clean chain.
            n += 1
            bad = os.path.join(d, "cross.cdxml")
            open(bad, "w").write('<CDXML><page><fragment><n id="1" p="0 0"/><n id="2" p="14.4 14.4"/>'
                                 '<n id="3" p="14.4 0"/><n id="4" p="0 14.4"/>'
                                 '<b B="1" E="2"/><b B="2" E="3"/><b B="3" E="4"/></fragment></page></CDXML>')
            dfx, dok = layout_defects(bad), layout_defects(ala("WedgeBegin"))
            if not dfx or dfx["crossing"] != 1 or not dok or dok["crossing"] or dok["overlap"] or dok["spread"] > 0.05:
                fails.append(f"34: layout defects measured as {dfx} (want 1 crossing) / {dok} (want none)")
            if _layout_score(dok, True) != 0 or _layout_score(dok, False) < 1000 or _layout_score(dfx, True) < 10:
                fails.append("34: the layout score does not put identity first and a clean drawing at 0")
            # 34b (layout-B10): an atom lying exactly ON a bond it is not an end of. The sign test of 34 sees no
            # crossing (one product is 0); 0.01 pt off the line it does [control]. Through v45: no defect at all.
            n += 1
            def onb(y):
                pth = os.path.join(d, f"onbond{y}.cdxml")
                open(pth, "w").write('<CDXML><page><fragment><n id="1" p="0 0"/><n id="2" p="14.4 0"/>'
                                     f'<n id="3" p="7.2 {y}"/><n id="4" p="7.2 14.4"/><n id="5" p="21.6 14.4"/>'
                                     '<b B="1" E="2"/><b B="3" E="4"/><b B="4" E="5"/></fragment></page></CDXML>')
                return layout_defects(pth)
            don, dtip = onb(0), onb(-0.01)
            if (not don or don.get("onbond") != 1 or don["crossing"] or don["overlap"] or _layout_score(don, True) < 10
                    or not dtip or dtip["crossing"] != 1 or dok.get("onbond") != 0
                    or "lying on a bond" not in _describe_defects(don)):
                fails.append(f"34b: an atom on a bond measured as {don}; tipped off it {dtip}; clean {dok}")
        # 35: a structure built from a SMILES is SCALED to the ACS bond length, and the scale is uniform
        n += 1
        big = os.path.join(d, "big.cdxml")
        open(big, "w").write('<CDXML BondLength="30.000000"><page><fragment><n id="1" p="0 0"/><n id="2" p="30 0">'
                             '<t p="30 0"><s size="10">O</s></t></n><n id="3" p="45 25.980762"/>'
                             '<b B="1" E="2"/><b B="2" E="3"/></fragment></page></CDXML>')
        sc35 = scale_own_cdxml(big)
        t35 = open(big).read()
        if (not sc35 or abs(sc35[0] - 30) > 0.01 or abs(sc35[1] - acs1996.FIXED_LENGTH_PT) > 0.01
                or not re.search(r'p="14\.400\d 0\.0000"', t35) or 'BondLength="14.40"' not in t35 or 'size="10"' not in t35
                or scale_own_cdxml(big)[0] != scale_own_cdxml(big)[1]):
            fails.append(f"35: 30 pt drawing scaled as {sc35}: {t35[:160]}")
        # 35b (v44): the same 30 pt drawing given as a FILE is scaled too -- unless ChemDraw wrote it,
        # or it is not oversized, or its labels carry measured boxes
        n += 1
        body35 = ('<page><fragment><n id="1" p="0 0"/><n id="2" p="30 0"><t p="30 0"><s size="10">O</s></t></n>'
                  '<n id="3" p="45 25.980762"/><b B="1" E="2"/><b B="2" E="3"/></fragment></page></CDXML>')
        g35, a35, b35, s35 = (os.path.join(d, x) for x in ("gen35.cdxml", "author35.cdxml", "boxed35.cdxml", "small35.cdxml"))
        open(g35, "w").write('<CDXML CreationProgram="Indigo" BondLength="30">' + body35)
        open(a35, "w").write('<CDXML CreationProgram="ChemDraw 22.0.0.22" BondLength="30">' + body35)
        open(b35, "w").write('<CDXML BondLength="30">' + body35.replace('<t p="30 0">', '<t p="30 0" BoundingBox="27 -4 34 4">'))
        open(s35, "w").write('<CDXML BondLength="18">' + body35.replace("30 0", "18 0").replace("45 25.980762", "27 15.588"))
        r35 = scale_generator_cdxml(g35)
        before_a = open(a35).read()
        if (not isinstance(r35, tuple) or abs(r35[1] - acs1996.FIXED_LENGTH_PT) > 0.01 or scale_generator_cdxml(a35) is not None
                or open(a35).read() != before_a or not isinstance(scale_generator_cdxml(b35), str)
                or 'p="30 0"' not in open(b35).read() or scale_generator_cdxml(s35) is not None):
            fails.append(f"35b: a generator-written 30 pt FILE scaled as {r35}; author's file {scale_generator_cdxml(a35)}; "
                         f"boxed {scale_generator_cdxml(b35)!r:.60}; 18 pt {scale_generator_cdxml(s35)}")
        # 35c (v45): a drawing of several species in ONE fragment (a salt as sold) is read species by
        # species, so a correct drawing of a sodium salt is "same", not "missing"; a double bond whose
        # geometry the SMILES leaves open is reported (ChemDraw draws it crossed)
        n += 1
        try:
            salt = "CC(=O)[O-].[Na+]"
            sp = os.path.join(d, "salt35c.cdxml")
            open(sp, "w").write('<CDXML BondLength="14.4"><page><fragment><n id="1" p="0 0"/><n id="2" p="14.4 0"/>'
                                '<n id="3" Element="8" p="21.6 -12.5"><t p="21.6 -12.5"><s>O</s></t></n>'
                                '<n id="4" Element="8" Charge="-1" p="21.6 12.5"><t p="21.6 12.5"><s>O-</s></t></n>'
                                '<n id="5" Element="11" Charge="1" p="50 12.5"><t p="50 12.5"><s>Na+</s></t></n>'
                                '<b B="1" E="2"/><b B="2" E="3" Order="2"/><b B="2" E="4"/></fragment></page></CDXML>')
            rd35 = offline_read(sp)
            st35 = compare_keys(rd35["keys"], expected_identities(smiles=salt))["status"] if rd35["ok"] else "unread"
            ud35 = (unspecified_double_bonds("CC(N=Cc1ccccc1)C"), unspecified_double_bonds("CC(/N=C/c1ccccc1)C"))
            if st35 != "same" or ud35[1]:
                fails.append(f"35c: a salt drawn in one fragment read as {st35!r}; unspecified C=N {ud35}")
            if not ud35[0]:
                fails.append("35c: an imine without / \\ was not reported as unspecified")
            # 66 (v45b): the crossed-bond warning names only bonds that ARE drawn crossed -- not an allene's
            # cumulated C=C (axial chirality), not a C=NH (its H is not drawn); an aldimine C=N, an oxime, a C=C
            # and an N-substituted amidine C=N (crossed when an RDKit-family layout is chosen) still are
            n += 1
            quiet = {x: unspecified_double_bonds(x) for x in ("CC=C=CC", "C=C=CC", "N=C(N)NCCC[C@H](N)C(=O)O",
                                                              "CC(=N)N", "CC=N")}
            loud = {x: unspecified_double_bonds(x) for x in ("CC=CC", "CC=NO", "CN=C(C)NC", "CC(N)=NO",
                                                             "Cc1ncc(COP(=O)(O)O)c(C=N[C@@H](C)C(=O)O)c1O")}
            if any(quiet.values()) or not all(loud.values()):
                fails.append(f"66: crossed double bonds reported as {quiet} / {loud}")
            # 67 (v45b): a drawing that differs from the pinned compound ONLY in its isotopic labels (13C, 2H,
            # 15N, 18O: both live in the second block of the key) is another ISOTOPOLOGUE, not another
            # stereoisomer; a stereo difference is still one, labels or not
            n += 1
            iso_cases = [("CC(=O)O", "[13CH3]C(=O)O", "isotope"), ("[13CH3]C(=O)O", "CC(=O)O", "isotope"),
                         ("CC(=O)O", "[2H]CC(=O)O", "isotope"), ("NCC(=O)O", "[15NH2]CC(=O)O", "isotope"),
                         ("CC(=O)O", "CC(=O)[18OH]", "isotope"),
                         ("N[C@@H](C)C(=O)O", "N[C@@H]([13CH3])C(=O)O", "isotope"),
                         ("N[C@@H](C)C(=O)O", "N[C@H]([13CH3])C(=O)O", "stereo"),     # mutation: label AND enantiomer
                         ("N[C@@H](C)C(=O)O", "N[C@H](C)C(=O)O", "stereo"),           # mutation: no label at all
                         ("C[C@H](O)[2H]", "C[C@@H](O)[2H]", "stereo"),               # stereo that the label makes
                         ("[13CH3]C(=O)O", "[13CH3]C(=O)O", "same")]
            got35g = [compare_keys([_identity_key(dr)], expected_identities(smiles=ex))["status"] for ex, dr, _ in iso_cases]
            if got35g != [w for _, _, w in iso_cases]:
                fails.append(f"67: isotope / stereo statuses {got35g}")
            exp_ac = expected_identities(smiles="CC(=O)O")
            for field, want, word in (("SMILES:1:[13CH3]C(O)=O", "refuse", "DIFFERENT ISOTOPOLOGUE"),
                                      ("SMILES:3:[13CH3]C(O)=O", "warn", "DIFFERENT ISOTOPOLOGUE"),
                                      ("SMILES:1:CC(O)=O", "ok", "is the pinned identity")):
                n += 1
                lvl, msg = readback_verdict(field, exp_ac, "t")
                if lvl != want or word not in msg or "STEREOISOMER" in msg:
                    fails.append(f"67: {field!r} -> {lvl} ({msg[:90]}...), want {want} with {word!r}")
            # ...the offline reader too: a CDXML whose methyl carbon is 13C, against acetic acid and against itself
            n += 1
            ip = os.path.join(d, "iso35g.cdxml")
            open(ip, "w").write('<CDXML BondLength="14.4"><page><fragment><n id="1" Isotope="13" p="0 0"/><n id="2" p="14.4 0"/>'
                                '<n id="3" Element="8" p="21.6 -12.5"><t p="21.6 -12.5"><s>O</s></t></n>'
                                '<n id="4" Element="8" p="21.6 12.5"><t p="21.6 12.5"><s>OH</s></t></n>'
                                '<b B="1" E="2"/><b B="2" E="3" Order="2"/><b B="2" E="4"/></fragment></page></CDXML>')
            lv_a, msg_a, _ = offline_verdict(offline_read(ip), exp_ac, "t")
            lv_b = offline_verdict(offline_read(ip), expected_identities(smiles="[13CH3]C(=O)O"), "t")[0]
            if lv_a != "refuse" or "DIFFERENT ISOTOPOLOGUE" not in msg_a or "STEREOISOMER" in msg_a or lv_b != "ok":
                fails.append(f"67: offline reading of 13C-acetic acid: {lv_a} ({msg_a[:90]}...) / as pinned: {lv_b}")
            # ...and ChemDraw's isotope refusal against an offline 'as pinned' still goes to the third reader
            n += 1
            k13 = _identity_key("[13CH3]C(=O)O")
            exp13 = expected_identities(smiles="[13CH3]C(=O)O")
            rb_iso = readback_verdict("SMILES:1:CC(O)=O", exp13, "t")
            g = globals()
            keep_ir = g["indigo_read"]
            try:
                g["indigo_read"] = lambda pth: dict(ok=True, keys=[k13])
                a35g = settle_readers(rb_iso[0], rb_iso[1], "ok", "m", True, "f", exp13)
                g["indigo_read"] = lambda pth: dict(ok=True, keys=[_identity_key("CC(=O)O")])   # mutation: it disagrees
                b35g = settle_readers(rb_iso[0], rb_iso[1], "ok", "m", True, "f", exp13)
            finally:
                g["indigo_read"] = keep_ir
            if (rb_iso[0], a35g[0], b35g[0]) != ("refuse", "warn", "refuse") or "isotope labels" not in a35g[1]:
                fails.append(f"67: isotope disagreement between readers settled as {(rb_iso[0], a35g[0], b35g[0])}")
            # 35d (v45): a steroid is laid out in the customary orientation -- ring A left of and below ring D
            sm = steroid_template_mol("C[C@H](CCCC(C)C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C")
            ri = sm.GetRingInfo().AtomRings() if sm is not None else []
            if sm is None or not ri:
                fails.append("35d: no steroid template for cholesterol")
            else:
                cf = sm.GetConformer()
                cen = lambda r: (sum(cf.GetAtomPosition(i).x for i in r) / len(r), sum(cf.GetAtomPosition(i).y for i in r) / len(r))
                d5 = next(r for r in ri if len(r) == 5)
                a6 = next(r for r in ri if len(r) == 6 and any(
                    any(nb.GetSymbol() == "O" for nb in sm.GetAtomWithIdx(i).GetNeighbors()) for i in r))
                (xa, ya), (xd, yd) = cen(a6), cen(d5)
                if not (xa < xd and ya < yd):
                    fails.append(f"35d: steroid not in the customary orientation (ring A {xa:.1f},{ya:.1f}; ring D {xd:.1f},{yd:.1f})")
            if steroid_template_mol("CCO") is not None:
                fails.append("35d: a non-steroid got a steroid template")
            # 35e (v45): a hand-drawn template's scaffold orientation is kept: biphenyl drawn with its axis at
            # 60 deg is the template; 4-methylbiphenyl laid out on it keeps that axis, and a molecule
            # sharing too little is left to the usual layout
            import math as _m
            from rdkit import Chem as _C
            from rdkit.Geometry import Point3D as _P
            tpl = _C.MolFromSmiles("c1ccc(cc1)-c1ccccc1")
            from rdkit.Chem import rdDepictor as _D
            _D.Compute2DCoords(tpl)
            cf = tpl.GetConformer()
            th = _m.radians(60) - _m.atan2(cf.GetAtomPosition(6).y - cf.GetAtomPosition(3).y, cf.GetAtomPosition(6).x - cf.GetAtomPosition(3).x)
            for i in range(tpl.GetNumAtoms()):
                q = cf.GetAtomPosition(i)
                cf.SetAtomPosition(i, _P(q.x * _m.cos(th) - q.y * _m.sin(th), q.x * _m.sin(th) + q.y * _m.cos(th), 0))
            tp = os.path.join(d, "tpl35e.mol")
            _C.MolToMolFile(tpl, tp)
            tm, cov = template_layout("Cc1ccc(cc1)-c1ccccc1", tp)
            ok35e = False
            if tm is not None:
                mt = tm.GetSubstructMatch(_C.MolFromSmarts("c1ccc(cc1)-c1ccccc1"))
                c2 = tm.GetConformer()
                a = _m.degrees(_m.atan2(c2.GetAtomPosition(mt[6]).y - c2.GetAtomPosition(mt[3]).y,
                                        c2.GetAtomPosition(mt[6]).x - c2.GetAtomPosition(mt[3]).x))
                ok35e = abs(((a - 60) + 180) % 360 - 180) < 2.0 or abs(((a + 120) + 180) % 360 - 180) < 2.0
            if not ok35e or template_layout("CCCCCCO", tp)[0] is not None:
                fails.append(f"35e: template orientation not kept (cover {cov}) or a molecule sharing nothing was laid out on it")
            # 68a-68e drive the layout engines (Indigo, no ChemDraw)
            if not os.path.exists(resolve("CHEM_INDIGO_PY", ".indigovenv", "bin", "python")):
                print("  [SKIP] no Indigo venv here; layout acceptance cases 68a-68e not run")
            else:
                g = globals()
                def steroid_frame(pth):                   # -> (A->D angle, ring C above the A-D line)
                    ms = [x for x in _C.MolsFromCDXMLFile(pth) if x is not None]
                    mt = ms[0].GetSubstructMatch(_C.MolFromSmarts(_STEROID_Q))
                    cf = ms[0].GetConformer()
                    cen = lambda r: (sum(cf.GetAtomPosition(mt[i]).x for i in r) / len(r),
                                     sum(cf.GetAtomPosition(mt[i]).y for i in r) / len(r))
                    (xa, ya), (xc, yc), (xd, yd) = cen(range(6)), cen((8, 9, 10, 11, 12, 16)), cen((12, 13, 14, 15, 16))
                    return _m.degrees(_m.atan2(yd - ya, xd - xa)), (xd - xa) * (yc - ya) - (yd - ya) * (xc - xa) > 0
                # 68a (stereo-B6): a steroid whose template layout squeezes the acetate C-O bond (megestrol acetate)
                # is still drawn in the customary orientation -- another engine's layout turned into it, defect-free.
                # Through v45 it fell back to Indigo's own layout: mirrored, A->D +10 deg with ring C below.
                n += 1
                meg = "CC1=C[C@@H]2[C@H](CC[C@]3([C@H]2CC[C@@]3(C(=O)C)OC(=O)C)C)[C@@]4(C1=CC(=O)CC4)C"
                r35 = os.path.join(d, "meg.cdxml")
                eng35, note35 = build_from_smiles(meg, r35, d, tag="meg")
                ang35, up35 = steroid_frame(r35)
                d35 = layout_defects(r35)
                if not eng35.startswith("steroid-") or abs(ang35 - 21) > 3 or not up35 or _layout_score(d35, True) \
                        or "customary orientation" not in (note35 or ""):
                    fails.append(f"68a: megestrol acetate drawn by {eng35} at A->D {ang35:.1f} deg (C above: {up35}), {d35}")
                n += 1                                    # mutation: no layout may be turned -> the orientation is lost, and SAID
                keep35 = g["onto_steroid_core"]
                try:
                    g["onto_steroid_core"] = lambda m, tol=0.1: False
                    eng35m, note35m = build_from_smiles(meg, os.path.join(d, "megm.cdxml"), d, tag="megm")
                finally:
                    g["onto_steroid_core"] = keep35
                if eng35m.startswith("steroid-") or "NOT in the customary orientation" not in (note35m or ""):
                    fails.append(f"68a: with nothing turned, {eng35m} / {(note35m or '')[-120:]}")
                # 68b (stereo-B6): a racemic steroid written as CXSMILES gets the customary orientation too, and its
                # &1 marks survive the MOL route (V3000); a MOL that drops them is refused [mutation: groups dropped]
                n += 1
                e2 = "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=C3C=CC(=C4)O |&1:1,4,5,6,9|"
                r35g = os.path.join(d, "e2.cdxml")
                eng35g, _ = build_from_smiles(e2, r35g, d, tag="e2")
                and35g = len(re.findall(r'EnhancedStereoType="And"', open(r35g).read()))
                ang35g, up35g = steroid_frame(r35g)
                if not eng35g.startswith("steroid-") or and35g != 5 or abs(ang35g - 21) > 3 or not up35g:
                    fails.append(f"68b: racemic estradiol (CXSMILES) by {eng35g}, {and35g} &-marks, A->D {ang35g:.1f}")
                n += 1
                keep35 = g["_mol_block"]
                def no_groups(m):
                    rw = _C.RWMol(m)
                    rw.SetStereoGroups([])
                    rw.SetIntProp("_MolFileChiralFlag", 1)
                    return _C.MolToMolBlock(rw)
                try:
                    g["_mol_block"] = no_groups
                    eng35x, note35x = build_from_smiles(e2, os.path.join(d, "e2x.cdxml"), d, tag="e2x")
                finally:
                    g["_mol_block"] = keep35
                if eng35x != "indigo" or "lost the &/or stereo marks" not in (note35x or ""):
                    fails.append(f"68b: a MOL without the &1 group was used ({eng35x}): {(note35x or '')[:120]}")
                # 68c (layout-B8): a hand-drawn template is kept unless CLEARLY worse than the usual layout. Hexane
                # laid out folded across itself (1 crossing, an atom on a bond) is not used; one bond 20 % long is kept,
                # and the note says why; the same fold IN the hand drawing itself is the author's and is kept.
                def fake_template(xy, own_hits=0):
                    def tl(smiles, template_path, **kw):
                        from rdkit.Geometry import Point3D as _P3
                        m = _C.MolFromSmiles("CCCCCC")
                        cf = _C.Conformer(6)
                        for i, (x, y) in enumerate(xy):
                            cf.SetAtomPosition(i, _P3(x, y, 0))
                        m.AddConformer(cf, assignId=True)
                        for k in ("overlap", "crossing", "onbond", "polygon", "spread"):
                            m.SetDoubleProp(f"_template_own_{k}", float(own_hits if k in ("crossing", "onbond") else 0))
                        return m, 1.0
                    return tl
                fold = [(0, 0), (1.5, 0), (1.5, 1.5), (0, 1.5), (0.75, 0.2), (1.0, -1.279)]
                zig = [(1.299 * i, 0.75 * (i % 2)) for i in range(5)] + [(1.299 * 4 + 1.2 * 1.299, 0.75 * 1.2)]
                keep35 = g["template_layout"]
                got35h = []
                try:
                    for xy, own in ((fold, 0), (zig, 0), (fold, 1)):
                        n += 1
                        g["template_layout"] = fake_template(xy, own)
                        got35h.append(build_from_smiles("CCCCCC", os.path.join(d, f"hx{len(got35h)}.cdxml"), d,
                                                        tag=f"hx{len(got35h)}", template="fake.cdxml"))
                finally:
                    g["template_layout"] = keep35
                if [e for e, _ in got35h] != ["indigo", "template", "template"] or "was NOT used" not in (got35h[0][1] or "") \
                        or "kept although" not in (got35h[1][1] or ""):
                    fails.append(f"68c: template acceptance {[(e, (t or '')[:60]) for e, t in got35h]}")
                # 68d (v46, layout-B8): the same folded template (1 crossing) when NO usual engine draws the pinned
                # structure: the template drawing, which reads back, is kept -- never thrown away for a drawing the
                # gate will refuse. [control: 68c's first case, where the usual layout reads back, drops the fold]
                n += 1
                keep35, keep35r = g["template_layout"], g["offline_read"]
                def blind_read(pth, _real=keep35r):
                    rd = _real(pth)
                    if rd.get("ok") and not os.path.basename(pth).endswith("-template.cdxml"):
                        rd = dict(rd, keys=["AAAAAAAAAAAAAA-BBBBBBBBBB-N" for _ in rd["keys"]])
                    return rd
                try:
                    g["template_layout"], g["offline_read"] = fake_template(fold, 0), blind_read
                    e35h2, n35h2 = build_from_smiles("CCCCCC", os.path.join(d, "hxb.cdxml"), d, tag="hxb",
                                                     template="fake.cdxml")
                finally:
                    g["template_layout"], g["offline_read"] = keep35, keep35r
                if e35h2 != "template":
                    fails.append(f"68d: a template that reads back lost to layouts that do not: {e35h2} / {(n35h2 or '')[:120]}")
                # 68e (layout-B9): a layout Indigo refuses is NAMED in the note with the first Indigo error, not the
                # second (the reaction reader's "bad header"); ajmaline's RDKit layouts are refused that way
                n += 1
                tb = ("indigo.indigo.indigo_exception.IndigoException: stereocenters: angle between bonds is too small\n\n"
                      "During handling of the above exception, another exception occurred:\n"
                      "indigo.indigo.indigo_exception.IndigoException: RXN loader: bad header\n")
                eng35i, note35i = build_from_smiles(
                    "CC[C@H]1[C@@H]2C[C@H]3[C@H]4[C@@]5(C[C@@H]([C@H]2[C@H]5O)N3[C@@H]1O)C6=CC=CC=C6N4C",
                    os.path.join(d, "ajm.cdxml"), d, tag="ajm")
                if _indigo_refusal(tb) != "stereocenters: angle between bonds is too small" \
                        or not re.search(r"rdkit: not used, Indigo refused it: stereocenters", note35i or ""):
                    fails.append(f"68e: a refused layout not named ({_indigo_refusal(tb)!r}): {(note35i or '')[:160]}")
            n35, f35 = _selftest_v46(d)
            n += n35
            fails.extend(f35)
            # 69a-69d (v46): the search for more layouts (cage_layout.py) after the stock engines.
            import contextlib, io
            g = globals()
            keep_budget, keep_more = g["CAGE_LAYOUT_BUDGET_S"], g["more_layouts"]

            def build35(smi, tag, budget=None):
                tmp35 = os.path.join(d, "t" + tag)
                os.makedirs(tmp35, exist_ok=True)
                out35 = os.path.join(d, tag + ".cdxml")
                if budget is not None:
                    g["CAGE_LAYOUT_BUDGET_S"] = budget
                try:
                    with contextlib.redirect_stderr(io.StringIO()):
                        eng, note = build_from_smiles(smi, out35, tmp35, tag=tag)
                finally:
                    g["CAGE_LAYOUT_BUDGET_S"] = keep_budget
                rd35 = offline_read(out35)
                same = rd35["ok"] and compare_keys(rd35["keys"], expected_identities(smiles=smi))["status"] == "same"
                return eng, note or "", layout_defects(out35), same, out35
            # 69a: camphor -- every stock engine leaves a crossing or an atom on an atom -- is drawn on the
            # textbook template: no crossing, no overlap, read back as the SMILES; its two short bonds named
            smi35f = "CC1(C2CCC1(C(=O)C2)C)C"
            n += 1
            e35f, t35f, d35f, s35f, _ = build35(smi35f, "c35f")
            if not (e35f == "cage:bornane-template" and s35f and d35f and d35f["crossing"] == 0 and d35f["overlap"] == 0
                    and "short on purpose" in t35f):
                fails.append(f"69a: camphor drawn by {e35f} ({d35f}, read back as the SMILES: {s35f})")
            n += 1                                     # mutation control: the search off -> the stock crossing again
            e35x, _, d35x, _, _ = build35(smi35f, "c35x", budget=0)
            if e35x.startswith("cage") or not d35x or d35x["crossing"] + d35x["overlap"] < 1:
                fails.append(f"69a [control]: with the search off camphor is still clean ({e35x}, {d35x})")
            # 69b: morphine -- atoms on top of each other in every stock layout -- on the morphinan template,
            # same compound, no overlap, bonds within 15 %, the bridge's crossing reported as the book's own
            smi35g = "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O"
            n += 1
            e35g, t35g, d35g, s35g, _ = build35(smi35g, "c35g")
            if not (e35g == "cage:morphinan-template" and s35g and d35g and d35g["overlap"] == 0 and d35g["spread"] < 0.15
                    and "crossing drawn on purpose" in t35g):
                fails.append(f"69b: morphine drawn by {e35g} ({d35g}, read back as the SMILES: {s35g})")
            n += 1
            e35y, _, d35y, _, _ = build35(smi35g, "c35y", budget=0)
            if e35y.startswith("cage") or not d35y or d35y["overlap"] < 1:
                fails.append(f"69b [control]: with the search off morphine has no atom on an atom ({e35y}, {d35y})")
            # 69c: a structure without a defect never reaches the search, and its drawing is byte-identical
            calls = []
            n += 1
            try:
                g["more_layouts"] = lambda *a, **k: calls.append(1) or keep_more(*a, **k)
                e35h, _, _, _, p35h = build35("CC(=O)Oc1ccccc1C(=O)O", "c35h")
                b35h = open(p35h).read()
                _, _, _, _, p35z = build35("CC(=O)Oc1ccccc1C(=O)O", "c35z", budget=0)
            finally:
                g["more_layouts"] = keep_more
            if calls or b35h != open(p35z).read():
                fails.append(f"69c: aspirin reached the search ({len(calls)} call(s)) or its drawing changed")
            # 69d: ChemDraw's Clean Up does not run on a layout from the search (it would lay it out again,
            # unjudged); it still runs on every stock engine's layout (the control)
            n += 1
            if (clean_up_for_layout("cage:bornane-template") or clean_up_for_layout("steroid-template+relax")
                    or not all(clean_up_for_layout(e) for e in ("indigo", "rdkit", "coordgen", "rdkit-templates",
                                                                  "steroid-template", "template"))):
                fails.append("69d: Clean Up decided wrongly for a search layout or a stock one")
            if ok:                                     # through ChemDraw: camphor keeps its template as drawn
                n += 1
                s35i = os.path.join(d, "cam35i.cdxml")
                try:
                    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                        render(smiles=smi35f, out=os.path.join(d, "cam35i.png"), keep_chemdraw_cdxml=s35i, verbose=False)
                    d35i = layout_defects(s35i)
                except SystemExit as ex:
                    d35i = f"render refused: {ex}"
                if not isinstance(d35i, dict) or d35i["crossing"] or d35i["overlap"]:
                    fails.append(f"69d: camphor as ChemDraw saved it: {d35i} (want the template's 0 crossing, 0 overlap)")
        except ImportError:
            pass
        # 36: things drawn on top of each other are counted; a clean page counts 0
        n += 1
        def page(cap_box, arrow):
            pth = os.path.join(d, f"ov{abs(hash((cap_box, arrow)))}.cdxml")
            open(pth, "w").write('<CDXML><page><fragment BoundingBox="40 40 70 60"><n id="1" p="40 50"/><n id="2" p="54.4 50"/>'
                                 '<n id="3" p="68.8 50"><t p="66 54" BoundingBox="65 45 78 56"><s>OH</s></t></n>'
                                 '<b B="1" E="2"/><b B="2" E="3"/></fragment>'
                                 f'<t p="50 80" BoundingBox="{cap_box}"><s>caption</s></t>'
                                 f'<arrow Tail3D="{arrow[0]} 0" Head3D="{arrow[1]} 0"/></page></CDXML>')
            return pth
        clean36 = overlap_report(page("40 72 80 82", ("100 50", "160 50")))
        capbond = overlap_report(page("40 44 60 56", ("100 50", "160 50")))        # caption over the first bond
        arrowhit = overlap_report(page("40 72 80 82", ("20 50", "160 50")))         # arrow through the structure
        if clean36[1] != 0 or capbond[1] < 1 or " 0 text/bond" in capbond[0] or arrowhit[1] < 1:
            fails.append(f"36: overlap counts clean {clean36[1]}, caption-on-bond {capbond}, arrow-through {arrowhit[1]}")
        # 36e (v1.1.1): a bond of ANOTHER atom that runs into a label near its own end, and within the 0.8 pt
        #   that v1.1.0 shaved off the box, counts; the control: the same bond 1 pt to the right of the box
        #   counts nothing. v1.1.0 counted 0 for both.
        n += 1
        def page_e(x):
            pth = os.path.join(d, f"ove{x}.cdxml")
            open(pth, "w").write('<CDXML><page><fragment><n id="1" p="40 50"/><n id="2" p="54.4 50"/>'
                                 '<n id="3" p="68.8 50"><t p="66 54" BoundingBox="66 45 80 56"><s>NH</s></t></n>'
                                 f'<n id="4" p="{x} 53"/><n id="5" p="{x} 67.4"/>'
                                 '<b B="1" E="2"/><b B="2" E="3"/><b B="4" E="5"/></fragment></page></CDXML>')
            return pth
        graze, clear_e = overlap_report(page_e(79.5)), overlap_report(page_e(81))
        if " 1 text/bond" not in (graze[0] or "") or " 0 text/bond" not in (clear_e[0] or ""):
            fails.append(f"36e: a bond grazing a label near its end: {graze[0]} (want 1 text/bond); 1 pt clear: "
                         f"{clear_e[0]} (want 0)")
        # 36n (v47): what overlap_report passes and a reader sees as touching. A bromide and a silyl ether label
        #   1.6 pt apart: overlap_report counts 0, near_report 1 [control: 3 pt apart, 0]; a '+' on ANOTHER
        #   atom's label counts, on its own atom's label it does not [control]; a frame line through a caption
        #   counts, a frame with air round it does not [control]
        def page_n(x_br, plus_of, frame):
            pth = os.path.join(d, f"near{abs(hash((x_br, plus_of, frame)))}.cdxml")
            open(pth, "w").write(
                '<CDXML><page><fragment><n id="1" p="40 50"/><n id="2" p="54.4 50"/>'
                f'<n id="3" p="68.8 50" Element="8"><t p="66 54" BoundingBox="65 45 88 56"><s>OTBS</s></t></n>'
                f'<n id="4" p="{x_br + 4} 34" Element="35"><t p="{x_br} 38" BoundingBox="{x_br} 30 {x_br + 9} 43.4"><s>Br</s></t></n>'
                '<n id="5" p="40 70" Element="7"><t p="37 74" BoundingBox="36.5 66 43.5 74"><s>N</s></t></n>'
                '<b B="1" E="2"/><b B="2" E="3"/><b B="2" E="4"/><b B="1" E="5"/>'
                f'<graphic id="9" BoundingBox="70 47 62.5 47" GraphicType="Symbol" SymbolType="Plus">'
                f'<represent object="{plus_of}" attribute="Charge"/></graphic></fragment>'
                '<t p="50 100" BoundingBox="40 95 80 105"><s>caption</s></t>'
                f'<graphic id="10" BoundingBox="{frame}" GraphicType="Rectangle"/></page></CDXML>')
            return pth
        n += 1
        nr_close, nr_far = near_report(page_n(60, 3, "20 20 120 120")), near_report(page_n(40, 3, "20 20 120 120"))
        ov_close = overlap_report(page_n(60, 3, "20 20 120 120"))
        if not (" 0 text/text" in ov_close[0] and nr_close[1] == 1 and ": 1 label or atom pair(s) under 2 pt" in nr_close[0]
                and nr_far[1] == 0):
            fails.append(f"36n: two labels 1.6 pt apart: overlap_report {ov_close}, near_report {nr_close}; 3 pt apart [control] {nr_far}")
        n += 1
        nr_sym = near_report(page_n(40, 5, "20 20 120 120"))                  # the '+' belongs to the N, and sits on the OTBS
        if not (nr_sym[1] == 1 and " 1 symbol hit(s)" in nr_sym[0] and " 0 symbol hit(s)" in nr_far[0]):
            fails.append(f"36n: a charge symbol on another atom's label: {nr_sym}; on its own atom's [control]: {nr_far}")
        n += 1
        nr_frame = near_report(page_n(40, 3, "20 20 120 100"))                # the lower frame line runs through the caption
        if not (nr_frame[1] == 1 and " 1 frame hit(s)" in nr_frame[0] and " 0 frame hit(s)" in nr_far[0]):
            fails.append(f"36n: a frame line through a caption: {nr_frame}; a frame with air [control]: {nr_far}")
        n += 1
        dpath = os.path.join(d, "dup_ids.cdxml")
        open(dpath, "w").write('<?xml version="1.0"?><CDXML><page id="1"><fragment id="100001"><n id="100002" p="0 0"/>'
                               '<n id="100003" p="14.4 0"/><b id="100004" B="100002" E="100003"/></fragment>'
                               '<fragment id="100001"><n id="100002" p="40 0"/></fragment></page></CDXML>')
        dup_bad = duplicate_id_report(dpath)
        clean_page = duplicate_id_report(page_n(40, 3, "20 20 120 120"))
        if not (dup_bad[1] == 2 and "100001" in dup_bad[0] and "100002" in dup_bad[0] and clean_page[1] == 0):
            fails.append(f"36d: repeated object ids not counted: {dup_bad}; a page without repeats [control]: {clean_page}")
        # 36e (v49): explicit [H] survive a layout engine other than Indigo's own (an iminium sends it there)
        n += 1
        def _drawn_atoms(smi, tag):
            pth = os.path.join(d, f"h36e-{tag}.cdxml")
            build_from_smiles(smi, pth, d, tag=f"h36e{tag}")
            scale_own_cdxml(pth)
            import cdxml_scheme as _S
            return [z for _, z in _S.node_elements(_S.parse_fragment(pth)[0])]
        try:
            got_h = _drawn_atoms("CC=[N+]([H])C", "h")                        # 5 atoms, the H written out
            got_ctl = _drawn_atoms("CC=[NH+]C", "c")                          # 4 atoms [control]
        except SystemExit as e:
            got_h, got_ctl = f"SystemExit {e}", None
        if not (got_h == [6, 6, 7, 1, 6] and got_ctl == [6, 6, 7, 6]):
            fails.append(f"36e: explicit H lost on a non-Indigo layout: drawn {got_h} (want C C N H C); "
                         f"without the H [control]: {got_ctl}")
        # 37: the CDXML ChemDraw saves back is asked for LAST, under a name this tool will recognise
        n += 1
        scr37 = _applescript(os.path.join(d, DOC_PREFIX + "x.cdxml"), [(os.path.join(d, "o.png"), "PNG")],
                             cdxml_out=os.path.join(d, DOC_PREFIX + "saved-1.cdxml"))
        if not (0 < scr37.find('do command "selectAll"') < scr37.find('save d in cdxF as "ChemDraw XML"')
                < scr37.find("close d saving no")):
            fails.append("37: the CDXML save-back is not after the readback and before the close")
        try:
            _applescript(os.path.join(d, DOC_PREFIX + "x.cdxml"), [(os.path.join(d, "o.png"), "PNG")],
                         cdxml_out=os.path.join(d, "saved.cdxml"))
            fails.append("37: a save-back name without the tool's prefix was accepted")
        except SystemExit:
            pass
        # 38: small molecules are written the way a chemist writes them; a larger one is left alone
        n += 1
        w38 = os.path.join(d, "water.cdxml")
        open(w38, "w").write('<CDXML><page><fragment><n id="5" Element="8" NumHydrogens="2" p="0 0"><t p="0 0">'
                             '<s font="3" size="10" face="96">OH</s> <s font="3" size="10" face="32">2</s></t></n>'
                             '</fragment></page></CDXML>')
        f38 = os.path.join(d, "form.cdxml")
        open(f38, "w").write('<CDXML><page><fragment><n id="5" p="0 0"/><n id="6" Element="8" p="30 0"><t p="30 0">'
                             '<s font="3" size="10" face="96">O</s></t></n><b B="5" E="6" Order="2"/></fragment></page></CDXML>')
        try:
            import rdkit  # noqa: F401
            r38a, r38b = tidy_small_molecule(w38, "O"), tidy_small_molecule(f38, "C=O")
            t38a, t38b = open(w38).read(), open(f38).read()
            if (r38a != ["H2O"] or t38a.index(">H</s>") > t38a.index(">O</s>") or r38b != ["CH2"]
                    or 'NumHydrogens="2"><t p="0 0">' not in t38b or tidy_small_molecule(f38, "CCO") is not None):
                fails.append(f"38: small-molecule labels: {r38a} / {r38b}")
        except ImportError:
            print("  [SKIP] no RDKit; small-molecule labels not exercised (case 38)")
        # 39 (v43/v43b): right and bottom get their margin from the PAGE, and the page of a non-poster
        # document is the printable area (523 x 770 per sheet), of a poster-space one the paper.
        def page39(name, x, page_attrs='HeightPages="1" WidthPages="1"', prog=""):
            p = os.path.join(d, name)
            open(p, "w").write(f'<CDXML {prog} BondLength="14.4"><page {page_attrs}><fragment><n id="1" p="100 100"/>'
                               f'<n id="2" p="{x} 100"/><b B="1" E="2"/></fragment></page></CDXML>')
            return p
        cd39 = 'CreationProgram="ChemDraw 22.0.0.22"'
        n += 1
        p39 = page39("wide.cdxml", 880)
        r39 = fit_pages(p39)
        t39 = open(p39).read()
        if (not r39 or (r39["wp"], r39["hp"]) != (2, 1) or not r39["changed"] or 'WidthPages="2"' not in t39
                or abs(r39["right"] - (1046 - 880)) > 1e-6 or fit_pages(p39)["changed"]):
            fails.append(f"39a: a drawing reaching x=880 did not get a second 523 pt sheet (or not idempotently): {r39}")
        n += 1
        p39b = page39("fits.cdxml", 480)
        before39 = open(p39b).read()
        r39b = fit_pages(p39b)
        if r39b["changed"] or open(p39b).read() != before39 or choose_page(p39b)[2] is not None \
                or open(p39b).read() != before39:
            fails.append(f"39b [control]: a drawing with 14 pt to spare had its page changed: {r39b}")
        n += 1
        p39c = page39("land.cdxml", 510)           # 510 + 28.8 > 523: the first v43 (595) let this one through
        l39, pg39, note39 = choose_page(p39c)
        t39c = open(p39c).read()
        p39n = page39("land-off.cdxml", 510)
        before39n = open(p39n).read()
        off39 = choose_page(p39n, auto=False)
        p39p = page39("poster.cdxml", 510, 'HeightPages="1" WidthPages="1" DrawingSpace="Poster"',
                      'PrintMargins="0 0 0 0"')
        p39q = page39("poster-margins.cdxml", 510, 'HeightPages="1" WidthPages="1" DrawingSpace="Poster" Width="900"')
        before39p = open(p39p).read()
        if (l39 is not True or _LANDSCAPE_MPI not in t39c or 'WidthPages="1"' not in t39c or not note39
                or "LANDSCAPE" not in note39 or off39 != (False, None, None) or open(p39n).read() != before39n
                or choose_page(p39p) != (False, None, None) or open(p39p).read() != before39p
                or choose_page(p39q)[0] is not True):
            fails.append(f"39c: x=510 on a default-margin page did not get the landscape sheet (a poster page with "
                         f"default margins is 523 wide too), or a zero-margin page (595 wide) / --no-auto-page "
                         f"was changed: {l39} {pg39} {off39}")
        n += 1
        p39d = page39("huge.cdxml", 900)
        l39d, pg39d, note39d = choose_page(p39d)
        if l39d is not False or (pg39d["wp"], pg39d["hp"]) != (2, 1) or _LANDSCAPE_MPI in open(p39d).read() \
                or "more than one page" not in (note39d or ""):
            fails.append(f"39d: x=900 fits no single sheet and must get two portrait ones, said: {l39d} {pg39d}")
        n += 1
        e39 = edge_report(page39("cd-land.cdxml", 800, 'BoundingBox="0 0 842 595" HeightPages="1" WidthPages="1"'))
        e39c = edge_report(page39("cd-port.cdxml", 500))
        e39p = edge_report(page39("cd-print.cdxml", 500, 'BoundingBox="0 0 523 770" HeightPages="1" WidthPages="1"', cd39))
        if ("right" in e39[1] or "A4 landscape" not in e39[0] or "right 42.0 pt" not in e39[0]
                or "right" not in e39c[1] or "landscape" in e39c[0] or "right 23.0 pt" not in e39c[0]
                or "right 23.0 pt" not in e39p[0] or "printable" not in e39p[0]):
            fails.append(f"39e: the edge check does not read the page (landscape paper box / printable area): "
                         f"{e39} / {e39c} / {e39p}")
        # 41 (v43b): an author's multi-sheet canvas that already has room is left alone; one that has
        # not grows by sheets and is not turned into a landscape page; a GENERATOR's page counts are
        # nobody's statement and are decided afresh
        n += 1
        p41 = page39("author-2x2.cdxml", 700, 'BoundingBox="0 0 1046 1540" HeightPages="2" WidthPages="2"', cd39)
        b41 = open(p41).read()
        r41 = choose_page(p41)
        p41b = page39("author-2x1.cdxml", 1040, 'BoundingBox="0 0 1046 770" HeightPages="1" WidthPages="2"', cd39)
        l41b, pg41b, _ = choose_page(p41b)
        p41c = page39("gen-2x1.cdxml", 700, 'HeightPages="1" WidthPages="2" DrawingSpace="Poster"',
                      'PrintMargins="0 0 0 0"')
        l41c, pg41c, note41c = choose_page(p41c)
        if r41 != (False, None, None) or open(p41).read() != b41 or l41b is not False \
                or (pg41b["wp"], pg41b["hp"]) != (3, 1) or _LANDSCAPE_MPI in open(p41b).read() \
                or l41c is not True or 'WidthPages="1"' not in open(p41c).read():
            fails.append(f"41: page not respected / not decided afresh: {r41} / {l41b} {pg41b} / {l41c} {pg41c}")
        n += 1
        d41 = sheet_page(open(page39("declared.cdxml", 200, 'BoundingBox="0 0 258.83 222.16" Width="258.83" '
                                     'Height="222.16" HeightPages="1" WidthPages="1" DrawingSpace="pages"', cd39)).read())
        u41 = sheet_page(open(page39("letter.cdxml", 200, 'BoundingBox="0 0 540 720" HeightPages="1" WidthPages="1"',
                                     cd39)).read())
        if d41[:2] != (523.0, 770.0) or u41[:2] != (540.0, 720.0):
            fails.append(f"41d: a declared content-size page believed, or ChemDraw's own page box not: {d41} / {u41}")
        # 42 (v43b): a document ChemDraw wrote keeps its fonts; a generator's is rewritten (the control)
        n += 1
        body42 = ('<fonttable id="1"><font id="3" charset="iso-8859-1" name="Arial"/><font id="7" charset="x" '
                  'name="Symbol"/></fonttable><page><t p="50 50"><s font="7" size="10">a</s><s font="3" size="10">'
                  '-keto</s></t><fragment><n id="1" p="60 60" EnhancedStereoType="Absolute"/></fragment></page></CDXML>')
        a42, g42 = os.path.join(d, "au.cdxml"), os.path.join(d, "gen.cdxml")
        open(a42, "w").write('<CDXML CreationProgram="ChemDraw 22.0.0.22" LabelFont="3" CaptionFont="3">' + body42)
        open(g42, "w").write('<CDXML CreationProgram="Indigo" LabelFont="3" CaptionFont="3">' + body42)
        c42a, c42g = normalize_cdxml(a42, a42 + ".o"), normalize_cdxml(g42, g42 + ".o")
        t42a, t42g = open(a42 + ".o").read(), open(g42 + ".o").read()
        if ('<s font="7" size="10">a</s>' not in t42a or 'EnhancedStereoType="Absolute"' not in t42a
                or c42a.get("author_document") != 2 or '<s font="7"' in t42g or c42g.get("runs") != 2
                or "Absolute" in t42g):
            fails.append(f"42: author fonts not kept, or the generator's not rewritten: {c42a} / {c42g}")
        # 43 (v43b): a label on two lines is counted; a one-line label is not (the control)
        n += 1
        if (wrapped_labels('<CDXML><t LineStarts="2 4" p="1 1"><s>COOH</s></t><t LineStarts="4" p="1 1"><s>COOH</s></t>'
                           '<t p="2 2"><s>x</s></t></CDXML>') != 1
                or wrapped_labels('<CDXML><t LineStarts="4"><s>COOH</s></t></CDXML>') != 0):
            fails.append("43: multi-line labels miscounted")
        # 44 (v43c): moving a drawing leaves the PAGE's box where it is, and takes the second copy of an
        # absolutely positioned label's position along; a relative offset is not a position [control]
        n += 1
        x44 = ('<CDXML BoundingBox="10 10 50 50"><page BoundingBox="0 0 540 720" WidthPages="1"><fragment '
               'BoundingBox="10 10 50 50"><n id="1" p="10 10"/></fragment><t id="6" p="20 40" BoundingBox="18 32 40 42">'
               '<s>x</s></t><chemicalproperty id="7" ChemicalPropertyDisplayID="6" PositioningType="absolute" '
               'PositioningOffset="20 40"/><chemicalproperty id="8" ChemicalPropertyDisplayID="6" '
               'PositioningOffset="3 4"/><objecttag PositioningType="offset" PositioningOffset="1 2"/></page></CDXML>')
        y44 = _translate_cdxml_text(x44, 5.0, 7.0)
        if ('<page BoundingBox="0 0 540 720" WidthPages="1">' not in y44 or 'p="25.0000 47.0000"' not in y44
                or 'PositioningType="absolute" PositioningOffset="25.0000 47.0000"' not in y44
                or 'PositioningOffset="3 4"' not in y44 or 'PositioningOffset="1 2"' not in y44
                or '<fragment BoundingBox="15.0000 17.0000 55.0000 57.0000">' not in y44
                or cdxml_unknown_position_attrs(x44)):
            fails.append("44: a move changed the page box, left an absolute label anchor behind, or moved a relative offset")
        # 45 (v43c): ChemDraw's poster page is the lower-case value and IS Width x Height; the capital-P
        # spelling is not a poster page [control]; an author's one-sheet document is given a second sheet
        # of ITS paper, never this tool's landscape record; a poster page is made larger, never smaller
        n += 1
        low = '<CDXML><page BoundingBox="0 0 900 600" Width="900" Height="600" DrawingSpace="poster" WidthPages="2"></page></CDXML>'
        cap = low.replace('"poster"', '"Poster"')
        p45 = page39("letter.cdxml", 530, 'BoundingBox="0 0 540 720" HeightPages="1" WidthPages="1"', cd39)
        l45, g45, _ = choose_page(p45)
        t45 = open(p45).read()
        p45p = page39("poster-own.cdxml", 880, 'BoundingBox="0 0 900 600" Width="900" Height="600" DrawingSpace="poster"', cd39)
        _, g45p, n45p = choose_page(p45p)
        t45p = open(p45p).read()
        p45q = page39("poster-roomy.cdxml", 480, 'BoundingBox="0 0 900 600" Width="900" Height="600" DrawingSpace="poster"', cd39)
        _, g45q, _ = choose_page(p45q)
        if (sheet_page(low)[:2] != (900.0, 600.0) or sheet_page(cap)[:2] != (1046.0, 770.0)
                or l45 or _LANDSCAPE_MPI in t45 or not g45 or (g45["wp"], g45["hp"]) != (2, 1) or g45["sheet"] != (540.0, 720.0)
                or not g45p or 'Width="909"' not in t45p or 'BoundingBox="0 0 909 600"' not in t45p or g45q):
            fails.append(f"45: poster page / author's sheet: low {sheet_page(low)[:2]}, cap {sheet_page(cap)[:2]}, "
                         f"letter landscape={l45} pages={g45}, poster grown={g45p}, roomy poster touched={g45q}")
        # 46 (v43c): a lock whose owner is gone is taken at once; one whose owner is alive is not [control]
        n += 1
        import contextlib, io, threading
        real_lock, real_legacy = globals()["LOCKDIR"], globals()["LEGACY_LOCKDIRS"]
        tmp_lock = os.path.join(d, "lock46")
        globals()["LOCKDIR"] = tmp_lock
        globals()["LEGACY_LOCKDIRS"] = []
        try:
            gone = subprocess.Popen([sys.executable, "-c", "pass"])
            gone.wait()
            os.mkdir(tmp_lock)
            open(os.path.join(tmp_lock, "pid"), "w").write(str(gone.pid))
            os.utime(tmp_lock, (time.time() - 30, time.time() - 30))
            t0 = time.time()
            with contextlib.redirect_stderr(io.StringIO()):
                with _ChemDrawLock(timeout=900):
                    took, mine = time.time() - t0, _lock_owner()
            os.mkdir(tmp_lock)
            open(os.path.join(tmp_lock, "pid"), "w").write(str(os.getpid()))
            os.utime(tmp_lock, (time.time() - 30, time.time() - 30))
            entered = []
            def grab():
                with _ChemDrawLock(timeout=900):
                    entered.append(1)
            th = threading.Thread(target=grab, daemon=True)
            th.start()
            th.join(3.0)
            waited = not entered
            shutil.rmtree(tmp_lock, ignore_errors=True)
            th.join(6.0)
            if took > 2.0 or mine != os.getpid() or not waited or os.path.exists(tmp_lock):
                fails.append(f"46: dead owner's lock taken in {took:.1f} s (owner recorded {mine}); a live owner's lock "
                             f"{'was respected' if waited else 'WAS BROKEN'}")
        finally:
            globals()["LOCKDIR"] = real_lock
            globals()["LEGACY_LOCKDIRS"] = real_legacy
        # 46b (v46): the lock is at a fixed path outside tempfile.gettempdir(), and a run holds the fixed lock
        # AND the legacy location(s) together, releasing all of them [control: the v45 lock was one dir under
        # gettempdir()]
        n += 1
        fixed46, legacy46 = os.path.join(d, "fixed46", "chemdraw.lock"), os.path.join(d, "legacy46.lock")
        globals()["LOCKDIR"], globals()["LEGACY_LOCKDIRS"] = fixed46, [legacy46]
        try:
            with _ChemDrawLock(timeout=60):
                both = os.path.isdir(fixed46) and os.path.isdir(legacy46)
            gone46 = not os.path.exists(fixed46) and not os.path.exists(legacy46)
        finally:
            globals()["LOCKDIR"], globals()["LEGACY_LOCKDIRS"] = real_lock, real_legacy
        under_tmp = os.path.realpath(real_lock).startswith(os.path.realpath(tempfile.gettempdir()))
        if not both or not gone46 or under_tmp or not real_legacy:
            fails.append(f"46b: fixed+legacy lock: both held {both}, released {gone46}, fixed lock under "
                         f"gettempdir {under_tmp}, legacy paths {len(real_legacy)}")
        # 46c (v46): CSS_NO_CHEMDRAW=1 makes chemdraw_available() say no without asking ChemDraw
        n += 1
        _old46 = os.environ.get("CSS_NO_CHEMDRAW")
        os.environ["CSS_NO_CHEMDRAW"] = "1"
        try:
            ok46, why46 = chemdraw_available()
        finally:
            if _old46 is None:
                os.environ.pop("CSS_NO_CHEMDRAW", None)
            else:
                os.environ["CSS_NO_CHEMDRAW"] = _old46
        if ok46 or "CSS_NO_CHEMDRAW" not in why46:
            fails.append(f"46c: CSS_NO_CHEMDRAW=1 did not disable ChemDraw ({ok46}, {why46!r})")
        # ---- v45b: page and drawing checks aligned with a parallel prototype (2026-12-12) -------------------
        # 63a: the extent is what is DRAWN -- not a condensed label's hidden expansion (here at x = 600..640), not
        # an arc ChemDraw keeps for older readers (SupersededBy an arrow in the file; its box holds the head
        # and the arc's centre, y = 60..120). [control] the same arc superseded by an object NOT in the file
        # is the only record of that drawing and counts.
        n += 1
        x47 = ('<CDXML CreationProgram="ChemDraw 22.0.0.22"><page><fragment id="10"><n id="11" p="100 100"/>'
               '<n id="12" p="114.4 100" NodeType="Nickname"><fragment id="20"><n id="21" p="600 400"/>'
               '<n id="22" p="614.4 400"/><b id="23" B="21" E="22"/><n id="24" p="620 410"><t p="620 410" '
               'BoundingBox="616 403 640 412"><s>X</s></t></n></fragment><t p="111 104" BoundingBox="111 96 125 105">'
               '<s>Ad</s></t></n><b id="13" B="11" E="12"/></fragment>'
               '<graphic id="30" SupersededBy="31" BoundingBox="140 60 120 120" GraphicType="Arc"/>'
               '<arrow id="31" BoundingBox="104 88 140 99" Head3D="140 99 0" Tail3D="104 92 0"/></page></CDXML>')
        p47, q47 = os.path.join(d, "ext47.cdxml"), os.path.join(d, "ext47-orphan.cdxml")
        open(p47, "w").write(x47)
        open(q47, "w").write(x47.replace('SupersededBy="31"', 'SupersededBy="99"'))
        e47, f47 = cdxml_extent(p47), cdxml_extent(q47)
        if (not e47 or any(abs(a - b) > 1e-6 for a, b in zip(e47, (100.0, 88.0, 140.0, 105.0)))
                or not f47 or abs(f47[1] - 60.0) > 1e-6 or abs(f47[3] - 120.0) > 1e-6 or f47[2] > 141):
            fails.append(f"63a: extent {e47} (want 100, 88, 140, 105: no hidden expansion, no superseded arc); "
                         f"with an orphaned arc {f47} (want its y 60..120 counted)")
        # 63b: two structures end to end, atoms 1.5 pt apart and boxes 1.5 pt apart, touch; 4 pt apart [control] not
        n += 1
        def ends(gap):
            pth = os.path.join(d, f"ends{gap}.cdxml")
            open(pth, "w").write('<CDXML><page><fragment><n id="1" p="100 100"/><n id="2" p="100 114.4"/><b B="1" E="2"/>'
                                 f'</fragment><fragment><n id="3" p="100 {114.4 + gap}"/><n id="4" p="100 {128.8 + gap}"/>'
                                 '<b B="3" E="4"/></fragment></page></CDXML>')
            return overlap_report(pth)
        if " 1 structure/structure" not in ends(1.5)[0] or ends(4.0)[1] != 0:
            fails.append(f"63b: structures end to end: {ends(1.5)} / 4 pt apart: {ends(4.0)}")
        # 63c: say whose file was measured and what was not. A generator's labels carry no box: counted as
        # NOT measured, and the file is not called one ChemDraw saved; ChemDraw's own file [control] is.
        n += 1
        g47 = os.path.join(d, "gen47.cdxml")
        body47 = ('<page><fragment><n id="1" p="100 100"/><n id="2" Element="8" p="114.4 100"><t p="114.4 100">'
                  '<s>OH</s></t></n><b B="1" E="2"/></fragment></page></CDXML>')
        open(g47, "w").write('<CDXML>' + body47)
        c47 = os.path.join(d, "cd47.cdxml")
        open(c47, "w").write('<CDXML CreationProgram="ChemDraw 22.0.0.22">' + body47.replace(
            '<t p="114.4 100">', '<t p="111 104" BoundingBox="111 96 125 105">'))
        og, oc, eg, ec_ = overlap_report(g47)[0], overlap_report(c47)[0], edge_report(g47)[0], edge_report(c47)[0]
        if ("ChemDraw did not write" not in og or "1 label(s) without a box NOT measured" not in og
                or "ChemDraw saved" in og or "ChemDraw did not write" not in eg
                or "the CDXML ChemDraw saved" not in oc or "NOT measured" in oc or "the CDXML ChemDraw saved" not in ec_):
            fails.append(f"63c: wording: {og} / {oc} / {eg[:60]} / {ec_[:60]}")
        # 63d: what ChemDraw made of labels. 'Ad' kept as its nickname (adamantyl) and a label parsed into
        # atoms with an invalid valence are traps; "can't interpret this label" is plain text, as an
        # abbreviation is meant to be, and is listed but not counted; a node inside a hidden expansion is not
        # read. [control] a page of ordinary labels has 0 traps.
        n += 1
        t47 = os.path.join(d, "traps47.cdxml")
        open(t47, "w").write(
            '<CDXML CreationProgram="ChemDraw 22.0.0.22"><page><fragment>'
            '<n id="1" p="100 100" NodeType="Nickname"><fragment><n id="9" p="0 0" Warning="An atom in this label has an '
            'invalid valence."/></fragment><t><s>Ad</s></t></n>'
            '<n id="2" p="120 100" NodeType="Unspecified" Warning="An atom in this label has an invalid valence.">'
            '<t><s>OPP</s></t></n>'
            '<n id="3" p="140 100" NodeType="Unspecified" Warning="ChemDraw can&apos;t interpret this label."><t><s>Ado</s></t></n>'
            '<n id="4" p="160 100" NodeType="Nickname"><t><s>Me</s></t></n>'
            # v46 (abbrev): 'Ad' holding 5'-deoxyadenosyl (N, O in its group) and SEnz holding S + R with ChemDraw's
            # "Formula cannot be computed" are noted, not counted
            '<n id="6" p="200 100" NodeType="Nickname"><fragment><n id="61" p="0 0" Element="8"/><n id="62" p="9 0" '
            'Element="7"/></fragment><t><s>Ad</s></t></n>'
            '<n id="7" p="220 100" NodeType="Nickname" Warning="Formula cannot be computed for queries."><fragment>'
            '<n id="71" p="0 0" Element="16"/></fragment><t><s>SEnz</s></t></n></fragment></page></CDXML>')
        k47 = os.path.join(d, "plain47.cdxml")
        open(k47, "w").write('<CDXML><page><fragment><n id="4" p="160 100" NodeType="Nickname"><t><s>Me</s></t></n>'
                             '<n id="5" p="180 100" Element="8"><t><s>OH</s></t></n></fragment></page></CDXML>')
        tr, tk = label_trap_report(t47), label_trap_report(k47)
        if (tr[1] != 2 or "ADAMANTYL" not in tr[0] or "'OPP'" not in tr[0] or "parsed the label into atoms" not in tr[0]
                or "kept as plain text" not in tr[0] or "'Ado'" not in tr[0] or "node 9" in tr[0]
                or "node 6) holds a group with N/O" not in tr[0] or "'SEnz' (node 7) holds an unspecified group R" not in tr[0]
                or tk[1] != 0 or " 0 label trap(s)" not in tk[0]):
            fails.append(f"63d: label traps {tr} / plain page {tk}")
        # 63e: a double bond drawn crossed is counted, by Display="Wavy" or DoublePosition="Crossed"; a plain
        # double bond and one inside a hidden expansion are not. [control] a page without one says 0.
        n += 1
        x47e = os.path.join(d, "crossed47.cdxml")
        open(x47e, "w").write(
            '<CDXML><page><fragment><n id="1" p="0 0"/><n id="2" p="14.4 0"/><n id="3" p="21.6 12.5"/>'
            '<n id="4" p="36 12.5"/><n id="5" p="43.2 0" NodeType="Nickname"><fragment><n id="7" p="0 0"/><n id="8" p="9 9"/>'
            '<b B="7" E="8" Order="2" Display="Wavy"/></fragment><t><s>Ph</s></t></n>'
            '<b B="1" E="2" Order="2" Display="Wavy"/><b B="2" E="3"/><b B="3" E="4" Order="2" DoublePosition="Crossed"/>'
            '<b B="4" E="5" Order="2"/></fragment></page></CDXML>')
        cr, cn = crossed_bond_report(x47e), crossed_bond_report(g47)
        if cr[1] != 2 or "nodes 1=2, 3=4" not in cr[0] or "7=8" in cr[0] or cn[1] != 0 or " 0 double bond(s)" not in cn[0]:
            fails.append(f"63e: crossed double bonds {cr} / none {cn}")
        # 63g: two labels on one line whose (ink-tight) boxes overlap by 1.0 pt are drawn into each other; 0.3 pt
        # [control] is not counted (round letters meeting corner to corner do not touch there)
        n += 1
        def side(ov):
            pth = os.path.join(d, f"side{ov}.cdxml")
            open(pth, "w").write(f'<CDXML><page><t p="60 100" BoundingBox="60 92.8 72.6 100"><s>OH</s></t>'
                                 f'<t p="{72.6 - ov} 100" BoundingBox="{72.6 - ov} 92.8 {85.2 - ov} 100"><s>HO</s></t></page></CDXML>')
            return overlap_report(pth)
        if " 1 text/text" not in side(1.0)[0] or side(0.3)[1] != 0:
            fails.append(f"63g: labels 1.0 pt into each other: {side(1.0)}; 0.3 pt: {side(0.3)}")
        # 63h: a text ChemDraw broke over two lines inside a hidden expansion is not a broken label; the visible
        # one beside it [control] is
        n += 1
        w47 = ('<CDXML><page><fragment><n id="1" p="40 40" NodeType="Fragment"><fragment><n id="2" p="-5 -5">'
               '<t p="-5 -5" LineStarts="1 2"><s>OH</s></t></n></fragment><t p="40 40"><s>SCoA</s></t></n>'
               '<n id="3" p="60 40"><t p="60 40" LineStarts="2 4"><s>COOH</s></t></n></fragment></page></CDXML>')
        if wrapped_labels(w47) != 1:
            fails.append(f"63h: multi-line texts counted {wrapped_labels(w47)}, want 1 (the hidden one is not drawn)")
        # 63f: layout defects are measured on what is drawn. A nickname whose hidden expansion is a cage drawn
        # across the chain (as RDKit expands it) is one labelled atom: 0 crossings, one bond length.
        if _identity_key("CCO") is not None:
            n += 1
            l47 = os.path.join(d, "nick47.cdxml")
            open(l47, "w").write(
                '<CDXML><page><fragment><n id="1" p="61.98 80.55"/><n id="2" p="74.45 87.75"/>'
                '<n id="3" p="88.82 87.75" NodeType="Nickname"><fragment><n id="31" p="88.82 87.75"/>'
                '<n id="32" p="103.17 87.75"/><n id="33" p="96.0 75.77"/><n id="34" p="96.0 100.0"/>'
                '<n id="35" p="74.45 87.75" NodeType="ExternalConnectionPoint"/>'
                '<b B="31" E="32"/><b B="31" E="33"/><b B="32" E="34"/><b B="33" E="34"/><b B="31" E="34"/>'
                '<b B="32" E="33"/><b B="35" E="31"/></fragment><t p="85.5 91.3" BoundingBox="85.5 84.2 96 91.4">'
                '<s>Ad</s></t></n><b B="1" E="2"/><b B="2" E="3"/></fragment></page></CDXML>')
            ld47 = layout_defects(l47)
            if not ld47 or ld47["crossing"] or ld47["overlap"] or ld47["spread"] > 0.05:
                fails.append(f"63f: a nickname's hidden expansion counted as drawn: {ld47}")
        # 40 (v43): the format follows the file name when --format is not given
        g = globals()
        real_render, real_argv, calls40 = g["render"], sys.argv, []
        g["render"] = lambda **k: calls40.append(k)
        try:
            for outn, extra in (("f.pdf", []), ("f.svg", []), ("f.png", []), ("f.xyz", []), ("f.png", ["--format", "PDF"])):
                sys.argv = ["x", "--smiles", "C", "--out", os.path.join(d, outn)] + extra
                try:
                    main()
                except BaseException:
                    pass
        finally:
            g["render"], sys.argv = real_render, real_argv
        n += 1
        if [c.get("fmt") for c in calls40] != ["PDF", "SVG", "PNG", "PNG", "PDF"] \
                or not all(c.get("auto_page") is True for c in calls40):
            fails.append(f"40: format from the file name / auto_page default: "
                         f"{[(c.get('fmt'), c.get('auto_page')) for c in calls40]}")
        # 22: the PDF's ink against the PNG's. The PNG carries a WRONG dpi in its metadata, as
        # ChemDraw's does; the comparison must use the nominal one.
        n += 1
        if (_png_true_dpi(301.09), _png_true_dpi(304.01), _png_true_dpi(600.9), _png_true_dpi(72)) != (300, 300, 600, 72):
            fails.append("22a: nominal resolution read as "
                         f"{[_png_true_dpi(v) for v in (301.09, 304.01, 600.9, 72)]}, want [300, 300, 600, 72]")
        try:
            import io
            import pymupdf
            from PIL import Image

            def ink_pdf(name, cover=None):
                doc = pymupdf.open()
                pg = doc.new_page(width=595, height=842)
                pg.draw_rect(pymupdf.Rect(100, 100, 300, 104), color=None, fill=(0, 0, 0))     # a bond
                pg.draw_rect(pymupdf.Rect(100, 100, 104, 180), color=None, fill=(0, 0, 0))
                pg.draw_rect(pymupdf.Rect(180, 130, 220, 150), color=None, fill=(0, 0, 0))     # an inner label
                pg.insert_text((240, 170), "OH", fontsize=10)
                if cover:
                    pg.draw_rect(pymupdf.Rect(*cover), color=None, fill=(1, 1, 1))
                f = os.path.join(d, name)
                doc.save(f)
                return f

            def ink_png(pdf, name, cut_left=0):
                pix = pymupdf.open(pdf)[0].get_pixmap(dpi=300)
                im = Image.open(io.BytesIO(pix.tobytes("png"))).convert("RGB")
                k = 300 / 72
                im = im.crop((int(98 * k) + cut_left, int(98 * k), int(302 * k), int(182 * k)))
                f = os.path.join(d, name)
                im.save(f, dpi=(301.09, 302.87))
                return f
            good = ink_pdf("ink.pdf")
            gpng = ink_png(good, "ink.png")
            n += 1
            if pdf_ink_problems(good, gpng):
                fails.append(f"22b: a PDF and the PNG of the same drawing were refused: {pdf_ink_problems(good, gpng)}")
            n += 1             # mutation: the PDF lost its top 4 pt (what the clip rectangle does)
            got = pdf_ink_problems(ink_pdf("cut.pdf", cover=(90, 90, 310, 104.5)), gpng)
            if not got or "the PDF is missing" not in got[0]:
                fails.append(f"22c: a PDF with its top edge cut away passed: {got}")
            n += 1             # mutation: the PNG lost its left edge (seen 15 pt from the origin)
            got = pdf_ink_problems(good, ink_png(good, "cutpng.png", cut_left=40))
            if not got or "the PNG is missing" not in got[0]:
                fails.append(f"22d: a PNG narrower than the PDF passed: {got}")
            n += 1             # mutation: a part lost INSIDE the drawing leaves the ink box alone
            got = pdf_ink_problems(ink_pdf("hole.pdf", cover=(175, 125, 225, 155)), gpng)
            if not got or "inside the drawing" not in got[0]:
                fails.append(f"22e: a PDF missing an inner part passed: {got}")
        except ImportError as ex:
            print(f"  [SKIP] PDF ink cases 22b-e not run ({ex})")
        # 24: the corner warning is for a non-poster document near its origin, and for nothing else
        # (three delivered poster-space figures start 4.9..24 pt from the origin and are whole).
        n += 1
        w = {}
        # v45b: the poster page is the lower-case value; the capital-P spelling (ignored by ChemDraw) gets the
        # wording of an ordinary document [control]
        for key, page, x in (("page15", "<page>", 15), ("poster5", '<page DrawingSpace="poster" Width="600">', 5),
                             ("cap5", '<page DrawingSpace="Poster" Width="600">', 5), ("page29", "<page>", 28.8)):
            f24 = os.path.join(d, key + ".cdxml")
            open(f24, "w").write(f'<CDXML>{page}<n p="{x} 40"/><n p="90 {x + 30}"/></page></CDXML>')
            w[key] = corner_warning(f24)
        if (not (w["page15"] and "15.0 pt" in w["page15"] and "clip rectangle" in w["page15"])
                or not (w["poster5"] and "drawn at the edge" in w["poster5"] and "5.0 pt" in w["poster5"])
                or not (w["cap5"] and "clip rectangle" in w["cap5"] and "5.0 pt" in w["cap5"])
                or w["page29"]):
            fails.append(f"24: edge warning given for {[k for k, v in w.items() if v]}, want page15 and cap5 (clip "
                         "wording) and poster5 (edge wording, v42), not page29")
        # 23: --no-place reaches render() on every call path; without it placement is on.
        g = globals()
        saved = {k: g[k] for k in ("render", "svg_to_emf", "pdf_to_emf")}
        real_argv, got23 = sys.argv, []
        g["render"] = lambda **k: got23.append(k.get("place"))
        g["svg_to_emf"] = g["pdf_to_emf"] = lambda *a, **k: None
        try:
            for extra in ([], ["--format", "EMF"], ["--format", "EMF", "--emf-via", "svg"]):
                for flag in ([], ["--no-place"]):
                    sys.argv = ["x", "--smiles", "C", "--out", os.path.join(d, "pl.png")] + extra + flag
                    main()
        finally:
            g.update(saved)
            sys.argv = real_argv
        n += 1
        if got23 != [True, False, True, False, True, False]:
            fails.append(f"23: place reached render() as {got23}, want [True, False] on each of three paths")

        # ---- v41 --------------------------------------------------------------------------------
        # 25: the readback script selects only AFTER the last save and only in OUR front document
        n += 1
        scr = _applescript(os.path.join(d, DOC_PREFIX + "x.cdxml"), [(os.path.join(d, "o.pdf"), "PDF"),
                                                                    (os.path.join(d, "o.png"), "PNG")])
        i_sel, i_save, i_close = scr.find('do command "selectAll"'), scr.rfind("save d in outF"), scr.find("close d saving no")
        if not (0 <= i_save < i_sel < i_close) or scr.count("(name of document 1) is theName") != 2:
            fails.append("25: Select All is not after the last save / before the close, or is not guarded by "
                         "the front-document check on both sides")
        off25 = _applescript(os.path.join(d, DOC_PREFIX + "x.cdxml"), [(os.path.join(d, "o.png"), "PNG")],
                             readback=False)
        if "Select All" in off25 or "selectAll" in off25:
            fails.append("25: --readback off still selects in ChemDraw")
        # 26: the comparison. L-alanine C[C@H](N)C(=O)O, QNAYBMKLOCPYGJ-REOHCLBHSA-N (computed).
        #     The strings on the left are in the form ChemDraw 22 wrote them (measured 2026-12-08).
        if _identity_key("C[C@H](N)C(=O)O") is None:
            print("  [SKIP] no RDKit in this interpreter; readback comparison not exercised (cases 26-27)")
        else:
            exp = expected_identities(smiles="C[C@H](N)C(=O)O")
            cases = [  # (ChemDraw's field, want level, a word the message must hold)
                ("SMILES:1:C[C@@H](C(O)=O)N", "ok", "is the pinned identity"),
                ("SMILES:1:C[C@H](C(O)=O)N", "refuse", "DIFFERENT STEREOISOMER"),      # mutation: D-Ala
                ("SMILES:3:C[C@H](C(O)=O)N", "warn", "DIFFERENT STEREOISOMER"),        # ...on a partial reading
                ("SMILES:1:CCO", "refuse", "not in what ChemDraw reads"),               # mutation: another molecule
                ("SMILES:5:CCO>>CC=O", "note", "returned 2 of its 5"),                  # partial: missing means nothing
                ("SMILES:1:C[C@@H](C(O)=O)[NH3+]", "warn", "PROTONATION"),              # mutation: one more H+
                ("SMILES:1:[Ado]CC", "warn", "could not be compared"),
                ("SMILES:1:", "note", "NOT comparable"),
                ("SKIP:front", "note", "another ChemDraw document was in front"),
                ("ERR:-1728", "note", "error -1728"),
                ("", "note", "no answer"),
            ]
            for field, want, word in cases:
                n += 1
                lvl, msg = readback_verdict(field, exp, "t")
                if lvl != want or word not in msg:
                    fails.append(f"26: {field!r} -> {lvl} ({msg[:90]}...), want {want} with {word!r}")
            # 27: exact matches are taken first, so a page that draws BOTH epimers and pins both is not
            #     "another stereoisomer"; and a pinned racemate is compared by the enantiomer as written
            n += 1
            both = expected_identities(smiles="C[C@H](N)C(=O)O.C[C@@H](N)C(=O)O")
            r27 = readback_compare("C[C@H](C(O)=O)N.C[C@@H](C(O)=O)N", both)
            if (r27["same"], r27["stereo"], r27["missing"]) != (2, [], []):
                fails.append(f"27: two epimers, both pinned, read as {r27}")
            if readback_components("A.B>C>D.E") != ["A", "B", "C", "D", "E"]:
                fails.append(f"27: reaction SMILES split as {readback_components('A.B>C>D.E')}")
        # 64 (e727): the readback selects with ChemDraw's scriptable command "selectAll"; the Edit menu
        #     item -- error 727 on every document, ethanol included, in a ChemDraw session that had got
        #     into that state (2026-12-08 afternoon, 2026-12-12 until a restart) -- only in that
        #     command's error branch. [control: the v41 script, menu only, must fail the same check]
        def _route_ok(s):
            i_cmd, i_menu = s.find('do command "selectAll"'), s.find('do menu item "Select All"')
            i_err = s.find("on error", i_cmd) if i_cmd >= 0 else -1
            return i_cmd >= 0 and (i_menu < 0 or 0 <= i_cmd < i_err < i_menu)
        n += 1
        scr47 = _applescript(os.path.join(d, DOC_PREFIX + "x.cdxml"), [(os.path.join(d, "o.png"), "PNG")])
        if not _route_ok(scr47):
            fails.append("64: the readback does not select with `do command \"selectAll\"` first (the Edit menu "
                         "answers error 727 when asked)")
        n += 1
        if _route_ok(scr47.replace('do command "selectAll"', 'do menu item "Select All" of menu "Edit"')):
            fails.append("64b: a menu-only readback passes the route check; the check proves nothing")
        n += 1
        lv47, m47 = readback_verdict("ERR:-1708 (command selectAll); 727 (Edit menu)", None, "t")
        if lv47 != "note" or "-1708" not in m47 or "727" not in m47 or "NOT done" not in m47:
            fails.append(f"64: both routes failing is not reported with both numbers: {lv47} {m47[:100]}")
        # 65 (e727; v47: 65b, 65c), LIVE when ChemDraw is here, 2 round-trips: the production script must bring
        #     back ChemDraw's own SMILES -- L-alanine agrees with L-Ala and REFUSES D-Ala (through v45 this
        #     answered ERR:727), and a page of two reaction rows has two witnesses for all four compounds.
        n = _selftest_live_readback(d, n, fails, ok)
        # 73-74 (v47), no ChemDraw: 727 in words, the per-structure reading, and the witness count that every
        #     identity check must print -- render() end to end on a stubbed ChemDraw, with its mutation control
        n = _selftest_witnesses(d, n, fails)
        # 28: osascript's error, in plain words
        n += 1
        e1 = explain_osascript_error("execution error: Not authorized to send Apple events to ChemDraw. (-1743)")
        e2 = explain_osascript_error("execution error: ChemDraw got an error: AppleEvent timed out. (-1712)")
        if "Automation" not in e1 or "timed out" not in e2 or explain_osascript_error("syntax error (-2741)") != "":
            fails.append(f"28: error explanations wrong: {e1[:40]!r} / {e2[:40]!r}")
        # 29: a raster that is not a picture; ChemDraw's transparent PNG; --flatten
        try:
            from PIL import Image, ImageDraw
        except ImportError:
            Image = None
            print("  [SKIP] no PIL; raster checks not exercised (case 29)")
        if Image:
            n += 1
            f_blank, f_junk, f_ok = (os.path.join(d, x) for x in ("blank.png", "junk.png", "ok.png"))
            Image.new("RGBA", (60, 40), (0, 0, 0, 0)).save(f_blank)           # all transparent = blank on white
            open(f_junk, "wb").write(b"\x89PNG\r\n\x1a\n" + b"not a png at all")
            im = Image.new("RGBA", (60, 40), (0, 0, 0, 0))                    # as ChemDraw writes it
            ImageDraw.Draw(im).line((5, 5, 50, 30), fill=(0, 0, 0, 255), width=2)
            im.save(f_ok, dpi=(302.7, 302.4))
            got29 = (bool(raster_problems(f_blank)), bool(raster_problems(f_junk)), raster_problems(f_ok),
                     png_is_transparent(f_ok))
            if got29 != (True, True, [], True):
                fails.append(f"29: blank/junk/ok/transparent = {got29}, want (True, True, [], True)")
            dpi29 = flatten_png(f_ok)
            with Image.open(f_ok) as fl:
                if (fl.mode != "RGB" or fl.getpixel((0, 0)) != (255, 255, 255) or fl.getpixel((27, 17))[0] > 80
                        or dpi29 != (300, 300) or png_is_transparent(f_ok) or raster_problems(f_ok)):
                    fails.append(f"29: --flatten gave mode {fl.mode}, corner {fl.getpixel((0, 0))}, "
                                 f"ink {fl.getpixel((27, 17))}, dpi {dpi29}")
        # 30: CJK text records in an EMF are counted (the warning's trigger), Latin ones are not
        n += 1
        import svg2emf
        counts30 = []
        for label in ("substrate", "基質 アラニン"):
            e = svg2emf.Emf(100, 40)
            e.text(label, 10, 20, 10, "Arial", False, False, 0)
            f30 = os.path.join(d, "t30.emf")
            open(f30, "wb").write(e.tobytes())
            counts30.append(emf_cjk_records(f30))
        if counts30 != [0, 1]:
            fails.append(f"30: CJK text records counted as {counts30}, want [0, 1]")
        # 31: the new options reach render() on every call path
        g = globals()
        saved = {k: g[k] for k in ("render", "svg_to_emf", "pdf_to_emf")}
        real_argv, got31 = sys.argv, []
        g["render"] = lambda **k: got31.append((k.get("readback"), k.get("identity")))
        g["svg_to_emf"] = g["pdf_to_emf"] = lambda *a, **k: None
        try:
            for extra in ([], ["--format", "EMF"], ["--format", "EMF", "--emf-via", "svg"]):
                sys.argv = (["x", "--cdxml-in", "c.cdxml", "--out", os.path.join(d, "rb.png"),
                             "--readback", "warn", "--identity", "i.json"] + extra)
                main()
        finally:
            g.update(saved)
            sys.argv = real_argv
        n += 1
        if got31 != [("warn", "i.json")] * 3:
            fails.append(f"31: --readback/--identity reached render() as {got31}")
        n, fails = _selftest_axial(d, n, fails)
        # 71a (v46): the expansion inside an abbreviation (a <fragment> held by an <n>, laid out like any structure
        # and reaching far past its label) is not drawn, and is not measured as drawing: not for the margins,
        # not for the page. Control: the same atoms as a structure of their own ARE measured.
        inner32 = ('<fragment id="10"><n id="11" p="72.47 67.2" Element="8"/><n id="12" p="420 500" Element="8" '
                   'NumHydrogens="1"><t p="417 503"><s font="3" size="10">OH</s></t></n>'
                   '<n id="13" p="60 60" NodeType="ExternalConnectionPoint"/>'
                   '<b id="14" B="11" E="12"/><b id="15" B="13" E="11"/></fragment>')
        doc32 = ('<?xml version="1.0"?><CDXML><page><fragment id="1"><n id="2" p="60 60"/>'
                 '<n id="3" p="72.47 67.2" NodeType="Nickname">' + inner32 +
                 '<t p="69 71" BoundingBox="69 63 90 71"><s font="3" size="10">OPP</s></t></n>'
                 '<b id="4" B="2" E="3"/></fragment>{extra}</page></CDXML>')
        p32, p32c = os.path.join(d, "nick32.cdxml"), os.path.join(d, "nick32c.cdxml")
        open(p32, "w").write(doc32.format(extra=""))
        open(p32c, "w").write(doc32.format(extra=inner32.replace('id="1', 'id="5')))
        e32, e32c = cdxml_extent(p32), cdxml_extent(p32c)
        n += 1
        if not e32 or e32[2] > 100 or e32[3] > 100:
            fails.append(f"71a: a drawing whose label holds an expansion measured as {e32}: the hidden atoms (x 420) were counted")
        n += 1
        if not e32c or e32c[2] < 420:
            fails.append(f"71a control: the same atoms drawn as a structure of their own measured as {e32c}")
        # 71b (v46): the PDF gate counts the labels ChemDraw DRAWS. The labels inside an expansion ("OH" above, the
        # 52 of two "SCoA" labels measured 2026-12-12) are not on the page and must not be missed. Control: a
        # drawn label that IS missing from the page is still caught.
        try:
            import pymupdf
            pdf33 = os.path.join(d, "p33.pdf")
            doc = pymupdf.open()
            pg = doc.new_page(width=200, height=200)
            pg.insert_text((60, 70), "OPP", fontsize=10)
            doc.save(pdf33)
            doc.close()
            got33 = pdf_page_problems(pdf33, p32)
            open(p32c, "w").write(doc32.format(extra="").replace(">OPP<", ">OPPX<"))
            got33c = pdf_page_problems(pdf33, p32c)
            n += 1
            if got33:
                fails.append(f"71b: a PDF showing every drawn label was refused: {got33}")
            n += 1
            if not any("not on" in x for x in got33c):
                fails.append(f"71b control: a drawn label missing from the PDF was not caught: {got33c}")
            # 71c (v46): a right-justified abbreviation is drawn with its groups reversed as ChemDraw reads them --
            # "SCoA" as "CoAS" (measured 2026-12-12) -- and is on the page. Control: the same text as an
            # ordinary atom label gets only the old rule, so "CoAS" does not stand in for it.
            pdf34 = os.path.join(d, "p34.pdf")
            doc = pymupdf.open()
            pg = doc.new_page(width=200, height=200)
            pg.insert_text((40, 70), "CoAS", fontsize=10)
            doc.save(pdf34)
            doc.close()
            nick34 = doc32.format(extra="").replace(">OPP<", ">SCoA<")
            open(p32c, "w").write(nick34)
            got34 = pdf_page_problems(pdf34, p32c)
            open(p32c, "w").write(nick34.replace(' NodeType="Nickname">' + inner32, ">"))
            got34c = pdf_page_problems(pdf34, p32c)
            n += 1
            if got34:
                fails.append(f"71c: a right-justified 'SCoA' drawn 'CoAS' was refused: {got34}")
            n += 1
            if not any("not on" in x for x in got34c):
                fails.append(f"71c control: an ordinary label 'SCoA' was taken as found in 'CoAS': {got34c}")
        except ImportError:
            print("  [SKIP] 71b: pymupdf not installed")
    finally:
        shutil.rmtree(d, ignore_errors=True)
    for f in fails:
        print("  [FAIL]", f)
    if fails:
        print(f"SELFTEST FAILED — {len(fails)} of {n}")
        return 1
    print(f"SELFTEST OK — {n}/{n} (incl. 93 mutation controls)"
          + ("" if ok else "; ChemDraw itself not exercised (not available)"))
    return 0


def _selftest_axial(d, n, fails):
    """Case 72: axial chirality, which the InChIKey does not hold. Public compounds only (BINOL, gossypol,
    colchicine, fucoxanthin, biphenyl, 4,4'-bipyridine, penta-2,3-dienoic acid). No ChemDraw."""
    import json
    try:
        from rdkit import Chem as C47, rdBase as B47
        from rdkit.Chem import rdDepictor as D47, inchi as I47, AllChem as A47
        if _identity_key("CCO") is None:
            raise ImportError("no validator")
    except Exception as ex:
        print(f"  [SKIP] axial chirality not exercised (cases 72a-72s): {ex}")
        return n, fails

    def cdx(smi, wedges=(), mirror=False, tag="x"):
        """A CDXML of `smi` laid out by RDKit; wedges = [(narrow-end atom, other atom, Display)]."""
        m = C47.MolFromSmiles(smi)
        D47.Compute2DCoords(m)
        mk = C47.Mol(m)
        C47.Kekulize(mk, clearAromaticFlags=True)
        c, k, xml = m.GetConformer(), 14.4 / 1.5, ['<CDXML><page><fragment>']
        for a in mk.GetAtoms():
            p = c.GetAtomPosition(a.GetIdx())
            el = ("" if a.GetAtomicNum() == 6 else
                  f' Element="{a.GetAtomicNum()}" NumHydrogens="{a.GetTotalNumHs()}"')
            xml.append(f'<n id="{a.GetIdx() + 1}" p="{(-p.x if mirror else p.x) * k + 200:.2f} '
                       f'{-p.y * k + 200:.2f}"{el}/>')
        wd = {frozenset((b, e)): (b, e, s) for b, e, s in wedges}
        for b in mk.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            w = wd.get(frozenset((i, j)))
            if w:
                i, j = w[0], w[1]
            o = int(b.GetBondTypeAsDouble())
            xml.append(f'<b B="{i + 1}" E="{j + 1}"' + (f' Order="{o}"' if o > 1 else "")
                       + (f' Display="{w[2]}"' if w else "") + '/>')
        pth = os.path.join(d, f"ax47-{tag}.cdxml")
        open(pth, "w").write("".join(xml) + '</fragment></page></CDXML>')
        return pth

    def axes_read(path):
        rd = offline_read(path)
        return rd, [ax.get("config") for e in rd["axes"] if e for ax in e["axes"]]

    def ident(name, smi, **extra):
        pth = os.path.join(d, f"ax47-{abs(hash((name, smi, str(extra)))) % 10 ** 8}.identity.json")
        json.dump({"compounds": [dict(name=name, canonical_smiles=smi, **extra)]}, open(pth, "w"))
        return expected_identities(identity_json=pth)

    binol = "Oc1ccc2ccccc2c1-c1c(O)ccc2ccccc12"
    gossypol = "CC1=CC2=C(C(=C(C(=C2C(C)C)O)O)C=O)C(=C1C3=C(C4=C(C=C3C)C(=C(C(=C4C=O)O)O)C(C)C)O)O"
    colchicine = "CC(=O)N[C@H]1CCC2=CC(=C(C(=C2C3=CC=C(C(=O)C=C13)OC)OC)OC)OC"
    fucoxanthin = ("C/C(=C\\C=C\\C=C(/C)\\C=C\\C=C(/C)\\C(=O)C[C@]12[C@](O1)(C[C@H](CC2(C)C)O)C)/C=C/C=C(\\C)/"
                   "C=C=C3[C@](C[C@H](CC3(C)C)OC(=O)C)(C)O")
    # 72a: the axis is found where it is, and nowhere else (biphenyl, 4,4'-bipyridine, a 2,2'-disubstituted
    #      biphenyl, 1,1'-binaphthyl, a biaryl whose one ring is symmetric, ellagic acid's lactone-locked biaryl,
    #      an allene with two like substituents at one end)
    n += 1
    want = {binol: ["biaryl"], gossypol: ["biaryl"], colchicine: ["biaryl"], fucoxanthin: ["allene"],
            "CC=C=CC(=O)O": ["allene"], "c1ccc(cc1)-c1ccccc1": [], "c1cc(ccn1)-c1ccncc1": [],
            "Cc1ccccc1-c1ccccc1C": [], "c1ccc2c(c1)cccc2-c1cccc2ccccc12": [], "Cc1cccc(C)c1-c1ccccc1C": [],
            "C1=C2C3=C(C(=C1O)O)OC(=O)C4=CC(=C(C(=C43)OC2=O)O)O": [], "CC(C)=C=CC": []}
    got = {s: [ax["kind"] for ax in stereo_axes(C47.MolFromSmiles(s))] for s in want}
    if got != want:
        fails.append(f"72a: axes found {[(s[:20], g) for s, g in got.items() if g != want[s]]}")
    # 72b: the parity rule and the SMILES neighbour order. _CW_VOLUME_SIGN measured again on an embedding;
    #      the OpenSMILES order of the tokenizer reproduces RDKit's CIP label on every centre of three strings
    #      with ring closures and bracket H (SAM, bilobalide, colchicine)
    n += 1
    m3 = C47.AddHs(C47.MolFromSmiles("N[C@@H](C)C(=O)O"))
    A47.EmbedMolecule(m3, randomSeed=7)
    cf = m3.GetConformer()
    h3 = [a.GetIdx() for a in m3.GetAtomWithIdx(1).GetNeighbors() if a.GetAtomicNum() == 1][0]
    vol3 = _signed_volume(*(tuple(cf.GetAtomPosition(i)) for i in (0, h3, 2, 3)))
    if math.copysign(1.0, vol3) != _CW_VOLUME_SIGN:
        fails.append(f"72b: an @@ centre has signed volume {vol3:.2f}; _CW_VOLUME_SIGN says {_CW_VOLUME_SIGN}")
    ideal = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    bad47b, tot47b = [], 0
    for smi in ("C[S+](CC[C@@H](C(=O)[O-])N)C[C@@H]1[C@H]([C@H]([C@@H](O1)N2C=NC3=C(N=CN=C32)N)O)O",
                "CC(C)(C)[C@@]1(C[C@H]2[C@@]3([C@]14[C@H](C(=O)O[C@H]4OC3=O)O)CC(=O)O2)O", colchicine):
        mol = C47.MolFromSmiles(smi)
        C47.AssignStereochemistry(mol, cleanIt=True, force=True)
        slots, apos = smiles_neighbour_slots(smi)
        toks = [t.group(0) for t in _SMI_TOKEN.finditer(smi) if t.group(1) or t.group(2)]
        for a in mol.GetAtoms():
            if not a.HasProp("_CIPCode"):
                continue
            tot47b += 1
            order = [j for _, j in slots[a.GetIdx()]]
            if a.GetTotalNumHs():
                order.insert(1 if slots[a.GetIdx()][0][0] < apos[a.GetIdx()] else 0, -1)
            pos = dict(zip(order, ideal))
            want_cw = "@@" in toks[a.GetIdx()]
            if (_signed_volume(*ideal) * _CW_VOLUME_SIGN > 0) != want_cw:
                pos[order[2]], pos[order[3]] = pos[order[3]], pos[order[2]]
            rk = {j: (-1 if j < 0 else int(mol.GetAtomWithIdx(j).GetProp("_CIPRank"))) for j in order}
            pr = sorted(order, key=lambda j: -rk[j])
            mine = "S" if _signed_volume(pos[pr[3]], pos[pr[0]], pos[pr[1]], pos[pr[2]]) * _CW_VOLUME_SIGN > 0 else "R"
            if mine != a.GetProp("_CIPCode"):
                bad47b.append((smi[:15], a.GetIdx()))
    if bad47b or tot47b < 10:
        fails.append(f"72b: OpenSMILES order disagrees with RDKit on {bad47b} of {tot47b} centres")
    # 72c: a drawn BINOL: wedge and hashed wedge on the same bond read as the two atropisomers, the mirror image
    #      of the wedge drawing as the hash drawing; RDKit's CIP label agrees with the helicity computed here
    #      independently (torsion of the higher-ranked ortho atoms, z from the wedge)  [mutation: the hash]
    n += 1
    b_w, b_h = cdx(binol, [(10, 9, "WedgeBegin")], tag="bw"), cdx(binol, [(10, 9, "WedgedHashBegin")], tag="bh")
    b_wm, b_0 = cdx(binol, [(10, 9, "WedgeBegin")], mirror=True, tag="bwm"), cdx(binol, tag="b0")
    (rw, cw), (rh, ch), (_, cwm), (r0, c0) = (axes_read(p) for p in (b_w, b_h, b_wm, b_0))
    def helicity(rd):
        e = rd["axes"][0]
        mol, ax = e["mol"], e["axes"][0]
        cf2, cip = mol.GetConformer(), _cip_ranks(mol)
        xy = lambda i: (cf2.GetAtomPosition(i).x, cf2.GetAtomPosition(i).y)
        pos = {}
        for a, subs in zip(ax["atoms"], ax["subs"]):
            z = {s: _wedge_at(mol, mol.GetBondBetweenAtoms(a, s), a) for s in subs}
            for s in subs:
                z[s] = z[s] or -sum(z[o] for o in subs if o != s)
                pos[s] = xy(s) + (0.8 * z[s] * math.dist(xy(a), xy(s)),)
        h = [max(subs, key=lambda s: cip[s]) for subs in ax["subs"]]
        t = _torsion(pos[h[0]], xy(ax["atoms"][0]) + (0.0,), xy(ax["atoms"][1]) + (0.0,), pos[h[1]])
        return "P" if t > 0 else "M"
    if not (cw in (["P"], ["M"]) and ch in (["P"], ["M"]) and cw != ch and cwm == ch and c0 == [None]):
        fails.append(f"72c: BINOL wedge {cw}, hash {ch}, mirrored wedge {cwm}, no wedge {c0}")
    elif helicity(rw) != cw[0] or helicity(rh) != ch[0]:
        fails.append(f"72c: RDKit's CIP label {cw}/{ch} and the independent helicity "
                     f"{helicity(rw)}/{helicity(rh)} disagree")
    lab_w = cw[0] if cw else "P"
    lab_h = "M" if lab_w == "P" else "P"
    # 72d: the gate with an "axial" declaration in the identity file. As pinned -> ok; the other atropisomer
    #      -> refuse [mutation; through v45 this was "ok": both drawings have ONE InChIKey]; no wedge -> refuse;
    #      the IUPAC name of the same configuration (aR = M, aS = P) -> ok; a declaration that is no
    #      configuration -> a warning that says so [mutation]
    exp_w = ident("BINOL", binol, axial=lab_w)
    for tag, rd, exp, want_lv, word in (
            ("as pinned", rw, exp_w, "ok", "axial configuration compared"),
            ("other atropisomer", rh, exp_w, "refuse", "AXIAL CONFIGURATION: the drawing shows the OTHER"),
            ("no wedge", r0, exp_w, "refuse", "AXIAL CONFIGURATION NOT DRAWN"),
            ("Ra/Sa", rw, ident("BINOL", binol, axial={"P": "(Sa)", "M": "(Ra)"}[lab_w]), "ok", "axial configuration compared"),
            ("bad declaration", rw, ident("BINOL", binol, axial="X"), "warn", "is not P, M, Ra or Sa")):
        n += 1
        lv, msg, _ = offline_verdict(rd, exp, "t")
        if lv != want_lv or word not in msg:
            fails.append(f"72d ({tag}): {lv} -- {msg[:220]}")
    # 72e: a CXSMILES that carries the atropisomer (written by RDKit from the wedge drawing, no coordinates) pins
    #      it: the wedge drawing passes, the hash drawing is "stereo" for compare_keys (so Clean Up's undo and the
    #      layout judge see it too) and is refused  [mutation]
    n += 1
    cx = C47.MolToCXSmiles(C47.RemoveHs(rw["axes"][0]["mol"]), C47.SmilesWriteParams(),
                           C47.CXSmilesFields.CX_ALL_BUT_COORDS)
    exp_cx = expected_identities(smiles=cx)
    st_w = compare_keys(rw["keys"], exp_cx, axes=rw["axes"])["status"]
    st_h = compare_keys(rh["keys"], exp_cx, axes=rh["axes"])["status"]
    st_plain = compare_keys(rh["keys"], exp_cx)["status"]            # no axes: ChemDraw's reading, unchanged
    lv_h = offline_verdict(rh, exp_cx, "t")[0]
    if "w" not in cx.split("|")[-2] or (st_w, st_h, st_plain, lv_h) != ("same", "stereo", "same", "refuse"):
        fails.append(f"72e: CXSMILES {cx!r}: wedge {st_w}, hash {st_h}, without axes {st_plain}, verdict {lv_h}")
    # 72f: nothing pins the axis -> a WARNING that it is not checked, for a drawing with a wedge and for one
    #      without (gossypol)  [mutation: through v45 both were "ok" in silence]
    for tag, rd, exp in (("BINOL with wedge, plain SMILES", rw, expected_identities(smiles=binol)),
                         ("gossypol without wedge", axes_read(cdx(gossypol, tag="gos"))[0],
                          expected_identities(smiles=gossypol))):
        n += 1
        lv, msg, cmp_ = offline_verdict(rd, exp, "t")
        if lv != "warn" or "AXIS NOT CHECKED" not in msg or not cmp_:
            fails.append(f"72f ({tag}): {lv} -- {msg[:200]}")
    # 72g: no false alarm on unhindered biaryls [control]
    for smi in ("c1ccc(cc1)-c1ccccc1", "c1cc(ccn1)-c1ccncc1", "Cc1ccccc1-c1ccccc1C"):
        n += 1
        lv, msg, _ = offline_verdict(axes_read(cdx(smi, tag="free"))[0], expected_identities(smiles=smi), "t")
        if lv != "ok" or "axis" in msg.lower():
            fails.append(f"72g ({smi}): {lv} -- {msg[:160]}")
    # 72h: an allene written with @ / @@ on its central carbon (OpenSMILES): the same molecule written two ways
    #      reads the same, @ and @@ read opposite [mutation], no mark is "not pinned", an explicit [H] is read
    n += 1
    lab = lambda s: [ax["config"] for e in expected_identities(smiles=s) for ax in e.axes]
    a1, a2, a3, a4, a5 = (lab(s) for s in ("CC=[C@]=CC(=O)O", "C(C)=[C@@]=CC(=O)O", "CC=[C@@]=CC(=O)O",
                                         "CC=C=CC(=O)O", "[H]C(C)=[C@]=CC(=O)O"))
    if not (a1 in (["P"], ["M"]) and a1 == a2 and a3 != a1 and a3 in (["P"], ["M"]) and a4 == [None]
            and a5 in (["P"], ["M"])):
        fails.append(f"72h: allene SMILES read as {a1} {a2} {a3} {a4} {a5}")
    # 72i: a drawn allene read against an independent reader -- the InChI library, which keeps the allene's
    #      configuration when it reads the MOL file itself: over six drawings (wedge / hash, at either end,
    #      mirrored) the label is a one-to-one function of the InChI; with no wedge there is no label
    n += 1
    allene = "CC=C=CC(=O)O"
    pairs47i = []
    for tag, w, mir in (("w2", [(1, 0, "WedgeBegin")], False), ("h2", [(1, 0, "WedgedHashBegin")], False),
                        ("w4", [(3, 4, "WedgeBegin")], False), ("h4", [(3, 4, "WedgedHashBegin")], False),
                        ("w2m", [(1, 0, "WedgeBegin")], True), ("h4m", [(3, 4, "WedgedHashBegin")], True),
                        ("none", [], False)):
        p = cdx(allene, w, mirror=mir, tag="al" + tag)
        _, cfg = axes_read(p)
        with B47.BlockLogs():
            mm = list(C47.MolsFromCDXMLFile(p, removeHs=False))[0]
            C47.ReapplyMolBlockWedging(mm)
            ik = I47.MolBlockToInchi(C47.MolToMolBlock(mm))
        pairs47i.append((tag, cfg[0] if cfg else "absent", ik))
    lab2ik = {}
    for tag, cfg, ik in pairs47i[:-1]:
        lab2ik.setdefault(cfg, set()).add(ik)
    if (set(lab2ik) != {"P", "M"} or any(len(v) != 1 for v in lab2ik.values()) or lab2ik["P"] == lab2ik["M"]
            or pairs47i[-1][1] is not None or "/t" in pairs47i[-1][2]):
        fails.append(f"72i: allene drawings read as {[(t, c, ik.split('/t')[-1] if '/t' in ik else '-') for t, c, ik in pairs47i]}")
    # 72j: the allene gate. The drawing whose reading is the SMILES's passes, the other is refused [mutation],
    #      no wedge is refused, and a plain SMILES gives the warning
    rd_w, rd_h, rd_0 = (axes_read(os.path.join(d, f"ax47-al{t}.cdxml"))[0] for t in ("w2", "h2", "none"))
    cfg_w = [ax["config"] for e in rd_w["axes"] if e for ax in e["axes"]]
    smi_same = "CC=[C@]=CC(=O)O" if a1 == cfg_w else "CC=[C@@]=CC(=O)O"
    smi_other = "CC=[C@@]=CC(=O)O" if smi_same == "CC=[C@]=CC(=O)O" else "CC=[C@]=CC(=O)O"
    for tag, rd, smi, want_lv, word in (("as pinned", rd_w, smi_same, "ok", "axial configuration compared"),
                                        ("other enantiomer", rd_w, smi_other, "refuse", "the OTHER"),
                                        ("no wedge", rd_0, smi_same, "refuse", "NOT DRAWN"),
                                        ("not pinned", rd_h, allene, "warn", "AXIS NOT CHECKED")):
        n += 1
        lv, msg, _ = offline_verdict(rd, expected_identities(smiles=smi), "t")
        if lv != want_lv or word not in msg:
            fails.append(f"72j ({tag}): {lv} -- {msg[:200]}")
    # 72k: Indigo -- an independent implementation of allene SMILES -- draws the allene, and its drawing reads
    #      as this tool reads the SMILES (both marks; a string with no ring-closure digit on an allene end)
    try:
        import smi2img
        have_indigo = os.path.exists(smi2img.INDIGO_PY)
    except Exception:
        have_indigo = False
    if not have_indigo:
        print("  [SKIP] no Indigo; case 72k not run")
    else:
        for smi in ("CC=[C@]=CC(=O)O", "CC=[C@@]=CC(=O)O"):
            n += 1
            p = os.path.join(d, "ax47-indigo.cdxml")
            subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "smi2img.py"),
                            "--smiles", smi, "--engine", "indigo", "--kekule", "--cdxml", p,
                            "--out", os.path.join(d, "ax47-indigo.png")], capture_output=True, text=True)
            got_i = axes_read(p)[1] if os.path.exists(p) else "no drawing"
            if got_i != lab(smi):
                fails.append(f"72k: Indigo's drawing of {smi} reads {got_i}, the SMILES {lab(smi)}")
    # 72l: a CXSMILES with coordinates and a wedge at an allene end (RDKit writes no such wedge, other programs
    #      can) pins the allene: wU on the drawing's own coordinates reads as the drawing with the wedge; wD is
    #      refused against it [mutation]
    ma = C47.MolFromSmiles(allene)
    D47.Compute2DCoords(ma)
    base_cx = C47.MolToCXSmiles(ma)
    for w, want_lv in (("wU:1.0", "ok"), ("wD:1.0", "refuse")):
        n += 1
        exp_l = expected_identities(smiles=base_cx[:-1] + "," + w + "|")
        src = [ax.get("source") for e in exp_l for ax in e.axes]
        lv, msg, _ = offline_verdict(rd_w, exp_l, "t")
        if lv != want_lv or src != ["CXSMILES coordinates and wedge"]:
            fails.append(f"72l ({w}): {lv}, source {src} -- {msg[:160]}")
    # 72m: a declaration on a larger molecule (gossypol): the axis of the identity is found again in the
    #      drawing's numbering; the declared configuration passes, the other is refused [mutation]
    rg, cg = axes_read(cdx(gossypol, [(17, 1, "WedgeBegin")], tag="gw"))
    other = {"P": "M", "M": "P"}.get(cg[0] if cg else None)
    for tag, decl, want_lv in (("as drawn", cg[0] if cg else "P", "ok"), ("other", other or "P", "refuse")):
        n += 1
        lv, msg, _ = offline_verdict(rg, ident("gossypol", gossypol, axial=decl), "t")
        if cg not in (["P"], ["M"]) or lv != want_lv:
            fails.append(f"72m ({tag}): drawn {cg}, declared {decl}: {lv} -- {msg[:160]}")
    # 72n: the other atropisomer AND a missing compound: the refusal names both (the axial finding takes the
    #      status; through the first draft of this case the missing compound went unsaid)
    n += 1
    pth47n = os.path.join(d, "ax47n.identity.json")
    json.dump({"compounds": [dict(name="BINOL", canonical_smiles=binol, axial=lab_w),
                             dict(name="ethanol", canonical_smiles="CCO")]}, open(pth47n, "w"))
    lv, msg, _ = offline_verdict(rh, expected_identities(identity_json=pth47n), "t")
    if lv != "refuse" or "the OTHER" not in msg or "ethanol" not in msg:
        fails.append(f"72n: {lv} -- {msg[:220]}")
    # 72o: the SMILES route draws the atropisomer a CXSMILES pins. Measured 2026-12-12: Indigo's own layout of
    #      the string shows the other one (wU and wD both); an RDKit layout that reads back as pinned replaces it
    #      [mutation: through the first draft every such render was refused]. A CXSMILES whose Indigo drawing
    #      reads as pinned keeps Indigo [control]
    if have_indigo:
        for smi, want_eng in ((binol + " |wU:10.11|", None), (binol + " |wD:10.11|", None),
                              ("C[C@H](N)C(=O)O |&1:1|", "indigo")):
            n += 1
            sub = os.path.join(d, f"ax47o-{n}")
            os.makedirs(sub, exist_ok=True)
            raw = os.path.join(sub, "raw.cdxml")
            try:
                eng, _ = build_from_smiles(smi, raw, sub)
                rd = offline_read(raw)
                st = compare_keys(rd["keys"], expected_identities(smiles=smi), axes=rd["axes"])["status"]
            except BaseException as ex:                 # build_from_smiles exits on an engine failure
                eng, st = f"error {type(ex).__name__}", "unread"
            if st != "same" or (want_eng and eng != want_eng):
                fails.append(f"72o ({smi}): engine {eng}, drawing {st}")
    # 72p (v46): a biaryl axis inside a 7-membered ring (colchicine type), where RDKit perceives no atropisomer.
    #      A wedge at the axis is read by the torsion of the higher-ranked ortho atoms (the same reading as
    #      RDKit's CIP label on BINOL, checked here too); its mirror image reads the other way [mutation]. Pinned
    #      by a declaration: as drawn -> ok, the other -> refuse; with no wedge -> a warning, never NOT DRAWN
    #      (the SMILES route cannot draw that wedge; through the first v46 draft every drawing was refused).
    #      Nothing pinned: a warning that does not advise a declaration.
    n += 1
    tor_w = _biaryl_config_torsion(rw["axes"][0]["mol"], rw["axes"][0]["axes"][0])
    tor_h = _biaryl_config_torsion(rh["axes"][0]["mol"], rh["axes"][0]["axes"][0])
    if (tor_w, tor_h) != (cw[0] if cw else None, ch[0] if ch else None):
        fails.append(f"72p: the torsion reading {tor_w}/{tor_h} disagrees with RDKit's CIP label {cw}/{ch} on BINOL")
    s7 = "COc1cccc2CCCc3cccc(OC)c3-c12"
    m7 = C47.MolFromSmiles(s7)
    mk7 = C47.Mol(m7)
    C47.Kekulize(mk7, clearAromaticFlags=True)
    ax7 = stereo_axes(m7)
    a7 = s7b = None
    if ax7:
        a7 = ax7[0]["atoms"][0]
        s7b = next((s for s in ax7[0]["subs"][0]
                    if mk7.GetBondBetweenAtoms(a7, s).GetBondType() == C47.BondType.SINGLE), None)
    if not ax7 or ax7[0].get("ring") != AXIS_UNPINNABLE_RING or s7b is None:
        fails.append(f"72p: the 7-ring biaryl axis not found as such: {ax7}")
    else:
        r7w, c7w = axes_read(cdx(s7, [(a7, s7b, "WedgeBegin")], tag="r7w"))
        r7m, c7m = axes_read(cdx(s7, [(a7, s7b, "WedgeBegin")], mirror=True, tag="r7m"))
        r70, _ = axes_read(cdx(s7, tag="r70"))
        lab7 = c7w[0] if c7w and c7w[0] in ("P", "M") else None
        if lab7 is None or c7m != [("M" if lab7 == "P" else "P")]:
            fails.append(f"72p: 7-ring axis read as {c7w}, mirror image {c7m} (want P/M and its opposite)")
        else:
            other7 = "M" if lab7 == "P" else "P"
            for tag, rd, decl, want_lv, word in (("as pinned", r7w, lab7, "ok", "axial configuration compared"),
                                                 ("other", r7w, other7, "refuse", "the OTHER"),
                                                 ("no wedge", r70, lab7, "warn", "CANNOT BE CHECKED HERE"),
                                                 ("nothing pinned", r7w, None, "warn", "CANNOT BE CHECKED HERE")):
                n += 1
                exp7 = ident("dibenzo", s7, **({"axial": decl} if decl else {}))
                lv, msg, _ = offline_verdict(rd, exp7, "t")
                if lv != want_lv or word not in msg or (decl is None and '"axial"' in msg):
                    fails.append(f"72p ({tag}): {lv} -- {msg[:200]}")
    # 72q (v46): an axis below the stability threshold that a pin names. 1,1'-binaphthyl (2 ortho substituents)
    #      drawn with a wedge: declared as drawn -> ok, declared the other way -> refuse (through the first v46
    #      draft both were refused NOT DRAWN: the drawing was searched with the threshold); a CXSMILES written
    #      from that drawing pins it: the mirror image is refused, not passed with no axis text
    n += 1
    sbn = "c1ccc2c(c1)cccc2-c1cccc2ccccc12"
    mbn = C47.MolFromSmiles(sbn)
    mkb = C47.Mol(mbn)
    C47.Kekulize(mkb, clearAromaticFlags=True)
    axb = stereo_axes(mbn, min_ortho=0)
    ab = sb = None
    if axb:
        ab = axb[0]["atoms"][0]
        sb = next((s for s in axb[0]["subs"][0]
                   if mkb.GetBondBetweenAtoms(ab, s).GetBondType() == C47.BondType.SINGLE), None)
    if stereo_axes(mbn) or not axb or sb is None:
        fails.append(f"72q: 1,1'-binaphthyl: axes {stereo_axes(mbn)} / below the threshold {axb}")
    else:
        rbw, _ = axes_read(cdx(sbn, [(ab, sb, "WedgeBegin")], tag="bnw"))
        rbm, _ = axes_read(cdx(sbn, [(ab, sb, "WedgeBegin")], mirror=True, tag="bnm"))
        lvs = {cfg: offline_verdict(rbw, ident("binaphthyl", sbn, axial=cfg), "t")[0] for cfg in ("P", "M")}
        cxb = C47.MolToCXSmiles(C47.RemoveHs(rbw["axes"][0]["mol"]) if rbw["axes"] and rbw["axes"][0] else mbn,
                                C47.SmilesWriteParams(), C47.CXSmilesFields.CX_ALL_BUT_COORDS)
        lv_cw, msg_cw, _ = offline_verdict(rbw, expected_identities(smiles=cxb), "t")
        lv_cm, msg_cm, _ = offline_verdict(rbm, expected_identities(smiles=cxb), "t")
        if sorted(lvs.values()) != ["ok", "refuse"] or (lv_cw, lv_cm) != ("ok", "refuse"):
            fails.append(f"72q: binaphthyl declared P/M -> {lvs}; CXSMILES {cxb!r}: as drawn {lv_cw}, "
                         f"mirror {lv_cm} -- {msg_cm[:120]}")
    # 72r (v46): the third reader is asked when the offline verdict warns ONLY about an unpinned axis (every key
    #      agrees); a warning from the keys themselves (protonation) still keeps it from being asked [control]
    n += 1
    g47 = globals()
    keep47 = g47["indigo_read"]
    exp_g = expected_identities(smiles=gossypol)
    rb_g = ("refuse", "readback: 1 drawn structure(s) as a DIFFERENT STEREOISOMER of what is pinned: x")
    try:
        g47["indigo_read"] = lambda pth: dict(ok=True, keys=[k for _, k in exp_g])
        a47r = settle_readers(rb_g[0], rb_g[1], "warn", "m", True, "f", exp_g, off_key_level="ok")
        b47r = settle_readers(rb_g[0], rb_g[1], "warn", "m", True, "f", exp_g, off_key_level="warn")
    finally:
        g47["indigo_read"] = keep47
    if (a47r[0], b47r[0]) != ("warn", "refuse"):
        fails.append(f"72r: axis-only offline warning settled as {a47r[0]}, a key warning as {b47r[0]}")
    # 72s (v46): a pinned component with its axes survives copy / deepcopy / pickle
    n += 1
    import copy as _copy, pickle as _pickle
    pc = exp_w[0]
    try:
        clones = [_copy.copy(pc), _copy.deepcopy(pc), _pickle.loads(_pickle.dumps(pc))]
        bad47s = [c for c in clones if tuple(c) != tuple(pc) or [a.get("config") for a in c.axes]
                  != [a.get("config") for a in pc.axes]]
    except Exception as ex:
        bad47s = [ex]
    if bad47s or not pc.axes:
        fails.append(f"72s: PinnedComponent copies {bad47s[:1]} (axes {pc.axes[:1]})")
    return n, fails


def _use_preset(name, cdxml_in=None, verbose=True):
    """v47: the drawing preset of this run -> its name. `--preset` says it. Without one, a figure that
    cdxml_scheme composed under a preset is rendered with THAT preset, read from the "preset" its
    .identity.json records: ChemDraw's document settings are SET on every render, so rendering a slide figure
    as ACS would put its lines back to 0.6 pt without a word. Anything else is ACS Document 1996, as before.
    The preset becomes the process's one (acs1996.use): the settings sent to ChemDraw, the scale target and
    the bond-length check all read acs1996 when they run."""
    src = "--preset"
    if name is None and cdxml_in:
        import json
        try:
            with open(os.path.splitext(cdxml_in)[0] + ".identity.json", encoding="utf-8") as fh:
                name = json.load(fh).get("preset")
        except (OSError, ValueError, AttributeError):
            name = None
        src = "the figure's .identity.json"
        if name is not None and name not in acs1996.PRESETS:
            sys.stderr.write(f"WARNING: {os.path.basename(cdxml_in)}'s identity file names the preset {name!r}, which "
                             f"this version does not have ({', '.join(acs1996.PRESETS)}); drawn as ACS Document 1996.\n")
            name = None
    if name is None or name == acs1996.ACTIVE:
        return acs1996.ACTIVE
    acs1996.use(name)
    if verbose:
        print(f"preset {name} (from {src}): {acs1996.summary()}")
    return name


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--smiles")
    ap.add_argument("--cdxml-in", dest="cdxml_in", help="render an existing CDXML instead")
    ap.add_argument("--out")
    ap.add_argument("--format", default=None,
                    help="PNG | TIFF | PDF (vector, A4 page) | SVG (vector, cropped to content, labels "
                         "stay text; gated against the CDXML and the PNG) | EPS (vector, no gate) | EMF. "
                         "EMF is for a figure that will be EDITED IN POWERPOINT: ChemDraw on macOS cannot "
                         "write it, so it goes via the PDF and LibreOffice, and the result is checked to "
                         "still contain text records (or via the SVG: see --emf-via)")
    ap.add_argument("--emf-via", dest="emf_via", choices=("pdf", "svg"), default="pdf",
                    help="EMF only. pdf (default, unchanged since v21): ChemDraw's A4 PDF -> LibreOffice; "
                         "refuses a drawing the page cannot hold. svg (v39): ChemDraw's SVG -> svg2emf.py, "
                         "no page and no LibreOffice, so a drawing larger than A4 gets an EMF too; the frame "
                         "is the drawing's own size (the pdf route pads it), so a slide laid out for one "
                         "route's EMF is not laid out for the other's")
    ap.add_argument("--no-place", dest="place", action="store_false",
                    help="--smiles only: keep the structure where Indigo put it, in the corner of the page "
                         "(how renders were made through v39). There ChemDraw cuts labels in the PDF and "
                         "stacks 'H2N'; use it only to reproduce an old figure")
    ap.add_argument("--readback", choices=("gate", "warn", "off"), default="gate",
                    help="v41. After the export, ask ChemDraw for the SMILES it reads from the drawing and "
                         "compare it, by InChIKey, with what was pinned (the --smiles input, or the "
                         ".identity.json beside --cdxml-in / named by --identity). gate (default): another "
                         "stereoisomer or a missing compound refuses the render; a protonation difference "
                         "or an unreadable page only warns. warn: never refuses. off: do not select "
                         "anything in ChemDraw")
    ap.add_argument("--identity", help="--cdxml-in only: the .identity.json to compare ChemDraw's reading "
                                       "with (default: the one beside the CDXML, same stem)")
    ap.add_argument("--flatten", action="store_true",
                    help="PNG only: put ChemDraw's transparent background on white and write RGB (for a "
                         "JPEG / TIFF conversion or a pipeline that drops the alpha channel)")
    ap.add_argument("--no-pad", dest="pad_png", action="store_false",
                    help="v47, PNG only: do NOT pad the canvas. By default ChemDraw's PNG (cropped to the drawing, "
                         "about 2 pt of border) is padded until all four margins are >= 28.8 pt at the file's "
                         "resolution, and the four numbers are printed; with --no-pad they are only measured and "
                         "printed. For a caller that tiles PNGs itself")
    ap.add_argument("--no-acs-margin", dest="acs_margin", action="store_false",
                    help="v43: keep the document's own margin width (an Indigo CDXML gets ChemDraw's 2.0 pt). "
                         "The ACS 1.6 pt is now applied by default: a figure for submission is ACS throughout")
    ap.add_argument("--acs-margin", dest="acs_margin", action="store_true", default=True,
                    help="also set the document's margin width to the ACS 1.6 pt. Off by default: it "
                         "changes how a figure rendered before v38 re-renders (an Indigo CDXML declares "
                         "no margin and gets ChemDraw's 2.0 pt)")
    ap.add_argument("--template", help="v45: a HAND-DRAWN ChemDraw (or MOL) file whose scaffold coordinates the --smiles "
                    "structure is laid out on (largest common substructure, >= 60 %% of the atoms), so a series keeps "
                    "one orientation")
    ap.add_argument("--keep-cdxml", dest="keep_cdxml",
                    help="where to write the CDXML ChemDraw rendered (default: next to --out, same stem). "
                         "Always written (author rule 2026-10-16: anything drawn in ChemDraw ships its "
                         "ChemDraw file)")
    ap.add_argument("--keep-chemdraw-cdxml", dest="keep_chemdraw_cdxml",
                    help="v43: also write the document as ChemDraw saved it AFTER its Clean Up (the file "
                         "the offline readback reads). --keep-cdxml is the file that was SENT to ChemDraw")
    ap.add_argument("--no-crop", dest="crop", action="store_false",
                    help="EMF only: keep ChemDraw's whole A4 page instead of cropping to the drawing")
    ap.add_argument("--no-clean", dest="clean", action="store_false",
                    help="skip ChemDraw's Clean Up Structure (keep the incoming layout)")
    ap.add_argument("--timeout", type=int, default=600,
                    help="AppleEvent timeout in seconds (default 600). The macOS default is 60, "
                         "which a multi-structure page can exceed — and a timeout kills the script "
                         "before it closes the document")
    ap.add_argument("--landscape", action="store_true",
                    help="give the page an A4-LANDSCAPE MacPrintInfo. Needed for a drawing wider "
                         "than 595 pt: ChemDraw paginates the overflow onto page 2 and the PDF "
                         "gate then refuses the render")
    ap.add_argument("--no-auto-page", dest="auto_page", action="store_false",
                    help="do NOT adjust the page. By default (v43) a drawing that leaves less than 28.8 pt "
                         "on the right or at the bottom of A4 portrait gets A4 landscape when that fits, "
                         "else more sheets -- ChemDraw re-places a label that touches the page edge")
    ap.add_argument("--check", action="store_true", help="report availability and exit")
    ap.add_argument("--preset", default=None, choices=list(acs1996.PRESETS),
                    help="v47: the drawing preset ChemDraw's document settings are set to and the result is "
                         "checked against (default: acs1996 = ACS Document 1996; a --cdxml-in that cdxml_scheme "
                         "composed under a preset is rendered with it, as its .identity.json says)")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if not a.selftest:
        _use_preset(a.preset, a.cdxml_in)
    # v43: the format follows the file name when --format is not given. Through v42 `--out x.pdf`
    # alone asked ChemDraw for a PNG named x.pdf, and the answer was "ChemDraw produced no output".
    ext_fmt = {".png": "PNG", ".tif": "TIFF", ".tiff": "TIFF", ".pdf": "PDF", ".svg": "SVG",
               ".eps": "EPS", ".emf": "EMF"}.get(os.path.splitext(a.out or "")[1].lower())
    if a.format is None:
        a.format = ext_fmt or "PNG"
    elif ext_fmt and ext_fmt != a.format.upper():
        sys.stderr.write(f"WARNING: --format {a.format} but --out ends in {os.path.splitext(a.out)[1]} "
                         f"({ext_fmt}); the format asked for is used.\n")
    if a.selftest:
        sys.exit(selftest())
    if a.check:
        ok, detail = chemdraw_available()
        print(("ChemDraw AVAILABLE — version " + detail) if ok else ("ChemDraw UNAVAILABLE — " + detail))
        sys.exit(0 if ok else 1)
    if not a.out:
        sys.exit("--out is required")
    if not a.keep_cdxml:
        # author rule 2026-10-16: whatever ChemDraw drew, its ChemDraw file goes with the figure
        stem = os.path.splitext(os.path.abspath(a.out))[0]
        a.keep_cdxml = stem + ".cdxml"
        if a.cdxml_in and os.path.abspath(a.cdxml_in) == a.keep_cdxml:
            a.keep_cdxml = stem + ".rendered.cdxml"          # never overwrite the input
    if a.format.upper() == "EMF" and a.emf_via == "svg":
        # v39: ChemDraw's SVG (cropped to the drawing, labels as text) replayed as EMF records.
        stem = os.path.splitext(os.path.abspath(a.out))[0]
        tmp_svg, tmp_png = stem + ".__tmp.svg", stem + ".__tmp.png"
        if not a.crop:
            sys.stderr.write("NOTE: --no-crop does nothing with --emf-via svg: ChemDraw's SVG has no page.\n")
        try:
            render(smiles=a.smiles, cdxml_in=a.cdxml_in, out=tmp_svg, fmt="SVG",
                   keep_cdxml=a.keep_cdxml, clean=a.clean, timeout=a.timeout,
                   landscape=a.landscape, acs_margin=a.acs_margin, place=a.place, auto_page=a.auto_page, keep_png=tmp_png,
                   readback=a.readback, identity=a.identity, keep_chemdraw_cdxml=a.keep_chemdraw_cdxml, template=a.template)
            svg_to_emf(tmp_svg, tmp_png, os.path.abspath(a.out))
        finally:
            for f in (tmp_svg, tmp_png):
                if os.path.exists(f):
                    os.remove(f)
        return
    if a.format.upper() == "EMF":
        # ChemDraw cannot write EMF; go through its PDF, then LibreOffice.
        tmp_pdf = os.path.splitext(os.path.abspath(a.out))[0] + ".__tmp.pdf"
        render(smiles=a.smiles, cdxml_in=a.cdxml_in, out=tmp_pdf, fmt="PDF",
               keep_cdxml=a.keep_cdxml, clean=a.clean, timeout=a.timeout,
               landscape=a.landscape, acs_margin=a.acs_margin, place=a.place, auto_page=a.auto_page,
               readback=a.readback, identity=a.identity, keep_chemdraw_cdxml=a.keep_chemdraw_cdxml,
               pdf_refusal_hint="\n  For the EMF alone there is a second route that has no page: "
                                "--format EMF --emf-via svg.", template=a.template)
        try:
            pdf_to_emf(tmp_pdf, os.path.abspath(a.out), crop=a.crop)
        finally:
            if os.path.exists(tmp_pdf):
                os.remove(tmp_pdf)
        return
    # 🔴 `landscape=` was missing from both calls through v37: `--landscape` parsed and did
    # nothing, so a wide figure stayed portrait and the PDF gate's refusal read as the flag
    # not working. Found 2026-12-08 by reading the call, not by a test -- hence selftest 15.
    render(smiles=a.smiles, cdxml_in=a.cdxml_in, out=a.out, fmt=a.format,
           keep_cdxml=a.keep_cdxml, clean=a.clean, timeout=a.timeout,
           landscape=a.landscape, acs_margin=a.acs_margin, place=a.place, auto_page=a.auto_page,
           readback=a.readback, identity=a.identity, keep_chemdraw_cdxml=a.keep_chemdraw_cdxml, flatten=a.flatten, template=a.template,
           pad_png=a.pad_png)


if __name__ == "__main__":
    main()
