#!/usr/bin/env python3
"""svg2emf — replay the SVG ChemDraw exports as an EMF whose labels are still text.

WHY. ChemDraw for macOS cannot write EMF. The route this skill has used since v21 is
ChemDraw -> PDF -> LibreOffice -> EMF, and the PDF is always an A4 page: a drawing wider
or taller than the page is paginated or clipped, the PDF gate refuses it, and there is no
EMF at all (measured 2026-12-08 on a 605 x 833 pt figure: 4 pages). ChemDraw's SVG has no
page -- it is cropped to the drawing -- and writes every label as <text>. The shortcut
SVG -> LibreOffice -> EMF kept the text and declared a frame 20.63 mm short both ways, so
the SVG is replayed here directly, record by record, with nothing in between.

WHAT IT READS. Not SVG in general: the subset ChemDraw 22 writes, measured on two exports
(a single molecule and a 23-structure figure with curved arrows): only <path> and <text>;
path commands M L C A Z; every element positioned by one `matrix(...)`; fills and strokes
as #rrggbb or none; no dashes, clipping, gradients, opacity or images. The general path
grammar (H V S Q T, relative forms), the basic shapes and <g> are implemented too, because
they cost little. ANYTHING ELSE RAISES `Unsupported` -- an element this cannot draw is a
refusal, never a silently thinner figure.

WHAT IT WRITES. EMF 1.0, 32-bit records only.
  * logical unit 0.001 mm, device unit 0.01 mm (MM_ANISOTROPIC, window 25400 : viewport
    2540), reference device 100 px/mm -- so the header's bounds and frame are the same
    numbers and no rounding of a 96-dpi pixel grid scales the picture;
  * straight-edged shapes as POLYGON / POLYPOLYGON / POLYLINE, anything with a curve as a
    path bracket (BEGINPATH ... ENDPATH + FILLPATH / STROKEPATH / STROKEANDFILLPATH);
    a fill's fill-rule as SETPOLYFILLMODE (nonzero = WINDING, evenodd = ALTERNATE);
  * strokes as geometric pens with flat caps and miter joins (SVG's defaults);
  * one EXTTEXTOUTW per <text>, baseline-left, with a Dx array of the font's own advance
    widths (read from the system font with PIL), so a reader that substitutes the font
    still puts each glyph where ChemDraw did. A character the font lacks (CJK in Arial) takes
    its advance from FALLBACK_FONT_FILES and is reported; CJK labels get a warning.

It is NOT a renderer and does not check its own output; `emf_problems()` does, against the
SVG and, when given one, against a PNG of the same drawing through an EMF reader that was
written separately (emf2png.py).

MEASURED 2026-12-08 (PowerPoint for Mac, LibreOffice, emf2png; ChemDraw 22.0.0.22):
  * 605 x 833 pt figure, 23 structures: 218 of 218 labels as text records, frame 213.43 x
    293.86 mm = the SVG; PowerPoint's own PDF of the slide has the labels as Arial text and
    its ink box within 2 px (300 dpi) of ChemDraw's PNG, coverage 0.9994 / 1.0000 at 3 px;
  * LibreOffice places a 27.52 x 27.87 mm EMF at that size (ink 25.82 x 25.74 vs 25.82 x 25.82);
  * rotated labels: a three-label fixture, same in all three readers. No real figure yet.
NOT MEASURED: Word; PowerPoint for Windows; a font other than Arial; an SVG from any program
other than ChemDraw (the refusals are what protects those, not a test).
"""
import argparse, math, os, re, struct, sys
import xml.etree.ElementTree as ET

LOG_PER_PT = 25400.0 / 72.0      # logical units (0.001 mm) per point
LOG_PER_DEV = 10                 # device unit = 0.01 mm
NULL_BRUSH, NULL_PEN = 0x80000005, 0x80000008
FONT_DIRS = ("/System/Library/Fonts/Supplemental", "/Library/Fonts", "/System/Library/Fonts",
             os.path.expanduser("~/Library/Fonts"),
             "/usr/share/fonts/truetype/liberation", "/usr/share/fonts/truetype/liberation2",
             "/usr/share/fonts/truetype/dejavu")
SVG_NS = "{http://www.w3.org/2000/svg}"


class Unsupported(Exception):
    """The SVG uses something this writer does not reproduce."""


# ---------------------------------------------------------------- geometry
IDENT = (1.0, 0.0, 0.0, 1.0, 0.0, 0.0)


def mat_mul(m, n):
    """Apply n first, then m (both as SVG (a, b, c, d, e, f))."""
    a, b, c, d, e, f = m
    A, B, C, D, E, F = n
    return (a * A + c * B, b * A + d * B, a * C + c * D, b * C + d * D,
            a * E + c * F + e, b * E + d * F + f)


def mat_apply(m, x, y):
    a, b, c, d, e, f = m
    return a * x + c * y + e, b * x + d * y + f


_NUM = r"[-+]?(?:\d*\.\d+|\d+\.?)(?:[eE][-+]?\d+)?"


def parse_transform(s):
    m = IDENT
    for name, args in re.findall(r"([a-zA-Z]+)\s*\(([^)]*)\)", s or ""):
        v = [float(x) for x in re.findall(_NUM, args)]
        if name == "matrix" and len(v) == 6:
            t = tuple(v)
        elif name == "translate" and v:
            t = (1, 0, 0, 1, v[0], v[1] if len(v) > 1 else 0.0)
        elif name == "scale" and v:
            t = (v[0], 0, 0, v[1] if len(v) > 1 else v[0], 0, 0)
        elif name == "rotate" and v:
            r = math.radians(v[0])
            t = (math.cos(r), math.sin(r), -math.sin(r), math.cos(r), 0, 0)
            if len(v) == 3:
                t = mat_mul(mat_mul((1, 0, 0, 1, v[1], v[2]), t), (1, 0, 0, 1, -v[1], -v[2]))
        else:
            raise Unsupported(f"transform {name}({args})")
        m = mat_mul(m, t)
    return m


def arc_to_cubics(x1, y1, rx, ry, phi_deg, large, sweep, x2, y2):
    """SVG endpoint arc -> list of (c1, c2, end). W3C SVG 1.1 implementation notes F.6."""
    if (x1, y1) == (x2, y2):
        return []
    rx, ry = abs(rx), abs(ry)
    if rx == 0 or ry == 0:
        return [((x1, y1), (x2, y2), (x2, y2))]
    phi = math.radians(phi_deg)
    cp, sp = math.cos(phi), math.sin(phi)
    dx, dy = (x1 - x2) / 2.0, (y1 - y2) / 2.0
    x1p, y1p = cp * dx + sp * dy, -sp * dx + cp * dy
    lam = (x1p / rx) ** 2 + (y1p / ry) ** 2
    if lam > 1:
        k = math.sqrt(lam)
        rx, ry = rx * k, ry * k
    num = rx * rx * ry * ry - rx * rx * y1p * y1p - ry * ry * x1p * x1p
    den = rx * rx * y1p * y1p + ry * ry * x1p * x1p
    co = math.sqrt(max(0.0, num / den)) if den else 0.0
    if bool(large) == bool(sweep):
        co = -co
    cxp, cyp = co * rx * y1p / ry, -co * ry * x1p / rx
    cx = cp * cxp - sp * cyp + (x1 + x2) / 2.0
    cy = sp * cxp + cp * cyp + (y1 + y2) / 2.0

    def ang(ux, uy, vx, vy):
        a = math.atan2(ux * vy - uy * vx, ux * vx + uy * vy)
        return a
    t1 = ang(1, 0, (x1p - cxp) / rx, (y1p - cyp) / ry)
    dt = ang((x1p - cxp) / rx, (y1p - cyp) / ry, (-x1p - cxp) / rx, (-y1p - cyp) / ry)
    if not sweep and dt > 0:
        dt -= 2 * math.pi
    elif sweep and dt < 0:
        dt += 2 * math.pi
    n = max(1, int(math.ceil(abs(dt) / (math.pi / 2) - 1e-9)))
    step = dt / n
    k = 4.0 / 3.0 * math.tan(step / 4.0)
    out = []

    def pt(t):
        return (cx + rx * math.cos(t) * cp - ry * math.sin(t) * sp,
                cy + rx * math.cos(t) * sp + ry * math.sin(t) * cp)

    def der(t):
        return (-rx * math.sin(t) * cp - ry * math.cos(t) * sp,
                -rx * math.sin(t) * sp + ry * math.cos(t) * cp)
    for i in range(n):
        a0, a1 = t1 + i * step, t1 + (i + 1) * step
        p0, p3 = pt(a0), pt(a1)
        d0, d3 = der(a0), der(a1)
        out.append(((p0[0] + k * d0[0], p0[1] + k * d0[1]),
                    (p3[0] - k * d3[0], p3[1] - k * d3[1]),
                    (x2, y2) if i == n - 1 else p3))
    return out


def parse_path(d):
    """-> list of subpaths {"start": (x, y), "segs": [("L", p) | ("C", c1, c2, p)], "closed": bool}."""
    pos, n = 0, len(d)

    def skip():
        nonlocal pos
        while pos < n and d[pos] in " \t\r\n,":
            pos += 1

    def num():
        nonlocal pos
        skip()
        m = re.compile(_NUM).match(d, pos)
        if not m:
            raise Unsupported(f"path data: expected a number at {pos}: {d[max(0, pos - 20):pos + 20]!r}")
        pos = m.end()
        return float(m.group(0))

    def flag():
        nonlocal pos
        skip()
        if pos >= n or d[pos] not in "01":
            raise Unsupported(f"path data: expected an arc flag at {pos}")
        pos += 1
        return d[pos - 1] == "1"

    def more():
        skip()
        return pos < n and (d[pos].isdigit() or d[pos] in "+-.")
    subs, cur, cx, cy, sx, sy = [], None, 0.0, 0.0, 0.0, 0.0
    last_c2, last_q, cmd = None, None, None
    while True:
        skip()
        if pos >= n:
            break
        if d[pos].isalpha():
            cmd = d[pos]
            pos += 1
        elif cmd is None:
            raise Unsupported("path data does not start with a command")
        rel = cmd.islower()
        C = cmd.upper()
        if C == "Z":
            if cur is not None:
                cur["closed"] = True
            cx, cy = sx, sy
            cur, last_c2, last_q = None, None, None
            continue
        if cur is None and C != "M":
            cur = {"start": (cx, cy), "segs": [], "closed": False}
            subs.append(cur)
        if C == "M":
            x, y = num(), num()
            if rel:
                x, y = cx + x, cy + y
            cx, cy = sx, sy = x, y
            cur = {"start": (x, y), "segs": [], "closed": False}
            subs.append(cur)
            cmd = "l" if rel else "L"
            last_c2 = last_q = None
            continue
        if C == "L":
            x, y = num(), num()
            if rel:
                x, y = cx + x, cy + y
            cur["segs"].append(("L", (x, y)))
            last_c2 = last_q = None
        elif C in "HV":
            v = num()
            x, y = ((cx + v if rel else v), cy) if C == "H" else (cx, (cy + v if rel else v))
            cur["segs"].append(("L", (x, y)))
            last_c2 = last_q = None
        elif C in "CS":
            if C == "C":
                x1, y1 = num(), num()
                if rel:
                    x1, y1 = cx + x1, cy + y1
            else:
                x1, y1 = (2 * cx - last_c2[0], 2 * cy - last_c2[1]) if last_c2 else (cx, cy)
            x2, y2, x, y = num(), num(), num(), num()
            if rel:
                x2, y2, x, y = cx + x2, cy + y2, cx + x, cy + y
            cur["segs"].append(("C", (x1, y1), (x2, y2), (x, y)))
            last_c2, last_q = (x2, y2), None
        elif C in "QT":
            if C == "Q":
                qx, qy = num(), num()
                if rel:
                    qx, qy = cx + qx, cy + qy
            else:
                qx, qy = (2 * cx - last_q[0], 2 * cy - last_q[1]) if last_q else (cx, cy)
            x, y = num(), num()
            if rel:
                x, y = cx + x, cy + y
            cur["segs"].append(("C", (cx + 2 / 3 * (qx - cx), cy + 2 / 3 * (qy - cy)),
                                (x + 2 / 3 * (qx - x), y + 2 / 3 * (qy - y)), (x, y)))
            last_q, last_c2 = (qx, qy), None
        elif C == "A":
            rx, ry, rot = num(), num(), num()
            large, sweep = flag(), flag()
            x, y = num(), num()
            if rel:
                x, y = cx + x, cy + y
            for c1, c2, p in arc_to_cubics(cx, cy, rx, ry, rot, large, sweep, x, y):
                cur["segs"].append(("C", c1, c2, p))
            last_c2 = last_q = None
        else:
            raise Unsupported(f"path command {cmd!r}")
        cx, cy = x, y
        if not more():
            skip()
    return [s for s in subs]


# ---------------------------------------------------------------- style
def _style_dict(e):
    out = {}
    for part in (e.get("style") or "").split(";"):
        if ":" in part:
            k, v = part.split(":", 1)
            out[k.strip()] = v.strip()
    return out


def _attr(e, inherited, name, default=None):
    v = e.get(name)
    if v is None:
        v = _style_dict(e).get(name)
    if v is None:
        v = inherited.get(name, default)
    return v


_NAMED = {"black": 0x000000, "white": 0xFFFFFF, "red": 0xFF0000, "blue": 0x0000FF, "green": 0x008000,
          "gray": 0x808080, "grey": 0x808080}


def parse_color(s):
    """-> COLORREF (0x00BBGGRR) or None for 'none'."""
    if s is None:
        return None
    s = s.strip().lower()
    if s in ("none", "transparent"):
        return None
    if s.startswith("#") and len(s) in (4, 7):
        h = s[1:]
        if len(h) == 3:
            h = "".join(ch * 2 for ch in h)
        r, g, b = int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)
        return r | (g << 8) | (b << 16)
    m = re.match(r"rgb\(\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*\)", s)
    if m:
        r, g, b = (int(x) for x in m.groups())
        return r | (g << 8) | (b << 16)
    if s in _NAMED:
        v = _NAMED[s]
        return ((v >> 16) & 255) | (v & 0xFF00) | ((v & 255) << 16)
    raise Unsupported(f"colour {s!r}")


def _length(s, default=None):
    if s is None:
        return default
    m = re.match(rf"\s*({_NUM})\s*(px|pt|)?\s*$", s)
    if not m:
        raise Unsupported(f"length {s!r}")
    return float(m.group(1))


# ---------------------------------------------------------------- fonts
_FONT_CACHE = {}


_LINUX_FONT_ALIASES = {
    "Arial": {(False, False): "LiberationSans-Regular.ttf", (True, False): "LiberationSans-Bold.ttf",
              (False, True): "LiberationSans-Italic.ttf", (True, True): "LiberationSans-BoldItalic.ttf"},
    "Helvetica": {(False, False): "LiberationSans-Regular.ttf", (True, False): "LiberationSans-Bold.ttf",
                  (False, True): "LiberationSans-Italic.ttf", (True, True): "LiberationSans-BoldItalic.ttf"},
    "Times New Roman": {(False, False): "LiberationSerif-Regular.ttf", (True, False): "LiberationSerif-Bold.ttf",
                        (False, True): "LiberationSerif-Italic.ttf", (True, True): "LiberationSerif-BoldItalic.ttf"},
}


def _font_file(family, bold, italic):
    style = (bool(bold), bool(italic))
    suffix = {(False, False): "", (True, False): " Bold", (False, True): " Italic",
              (True, True): " Bold Italic"}[style]
    for d in FONT_DIRS:
        for ext in (".ttf", ".otf", ".ttc"):
            p = os.path.join(d, family + suffix + ext)
            if os.path.exists(p):
                return p
    alias = _LINUX_FONT_ALIASES.get(family, {}).get(style)
    if alias:
        for d in FONT_DIRS:
            p = os.path.join(d, alias)
            if os.path.exists(p):
                return p
    return None


# A glyph the named font does not have is drawn by the reader in some other font. Its advance is
# read from the first of these that has it (CJK: 1 em), not from the named font's .notdef box
# (0.75 em in Arial). Measured 2026-12-12 on ChemDraw's SVG of the caption "MMMM 4xCJK MMMM" in
# Arial 10 pt: ChemDraw starts the last run 40.0 pt + a space after the CJK run, i.e. 1 em each.
FALLBACK_FONT_FILES = ("/System/Library/Fonts/Supplemental/Arial Unicode.ttf",
                       "/System/Library/Fonts/Hiragino Sans GB.ttc")
_NOTDEF_PROBE = "\U0010FFFD"         # a private-use code point no font here maps


def _load_font(path):
    """-> (PIL font at 2048 px, (bbox, advance) of its .notdef glyph), or None."""
    if path not in _FONT_CACHE:
        try:
            from PIL import ImageFont
            f = ImageFont.truetype(path, 2048)
            _FONT_CACHE[path] = (f, (f.getbbox(_NOTDEF_PROBE), f.getlength(_NOTDEF_PROBE)))
        except Exception:
            _FONT_CACHE[path] = None
    return _FONT_CACHE[path]


def _has_glyph(loaded, ch):
    f, notdef = loaded
    return (f.getbbox(ch), f.getlength(ch)) != notdef


def advances(text, family, bold, italic, missing=None):
    """-> (advance of each UTF-16 code unit as a fraction of the em, measured: bool).

    `missing`: a set that receives the characters the font has no glyph for; their advances
    come from FALLBACK_FONT_FILES (or stay the .notdef's if none of those has them either)."""
    key = (family, bool(bold), bool(italic))
    if key not in _FONT_CACHE:
        p = _font_file(family, bold, italic) or _font_file(family, False, False)
        _FONT_CACHE[key] = _load_font(p) if p else None
    loaded = _FONT_CACHE[key]
    out = []
    for ch in text:
        if not loaded:
            w = 0.556
        elif _has_glyph(loaded, ch):
            w = loaded[0].getlength(ch) / 2048.0
        else:
            if missing is not None:
                missing.add(ch)
            w = loaded[0].getlength(ch) / 2048.0
            for fp in FALLBACK_FONT_FILES:
                fb = _load_font(fp) if os.path.exists(fp) else None
                if fb and _has_glyph(fb, ch):
                    w = fb[0].getlength(ch) / 2048.0
                    break
        units = len(ch.encode("utf-16-le")) // 2
        out += [w] + [0.0] * (units - 1)
    return out, loaded is not None


def _is_cjk(ch):
    """Same ranges as chemdraw_render._is_cjk (that module imports this one, not the reverse)."""
    o = ord(ch)
    return 0x2E80 <= o <= 0x9FFF or 0xAC00 <= o <= 0xD7AF or 0xF900 <= o <= 0xFAFF or 0xFF00 <= o <= 0xFFEF


# ---------------------------------------------------------------- EMF writer
def _rec(t, payload=b""):
    if len(payload) % 4:
        payload += b"\0" * (4 - len(payload) % 4)
    return struct.pack("<II", t, 8 + len(payload)) + payload


class Emf:
    def __init__(self, width_pt, height_pt):
        self.w_pt, self.h_pt = width_pt, height_pt
        self.recs, self.objs, self.next_handle = [], {}, 1
        self.sel = {"pen": None, "brush": None, "font": None}
        self.text_color = None
        self.polyfill = 2                                   # as set by the header records below
        self.stats = {"text": 0, "rotated_text": 0, "paths": 0, "polygons": 0, "polylines": 0,
                      "brackets": 0, "skipped_empty": 0, "fonts_unmeasured": set(),
                      "cjk_text": 0, "glyphs_not_in_font": {}}
        self.recs += [
            _rec(17, struct.pack("<I", 8)),                                   # SETMAPMODE MM_ANISOTROPIC
            _rec(11, struct.pack("<ii", 25400 // LOG_PER_DEV, 25400 // LOG_PER_DEV)),   # SETVIEWPORTEXTEX
            _rec(9, struct.pack("<ii", 25400, 25400)),                        # SETWINDOWEXTEX
            _rec(12, struct.pack("<ii", 0, 0)),                               # SETVIEWPORTORGEX
            _rec(10, struct.pack("<ii", 0, 0)),                               # SETWINDOWORGEX
            _rec(18, struct.pack("<I", 1)),                                   # SETBKMODE TRANSPARENT
            _rec(19, struct.pack("<I", 2)),                                   # SETPOLYFILLMODE WINDING (SVG nonzero)
            _rec(22, struct.pack("<I", 24)),                                  # SETTEXTALIGN TA_BASELINE | TA_LEFT
        ]

    @staticmethod
    def L(v):
        return int(round(v * LOG_PER_PT))

    # -- objects
    def _obj(self, key, make):
        if key not in self.objs:
            h = self.next_handle
            self.next_handle += 1
            self.recs.append(make(h))
            self.objs[key] = h
        return self.objs[key]

    def _select(self, kind, handle):
        if self.sel[kind] != handle:
            self.recs.append(_rec(37, struct.pack("<I", handle)))
            self.sel[kind] = handle

    def brush(self, color):
        if color is None:
            return self._select("brush", NULL_BRUSH)
        h = self._obj(("brush", color),
                      lambda ih: _rec(39, struct.pack("<IIII", ih, 0, color, 0)))      # CREATEBRUSHINDIRECT
        self._select("brush", h)

    def pen(self, color, width_log):
        if color is None:
            return self._select("pen", NULL_PEN)
        w = max(1, int(round(width_log)))
        style = 0x00010000 | 0x00000200 | 0x00002000        # PS_GEOMETRIC | PS_ENDCAP_FLAT | PS_JOIN_MITER
        h = self._obj(("pen", color, w),
                      lambda ih: _rec(95, struct.pack("<IIIII", ih, 0, 0, 0, 0)       # EXTCREATEPEN
                                      + struct.pack("<IIIIII", style, w, 0, color, 0, 0) + struct.pack("<I", 0)))
        self._select("pen", h)

    def font(self, family, height_log, bold, italic, escapement=0):
        def make(ih):
            lf = struct.pack("<iiiii", -int(height_log), 0, escapement, escapement, 700 if bold else 400)
            lf += struct.pack("<8B", 1 if italic else 0, 0, 0, 0, 0, 0, 0, 0x22)
            lf += family.encode("utf-16-le")[:62].ljust(64, b"\0")
            ext = family.encode("utf-16-le")[:126].ljust(128, b"\0") + b"\0" * 64 + b"\0" * (16 + 4 + 4 + 10 + 2)
            return _rec(82, struct.pack("<I", ih) + lf + ext)                         # EXTCREATEFONTINDIRECTW
        h = self._obj(("font", family, int(height_log), bool(bold), bool(italic), escapement), make)
        self._select("font", h)

    def fill_mode(self, mode):
        """1 = ALTERNATE (SVG evenodd), 2 = WINDING (SVG nonzero); GDI applies it to POLYGON,
        POLYPOLYGON and FILLPATH alike. A record only when the mode changes."""
        if self.polyfill != mode:
            self.recs.append(_rec(19, struct.pack("<I", mode)))                        # SETPOLYFILLMODE
            self.polyfill = mode

    # -- drawing
    @staticmethod
    def _bounds(pts):
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        return struct.pack("<iiii", min(xs), min(ys), max(xs), max(ys))

    def path(self, subs, fill, stroke, stroke_w_pt):
        """subs: parse_path output ALREADY transformed to points. fill/stroke: COLORREF or None."""
        if fill is None and stroke is None:
            return
        L = self.L
        S = []
        for s in subs:
            if not s["segs"]:
                self.stats["skipped_empty"] += 1
                continue
            S.append({"start": (L(s["start"][0]), L(s["start"][1])), "closed": s["closed"],
                      "segs": [(g[0],) + tuple((L(p[0]), L(p[1])) for p in g[1:]) for g in s["segs"]]})
        if not S:
            return
        self.stats["paths"] += 1
        self.brush(fill)
        self.pen(stroke, (stroke_w_pt or 1.0) * LOG_PER_PT)
        straight = all(g[0] == "L" for s in S for g in s["segs"])
        allpts = [s["start"] for s in S] + [p for s in S for g in s["segs"] for p in g[1:]]
        if straight and (fill is None or stroke is None or all(s["closed"] for s in S)):
            polys = [[s["start"]] + [g[1] for g in s["segs"]] for s in S]
            if fill is None and not all(s["closed"] for s in S):
                for s, pts in zip(S, polys):                                           # open stroke
                    if s["closed"]:
                        pts = pts + [pts[0]]
                    self.recs.append(_rec(4, self._bounds(pts) + struct.pack("<I", len(pts))        # POLYLINE
                                          + b"".join(struct.pack("<ii", *p) for p in pts)))
                    self.stats["polylines"] += 1
            elif len(polys) == 1:
                pts = polys[0]
                self.recs.append(_rec(3, self._bounds(pts) + struct.pack("<I", len(pts))            # POLYGON
                                      + b"".join(struct.pack("<ii", *p) for p in pts)))
                self.stats["polygons"] += 1
            else:
                flat = [p for pts in polys for p in pts]
                self.recs.append(_rec(8, self._bounds(flat) + struct.pack("<II", len(polys), len(flat))   # POLYPOLYGON
                                      + b"".join(struct.pack("<I", len(pts)) for pts in polys)
                                      + b"".join(struct.pack("<ii", *p) for p in flat)))
                self.stats["polygons"] += 1
            return
        self.recs.append(_rec(59))                                                     # BEGINPATH
        for s in S:
            self.recs.append(_rec(27, struct.pack("<ii", *s["start"])))                # MOVETOEX
            run_kind, run = None, []

            def flush():
                if not run:
                    return
                t = 6 if run_kind == "L" else 5                                        # POLYLINETO / POLYBEZIERTO
                self.recs.append(_rec(t, self._bounds(run) + struct.pack("<I", len(run))
                                      + b"".join(struct.pack("<ii", *p) for p in run)))
            for g in s["segs"]:
                if g[0] != run_kind:
                    flush()
                    run_kind, run = g[0], []
                run += list(g[1:])
            flush()
            if s["closed"]:
                self.recs.append(_rec(61))                                             # CLOSEFIGURE
        self.recs.append(_rec(60))                                                     # ENDPATH
        kind = 63 if (fill is not None and stroke is not None) else (62 if fill is not None else 64)
        self.recs.append(_rec(kind, self._bounds(allpts)))                             # *PATH
        self.stats["brackets"] += 1

    def text(self, s, x_pt, y_pt, size_pt, family, bold, italic, color, angle_deg=0.0):
        if not s:
            return
        h = self.L(size_pt)
        esc = int(round(-angle_deg * 10)) % 3600        # SVG turns clockwise (y down), GDI counter-clockwise
        self.font(family, h, bold, italic, esc)
        if esc:
            self.stats["rotated_text"] += 1
        if self.text_color != color:
            self.recs.append(_rec(24, struct.pack("<I", color)))                       # SETTEXTCOLOR
            self.text_color = color
        missing = set()
        adv, measured = advances(s, family, bold, italic, missing)
        if not measured:
            self.stats["fonts_unmeasured"].add(family)
        if missing:
            self.stats["glyphs_not_in_font"].setdefault(family, set()).update(missing)
        if any(_is_cjk(c) for c in s):
            self.stats["cjk_text"] += 1
        dx = [int(round(a * h)) for a in adv]
        raw = s.encode("utf-16-le")
        nunits = len(raw) // 2
        x, y = self.L(x_pt), self.L(y_pt)
        bounds = struct.pack("<iiii", x, y - int(0.92 * h), x + sum(dx), y + int(0.22 * h))
        off_string = 8 + 16 + 12 + 40
        pad = (-len(raw)) % 4
        off_dx = off_string + len(raw) + pad
        body = (bounds + struct.pack("<Iff", 1, LOG_PER_DEV / 100.0 * 1.0, LOG_PER_DEV / 100.0 * 1.0)
                + struct.pack("<iiIII", x, y, nunits, off_string, 0)
                + struct.pack("<iiii", 0, 0, 0, 0) + struct.pack("<I", off_dx)
                + raw + b"\0" * pad + struct.pack(f"<{nunits}I", *dx))
        self.recs.append(_rec(84, body))                                               # EXTTEXTOUTW
        self.stats["text"] += 1

    def tobytes(self):
        body = b"".join(self.recs) + _rec(14, struct.pack("<III", 0, 16, 20))           # EOF
        w = int(round(self.w_pt / 72.0 * 2540))          # 0.01 mm == device units
        hgt = int(round(self.h_pt / 72.0 * 2540))
        nbytes = 108 + len(body)
        head = struct.pack("<II", 1, 108)
        head += struct.pack("<iiii", 0, 0, w, hgt)                                     # rclBounds (device)
        head += struct.pack("<iiii", 0, 0, w, hgt)                                     # rclFrame (0.01 mm)
        head += struct.pack("<IIIIHHIII", 0x464D4520, 0x00010000, nbytes, len(self.recs) + 2,
                            self.next_handle, 0, 0, 0, 0)
        head += struct.pack("<ii", 100000, 100000) + struct.pack("<ii", 1000, 1000)    # 100 px per mm
        head += struct.pack("<III", 0, 0, 0) + struct.pack("<II", 1000000, 1000000)
        assert len(head) == 108
        return head + body


# ---------------------------------------------------------------- SVG walk
def _collapse_ws(s):
    return " ".join((s or "").split())


def _svg_size_pt(root):
    def unit(v):
        m = re.match(rf"\s*({_NUM})\s*(px|pt|mm|cm|in|)\s*$", v or "")
        if not m:
            return None
        return float(m.group(1)) * {"": 1, "px": 1, "pt": 1, "mm": 72 / 25.4, "cm": 72 / 2.54, "in": 72}[m.group(2)]
    w, h = unit(root.get("width")), unit(root.get("height"))
    vb = [float(x) for x in re.findall(_NUM, root.get("viewBox") or "")]
    if w is None or h is None:
        if len(vb) != 4:
            raise Unsupported("the <svg> declares neither width/height nor a viewBox")
        w, h = vb[2], vb[3]
    m = IDENT
    if len(vb) == 4 and vb[2] and vb[3]:
        m = mat_mul((w / vb[2], 0, 0, h / vb[3], 0, 0), (1, 0, 0, 1, -vb[0], -vb[1]))
    return w, h, m


_REFUSE_ATTR = ("clip-path", "mask", "filter", "stroke-dasharray", "marker-start", "marker-mid", "marker-end")
_IGNORED_TAGS = ("title", "desc", "metadata")


def _shape_subpaths(tag, e):
    f = lambda k: float(e.get(k, 0) or 0)                                              # noqa: E731
    if tag == "path":
        return parse_path(e.get("d") or "")
    if tag == "line":
        return [{"start": (f("x1"), f("y1")), "segs": [("L", (f("x2"), f("y2")))], "closed": False}]
    if tag in ("polyline", "polygon"):
        v = [float(x) for x in re.findall(_NUM, e.get("points") or "")]
        pts = list(zip(v[0::2], v[1::2]))
        if len(pts) < 2:
            return []
        return [{"start": pts[0], "segs": [("L", p) for p in pts[1:]], "closed": tag == "polygon"}]
    if tag == "rect":
        if f("rx") or f("ry"):
            raise Unsupported("<rect> with rounded corners")
        x, y, w, h = f("x"), f("y"), f("width"), f("height")
        return [{"start": (x, y), "segs": [("L", (x + w, y)), ("L", (x + w, y + h)), ("L", (x, y + h))],
                 "closed": True}]
    if tag in ("circle", "ellipse"):
        cx, cy = f("cx"), f("cy")
        rx, ry = (f("r"), f("r")) if tag == "circle" else (f("rx"), f("ry"))
        segs = [("C", c1, c2, p) for c1, c2, p in
                arc_to_cubics(cx + rx, cy, rx, ry, 0, False, True, cx - rx, cy)
                + arc_to_cubics(cx - rx, cy, rx, ry, 0, False, True, cx + rx, cy)]
        return [{"start": (cx + rx, cy), "segs": segs, "closed": True}]
    raise Unsupported(f"<{tag}>")


def convert(svg_path, emf_path=None):
    """-> (emf bytes, stats). Raises Unsupported rather than drop anything."""
    root = ET.parse(svg_path).getroot()
    if root.tag != SVG_NS + "svg" and root.tag != "svg":
        raise Unsupported(f"root element {root.tag!r} is not <svg>")
    w, h, base = _svg_size_pt(root)
    emf = Emf(w, h)
    inherit_keys = ("fill", "stroke", "stroke-width", "font-family", "font-size", "font-style",
                    "font-weight", "fill-rule", "stroke-linecap", "stroke-linejoin")

    def walk(e, m, inh):
        tag = e.tag.replace(SVG_NS, "")
        if tag in _IGNORED_TAGS:
            return
        st = _style_dict(e)
        for bad in _REFUSE_ATTR:
            if e.get(bad) or st.get(bad):
                raise Unsupported(f"<{tag} {bad}=...>")
        for op in ("opacity", "fill-opacity", "stroke-opacity"):
            v = e.get(op) or st.get(op)
            if v is not None and tag != "svg" and abs(float(v) - 1.0) > 1e-6:
                raise Unsupported(f"<{tag} {op}={v}>")
        if tag != "svg" and e.get("transform"):
            m = mat_mul(m, parse_transform(e.get("transform")))
        if tag in ("svg", "g"):
            child_inh = dict(inh)
            if tag == "g":
                for k in inherit_keys:
                    v = e.get(k) or st.get(k)
                    if v is not None:
                        child_inh[k] = v
            for c in e:
                walk(c, m, child_inh)
            return
        if tag == "defs":
            if len(e):
                raise Unsupported("<defs> with content (gradients, clip paths or symbols)")
            return
        fill_s = _attr(e, inh, "fill", "#000000")
        stroke_s = _attr(e, inh, "stroke", "none")
        for v in (fill_s, stroke_s):
            if v and v.strip().startswith("url("):
                raise Unsupported(f"<{tag}> painted with {v}")
        fill, stroke = parse_color(fill_s), parse_color(stroke_s)
        scale = math.sqrt(abs(m[0] * m[3] - m[1] * m[2]))
        if tag == "text":
            if len(e):
                # name the children it really has: through v45 every refusal said <tspan>, also for a <textPath>
                kids = sorted({c.tag.replace(SVG_NS, "") for c in e})
                raise Unsupported("<text> with child element(s) " + ", ".join(f"<{k}>" for k in kids))
            if (_attr(e, inh, "text-anchor", "start") or "start") != "start":
                raise Unsupported("<text text-anchor> other than start")
            a, b, c, d = m[0], m[1], m[2], m[3]
            # uniform scale + rotation only: a == d and b == -c
            if abs(a - d) > 1e-6 * max(1.0, abs(a)) or abs(b + c) > 1e-6 * max(1.0, abs(a)):
                raise Unsupported(f"<text> under a sheared or non-uniformly scaled transform {m}")
            x, y = mat_apply(m, _length(e.get("x"), 0.0), _length(e.get("y"), 0.0))
            size = _length(_attr(e, inh, "font-size", "10"), 10.0) * scale
            fam = (_attr(e, inh, "font-family", "Arial") or "Arial").split(",")[0].strip().strip("'\"")
            bold = (_attr(e, inh, "font-weight", "normal") or "normal").strip() in ("bold", "bolder", "600", "700", "800", "900")
            italic = (_attr(e, inh, "font-style", "normal") or "normal").strip() in ("italic", "oblique")
            emf.text(_collapse_ws(e.text), x, y, size, fam, bold, italic,
                     fill if fill is not None else 0, math.degrees(math.atan2(b, a)))
            return
        # fill-rule only decides what a FILL covers: an unfilled stroke is the same under either
        # rule. Through v45 this was asked before the fill, so every RDKit MolDraw2DSVG bond
        # (fill:none;fill-rule:evenodd) was refused (seen 2026-12-12 on menthol); a filled
        # even-odd shape (RDKit's wedges) was refused too, though EMF has the same rule (ALTERNATE).
        rule = (_attr(e, inh, "fill-rule", "nonzero") or "nonzero").strip()
        if fill is not None:
            if rule not in ("nonzero", "evenodd"):
                raise Unsupported(f"<{tag} fill-rule={rule}>")
            emf.fill_mode(1 if rule == "evenodd" else 2)
        if stroke is not None:
            if (_attr(e, inh, "stroke-linecap", "butt") or "butt") != "butt":
                raise Unsupported(f"<{tag} stroke-linecap> other than butt")
            if (_attr(e, inh, "stroke-linejoin", "miter") or "miter") != "miter":
                raise Unsupported(f"<{tag} stroke-linejoin> other than miter")
        subs = _shape_subpaths(tag, e)
        for s in subs:
            s["start"] = mat_apply(m, *s["start"])
            s["segs"] = [(g[0],) + tuple(mat_apply(m, *p) for p in g[1:]) for g in s["segs"]]
        emf.path(subs, fill, stroke, _length(_attr(e, inh, "stroke-width", "1"), 1.0) * scale)

    walk(root, base, {})
    data = emf.tobytes()
    stats = dict(emf.stats)
    stats["fonts_unmeasured"] = sorted(stats["fonts_unmeasured"])
    stats["glyphs_not_in_font"] = {k: "".join(sorted(v)) for k, v in sorted(stats["glyphs_not_in_font"].items())}
    stats.update(width_pt=w, height_pt=h, width_mm=w / 72 * 25.4, height_mm=h / 72 * 25.4, bytes=len(data))
    if emf_path:
        with open(emf_path, "wb") as fh:
            fh.write(data)
    return data, stats


# ---------------------------------------------------------------- reading back (the gate)
def emf_records(data):
    off = 0
    while off + 8 <= len(data):
        t, sz = struct.unpack_from("<II", data, off)
        if sz < 8 or sz % 4 or off + sz > len(data):
            raise ValueError(f"malformed record at {off}: type {t}, size {sz}")
        yield t, off, sz
        off += sz
        if t == 14:
            break
    if off != len(data):
        raise ValueError(f"{len(data) - off} byte(s) after the EOF record")


def emf_strings(data):
    out = []
    for t, off, sz in emf_records(data):
        if t == 84:
            n, offs = struct.unpack_from("<II", data, off + 44)
            out.append(data[off + offs:off + offs + 2 * n].decode("utf-16-le"))
    return out


def svg_strings(svg_path):
    root = ET.parse(svg_path).getroot()
    return [t for t in (_collapse_ws(e.text) for e in root.iter() if e.tag.replace(SVG_NS, "") == "text") if t]


def _ink(png_path, size=None):
    from PIL import Image
    im = Image.open(png_path).convert("RGBA")
    im = Image.alpha_composite(Image.new("RGBA", im.size, "white"), im).convert("L")
    if size:
        im = im.resize(size)
    return im


def ink_coverage(png_a, png_b, grow_px=6):
    """(share of a's ink that lies within grow_px of b's ink, and the converse), b resized to a."""
    import numpy as np
    from PIL import Image, ImageFilter
    a = _ink(png_a)
    b = _ink(png_b, a.size)
    A, B = np.asarray(a) < 128, np.asarray(b) < 128

    def grow(m):
        return np.asarray(Image.fromarray((m * 255).astype("uint8")).filter(
            ImageFilter.MaxFilter(2 * grow_px + 1))) > 0
    if not A.sum() or not B.sum():
        return 0.0, 0.0
    return float((A & grow(B)).sum() / A.sum()), float((B & grow(A)).sum() / B.sum())


def render_with_builtin_reader(emf_path, out_png, dpi=300):
    """Draw the EMF with emf2png's built-in reader at `dpi`, whatever the EMF's reference device.

    That reader sizes its canvas as bounds x scale, i.e. it takes the header's bounds for 96-dpi
    pixels. This writer's device unit is 0.01 mm, so `--dpi 300` there would ask for a canvas 26x
    too large each way (measured: 6.1e9 pixels for a 605 x 833 pt figure). The scale is derived
    from the header's own device size instead."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import emf2png
    data = open(emf_path, "rb").read()
    dev_x, _ = struct.unpack_from("<ii", data, 72)
    mm_x, _ = struct.unpack_from("<ii", data, 80)
    px_per_mm = dev_x / float(mm_x) if mm_x else 96 / 25.4
    emf2png.backend_builtin(emf_path, out_png, (dpi / 25.4) / px_per_mm, None)
    return out_png


def emf_problems(emf_path, svg_path, png=None, min_cover=0.985):
    """-> list of reasons the EMF is not the SVG ([] == it is).

    1. the file is one well-formed chain of records ending in EOF, and the header's byte and
       record counts are the file's;
    2. its text records are the SVG's <text> strings, as a multiset -- the reason to ship EMF;
    3. the frame is the SVG's size (0.02 mm);
    4. with `png` (ChemDraw's own PNG of the same drawing): the EMF, drawn by emf2png's
       built-in reader -- written separately from this writer -- puts ink where the PNG has
       it and nowhere else (each direction >= min_cover, 6 px slack at the PNG's resolution).
    """
    from collections import Counter
    bad = []
    data = open(emf_path, "rb").read()
    try:
        recs = list(emf_records(data))
    except ValueError as ex:
        return [f"not a well-formed EMF: {ex}"]
    if not recs or recs[0][0] != 1 or data[40:44] != b" EMF":
        return ["no EMF header"]
    nbytes, nrec = struct.unpack_from("<II", data, 48)
    if nbytes != len(data) or nrec != len(recs):
        bad.append(f"header says {nbytes} bytes / {nrec} records, the file has {len(data)} / {len(recs)}")
    want, have = Counter(svg_strings(svg_path)), Counter(emf_strings(data))
    if want != have:
        miss = list((want - have).items())[:8]
        extra = list((have - want).items())[:8]
        bad.append(f"text records differ from the SVG's <text>: {sum(want.values())} wanted, "
                   f"{sum(have.values())} written; missing {miss}, extra {extra}")
    w, h, _ = _svg_size_pt(ET.parse(svg_path).getroot())
    fl, ft, fr, fb = struct.unpack_from("<iiii", data, 24)
    fw, fh = (fr - fl) / 100.0, (fb - ft) / 100.0
    if abs(fw - w / 72 * 25.4) > 0.02 or abs(fh - h / 72 * 25.4) > 0.02:
        bad.append(f"frame {fw:.2f} x {fh:.2f} mm, SVG {w / 72 * 25.4:.2f} x {h / 72 * 25.4:.2f} mm")
    if png:
        import tempfile
        tmp = tempfile.mkdtemp(prefix="svg2emf_gate_")
        try:
            out = os.path.join(tmp, "emf.png")
            render_with_builtin_reader(emf_path, out, 300)
            a, b = ink_coverage(png, out)
            if a < min_cover or b < min_cover:
                bad.append(f"drawn by a separate EMF reader, the EMF covers {a:.4f} of the PNG's ink and "
                           f"{b:.4f} of its own ink lies on the PNG's (both must be >= {min_cover})")
        finally:
            import shutil
            shutil.rmtree(tmp, ignore_errors=True)
    return bad


# ---------------------------------------------------------------- selftest / CLI
_FIXTURE = ('<svg width="100px" height="50px" viewBox="0 0 100 50" xmlns="http://www.w3.org/2000/svg">'
            '<path stroke="none" fill="#000000" transform="matrix(0.05 0 0 0.05 0 0)" '
            'd="M 200 200 L 800 200 L 800 800 L 200 800 Z"/>'
            '<path stroke="#000000" fill="none" stroke-width="12" transform="matrix(0.05 0 0 0.05 0 0)" '
            'd="M 1000 800 A 300 300 0 0 1 1600 800"/>'
            '<path stroke="none" fill="#990000" transform="matrix(0.05 0 0 0.05 0 0)" '
            'd="M 1700 200 C 1900 200 1900 600 1700 600 Z"/>'
            '<text x="0" y="0" stroke="none" fill="#000000" transform="matrix(0.05 0 0 0.05 55 45)" '
            'font-style="normal" font-weight="normal" font-size="200px" font-family="Arial" >\nNH</text>'
            '<text x="0" y="0" stroke="none" fill="#000000" transform="matrix(0.05 0 0 0.05 70 47)" '
            'font-style="italic" font-weight="bold" font-size="150px" font-family="Arial" >\n2</text>'
            '</svg>')


_FIXTURE_ROT = ('<svg width="120px" height="120px" viewBox="0 0 120 120" xmlns="http://www.w3.org/2000/svg">'
                '<text x="0" y="0" fill="#000000" transform="matrix(0.05 0 0 0.05 64 56)" font-size="200px" '
                'font-family="Arial">East</text>'
                '<text x="0" y="0" fill="#000000" transform="matrix(0 -0.05 0.05 0 56 56)" font-size="200px" '
                'font-family="Arial">Up</text>'
                '<text x="0" y="0" fill="#000000" transform="matrix(0 0.05 -0.05 0 64 64)" font-size="200px" '
                'font-family="Arial">Down</text></svg>')


# a square with a reversed square inside (straight: POLYPOLYGON) and a ring of two circles, the
# inner one reversed (curved: path bracket) -- holes under the nonzero rule, as in a glyph 'O';
# then a square with an inner square drawn the same way round, under evenodd (a hole) and
# under nonzero (none)
_FIXTURE_HOLES = ('<svg width="400px" height="100px" viewBox="0 0 400 100" xmlns="http://www.w3.org/2000/svg">'
                  '<path fill="#000000" stroke="none" d="M 10 10 L 90 10 L 90 90 L 10 90 Z '
                  'M 30 30 L 30 70 L 70 70 L 70 30 Z"/>'
                  '<path fill="#000000" stroke="none" d="M 190 50 A 40 40 0 0 1 110 50 A 40 40 0 0 1 190 50 Z '
                  'M 170 50 A 20 20 0 0 0 130 50 A 20 20 0 0 0 170 50 Z"/>'
                  '<path style="fill:#000000;fill-rule:evenodd;stroke:none" d="M 210 10 L 290 10 L 290 90 L 210 90 Z '
                  'M 230 30 L 270 30 L 270 70 L 230 70 Z"/>'
                  '<path fill="#000000" stroke="none" d="M 310 10 L 390 10 L 390 90 L 310 90 Z '
                  'M 330 30 L 370 30 L 370 70 L 330 70 Z"/></svg>')

_FIXTURE_EVENODD_STROKE = ('<svg width="100px" height="50px" viewBox="0 0 100 50" xmlns="http://www.w3.org/2000/svg">'
                           '<path d="M 10 25 L 90 25 L 90 40" style="fill:none;fill-rule:evenodd;stroke:#000000;'
                           'stroke-width:2px;stroke-linecap:butt;stroke-linejoin:miter"/></svg>')

_FIXTURE_CJK = ('<svg width="200px" height="60px" viewBox="0 0 200 60" xmlns="http://www.w3.org/2000/svg">'
                '<text x="10" y="30" font-family="Arial" font-size="10px" fill="#000000">図1 酵素</text></svg>')


def selftest():
    import shutil
    import tempfile
    fails, n = [], 0
    d = tempfile.mkdtemp(prefix="svg2emf_st_")
    try:
        svg, emf = os.path.join(d, "f.svg"), os.path.join(d, "f.emf")
        open(svg, "w", encoding="utf-8").write(_FIXTURE)
        data, st = convert(svg, emf)
        n += 1
        if emf_problems(emf, svg):
            fails.append(f"1: the fixture's own EMF was refused: {emf_problems(emf, svg)}")
        n += 1
        if emf_strings(data) != ["NH", "2"] or st["text"] != 2:
            fails.append(f"2: text records {emf_strings(data)}, expected ['NH', '2']")
        n += 1
        fr = struct.unpack_from("<iiii", data, 24)
        if fr != (0, 0, 3528, 1764):
            fails.append(f"3: frame {fr}, expected 100 x 50 pt = (0, 0, 3528, 1764) in 0.01 mm")
        n += 1
        kinds = [t for t, _, _ in emf_records(data)]
        if kinds.count(3) != 1 or kinds.count(59) != 2 or kinds.count(64) != 1 or kinds.count(62) != 1:
            fails.append(f"4: square -> POLYGON, arc -> stroked bracket, bezier -> filled bracket; got "
                         f"POLYGON {kinds.count(3)}, BEGINPATH {kinds.count(59)}, STROKEPATH {kinds.count(64)}, "
                         f"FILLPATH {kinds.count(62)}")
        # 5: the arc is a half circle of radius 15 pt through (50,40)->(80,40): its top is at y = 25 pt
        n += 1
        segs = parse_path("M 1000 800 A 300 300 0 0 1 1600 800")[0]["segs"]
        top = min(min(p[1] for p in g[1:]) for g in segs)
        if abs(segs[-1][-1][0] - 1600) > 1e-6 or abs(segs[-1][-1][1] - 800) > 1e-6 or abs(top - 500) > 1e-6:
            fails.append(f"5: arc ends at {segs[-1][-1]} (want 1600, 800) and peaks at y={top} (want 500)")
        # 6-8: what it cannot draw is a refusal, not a thinner figure
        for i, (label, bad_svg) in enumerate([
                ("a dashed stroke", _FIXTURE.replace('stroke-width="12"', 'stroke-width="12" stroke-dasharray="4 2"')),
                ("an <image>", _FIXTURE.replace("</svg>", '<image width="5" height="5"/></svg>')),
                ("a half-transparent fill", _FIXTURE.replace('fill="#990000"', 'fill="#990000" fill-opacity="0.5"'))]):
            n += 1
            p = os.path.join(d, f"bad{i}.svg")
            open(p, "w", encoding="utf-8").write(bad_svg)
            try:
                convert(p)
                fails.append(f"{6 + i}: {label} was converted instead of refused")
            except Unsupported:
                pass
        # 8b (v45b): a <text> with a child is refused naming the child it HAS -- through v45 the message said
        # <tspan> for a <textPath> too. The <tspan> spelling is the control.
        n += 1
        said = {}
        for kid in ("textPath", "tspan"):
            p = os.path.join(d, f"kid-{kid}.svg")
            open(p, "w", encoding="utf-8").write(_FIXTURE.replace(">\nNH</text>", f"><{kid}>NH</{kid}></text>"))
            try:
                convert(p)
                said[kid] = "converted"
            except Unsupported as ex:
                said[kid] = str(ex)
        if "<textPath>" not in said["textPath"] or "tspan" in said["textPath"] or "<tspan>" not in said["tspan"]:
            fails.append(f"8b: a <text> child named wrongly in the refusal: {said}")
        # 9-10: the gate fails when a label is lost or the frame is wrong (mutations of the product)
        n += 1
        lost = os.path.join(d, "lost.emf")
        d2, _ = convert(svg)
        cut = bytearray(d2)
        for t, off, sz in emf_records(d2):
            if t == 84:
                del cut[off:off + sz]
                struct.pack_into("<I", cut, 48, len(cut))
                struct.pack_into("<I", cut, 52, struct.unpack_from("<I", cut, 52)[0] - 1)
                break
        open(lost, "wb").write(bytes(cut))
        if not any("text records differ" in x for x in emf_problems(lost, svg)):
            fails.append(f"9: an EMF with one label removed passed: {emf_problems(lost, svg)}")
        n += 1
        short = bytearray(d2)
        struct.pack_into("<i", short, 36, 1000)
        open(lost, "wb").write(bytes(short))
        if not any("frame" in x for x in emf_problems(lost, svg)):
            fails.append("10: an EMF with a short frame passed")
        # 11-12: drawn by the separately written reader, the ink is where the SVG put it
        try:
            import numpy as np
            png = os.path.join(d, "f.png")
            render_with_builtin_reader(emf, png, 300)
            im = np.asarray(_ink(png)) < 128
            H, W = im.shape
            k = W / 100.0                                   # px per pt

            def frac(x0, y0, x1, y1):
                return im[int(y0 * k):int(y1 * k), int(x0 * k):int(x1 * k)].mean()
            n += 1
            if abs(W / H - 2.0) > 0.03:
                fails.append(f"11: rendered {W} x {H}, expected a 2:1 picture")
            n += 1
            if frac(12, 12, 38, 38) < 0.97 or frac(42, 12, 48, 38) > 0.02:
                fails.append(f"12: the 30 pt square (10..40) is {frac(12, 12, 38, 38):.2f} inked and the gap "
                             f"right of it {frac(42, 12, 48, 38):.2f}")
            n += 1                                          # mutation: an empty EMF must not pass the ink gate
            empty = os.path.join(d, "empty.emf")
            open(empty, "wb").write(Emf(100, 50).tobytes())
            if not any("ink" in x for x in emf_problems(empty, svg, png=png)) :
                fails.append("13: an EMF with nothing drawn passed the ink comparison")
            # 14: a label turned 90 deg either way lands on its own side of its reference point.
            # "Up" reads upward from (60, 60) with its glyphs left of the baseline; "Down" reads
            # downward with them right of it; nothing is ever in the lower-left quarter. (The
            # reader used here pasted every rotated string above its reference point until
            # 2026-12-08; LibreOffice drew this same EMF as stated.)
            n += 1
            rsvg, remf, rpng = os.path.join(d, "r.svg"), os.path.join(d, "r.emf"), os.path.join(d, "r.png")
            open(rsvg, "w", encoding="utf-8").write(_FIXTURE_ROT)
            _, rst = convert(rsvg, remf)
            render_with_builtin_reader(remf, rpng, 300)
            im = np.asarray(_ink(rpng)) < 128
            c = im.shape[0] // 2
            nw, ne, sw, se = im[:c, :c].sum(), im[:c, c:].sum(), im[c:, :c].sum(), im[c:, c:].sum()
            tot = float(im.sum()) or 1.0
            if rst["rotated_text"] != 2 or emf_problems(remf, rsvg) or min(nw, ne, se) / tot < 0.15 or sw / tot > 0.02:
                fails.append(f"14: rotated labels: {rst['rotated_text']} rotated (want 2), ink share NW/NE/SW/SE = "
                             f"{nw / tot:.2f}/{ne / tot:.2f}/{sw / tot:.2f}/{se / tot:.2f} "
                             f"(want Up in NW, East in NE, Down in SE, nothing in SW)")
            # 16: a fill with a hole -- straight (POLYPOLYGON) and curved (path bracket) -- is drawn
            # by the separate reader with the hole empty (the counter of an 'O' glyph outline).
            # Through v45 the reader filled each subpath on its own and both holes came out solid.
            # The inner square drawn the SAME way round: a hole under evenodd, none under nonzero.
            n += 1
            hsvg, hemf, hpng = os.path.join(d, "h.svg"), os.path.join(d, "h.emf"), os.path.join(d, "h.png")
            open(hsvg, "w", encoding="utf-8").write(_FIXTURE_HOLES)
            try:
                convert(hsvg, hemf)
                render_with_builtin_reader(hemf, hpng, 150)
                im = np.asarray(_ink(hpng)) < 128
            except Unsupported as ex:
                im = np.zeros((100, 400), bool)
                fails.append(f"16: the fixture with holes was refused: {ex}")
            k = im.shape[1] / 400.0                         # px per pt
            px = {name: bool(im[int(y * k), int(x * k)]) for name, (x, y) in
                  (("square hole", (50, 50)), ("square ring", (20, 50)), ("ring hole", (150, 50)),
                   ("ring band", (180, 50)), ("evenodd hole", (250, 50)), ("evenodd ring", (220, 50)),
                   ("nonzero same-way centre", (350, 50)))}
            want16 = {"square hole": False, "square ring": True, "ring hole": False, "ring band": True,
                      "evenodd hole": False, "evenodd ring": True, "nonzero same-way centre": True}
            if px != want16:
                fails.append(f"16: fills with holes, inked? {px} (want {want16})")
        except ImportError as ex:
            print(f"  [SKIP] render cases 11-14, 16 not run ({ex})")
        # 15: fill-rule is a property of the fill: a stroked, unfilled path with fill-rule:evenodd
        # (every RDKit bond) converts with no fill-mode record; a FILLED even-odd shape is written
        # under SETPOLYFILLMODE ALTERNATE and the next nonzero fill goes back to WINDING (what the
        # reader makes of that: case 16); a fill-rule value SVG does not define is refused.
        n += 1
        esvg = os.path.join(d, "eo.svg")
        open(esvg, "w", encoding="utf-8").write(_FIXTURE_EVENODD_STROKE)
        try:
            edata, _ = convert(esvg)
            modes = [struct.unpack_from("<I", edata, off + 8)[0] for t, off, _ in emf_records(edata) if t == 19]
            if modes != [2]:
                fails.append(f"15: the unfilled stroke wrote fill modes {modes}, want only the header's [2]")
        except Unsupported as ex:
            fails.append(f"15: an unfilled stroke with fill-rule:evenodd was refused: {ex}")
        h15 = os.path.join(d, "h15.svg")
        open(h15, "w", encoding="utf-8").write(_FIXTURE_HOLES)
        try:
            hdata, _ = convert(h15)
        except Unsupported as ex:
            hdata = None
            fails.append(f"15: a filled path with fill-rule:evenodd was refused: {ex}")
        if hdata is not None:
            seq = [(t, struct.unpack_from("<I", hdata, off + 8)[0] if t == 19 else None)
                   for t, off, _ in emf_records(hdata) if t in (19, 3, 8, 62)]
            if seq != [(19, 2), (8, None), (62, None), (19, 1), (8, None), (19, 2), (8, None)]:
                fails.append(f"15: fill modes around the four fills {seq}, want WINDING, ALTERNATE for the "
                             "even-odd square only, then WINDING again")
        open(esvg, "w", encoding="utf-8").write(_FIXTURE_EVENODD_STROKE.replace("fill:none", "fill:#000000")
                                                .replace("fill-rule:evenodd", "fill-rule:sideways"))
        try:
            convert(esvg)
            fails.append("15: a filled path with fill-rule:sideways was converted instead of refused")
        except Unsupported:
            pass
        # 17: a CJK label is counted and warned about; the characters Arial lacks are named, and
        # their advances are not Arial's 0.75 em missing-glyph box (1 em from a fallback font).
        n += 1
        csvg = os.path.join(d, "cjk.svg")
        open(csvg, "w", encoding="utf-8").write(_FIXTURE_CJK)
        cdata, cst = convert(csvg)
        dx = []
        for t, off, sz in emf_records(cdata):
            if t == 84:
                nu, = struct.unpack_from("<I", cdata, off + 44)
                odx, = struct.unpack_from("<I", cdata, off + 72)
                dx = [v / (10 * LOG_PER_PT) for v in struct.unpack_from(f"<{nu}I", cdata, off + odx)]
        warns = text_warnings(cst)
        fb = any(os.path.exists(p) for p in FALLBACK_FONT_FILES)
        # Glyph coverage and advances are read with PIL; under an interpreter without it (the
        # pre-commit guard's bare python3) only the count and the warning can be checked.
        try:
            import PIL  # noqa: F401
            glyphs = True
        except ImportError:
            glyphs = False
            print("  [SKIP] 17: glyph coverage and advances not checked (No module named 'PIL')")
        if (cst["cjk_text"] != 1 or not any("CJK" in w for w in warns)
                or (glyphs and "Arial" not in cst["fonts_unmeasured"]
                    and ("図" not in cst["glyphs_not_in_font"].get("Arial", "")
                         or "1" in cst["glyphs_not_in_font"].get("Arial", "")
                         or abs(dx[1] - 0.556) > 0.005
                         or (fb and abs(dx[0] - 1.0) > 0.01)))):
            fails.append(f"17: CJK label: counted {cst['cjk_text']} (want 1), not in font "
                         f"{cst['glyphs_not_in_font']}, advances {[round(v, 3) for v in dx]} em "
                         f"(want 1.0 for the CJK characters when a fallback font exists, 0.556 for '1'), "
                         f"warnings {len(warns)}")
        n += 1                                              # and a Latin-only drawing warns of nothing
        if text_warnings(st) or st["cjk_text"] or st["glyphs_not_in_font"]:
            fails.append(f"17b: the Latin fixture got warnings {text_warnings(st)}")
    finally:
        shutil.rmtree(d, ignore_errors=True)
    for f in fails:
        print("  [FAIL]", f)
    if fails:
        print(f"SELFTEST FAILED — {len(fails)} of {n}")
        return 1
    print(f"SELFTEST OK — {n}/{n} (incl. 8 refusals/mutations)")
    return 0


CJK_HINT = ("No EMF reader tried here draws CJK labels right: on this writer's EMF of a ChemDraw caption, "
            "emf2png drew empty boxes and LibreOffice (headless, to PDF) nothing in their place "
            "(2026-12-12); through the PDF route PowerPoint for Mac put two characters on top of each "
            "other (2026-12-08). Look at the slide before it ships, or leave the CJK caption out of the "
            "drawing and type it in PowerPoint.")


def text_warnings(st, png_given=False):
    """-> the warnings the CLI prints for `convert`'s stats (CJK labels, glyphs the font lacks)."""
    out = []
    if st.get("cjk_text"):
        out.append(f"WARNING: {st['cjk_text']} text record(s) hold CJK characters. "
                   + ("" if png_given else "Without --png nothing compared this EMF's drawing with the SVG's. ")
                   + CJK_HINT)
    for fam, chars in (st.get("glyphs_not_in_font") or {}).items():
        out.append(f"WARNING: font {fam!r} has no glyph for {chars!r}: a reader draws them in another font or "
                   "as boxes. Their advances come from the first of "
                   + (", ".join(os.path.basename(p) for p in FALLBACK_FONT_FILES if os.path.exists(p)) or "(none found)")
                   + " that has them, else from the named font's missing-glyph box.")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--in", dest="inp")
    ap.add_argument("--out")
    ap.add_argument("--png", help="ChemDraw's PNG of the same drawing, as ChemDraw cropped it (chemdraw_render.py "
                                  "--no-pad: since v47 a PNG's canvas is padded by default, and a padded canvas does "
                                  "not line up with the SVG's frame): adds the ink comparison to the gate")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    if not a.inp or not a.out:
        sys.exit("--in SVG and --out EMF are required")
    try:
        _, st = convert(a.inp, a.out)
    except Unsupported as ex:
        sys.exit(f"ERROR: the SVG uses something svg2emf does not reproduce: {ex}. Nothing written.")
    problems = emf_problems(a.out, a.inp, png=a.png)
    if problems:
        os.remove(a.out)
        sys.exit("ERROR: the EMF is not the SVG; not shipping it:\n  - " + "\n  - ".join(problems)
                 + (f"\n  ({st['cjk_text']} label(s) hold CJK characters. {CJK_HINT})" if st.get("cjk_text") else ""))
    print(f"wrote {a.out}  ({st['bytes']} bytes, EMF, {st['text']} text records, {st['paths']} shapes: "
          f"{st['polygons']} polygon / {st['polylines']} polyline / {st['brackets']} path records, "
          f"{st['width_mm']:.2f} x {st['height_mm']:.2f} mm)")
    if st["rotated_text"]:
        print(f"  {st['rotated_text']} rotated label(s): written with the font's escapement (a three-label fixture "
              "was drawn the same by PowerPoint for Mac, LibreOffice and emf2png, 2026-12-08; no real ChemDraw "
              "figure with a rotated label has been through this yet)")
    if st["fonts_unmeasured"]:
        print(f"  WARNING: no font file found for {st['fonts_unmeasured']}; glyph advances are estimates")
    sys.stdout.flush()                                  # the warnings follow the "wrote" line
    for w in text_warnings(st, png_given=bool(a.png)):
        sys.stderr.write(w + "\n")


if __name__ == "__main__":
    main()
