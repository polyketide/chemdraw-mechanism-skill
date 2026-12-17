#!/usr/bin/env python3
"""emf2png — local EMF/WMF -> PNG rasterizer for chem-structure-studio. Offline.

Why this exists: libreoffice / inkscape / imagemagick are often absent on the
host, so an embedded `.emf`/`.wmf` (the format ChemDraw and Word use for vector
chemistry art) cannot be rendered for a pixel-level fidelity comparison or to
diagnose the "Word-EMF blank box" submission bug. This tool rasterizes one
locally, with NO new dependencies.

Backend priority (highest fidelity first; auto-detected):
  1. inkscape                       (true vector; best)
  2. libreoffice / soffice headless (true vector; very good)
  3. ImageMagick (magick/convert)   (delegates; good when a delegate exists)
  4. built-in pure-python parser    (vector LINE-ART subset; flagged APPROXIMATE)

The built-in path is a from-scratch interpreter for the GDI record subset that
ChemDraw/Office actually emit (paths, poly{line,gon,bezier}{,16}, MoveTo/LineTo,
world transform + map mode, pens/brushes/fonts, ExtTextOut). It is honest about
its limits: no clipping, no EMF+ (GDI+) records, approximate text metrics, no
embedded-raster (BitBlt/StretchDIBits) blits. For exact fidelity install one of
the vector backends (see `references/offline-toolchain.md`).

Usage:
  python emf2png.py --in fig.emf --out fig.png [--scale 2.0 | --dpi 300]
                    [--backend auto|builtin|inkscape|soffice|magick] [--bg white|transparent]
  python emf2png.py --in fig.emf --info        # header + record-type histogram, no render
  python emf2png.py --selftest                 # synthesize a tiny EMF, render via builtin, assert non-blank
"""
import argparse, math, os, shutil, struct, subprocess, sys, tempfile

# ---------------------------------------------------------------------------
# EMF record type ids (the subset we care about)
# ---------------------------------------------------------------------------
(HEADER, POLYBEZIER, POLYGON, POLYLINE, POLYBEZIERTO, POLYLINETO, POLYPOLYLINE,
 POLYPOLYGON, SETWINDOWEXTEX, SETWINDOWORGEX, SETVIEWPORTEXTEX, SETVIEWPORTORGEX,
 SETBRUSHORGEX, EOF, SETMAPMODE) = (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 17)
(SETBKMODE, SETPOLYFILLMODE, SETROP2, SETTEXTALIGN, SETTEXTCOLOR, SETBKCOLOR,
 MOVETOEX) = (18, 19, 20, 22, 24, 25, 27)
(SAVEDC, RESTOREDC, SETWORLDTRANSFORM, MODIFYWORLDTRANSFORM, SELECTOBJECT,
 CREATEPEN, CREATEBRUSHINDIRECT, DELETEOBJECT) = (33, 34, 35, 36, 37, 38, 39, 40)
ELLIPSE, RECTANGLE, LINETO = 42, 43, 54
(SETMITERLIMIT, BEGINPATH, ENDPATH, CLOSEFIGURE, FILLPATH, STROKEANDFILLPATH,
 STROKEPATH, SELECTCLIPPATH) = (58, 59, 60, 61, 62, 63, 64, 67)
GDICOMMENT, BITBLT, STRETCHDIBITS = 70, 76, 81
(EXTCREATEFONTINDIRECTW, EXTTEXTOUTA, EXTTEXTOUTW) = (82, 83, 84)
(POLYBEZIER16, POLYGON16, POLYLINE16, POLYBEZIERTO16, POLYLINETO16,
 POLYPOLYLINE16, POLYPOLYGON16, EXTCREATEPEN) = (85, 86, 87, 88, 89, 90, 91, 95)

EMR_NAMES = {v: k for k, v in dict(
    HEADER=1, POLYBEZIER=2, POLYGON=3, POLYLINE=4, POLYBEZIERTO=5, POLYLINETO=6,
    POLYPOLYLINE=7, POLYPOLYGON=8, SETWINDOWEXTEX=9, SETWINDOWORGEX=10,
    SETVIEWPORTEXTEX=11, SETVIEWPORTORGEX=12, SETBRUSHORGEX=13, EOF=14, SETMAPMODE=17,
    SETBKMODE=18, SETPOLYFILLMODE=19, SETROP2=20, SETTEXTALIGN=22, SETTEXTCOLOR=24,
    SETBKCOLOR=25, MOVETOEX=27, SAVEDC=33, RESTOREDC=34, SETWORLDTRANSFORM=35,
    MODIFYWORLDTRANSFORM=36, SELECTOBJECT=37, CREATEPEN=38, CREATEBRUSHINDIRECT=39,
    DELETEOBJECT=40, ELLIPSE=42, RECTANGLE=43, LINETO=54, SETMITERLIMIT=58,
    BEGINPATH=59, ENDPATH=60, CLOSEFIGURE=61, FILLPATH=62, STROKEANDFILLPATH=63,
    STROKEPATH=64, SELECTCLIPPATH=67, GDICOMMENT=70, BITBLT=76, STRETCHDIBITS=81,
    EXTCREATEFONTINDIRECTW=82, EXTTEXTOUTA=83, EXTTEXTOUTW=84, POLYBEZIER16=85,
    POLYGON16=86, POLYLINE16=87, POLYBEZIERTO16=88, POLYLINETO16=89,
    POLYPOLYLINE16=90, POLYPOLYGON16=91, EXTCREATEPEN=95).items()}

# stock object handles are OR'd with 0x80000000
STOCK = 0x80000000
WHITE_BRUSH, NULL_BRUSH, BLACK_PEN, NULL_PEN = 0, 5, 7, 8


def _u32(b, o):  return struct.unpack_from('<I', b, o)[0]
def _i32(b, o):  return struct.unpack_from('<i', b, o)[0]
def _f32(b, o):  return struct.unpack_from('<f', b, o)[0]


def _color(cref):
    """COLORREF 0x00BBGGRR -> (r,g,b)."""
    return (cref & 0xFF, (cref >> 8) & 0xFF, (cref >> 16) & 0xFF)


def iter_records(data):
    """Yield (iType, payload_bytes) for each EMF record."""
    off, n = 0, len(data)
    while off + 8 <= n:
        iType, nSize = struct.unpack_from('<II', data, off)
        if nSize < 8 or off + nSize > n:
            break
        yield iType, data[off + 8:off + nSize]
        off += nSize
        if iType == EOF:
            break


def read_header(data):
    """Parse ENHMETAHEADER -> dict with bounds, frame, device, records."""
    if data[0:4] != b'\x01\x00\x00\x00':
        raise ValueError("not an EMF (bad signature)")
    b = struct.unpack_from('<4i', data, 8)         # rclBounds l,t,r,b (device px)
    f = struct.unpack_from('<4i', data, 24)        # rclFrame  l,t,r,b (0.01 mm)
    nBytes, nRecords = struct.unpack_from('<II', data, 48)
    dev = struct.unpack_from('<2i', data, 72)      # szlDevice (px)
    mm = struct.unpack_from('<2i', data, 80)       # szlMillimeters
    return {"bounds": b, "frame": f, "records": nRecords, "device": dev, "mm": mm}


def histogram(data):
    import collections
    c = collections.Counter()
    for t, _ in iter_records(data):
        c[t] += 1
    return c


# ---------------------------------------------------------------------------
# Built-in renderer (vector line-art subset)
# ---------------------------------------------------------------------------
class _GState:
    __slots__ = ("world", "mapmode", "winorg", "winext", "vporg", "vpext",
                 "pen", "brush", "font", "textcolor", "textalign", "cur", "polyfill")

    def __init__(self):
        self.world = (1.0, 0.0, 0.0, 1.0, 0.0, 0.0)   # m11,m12,m21,m22,dx,dy
        self.mapmode = 1                              # MM_TEXT
        self.winorg = (0, 0); self.winext = (1, 1)
        self.vporg = (0, 0); self.vpext = (1, 1)
        self.pen = {"color": (0, 0, 0), "width": 1, "style": 0}
        self.brush = {"color": (0, 0, 0), "style": 1}  # style 1 = BS_NULL by default
        self.font = {"height": 12, "face": "Arial", "weight": 400,
                     "italic": False, "escapement": 0}
        self.textcolor = (0, 0, 0)
        self.textalign = 0
        self.cur = (0, 0)
        self.polyfill = 1                             # ALTERNATE (even-odd): GDI's default

    def copy(self):
        g = _GState()
        for s in self.__slots__:
            setattr(g, s, getattr(self, s))
        return g


def _font_path(face, bold, italic):
    face = (face or "").lower()
    sup = "/System/Library/Fonts/Supplemental/"
    cands = []
    if any(c in face for c in ("times", "serif", "georgia")):
        cands = [sup + ("Times New Roman Bold.ttf" if bold else "Times New Roman.ttf"),
                 "/System/Library/Fonts/Times.ttc"]
    elif "symbol" in face:
        cands = [sup + "Symbol.ttf", sup + "Arial Unicode.ttf"]
    else:  # Arial / Helvetica / sans / ChemDraw default
        if bold:
            cands = [sup + "Arial Bold.ttf"]
        else:
            cands = [sup + "Arial.ttf"]
    cands += [sup + "Arial Unicode.ttf", sup + "Arial.ttf",
              "/System/Library/Fonts/Helvetica.ttc",
              "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
              "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
              "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"]
    return cands


class EMFRenderer:
    def __init__(self, data, scale=2.0, bg="white"):
        from PIL import Image, ImageDraw
        self.Image, self.ImageDraw = Image, ImageDraw
        self.data = data
        self.hdr = read_header(data)
        self.scale = scale
        l, t, r, btm = self.hdr["bounds"]
        # guard degenerate bounds
        self.bl, self.bt = l, t
        self.dev_w = max(1, r - l)
        self.dev_h = max(1, btm - t)
        self.W = max(1, int(round(self.dev_w * scale)))
        self.H = max(1, int(round(self.dev_h * scale)))
        fill = (255, 255, 255, 0) if bg == "transparent" else (255, 255, 255, 255)
        self.img = Image.new("RGBA", (self.W, self.H), fill)
        self.draw = ImageDraw.Draw(self.img)
        self.g = _GState()
        self.stack = []
        self.objs = {}          # handle index -> ("pen"/"brush"/"font", dict)
        self.path = None        # None or list[list[(x,y)] device-space subpaths]
        self.warn = set()
        self._fontcache = {}

    # ---- coordinate transform: logical -> canvas ----
    def _to_dev(self, x, y):
        m11, m12, m21, m22, dx, dy = self.g.world
        wx = m11 * x + m21 * y + dx
        wy = m12 * x + m22 * y + dy
        wox, woy = self.g.winorg; wex, wey = self.g.winext
        vox, voy = self.g.vporg; vex, vey = self.g.vpext
        if self.g.mapmode in (7, 8) and wex and wey:   # ANISOTROPIC/ISOTROPIC
            sx = vex / wex; sy = vey / wey
        else:
            sx = sy = 1.0
        Dx = (wx - wox) * sx + vox
        Dy = (wy - woy) * sy + voy
        return ((Dx - self.bl) * self.scale, (Dy - self.bt) * self.scale)

    def _lin_scale(self):
        # magnitude of the composed linear map, for pen widths & font sizes
        m11, m12, m21, m22, _, _ = self.g.world
        wex, wey = self.g.winext; vex, vey = self.g.vpext
        sx = sy = 1.0
        if self.g.mapmode in (7, 8) and wex and wey:
            sx = abs(vex / wex); sy = abs(vey / wey)
        det = abs((m11 * m22 - m12 * m21))
        return math.sqrt(det if det else 1.0) * math.sqrt(abs(sx * sy)) * self.scale

    # ---- object table ----
    def _select(self, h):
        if h & STOCK:
            sid = h & 0x7FFFFFFF
            if sid in (WHITE_BRUSH,):
                self.g.brush = {"color": (255, 255, 255), "style": 0}
            elif sid == NULL_BRUSH:
                self.g.brush = {"color": (0, 0, 0), "style": 1}
            elif sid == NULL_PEN:
                self.g.pen = {"color": (0, 0, 0), "width": 0, "style": 5}
            elif sid in (BLACK_PEN,):
                self.g.pen = {"color": (0, 0, 0), "width": 1, "style": 0}
            return
        o = self.objs.get(h)
        if not o:
            return
        kind, val = o
        if kind == "pen":
            self.g.pen = val
        elif kind == "brush":
            self.g.brush = val
        elif kind == "font":
            self.g.font = val

    # ---- drawing primitives ----
    def _pen_rgba(self):
        return self.g.pen["color"] + (255,)

    def _pen_w(self):
        w = self.g.pen.get("width", 1)
        if w <= 0:
            return max(1, int(round(self.scale)))     # cosmetic 1px
        return max(1, int(round(w * self._lin_scale())))

    def _stroke(self, pts, close=False):
        if self.g.pen.get("style") == 5 or len(pts) < 2:   # PS_NULL
            return
        seq = list(pts) + ([pts[0]] if close else [])
        self.draw.line(seq, fill=self._pen_rgba(), width=self._pen_w(), joint="curve")

    def _fill(self, pts):
        self._fill_subpaths([pts])

    def _fill_subpaths(self, subs):
        """Fill the region the subpaths enclose TOGETHER, under the current SETPOLYFILLMODE.

        Through v45 each subpath was filled on its own with PIL's polygon, so a hole (the
        counter of an 'O' outline, a square with a reversed square inside) was painted solid,
        and SETPOLYFILLMODE was parsed nowhere (seen 2026-12-12: the counter of an RDKit 'O'
        glyph and a square with a hole came out solid here, hollow in LibreOffice). Now one
        scanline pass over all edges at pixel centres: ALTERNATE (1) fills odd crossing counts,
        WINDING (2) a non-zero winding number, as GDI does. A pixel is inked when its centre is
        inside, so a filled shape thinner than a pixel can show gaps. Measured 2026-12-12 on 82
        ChemDraw SVGs written by svg2emf, at 300 dpi, against PyMuPDF's drawing of each SVG:
        overlap (IoU) 0.890 here vs 0.827 with PIL's polygon; ink 1.01 x the reference vs 1.12 x."""
        if self.g.brush.get("style") == 1:                  # BS_NULL
            return
        subs = [list(s) for s in subs if len(s) >= 3]
        if not subs:
            return
        xs = [p[0] for s in subs for p in s]
        ys = [p[1] for s in subs for p in s]
        x0, x1 = max(0, int(math.floor(min(xs))) - 1), min(self.W, int(math.ceil(max(xs))) + 2)
        y0, y1 = max(0, int(math.floor(min(ys))) - 1), min(self.H, int(math.ceil(max(ys))) + 2)
        if x1 <= x0 or y1 <= y0:
            return
        w, h = x1 - x0, y1 - y0
        edges = []
        for s in subs:
            for i in range(len(s)):
                (xa, ya), (xb, yb) = s[i], s[(i + 1) % len(s)]      # an open figure is closed for filling
                if ya != yb:
                    edges.append((xa, ya, xb, yb, 1 if yb > ya else -1))
        alternate = self.g.polyfill != 2
        buf = bytearray(w * h)
        for j in range(h):
            yc = y0 + j + 0.5
            cross = sorted((xa + (yc - ya) * (xb - xa) / (yb - ya), d)
                           for xa, ya, xb, yb, d in edges if (ya <= yc < yb) or (yb <= yc < ya))
            wind = 0
            for k in range(len(cross) - 1):
                wind += cross[k][1]
                if (wind % 2) if alternate else wind:
                    a = max(0, int(math.ceil(cross[k][0] - 0.5)) - x0)
                    b = min(w, int(math.ceil(cross[k + 1][0] - 0.5)) - x0)
                    if b > a:
                        buf[j * w + a:j * w + b] = b"\xff" * (b - a)
        mask = self.Image.frombytes("L", (w, h), bytes(buf))
        self.img.paste(self.g.brush["color"] + (255,), (x0, y0, x1, y1), mask)

    # ---- point readers ----
    def _pts16(self, payload, off, count):
        out = []
        for i in range(count):
            x, y = struct.unpack_from('<hh', payload, off + i * 4)
            out.append(self._to_dev(x, y))
        return out

    def _pts32(self, payload, off, count):
        out = []
        for i in range(count):
            x, y = struct.unpack_from('<ii', payload, off + i * 8)
            out.append(self._to_dev(x, y))
        return out

    @staticmethod
    def _flatten_bezier(pts, segs=18):
        """Flatten a sequence of cubic beziers (4,7,10,... points) to a polyline."""
        out = [pts[0]]
        i = 0
        while i + 3 < len(pts) + 0 and i + 3 <= len(pts) - 1:
            p0, p1, p2, p3 = pts[i], pts[i + 1], pts[i + 2], pts[i + 3]
            for s in range(1, segs + 1):
                t = s / segs; mt = 1 - t
                x = mt**3*p0[0] + 3*mt*mt*t*p1[0] + 3*mt*t*t*p2[0] + t**3*p3[0]
                y = mt**3*p0[1] + 3*mt*mt*t*p1[1] + 3*mt*t*t*p2[1] + t**3*p3[1]
                out.append((x, y))
            i += 3
        return out

    def _emit_or_path(self, pts, kind):
        """If a path is open, append to it; else draw immediately."""
        if self.path is not None:
            if kind == "moveto" or not self.path:
                self.path.append(list(pts))
            else:
                self.path[-1].extend(pts)
        else:
            if kind == "polygon":
                self._fill(pts); self._stroke(pts, close=True)
            else:
                self._stroke(pts)

    # ---- font ----
    def _pil_font(self):
        f = self.g.font
        px = max(6, int(round(abs(f["height"]) * self._lin_scale())))
        key = (f["face"], f["weight"] >= 600, f["italic"], px)
        if key in self._fontcache:
            return self._fontcache[key]
        from PIL import ImageFont
        font = None
        for p in _font_path(f["face"], f["weight"] >= 600, f["italic"]):
            try:
                font = ImageFont.truetype(p, px); break
            except Exception:
                continue
        if font is None:
            font = ImageFont.load_default()
        self._fontcache[key] = font
        return font

    def _draw_text(self, ref_dev, text, escapement):
        if not text:
            return
        ta = self.g.textalign
        h = "m" if (ta & 6) == 6 else ("r" if (ta & 2) else "l")
        v = "s" if (ta & 24) == 24 else ("d" if (ta & 8) else "a")
        anchor = h + v
        font = self._pil_font()
        col = self.g.textcolor + (255,)
        if escapement:
            self._draw_text_rotated(ref_dev, text, font, col, escapement / 10.0, anchor)
            return
        try:
            self.draw.text(ref_dev, text, fill=col, font=font, anchor=anchor)
        except Exception:
            self.draw.text(ref_dev, text, fill=col, font=font)

    def _draw_text_rotated(self, ref_dev, text, font, col, deg, anchor):
        """Text turned `deg` counter-clockwise ABOUT ITS REFERENCE POINT (lfEscapement / 10).

        Through 2026-12-08 this drew the string unrotated, turned its bounding box about the
        box's own centre and pasted the result with its lower-left corner on the reference
        point -- the text alignment was never consulted, so a label read downward was drawn
        above the point instead of below it (seen on a three-label fixture next to
        LibreOffice's drawing of the same EMF). Now: draw the string on a square canvas with
        the reference point, as the alignment defines it, at the canvas centre; turn the canvas
        about that centre; put the centre back on the reference point."""
        probe = self.ImageDraw.Draw(self.Image.new("RGBA", (1, 1), (0, 0, 0, 0)))
        try:
            bbox = probe.textbbox((0, 0), text, font=font, anchor=anchor)
        except Exception:
            anchor = None
            bbox = probe.textbbox((0, 0), text, font=font)
        r = int(max(abs(v) for v in bbox)) + 4
        timg = self.Image.new("RGBA", (2 * r, 2 * r), (0, 0, 0, 0))
        if anchor:
            self.ImageDraw.Draw(timg).text((r, r), text, fill=col, font=font, anchor=anchor)
        else:
            self.ImageDraw.Draw(timg).text((r, r), text, fill=col, font=font)
        timg = timg.rotate(deg, resample=self.Image.BICUBIC)          # about the centre, no expand
        x0, y0 = int(round(ref_dev[0])) - r, int(round(ref_dev[1])) - r
        sx, sy = max(0, -x0), max(0, -y0)                             # clip to the canvas
        ex, ey = min(2 * r, self.img.width - x0), min(2 * r, self.img.height - y0)
        if ex > sx and ey > sy:
            self.img.alpha_composite(timg, (x0 + sx, y0 + sy), (sx, sy, ex, ey))

    # ---- main dispatch ----
    def render(self):
        for t, p in iter_records(self.data):
            try:
                self._dispatch(t, p)
            except Exception as e:
                self.warn.add(f"{EMR_NAMES.get(t, t)}: {e}")
        return self.img

    def _dispatch(self, t, p):
        g = self.g
        if t == SETMAPMODE:
            g.mapmode = _i32(p, 0)
        elif t == SETWINDOWEXTEX:
            g.winext = struct.unpack_from('<ii', p, 0)
        elif t == SETWINDOWORGEX:
            g.winorg = struct.unpack_from('<ii', p, 0)
        elif t == SETVIEWPORTEXTEX:
            g.vpext = struct.unpack_from('<ii', p, 0)
        elif t == SETVIEWPORTORGEX:
            g.vporg = struct.unpack_from('<ii', p, 0)
        elif t == SETWORLDTRANSFORM:
            g.world = struct.unpack_from('<6f', p, 0)
        elif t == MODIFYWORLDTRANSFORM:
            xf = struct.unpack_from('<6f', p, 0); mode = _i32(p, 24)
            if mode == 1:                       # MWT_IDENTITY
                g.world = (1, 0, 0, 1, 0, 0)
            elif mode == 2:                     # MWT_LEFTMULTIPLY: new = xf * world
                g.world = _xf_mul(xf, g.world)
            else:                               # MWT_RIGHTMULTIPLY: new = world * xf
                g.world = _xf_mul(g.world, xf)
        elif t == SAVEDC:
            self.stack.append(g.copy())
        elif t == RESTOREDC:
            if self.stack:
                self.g = self.stack.pop()
        elif t == CREATEPEN:
            ih = _u32(p, 0); style = _u32(p, 4); w = _i32(p, 8); col = _u32(p, 16)
            self.objs[ih] = ("pen", {"color": _color(col), "width": w, "style": style & 0xF})
        elif t == EXTCREATEPEN:
            ih = _u32(p, 0)
            style = _u32(p, 20); w = _u32(p, 24); col = _u32(p, 32)
            self.objs[ih] = ("pen", {"color": _color(col), "width": w, "style": style & 0xF})
        elif t == CREATEBRUSHINDIRECT:
            ih = _u32(p, 0); bstyle = _u32(p, 4); col = _u32(p, 8)
            self.objs[ih] = ("brush", {"color": _color(col), "style": bstyle})
        elif t == EXTCREATEFONTINDIRECTW:
            ih = _u32(p, 0)
            height = _i32(p, 4); esc = _i32(p, 16); weight = _i32(p, 24)
            italic = p[28] != 0
            face = p[32:32 + 64].decode('utf-16-le', 'ignore').split('\x00')[0]
            self.objs[ih] = ("font", {"height": height or 12, "face": face or "Arial",
                                      "weight": weight or 400, "italic": italic,
                                      "escapement": esc})
        elif t == SELECTOBJECT:
            self._select(_u32(p, 0))
        elif t == DELETEOBJECT:
            self.objs.pop(_u32(p, 0), None)
        elif t == SETTEXTCOLOR:
            g.textcolor = _color(_u32(p, 0))
        elif t == SETTEXTALIGN:
            g.textalign = _u32(p, 0)
        elif t == SETPOLYFILLMODE:
            g.polyfill = _u32(p, 0)
        elif t == MOVETOEX:
            g.cur = self._to_dev(*struct.unpack_from('<ii', p, 0))
            if self.path is not None:
                self.path.append([g.cur])
        elif t == LINETO:
            pt = self._to_dev(*struct.unpack_from('<ii', p, 0))
            if self.path is not None:
                (self.path or [[]])[-1].append(pt)
            else:
                self._stroke([g.cur, pt])
            g.cur = pt
        elif t in (POLYLINE16, POLYGON16, POLYLINETO16, POLYBEZIER16, POLYBEZIERTO16):
            cnt = _i32(p, 16); pts = self._pts16(p, 20, cnt)
            self._poly(t, pts)
        elif t in (POLYLINE, POLYGON, POLYLINETO, POLYBEZIER, POLYBEZIERTO):
            cnt = _i32(p, 16); pts = self._pts32(p, 20, cnt)
            self._poly(t, pts)
        elif t in (POLYPOLYLINE16, POLYPOLYGON16):
            self._polypoly(p, t, bits16=True)
        elif t in (POLYPOLYLINE, POLYPOLYGON):
            self._polypoly(p, t, bits16=False)
        elif t == RECTANGLE:
            l, tp, r, b = struct.unpack_from('<4i', p, 0)
            pts = [self._to_dev(l, tp), self._to_dev(r, tp),
                   self._to_dev(r, b), self._to_dev(l, b)]
            self._fill(pts); self._stroke(pts, close=True)
        elif t == ELLIPSE:
            l, tp, r, b = struct.unpack_from('<4i', p, 0)
            (x0, y0) = self._to_dev(l, tp); (x1, y1) = self._to_dev(r, b)
            box = [min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1)]
            if self.g.brush.get("style") != 1:
                self.draw.ellipse(box, fill=self.g.brush["color"] + (255,))
            if self.g.pen.get("style") != 5:
                self.draw.ellipse(box, outline=self._pen_rgba(), width=self._pen_w())
        elif t == BEGINPATH:
            self.path = []
        elif t == ENDPATH:
            pass
        elif t == CLOSEFIGURE:
            if self.path and self.path[-1]:
                self.path[-1].append(self.path[-1][0])
        elif t in (FILLPATH, STROKEPATH, STROKEANDFILLPATH):
            if t in (FILLPATH, STROKEANDFILLPATH):
                self._fill_subpaths(self.path or [])        # all subpaths at once: holes stay holes
            if t in (STROKEPATH, STROKEANDFILLPATH):
                for sub in (self.path or []):
                    self._stroke(sub)
            self.path = None
        elif t in (EXTTEXTOUTW, EXTTEXTOUTA):
            self._exttextout(p, wide=(t == EXTTEXTOUTW))
        elif t in (BITBLT, STRETCHDIBITS):
            self.warn.add("embedded raster (BitBlt/StretchDIBits) skipped")
        # everything else (SETBKMODE, SETMITERLIMIT, SETROP2, clip, comments) ignored

    def _poly(self, t, pts):
        if t in (POLYBEZIER16, POLYBEZIERTO16, POLYBEZIER, POLYBEZIERTO):
            if t in (POLYBEZIERTO16, POLYBEZIERTO):
                pts = [self.g.cur] + pts
            pts = self._flatten_bezier(pts)
            self._emit_or_path(pts, "lineto")
            self.g.cur = pts[-1]
        elif t in (POLYGON16, POLYGON):
            self._emit_or_path(pts, "polygon")
            if pts:
                self.g.cur = pts[-1]
        else:  # polyline / polylineto
            if t in (POLYLINETO16, POLYLINETO):
                pts = [self.g.cur] + pts
            self._emit_or_path(pts, "lineto")
            if pts:
                self.g.cur = pts[-1]

    def _polypoly(self, p, t, bits16):
        nPolys = _i32(p, 16)
        off = 24
        counts = [_i32(p, off + 4 * i) for i in range(nPolys)]
        off += 4 * nPolys
        polygon = t in (POLYPOLYGON16, POLYPOLYGON)
        polys = []
        for c in counts:
            polys.append(self._pts16(p, off, c) if bits16 else self._pts32(p, off, c))
            off += c * (4 if bits16 else 8)
        if polygon:
            self._fill_subpaths(polys)                      # one region, under the fill mode
        for pts in polys:
            self._stroke(pts, close=polygon)

    def _exttextout(self, p, wide):
        # EMRTEXT begins after rclBounds(16) + iGraphicsMode(4) + exScale(4) + eyScale(4) = 28
        rx, ry = struct.unpack_from('<ii', p, 28)
        nChars = _u32(p, 36); offString = _u32(p, 40)
        soff = offString - 8                      # offString is from record start; payload starts at +8
        if soff < 0 or soff > len(p):
            return
        if wide:
            raw = p[soff:soff + nChars * 2]
            text = raw.decode('utf-16-le', 'ignore')
        else:
            raw = p[soff:soff + nChars]
            text = raw.decode('latin-1', 'ignore')
        text = text.replace('\x00', '')
        self._draw_text(self._to_dev(rx, ry), text, self.g.font.get("escapement", 0))


def _xf_mul(a, b):
    """Compose two GDI XFORMs (point' = point * M, row-vector convention)."""
    a11, a12, a21, a22, adx, ady = a
    b11, b12, b21, b22, bdx, bdy = b
    return (a11 * b11 + a12 * b21,
            a11 * b12 + a12 * b22,
            a21 * b11 + a22 * b21,
            a21 * b12 + a22 * b22,
            adx * b11 + ady * b21 + bdx,
            adx * b12 + ady * b22 + bdy)


# ---------------------------------------------------------------------------
# External backends
# ---------------------------------------------------------------------------
def _which(*names):
    for n in names:
        p = shutil.which(n)
        if p:
            return p
    return None


def _run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    return r.returncode == 0


def backend_inkscape(inp, out, scale, dpi):
    exe = _which("inkscape")
    if not exe:
        return False
    dpi = dpi or int(96 * scale)
    return (_run([exe, inp, "--export-type=png", f"--export-filename={out}", f"--export-dpi={dpi}"])
            and os.path.exists(out)) or _run([exe, "-z", inp, "-e", out, "-d", str(dpi)])


def backend_soffice(inp, out, scale, dpi):
    """LibreOffice headless.

    Goes via PDF and rasterises that at the REQUESTED resolution, because
    `--convert-to png` ignores scale/dpi entirely and hands back whatever size
    LibreOffice picks (794x1123 for a metafile, i.e. A4 at 96 dpi) -- so asking
    for 300 dpi used to return a low-res image with no error. Falls back to the
    direct PNG export only when pdftoppm is unavailable, and says so via the
    returned size rather than pretending the request was honoured.
    """
    exe = _which("soffice", "libreoffice")
    if not exe:
        return False
    dpi = dpi or int(96 * scale)
    topdf = _which("pdftoppm")
    with tempfile.TemporaryDirectory() as td:
        stem = os.path.splitext(os.path.basename(inp))[0]
        if topdf and _run([exe, "--headless", "--convert-to", "pdf", "--outdir", td, inp]):
            pdf = os.path.join(td, stem + ".pdf")
            if os.path.exists(pdf):
                prefix = os.path.join(td, "page")
                if _run([topdf, "-png", "-r", str(dpi), "-singlefile", pdf, prefix]):
                    made = prefix + ".png"
                    if os.path.exists(made):
                        shutil.copyfile(made, out)
                        return True
        # fallback: direct PNG export (resolution NOT controllable)
        if not _run([exe, "--headless", "--convert-to", "png", "--outdir", td, inp]):
            return False
        made = os.path.join(td, stem + ".png")
        if os.path.exists(made):
            shutil.copyfile(made, out)
            return True
    return False


def backend_magick(inp, out, scale, dpi):
    exe = _which("magick", "convert")
    if not exe:
        return False
    dpi = dpi or int(96 * scale)
    cmd = ([exe, "-density", str(dpi), inp, out] if os.path.basename(exe) == "magick"
           else [exe, "-density", str(dpi), inp, out])
    return _run(cmd) and os.path.exists(out)


def backend_builtin(inp, out, scale, dpi, bg="white"):
    data = open(inp, "rb").read()
    if data[0:4] != b'\x01\x00\x00\x00':
        raise ValueError("built-in renderer handles EMF only (not WMF/other); "
                         "install libreoffice/inkscape for WMF")
    if dpi:
        scale = dpi / 96.0
    r = EMFRenderer(data, scale=scale, bg=bg)
    img = r.render()
    if bg != "transparent":
        from PIL import Image
        flat = Image.new("RGB", img.size, (255, 255, 255))
        flat.paste(img, mask=img.split()[3])
        img = flat
    img.save(out)
    return r


BACKENDS = {"inkscape": backend_inkscape, "soffice": backend_soffice,
            "magick": backend_magick}


def rasterize(inp, out, scale=2.0, dpi=None, backend="auto", bg="white", pad=True):
    """convert(), then the PNG's canvas is padded to the drawing rule (v47). -> (backend_used, warnings_list,
    the margin report for the "wrote" line). An EMF's frame is its drawing's own box, so the built-in reader
    leaves next to no border; the page LibreOffice makes has plenty and is left as it is. A file that states no
    resolution was drawn at `dpi`, else at 96 * scale (png_margin counts at that or at 300 dpi, whichever is finer)."""
    import png_margin
    used, warns = convert(inp, out, scale=scale, dpi=dpi, backend=backend, bg=bg)
    return used, warns, png_margin.padded_report(out, pad=pad, assume_dpi=dpi or 96.0 * scale)


def convert(inp, out, scale=2.0, dpi=None, backend="auto", bg="white"):
    """Returns (backend_used, warnings_list)."""
    order = ["inkscape", "soffice", "magick"] if backend == "auto" else (
        [] if backend == "builtin" else [backend])
    for name in order:
        try:
            if BACKENDS[name](inp, out, scale, dpi):
                return name, []
        except Exception:
            continue
    # fallback to built-in
    r = backend_builtin(inp, out, scale, dpi, bg=bg)
    return "builtin", sorted(r.warn)


# ---------------------------------------------------------------------------
# selftest: synthesize a tiny EMF and render it via the built-in path
# ---------------------------------------------------------------------------
def _synth_emf():
    """Build a minimal valid EMF: a black diagonal line + a filled rectangle."""
    recs = []

    def rec(itype, payload=b""):
        size = 8 + len(payload)
        pad = (-size) % 4
        size += pad
        return struct.pack('<II', itype, size) + payload + b'\x00' * pad

    # CreatePen (ih=1, solid, width 4, black) + SelectObject
    recs.append(rec(CREATEPEN, struct.pack('<IIiiI', 1, 0, 4, 0, 0x000000)))
    recs.append(rec(SELECTOBJECT, struct.pack('<I', 1)))
    # MoveTo (10,10) ; LineTo (190,140)
    recs.append(rec(MOVETOEX, struct.pack('<ii', 10, 10)))
    recs.append(rec(LINETO, struct.pack('<ii', 190, 140)))
    # CreateBrush (ih=2, solid, blue) + select + rectangle
    recs.append(rec(CREATEBRUSHINDIRECT, struct.pack('<IIiI', 2, 0, 0xCC4010, 0)))
    recs.append(rec(SELECTOBJECT, struct.pack('<I', 2)))
    recs.append(rec(RECTANGLE, struct.pack('<4i', 40, 40, 120, 90)))
    recs.append(rec(EOF, struct.pack('<III', 0, 16, 20)))
    body = b"".join(recs)

    bounds = struct.pack('<4i', 0, 0, 200, 150)
    frame = struct.pack('<4i', 0, 0, 5291, 3968)       # ~0.01mm
    nRecords = len(recs) + 1
    # header: type, size(88), bounds, frame, sig, ver, bytes, records, handles,
    #         reserved, desc(0,0), palentries, device, mm  (then 3 more dwords pad to 88)
    header_size = 88
    total = header_size + len(body)
    hdr = struct.pack('<II', HEADER, header_size) + bounds + frame
    hdr += struct.pack('<I', 0x464D4520)               # " EMF"
    hdr += struct.pack('<I', 0x00010000)               # version
    hdr += struct.pack('<I', total)                    # nBytes
    hdr += struct.pack('<I', nRecords)
    hdr += struct.pack('<HH', 3, 0)                    # nHandles, reserved
    hdr += struct.pack('<I', 0)                        # nDescription
    hdr += struct.pack('<I', 0)                        # offDescription
    hdr += struct.pack('<I', 0)                        # nPalEntries
    hdr += struct.pack('<2i', 1920, 1200)             # szlDevice
    hdr += struct.pack('<2i', 320, 200)               # szlMillimeters
    hdr += b'\x00' * (header_size - len(hdr))
    return hdr + body


def _synth_hole_emf(fill_mode, inner_reversed, bracket):
    """A 100 x 100 px EMF: a black 80 px square with a 40 px square inside it, filled together
    either as one POLYPOLYGON or as a path bracket + FILLPATH, under SETPOLYFILLMODE `fill_mode`
    (None: no record, i.e. GDI's default ALTERNATE)."""
    def rec(itype, payload=b""):
        return struct.pack('<II', itype, 8 + len(payload)) + payload
    outer = [(10, 10), (90, 10), (90, 90), (10, 90)]
    inner = [(30, 30), (70, 30), (70, 70), (30, 70)]
    if inner_reversed:
        inner = inner[::-1]
    recs = [rec(CREATEBRUSHINDIRECT, struct.pack('<IIII', 1, 0, 0x000000, 0)),
            rec(SELECTOBJECT, struct.pack('<I', 1)),
            rec(SELECTOBJECT, struct.pack('<I', STOCK | NULL_PEN))]
    if fill_mode is not None:
        recs.append(rec(SETPOLYFILLMODE, struct.pack('<I', fill_mode)))
    box = struct.pack('<4i', 10, 10, 90, 90)
    if bracket:
        recs.append(rec(BEGINPATH))
        for poly in (outer, inner):
            recs.append(rec(MOVETOEX, struct.pack('<ii', *poly[0])))
            recs.append(rec(POLYLINETO, box + struct.pack('<I', 3) + b"".join(struct.pack('<ii', *q) for q in poly[1:])))
            recs.append(rec(CLOSEFIGURE))
        recs += [rec(ENDPATH), rec(FILLPATH, box)]
    else:
        recs.append(rec(POLYPOLYGON, box + struct.pack('<II', 2, 8) + struct.pack('<II', 4, 4)
                        + b"".join(struct.pack('<ii', *q) for q in outer + inner)))
    recs.append(rec(EOF, struct.pack('<III', 0, 16, 20)))
    body = b"".join(recs)
    hdr = struct.pack('<II', HEADER, 88) + struct.pack('<4i', 0, 0, 100, 100) + struct.pack('<4i', 0, 0, 2646, 2646)
    hdr += struct.pack('<IIIIHHIII', 0x464D4520, 0x00010000, 88 + len(body), len(recs) + 1, 2, 0, 0, 0, 0)
    hdr += struct.pack('<2i', 1920, 1200) + struct.pack('<2i', 508, 318)
    return hdr + b'\x00' * (88 - len(hdr)) + body


def _selftest():
    import io
    from PIL import Image
    data = _synth_emf()
    # parse header sanity
    h = read_header(data)
    assert h["bounds"] == (0, 0, 200, 150), h["bounds"]
    r = EMFRenderer(data, scale=2.0)
    img = r.render().convert("RGB")
    # assert it is not blank (the line + rectangle drew some non-white pixels)
    extrema = img.getextrema()
    nonwhite = any(lo < 250 for lo, hi in extrema)
    assert nonwhite, "built-in EMF render produced a blank image"
    assert img.size == (400, 300), img.size
    # fill mode (2026-12-12): a square inside a square, filled together. GDI: ALTERNATE (the
    # default) always leaves the inner square empty; WINDING leaves it empty only when the inner
    # square runs the other way. Through v45 every case came out solid.
    want = {(None, False): 255, (1, False): 255, (1, True): 255, (2, False): 0, (2, True): 255}
    got = {}
    for (mode, rev), centre in want.items():
        for bracket in (False, True):
            im = EMFRenderer(_synth_hole_emf(mode, rev, bracket), scale=1.0).render().convert("L")
            got[(mode, rev, bracket)] = (im.getpixel((50, 50)), im.getpixel((20, 50)))
    bad = {k: v for k, v in got.items() if v != (want[k[:2]], 0)}
    assert not bad, f"fill mode not honoured (mode, inner reversed, path bracket) -> (centre, ring) px: {bad}"
    # v47: the PNG written for an EMF has all four margins >= 28.8 pt, on white and on a clear background, and
    # the report states them. MUTATION CONTROL: with pad=False the same file is under it (3.8 pt measured).
    import tempfile
    import png_margin
    with tempfile.TemporaryDirectory() as td:
        emf = os.path.join(td, "s.emf")
        with open(emf, "wb") as fh:
            fh.write(data)
        seen = {}
        for tag, kw in (("white", {}), ("clear", {"bg": "transparent"}), ("off", {"pad": False})):
            out = os.path.join(td, tag + ".png")
            note = rasterize(emf, out, backend="builtin", **kw)[2]
            m = png_margin.measure_png(out, assume_dpi=192)
            seen[tag] = (tuple(round(v, 1) for v in m), png_margin.printed_margins(note), m.info["background"],
                         Image.open(out).mode)
    for tag, bgname in (("white", "white"), ("clear", "transparent")):
        assert min(seen[tag][0]) >= png_margin.MIN_MARGIN_PT and seen[tag][0] == seen[tag][1] and seen[tag][2] == bgname, \
            f"EMF -> PNG ({tag}): margins, printed, background, mode = {seen[tag]}"
    assert seen["clear"][3] == "RGBA", f"a transparent render came back as {seen['clear'][3]}"
    assert min(seen["off"][0]) < png_margin.MIN_MARGIN_PT and seen["off"][0] == seen["off"][1], \
        f"mutation control: pad=False still gives {seen['off']}; the padding check cannot fail"
    print(f"emf2png selftest OK — rendered synth EMF {img.size}, non-white pixels present, "
          f"record types handled: line/rect/pen/brush; fill mode: {len(got)} hole cases as GDI draws them; "
          f"PNG margins {seen['white'][0]} pt after padding, {seen['off'][0]} pt without (control)")
    return True


def main():
    ap = argparse.ArgumentParser(description="local EMF/WMF -> PNG rasterizer")
    ap.add_argument("--in", dest="inp", help="input .emf/.wmf")
    ap.add_argument("--out", help="output .png")
    ap.add_argument("--scale", type=float, default=2.0, help="output scale vs native (default 2.0)")
    ap.add_argument("--dpi", type=int, default=None, help="target DPI (overrides --scale)")
    ap.add_argument("--backend", default="auto",
                    choices=["auto", "builtin", "inkscape", "soffice", "magick"])
    ap.add_argument("--bg", default="white", choices=["white", "transparent"])
    ap.add_argument("--no-pad", dest="pad", action="store_false",
                    help="v47: do NOT pad the PNG. By default its canvas is padded until all four margins are >= 28.8 pt "
                         "(the drawing rule) and the four numbers are printed; with --no-pad they are only measured and "
                         "printed. For a caller that tiles PNGs itself")
    ap.add_argument("--info", action="store_true", help="print header + record histogram, no render")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()

    if a.selftest:
        _selftest(); return
    if not a.inp:
        sys.exit("provide --in (or --selftest)")
    data = open(a.inp, "rb").read()
    if a.info:
        h = read_header(data)
        print(f"EMF {os.path.basename(a.inp)}  bounds={h['bounds']}  records={h['records']}  "
              f"device={h['device']} mm={h['mm']}")
        for t, c in histogram(data).most_common():
            print(f"  {str(EMR_NAMES.get(t, t)):24s} {c}")
        return
    if not a.out:
        sys.exit("provide --out")
    try:
        used, warns, note = rasterize(a.inp, a.out, scale=a.scale, dpi=a.dpi, backend=a.backend, bg=a.bg, pad=a.pad)
    except Exception as e:
        ext = os.path.splitext(a.inp)[1].lower()
        hint = ("  (the built-in parser handles EMF only; for WMF install libreoffice or inkscape)"
                if ext == ".wmf" else "")
        sys.exit(f"[emf2png] could not rasterize {os.path.basename(a.inp)}: {e}{hint}")
    print(f"wrote {a.out}  (backend: {used})  {note}")
    if used == "builtin":
        print("FIDELITY: APPROXIMATE — built-in vector parser (line-art subset; no clipping, "
              "no EMF+/GDI+, approximate text). For exact fidelity install libreoffice or inkscape "
              "(see references/offline-toolchain.md).")
        if warns:
            print("  notes: " + "; ".join(warns))
    print(f"SELF-VERIFY: Read {a.out} and compare to the source figure before relying on it.")


if __name__ == "__main__":
    main()
