#!/usr/bin/env python3
"""png_margin -- measure the four margins of a PNG and pad its canvas to the drawing rule. Offline.

The author's rule: nothing drawn touches the edge of its canvas, and the smallest margin is measured
and reported. A CDXML page has kept it since v43 (>= 28.8 pt, two ACS bond lengths, from the page
corner). A PNG did not: ChemDraw's PNG export crops to the drawing and leaves about 2 pt (measured
2026-12-12 on five exports: 1.7-2.2 pt at their own ~300 dpi), and the RDKit / Indigo / matplotlib / EMF
paths leave whatever their renderer leaves. This module is the ONE place that measures a PNG's margins
and adds canvas until each is >= MIN_MARGIN_PT. Every PNG exporter of the skill calls it after it has
written its file and prints the four numbers on its "wrote ..." line (`padded_report`).

  pad_png(path)      pad in place; -> Margins = (left, top, right, bottom) in pt, with .info
  measure_png(path)  the same four numbers; writes nothing
  report(margins)    the text for the "wrote ..." line
  padded_report(...) pad_png + report, for an exporter (says so when the file is not a PNG)

WHAT IS MEASURED. A margin is the distance from an image edge to the nearest pixel that is DRAWING. The
background is whatever most of the image is: transparent when (nearly) clear pixels outnumber every
single colour, else the most frequent colour. A pixel is drawing when it shows more than INK_TOL (of
255) against that background -- on white that is "grey < 245", the threshold the 2026-12-12 measurement
used. Points need a resolution: the file's own (pHYs) when it has one. A file that states none can only be
guessed at, and the next reader will guess too (the 2026-12-12 measurement and this module's own command
line take 300 dpi): so the margin is counted at FALLBACK_DPI, or at what the exporter says its renderer drew
at (`assume_dpi`) when that is FINER -- enough pixels for both readings -- and the report says ASSUMED.
Nothing is written into a file that stated no resolution: that would change the size at which Word,
PowerPoint and Preview place it.

WHAT PADDING DOES. Only adds canvas, in the background's own colour (clear stays clear, with the hidden
colour the file already had); never crops, never resamples, and a side that already has its margin is
not touched. A short side is taken to MIN_MARGIN_PT + PAD_SLACK_PT, so that a reader with a stricter ink
threshold still measures >= MIN_MARGIN_PT. A second call adds nothing and does not rewrite the file.
Every ancillary chunk of the file (pHYs, sRGB, gAMA, iCCP, text ...) is carried over byte for byte; the
pixel size some writers repeat inside EXIF (ChemDraw does) is brought up to date.

OPT OUT, for a caller that tiles PNGs itself: `pad=False` / the exporter's `--no-pad`, or CSS_PNG_NO_PAD=1
in the environment (reaches every exporter a router starts). The margins are still measured and printed.

  python png_margin.py a.png [b.png ...]        # measure; exit status 1 when any margin is short
  python png_margin.py --pad a.png [b.png ...]  # pad in place, then measure
  python png_margin.py --selftest               # synthetic PNGs + every offline exporter of the skill
"""
import io
import math
import os
import struct
import sys
import zlib

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import acs1996

MIN_MARGIN_PT = 2 * acs1996.FIXED_LENGTH_PT   # 28.8 pt; the same number as chemdraw_render.PLACE_MARGIN_PT
PAD_SLACK_PT = 1.2        # a short side is padded to 30.0 pt: 5 px to spare at 300 dpi, 1 px at 72 dpi
FALLBACK_DPI = 300.0      # for a file that states no resolution (the exporter's own scale is used when finer)
INK_TOL = 10              # of 255; a pixel within this of the background is background
NO_PAD_ENV = "CSS_PNG_NO_PAD"
_SIG = b"\x89PNG\r\n\x1a\n"
_SIDES = ("left", "top", "right", "bottom")


class Margins(tuple):
    """(left, top, right, bottom) in pt. `.info`: px, dpi, dpi_assumed, before_pt, added_px, padded,
    background, min_pt, blank, note."""

    def __new__(cls, four, info):
        self = super().__new__(cls, four)
        self.info = info
        return self

    @property
    def short(self):
        """Names of the sides under the minimum (decided in whole pixels, as the padding is)."""
        if self.info["blank"]:
            return []
        return [n for n, have, need in zip(_SIDES, self.info["margins_px"], self.info["need_px"]) if have < need]


def is_png(path):
    try:
        with open(path, "rb") as fh:
            return fh.read(8) == _SIG
    except OSError:
        return False


def no_pad_env():
    return os.environ.get(NO_PAD_ENV, "").strip() not in ("", "0")


def _need_px(pt, dpi):
    return int(math.ceil(pt * dpi / 72.0 - 1e-9))


def _background(rgba):
    """-> (r, g, b, a) of the canvas."""
    w, h = rgba.size
    cols = rgba.getcolors(maxcolors=w * h)
    clear = [(n, c) for n, c in cols if c[3] <= INK_TOL]
    solid = [(n, c) for n, c in cols if c[3] > INK_TOL]
    if clear and sum(n for n, _ in clear) >= max((n for n, _ in solid), default=0):
        return max(clear)[1]
    return max(solid)[1]


def _ink_box(rgba, bg):
    """-> (x0, y0, x1, y1) of the drawing, or None when nothing is drawn."""
    from PIL import Image, ImageChops
    if bg[3] <= INK_TOL:
        seen = rgba.getchannel("A")
    else:
        if bg[3] == 255:        # a see-through pixel shows the background: it is not drawing
            flat = Image.alpha_composite(Image.new("RGBA", rgba.size, bg), rgba).convert("RGB")
            diff = ImageChops.difference(flat, Image.new("RGB", rgba.size, bg[:3]))
        else:
            diff = ImageChops.difference(rgba, Image.new("RGBA", rgba.size, bg))
        bands = diff.split()
        seen = bands[0]
        for band in bands[1:]:
            seen = ImageChops.lighter(seen, band)
    return seen.point(lambda v: 255 if v > INK_TOL else 0).getbbox()


def _bg_name(bg):
    if bg[3] <= INK_TOL:
        return "transparent"
    return "white" if bg[:3] == (255, 255, 255) and bg[3] == 255 else "#%02x%02x%02x" % bg[:3]


def _read(path, min_pt, assume_dpi):
    """-> (im, bg, info). `im` is loaded; info has everything but the padding."""
    from PIL import Image
    with open(path, "rb") as fh:
        head = fh.read(26)
    if head[:8] != _SIG:
        raise ValueError(f"not a PNG: {path}")
    im = Image.open(path)
    im.load()
    try:
        dx, dy = (float(v) for v in im.info.get("dpi"))
        assumed = not (dx > 0 and dy > 0)
    except (TypeError, ValueError):
        assumed = True
    if assumed:
        dx = dy = max(float(assume_dpi or 0), FALLBACK_DPI)
    rgba = im.convert("RGBA")
    bg = _background(rgba)
    box = _ink_box(rgba, bg)
    w, h = im.size
    info = dict(path=path, px=(w, h), dpi=(dx, dy), dpi_assumed=assumed, min_pt=min_pt, background=_bg_name(bg),
                blank=box is None, padded=False, added_px=(0, 0, 0, 0), note=None, mode=im.mode, never=False,
                need_px=(_need_px(min_pt, dx), _need_px(min_pt, dy), _need_px(min_pt, dx), _need_px(min_pt, dy)))
    if box is None:
        info.update(margins_px=(w, h, w, h), note="nothing drawn: no margin to measure")
    else:
        info.update(margins_px=(box[0], box[1], w - box[2], h - box[3]))
    if head[24] == 16:
        info.update(never=True, note="a 16-bit PNG is measured but not padded (this tool writes 8-bit)")
    elif getattr(im, "n_frames", 1) > 1:
        info.update(never=True, note="an animated PNG is measured but not padded")
    return im, bg, info


def _pt(info, px=None):
    dx, dy = info["dpi"]
    lft, top, rgt, bot = px or info["margins_px"]
    return (lft * 72.0 / dx, top * 72.0 / dy, rgt * 72.0 / dx, bot * 72.0 / dy)


def _done(info):
    info["before_pt"] = info.get("before_pt") or _pt(info)
    four = (float("inf"),) * 4 if info["blank"] else _pt(info)
    return Margins(four, info)


def measure_png(path, min_pt=MIN_MARGIN_PT, assume_dpi=None):
    """The four margins of a PNG as it is. Nothing is written."""
    return _done(_read(path, min_pt, assume_dpi)[2])


def _chunks(data):
    out, o = [], 8
    while o + 8 <= len(data):
        n, kind = struct.unpack(">I4s", data[o:o + 8])
        out.append((kind, data[o + 8:o + 8 + n]))
        o += 12 + n
    return out


def _chunk(kind, payload):
    return struct.pack(">I", len(payload)) + kind + payload + struct.pack(">I", zlib.crc32(kind + payload) & 0xFFFFFFFF)


def _exif_resized(payload, size):
    """The eXIf chunk with its pixel size (ExifImageWidth / ExifImageHeight, ImageWidth / ImageLength)
    set to `size`. Unchanged when it states none, or when it cannot be read."""
    try:
        from PIL import Image
        ex = Image.Exif()
        ex.load(payload)
        sub = ex.get_ifd(0x8769)
        hit = False
        for holder, wtag, htag in ((sub, 0xA002, 0xA003), (ex, 0x0100, 0x0101)):
            if wtag in holder or htag in holder:
                holder[wtag], holder[htag] = size
                hit = True
        if not hit:
            return payload
        out = ex.tobytes()
        return out[6:] if out[:6] == b"Exif\x00\x00" else out
    except Exception:
        return payload


def _encode(canvas, source, mode_changed):
    """PNG bytes of `canvas` carrying every ancillary chunk of `source` (the original file's bytes), in
    the original order and on the original side of the pixel data."""
    buf = io.BytesIO()
    canvas.save(buf, "PNG")
    new = _chunks(buf.getvalue())
    picture = {b"IHDR", b"PLTE", b"tRNS", b"IDAT", b"IEND"}        # always the new image's own
    drop = picture | ({b"sBIT", b"bKGD", b"hIST", b"sPLT"} if mode_changed else set())
    before, after, seen_idat = [], [], False
    for kind, payload in _chunks(source):
        if kind == b"IDAT":
            seen_idat = True
        if kind in drop:
            continue
        if kind == b"eXIf":
            payload = _exif_resized(payload, canvas.size)
        (after if seen_idat else before).append((kind, payload))
    order = ([c for c in new if c[0] == b"IHDR"] + before + [c for c in new if c[0] in (b"PLTE", b"tRNS")]
             + [c for c in new if c[0] == b"IDAT"] + after + [(b"IEND", b"")])
    return _SIG + b"".join(_chunk(k, p) for k, p in order)


def pad_png(path, min_pt=MIN_MARGIN_PT, assume_dpi=None, pad=True, out=None):
    """Pad the PNG at `path` (in place, or into `out`) until all four margins are >= `min_pt` at the
    file's resolution. -> Margins: the four margins in pt AFTER the call; `.info["before_pt"]` what they
    were, `.info["padded"]` whether anything was written. `pad=False` (or CSS_PNG_NO_PAD=1) measures only."""
    from PIL import Image
    im, bg, info = _read(path, min_pt, assume_dpi)
    info["before_pt"] = _pt(info)
    if not pad or no_pad_env():
        info["opt_out"] = True
    have, need = info["margins_px"], info["need_px"]
    dx, dy = info["dpi"]
    goal = (_need_px(min_pt + PAD_SLACK_PT, dx), _need_px(min_pt + PAD_SLACK_PT, dy)) * 2
    add = tuple(g - h if h < n else 0 for h, n, g in zip(have, need, goal))
    if info["blank"] or info.get("opt_out") or not any(add) or info["never"]:
        if out and os.path.abspath(out) != os.path.abspath(path):
            with open(path, "rb") as src, open(out, "wb") as dst:
                dst.write(src.read())
            info["path"] = out
        return _done(info)
    keyed = "transparency" in im.info
    work = im if im.mode in ("RGB", "RGBA", "L", "LA") and not keyed else im.convert("RGBA" if keyed or bg[3] < 255 else "RGB")
    fill = {"RGB": bg[:3], "RGBA": bg, "L": bg[0], "LA": (bg[0], bg[3])}[work.mode]
    w, h = work.size
    canvas = Image.new(work.mode, (w + add[0] + add[2], h + add[1] + add[3]), fill)
    canvas.paste(work, (add[0], add[1]))
    with open(path, "rb") as fh:
        source = fh.read()
    data = _encode(canvas, source, mode_changed=work.mode != im.mode)
    dest = out or path
    tmp = dest + ".padding"
    with open(tmp, "wb") as fh:
        fh.write(data)
    os.replace(tmp, dest)
    info.update(path=dest, px=canvas.size, padded=True, added_px=add, mode=work.mode,
                margins_px=tuple(h_ + a for h_, a in zip(have, add)))
    return _done(info)


def report(m):
    """One line fragment: the four margins in pt, at what resolution, and what padding did."""
    i = m.info
    if i["blank"]:
        return "margins: " + i["note"]
    dx, dy = i["dpi"]
    dpi = (f"{dx:.4g}" if abs(dx - dy) < 0.05 else f"{dx:.4g} x {dy:.4g}") + " dpi"     # pHYs is whole px per metre
    text = ("margins left {:.1f}, top {:.1f}, right {:.1f}, bottom {:.1f} pt".format(*m)
            + f" at {dpi}" + (" (the file states no resolution: ASSUMED)" if i["dpi_assumed"] else ""))
    if i["padded"]:
        text += "; canvas padded from {:.1f}, {:.1f}, {:.1f}, {:.1f} pt".format(*i["before_pt"])
    elif m.short:
        why = (f"padding was switched off (--no-pad / {NO_PAD_ENV})" if i.get("opt_out") else i["note"] or "not padded")
        text += f"; UNDER {i['min_pt']:g} pt at the {', '.join(m.short)}: {why}"
    return text


def padded_report(path, pad=True, assume_dpi=None, min_pt=MIN_MARGIN_PT):
    """For an exporter's "wrote ..." line: pad the file it has just written (unless told not to), measure,
    and return the report text. A file that is not a PNG is left alone and the text says so."""
    if not is_png(path):
        return "margins NOT measured: the file is not a PNG"
    try:
        return report(pad_png(path, min_pt=min_pt, assume_dpi=assume_dpi, pad=pad))
    except ImportError as ex:
        return f"margins NOT measured and canvas NOT padded: Pillow is missing in this interpreter ({ex})"


# ------------------------------------------------------------------------------------------------ selftest
def other_ruler(path, dpi):
    """The margins by another route than _ink_box: flatten on white, grey < 245, scan rows and columns
    (how the 2026-12-12 measurement was made). -> four pt values."""
    from PIL import Image
    im = Image.open(path).convert("RGBA")
    grey = Image.alpha_composite(Image.new("RGBA", im.size, "white"), im).convert("L")
    w, h = grey.size
    px = grey.load()
    cols = [x for x in range(w) if any(px[x, y] < 245 for y in range(h))]
    rows = [y for y in range(h) if any(px[x, y] < 245 for x in range(w))]
    return (cols[0] * 72.0 / dpi[0], rows[0] * 72.0 / dpi[1],
            (w - 1 - cols[-1]) * 72.0 / dpi[0], (h - 1 - rows[-1]) * 72.0 / dpi[1])


def synthetic_png(path, dpi, border_pt=(2, 2, 2, 2), ink=(60, 40), mode="RGB", chemdraw_like=False, state_dpi=True):
    """A black cross of `ink` pt with `border_pt` (left, top, right, bottom) of background around it, drawn
    at `dpi`; `state_dpi=False` leaves the resolution out of the file."""
    from PIL import Image, ImageDraw, PngImagePlugin
    dx, dy = dpi if isinstance(dpi, tuple) else (dpi, dpi)
    b = [int(round(v * d / 72.0)) for v, d in zip(border_pt, (dx, dy, dx, dy))]
    iw, ih = int(round(ink[0] * dx / 72.0)), int(round(ink[1] * dy / 72.0))
    clear = mode in ("RGBA", "LA")
    bg = {"RGB": (255, 255, 255), "RGBA": (0, 0, 0, 0), "L": 255, "LA": (0, 0)}[mode]
    fg = {"RGB": (0, 0, 0), "RGBA": (0, 0, 0, 255), "L": 0, "LA": (0, 255)}[mode]
    im = Image.new(mode, (b[0] + iw + b[2], b[1] + ih + b[3]), bg)
    d = ImageDraw.Draw(im)
    d.line([(b[0], b[1]), (b[0] + iw - 1, b[1] + ih - 1)], fill=fg, width=1)
    d.line([(b[0], b[1] + ih - 1), (b[0] + iw - 1, b[1])], fill=fg, width=1)
    d.rectangle([b[0], b[1], b[0] + iw - 1, b[1] + ih - 1], outline=fg)
    extra = {}
    if chemdraw_like:       # what ChemDraw 22 writes: sRGB, EXIF with the pixel size, pHYs that differs in x and y
        info = PngImagePlugin.PngInfo()
        info.add(b"sRGB", b"\x00")
        ex = Image.Exif()
        ex[0x0128] = 2
        ex[0x8769] = {0xA002: im.width, 0xA003: im.height}
        extra = dict(pnginfo=info, exif=ex.tobytes())
    if state_dpi:
        extra["dpi"] = (dx, dy)
    im.save(path, **extra)
    return clear


def _md5(path):
    import hashlib
    with open(path, "rb") as fh:
        return hashlib.md5(fh.read()).hexdigest()


def printed_margins(text):
    """The four numbers a report line states, or None."""
    import re
    m = re.search(r"margins left (-?[\d.]+), top (-?[\d.]+), right (-?[\d.]+), bottom (-?[\d.]+) pt", text or "")
    return tuple(float(v) for v in m.groups()) if m else None


def _selftest_unit(d, fails):
    from PIL import Image
    n = 0

    def raw(path, kind):
        with open(path, "rb") as fh:
            return [p for k, p in _chunks(fh.read()) if k == kind]

    # 1-2: a 2 pt border at 300 and at 72 dpi -> all four >= 28.8 pt, by this module AND by the other ruler
    for tag, dpi in (("300", 300), ("72", 72)):
        p = os.path.join(d, f"b{tag}.png")
        synthetic_png(p, dpi)
        ink_before = Image.open(p).convert("RGB")
        before = measure_png(p)
        m = pad_png(p)
        after = Image.open(p)
        other = other_ruler(p, m.info["dpi"])
        n += 1
        if not (max(before) < 3.0 and m.info["padded"] and min(m) >= MIN_MARGIN_PT and min(other) >= MIN_MARGIN_PT
                and max(abs(a - b) for a, b in zip(m, other)) < 0.01):
            fails.append(f"{tag}a: 2 pt border at {tag} dpi: before {before}, after {tuple(m)}, other ruler {other}")
        n += 1          # the resolution is still the file's, the drawing's pixels are the same pixels, nothing cropped
        box = (m.info["added_px"][0], m.info["added_px"][1],
               m.info["added_px"][0] + ink_before.width, m.info["added_px"][1] + ink_before.height)
        if not (after.info.get("dpi") and abs(after.info["dpi"][0] - dpi) < 0.01 and after.mode == "RGB"
                and after.convert("RGB").crop(box).tobytes() == ink_before.tobytes()
                and after.size == (ink_before.width + m.info["added_px"][0] + m.info["added_px"][2],
                                   ink_before.height + m.info["added_px"][1] + m.info["added_px"][3])):
            fails.append(f"{tag}b: dpi {after.info.get('dpi')}, mode {after.mode}, or the drawing's pixels changed")
        n += 1          # the numbers are PRINTED: the report states the four measured margins
        if printed_margins(report(m)) != tuple(round(v, 1) for v in m):
            fails.append(f"{tag}c: report {report(m)!r} does not state {tuple(m)}")
        n += 1          # idempotent: a second call adds nothing and does not rewrite the file
        h1 = _md5(p)
        m2 = pad_png(p)
        if m2.info["padded"] or _md5(p) != h1 or tuple(m2) != tuple(m):
            fails.append(f"{tag}d: the second call changed the file or the numbers ({tuple(m)} -> {tuple(m2)})")
        # MUTATION CONTROL: with the helper switched off the same check must fail
        q = os.path.join(d, f"off{tag}.png")
        synthetic_png(q, dpi)
        h0 = _md5(q)
        off = pad_png(q, pad=False)
        n += 1
        if min(off) >= MIN_MARGIN_PT or off.info["padded"] or _md5(q) != h0 or not off.short or "UNDER" not in report(off):
            fails.append(f"{tag}e (mutation): pad=False still gave {tuple(off)}; the check above cannot fail")
        os.environ[NO_PAD_ENV] = "1"
        try:
            env = pad_png(q)
        finally:
            del os.environ[NO_PAD_ENV]
        n += 1
        if min(env) >= MIN_MARGIN_PT or _md5(q) != h0:
            fails.append(f"{tag}f (mutation): {NO_PAD_ENV}=1 did not switch the padding off")
    # 3: a transparent background stays transparent; what ChemDraw writes beside the pixels is kept
    p = os.path.join(d, "clear.png")
    synthetic_png(p, (300.355, 300.101), border_pt=(1.7, 1.7, 2.2, 1.9), mode="RGBA", chemdraw_like=True)
    phys, srgb = raw(p, b"pHYs"), raw(p, b"sRGB")
    m = pad_png(p)
    im = Image.open(p)
    n += 1
    if not (im.mode == "RGBA" and m.info["background"] == "transparent" and min(m) >= MIN_MARGIN_PT
            and all(im.getpixel(xy) == (0, 0, 0, 0) for xy in ((0, 0), (im.width - 1, 0), (0, im.height - 1),
                                                                (im.width - 1, im.height - 1)))):
        fails.append(f"3a: transparent PNG: mode {im.mode}, background {m.info['background']}, margins {tuple(m)}, "
                     f"corner {im.getpixel((0, 0))}")
    n += 1
    sub = im.getexif().get_ifd(0x8769)
    if not (raw(p, b"pHYs") == phys and len(phys) == 1 and raw(p, b"sRGB") == srgb and len(srgb) == 1
            and (sub.get(0xA002), sub.get(0xA003)) == im.size):
        fails.append(f"3b: pHYs/sRGB not carried over byte for byte, or the EXIF pixel size {sub} is not {im.size}")
    n += 1          # control for 3a: on white the same file is not transparent any more (the check can tell)
    flat = os.path.join(d, "flat.png")
    Image.alpha_composite(Image.new("RGBA", im.size, "white"), im.convert("RGBA")).convert("RGB").save(flat, dpi=(300, 300))
    if measure_png(flat).info["background"] != "white":
        fails.append("3c (control): a flattened copy was not read as white")
    # 4: an image that already has 40 pt is not rewritten at all
    p = os.path.join(d, "wide.png")
    synthetic_png(p, 300, border_pt=(40, 40, 40, 40))
    h0, t0 = _md5(p), os.stat(p).st_mtime_ns
    m = pad_png(p)
    n += 1
    if m.info["padded"] or _md5(p) != h0 or os.stat(p).st_mtime_ns != t0 or min(m) < 39.9:
        fails.append(f"4: a PNG with 40 pt all round was touched ({tuple(m)})")
    n += 1          # ... and neither is one that has just enough (29.3 pt): the slack is for what gets padded
    p = os.path.join(d, "just.png")
    synthetic_png(p, 300, border_pt=(29.3, 29.3, 29.3, 29.3))
    h0 = _md5(p)
    m = pad_png(p)
    if m.info["padded"] or _md5(p) != h0 or not (MIN_MARGIN_PT <= min(m) < MIN_MARGIN_PT + PAD_SLACK_PT):
        fails.append(f"4b: a PNG with 29.3 pt all round was touched ({tuple(m)})")
    # 5: never crops, and a side that has its margin keeps it
    p = os.path.join(d, "lop.png")
    synthetic_png(p, 300, border_pt=(100, 2, 2, 50))
    w0, h0 = Image.open(p).size
    m = pad_png(p)
    n += 1
    if not (abs(m[0] - 100) < 0.2 and abs(m[3] - 50) < 0.2 and m.info["added_px"][0] == 0 and m.info["added_px"][3] == 0
            and Image.open(p).size == (w0 + m.info["added_px"][2], h0 + m.info["added_px"][1]) and min(m) >= MIN_MARGIN_PT):
        fails.append(f"5: uneven borders: {tuple(m)}, added {m.info['added_px']}")
    # 6: no resolution in the file -> the fallback, or the exporter's own scale when that is finer; the report
    # says it was assumed; and whoever measures the file later without knowing the exporter still finds the margin
    for tag, assume, want in (("coarser exporter", 170.0, FALLBACK_DPI), ("finer exporter", 432.0, 432.0),
                              ("no hint", None, FALLBACK_DPI)):
        p = os.path.join(d, f"nodpi-{tag[:5]}.png")
        synthetic_png(p, want, state_dpi=False)
        m = pad_png(p, assume_dpi=assume)
        later = measure_png(p)
        n += 1
        if not (m.info["dpi_assumed"] and m.info["dpi"] == (want, want) and "ASSUMED" in report(m) and min(m) >= MIN_MARGIN_PT
                and min(later) >= MIN_MARGIN_PT and not later.short and "dpi" not in Image.open(p).info):
            fails.append(f"6 {tag}: {report(m)!r}; read again without the hint: {tuple(later)}; a resolution was "
                         f"written into a file that had none: {'dpi' in Image.open(p).info}")
    n += 1          # control: a file that states its resolution is not reported as assumed
    if "ASSUMED" in report(measure_png(os.path.join(d, "b300.png"))):
        fails.append("6 (control): a file with pHYs was reported as assumed")
    # 7: greyscale, palette and colour-keyed files; a blank one; a file that is not a PNG
    p = os.path.join(d, "grey.png")
    synthetic_png(p, 150, mode="L")
    m = pad_png(p)
    n += 1
    if Image.open(p).mode != "L" or min(m) < MIN_MARGIN_PT:
        fails.append(f"7a: greyscale: mode {Image.open(p).mode}, {tuple(m)}")
    p = os.path.join(d, "pal.png")
    synthetic_png(p, 150)
    Image.open(p).convert("P", palette=Image.Palette.ADAPTIVE, colors=4).save(p, dpi=(150, 150))
    m = pad_png(p)
    n += 1
    if min(m) < MIN_MARGIN_PT or m.info["background"] != "white" or min(other_ruler(p, (150, 150))) < MIN_MARGIN_PT:
        fails.append(f"7b: palette PNG: {tuple(m)}, background {m.info['background']}")
    p = os.path.join(d, "blank.png")
    Image.new("RGB", (50, 40), "white").save(p, dpi=(300, 300))
    h0 = _md5(p)
    m = pad_png(p)
    n += 1
    if not m.info["blank"] or _md5(p) != h0 or "nothing drawn" not in report(m):
        fails.append(f"7c: a blank PNG was padded or measured: {report(m)!r}")
    p = os.path.join(d, "not.png")
    Image.new("RGB", (50, 40), "white").save(p, "JPEG")
    n += 1
    if "not a PNG" not in padded_report(p):
        fails.append("7d: a JPEG named .png was not refused")
    # 9: what counts as drawing. Light ink (20 of 255 from the background) does, a speck within the tolerance
    # (5 of 255) does not -- on white and on a clear background; the line the 2026-12-12 ruler drew (grey < 245)
    from PIL import ImageDraw
    for tag, mode, bg, ink, faint, speck in (("white", "RGB", (255, 255, 255), (0, 0, 0), (235, 235, 235), (250, 250, 250)),
                                             ("clear", "RGBA", (0, 0, 0, 0), (0, 0, 0, 255), (0, 0, 0, 20), (0, 0, 0, 5))):
        p = os.path.join(d, f"faint-{tag}.png")
        im = Image.new(mode, (400, 300), bg)
        ImageDraw.Draw(im).rectangle([150, 120, 250, 180], fill=ink)
        ImageDraw.Draw(im).line([(100, 150), (150, 150)], fill=faint)       # reaches further left than the black
        im.putpixel((5, 5), speck)
        im.save(p, dpi=(72, 72))
        m = measure_png(p)
        n += 1
        if m.info["margins_px"] != (100, 120, 149, 119) or max(abs(a - b) for a, b in zip(m, other_ruler(p, m.info["dpi"]))) > 0.01:
            fails.append(f"9 {tag}: margins px {m.info['margins_px']}, want (100, 120, 149, 119): light ink must count, "
                         "a speck within the tolerance must not")
    # 8: the minimum is the page rule's number
    n += 1
    if abs(MIN_MARGIN_PT - 28.8) > 1e-12:
        fails.append(f"8: MIN_MARGIN_PT is {MIN_MARGIN_PT}, the rule says 28.8")
    return n


# Every offline PNG exporter of the skill, as a command line: (name, "pymol" when it needs PyMOL else None,
# argv, short_without). {out} is the PNG, {stem} the same without ".png", {d} a scratch directory.
# `short_without` says whether the exporter's own border is under 28.8 pt (measured 2026-12-13), so that
# --no-pad is a mutation control for it. Three exporters leave more than that by themselves (RDKit's
# reaction canvas 45-56 pt, the overlay step 71 pt, PyMOL 139 pt): for those the run only shows that the
# four numbers are printed and are the file's.
_EXPORTERS = [
    ("smi2img single (RDKit)", None, ["smi2img.py", "--smiles", "CC(=O)Oc1ccccc1C(=O)O", "--out", "{out}"], True),
    ("smi2img grid (RDKit)", None, ["smi2img.py", "--grid", "OB(O)c1ccccc1;CCCC[SnH](CCCC)CCCC", "--legends", "A;B",
                                       "--out", "{out}"], True),
    ("smi2img --engine indigo", None, ["smi2img.py", "--smiles", "CCCCCCCCCCCCCCCC(=O)O", "--engine", "indigo",
                                          "--out", "{out}"], True),
    ("indigo reaction", None, ["smi2img.py", "--rxn", "CC(=O)O.CCO>>CC(=O)OCC.O", "--out", "{out}"], True),
    ("scheme --rxn (RDKit)", None, ["reaction_scheme.py", "--rxn", "CC(=O)O.CCO>[H+]>CC(=O)OCC.O", "--out", "{out}"], False),
    ("scheme --route", None, ["reaction_scheme.py", "--route", "{d}/route.json", "--out", "{out}"], True),
    ("scheme --rows-spec", None, ["reaction_scheme.py", "--rows-spec", "{d}/rows.json", "--out", "{out}"], True),
    ("mechanism overlay (arrow_pushing)", None, ["arrow_pushing.py", "--spec", "{d}/step.json", "--out", "{out}"], False),
    ("cascade --overlay", None, ["mechanism_cascade.py", "--overlay", "--spec", "{d}/cascade.json", "--out", "{out}"], True),
    ("concept map", None, ["concept_diagram.py", "--spec", "{d}/concept.json", "--out", "{out}"], True),
    ("emf2png (builtin reader)", None, ["emf2png.py", "--in", "{d}/synth.emf", "--backend", "builtin", "--out", "{out}"], True),
    ("3D model (PyMOL)", "pymol", ["smi2mol3d.py", "--smiles", "C[C@@H](O)CC", "--out", "{stem}", "--png"], False),
    # through the router: `draw` hands --no-pad on as it is, `scheme` sends it by the environment
    ("studio draw", None, ["studio.py", "draw", "--smiles", "OB(O)c1ccccc1", "--out", "{out}"], True),
    ("studio scheme --steps", None, ["studio.py", "scheme", "--steps",
                                     "smiles=OC1CCCCC1;label=A || reagents=TBSCl || smiles=CC(C)(C)[Si](C)(C)OC1CCCCC1;label=B",
                                     "--out", "{out}"], True),
]
_EXPORTER_INPUTS = {
    "route.json": {"title": "", "steps": [{"smiles": "OC1CCCCC1", "label": "A"}, {"reagents": "TBSCl", "conditions": "imidazole"},
                                          {"smiles": "CC(C)(C)[Si](C)(C)OC1CCCCC1", "label": "B"}]},
    "rows.json": {"rows": [{"cells": [{"smiles": "OC1CCCCC1", "number": "1"}, {"above": "TBSCl", "below": "imidazole"},
                                      {"smiles": "CC(C)(C)[Si](C)(C)OC1CCCCC1", "number": "2"}]}]},
    "step.json": {"smiles": "CC(=O)OC", "arrows": [{"from": {"atom": 3}, "to": {"bond": [1, 3]}, "kind": "2e"}]},
    "cascade.json": {"title": "", "steps": [{"smiles": "CC(=O)OC", "arrows": []}, {"arrow": "->", "reagents": "H2O"},
                                            {"smiles": "CC(=O)O", "arrows": []}]},
    "concept.json": {"nodes": [{"id": "A", "label": "a"}, {"id": "B", "label": "b"}], "edges": [{"src": "A", "dst": "B"}]},
}


def run_exporters(d, python=None, only=None, verbose=False):
    """Run every offline exporter with and without --no-pad. -> [(name, printed, measured, printed_off,
    measured_off, short_without, error)] -- the selftest's material and the table of the v47 report."""
    import json
    import subprocess
    here = os.path.dirname(os.path.abspath(__file__))
    for name, spec in _EXPORTER_INPUTS.items():
        with open(os.path.join(d, name), "w") as fh:
            json.dump(spec, fh)
    import emf2png
    with open(os.path.join(d, "synth.emf"), "wb") as fh:
        fh.write(emf2png._synth_emf())
    rows = []
    env = {k: v for k, v in os.environ.items() if k != NO_PAD_ENV}
    for i, (name, needs, cmd, short_without) in enumerate(_EXPORTERS):
        if only and only not in name:
            continue
        if needs == "pymol":
            try:
                import smi2mol3d
                where = smi2mol3d.PYMOL
            except Exception as ex:
                where = f"smi2mol3d ({type(ex).__name__})"
            if not os.path.exists(where):
                rows.append((name, None, None, None, None, short_without, f"SKIP: {where} is not on this machine"))
                continue
        got = []
        for tag, extra in (("pad", []), ("off", ["--no-pad"])):
            out = os.path.join(d, f"x{i}-{tag}.png")
            argv = ([python or sys.executable, os.path.join(here, cmd[0])]
                    + [c.format(out=out, stem=out[:-4], d=d) for c in cmd[1:]] + extra)
            r = subprocess.run(argv, capture_output=True, text=True, env=env)
            line = next((ln for ln in r.stdout.splitlines() if ln.startswith("wrote ") and out in ln), "")
            if verbose:
                print(f"    {name} [{tag}]: {line or (r.stderr.strip().splitlines() or ['(no output)'])[-1]}")
            if r.returncode != 0 or not os.path.exists(out):
                got.append((None, None, (r.stderr.strip().splitlines() or ["no output"])[-1]))
                continue
            m = measure_png(out, assume_dpi=_stated_dpi(line))
            got.append((printed_margins(line), tuple(m), None))
        rows.append((name, got[0][0], got[0][1], got[1][0], got[1][1], short_without, got[0][2] or got[1][2]))
    return rows


def _stated_dpi(line):
    """The resolution a report line states (for a file that carries none, the exporter's own)."""
    import re
    m = re.search(r"pt at ([\d.]+)(?: x [\d.]+)? dpi", line or "")
    return float(m.group(1)) if m else None


def _selftest_exporters(d, fails):
    n = 0
    for name, printed, measured, printed_off, measured_off, short_without, err in run_exporters(d):
        if err and err.startswith("SKIP"):
            print(f"  [SKIP] exporter {name}: {err[6:]}")
            continue
        n += 1
        if err:
            fails.append(f"exporter {name}: did not run ({err})")
            continue
        if printed is None or min(measured) < MIN_MARGIN_PT or max(abs(a - b) for a, b in zip(printed, measured)) > 0.051:
            fails.append(f"exporter {name}: printed {printed}, the file measures {measured} (all four must be "
                         f">= {MIN_MARGIN_PT} and the line must state them)")
        n += 1          # MUTATION CONTROL: --no-pad leaves the exporter's own border, and says its numbers too
        if printed_off is None or max(abs(a - b) for a, b in zip(printed_off, measured_off)) > 0.051 \
                or (short_without and min(measured_off) >= MIN_MARGIN_PT):
            fails.append(f"exporter {name} --no-pad (mutation): printed {printed_off}, the file measures {measured_off}"
                         + ("; it was expected under the minimum" if short_without else ""))
    return n


def selftest(exporters=True):
    import shutil
    import tempfile
    fails = []
    d = tempfile.mkdtemp(prefix="pngmargin_")
    try:
        n = _selftest_unit(d, fails)
        n_exp = _selftest_exporters(d, fails) if exporters else 0
    finally:
        shutil.rmtree(d, ignore_errors=True)
    for f in fails:
        print("  [FAIL]", f)
    if fails:
        print(f"SELFTEST FAILED -- {len(fails)} of {n + n_exp}")
        return 1
    print(f"SELFTEST OK -- {n + n_exp}/{n + n_exp}: {n} on synthetic PNGs (incl. 4 mutation controls and 2 controls)"
          + (f", {n_exp} on {n_exp // 2} offline exporters (each once padded, once with --no-pad as its control)"
             if exporters else "; exporters not run (--quick)"))
    return 0


def main():
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("files", nargs="*", help="PNG file(s) to measure")
    ap.add_argument("--pad", action="store_true", help="pad each file in place before measuring")
    ap.add_argument("--min-pt", type=float, default=MIN_MARGIN_PT, help="minimum margin in pt (default 28.8)")
    ap.add_argument("--assume-dpi", type=float, help="what the renderer drew at, for a file that states no resolution; "
                                                     f"used when finer than {FALLBACK_DPI:g} dpi, which is taken otherwise")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--quick", action="store_true", help="with --selftest: synthetic PNGs only, no exporter is run")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest(exporters=not a.quick))
    if not a.files:
        ap.error("give PNG file(s), or --selftest")
    short = 0
    for f in a.files:
        m = (pad_png if a.pad else measure_png)(f, min_pt=a.min_pt, assume_dpi=a.assume_dpi)
        short += bool(m.short)
        print(f"{f}  ({m.info['px'][0]}x{m.info['px'][1]} px, {m.info['background']} background)  {report(m)}")
    sys.exit(1 if short else 0)


if __name__ == "__main__":
    main()
