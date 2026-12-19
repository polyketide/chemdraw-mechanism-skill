#!/usr/bin/env python3
"""IUPAC GR-1.6 / GR-1.2 bond-spacing and line-width checker for CDXML and vector PDF.

Reference: J. Brecher, "Graphical representation standards for chemical structure
diagrams (IUPAC Recommendations 2008)", Pure Appl. Chem. 2008, 80(2), 277-410.
License: MIT. Standard library only; the PDF tier optionally uses PyMuPDF.

Spacing precedence per bond (first match wins):
  bond BondSpacingAbs > bond BondSpacing > header BondSpacingAbs > header BondSpacing.
An absolute pt value describes what is actually drawn, so it beats a percentage at
the same level. Percentages are taken relative to the header BondLength (or the
median measured bond length), then divided by the bond's own measured length.
"""
import argparse
import json
import math
import statistics
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

IUPAC_GR16_MAX_SPACING_FRAC = 0.33
IUPAC_GR16_MIN_SPACING_FRAC = 0.08
ACS1996_TARGET_SPACING_FRAC = 0.18
IUPAC_GR12_MIN_LINE_WIDTH_PT = 0.50
ACS_WARN_TOL_FRAC = 0.06
DEFAULT_LINE_WIDTH_PT = 0.60
MAX_ISSUES = 50
EPS = 1e-9


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _pt(s):
    parts = (s or "").split()
    if len(parts) < 2:
        return None
    x, y = _f(parts[0]), _f(parts[1])
    return None if x is None or y is None else (x, y)


def _sev(sev, measure_only):
    return "INFO_MEASURE" if (measure_only and sev == "ERROR") else sev


def _issue(rule, sev, msg, bond_id=None, order=None, frac=None, gap=None):
    return {"rule": rule, "severity": sev, "bond_id": bond_id, "order": order,
            "spacing_frac": None if frac is None else round(frac, 4),
            "clear_gap_pt": None if gap is None else round(gap, 4), "message": msg}


def _finish(res, issues):
    res["ok"] = not any(i["severity"] == "ERROR" for i in issues)
    res["total_issues"] = len(issues)
    res["issues"] = issues[:MAX_ISSUES]
    return res


def _r(v, n=4):
    return None if v is None else round(v, n)


# ---------------------------------------------------------------- Tier A: CDXML
def check_cdxml(path, *, max_frac=IUPAC_GR16_MAX_SPACING_FRAC, min_frac=IUPAC_GR16_MIN_SPACING_FRAC,
                target_frac=ACS1996_TARGET_SPACING_FRAC, min_line_width=IUPAC_GR12_MIN_LINE_WIDTH_PT,
                measure_only=False):
    path = Path(path)
    res = {"file": str(path), "tier": "cdxml", "ok": True, "measure_only": bool(measure_only),
           "header": {}, "stats": {}, "issues": []}
    try:
        root = ET.parse(str(path)).getroot()
    except (ET.ParseError, OSError) as exc:
        return _finish(res, [_issue("CDXML_PARSE", "ERROR", f"cannot parse CDXML: {exc}")])

    hdr = {"BondSpacing_pct": _f(root.get("BondSpacing")),
           "BondSpacingAbs_pt": _f(root.get("BondSpacingAbs")),
           "BondLength_pt": _f(root.get("BondLength")),
           "LineWidth_pt": _f(root.get("LineWidth"))}
    res["header"] = hdr
    issues = []

    gnodes = {}
    for n in root.iter("n"):
        p = _pt(n.get("p"))
        if n.get("id") and p:
            gnodes[n.get("id")] = p

    bonds = []
    nested_frags = {c for n in root.iter("n") for c in n.findall("fragment")}
    for frag in root.iter("fragment"):
        if frag in nested_frags:
            continue  # skip hidden superatom/Nickname internal coordinates (e.g. SCoA 1.15 pt)
        local = {n.get("id"): _pt(n.get("p")) for n in frag.findall("n") if n.get("id")}
        for b in frag.findall("b"):
            pa = local.get(b.get("B")) or gnodes.get(b.get("B"))
            pb = local.get(b.get("E")) or gnodes.get(b.get("E"))
            blen = math.hypot(pb[0] - pa[0], pb[1] - pa[1]) if pa and pb else None
            bonds.append((b, blen))

    lens = [L for _, L in bonds if L]
    median_len = statistics.median(lens) if lens else None
    ref_len = hdr["BondLength_pt"] or median_len
    hdr_lw = hdr["LineWidth_pt"]
    base_lw = hdr_lw if hdr_lw is not None else DEFAULT_LINE_WIDTH_PT

    if hdr_lw is not None and hdr_lw < min_line_width - EPS:
        issues.append(_issue("GR12_LINE_WIDTH_LT_05", _sev("ERROR", measure_only),
                             f"header LineWidth {hdr_lw:.3f} pt < {min_line_width:.2f} pt"))

    mult = [(b, L) for b, L in bonds if (b.get("Order") or "1").strip() in ("2", "3")]
    if mult and hdr["BondSpacing_pct"] is None and hdr["BondSpacingAbs_pt"] is None:
        issues.append(_issue("GR16_MISSING_HEADER", "WARN",
                             f"{len(mult)} multiple bonds but no header BondSpacing/BondSpacingAbs"))

    fracs, gaps, mult_lens = [], [], []
    for b, L in bonds:
        bid, order = b.get("id"), (b.get("Order") or "1").strip()
        blw = _f(b.get("LineWidth"))
        lw = blw if blw is not None else base_lw
        if blw is not None and blw < min_line_width - EPS:
            issues.append(_issue("GR12_LINE_WIDTH_LT_05", _sev("ERROR", measure_only),
                                 f"bond LineWidth {blw:.3f} pt < {min_line_width:.2f} pt", bid, order))
        if order not in ("2", "3"):
            continue
        if L:
            mult_lens.append(L)
        babs, bpct = _f(b.get("BondSpacingAbs")), _f(b.get("BondSpacing"))
        basis = ref_len or L
        if babs is not None:
            sp, src = babs, "bond_abs"
        elif bpct is not None and basis:
            sp, src = bpct / 100.0 * basis, "bond_pct"
        elif hdr["BondSpacingAbs_pt"] is not None:
            sp, src = hdr["BondSpacingAbs_pt"], "header_abs"
        elif hdr["BondSpacing_pct"] is not None and basis:
            sp, src = hdr["BondSpacing_pct"] / 100.0 * basis, "header_pct"
        else:
            continue
        denom = L or ref_len
        frac = sp / denom if denom else None
        gap = sp - lw
        gaps.append(gap)
        if frac is not None:
            fracs.append(frac)
        tag = f"[{src}] spacing {sp:.3f} pt, L {denom or 0:.3f} pt, lw {lw:.2f} pt"
        if gap <= 0.0:
            issues.append(_issue("GR16_MERGED_LINES", _sev("ERROR", measure_only),
                                 f"parallel lines merge (clear gap {gap:.3f} pt) {tag}", bid, order, frac, gap))
        if frac is None:
            continue
        if frac > max_frac + EPS:
            issues.append(_issue("GR16_SPACING_GT_33", _sev("ERROR", measure_only),
                                 f"spacing {frac:.1%} > {max_frac:.0%} {tag}", bid, order, frac, gap))
        elif frac < min_frac - EPS:
            issues.append(_issue("GR16_SPACING_LT_08", "WARN",
                                 f"spacing {frac:.1%} < {min_frac:.0%} {tag}", bid, order, frac, gap))
        elif abs(frac - target_frac) > ACS_WARN_TOL_FRAC + EPS:
            issues.append(_issue("ACS_SPACING_DEVIATION", "INFO",
                                 f"spacing {frac:.1%} deviates from ACS {target_frac:.0%} {tag}",
                                 bid, order, frac, gap))

    res["stats"] = {
        "n_bonds": len(bonds),
        "n_double": sum(1 for b, _ in mult if (b.get("Order") or "").strip() == "2"),
        "n_triple": sum(1 for b, _ in mult if (b.get("Order") or "").strip() == "3"),
        "median_bond_len_pt": _r(median_len, 3),
        "min_mult_bond_len_pt": _r(min(mult_lens), 3) if mult_lens else None,
        "max_spacing_frac": _r(max(fracs)) if fracs else None,
        "min_clear_gap_pt": _r(min(gaps)) if gaps else None,
    }
    return _finish(res, issues)


# ---------------------------------------------------------------- Tier B: PDF
def _load_fitz():
    try:
        import pymupdf as m  # type: ignore
        return m
    except ImportError:
        try:
            import fitz as m  # type: ignore
            return m
        except ImportError:
            return None


def check_pdf(path, *, max_frac=IUPAC_GR16_MAX_SPACING_FRAC, min_frac=IUPAC_GR16_MIN_SPACING_FRAC,
              min_line_width=IUPAC_GR12_MIN_LINE_WIDTH_PT, measure_only=False):
    fz = _load_fitz()
    res = {"file": str(path), "tier": "pdf", "available": fz is not None, "ok": True,
           "measure_only": bool(measure_only), "issues": []}
    if fz is None:
        return res
    segs = []
    try:
        doc = fz.open(str(path))
    except Exception as exc:  # noqa: BLE001
        return _finish(res, [_issue("PDF_OPEN", "ERROR", f"cannot open PDF: {exc}")])
    try:
        for pno, page in enumerate(doc):
            for d in page.get_drawings():
                w = d.get("width") or 0.0
                for it in d.get("items", []):
                    if it[0] != "l":
                        continue
                    p1, p2 = it[1], it[2]
                    dx, dy = p2.x - p1.x, p2.y - p1.y
                    L = math.hypot(dx, dy)
                    if 5.0 <= L <= 40.0 and w > 0:
                        segs.append((pno, p1.x, p1.y, dx / L, dy / L, L, float(w)))
    finally:
        doc.close()

    issues = []
    thin = [s for s in segs if s[6] < min_line_width - EPS]
    if thin:
        issues.append(_issue("GR12_PDF_LINE_WIDTH_LT_05", _sev("ERROR", measure_only),
                             f"{len(thin)} segments thinner than {min_line_width:.2f} pt "
                             f"(min {min(s[6] for s in thin):.3f} pt)"))
    segs = segs[:4000]
    cos_tol = math.cos(math.radians(2.0))
    fracs, gaps, n_pairs = [], [], 0
    for i, a in enumerate(segs):
        for b in segs[i + 1:]:
            if a[0] != b[0] or abs(a[3] * b[3] + a[4] * b[4]) < cos_tol:
                continue
            lmax, lmin = max(a[5], b[5]), min(a[5], b[5])
            if lmin < 0.75 * lmax:
                continue
            ux, uy = (a[3], a[4]) if a[5] >= b[5] else (b[3], b[4])

            def _proj(s):
                t0 = (s[1] - a[1]) * ux + (s[2] - a[2]) * uy
                t1 = t0 + s[5] * (s[3] * ux + s[4] * uy)
                return min(t0, t1), max(t0, t1)

            (a0, a1), (b0, b1) = _proj(a), _proj(b)
            if min(a1, b1) - max(a0, b0) < 0.6 * lmin:
                continue
            mx, my = b[1] + 0.5 * b[5] * b[3], b[2] + 0.5 * b[5] * b[4]
            d = abs((mx - a[1]) * (-uy) + (my - a[2]) * ux)
            if not (0.3 <= d <= 0.55 * lmax):
                continue
            frac = d / lmax
            if frac > 0.48:
                continue
            n_pairs += 1
            gap = d - 0.5 * (a[6] + b[6])
            fracs.append(frac)
            gaps.append(gap)
            where = f"page {a[0] + 1} near ({mx:.1f}, {my:.1f})"
            if gap <= 0.0:
                issues.append(_issue("GR16_PDF_MERGED_LINES", _sev("ERROR", measure_only),
                                     f"parallel lines merge (gap {gap:.3f} pt) {where}", frac=frac, gap=gap))
            if frac > max_frac + EPS:
                issues.append(_issue("GR16_PDF_SPACING_GT_33", _sev("ERROR", measure_only),
                                     f"spacing {frac:.1%} > {max_frac:.0%} (d={d:.3f}, L={lmax:.3f}) {where}",
                                     frac=frac, gap=gap))
            elif frac < min_frac - EPS:
                issues.append(_issue("GR16_PDF_SPACING_LT_08", "WARN",
                                     f"spacing {frac:.1%} < {min_frac:.0%} {where}", frac=frac, gap=gap))
    res.update({"n_segments": len(segs), "n_parallel_pairs": n_pairs,
                "median_spacing_frac": _r(statistics.median(fracs)) if fracs else None,
                "max_spacing_frac": _r(max(fracs)) if fracs else None,
                "min_clear_gap_pt": _r(min(gaps)) if gaps else None})
    return _finish(res, issues)


# ---------------------------------------------------------------- batch / selftest
def scan_dir(d, measure_only=False):
    d = Path(d)
    files = sorted(d.rglob("*.rendered.cdxml")) or sorted(d.rglob("*.cdxml"))
    results = [check_cdxml(f, measure_only=measure_only) for f in files]
    return {"dir": str(d), "n_files": len(results), "n_fail": sum(1 for r in results if not r["ok"]),
            "failing": [{"file": r["file"], "total_issues": r["total_issues"],
                         "rules": sorted({i["rule"] for i in r["issues"]})} for r in results if not r["ok"]]}


def _mk(hdr="", bond="", L=14.4, order="2"):
    return ('<?xml version="1.0" encoding="UTF-8"?>'
            f'<CDXML {hdr}><page id="1"><fragment id="2">'
            f'<n id="3" p="100 100"/><n id="4" p="{100 + L:.4f} 100"/>'
            f'<b id="5" B="3" E="4" Order="{order}" {bond}/></fragment></page></CDXML>')


def _has(res, rule, sev="ERROR"):
    return any(i["rule"] == rule and i["severity"] == sev for i in res["issues"])


def selftest():
    std = 'BondLength="14.40" LineWidth="0.60"'
    results = []
    with tempfile.TemporaryDirectory() as td:
        def run(name, text, **kw):
            p = Path(td) / f"{name}.cdxml"
            p.write_text(text, encoding="utf-8")
            return check_cdxml(p, **kw)

        r = run("t1", _mk(f'BondSpacing="18" {std}'))
        results.append(("acs18_clean", r["ok"] and r["issues"] == []))
        results.append(("edge33_ok", run("t2", _mk(f'BondSpacing="33" {std}'))["ok"]))
        results.append(("gt33_error", _has(run("t3", _mk(f'BondSpacing="35" {std}')), "GR16_SPACING_GT_33")))
        results.append(("merged_error", _has(run("t4", _mk(f'BondSpacing="3" {std}')), "GR16_MERGED_LINES")))
        r = run("t5", _mk(f'BondSpacing="18" BondSpacingAbs="2.6" {std}', L=7.0))
        results.append(("short_abs_error", _has(r, "GR16_SPACING_GT_33")))
        r = run("t6", _mk('BondSpacing="18" BondLength="14.40" LineWidth="0.40"', order="1"))
        results.append(("thin_line_error", _has(r, "GR12_LINE_WIDTH_LT_05")))
        r = run("t7", _mk(f'BondSpacing="18" {std}', bond='BondSpacing="40"'))
        results.append(("bond_override_error", _has(r, "GR16_SPACING_GT_33")))
        r = run("t8", _mk(f'BondSpacing="35" {std}'), measure_only=True)
        results.append(("measure_only", r["ok"] and not any(i["severity"] == "ERROR" for i in r["issues"])
                        and _has(r, "GR16_SPACING_GT_33", "INFO_MEASURE")))

        fz = _load_fitz()
        if fz is None:
            print("SKIP pdf tests (pymupdf not installed)")
        else:
            def pdf(name, d):
                doc = fz.open()
                pg = doc.new_page(width=200, height=200)
                pg.draw_line(fz.Point(100, 100), fz.Point(114.4, 100), width=0.6)
                pg.draw_line(fz.Point(101.2, 100 + d), fz.Point(113.2, 100 + d), width=0.6)
                p = Path(td) / f"{name}.pdf"
                doc.save(str(p))
                doc.close()
                return check_pdf(p)

            r = pdf("p18", 2.592)
            results.append(("pdf_18_ok", r["ok"] and r["n_parallel_pairs"] == 1))
            results.append(("pdf_40_error", _has(pdf("p40", 5.76), "GR16_PDF_SPACING_GT_33")))

    for name, ok in results:
        print(f"{'PASS' if ok else 'FAIL'} {name}")
    n_fail = sum(1 for _, ok in results if not ok)
    print(f"{len(results) - n_fail}/{len(results)} passed")
    return 0 if n_fail == 0 else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description="IUPAC GR-1.6/GR-1.2 bond spacing & line width checker")
    ap.add_argument("--cdxml")
    ap.add_argument("--pdf")
    ap.add_argument("--scan-dir")
    ap.add_argument("--measure-only", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        return selftest()
    out, ok = {}, True
    if a.cdxml:
        out["cdxml"] = check_cdxml(a.cdxml, measure_only=a.measure_only)
        ok &= out["cdxml"]["ok"]
    if a.pdf:
        out["pdf"] = check_pdf(a.pdf, measure_only=a.measure_only)
        ok &= out["pdf"]["ok"]
    if a.scan_dir:
        out["scan"] = scan_dir(a.scan_dir, measure_only=a.measure_only)
        ok &= out["scan"]["n_fail"] == 0
    if not out:
        ap.print_help()
        return 2
    print(json.dumps(out, indent=2, ensure_ascii=False))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
