#!/usr/bin/env python3
"""Reproducibly generate the 7 original v1.2.0 active-site & metalloenzyme examples
(.cdxml + .spec.json + .asr_sidecar.json + crisp standalone publication SVGs) plus
3 ChemDraw 22 round-trip probe CDXMLs, and verify all examples across 6 CDXML gates.

Pure Python stdlib; zero external dependencies required.
"""
from __future__ import annotations

import html
import json
import math
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VALS = ROOT / "scripts" / "validators"
sys.path.insert(0, str(VALS))

import golden_active_site_builder as GASB
import metallocluster_templates as MCT
import asr_checker as ASR
import iupac_gr16_checker as GR16
import iupac_gr212_conflict_checker as G212
import cdxml_roundtrip as RT
import proton_gate as PG
import cage_perspective_halo as CPH

OUT_ASSETS = ROOT / "assets" / "examples_v12"
OUT_PROBES = ROOT / "examples" / "cd22_roundtrip_probes"

_Z_SYM = {
    "1": "H", "5": "B", "6": "C", "7": "N", "8": "O", "9": "F",
    "15": "P", "16": "S", "17": "Cl", "25": "Mn", "26": "Fe",
    "27": "Co", "28": "Ni", "29": "Cu", "30": "Zn", "35": "Br", "42": "Mo",
}
_EL_COLOR = {
    "N": "#1d4ed8", "O": "#dc2626", "S": "#b45309", "Fe": "#9a3412",
    "P": "#7c3aed", "Cl": "#15803d", "Cu": "#c2410c", "Zn": "#475569",
}


def _xy(s: str | None) -> tuple[float, float] | None:
    if not s:
        return None
    parts = s.split()
    return (float(parts[0]), float(parts[1])) if len(parts) >= 2 else None


def _draw_arrowhead(x1: float, y1: float, x2: float, y2: float, color: str, size: float = 5.2) -> str:
    dx, dy = x2 - x1, y2 - y1
    L = math.hypot(dx, dy)
    if L < 1e-3:
        return ""
    ux, uy = dx / L, dy / L
    bx, by = x2 - ux * size, y2 - uy * size
    px, py = -uy * (size * 0.45), ux * (size * 0.45)
    return (
        f'<polygon points="{x2:.2f},{y2:.2f} {bx+px:.2f},{by+py:.2f} {bx-px:.2f},{by-py:.2f}" '
        f'fill="{color}"/>'
    )


def _norm_label(lbl: str, charge: str, ox: str) -> str:
    if charge == "-1" and "-" not in lbl and "\u207b" not in lbl:
        lbl += "\u207b"
    elif charge == "1" and "+" not in lbl and "\u207a" not in lbl:
        lbl += "\u207a"
    if ox:
        lbl = f"{lbl}({ox})"
    return lbl


def cdxml_to_svg(cdxml_path: Path, title: str, subtitle: str = "", scale: float = 1.0) -> str:
    """Render an ACS-1996 CDXML document to a tight, margin-safe, crisp vector SVG."""
    root = ET.parse(cdxml_path).getroot()
    nested = {c for n in root.iter("n") for c in n.findall("fragment")}

    raw_nodes: dict[str, dict] = {}
    bonds: list[ET.Element] = []
    for fr in root.iter("fragment"):
        if fr in nested:
            continue
        for n in fr.findall("n"):
            nid = n.get("id")
            p = _xy(n.get("p"))
            if not nid or not p:
                continue
            raw_lbl = "".join(n.find("t").itertext()).strip() if n.find("t") is not None else ""
            el = n.get("Element", "6")
            sym = _Z_SYM.get(el, el)
            if not raw_lbl and (el != "6" or n.get("Charge") or n.get("Label")):
                raw_lbl = n.get("Label") or sym
            lbl = _norm_label(raw_lbl, n.get("Charge", ""), n.get("ox_state", "")) if raw_lbl else ""
            raw_nodes[nid] = {
                "x": p[0] * scale, "y": p[1] * scale, "sym": sym, "label": lbl,
                "ext_cp": n.get("NodeType") == "ExternalConnectionPoint",
            }
        bonds.extend(fr.findall("b"))

    raw_texts: list[tuple[float, float, str]] = []
    for pg in root.findall("page"):
        for t in pg.findall("t"):
            p = _xy(t.get("p"))
            txt = "".join(t.itertext()).strip()
            if p and txt:
                raw_texts.append((p[0] * scale, p[1] * scale, txt))

    # Measure real visual extent of ALL nodes, labels, free texts, arcs, curves
    xs, ys = [], []
    for n in raw_nodes.values():
        half_w = max(len(n["label"]) * 3.1, 4.0)
        xs.extend([n["x"] - half_w, n["x"] + half_w])
        ys.extend([n["y"] - 8.0, n["y"] + 8.0])
    for tx, ty, txt in raw_texts:
        xs.extend([tx - 2.0, tx + len(txt) * 5.6 + 4.0])
        ys.extend([ty - 10.0, ty + 4.0])

    # Collect scaled graphic primitives
    arcs_s = []
    lines_s = []
    curves_s = []
    for g in root.iter("graphic"):
        gt = g.get("GraphicType", "")
        vals = [float(v) for v in (g.get("BoundingBox") or "").split()]
        if len(vals) != 4:
            continue
        if gt == "Arc":
            x1, y1, x2, y2 = vals
            cx = (x1 + x2) / 2.0 * scale
            rx = max(abs(x2 - x1) / 2.0 * scale, 26.0 * scale)
            ry = rx * 0.34
            # Place arc cleanly cradling just below the lowest residue text
            cy = (max(ys) + 18.0) if ys else (max(y1, y2) * scale)
            arcs_s.append((cx, cy, rx, ry))
            xs.extend([cx - rx - 4, cx + rx + 4])
            ys.extend([cy - ry - 4, cy + 6])
        elif gt == "Line":
            lines_s.append((vals[0] * scale, vals[1] * scale, vals[2] * scale, vals[3] * scale, g.get("LineType") == "Dashed"))
            xs.extend([vals[0] * scale, vals[2] * scale])
            ys.extend([vals[1] * scale, vals[3] * scale])
    for c in root.iter("curve"):
        pts_raw = [float(v) * scale for v in (c.get("CurvePoints") or "").split()]
        if len(pts_raw) >= 4:
            pairs = [(pts_raw[i], pts_raw[i + 1]) for i in range(0, len(pts_raw) - 1, 2)]
            tags = {t.get("Name"): t.get("Value") for t in c.findall("objecttag")}
            curves_s.append((pairs, tags.get("role") == "pocket_arc", c.get("LineType") == "Dashed"))
            xs.extend(p[0] for p in pairs)
            ys.extend(p[1] for p in pairs)

    min_x, max_x = (min(xs), max(xs)) if xs else (0.0, 220.0)
    min_y, max_y = (min(ys), max(ys)) if ys else (0.0, 140.0)

    margin = 30.0
    hdr_h = 42.0
    content_w = max_x - min_x + 2 * margin
    content_h = max_y - min_y + 2 * margin
    # Ensure header title + subtitle always fit comfortably without truncation
    min_hdr_w = max(len(title) * 6.8 + 28, len(subtitle) * 5.2 + 28, 300.0)
    vw = max(content_w, min_hdr_w)
    vh = hdr_h + max(content_h, 130.0)
    extra_x = (vw - (max_x - min_x)) / 2.0
    extra_y = (vh - hdr_h - (max_y - min_y)) / 2.0
    ox = extra_x - min_x
    oy = hdr_h + extra_y - min_y

    elems: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {vw:.1f} {vh:.1f}" '
        f'width="{vw*1.8:.0f}" height="{vh*1.8:.0f}" font-family="Helvetica, Arial, sans-serif">',
        f'<rect x="0.6" y="0.6" width="{vw-1.2:.1f}" height="{vh-1.2:.1f}" rx="10" fill="#ffffff" stroke="#e2e8f0" stroke-width="1.2"/>',
        f'<path d="M 10 0.6 H {vw-10:.1f} Q {vw-0.6:.1f} 0.6 {vw-0.6:.1f} 10 V {hdr_h:.1f} H 0.6 V 10 Q 0.6 0.6 10 0.6 Z" fill="#f8fafc"/>',
        f'<line x1="0.6" y1="{hdr_h:.1f}" x2="{vw-0.6:.1f}" y2="{hdr_h:.1f}" stroke="#e2e8f0" stroke-width="1"/>',
        f'<text x="14" y="18.5" font-size="11.2" font-weight="700" fill="#0f172a">{html.escape(title)}</text>',
        f'<text x="14" y="33.0" font-size="8.7" fill="#64748b">{html.escape(subtitle)}</text>',
    ]

    # Pocket arcs & lines
    for cx, cy, rx, ry in arcs_s:
        elems.append(
            f'<path d="M {cx+ox-rx:.1f} {cy+oy:.1f} A {rx:.1f} {ry:.1f} 0 0 1 {cx+ox+rx:.1f} {cy+oy:.1f}" '
            f'fill="none" stroke="#cbd5e1" stroke-width="1.35" stroke-dasharray="4 3"/>'
        )
    for x1, y1, x2, y2, dashed in lines_s:
        dash = ' stroke-dasharray="3 2.5"' if dashed else ""
        elems.append(
            f'<line x1="{x1+ox:.2f}" y1="{y1+oy:.2f}" x2="{x2+ox:.2f}" y2="{y2+oy:.2f}" '
            f'stroke="#64748b" stroke-width="1.0"{dash}/>'
        )
    for pairs, is_pocket, dashed in curves_s:
        d = "M " + " L ".join(f"{x+ox:.2f} {y+oy:.2f}" for x, y in pairs)
        stroke = "#94a3b8" if is_pocket else "#475569"
        sw = "1.4" if is_pocket else "0.95"
        dash = ' stroke-dasharray="4 3"' if (is_pocket or dashed) else ""
        elems.append(f'<path d="{d}" fill="none" stroke="{stroke}" stroke-width="{sw}"{dash}/>')

    # Back crossing bonds first, then front bonds with subtle white halo
    crossing_ids = {b.get("id") for b in bonds if b.get("CrossingBonds")}
    ordered = [b for b in bonds if b.get("id") in crossing_ids] + [b for b in bonds if b.get("id") not in crossing_ids]
    for b in ordered:
        a_id, e_id = b.get("B"), b.get("E")
        if a_id not in raw_nodes or e_id not in raw_nodes:
            continue
        a, e = raw_nodes[a_id], raw_nodes[e_id]
        x1, y1, x2, y2 = a["x"] + ox, a["y"] + oy, e["x"] + ox, e["y"] + oy
        dx, dy = x2 - x1, y2 - y1
        L = math.hypot(dx, dy) or 1.0
        ux, uy = dx / L, dy / L
        nx, ny = -uy, ux
        order = (b.get("Order") or "1").lower()
        is_cross = b.get("id") in crossing_ids
        if (not is_cross) and crossing_ids:
            elems.append(
                f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
                f'stroke="#ffffff" stroke-width="4.2" stroke-linecap="round"/>'
            )
        if order == "hydrogen":
            elems.append(
                f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
                f'stroke="#0284c7" stroke-width="1.25" stroke-dasharray="3 2.5"/>'
            )
        elif order == "dative":
            sx2, sy2 = x2 - ux * 8.5, y2 - uy * 8.5
            elems.append(
                f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{sx2:.2f}" y2="{sy2:.2f}" '
                f'stroke="#7c3aed" stroke-width="1.3"/>'
            )
            elems.append(_draw_arrowhead(x1, y1, x2 - ux * 6.0, y2 - uy * 6.0, "#7c3aed", 5.2))
        elif order == "2":
            off = 1.9
            elems.append(
                f'<line x1="{x1+nx*off:.2f}" y1="{y1+ny*off:.2f}" x2="{x2+nx*off:.2f}" y2="{y2+ny*off:.2f}" '
                f'stroke="#0f172a" stroke-width="1.2"/>'
            )
            elems.append(
                f'<line x1="{x1-nx*off:.2f}" y1="{y1-ny*off:.2f}" x2="{x2-nx*off:.2f}" y2="{y2-ny*off:.2f}" '
                f'stroke="#0f172a" stroke-width="1.2"/>'
            )
        else:
            col = "#64748b" if is_cross else "#0f172a"
            sw = "1.1" if is_cross else "1.3"
            elems.append(
                f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
                f'stroke="{col}" stroke-width="{sw}" stroke-linecap="round"/>'
            )

    # Atom labels with white knockout pills
    for n in raw_nodes.values():
        x, y = n["x"] + ox, n["y"] + oy
        if n["ext_cp"]:
            elems.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="2.8" fill="#ffffff" stroke="#0f172a" stroke-width="1.1"/>')
            continue
        if not n["label"]:
            continue
        lbl = n["label"]
        bw = max(len(lbl) * 5.6 + 3.4, 10.5)
        col = _EL_COLOR.get(n["sym"], "#0f172a")
        elems.append(f'<rect x="{x-bw/2:.2f}" y="{y-5.6:.2f}" width="{bw:.2f}" height="11.2" rx="2" fill="#ffffff"/>')
        elems.append(
            f'<text x="{x:.2f}" y="{y+3.3:.2f}" text-anchor="middle" '
            f'font-size="9.4" font-weight="600" fill="{col}">{html.escape(lbl)}</text>'
        )

    # Free text labels
    for tx, ty, txt in raw_texts:
        is_dist = "Å" in txt
        col = "#0284c7" if is_dist else "#1e293b"
        wt = "700" if txt[:3] in {"Ser", "His", "Asp", "Glu", "Cys", "Lys", "PLP", "SAM", "ACP", "PCP"} else "500"
        elems.append(
            f'<text x="{tx+ox:.2f}" y="{ty+oy:.2f}" font-size="9.6" font-weight="{wt}" fill="{col}">'
            f'{html.escape(txt)}</text>'
        )

    elems.append("</svg>")
    return "\n".join(elems) + "\n"


TITLES = {
    "golden_01_serine_protease_triad.cdxml": ("Ser195–His57–Asp102 Catalytic Triad", "ASR-* validated · pocket arc · X-ray provenance (PDB:1ACB)", 1.0),
    "golden_02_plp_lys_schiff_base.cdxml": ("PLP–Lys258 Internal Aldimine", "active-end expanded · Asp222 salt bridge (GR7-001)", 1.0),
    "golden_03_cys_acyl_enzyme.cdxml": ("Cys151–His176 Acyl-Enzyme Thioester", "covalent intermediate · oxyanion hole NH H-bonds", 1.0),
    "golden_04_acp_ppant_tether.cdxml": ("ACP–Ser36 Phosphopantetheine Tether", "wavy_arm mode · avoids ACP nickname expansion trap", 1.0),
    "rsam_4fe4s.cdxml": ("[4Fe–4S] Radical SAM Cubane", "designed_crossing halo · dative N + anionic Cys-S⁻", 1.65),
    "p450_cpd_i.cdxml": ("P450 Compound I (Fe(IV)=O)", "porphyrin core · axial Cys thiolate · oxidation state tag", 1.55),
    "facial_triad.cdxml": ("2-His-1-Carboxylate Facial Triad", "non-heme Fe(IV)=O · 2× dative His-N · 2-OG / O2 sites", 1.55),
}


def main() -> int:
    OUT_ASSETS.mkdir(parents=True, exist_ok=True)
    OUT_PROBES.mkdir(parents=True, exist_ok=True)

    GASB.build_golden_examples(OUT_ASSETS)
    GASB.build_cd22_roundtrip_probes(OUT_PROBES)
    for kind, fn in [("rsam_4fe4s", "rsam_4fe4s.cdxml"), ("p450_cpd_i", "p450_cpd_i.cdxml"), ("facial_triad", "facial_triad.cdxml")]:
        xml_s = getattr(MCT, {"rsam_4fe4s": "build_rsam_4fe4s_cdxml", "p450_cpd_i": "build_p450_compound_i_cdxml", "facial_triad": "build_facial_triad_cdxml"}[kind])()
        (OUT_ASSETS / fn).write_text(xml_s, encoding="utf-8")

    gallery_meta = []
    for fn, (title, sub, sc) in TITLES.items():
        cdx = OUT_ASSETS / fn
        svg = cdxml_to_svg(cdx, title, sub, scale=sc)
        svg_path = cdx.with_suffix(".svg")
        svg_path.write_text(svg, encoding="utf-8")
        spec_p = cdx.with_suffix(".spec.json")
        spec = json.loads(spec_p.read_text()) if spec_p.exists() else None
        errs = (
            ASR.check_cdxml(cdx, spec=spec)["error_count"]
            + sum(1 for i in GR16.check_cdxml(cdx).get("issues", []) if i.get("severity") == "ERROR")
            + sum(1 for i in G212.check_cdxml(cdx).get("issues", []) if i.get("severity") == "ERROR")
            + PG.check_cdxml(cdx, mode="enzyme").get("n_hits", 0)
            + len(RT.audit_roundtrip_fidelity(RT.cdxml_to_step(cdx)).get("issues", []))
            + CPH.check_cage_and_curves(cdx).get("error_count", 0)
        )
        assert errs == 0, f"{fn} failed cross-validation: errs={errs}"
        gallery_meta.append({"cdxml": fn, "svg": svg_path.name, "title": title, "subtitle": sub, "gate_errors": errs})
        print(f"OK {fn} -> {svg_path.name} ({len(svg)} B, 6-gate errors=0)")

    (OUT_ASSETS / "manifest.json").write_text(json.dumps(gallery_meta, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
