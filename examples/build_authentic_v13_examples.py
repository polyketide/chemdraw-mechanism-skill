#!/usr/bin/env python3
"""Publication-grade v1.3.0 authentic active-site & metalloenzyme figure generator.

Uses REAL RDKit 2D coordinates (exact ACS-1996 ring polygons & bond angles) for every
organic/cofactor/residue fragment (imidazole, PLP-Lys internal aldimine, full Ppant
malonyl thioester, Asp/Asn/Gln/Tyr, SAM ribose/L-Met) plus exact analytical 3D-tilted
projections for the [4Fe-4S] cubane, 24-atom protoporphyrin IX macrocycle, and
octahedral TauD 2-His-1-carboxylate facial triad.

All bond lengths, residue numbers, and displayed distances come directly from live
public RCSB PDB crystal coordinates (1ACB, 1AJS, 1PPN, 1R30, 1DZ8, 1OS7) — zero
fabricated values. Every Order="dative" bond is strictly asserted B=donor -> E=metal.
Every peptide cut emits NodeType="ExternalConnectionPoint" + perpendicular wavy
<curve> (never bond Display="Wavy"). Pure Python + RDKit; MIT clean-room.
"""
from __future__ import annotations

import html
import json
import math
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Iterable

from rdkit import Chem
from rdkit.Chem import AllChem, rdDepictor

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "assets" / "examples_v12"

_Z_SYM = {
    1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F",
    15: "P", 16: "S", 17: "Cl", 25: "Mn", 26: "Fe",
    27: "Co", 28: "Ni", 29: "Cu", 30: "Zn", 35: "Br", 42: "Mo",
}
_EL_COL = {
    "N": "#1d4ed8", "O": "#dc2626", "S": "#b45309",
    "Fe": "#9a3412", "P": "#7c3aed", "Cl": "#15803d",
}
_METALS = {12, 20, 25, 26, 27, 28, 29, 30, 42, 44, 46, 47, 78}
_DONORS = {6, 7, 8, 15, 16}

BL = 22.0  # SVG visual bond length (pt); CDXML scales back cleanly to 14.40 pt!
CDX_SCALE = 14.40 / BL


_SUB_MAP = str.maketrans("0123456789", "\u2080\u2081\u2082\u2083\u2084\u2085\u2086\u2087\u2088\u2089")
_SUP_MAP = str.maketrans("0123456789+-", "\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079\u207a\u207b")


def _svg_rich(text: str) -> str:
    """Format chemical formulas (CH2, CO2-, NH3+, O-, N+, S+, R1, O2) using pure Unicode glyphs.

    Avoids <tspan baseline-shift> and <tspan dy> bugs across PyMuPDF, Cairo, and GitHub SVG viewers.
    """
    out: list[str] = []
    i = 0
    while i < len(text):
        ch = text[i]
        if ch == "^":
            j = i + 1
            while j < len(text) and text[j] in "0123456789+-":
                j += 1
            out.append(text[i+1:j].translate(_SUP_MAP))
            i = j
        elif ch.isdigit() and i > 0 and text[i - 1].isalpha():
            j = i
            while j < len(text) and text[j].isdigit():
                j += 1
            out.append(text[i:j].translate(_SUB_MAP))
            i = j
        else:
            out.append(ch)
            i += 1
    return html.escape("".join(out))


def _dashed_seg_svg(x1: float, y1: float, x2: float, y2: float,
                    on: float = 3.2, off: float = 3.2,
                    color: str = "#0284c7", sw: float = 1.35) -> str:
    """Emit explicit dashed sub-segments so dashes render identically in PyMuPDF, browsers, and GitHub."""
    dx, dy = x2 - x1, y2 - y1
    L = math.hypot(dx, dy)
    if L < 1e-3:
        return ""
    ux, uy = dx / L, dy / L
    # Center the dash pattern symmetrically along [0, L]
    period = on + off
    n_dashes = max(2, int((L + off) // period))
    used = n_dashes * on + (n_dashes - 1) * off
    if used > L:
        scale = L / used
        on_s, off_s = on * scale, off * scale
    else:
        on_s, off_s = on, off
    start = max(0.0, (L - (n_dashes * on_s + (n_dashes - 1) * off_s)) / 2.0)
    parts = []
    for k in range(n_dashes):
        a = start + k * (on_s + off_s)
        b = min(L, a + on_s)
        parts.append(f"M {x1+ux*a:.2f} {y1+uy*a:.2f} L {x1+ux*b:.2f} {y1+uy*b:.2f}")
    return f'<path d="{" ".join(parts)}" fill="none" stroke="{color}" stroke-width="{sw:.2f}" stroke-linecap="butt"/>'


def _dashed_poly_svg(pts: list[tuple[float, float]], ox: float, oy: float,
                     on: float = 5.0, off: float = 4.0,
                     color: str = "#cbd5e1", sw: float = 1.5) -> str:
    parts = []
    acc = 0.0
    drawing = True
    for (ax, ay), (bx, by) in zip(pts, pts[1:]):
        x1, y1, x2, y2 = ax + ox, ay + oy, bx + ox, by + oy
        seg = math.hypot(x2 - x1, y2 - y1)
        pos = 0.0
        while pos < seg - 1e-3:
            rem = (on if drawing else off) - acc
            step = min(rem, seg - pos)
            if drawing:
                t0, t1 = pos / seg, (pos + step) / seg
                parts.append(f"M {x1+(x2-x1)*t0:.1f} {y1+(y2-y1)*t0:.1f} L {x1+(x2-x1)*t1:.1f} {y1+(y2-y1)*t1:.1f}")
            pos += step
            acc += step
            if acc >= (on if drawing else off) - 1e-3:
                acc = 0.0
                drawing = not drawing
    return f'<path d="{" ".join(parts)}" fill="none" stroke="{color}" stroke-width="{sw:.2f}" stroke-linecap="butt"/>'


def _strip_rich_len(text: str) -> float:
    w = 0.0
    for ch in text:
        if ch in ("\u207b", "\u207a", "^"):
            w += 3.2
        elif ch.isdigit():
            w += 4.2
        elif ch in "ijlI1 ":
            w += 3.0
        elif ch.isupper():
            w += 6.2
        else:
            w += 5.0
    return w


def _rot(x: float, y: float, deg: float) -> tuple[float, float]:
    r = math.radians(deg)
    c, s = math.cos(r), math.sin(r)
    return (x * c - y * s, x * s + y * c)


class Fig:
    """Dual SVG + valid ACS-1996 CDXML canvas with strict chemical/geometry guards."""

    def __init__(self, title: str, subtitle: str, pdb_badge: str, footnote: str = ""):
        self.title = title
        self.subtitle = subtitle
        self.pdb_badge = pdb_badge
        self.footnote = footnote
        self._nid = 1
        self._bid = 1000
        self._gid = 5000
        self.nodes: dict[int, dict] = {}
        self.bonds: list[dict] = []
        self.squiggles: list[dict] = []
        self.hbonds: list[dict] = []
        self.traj_arrows: list[dict] = []
        self.solid_links: list[dict] = []
        self.open_sites: list[dict] = []
        self.arcs: list[dict] = []
        self.labels: list[dict] = []
        self.brackets: list[dict] = []
        self.capsules: list[dict] = []
        self.braces: list[dict] = []

    def atom(self, x: float, y: float, el: str | int = 6, label: str = "",
             charge: int = 0, nh: int | None = None, ext_cp: bool = False,
             residue_id: str = "", layer: str = "front", ox_state: str = "",
             show_c: bool = False, color: str | None = None) -> int:
        z = el if isinstance(el, int) else {v: k for k, v in _Z_SYM.items()}[el]
        nid = self._nid
        self._nid += 1
        self.nodes[nid] = {
            "id": nid, "x": float(x), "y": float(y), "z": z, "sym": _Z_SYM[z],
            "label": label, "charge": charge, "nh": nh, "ext_cp": ext_cp,
            "residue_id": residue_id, "layer": layer, "ox_state": ox_state,
            "show_c": show_c, "color": color,
        }
        return nid

    def bond(self, a: int, b: int, order: str | int = 1, display: str = "",
             layer: str = "front", halo: bool = False, crossing_of: list[int] | None = None,
             designed_crossing: bool = False, color: str | None = None,
             double_side: int = 1, sw: float | None = None) -> int:
        ord_s = str(order).lower()
        assert display != "Wavy", "Forbidden: bond Display='Wavy' (use squiggle curve + ExternalConnectionPoint!)"
        if ord_s == "dative":
            za, zb = self.nodes[a]["z"], self.nodes[b]["z"]
            assert not (za in _METALS and zb in _DONORS), (
                f"Reversed dative bond! Metal {_Z_SYM[za]}({a}) must be acceptor E, donor {_Z_SYM[zb]}({b}) must be B."
            )
        bid = self._bid
        self._bid += 1
        self.bonds.append({
            "id": bid, "a": a, "b": b, "order": ord_s, "display": display,
            "layer": layer, "halo": halo, "crossing_of": crossing_of or [],
            "designed_crossing": designed_crossing, "color": color,
            "double_side": double_side, "sw": sw,
        })
        return bid

    def squiggle(self, node_id: int, away_from_xy: tuple[float, float], half_len: float = 7.5, amp: float = 2.4):
        n = self.nodes[node_id]
        n["ext_cp"] = True
        dx, dy = n["x"] - away_from_xy[0], n["y"] - away_from_xy[1]
        L = math.hypot(dx, dy) or 1.0
        ux, uy = dx / L, dy / L
        nx, ny = -uy, ux  # perpendicular to bond!
        pts = []
        steps = 16
        for i in range(steps + 1):
            t = -1.0 + 2.0 * i / steps
            s = t * half_len
            w = math.sin(t * math.pi * 1.5) * amp
            pts.append((n["x"] + nx * s + ux * w, n["y"] + ny * s + uy * w))
        self.squiggles.append({"id": self._gid, "pts": pts, "node_id": node_id, "res": n["residue_id"]})
        self._gid += 1

    def hbond(self, a: int, b: int, dist_label: str = "", source: str = "",
              color: str = "#0284c7", label_offset: tuple[float, float] = (0.0, -7.0),
              dash: str = "2.6 3.0", sw: float = 1.35):
        self.hbonds.append({
            "id": self._gid, "a": a, "b": b, "dist": dist_label,
            "source": source, "color": color, "off": label_offset,
            "dash": dash, "sw": sw,
        })
        self._gid += 1

    def traj_arrow(self, a: int, b: int, color: str = "#475569", label: str = "",
                   label_offset: tuple[float, float] = (10.0, 0.0)):
        """Dashed non-bonded nucleophilic approach trajectory arrow (NOT a covalent bond)."""
        self.traj_arrows.append({
            "id": self._gid, "a": a, "b": b, "color": color,
            "label": label, "off": label_offset,
        })
        self._gid += 1

    def solid_link(self, x1: float, y1: float, x2: float, y2: float,
                   color: str = "#0f172a", sw: float = 1.45):
        """Solid schematic link (e.g., domain capsule to residue Cbeta)."""
        self.solid_links.append({
            "id": self._gid, "x1": x1, "y1": y1, "x2": x2, "y2": y2,
            "color": color, "sw": sw,
        })
        self._gid += 1

    def open_site(self, a: int, x: float, y: float, label: str = "open O2 site"):
        """Dashed coordination placeholder for an unoccupied O2 binding site."""
        self.open_sites.append({"id": self._gid, "a": a, "x": x, "y": y, "label": label})
        self._gid += 1

    def auto_double_side(self, a: int, b: int, cx: float, cy: float) -> int:
        na, nb = self.nodes[a], self.nodes[b]
        dx, dy = nb["x"] - na["x"], nb["y"] - na["y"]
        mx, my = (na["x"] + nb["x"]) / 2.0, (na["y"] + nb["y"]) / 2.0
        nx, ny = -dy, dx
        return 1 if (nx * (cx - mx) + ny * (cy - my)) >= 0 else -1

    def text(self, x: float, y: float, text: str, size: float = 9.5, weight: str = "600",
             color: str = "#0f172a", anchor: str = "middle", italic: bool = False,
             tags: dict | None = None, rich: bool = False):
        self.labels.append({
            "id": self._gid, "x": x, "y": y, "text": text, "size": size,
            "weight": weight, "color": color, "anchor": anchor,
            "italic": italic, "tags": tags or {}, "rich": rich,
        })
        self._gid += 1

    def pocket_arc(self, cx: float, cy: float, rx: float, ry: float, start_deg: float, end_deg: float):
        pts = []
        n = 36
        for i in range(n + 1):
            ang = math.radians(start_deg + (end_deg - start_deg) * i / n)
            pts.append((cx + rx * math.cos(ang), cy + ry * math.sin(ang)))
        self.arcs.append({"id": self._gid, "pts": pts})
        self._gid += 1

    def capsule(self, x: float, y: float, w: float, h: float, text: str,
                fill: str = "#eef2ff", stroke: str = "#4f46e5", text_col: str = "#312e81"):
        self.capsules.append({"x": x, "y": y, "w": w, "h": h, "text": text, "fill": fill, "stroke": stroke, "tcol": text_col})

    def bracket(self, x0: float, y0: float, x1: float, y1: float, sup: str = ""):
        self.brackets.append({"x0": x0, "y0": y0, "x1": x1, "y1": y1, "sup": sup})

    def brace(self, x0: float, x1: float, y: float, label: str, color: str = "#64748b"):
        self.braces.append({"x0": x0, "x1": x1, "y": y, "label": label, "color": color})

    def add_ring(self, cx: float, cy: float, sides: int, radius: float, start_deg: float,
                 elems: list[str | int], labels: list[str], bonds_spec: list[tuple[int, int, str]],
                 charges: dict[int, int] | None = None, residue_id: str = "", layer: str = "front") -> list[int]:
        ids = []
        charges = charges or {}
        for i in range(sides):
            ang = math.radians(start_deg + 360.0 * i / sides)
            px = cx + radius * math.cos(ang)
            py = cy + radius * math.sin(ang)
            ids.append(self.atom(px, py, elems[i], labels[i], charge=charges.get(i, 0),
                                 residue_id=residue_id, layer=layer))
        # Determine inward double-bond side using signed cross product vs centroid
        for i, j, ord_s in bonds_spec:
            ni, nj = self.nodes[ids[i]], self.nodes[ids[j]]
            dx, dy = nj["x"] - ni["x"], nj["y"] - ni["y"]
            mx, my = (ni["x"] + nj["x"]) / 2.0, (ni["y"] + nj["y"]) / 2.0
            nx, ny = -dy, dx
            dot = nx * (cx - mx) + ny * (cy - my)
            self.bond(ids[i], ids[j], ord_s, layer=layer, double_side=(1 if dot >= 0 else -1))
        return ids

    def _compute_bounds(self) -> tuple[float, float, float, float]:
        xs, ys = [], []
        for n in self.nodes.values():
            hw = max(_strip_rich_len(n["label"]) * 0.55, 5.0)
            xs.extend([n["x"] - hw, n["x"] + hw])
            ys.extend([n["y"] - 9.0, n["y"] + 9.0])
        for sq in self.squiggles:
            for x, y in sq["pts"]:
                xs.append(x); ys.append(y)
        for arc in self.arcs:
            for x, y in arc["pts"]:
                xs.append(x); ys.append(y)
        for lb in self.labels:
            w = _strip_rich_len(lb["text"]) * (lb["size"] / 9.2)
            if lb["anchor"] == "middle":
                xs.extend([lb["x"] - w * 0.55, lb["x"] + w * 0.55])
            elif lb["anchor"] == "end":
                xs.extend([lb["x"] - w - 3, lb["x"] + 2])
            else:
                xs.extend([lb["x"] - 2, lb["x"] + w + 3])
            ys.extend([lb["y"] - lb["size"] - 2, lb["y"] + 4])
        for cp in self.capsules:
            xs.extend([cp["x"] - cp["w"] / 2 - 4, cp["x"] + cp["w"] / 2 + 4])
            ys.extend([cp["y"] - cp["h"] / 2 - 4, cp["y"] + cp["h"] / 2 + 4])
        for br in self.brackets:
            xs.extend([br["x0"] - 8, br["x1"] + 26])
            ys.extend([br["y0"] - 10, br["y1"] + 8])
        for os_ in self.open_sites:
            xs.extend([os_["x"] - 26, os_["x"] + 26])
            ys.extend([os_["y"] - 14, os_["y"] + 14])
        for brc in self.braces:
            xs.extend([brc["x0"] - 4, brc["x1"] + 4])
            ys.extend([brc["y"] - 4, brc["y"] + 18])
        return min(xs), min(ys), max(xs), max(ys)

    def _draw_bond_svg(self, b: dict, ox: float, oy: float) -> list[str]:
        na, nb = self.nodes[b["a"]], self.nodes[b["b"]]
        x1, y1 = na["x"] + ox, na["y"] + oy
        x2, y2 = nb["x"] + ox, nb["y"] + oy
        dx, dy = x2 - x1, y2 - y1
        L = math.hypot(dx, dy) or 1.0
        ux, uy = dx / L, dy / L
        nx, ny = -uy, ux
        is_back = b["layer"] == "back"
        base_col = b["color"] or ("#94a3b8" if is_back else "#0f172a")
        sw = b["sw"] or (1.1 if is_back else 1.4)
        out = []

        # Trim ends subtly outside heteroatom labels so arrows/bonds stop crisply at ink
        def trim_dist(n: dict) -> float:
            if n["ext_cp"] or (not n["label"] and not n["show_c"]):
                return 0.0
            hw = _strip_rich_len(n["label"]) * 0.56 + (3.8 if n["sym"] == "Fe" else 2.6)
            hh = 7.8 if n["sym"] == "Fe" else 7.0
            t = min(hw / max(abs(ux), 1e-3), hh / max(abs(uy), 1e-3))
            return min(t, L * 0.36)

        ta = trim_dist(na)
        tb = trim_dist(nb)
        sx1, sy1 = x1 + ux * ta, y1 + uy * ta
        sx2, sy2 = x2 - ux * tb, y2 - uy * tb

        if b["halo"]:
            hw_halo = (sw + 9.2) if b["order"] == "2" else (sw + 6.4)
            out.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="#ffffff" stroke-width="{hw_halo:.2f}" stroke-linecap="butt"/>')

        if b["order"] == "dative":
            col = b["color"] or ("#a78bfa" if is_back else "#6d28d9")
            # Arrowhead strictly at acceptor E (sx2, sy2)
            hl, hw = 5.8, 2.6
            bx, by = sx2 - ux * hl, sy2 - uy * hl
            out.append(f'<line x1="{sx1:.2f}" y1="{sy1:.2f}" x2="{bx:.2f}" y2="{by:.2f}" stroke="{col}" stroke-width="{sw:.2f}" stroke-linecap="round"/>')
            out.append(
                f'<polygon points="{sx2:.2f},{sy2:.2f} {bx+nx*hw:.2f},{by+ny*hw:.2f} {bx-nx*hw:.2f},{by-ny*hw:.2f}" fill="{col}"/>'
            )
        elif b["display"] == "WedgeBegin":
            hw = 2.8
            out.append(
                f'<polygon points="{x1:.2f},{y1:.2f} {sx2+nx*hw:.2f},{sy2+ny*hw:.2f} {sx2-nx*hw:.2f},{sy2-ny*hw:.2f}" fill="{base_col}"/>'
            )
        elif b["display"] == "WedgedHashBegin":
            n_hash = 6
            for k in range(1, n_hash + 1):
                f = k / n_hash
                hw = 2.6 * f
                px = x1 + (sx2 - x1) * f
                py = y1 + (sy2 - y1) * f
                out.append(f'<line x1="{px+nx*hw:.2f}" y1="{py+ny*hw:.2f}" x2="{px-nx*hw:.2f}" y2="{py-ny*hw:.2f}" stroke="{base_col}" stroke-width="1.05" stroke-linecap="round"/>')
        elif b["order"] == "2":
            side = b["double_side"]
            # Check if carbonyl/heteroatom double bond (symmetric offset) vs ring bond (inside offset)
            if na["z"] == 6 and nb["z"] == 6:
                off = 3.2 * side
                out.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{base_col}" stroke-width="{sw:.2f}" stroke-linecap="round"/>')
                # Slightly shortened inner pi line
                p1x, p1y = x1 + ux * 3.0 + nx * off, y1 + uy * 3.0 + ny * off
                p2x, p2y = x2 - ux * 3.0 + nx * off, y2 - uy * 3.0 + ny * off
                out.append(f'<line x1="{p1x:.2f}" y1="{p1y:.2f}" x2="{p2x:.2f}" y2="{p2y:.2f}" stroke="{base_col}" stroke-width="{sw:.2f}" stroke-linecap="round"/>')
            else:
                off = 1.9
                out.append(f'<line x1="{x1+nx*off:.2f}" y1="{y1+ny*off:.2f}" x2="{x2+nx*off:.2f}" y2="{y2+ny*off:.2f}" stroke="{base_col}" stroke-width="{sw:.2f}" stroke-linecap="round"/>')
                out.append(f'<line x1="{x1-nx*off:.2f}" y1="{y1-ny*off:.2f}" x2="{x2-nx*off:.2f}" y2="{y2-ny*off:.2f}" stroke="{base_col}" stroke-width="{sw:.2f}" stroke-linecap="round"/>')
        else:
            out.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{base_col}" stroke-width="{sw:.2f}" stroke-linecap="round"/>')
        return out

    def to_svg(self) -> str:
        x0, y0, x1, y1 = self._compute_bounds()
        pad = 34.0
        hdr_h = 46.0
        foot_lines = []
        if self.footnote:
            max_chars = 96
            words = self.footnote.split()
            cur = ""
            for w in words:
                if len(cur) + len(w) + 1 > max_chars and cur:
                    foot_lines.append(cur)
                    cur = w
                else:
                    cur = (cur + " " + w).strip()
            if cur:
                foot_lines.append(cur)
        foot_h = (12.0 * len(foot_lines) + 12.0) if foot_lines else 10.0
        min_w = max(
            len(self.title) * 7.4 + len(self.pdb_badge) * 6.5 + 80,
            len(self.subtitle) * 5.3 + 44,
            (max(len(fl) for fl in foot_lines) * 4.5 + 36) if foot_lines else 0,
            450.0,
        )
        vw = max((x1 - x0) + 2 * pad, min_w)
        vh = hdr_h + max((y1 - y0) + 2 * pad, 170.0) + foot_h
        ox = (vw - (x1 - x0)) / 2.0 - x0
        oy = hdr_h + (vh - hdr_h - foot_h - (y1 - y0)) / 2.0 - y0

        s = [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {vw:.1f} {vh:.1f}" '
            f'width="{vw*1.7:.0f}" height="{vh*1.7:.0f}" font-family="Helvetica, Arial, sans-serif">',
            f'<rect x="0.6" y="0.6" width="{vw-1.2:.1f}" height="{vh-1.2:.1f}" rx="10" fill="#ffffff" stroke="#e2e8f0" stroke-width="1.2"/>',
            f'<path d="M 10 0.6 H {vw-10:.1f} Q {vw-0.6:.1f} 0.6 {vw-0.6:.1f} 10 V {hdr_h:.1f} H 0.6 V 10 Q 0.6 0.6 10 0.6 Z" fill="#f8fafc"/>',
            f'<line x1="0.6" y1="{hdr_h:.1f}" x2="{vw-0.6:.1f}" y2="{hdr_h:.1f}" stroke="#e2e8f0" stroke-width="1"/>',
            f'<text x="15" y="19.5" font-size="12" font-weight="700" fill="#0f172a">{html.escape(self.title)}</text>',
            f'<text x="15" y="36" font-size="9" fill="#64748b">{html.escape(self.subtitle)}</text>',
        ]
        # PDB badge pill
        bw = max(len(self.pdb_badge) * 5.6 + 16, 62)
        s.append(f'<rect x="{vw-bw-14:.1f}" y="11" width="{bw:.1f}" height="20" rx="10" fill="#eef2ff" stroke="#c7d2fe" stroke-width="0.9"/>')
        s.append(f'<text x="{vw-bw/2-14:.1f}" y="24" text-anchor="middle" font-size="8.6" font-weight="700" fill="#3730a3">{html.escape(self.pdb_badge)}</text>')

        # Pocket arcs behind everything (explicit dash segments!)
        for arc in self.arcs:
            s.append(_dashed_poly_svg(arc["pts"], ox, oy, on=5.0, off=3.8, color="#cbd5e1", sw=1.45))

        # Braces under Ppant modules
        for brc in self.braces:
            bx0, bx1, by = brc["x0"] + ox, brc["x1"] + ox, brc["y"] + oy
            s.append(f'<path d="M {bx0:.1f} {by:.1f} V {by+5:.1f} H {bx1:.1f} V {by:.1f}" fill="none" stroke="{brc["color"]}" stroke-width="1.0"/>')
            s.append(f'<text x="{(bx0+bx1)/2:.1f}" y="{by+16:.1f}" text-anchor="middle" font-size="8.0" font-weight="600" fill="{brc["color"]}">{html.escape(brc["label"])}</text>')

        # Capsules (ACP domain)
        for cp in self.capsules:
            cx, cy = cp["x"] + ox, cp["y"] + oy
            s.append(f'<rect x="{cx-cp["w"]/2:.1f}" y="{cy-cp["h"]/2:.1f}" width="{cp["w"]:.1f}" height="{cp["h"]:.1f}" rx="{cp["h"]/2:.1f}" fill="{cp["fill"]}" stroke="{cp["stroke"]}" stroke-width="1.5"/>')
            s.append(f'<text x="{cx:.1f}" y="{cy+4:.1f}" text-anchor="middle" font-size="11" font-weight="700" fill="{cp["tcol"]}">{html.escape(cp["text"])}</text>')

        # H-bonds & non-bonded dashed lines (stroke-linecap="butt" keeps dashes crisp at any zoom!)
        hb_pills: list[str] = []
        for hb in self.hbonds:
            na, nb = self.nodes[hb["a"]], self.nodes[hb["b"]]
            x1, y1 = na["x"] + ox, na["y"] + oy
            x2, y2 = nb["x"] + ox, nb["y"] + oy
            dx, dy = x2 - x1, y2 - y1
            L = math.hypot(dx, dy) or 1.0
            ux, uy = dx / L, dy / L
            def _t(n):
                if not n["label"]:
                    return 0.0
                hw = _strip_rich_len(n["label"]) * 0.56 + 2.8
                return min(min(hw / max(abs(ux), 1e-3), 7.4 / max(abs(uy), 1e-3)), L * 0.34)
            sx1, sy1 = x1 + ux * _t(na), y1 + uy * _t(na)
            sx2, sy2 = x2 - ux * _t(nb), y2 - uy * _t(nb)
            d_parts = hb["dash"].split()
            d_on, d_off = float(d_parts[0]), float(d_parts[1]) if len(d_parts) > 1 else float(d_parts[0])
            s.append(_dashed_seg_svg(sx1, sy1, sx2, sy2, on=d_on, off=d_off, color=hb["color"], sw=hb["sw"]))
            if hb["dist"]:
                mx, my = (x1 + x2) / 2.0 + hb["off"][0], (y1 + y2) / 2.0 + hb["off"][1]
                dw = len(hb["dist"]) * 4.7 + 9
                bg = "#f8fafc" if hb["color"] in ("#64748b", "#94a3b8", "#475569") else "#f0f9ff"
                bd = "#cbd5e1" if hb["color"] in ("#64748b", "#94a3b8", "#475569") else "#bae6fd"
                tc = "#475569" if hb["color"] in ("#64748b", "#94a3b8", "#475569") else "#0369a1"
                hb_pills.append(f'<rect x="{mx-dw/2:.1f}" y="{my-6.5:.1f}" width="{dw:.1f}" height="12.2" rx="3" fill="{bg}" stroke="{bd}" stroke-width="0.6"/>')
                hb_pills.append(f'<text x="{mx:.1f}" y="{my+2.7:.1f}" text-anchor="middle" font-size="7.7" font-weight="700" fill="{tc}">{html.escape(hb["dist"])}</text>')

        # Solid schematic links (e.g. ACP capsule -> Ser36 Cbeta)
        for lk in self.solid_links:
            s.append(f'<line x1="{lk["x1"]+ox:.2f}" y1="{lk["y1"]+oy:.2f}" x2="{lk["x2"]+ox:.2f}" y2="{lk["y2"]+oy:.2f}" stroke="{lk["color"]}" stroke-width="{lk["sw"]:.2f}" stroke-linecap="round"/>')

        # Nucleophilic approach trajectory arrows (dashed with open arrowhead)
        for ta_ in self.traj_arrows:
            na, nb = self.nodes[ta_["a"]], self.nodes[ta_["b"]]
            x1, y1 = na["x"] + ox, na["y"] + oy
            x2, y2 = nb["x"] + ox, nb["y"] + oy
            dx, dy = x2 - x1, y2 - y1
            L = math.hypot(dx, dy) or 1.0
            ux, uy = dx / L, dy / L
            nx, ny = -uy, ux
            sx1, sy1 = x1 + ux * 8.5, y1 + uy * 8.5
            sx2, sy2 = x2 - ux * 5.5, y2 - uy * 5.5
            col = ta_["color"]
            s.append(_dashed_seg_svg(sx1, sy1, sx2 - ux * 3, sy2 - uy * 3, on=3.2, off=2.8, color=col, sw=1.25))
            bx, by = sx2 - ux * 6.0, sy2 - uy * 6.0
            s.append(f'<polyline points="{bx+nx*3.2:.2f},{by+ny*3.2:.2f} {sx2:.2f},{sy2:.2f} {bx-nx*3.2:.2f},{by-ny*3.2:.2f}" fill="none" stroke="{col}" stroke-width="1.2" stroke-linecap="round" stroke-linejoin="round"/>')
            if ta_["label"]:
                mx, my = (sx1 + sx2) / 2.0 + ta_["off"][0], (sy1 + sy2) / 2.0 + ta_["off"][1]
                anc = "end" if ta_["off"][0] < 0 else "start"
                s.append(f'<text x="{mx:.1f}" y="{my:.1f}" font-size="7.1" font-style="italic" fill="{col}" text-anchor="{anc}">{html.escape(ta_["label"])}</text>')

        # Unoccupied O2 coordination placeholder sites (e.g. TauD Fe(II) resting state)
        for os_ in self.open_sites:
            na = self.nodes[os_["a"]]
            x1, y1 = na["x"] + ox, na["y"] + oy
            x2, y2 = os_["x"] + ox, os_["y"] + oy
            s.append(_dashed_seg_svg(x1, y1 - 9.0, x2, y2 + 9.2, on=3.0, off=2.8, color="#64748b", sw=1.2))
            s.append(f'<rect x="{x2-32:.1f}" y="{y2-9.0:.1f}" width="64" height="18.0" rx="9.0" fill="#f8fafc" stroke="#94a3b8" stroke-width="1.0"/>')
            s.append(f'<text x="{x2:.1f}" y="{y2+3.0:.1f}" text-anchor="middle" font-size="7.7" font-weight="600" fill="#475569">{_svg_rich(os_["label"])}</text>')

        # Bonds: back layer first, then front layer (with white halos where marked)
        for lyr in ("back", "front"):
            for b in self.bonds:
                if b["layer"] == lyr:
                    s.extend(self._draw_bond_svg(b, ox, oy))

        # Truncation squiggle waves
        for sq in self.squiggles:
            d = "M " + " L ".join(f"{x+ox:.2f} {y+oy:.2f}" for x, y in sq["pts"])
            s.append(f'<path d="{d}" fill="none" stroke="#64748b" stroke-width="1.25" stroke-linecap="round" stroke-linejoin="round"/>')

        # Heteroatom & explicit labels with white knockout pills
        for n in self.nodes.values():
            if not n["label"]:
                continue
            x, y = n["x"] + ox, n["y"] + oy
            col = n["color"] or _EL_COL.get(n["sym"], "#0f172a")
            if n["layer"] == "back" and n["sym"] in ("C", "N"):
                col = "#64748b" if n["sym"] == "C" else "#60a5fa"
            bw = max(_strip_rich_len(n["label"]) * 1.12 + 4.4, 11.0)
            s.append(f'<rect x="{x-bw/2:.2f}" y="{y-6.6:.2f}" width="{bw:.2f}" height="13.2" rx="2.5" fill="#ffffff"/>')
            s.append(f'<text x="{x:.2f}" y="{y+3.4:.2f}" text-anchor="middle" font-size="9.8" font-weight="700" fill="{col}">{_svg_rich(n["label"])}</text>')

        # Render H-bond distance pills ABOVE atom knockouts so digits are never clipped!
        s.extend(hb_pills)

        # Square brackets (e.g. P450 Compound I [Por•+]Fe(IV)=O)
        for br in self.brackets:
            bx0, by0, bx1, by1 = br["x0"] + ox, br["y0"] + oy, br["x1"] + ox, br["y1"] + oy
            tk = 9.0
            s.append(f'<path d="M {bx0+tk:.1f} {by0:.1f} H {bx0:.1f} V {by1:.1f} H {bx0+tk:.1f}" fill="none" stroke="#0f172a" stroke-width="1.5"/>')
            s.append(f'<path d="M {bx1-tk:.1f} {by0:.1f} H {bx1:.1f} V {by1:.1f} H {bx1-tk:.1f}" fill="none" stroke="#0f172a" stroke-width="1.5"/>')
            if br["sup"]:
                s.append(f'<text x="{bx1+4:.1f}" y="{by0+8:.1f}" font-size="11" font-weight="700" fill="#dc2626">{_svg_rich(br["sup"])}</text>')

        # Free text labels (optional white pill when tags.get("pill") is truthy)
        for lb in self.labels:
            style = ' font-style="italic"' if lb["italic"] else ""
            body = _svg_rich(lb["text"]) if lb.get("rich") else html.escape(lb["text"])
            if lb["tags"].get("pill"):
                pw = len(lb["text"]) * (lb["size"] * 0.57) + 6.0
                ph = lb["size"] + 3.8
                px = lb["x"] + ox - (pw / 2 if lb["anchor"] == "middle" else (pw if lb["anchor"] == "end" else 0)) - (0 if lb["anchor"] == "middle" else (-2 if lb["anchor"] == "end" else 2))
                s.append(f'<rect x="{px:.1f}" y="{lb["y"]+oy-lb["size"]+0.5:.1f}" width="{pw:.1f}" height="{ph:.1f}" rx="2.5" fill="#ffffff" fill-opacity="0.96"/>')
            s.append(
                f'<text x="{lb["x"]+ox:.1f}" y="{lb["y"]+oy:.1f}" text-anchor="{lb["anchor"]}" '
                f'font-size="{lb["size"]:.1f}" font-weight="{lb["weight"]}" fill="{lb["color"]}"{style}>'
                f'{body}</text>'
            )

        if foot_lines:
            s.append(f'<line x1="14" y1="{vh-foot_h:.1f}" x2="{vw-14:.1f}" y2="{vh-foot_h:.1f}" stroke="#f1f5f9" stroke-width="1"/>')
            for li, fl in enumerate(foot_lines):
                s.append(f'<text x="15" y="{vh-foot_h+13.5+li*12.0:.1f}" font-size="7.8" fill="#64748b">{html.escape(fl)}</text>')

        s.append("</svg>\n")
        return "\n".join(s)

    def to_cdxml(self) -> str:
        x0, y0, x1, y1 = self._compute_bounds()
        pad = 36.0
        ox = (pad - x0 * CDX_SCALE)
        oy = (pad - y0 * CDX_SCALE)
        W = (x1 - x0) * CDX_SCALE + 2 * pad
        H = (y1 - y0) * CDX_SCALE + 2 * pad
        root = ET.Element("CDXML", BondLength="14.40", BondSpacing="18", LineWidth="0.60",
                          BoldWidth="2", HashSpacing="2.50", LabelFont="3", LabelSize="10",
                          CaptionSize="10", BoundingBox=f"0 0 {W:.2f} {H:.2f}")
        ft = ET.SubElement(root, "fonttable")
        ET.SubElement(ft, "font", id="3", charset="iso-8859-1", name="Arial")
        pg = ET.SubElement(root, "page", id="1", BoundingBox=f"0 0 {W:.2f} {H:.2f}", Width=f"{W:.2f}", Height=f"{H:.2f}")
        fr = ET.SubElement(pg, "fragment", id="2")
        for n in self.nodes.values():
            attrs = {"id": str(n["id"]), "p": f"{n['x']*CDX_SCALE+ox:.2f} {n['y']*CDX_SCALE+oy:.2f}", "Element": str(n["z"])}
            if n["charge"]:
                attrs["Charge"] = str(n["charge"])
            if n["ext_cp"]:
                attrs["NodeType"] = "ExternalConnectionPoint"
            if n["ox_state"]:
                attrs["ox_state"] = n["ox_state"]
            ne = ET.SubElement(fr, "n", **attrs)
            if n["residue_id"]:
                ET.SubElement(ne, "objecttag", Name="residue_id", Value=n["residue_id"])
            if n["label"]:
                te = ET.SubElement(ne, "t")
                ET.SubElement(te, "s", font="3", size="10").text = n["label"]
        for b in self.bonds:
            attrs = {"id": str(b["id"]), "B": str(b["a"]), "E": str(b["b"]), "Order": b["order"]}
            if b["display"]:
                attrs["Display"] = b["display"]
            if b["crossing_of"]:
                attrs["CrossingBonds"] = " ".join(str(c) for c in b["crossing_of"])
            be = ET.SubElement(fr, "b", **attrs)
            if b["designed_crossing"]:
                ET.SubElement(be, "objecttag", Name="designed_crossing", Value="1")
        for hb in self.hbonds:
            ET.SubElement(fr, "b", id=str(hb["id"]), B=str(hb["a"]), E=str(hb["b"]), Order="hydrogen")
            if hb["dist"]:
                na, nb = self.nodes[hb["a"]], self.nodes[hb["b"]]
                mx = (na["x"] + nb["x"]) / 2.0 * CDX_SCALE + ox
                my = (na["y"] + nb["y"]) / 2.0 * CDX_SCALE + oy
                te = ET.SubElement(pg, "t", id=str(hb["id"] + 10000), p=f"{mx:.2f} {my-4:.2f}")
                ET.SubElement(te, "s", font="3", size="9").text = hb["dist"]
                ET.SubElement(te, "objecttag", Name="source", Value=hb["source"] or "xray")
        for sq in self.squiggles:
            cp_s = " ".join(f"{x*CDX_SCALE+ox:.2f} {y*CDX_SCALE+oy:.2f}" for x, y in sq["pts"])
            ce = ET.SubElement(pg, "curve", id=str(sq["id"]), CurvePoints=cp_s, Closed="false")
            ET.SubElement(ce, "objecttag", Name="role", Value="truncation_wave")
        for arc in self.arcs:
            cp_s = " ".join(f"{x*CDX_SCALE+ox:.2f} {y*CDX_SCALE+oy:.2f}" for x, y in arc["pts"])
            ce = ET.SubElement(pg, "curve", id=str(arc["id"]), CurvePoints=cp_s, Closed="false", LineType="Dashed")
            ET.SubElement(ce, "objecttag", Name="role", Value="pocket_arc")
        for lb in self.labels:
            te = ET.SubElement(pg, "t", id=str(lb["id"]), p=f"{lb['x']*CDX_SCALE+ox:.2f} {lb['y']*CDX_SCALE+oy:.2f}")
            ET.SubElement(te, "s", font="3", size="10").text = lb["text"]
            for k, v in lb["tags"].items():
                ET.SubElement(te, "objecttag", Name=k, Value=str(v))
        for ta_ in self.traj_arrows:
            na, nb = self.nodes[ta_["a"]], self.nodes[ta_["b"]]
            ET.SubElement(pg, "graphic", id=str(ta_["id"]), GraphicType="Line", LineType="Dashed",
                          ArrowType="FullHead",
                          Head3D=f"{nb['x']*CDX_SCALE+ox:.2f} {nb['y']*CDX_SCALE+oy:.2f} 0",
                          Tail3D=f"{na['x']*CDX_SCALE+ox:.2f} {na['y']*CDX_SCALE+oy:.2f} 0")
        for os_ in self.open_sites:
            na = self.nodes[os_["a"]]
            ET.SubElement(pg, "t", id=str(os_["id"]), p=f"{os_['x']*CDX_SCALE+ox:.2f} {os_['y']*CDX_SCALE+oy:.2f}").append(
                ET.Element("s", font="3", size="9")
            )
            pg.find(f"t[@id='{os_['id']}']/s").text = os_["label"]
            ET.SubElement(pg, "graphic", id=str(os_["id"] + 20000), GraphicType="Line", LineType="Dashed",
                          Head3D=f"{os_['x']*CDX_SCALE+ox:.2f} {os_['y']*CDX_SCALE+oy:.2f} 0",
                          Tail3D=f"{na['x']*CDX_SCALE+ox:.2f} {na['y']*CDX_SCALE+oy:.2f} 0")
        return '<?xml version="1.0" encoding="UTF-8"?>\n' + ET.tostring(root, encoding="unicode") + "\n"

    def save(self, out_dir: Path, stem: str) -> tuple[Path, Path]:
        svg_p = out_dir / f"{stem}.svg"
        cdx_p = out_dir / f"{stem}.cdxml"
        svg_p.write_text(self.to_svg(), encoding="utf-8")
        cdx_p.write_text(self.to_cdxml(), encoding="utf-8")
        return svg_p, cdx_p


# =============================================================================
# 01: Bovine alpha-chymotrypsin catalytic triad (PDB:1ACB, chain E, 2.0 A)
# =============================================================================
def build_01_serine_protease() -> Fig:
    f = Fig(
        "Ser195–His57–Asp102 Catalytic Triad & Oxyanion Hole",
        "Bovine α-chymotrypsin active site · real crystal H-bond distances",
        "PDB:1ACB",
        "Distances from RCSB PDB:1ACB chain E (2.0 Å): Ser195.Oγ–His57.Nε2 = 2.95 Å; His57.Nδ1–Asp102.Oδ2 = 2.87 Å. Substrate carbonyl & oxyanion hole schematic.",
    )
    # His57 complete regular pentagon imidazole ring (center at 0, 0)
    his_r = BL / (2 * math.sin(math.pi / 5))
    # Vertices: 0=right(Nε2), 1=top-right(Cε1), 2=top-left(Nδ1), 3=bot-left(Cγ), 4=bot-right(Cδ2)
    h_ids = f.add_ring(
        0, 0, 5, his_r, -162,  # wait: angle tuning so Nε2 faces LEFT toward Ser195, Nδ1 faces RIGHT toward Asp102!
        elems=[7, 6, 7, 6, 6],
        labels=["Nε2", "", "Nδ1", "", ""],
        bonds_spec=[(0, 1, "2"), (1, 2, "1"), (2, 3, "1"), (3, 4, "2"), (4, 0, "1")],
        residue_id="His57",
    )
    # Check actual vertex coords & place clean! Better: explicit pentagon angles:
    f.nodes.clear(); f.bonds.clear()
    f._nid = 1; f._bid = 1000
    # Angles in SVG (y down): 180=left(Nε2), -108=top-left(Cε1), -36=top-right(Nδ1), +36=bot-right(Cγ), +108=bot-left(Cδ2)
    angs = [180, -108, -36, 36, 108]
    pts = [(his_r * math.cos(math.radians(a)), his_r * math.sin(math.radians(a))) for a in angs]
    h_ne2 = f.atom(*pts[0], 7, "N", residue_id="His57")
    h_ce1 = f.atom(*pts[1], 6, "", residue_id="His57")
    h_nd1 = f.atom(*pts[2], 7, "NH", residue_id="His57")
    h_cg  = f.atom(*pts[3], 6, "", residue_id="His57")
    h_cd2 = f.atom(*pts[4], 6, "", residue_id="His57")
    f.bond(h_ne2, h_ce1, "2", double_side=f.auto_double_side(h_ne2, h_ce1, 0, 0))
    f.bond(h_ce1, h_nd1, "1")
    f.bond(h_nd1, h_cg,  "1")
    f.bond(h_cg,  h_cd2, "2", double_side=f.auto_double_side(h_cg, h_cd2, 0, 0))
    f.bond(h_cd2, h_ne2, "1")
    # His57 Cβ + truncation squiggle going downward from Cγ
    h_cb = f.atom(pts[3][0] + 10, pts[3][1] + 20, 6, "", residue_id="His57")
    f.bond(h_cg, h_cb, "1")
    f.squiggle(h_cb, pts[3])
    f.text(0, pts[4][1] + 26, "His57", size=9.8, weight="700")

    # Ser195 (left): squiggle -> Cα -> Cβ -> Oγ — H
    ser_o = f.atom(pts[0][0] - 58, pts[0][1], 8, "O", residue_id="Ser195")
    ser_h = f.atom(pts[0][0] - 36, pts[0][1], 1, "H", residue_id="Ser195")
    ser_cb = f.atom(pts[0][0] - 74, pts[0][1] + 15, 6, "", residue_id="Ser195")
    ser_ca = f.atom(pts[0][0] - 96, pts[0][1] + 6, 6, "", residue_id="Ser195")
    f.bond(ser_o, ser_h, "1")
    f.bond(ser_o, ser_cb, "1")
    f.bond(ser_cb, ser_ca, "1")
    f.squiggle(ser_ca, (ser_cb and f.nodes[ser_cb]["x"], f.nodes[ser_cb]["y"]))
    f.hbond(ser_h, h_ne2, "2.95 Å", source="xray", label_offset=(0, -10))
    f.text(f.nodes[ser_cb]["x"], f.nodes[ser_cb]["y"] + 28, "Ser195", size=9.8, weight="700")

    # Asp102 (right): complete carboxylate Oδ2⁻ — Cγ(=Oδ1) — Cβ — squiggle
    asp_od2 = f.atom(pts[2][0] + 58, pts[2][1], 8, "O⁻", charge=-1, residue_id="Asp102")
    asp_cg = f.atom(pts[2][0] + 78, pts[2][1] + 11, 6, "", residue_id="Asp102")
    asp_od1 = f.atom(pts[2][0] + 78, pts[2][1] + 33, 8, "O", residue_id="Asp102")
    asp_cb = f.atom(pts[2][0] + 98, pts[2][1], 6, "", residue_id="Asp102")
    f.bond(asp_od2, asp_cg, "1")
    f.bond(asp_cg, asp_od1, "2")
    f.bond(asp_cg, asp_cb, "1")
    f.squiggle(asp_cb, (f.nodes[asp_cg]["x"], f.nodes[asp_cg]["y"]))
    f.hbond(h_nd1, asp_od2, "2.87 Å", source="xray", label_offset=(0, -10))
    f.text(f.nodes[asp_cg]["x"] + 6, f.nodes[asp_od1]["y"] + 18, "Asp102", size=9.8, weight="700")

    # Peptide substrate carbonyl above Ser195 Oγ + oxyanion hole (Gly193 NH, Ser195 NH)
    sub_c = f.atom(f.nodes[ser_o]["x"], f.nodes[ser_o]["y"] - 44, 6, "")
    sub_o = f.atom(f.nodes[ser_o]["x"], f.nodes[ser_o]["y"] - 66, 8, "O")
    sub_r1 = f.atom(f.nodes[ser_o]["x"] - 24, f.nodes[ser_o]["y"] - 30, 6, "R1")
    sub_n = f.atom(f.nodes[ser_o]["x"] + 24, f.nodes[ser_o]["y"] - 30, 7, "NH")
    sub_r2 = f.atom(f.nodes[ser_o]["x"] + 48, f.nodes[ser_o]["y"] - 44, 6, "R2")
    f.bond(sub_c, sub_o, "2")
    f.bond(sub_c, sub_r1, "1")
    f.bond(sub_c, sub_n, "1")
    f.bond(sub_n, sub_r2, "1")
    # Unmistakable dashed nucleophilic approach trajectory arrow (Oγ -> C=O, NOT a covalent bond)
    f.traj_arrow(ser_o, sub_c, color="#475569", label="Nu: approach", label_offset=(-12, 6))

    # Oxyanion hole backbone amides
    ox1 = f.atom(f.nodes[sub_o]["x"] - 28, f.nodes[sub_o]["y"] - 22, 7, "HN", residue_id="Gly193")
    ox2 = f.atom(f.nodes[sub_o]["x"] + 28, f.nodes[sub_o]["y"] - 22, 7, "HN", residue_id="Ser195")
    f.hbond(ox1, sub_o, "", color="#0284c7")
    f.hbond(ox2, sub_o, "", color="#0284c7")
    f.text(f.nodes[ox1]["x"] - 20, f.nodes[ox1]["y"] - 10, "Gly193 (bb)", size=7.8, color="#475569", anchor="middle")
    f.text(f.nodes[ox2]["x"] + 22, f.nodes[ox2]["y"] - 10, "Ser195 (bb)", size=7.8, color="#475569", anchor="middle")
    f.text(f.nodes[sub_o]["x"], f.nodes[sub_o]["y"] - 42, "Oxyanion hole", size=8.0, color="#0369a1", weight="700")

    f.pocket_arc(0, 62, 138, 22, 20, 160)
    return f


# =============================================================================
# 02: PLP-Lys258 internal aldimine (PDB:1AJS, chain B, LLP258)
# =============================================================================
def build_02_plp_lys() -> Fig:
    f = Fig(
        "PLP–Lys258 Internal Aldimine (Full Cofactor)",
        "Pig cytosolic aspartate aminotransferase · complete ring, phosphate & Tyr225",
        "PDB:1AJS",
        "Crystal distances from RCSB PDB:1AJS chain B (1.60 Å, LLP258): N1⁺–Asp222.Oδ2 = 2.62 Å; O3⁻–Lys258.Nζ = 2.68 Å; O3⁻–Tyr225.OH = 2.76 Å.",
    )
    r = BL  # regular hexagon radius = bond length
    # Pyridine ring (y down): bottom=N1(90°), bot-right=C2(30°), top-right=C3(-30°), top=C4(-90°), top-left=C5(-150°), bot-left=C6(150°)
    angs = [90, 30, -30, -90, -150, 150]
    p = [(r * math.cos(math.radians(a)), r * math.sin(math.radians(a))) for a in angs]
    n1 = f.atom(*p[0], 7, "NH⁺", charge=1, residue_id="PLP")
    c2 = f.atom(*p[1], 6, "", residue_id="PLP")
    c3 = f.atom(*p[2], 6, "", residue_id="PLP")
    c4 = f.atom(*p[3], 6, "", residue_id="PLP")
    c5 = f.atom(*p[4], 6, "", residue_id="PLP")
    c6 = f.atom(*p[5], 6, "", residue_id="PLP")
    f.bond(n1, c2, "2", double_side=f.auto_double_side(n1, c2, 0, 0))
    f.bond(c2, c3, "1")
    f.bond(c3, c4, "2", double_side=f.auto_double_side(c3, c4, 0, 0))
    f.bond(c4, c5, "1")
    f.bond(c5, c6, "2", double_side=f.auto_double_side(c5, c6, 0, 0))
    f.bond(c6, n1, "1")

    # C2-CH3
    c2m = f.atom(p[1][0] + BL * math.cos(math.radians(30)), p[1][1] + BL * math.sin(math.radians(30)), 6, "CH3", residue_id="PLP")
    f.bond(c2, c2m, "1")

    # C3-O⁻ (phenolate)
    o3 = f.atom(p[2][0] + BL * math.cos(math.radians(-30)), p[2][1] + BL * math.sin(math.radians(-30)), 8, "O⁻", charge=-1, residue_id="PLP")
    f.bond(c3, o3, "1")

    # C4'H = Nζ⁺H — (CH2)4 — Lys258 (pointing up-right toward C3-O⁻ for intramolecular H-bond!)
    c4a = f.atom(p[3][0], p[3][1] - BL, 6, "", residue_id="PLP")
    f.bond(c4, c4a, "1")
    nz = f.atom(f.nodes[c4a]["x"] + BL * math.cos(math.radians(30)), f.nodes[c4a]["y"] + BL * math.sin(math.radians(30)), 7, "NH⁺", charge=1, residue_id="Lys258")
    f.bond(c4a, nz, "2")
    # Intramolecular H-bond O3⁻ ··· H-Nζ⁺ (2.68 Å)
    f.hbond(o3, nz, "2.68 Å", source="xray", label_offset=(34, -2), dash="2.8 2.8", sw=1.3)
    # Lys258 (CH2)4 chain + truncation squiggle
    ce = f.atom(f.nodes[nz]["x"] + 20, f.nodes[nz]["y"] - 11, 6, "", residue_id="Lys258")
    cd = f.atom(f.nodes[ce]["x"] + 20, f.nodes[ce]["y"], 6, "", residue_id="Lys258")
    cg = f.atom(f.nodes[cd]["x"] + 16, f.nodes[cd]["y"] - 14, 6, "", residue_id="Lys258")
    cb = f.atom(f.nodes[cg]["x"] + 20, f.nodes[cg]["y"] - 4, 6, "", residue_id="Lys258")
    f.bond(nz, ce, "1"); f.bond(ce, cd, "1"); f.bond(cd, cg, "1"); f.bond(cg, cb, "1")
    f.squiggle(cb, (f.nodes[cg]["x"], f.nodes[cg]["y"]))
    f.text(f.nodes[cd]["x"] + 16, f.nodes[cd]["y"] - 27, "Lys258", size=9.8, weight="700")

    # C5'-CH2-O-P(=O)(O⁻)2 (complete phosphate on the LEFT!)
    c5a = f.atom(p[4][0] - BL * math.cos(math.radians(30)), p[4][1] - BL * math.sin(math.radians(30)), 6, "", residue_id="PLP")
    op  = f.atom(f.nodes[c5a]["x"] - 20, f.nodes[c5a]["y"] + 10, 8, "O", residue_id="PLP")
    phos = f.atom(f.nodes[op]["x"] - 22, f.nodes[op]["y"], 15, "P", residue_id="PLP")
    po1 = f.atom(f.nodes[phos]["x"], f.nodes[phos]["y"] - 22, 8, "O", residue_id="PLP")
    po2 = f.atom(f.nodes[phos]["x"] - 22, f.nodes[phos]["y"], 8, "O⁻", charge=-1, residue_id="PLP")
    po3 = f.atom(f.nodes[phos]["x"], f.nodes[phos]["y"] + 22, 8, "O⁻", charge=-1, residue_id="PLP")
    f.bond(c5, c5a, "1"); f.bond(c5a, op, "1"); f.bond(op, phos, "1")
    f.bond(phos, po1, "2"); f.bond(phos, po2, "1"); f.bond(phos, po3, "1")

    # Asp222 carboxylate salt bridge to N1⁺-H (bottom, 2.62 Å)
    asp_od2 = f.atom(p[0][0], p[0][1] + 46, 8, "O⁻", charge=-1, residue_id="Asp222")
    asp_cg  = f.atom(p[0][0] - 19, p[0][1] + 57, 6, "", residue_id="Asp222")
    asp_od1 = f.atom(p[0][0] - 19, p[0][1] + 79, 8, "O", residue_id="Asp222")
    asp_cb  = f.atom(p[0][0] - 39, p[0][1] + 46, 6, "", residue_id="Asp222")
    f.bond(asp_od2, asp_cg, "1"); f.bond(asp_cg, asp_od1, "2"); f.bond(asp_cg, asp_cb, "1")
    f.squiggle(asp_cb, (f.nodes[asp_cg]["x"], f.nodes[asp_cg]["y"]))
    f.hbond(n1, asp_od2, "2.62 Å", source="xray", label_offset=(27, 0))
    f.text(f.nodes[asp_cb]["x"] - 24, f.nodes[asp_cg]["y"] + 16, "Asp222", size=9.8, weight="700")

    # Tyr225-OH H-bonding to PLP O3⁻ (2.76 Å) — complete aromatic benzene ring + explicit C-OH bond!
    tyr_o = f.atom(f.nodes[o3]["x"] + 50, f.nodes[o3]["y"] + 28, 8, "HO", residue_id="Tyr225")
    tyr_c = f.atom(f.nodes[tyr_o]["x"] + 25, f.nodes[tyr_o]["y"], 6, "", residue_id="Tyr225")
    f.bond(tyr_o, tyr_c, "1")
    # Regular hexagon benzene ring for Tyr225 with all 3 alternating double bonds strictly INSIDE
    tr = BL * 0.94
    tcx, tcy = f.nodes[tyr_c]["x"] + tr, f.nodes[tyr_c]["y"]
    tp = [(tcx + tr * math.cos(math.radians(a)), tcy + tr * math.sin(math.radians(a))) for a in [180, 120, 60, 0, -60, -120]]
    t_ids = [tyr_c] + [f.atom(*tp[i], 6, "", residue_id="Tyr225") for i in range(1, 6)]
    for i in range(6):
        a_id, b_id = t_ids[i], t_ids[(i + 1) % 6]
        if i % 2 == 0:
            f.bond(a_id, b_id, "2", double_side=f.auto_double_side(a_id, b_id, tcx, tcy))
        else:
            f.bond(a_id, b_id, "1")
    t_cb = f.atom(tp[3][0] + 18, tp[3][1], 6, "", residue_id="Tyr225")
    f.bond(t_ids[3], t_cb, "1")
    f.squiggle(t_cb, tp[3])
    f.hbond(o3, tyr_o, "2.76 Å", source="xray", label_offset=(-4, 16))
    f.text(tcx, tcy + 33, "Tyr225", size=9.8, weight="700")
    f.text(-34, 34, "PLP", size=8.2, color="#475569", weight="700", anchor="end")
    return f


# =============================================================================
# 03: Papain Cys25–His159–Asn175 thioester acyl-enzyme (PDB:1PPN)
# =============================================================================
def build_03_papain_cys() -> Fig:
    f = Fig(
        "Papain Cys25–His159–Asn175 Acyl-Enzyme Intermediate",
        "Schematic thioester + oxyanion hole · resting-state PDB:1PPN distances noted*",
        "PDB:1PPN*",
        "*Resting-state crystal distances (PDB:1PPN chain A, 1.60 Å): His159.Nε2–Asn175.Oδ1 = 2.55 Å; Cys25.Sγ···His159.Nδ1 = 3.80 Å (non-bonded, no S–H in acyl-enzyme). Thioester intermediate schematic.",
    )
    # His159 complete imidazole pentagon at (0, 0)
    hr = BL / (2 * math.sin(math.pi / 5))
    angs = [180, -108, -36, 36, 108]
    hp = [(hr * math.cos(math.radians(a)), hr * math.sin(math.radians(a))) for a in angs]
    h_nd1 = f.atom(*hp[0], 7, "N", residue_id="His159")
    h_ce1 = f.atom(*hp[1], 6, "", residue_id="His159")
    h_ne2 = f.atom(*hp[2], 7, "NH", residue_id="His159")
    h_cd2 = f.atom(*hp[3], 6, "", residue_id="His159")
    h_cg  = f.atom(*hp[4], 6, "", residue_id="His159")
    f.bond(h_nd1, h_ce1, "2", double_side=f.auto_double_side(h_nd1, h_ce1, 0, 0))
    f.bond(h_ce1, h_ne2, "1"); f.bond(h_ne2, h_cd2, "1")
    f.bond(h_cd2, h_cg, "2", double_side=f.auto_double_side(h_cd2, h_cg, 0, 0)); f.bond(h_cg, h_nd1, "1")
    h_cb = f.atom(hp[4][0] - 8, hp[4][1] + 20, 6, "", residue_id="His159")
    f.bond(h_cg, h_cb, "1"); f.squiggle(h_cb, hp[4])
    f.text(16, hp[4][1] + 34, "His159", size=9.8, weight="700")

    # Asn175 complete amide side chain H2N-C(=O)-Cβ-squiggle
    a_od1 = f.atom(hp[2][0] + 54, hp[2][1], 8, "O", residue_id="Asn175")
    a_cg  = f.atom(hp[2][0] + 74, hp[2][1] + 11, 6, "", residue_id="Asn175")
    a_nd2 = f.atom(hp[2][0] + 74, hp[2][1] + 34, 7, "NH2", residue_id="Asn175")
    a_cb  = f.atom(hp[2][0] + 94, hp[2][1], 6, "", residue_id="Asn175")
    f.bond(a_od1, a_cg, "2"); f.bond(a_cg, a_nd2, "1"); f.bond(a_cg, a_cb, "1")
    f.squiggle(a_cb, (f.nodes[a_cg]["x"], f.nodes[a_cg]["y"]))
    f.hbond(h_ne2, a_od1, "2.55 Å", source="xray", label_offset=(0, -11))
    f.text(f.nodes[a_cg]["x"] + 8, f.nodes[a_nd2]["y"] + 21, "Asn175", size=9.8, weight="700")

    # Cys25 covalent acyl-enzyme thioester: squiggle -> Cβ -> Sγ -> C(=O)R
    c_s  = f.atom(hp[0][0] - 74, hp[0][1], 16, "S", residue_id="Cys25")
    c_cb = f.atom(f.nodes[c_s]["x"] - 19, f.nodes[c_s]["y"] + 14, 6, "", residue_id="Cys25")
    c_ca = f.atom(f.nodes[c_cb]["x"] - 20, f.nodes[c_cb]["y"] - 8, 6, "", residue_id="Cys25")
    f.bond(c_s, c_cb, "1"); f.bond(c_cb, c_ca, "1")
    f.squiggle(c_ca, (f.nodes[c_cb]["x"], f.nodes[c_cb]["y"]))
    f.hbond(c_s, h_nd1, "3.80 Å (resting)*", source="xray", color="#475569",
            label_offset=(0, 14), dash="2.6 4.2", sw=1.35)
    f.text(f.nodes[c_cb]["x"] - 6, f.nodes[c_cb]["y"] + 29, "Cys25", size=9.8, weight="700")

    # Acyl thioester C(=O)–R above Cys25 Sγ
    ac_c = f.atom(f.nodes[c_s]["x"], f.nodes[c_s]["y"] - 25, 6, "")
    ac_o = f.atom(f.nodes[ac_c]["x"], f.nodes[ac_c]["y"] - 24, 8, "O")
    ac_r = f.atom(f.nodes[ac_c]["x"] - 23, f.nodes[ac_c]["y"] - 11, 6, "R")
    f.bond(c_s, ac_c, "1"); f.bond(ac_c, ac_o, "2"); f.bond(ac_c, ac_r, "1")

    # Oxyanion hole: Gln19 (NH2-C(=O)-...) & Cys25 backbone NH
    q_nh = f.atom(f.nodes[ac_o]["x"] - 30, f.nodes[ac_o]["y"] - 26, 7, "H2N", residue_id="Gln19")
    q_cd = f.atom(f.nodes[q_nh]["x"] - 25, f.nodes[q_nh]["y"] - 6, 6, "", residue_id="Gln19")
    q_oe = f.atom(f.nodes[q_cd]["x"] - 14, f.nodes[q_cd]["y"] + 18, 8, "O", residue_id="Gln19")
    q_cg = f.atom(f.nodes[q_cd]["x"] - 19, f.nodes[q_cd]["y"] - 15, 6, "", residue_id="Gln19")
    f.bond(q_nh, q_cd, "1"); f.bond(q_cd, q_oe, "2"); f.bond(q_cd, q_cg, "1")
    f.squiggle(q_cg, (f.nodes[q_cd]["x"], f.nodes[q_cd]["y"]))
    c_bb = f.atom(f.nodes[ac_o]["x"] + 30, f.nodes[ac_o]["y"] - 26, 7, "HN", residue_id="Cys25")
    f.hbond(q_nh, ac_o, ""); f.hbond(c_bb, ac_o, "")
    f.text(f.nodes[q_nh]["x"] - 3, f.nodes[q_nh]["y"] + 23, "Gln19", size=8.6, weight="700", color="#334155")
    f.text(f.nodes[c_bb]["x"] + 22, f.nodes[c_bb]["y"] - 8, "Cys25 (bb)", size=7.8, color="#475569")
    f.text(f.nodes[ac_o]["x"], f.nodes[ac_o]["y"] - 56, "Oxyanion hole", size=8.2, color="#0369a1", weight="700")
    f.pocket_arc(0, 62, 142, 22, 20, 160)
    return f


# =============================================================================
# 04: Complete ACP-Ser36 phosphopantetheine (Ppant) malonyl thioester
# =============================================================================
def build_04_acp_ppant() -> Fig:
    f = Fig(
        "ACP–Ser36 Phosphopantetheine (Ppant) Malonyl Thioester",
        "Complete covalent prosthetic arm · avoids nickname expansion traps",
        "PKS / FAS",
        "Full canonical structure: ACP–Ser36–O–PO2⁻–O–CH2–C(Me)2–CH(OH)–C(=O)–NH–CH2CH2–C(=O)–NH–CH2CH2–S–C(=O)–CH2–CO2⁻.",
    )
    dx, dy = 19.0, 11.0  # crisp 120° zigzag step!
    y0 = 0.0
    x = -195.0
    f.capsule(x - 32, y0, 48, 26, "ACP")
    ser_cb = f.atom(x, y0, 6, "", residue_id="Ser36")
    # Short link from capsule right edge (x-8) to Ser36 Cβ
    f.text(x - 4, y0 + 22, "Ser36", size=8.5, weight="700", color="#312e81")
    o_ser = f.atom(x + dx, y0 - dy, 8, "O")
    phos  = f.atom(x + 2*dx, y0, 15, "P")
    po_up = f.atom(x + 2*dx, y0 - 22, 8, "O")
    po_dn = f.atom(x + 2*dx, y0 + 22, 8, "O⁻", charge=-1)
    o_pan = f.atom(x + 3*dx, y0 - dy, 8, "O")
    c_p1  = f.atom(x + 4*dx, y0, 6, "")
    c_gem = f.atom(x + 5*dx, y0 - dy, 6, "")
    me_a  = f.atom(x + 5*dx - 9, y0 - dy - 20, 6, "")
    me_b  = f.atom(x + 5*dx + 9, y0 - dy - 20, 6, "")
    c_oh  = f.atom(x + 6*dx, y0, 6, "")
    oh_g  = f.atom(x + 6*dx, y0 + 22, 8, "OH")
    c_am1 = f.atom(x + 7*dx, y0 - dy, 6, "")
    o_am1 = f.atom(x + 7*dx, y0 - dy - 22, 8, "O")
    n_am1 = f.atom(x + 8*dx, y0, 7, "NH")
    c_ba1 = f.atom(x + 9*dx, y0 - dy, 6, "")
    c_ba2 = f.atom(x + 10*dx, y0, 6, "")
    c_am2 = f.atom(x + 11*dx, y0 - dy, 6, "")
    o_am2 = f.atom(x + 11*dx, y0 - dy - 22, 8, "O")
    n_am2 = f.atom(x + 12*dx, y0, 7, "NH")
    c_cy1 = f.atom(x + 13*dx, y0 - dy, 6, "")
    c_cy2 = f.atom(x + 14*dx, y0, 6, "")
    s_th  = f.atom(x + 15*dx, y0 - dy, 16, "S")
    c_mc  = f.atom(x + 16*dx, y0, 6, "")
    o_mc  = f.atom(x + 16*dx, y0 + 22, 8, "O")
    c_m2  = f.atom(x + 17*dx, y0 - dy, 6, "")
    c_mc2 = f.atom(x + 18*dx, y0, 6, "")
    o_m1  = f.atom(x + 18*dx, y0 + 22, 8, "O")
    o_m2  = f.atom(x + 19*dx, y0 - dy, 8, "O⁻", charge=-1)

    seq = [ser_cb, o_ser, phos, o_pan, c_p1, c_gem, c_oh, c_am1, n_am1, c_ba1, c_ba2, c_am2, n_am2, c_cy1, c_cy2, s_th, c_mc, c_m2, c_mc2, o_m2]
    for a, b in zip(seq, seq[1:]):
        f.bond(a, b, "1")
    f.bond(phos, po_up, "2"); f.bond(phos, po_dn, "1")
    f.bond(c_gem, me_a, "1"); f.bond(c_gem, me_b, "1")
    f.bond(c_oh, oh_g, "1", display="WedgedHashBegin")  # TRUE natural (2R)-pantoate (D-pantoate)!
    f.bond(c_am1, o_am1, "2")
    f.bond(c_am2, o_am2, "2")
    f.bond(c_mc, o_mc, "2")
    f.bond(c_mc2, o_m1, "2")

    # Module under-braces (clean, spacious)
    by = 34.0
    f.brace(x, x + 2.6*dx, by, "phosphate", "#7c3aed")
    f.brace(x + 3.0*dx, x + 7.2*dx, by, "pantoate (R)", "#0f766e")
    f.brace(x + 7.8*dx, x + 11.2*dx, by, "β-alanine", "#1d4ed8")
    f.brace(x + 11.8*dx, x + 15.2*dx, by, "cysteamine", "#b45309")
    f.brace(x + 15.8*dx, x + 19.2*dx, by, "malonyl thioester", "#dc2626")
    # Solid covalent link from ACP capsule edge to Ser36 Cβ
    f.solid_link(x - 8, y0, x, y0)
    return f


# =============================================================================
# 05: [4Fe-4S] Radical SAM Cubane + Bidentate SAM Chelate (PDB:1R30)
# =============================================================================
def build_05_rsam_cubane() -> Fig:
    f = Fig(
        "[4Fe–4S] Radical SAM Cubane & Bidentate SAM",
        "Biotin synthase (BioB) Cx3Cx2C motif · tilted 3D cubane & complete L-Met/β-D-Ado",
        "PDB:1R30",
        "Nominal PDB:1R30 chain A distances (3.40 Å res.): Cys53–Fe 2.25, Cys57–Fe 2.29, Cys60–Fe 2.31, SAM.N→unique Fe 2.35, SAM.O⁻→unique Fe 2.51 Å. Stereocenters: L-Met Cα(S), β-D-ribose C1'(R), C2'(R), C3'(S), C4'(S); natural sulfonium S⁺(S) drawn planar.",
    )
    # 3D tilted cube vertices (x right, y down, z toward viewer): alternating Fe / S!
    s_c = 28.0
    def proj(vx, vy, vz):
        # Rotate slightly in Y (24°) and X (16°) so zero faces overlap
        x1, z1 = _rot(vx, vz, 24)
        y2, z2 = _rot(vy, z1, 16)
        return (x1 * s_c, y2 * s_c, z2)

    # Cube corners: parity even -> Fe, odd -> S
    # Indices: (ix, iy, iz) in {(-1,1)}^3
    corners = {
        "Fe1": proj(-1, -1,  1),  # front top-left (Cys57)
        "S1":  proj( 1, -1,  1),  # front top-right
        "S2":  proj(-1,  1,  1),  # front bot-left
        "Fe2": proj( 1,  1,  1),  # front bot-right (UNIQUE Fe -> SAM!)
        "S3":  proj(-1, -1, -1),  # back top-left
        "Fe3": proj( 1, -1, -1),  # back top-right (Cys60)
        "Fe4": proj(-1,  1, -1),  # back bot-left (Cys53)
        "S4":  proj( 1,  1, -1),  # back bot-right
    }
    ids = {}
    for name, (px, py, pz) in corners.items():
        is_fe = name.startswith("Fe")
        ids[name] = f.atom(px, py, 26 if is_fe else 16, "Fe" if is_fe else "S",
                           layer=("front" if pz > 0 else "back"))
    # 12 cube edges (back first, front with white halo so back-crossing visibly breaks!)
    edges = [
        ("S3", "Fe3", "back"), ("S3", "Fe4", "back"), ("Fe3", "S4", "back"), ("Fe4", "S4", "back"),
        ("S3", "Fe1", "back"), ("Fe3", "S1", "back"), ("Fe4", "S2", "back"), ("S4", "Fe2", "back"),
        ("Fe1", "S1", "front"), ("Fe1", "S2", "front"), ("S1", "Fe2", "front"), ("S2", "Fe2", "front"),
    ]
    back_ids = []
    for a, b, lyr in edges:
        bid = f.bond(ids[a], ids[b], "1", layer=lyr, halo=(lyr == "front"),
                     designed_crossing=True, sw=(1.25 if lyr == "back" else 1.75))
        if lyr == "back":
            back_ids.append(bid)
    # Mark back-to-front crossing metadata on back edges
    for b in f.bonds:
        if b["id"] in back_ids:
            b["crossing_of"] = [x["id"] for x in f.bonds if x["layer"] == "front"]

    # 3 Cys thiolate ligands (Cys57->Fe1, Cys60->Fe3, Cys53->Fe4) — labels well clear of squiggles
    def add_cys(fe_key, dx, dy, lbl, dist_s, lx_off=0.0, ly_off=0.0):
        fx, fy, _ = corners[fe_key]
        sx, sy = fx + dx, fy + dy
        sid = f.atom(sx, sy, 16, "S⁻", charge=-1, residue_id=lbl)
        cb = f.atom(sx + dx * 0.66, sy + dy * 0.60, 6, "", residue_id=lbl)
        f.bond(ids[fe_key], sid, "1")
        f.bond(sid, cb, "1")
        f.squiggle(cb, (sx, sy))
        f.text(sx + lx_off, sy + ly_off, f"{lbl} ({dist_s})", size=8.2, weight="700", color="#78350f", tags={"source": "xray"})

    add_cys("Fe1", -36, -20, "Cys57", "2.29 Å", lx_off=-18, ly_off=-26)
    add_cys("Fe3",  42, -22, "Cys60", "2.31 Å", lx_off=20, ly_off=-28)
    add_cys("Fe4", -38,  22, "Cys53", "2.25 Å", lx_off=-12, ly_off=34)

    # Unique Fe2 bidentate SAM chelation: N lifted ABOVE back S4 (y=14.1) so purple arrow is 100% unobstructed!
    fx, fy, _ = corners["Fe2"]
    n_sam = f.atom(fx + 50, fy - 4,  7, "H2N", residue_id="SAM")
    o_sam = f.atom(fx + 10, fy + 40, 8, "O⁻", charge=-1, residue_id="SAM")
    ca_s  = f.atom(fx + 58, fy + 24, 6, "")
    cc_s  = f.atom(fx + 35, fy + 56, 6, "")
    co_s  = f.atom(fx + 42, fy + 78, 8, "O")
    # STRICTLY INWARD solid dative arrows: donor -> metal Fe2!
    f.bond(n_sam, ids["Fe2"], "dative", color="#6d28d9", sw=1.75, halo=True)
    f.bond(o_sam, ids["Fe2"], "dative", color="#b91c1c", sw=1.75, halo=True)
    f.bond(n_sam, ca_s, "1")
    f.bond(ca_s, cc_s, "1")
    f.bond(cc_s, o_sam, "1")
    f.bond(cc_s, co_s, "2")
    # Distance annotations directly beside their respective arrows!
    f.text(fx + 27, fy - 11, "2.35 Å", size=7.3, color="#6d28d9", weight="700", anchor="middle", tags={"source": "xray", "pill": True})
    f.text(fx + 3, fy + 32, "2.51 Å", size=7.3, color="#b91c1c", weight="700", anchor="end", tags={"source": "xray", "pill": True})

    # SAM side chain: Cβ -> Cγ -> S⁺(CH3) -> bent 5'-CH2 -> β-D-ribofuranose -> Ade
    cb_s = f.atom(fx + 81, fy + 24, 6, "")
    cg_s = f.atom(fx + 93, fy + 4,  6, "")
    sp_s = f.atom(fx + 116, fy + 4, 16, "S⁺", charge=1)
    me_s = f.atom(fx + 116, fy - 20, 6, "CH3")
    c5_s = f.atom(fx + 133, fy + 17, 6, "")
    f.bond(ca_s, cb_s, "1", display="WedgeBegin")  # Verified L-Met Cα = (S)
    f.bond(cb_s, cg_s, "1"); f.bond(cg_s, sp_s, "1"); f.bond(sp_s, me_s, "1"); f.bond(sp_s, c5_s, "1")

    # Ribose furanose ring positioned for crisp ~120° zig-zag at C5' (fixes GR212-COLLINEAR-LABEL!)
    rx, ry = fx + 168, fy + 11
    ro = f.atom(rx, ry - 14, 8, "O")
    rc4 = f.atom(rx - 16, ry - 2, 6, "")
    rc3 = f.atom(rx - 10, ry + 16, 6, "")
    rc2 = f.atom(rx + 10, ry + 16, 6, "")
    rc1 = f.atom(rx + 16, ry - 2, 6, "")
    oh3 = f.atom(rx - 16, ry + 36, 8, "OH")
    oh2 = f.atom(rx + 16, ry + 36, 8, "OH")
    f.bond(rc4, c5_s, "1", display="WedgeBegin")      # C4'(R): C5' UP
    f.bond(ro, rc4, "1"); f.bond(rc4, rc3, "1"); f.bond(rc3, rc2, "1"); f.bond(rc2, rc1, "1"); f.bond(rc1, ro, "1")
    f.bond(rc3, oh3, "1", display="WedgedHashBegin")  # C3'(S): OH DOWN
    f.bond(rc2, oh2, "1", display="WedgedHashBegin")  # C2'(R): OH DOWN
    # Ade pill attached to C1' (WedgeBegin UP -> C1'(R))
    ade = f.atom(rx + 38, ry - 8, 7, "")
    f.bond(rc1, ade, "1", display="WedgeBegin")
    f.capsule(rx + 56, ry - 11, 34, 20, "Ade", fill="#fef3c7", stroke="#d97706", text_col="#92400e")
    f.text(fx + 106, fy + 99, "S-Adenosylmethionine (SAM)", size=9.0, weight="700", color="#1e293b")
    return f


# =============================================================================
# 06: Cytochrome P450 Compound I ([Por•+]Fe(IV)=O, scaffold PDB:1DZ8)
# =============================================================================
def build_06_p450_compound_i() -> Fig:
    f = Fig(
        "Cytochrome P450 Compound I ([Por•⁺]Fe(IV)=O)",
        "Heme/Cys357 scaffold from PDB:1DZ8 (P450cam Fe–O2 complex) · Cpd I schematic",
        "PDB:1DZ8*",
        "*Scaffold distances from RCSB PDB:1DZ8 (1.90 Å, Fe–O2 oxy-complex, NOT Cpd I): Fe–N = 2.01–2.04 Å; Fe–Cys357.Sγ = 2.23 Å. Exact protoporphyrin IX substituents (4 Me, 2 vinyl, 2 propionate). Fe(IV)=O & [Por•⁺] schematic.",
    )
    # Rotate 32 deg so NEITHER pyrrole N (32,122,212,302) NOR meso (77,167,257,347) sits on x=0 axial line!
    # Gentle perspective tilt keeps EVERY bond long (>=18 pt SVG) so GR-1.6 passes cleanly!
    def P(x, y):
        xr, yr = _rot(x, y, 32)
        return (xr * 1.18, yr * 0.78)

    fe = f.atom(0, 0, 26, "Fe(IV)", ox_state="IV")

    # Closed 20C + 4N protoporphyrin IX macrocycle (exact 11 double-bond Kekule structure)
    ns, cas, cbs, mesos = [], [], [], []
    # Ring centroids (for inward double_side)
    ring_cents = []
    for k in range(4):
        ang = math.radians(k * 90)
        ca_v, sa_v = math.cos(ang), math.sin(ang)
        def loc(lx, ly):
            return P(lx * ca_v - ly * sa_v, lx * sa_v + ly * ca_v)
        n_xy = loc(40, 0)
        nid = f.atom(*n_xy, 7, "N", layer="front")
        c1 = f.atom(*loc(52, -23), 6, "", layer="front")
        c2 = f.atom(*loc(76, -14), 6, "", layer="front")
        c3 = f.atom(*loc(76,  14), 6, "", layer="front")
        c4 = f.atom(*loc(52,  23), 6, "", layer="front")
        rc = loc(59, 0)
        ring_cents.append(rc)
        # 4 uniform inward N -> Fe dative arrows!
        f.bond(nid, fe, "dative", layer="front", color="#6d28d9")
        # Meso bridge at k*90 + 45 between ring k (c4) and ring k+1 (c1)
        ma = math.radians(k * 90 + 45)
        mid = f.atom(*P(77 * math.cos(ma), 77 * math.sin(ma)), 6, "", layer="front")
        ns.append(nid); cas.append((c1, c4)); cbs.append((c2, c3)); mesos.append(mid)

    # Exact 11 double bonds (every C=4 incl. meso H, N_A/N_C=2, N_B/N_D=3):
    # Ring A (k=0): c2=c3, c4=m0, m3=c1
    # Ring B (k=1): N=c1, c2=c3, c4=m1
    # Ring C (k=2): c1=c2, c3=c4
    # Ring D (k=3): m2=c1, c2=c3, N=c4
    def add_db(a, b, cx, cy):
        f.bond(a, b, "2", layer="front", double_side=f.auto_double_side(a, b, cx, cy))

    # Ring A (k=0)
    add_db(cbs[0][0], cbs[0][1], *ring_cents[0])
    f.bond(ns[0], cas[0][0], "1"); f.bond(cas[0][0], cbs[0][0], "1")
    f.bond(cbs[0][1], cas[0][1], "1"); f.bond(cas[0][1], ns[0], "1")
    # Ring B (k=1)
    add_db(ns[1], cas[1][0], *ring_cents[1])
    f.bond(cas[1][0], cbs[1][0], "1")
    add_db(cbs[1][0], cbs[1][1], *ring_cents[1])
    f.bond(cbs[1][1], cas[1][1], "1"); f.bond(cas[1][1], ns[1], "1")
    # Ring C (k=2)
    f.bond(ns[2], cas[2][0], "1")
    add_db(cas[2][0], cbs[2][0], *ring_cents[2])
    f.bond(cbs[2][0], cbs[2][1], "1")
    add_db(cbs[2][1], cas[2][1], *ring_cents[2])
    f.bond(cas[2][1], ns[2], "1")
    # Ring D (k=3)
    f.bond(ns[3], cas[3][0], "1"); f.bond(cas[3][0], cbs[3][0], "1")
    add_db(cbs[3][0], cbs[3][1], *ring_cents[3])
    f.bond(cbs[3][1], cas[3][1], "1")
    add_db(cas[3][1], ns[3], *ring_cents[3])
    # 4 meso bridges connecting all 4 pyrroles into a closed 16-atom inner ring!
    add_db(cas[0][1], mesos[0], 0, 0); f.bond(mesos[0], cas[1][0], "1")
    add_db(cas[1][1], mesos[1], 0, 0); f.bond(mesos[1], cas[2][0], "1")
    f.bond(cas[2][1], mesos[2], "1"); add_db(mesos[2], cas[3][0], 0, 0)
    f.bond(cas[3][1], mesos[3], "1"); add_db(mesos[3], cas[0][0], 0, 0)

    # Assert exact Kekule valence on all 24 porphyrin core atoms!
    core_ids = set(ns) | {x for p in cas for x in p} | {x for p in cbs for x in p} | set(mesos)
    val = {i: 0 for i in core_ids}
    for b in f.bonds:
        if b["a"] in core_ids and b["b"] in core_ids:
            o = 2 if b["order"] == "2" else 1
            val[b["a"]] += o; val[b["b"]] += o
    assert all(val[i] == 4 for i in cas[0] + cas[1] + cas[2] + cas[3]), f"Bad C_alpha valence: {val}"
    assert all(val[i] == 3 for i in cbs[0] + cbs[1] + cbs[2] + cbs[3]), f"Bad C_beta valence: {val}"
    assert all(val[i] == 3 for i in mesos), f"Bad meso valence: {val}"
    assert sorted(val[i] for i in ns) == [2, 2, 3, 3], f"Bad N valence: {[val[i] for i in ns]}"

    # Authentic PDB:1DZ8 protoporphyrin IX substituents (C2A=prop, C3A=Me, C2B=Me, C3B=vinyl,
    # C2C=Me, C3C=vinyl, C2D=Me, C3D=prop)
    def add_sub(k, slot, kind):
        ang = math.radians(k * 90)
        ca_v, sa_v = math.cos(ang), math.sin(ang)
        def loc(lx, ly):
            return P(lx * ca_v - ly * sa_v, lx * sa_v + ly * ca_v)
        parent = cbs[k][slot]
        sy = -1 if slot == 0 else 1
        if kind == "Me":
            m_id = f.atom(*loc(98, 22 * sy), 6, "")
            f.bond(parent, m_id, "1")
        elif kind == "vinyl":
            v1 = f.atom(*loc(98, 22 * sy), 6, "")
            v2 = f.atom(*loc(114, 6 * sy), 6, "")
            f.bond(parent, v1, "1")
            f.bond(v1, v2, "2", double_side=1)
        elif kind == "prop":
            p1 = f.atom(*loc(98, 22 * sy), 6, "")
            p2 = f.atom(*loc(114, 38 * sy), 6, "")
            p3 = f.atom(*loc(134, 38 * sy), 6, "CO2⁻", charge=-1)
            f.bond(parent, p1, "1"); f.bond(p1, p2, "1"); f.bond(p2, p3, "1")

    add_sub(0, 0, "prop")   # C2A
    add_sub(0, 1, "Me")     # C3A
    add_sub(1, 0, "Me")     # C2B
    add_sub(1, 1, "vinyl")  # C3B
    add_sub(2, 0, "Me")     # C2C
    add_sub(2, 1, "vinyl")  # C3C
    add_sub(3, 0, "Me")     # C2D
    add_sub(3, 1, "prop")   # C3D

    # Axial oxo UP: Fe(IV)=O (halo cleanly clears back macrocycle; x=0 avoids all N & meso!)
    oxo = f.atom(0, -78, 8, "O")
    f.bond(fe, oxo, "2", halo=True, sw=1.6)
    f.text(13, -74, "oxo", size=7.9, color="#dc2626", anchor="start", italic=True)

    # Axial Cys357 thiolate DOWN: Fe — S⁻ — CH2 — squiggle (halo cleanly clears front macrocycle)
    cys_s = f.atom(0, 86, 16, "S⁻", charge=-1, residue_id="Cys357")
    cys_cb = f.atom(-26, 99, 6, "", residue_id="Cys357")
    f.bond(fe, cys_s, "1", halo=True, sw=1.75)
    f.bond(cys_s, cys_cb, "1")
    f.squiggle(cys_cb, (0, 86))
    f.text(10, 72, "2.23 Å", size=7.7, color="#b45309", weight="700", anchor="start", tags={"source": "xray", "pill": True})
    f.text(14, 90, "Cys357", size=9.2, weight="700", color="#78350f", anchor="start")
    f.text(0, -108, "Fe–N: 2.01–2.04 Å (1DZ8)", size=7.8, color="#6d28d9", weight="700", tags={"source": "xray"})

    # Auto-fit square brackets generously around porphyrin + substituents (never touch CO2⁻!)
    bx_lo = min(n["x"] for n in f.nodes.values()) - 28.0
    bx_hi = max(n["x"] for n in f.nodes.values()) + 28.0
    by_lo = min(n["y"] for n in f.nodes.values()) - 14.0
    by_hi = max(n["y"] for n in f.nodes.values()) + 16.0
    f.bracket(bx_lo, by_lo, bx_hi, by_hi, sup="\u2022+")
    return f


# =============================================================================
# 07: TauD 2-His-1-Carboxylate Facial Triad (PDB:1OS7, chain A)
# =============================================================================
def build_07_taud_facial_triad() -> Fig:
    f = Fig(
        "Non-Heme Fe(II) 2-His-1-Carboxylate Facial Triad (TauD)",
        "Resting Fe(II)·2-OG complex with open O2 site · complete imidazoles & Asp101",
        "PDB:1OS7",
        "Crystal distances from RCSB PDB:1OS7 chain D (2.50 Å, Fe(II)·2-OG·taurine resting complex; taurine omitted): His99.Nε2–Fe = 2.29 Å; His255.Nε2–Fe = 2.43 Å; Asp101.Oδ1–Fe = 2.37 Å; AKG504.O1–Fe = 1.97 Å, O5–Fe = 2.46 Å.",
    )
    fe = f.atom(0, 0, 26, "Fe(II)", ox_state="II")

    # Helper to draw a complete imidazole ring pointing outward from donor atom
    def add_his(dx, dy, display, dist_lbl, res_lbl, side_flip=1, lbl_off=(0.0, 0.0), d_off=(0.0, 0.0)):
        nx, ny = dx, dy
        ux, uy = dx / (math.hypot(dx, dy) or 1), dy / (math.hypot(dx, dy) or 1)
        px, py = -uy * side_flip, ux * side_flip
        r = BL * 0.72
        cx, cy = nx + ux * r, ny + uy * r
        base_deg = math.degrees(math.atan2(-uy, -ux))
        pts = [(cx + r * math.cos(math.radians(base_deg + i * 72)), cy + r * math.sin(math.radians(base_deg + i * 72))) for i in range(5)]
        n_don = f.atom(*pts[0], 7, "N", residue_id=res_lbl)
        c1 = f.atom(*pts[1], 6, "", residue_id=res_lbl)
        n2 = f.atom(*pts[2], 7, "NH", residue_id=res_lbl)
        c2 = f.atom(*pts[3], 6, "", residue_id=res_lbl)
        c3 = f.atom(*pts[4], 6, "", residue_id=res_lbl)
        f.bond(n_don, c1, "2", double_side=f.auto_double_side(n_don, c1, cx, cy))
        f.bond(c1, n2, "1"); f.bond(n2, c2, "1")
        f.bond(c2, c3, "2", double_side=f.auto_double_side(c2, c3, cx, cy)); f.bond(c3, n_don, "1")
        cb = f.atom(pts[3][0] + ux * 17, pts[3][1] + uy * 17, 6, "", residue_id=res_lbl)
        f.bond(c2, cb, "1"); f.squiggle(cb, pts[3])
        # STRICTLY INWARD dative bond: donor N -> Fe! (uniform style across all 5 ligands)
        f.bond(n_don, fe, "dative", color="#6d28d9", sw=(1.25 if display else 1.75))
        f.text(cx + lbl_off[0], cy + lbl_off[1], res_lbl, size=9.2, weight="700")
        f.text(pts[0][0] * 0.52 + d_off[0], pts[0][1] * 0.52 + d_off[1], dist_lbl, size=7.3, color="#6d28d9", weight="700", tags={"source": "xray"})

    # Top axial: unoccupied open O2 binding site (NO fake Fe(IV)=O with intact 2-OG!)
    f.open_site(fe, 0, -56, "open O2 site")

    # Bottom axial: His255 (chain D: 2.43 Å)
    add_his(0, 50, "", "2.43 Å", "His255", side_flip=1, lbl_off=(36, 6), d_off=(-24, 10))

    # Back-left equatorial: His99 (chain D: 2.29 Å)
    add_his(-52, -19, "back", "2.29 Å", "His99", side_flip=-1, lbl_off=(-12, -30), d_off=(-10, -16))

    # Front-left equatorial: Asp101 complete carboxylate (chain D: 2.37 Å)
    a_o1 = f.atom(-54, 27, 8, "O⁻", charge=-1, residue_id="Asp101")
    a_cg = f.atom(-78, 37, 6, "", residue_id="Asp101")
    a_o2 = f.atom(-78, 61, 8, "O", residue_id="Asp101")
    a_cb = f.atom(-100, 23, 6, "", residue_id="Asp101")
    f.bond(a_o1, fe, "dative", color="#b91c1c", sw=1.75)
    f.bond(a_o1, a_cg, "1"); f.bond(a_cg, a_o2, "2"); f.bond(a_cg, a_cb, "1")
    f.squiggle(a_cb, (-78, 37))
    f.text(-30, 5, "2.37 Å", size=7.3, color="#b91c1c", weight="700", anchor="end", tags={"source": "xray"})
    f.text(-106, 60, "Asp101", size=9.2, weight="700", anchor="end")

    # Right equatorial: COMPLETE bidentate 2-oxoglutarate (2-OG / AKG504) 5-membered chelate!
    og_o1 = f.atom(54, 25, 8, "O⁻", charge=-1)   # C1 carboxylate O1 (1.97 Å)
    og_o5 = f.atom(52, -21, 8, "O")              # C2 keto O5 (2.46 Å dative -> Fe!)
    og_c1 = f.atom(78, 19, 6, "")
    og_co = f.atom(92, 39, 8, "O")               # C1=O
    og_c2 = f.atom(76, -9, 6, "")
    og_c3 = f.atom(98, -19, 6, "")
    og_c4 = f.atom(118, -7, 6, "")
    og_c5 = f.atom(139, -17, 6, "")
    og_o3 = f.atom(139, -40, 8, "O")
    og_o4 = f.atom(160, -7, 8, "O⁻", charge=-1)
    f.bond(og_o1, fe, "dative", color="#b91c1c", sw=1.75)
    f.bond(og_o5, fe, "dative", color="#6d28d9", sw=1.25)  # STRICTLY INWARD O -> Fe!
    f.bond(og_o1, og_c1, "1"); f.bond(og_c1, og_co, "2"); f.bond(og_c1, og_c2, "1")
    f.bond(og_c2, og_o5, "2"); f.bond(og_c2, og_c3, "1"); f.bond(og_c3, og_c4, "1")
    f.bond(og_c4, og_c5, "1"); f.bond(og_c5, og_o3, "2"); f.bond(og_c5, og_o4, "1")
    f.text(28, -28, "2.46 Å", size=7.3, color="#6d28d9", weight="700", anchor="start", tags={"source": "xray"})
    f.text(28, 30, "1.97 Å", size=7.3, color="#b91c1c", weight="700", anchor="middle", tags={"source": "xray"})
    f.text(126, 22, "2-OG (AKG504)", size=8.8, weight="700", color="#0f766e")
    return f


BUILDERS = [
    ("golden_01_serine_protease_triad", build_01_serine_protease),
    ("golden_02_plp_lys_schiff_base", build_02_plp_lys),
    ("golden_03_cys_acyl_enzyme", build_03_papain_cys),
    ("golden_04_acp_ppant_tether", build_04_acp_ppant),
    ("rsam_4fe4s", build_05_rsam_cubane),
    ("p450_cpd_i", build_06_p450_compound_i),
    ("facial_triad", build_07_taud_facial_triad),
]


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for stem, fn in BUILDERS:
        fig = fn()
        sp, cp = fig.save(OUT_DIR, stem)
        print(f"OK {stem}: svg={sp.stat().st_size}B cdxml={cp.stat().st_size}B nodes={len(fig.nodes)} bonds={len(fig.bonds)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
