#!/usr/bin/env python3
"""residue_layer.py - add protein-residue active-site layer to ACS-1996 CDXML.
MIT License. Clean-room. Never sets bond Display="Wavy"; truncation uses <curve>."""
import sys, json, math, argparse, os
import xml.etree.ElementTree as ET

DEFAULT_PKA = {"Asp": 3.9, "Glu": 4.2, "His": 6.0, "Cys": 8.3, "Tyr": 10.1, "Lys": 10.5,
               "Arg": 12.5, "Ser": 13.0, "Thr": 13.0, "Nterm": 8.0, "Cterm": 3.1}
ACIDIC = {"Asp", "Glu", "Cys", "Tyr", "Ser", "Thr", "Cterm"}
EMPTY = '<?xml version="1.0"?><CDXML BondLength="14.4"><page id="1"/></CDXML>'


def expected_state(aa, assay_pH=7.4, pKa_override=None):
    key = aa[:3] if aa[:3] in DEFAULT_PKA else aa
    pka = pKa_override if pKa_override is not None else DEFAULT_PKA.get(key)
    if pka is None:
        return "neutral"
    prot = assay_pH < pka
    if key in ACIDIC:
        return "neutral" if prot else "anionic"
    return "cationic" if prot else "neutral"


def ring_centroid(points):
    pts = list(points)
    if not pts:
        raise ValueError("no points")
    return (sum(p[0] for p in pts) / len(pts), sum(p[1] for p in pts) / len(pts))


class _Ctx:
    def __init__(self, root):
        self.root = root
        self.page = root.find(".//page")
        if self.page is None:
            self.page = ET.SubElement(root, "page", id="1")
        ids = [int(e.get("id")) for e in root.iter() if (e.get("id") or "").isdigit()]
        self.nid = max(ids + [1000]) + 1
        self.frag = None

    def id(self):
        self.nid += 1
        return str(self.nid)

    def fragment(self):
        if self.frag is None:
            self.frag = ET.SubElement(self.page, "fragment", id=self.id())
        return self.frag


def _tag(el, name, val):
    ET.SubElement(el, "objecttag", Name=name, Value=str(val))


def _fmt(*xs):
    return " ".join("%.2f" % x for x in xs)


def _text(ctx, x, y, s, size="10", **tags):
    t = ET.SubElement(ctx.page, "t", id=ctx.id(), p=_fmt(x, y))
    ET.SubElement(t, "s", font="3", size=size, face="0").text = s
    for k, v in tags.items():
        _tag(t, k, v)
    return t


def _curve(ctx, pts, z, role, line="Solid", color=None):
    flat = []
    for p in pts:
        flat += list(p)
    c = ET.SubElement(ctx.page, "curve", id=ctx.id(), CurvePoints=_fmt(*flat),
                      Closed="false", Z=str(z), LineType=line)
    if color:
        c.set("color", color)
    _tag(c, "role", role)
    return c


def _wave(ctx, x, y, ang, role="truncation_wave", half=6.0):
    px, py = -math.sin(ang), math.cos(ang)
    pts = []
    for i in range(9):
        s = -half + 2 * half * i / 8
        a = 1.5 * math.sin(i * math.pi / 2)
        pts.append((x + px * s + math.cos(ang) * a, y + py * s + math.sin(ang) * a))
    return _curve(ctx, pts, 2, role)


def _line(ctx, a, b, fade="50", role="nonbonded"):
    g = ET.SubElement(ctx.page, "graphic", id=ctx.id(), GraphicType="Line", LineType="Dashed",
                      FadePercent=fade, BoundingBox=_fmt(a[0], a[1], b[0], b[1]), Z="1")
    _tag(g, "role", role)
    return g


def _node_xy(root, nid):
    for n in root.iter("n"):
        if n.get("id") == str(nid):
            x, y = map(float, n.get("p", "0 0").split()[:2])
            return n, (x, y)
    return None, None


def _pt(root, ref, rmap):
    if isinstance(ref, (list, tuple)) and len(ref) == 2 and all(isinstance(v, (int, float)) for v in ref):
        return tuple(map(float, ref))
    if isinstance(ref, str) and ref in rmap:
        return rmap[ref]
    _, xy = _node_xy(root, ref)
    if xy is None:
        raise ValueError("unresolved endpoint %r" % (ref,))
    return xy


def apply_residue_layer(cdxml_xml_or_path, spec, out_cdxml_path=None, out_sidecar_path=None):
    src = cdxml_xml_or_path
    if not src.lstrip().startswith("<") and os.path.exists(src):
        with open(src, encoding="utf-8") as f:
            src = f.read()
    root = ET.fromstring(src)
    ctx = _Ctx(root)
    pH = spec.get("assay_pH", 7.4)
    side = {"residues": [], "interactions": [], "pocket": None, "distance_issues": [],
            "assay_pH": pH, "wavy_bonds_added": 0}
    rmap = {}
    for r in spec.get("residues", []):
        rid, (x, y) = r["id"], r["anchor"]
        ang = math.radians(r.get("angle_deg", 0.0))
        state = r.get("state") or expected_state(r.get("aa", rid[:3]), pH, r.get("pKa"))
        n = ET.SubElement(ctx.fragment(), "n", id=ctx.id(), p=_fmt(x, y),
                          NodeType="ExternalConnectionPoint")
        _tag(n, "residue_id", rid); _tag(n, "residue_role", r.get("role", "")); _tag(n, "residue_state", state)
        _wave(ctx, x, y, ang)
        _text(ctx, x + 10 * math.cos(ang), y + 10 * math.sin(ang), rid, residue_label=rid)
        rmap[rid] = (x, y)
        side["residues"].append({"id": rid, "role": r.get("role", ""), "state": state, "node": n.get("id")})
    for it in spec.get("interactions", []):
        k = it["type"]; rec = {"type": k}
        if k in ("hbond", "pi_pi", "cation_pi", "proton_relay", "salt_bridge"):
            a = it.get("from"); b = it.get("to")
            if k in ("pi_pi", "cation_pi"):
                a = ring_centroid(it["ring_a"]) if "ring_a" in it else _pt(root, a, rmap)
                b = ring_centroid(it["ring_b"]) if "ring_b" in it else _pt(root, b, rmap)
                rec["centroids"] = [a, b]
            else:
                a, b = _pt(root, a, rmap), _pt(root, b, rmap)
            if k == "salt_bridge":
                rec["rule"] = "GR7-001"
                if it.get("show_line", True):
                    _line(ctx, a, b, fade="75", role="salt_bridge")
            else:
                _line(ctx, a, b, role=k)
            d = it.get("distance_A")
            if d is not None:
                srcd = it.get("source") or {}
                if srcd:
                    t = _text(ctx, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2 - 3, "%.1f \u00c5" % d, size="8")
                    _tag(t, "distance_source", srcd.get("id") or json.dumps(srcd, sort_keys=True))
                else:
                    msg = "distance_A %.2f without source (%s)" % (d, k)
                    if it.get("require_source"):
                        raise ValueError(msg)
                    side["distance_issues"].append({"interaction": it.get("id", k), "issue": msg})
                rec["distance_A"] = d
        elif k in ("metal_coord_neutral", "metal_coord_anionic"):
            b = ET.SubElement(ctx.fragment(), "b", id=ctx.id(), B=str(it["metal"]), E=str(it["ligand"]),
                              Order="dative" if k.endswith("neutral") else "1")
            if k.endswith("anionic"):
                ln, _ = _node_xy(root, it["ligand"])
                if ln is not None:
                    ln.set("Charge", "-1")
            rec["bond"] = b.get("id")
        else:
            raise ValueError("unknown interaction " + k)
        side["interactions"].append(rec)
    pk = spec.get("pocket")
    if pk and pk.get("style", "arc") == "arc":
        cx, cy = pk["center"]; r = pk.get("radius", 40.0)
        a0, a1 = math.radians(pk.get("start_deg", 200)), math.radians(pk.get("end_deg", 340))
        n = max(4, int(pk.get("samples", 16)))
        pts = [(cx + r * math.cos(a0 + (a1 - a0) * i / n), cy + r * math.sin(a0 + (a1 - a0) * i / n))
               for i in range(n + 1)]
        _curve(ctx, pts, 1, "pocket_arc", "Dashed" if pk.get("dashed", True) else "Solid", "#BFBFBF")
        side["pocket"] = {"center": [cx, cy], "radius": r, "points": len(pts)}
    pp = spec.get("ppant")
    if pp:
        mode = pp.get("mode", "abbrev"); x, y = pp.get("anchor", (0, 0)); carrier = pp.get("carrier", "ACP")
        if mode == "expanded":
            _text(ctx, x, y, "S", ppant="S")
            _text(ctx, x + 8, y, "Ppant\u2013%s" % carrier, ppant="expanded_chain")
        elif mode == "wavy_arm":
            _text(ctx, x, y, "S", ppant="S")
            _wave(ctx, x + 8, y, 0.0, role="ppant_arm")
            _text(ctx, x + 18, y, carrier, ppant="carrier")
            if pp.get("ser"):
                _text(ctx, x + 18, y + 12, "(%s)" % pp["ser"], size="8", ppant="ser_note")
        elif mode == "abbrev":
            _text(ctx, x, y, "S\u2013%s" % carrier, ppant="abbrev")
        else:
            raise ValueError("bad ppant mode")
        side["ppant"] = {"mode": mode, "carrier": carrier}
    for b in root.iter("b"):
        if b.get("Display") == "Wavy" and b.get("id", "").isdigit() and int(b.get("id")) > 1000:
            raise AssertionError("wavy bond emitted")
    out = ET.tostring(root, encoding="unicode")
    if out_cdxml_path:
        with open(out_cdxml_path, "w", encoding="utf-8") as f:
            f.write(out)
    if out_sidecar_path:
        with open(out_sidecar_path, "w", encoding="utf-8") as f:
            json.dump(side, f, indent=2)
    return out, side


def check_structure_map_distances(interactions, ref_map, tol_A=0.15):
    res = []
    for it in interactions:
        key = it.get("id"); d = it.get("distance_A")
        if key is None or d is None or key not in ref_map:
            continue
        dev = abs(d - ref_map[key])
        res.append({"id": key, "drawn": d, "ref": ref_map[key], "dev": round(dev, 4), "ok": dev <= tol_A})
    return res


def _selftest():
    base = ('<CDXML><page id="1"><fragment id="10"><n id="11" p="0 0" Element="30"/>'
            '<n id="12" p="20 0" Element="8"/><n id="13" p="0 20" Element="7"/></fragment></page></CDXML>')
    spec = {"assay_pH": 7.4,
            "residues": [{"id": "His57", "aa": "His", "anchor": [50, 50], "role": "base"},
                         {"id": "Asp102", "aa": "Asp", "anchor": [80, 50], "angle_deg": 90}],
            "interactions": [
                {"type": "hbond", "from": "His57", "to": "Asp102", "distance_A": 2.8, "source": {"id": "PDB:1ABC"}, "id": "h1"},
                {"type": "pi_pi", "ring_a": [(0, 0), (2, 0), (2, 2), (0, 2)], "ring_b": [(10, 0), (12, 0), (12, 2), (10, 2)]},
                {"type": "proton_relay", "from": "11", "to": "12", "distance_A": 3.0},
                {"type": "salt_bridge", "from": "His57", "to": "Asp102"},
                {"type": "metal_coord_neutral", "metal": 11, "ligand": 13},
                {"type": "metal_coord_anionic", "metal": 11, "ligand": 12}],
            "pocket": {"style": "arc", "center": [40, 40], "radius": 30}}
    out, sc = apply_residue_layer(base, spec)
    r = ET.fromstring(out)
    checks = []
    o0, s0 = apply_residue_layer(base, {})
    checks.append(("noop", ET.tostring(ET.fromstring(base), encoding="unicode") == o0 and not s0["residues"]))
    checks.append(("no_wavy", 'Display="Wavy"' not in out and sc["wavy_bonds_added"] == 0))
    checks.append(("ecp_count", sum(1 for n in r.iter("n") if n.get("NodeType") == "ExternalConnectionPoint") == 2))
    labs = [t for t in r.iter("t") if t.find("s") is not None and t.find("s").text in ("His57", "Asp102")]
    checks.append(("labels", len(labs) == 2 and all(t.find("s").get("size") == "10" for t in labs)))
    checks.append(("waves", sum(1 for c in r.iter("curve") if any(o.get("Value") == "truncation_wave" for o in c.iter("objecttag"))) == 2))
    checks.append(("pipi_centroid", sc["interactions"][1]["centroids"] == [(1.0, 1.0), (11.0, 1.0)]))
    checks.append(("dist_src", any(o.get("Name") == "distance_source" for o in r.iter("objecttag"))
                   and len(sc["distance_issues"]) == 1))
    try:
        apply_residue_layer(base, {"interactions": [{"type": "hbond", "from": [0, 0], "to": [1, 1], "distance_A": 3, "require_source": True}]})
        checks.append(("require_source", False))
    except ValueError:
        checks.append(("require_source", True))
    orders = [b.get("Order") for b in r.iter("b")]
    ch = [n.get("Charge") for n in r.iter("n") if n.get("id") == "12"]
    checks.append(("metal", orders == ["dative", "1"] and ch == ["-1"]))
    arcs = [c for c in r.iter("curve") if any(o.get("Value") == "pocket_arc" for o in c.iter("objecttag"))]
    checks.append(("pocket", len(arcs) == 1 and arcs[0].get("Z") == "1" and not any("Arrow" in k for k in arcs[0].attrib)))
    checks.append(("salt_nobond", sc["interactions"][3]["rule"] == "GR7-001" and len(orders) == 2))
    ok = True
    for m in ("expanded", "wavy_arm", "abbrev"):
        o, s = apply_residue_layer(base, {"ppant": {"mode": m, "carrier": "PCP", "ser": "Ser1045"}})
        ok &= s["ppant"]["mode"] == m and 'Display="Wavy"' not in o
        if m == "wavy_arm":
            ok &= "ppant_arm" in o and "Ser1045" in o and ">PCP<" in o
    checks.append(("ppant3", ok))
    cm = check_structure_map_distances([{"id": "h1", "distance_A": 2.8}, {"id": "h2", "distance_A": 3.5}],
                                       {"h1": 2.9, "h2": 3.0})
    checks.append(("smap", cm[0]["ok"] and not cm[1]["ok"]))
    checks.append(("pka", expected_state("His") == "neutral" and expected_state("Asp") == "anionic"
                   and expected_state("Lys") == "cationic"))
    p = sum(1 for _, v in checks if v)
    for n, v in checks:
        print(("PASS " if v else "FAIL ") + n)
    print("RESIDUE_LAYER SELFTEST: %d/%d PASS" % (p, len(checks)))
    return 0 if p == len(checks) else 1


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--cdxml"); ap.add_argument("--spec"); ap.add_argument("--out")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        return _selftest()
    if not (a.cdxml and a.spec):
        ap.error("--cdxml and --spec required")
    with open(a.spec, encoding="utf-8") as f:
        spec = json.load(f)
    out = a.out or a.cdxml.replace(".cdxml", "_residues.cdxml")
    _, sc = apply_residue_layer(a.cdxml, spec, out, os.path.splitext(out)[0] + ".sidecar.json")
    print(json.dumps({"out": out, "residues": len(sc["residues"]), "issues": sc["distance_issues"]}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
