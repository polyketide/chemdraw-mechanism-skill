#!/usr/bin/env python3
"""golden_active_site_builder.py - golden ACS-1996 active-site CDXML examples + CD22 probes.
MIT License. Clean-room implementation, stdlib only."""
import json, os, sys, tempfile, xml.etree.ElementTree as ET
from xml.sax.saxutils import escape

try:
    import residue_layer  # noqa: F401  (optional; fallback helper below)
except Exception:
    residue_layer = None

W, H, MARGIN, MINC = 400.0, 320.0, 28.8, 36.0
HDR = ('<?xml version="1.0" encoding="UTF-8"?>\n'
       '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd">\n')

def _a(d):
    return " ".join('%s="%s"' % (k, escape(str(v), {'"': "&quot;"})) for k, v in d.items())

class Doc:
    """Minimal self-contained CDXML writer."""
    def __init__(s):
        s.nid, s.nodes, s.bonds, s.texts, s.graphics = 1000, [], [], [], []
    def _id(s):
        s.nid += 1
        return s.nid
    def node(s, x, y, el=None, label=None, **kw):
        x = min(max(x, MINC), W - MINC); y = min(max(y, MINC), H - MINC)
        i = s._id(); d = {"id": i, "p": "%.2f %.2f" % (x, y)}
        if el and el != 6: d["Element"] = el
        d.update(kw); s.nodes.append((d, label, x, y)); return i
    def bond(s, a, b, order=None, **kw):
        d = {"id": s._id(), "B": a, "E": b}
        if order: d["Order"] = order
        d.update(kw); s.bonds.append(d)
    def text(s, x, y, t, tags=None):
        x = min(max(x, MINC), W - MINC - 4 * len(t)); y = min(max(y, MINC), H - MINC)
        s.texts.append((s._id(), x, y, t, tags or {}))
    def arc(s, cx, cy, r):
        s.graphics.append({"id": s._id(), "GraphicType": "Arc", "ArcType": "Plain",
                           "BoundingBox": "%.2f %.2f %.2f %.2f" % (cx + r, cy, cx, cy - r)})
    def xml(s):
        o = [HDR, '<CDXML BondLength="14.40" BondSpacing="18" LineWidth="0.60" '
             'BoldWidth="2" HashSpacing="2.50" LabelFont="3" LabelSize="10" CaptionSize="10" '
             'BoundingBox="0 0 400 320">',
             '<fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable>',
             '<page id="1" BoundingBox="0 0 400 320"><fragment id="2">']
        for d, lab, x, y in s.nodes:
            if lab:
                o.append('<n %s><t p="%.2f %.2f"><s font="3" size="10">%s</s></t></n>'
                         % (_a(d), x - 3, y + 3.5, escape(lab)))
            else:
                o.append("<n %s/>" % _a(d))
        o += ["<b %s/>" % _a(b) for b in s.bonds]
        o.append("</fragment>")
        for item in s.texts:
            i, x, y, t = item[0], item[1], item[2], item[3]
            tags = item[4] if len(item) > 4 else {}
            if tags:
                ot = "".join('<objecttag Name="%s" Value="%s"/>' % (escape(k), escape(str(v))) for k, v in tags.items())
                o.append('<t id="%d" p="%.2f %.2f"><s font="3" size="10">%s</s>%s</t>' % (i, x, y, escape(t), ot))
            else:
                o.append('<t id="%d" p="%.2f %.2f"><s font="3" size="10">%s</s></t>' % (i, x, y, escape(t)))
        o += ["<graphic %s/>" % _a(g) for g in s.graphics]
        o.append("</page></CDXML>\n"); return "\n".join(o)

def _write(out, name, doc, spec=None, side=None):
    os.makedirs(out, exist_ok=True); p = os.path.join(out, name)
    with open(p, "w", encoding="utf-8") as f: f.write(doc.xml())
    base = p[:-6]
    if spec is not None:
        json.dump(spec, open(base + ".spec.json", "w"), indent=1)
    if side is not None:
        json.dump(side, open(base + ".asr_sidecar.json", "w"), indent=1)
    return p

def _g1():
    d = Doc()
    cb = d.node(80, 160); og = d.node(94, 160, 8, "O"); hg = d.node(108, 160, 1, "H")
    d.bond(cb, og); d.bond(og, hg)
    ne = d.node(150, 160, 7, "N"); c1 = d.node(160, 172); nd = d.node(180, 166, 7, "N")
    c2 = d.node(180, 150); c3 = d.node(164, 146); d.bond(ne, c1, "2"); d.bond(c1, nd)
    d.bond(nd, c2); d.bond(c2, c3, "2"); d.bond(c3, ne)
    hd = d.node(194, 172, 1, "H"); d.bond(nd, hd)
    o1 = d.node(236, 172, 8, "O"); cg = d.node(250, 180); o2 = d.node(264, 172, 8, "O")
    d.bond(o1, cg); d.bond(cg, o2, "2")
    d.bond(hg, ne, "hydrogen"); d.bond(hd, o1, "hydrogen")
    d.text(60, 200, "Ser195"); d.text(150, 200, "His57"); d.text(236, 200, "Asp102")
    d.text(140, 130, "2.8 \u00c5", tags={"source": "xray", "distance_source": "pdb:1ACB|xray"}); d.arc(170, 230, 120)
    spec = {"name": "serine_protease_triad", "residues": ["Ser195", "His57", "Asp102"],
            "interactions": [{"type": "hbond", "a": "Ser195.OG", "b": "His57.NE2", "distance": "2.8 \u00c5"},
                             {"type": "hbond", "a": "His57.ND1", "b": "Asp102.OD1"}],
            "proton_relay": ["Ser195", "His57", "Asp102"], "pocket": {"style": "arc"},
            "source": {"pdb": "1ACB", "kind": "xray"}}
    return d, spec

def _g2():
    d = Doc(); pts = [(120, 140), (132, 133), (145, 140), (145, 154), (132, 161), (120, 154)]
    ids = [d.node(x, y, 7 if i == 0 else 6, "N+" if i == 0 else None) for i, (x, y) in enumerate(pts)]
    for i in range(6): d.bond(ids[i], ids[(i + 1) % 6], "2" if i % 2 == 0 else "1")
    c4a = d.node(158, 133); d.bond(ids[2], c4a)
    nz = d.node(172, 140, 7, "N+"); d.bond(c4a, nz, "2")
    ce = d.node(186, 133); d.bond(nz, ce)
    h = d.node(110, 133, 1, "H"); d.bond(ids[0], h)
    o = d.node(80, 133, 8, "O-"); d.bond(h, o, "hydrogen")
    d.text(100, 190, "PLP"); d.text(176, 115, "Lys258"); d.text(60, 110, "Asp222")
    d.text(150, 260, "internal aldimine"); d.arc(140, 230, 110)
    return d, {"name": "plp_lys_schiff_base", "cofactor": "PLP", "residues": ["Lys258", "Asp222"],
               "interactions": [{"type": "schiff_base", "a": "PLP.C4A", "b": "Lys258.NZ"},
                                {"type": "salt_bridge", "a": "PLP.N1", "b": "Asp222.OD1"}]}

def _g3():
    d = Doc()
    cb = d.node(90, 160); s = d.node(104, 160, 16, "S"); c = d.node(118, 160)
    o = d.node(118, 146, 8, "O"); r = d.node(132, 168); d.bond(cb, s); d.bond(s, c)
    d.bond(c, o, "2"); d.bond(c, r)
    n1 = d.node(100, 110, 7, "N"); h1 = d.node(108, 120, 1, "H"); d.bond(n1, h1); d.bond(h1, o, "hydrogen")
    n2 = d.node(140, 110, 7, "N"); h2 = d.node(132, 120, 1, "H"); d.bond(n2, h2); d.bond(h2, o, "hydrogen")
    ne = d.node(200, 170, 7, "N"); d.text(70, 190, "Cys151"); d.text(190, 195, "His176")
    d.text(80, 80, "oxyanion hole (backbone NH)"); d.text(150, 250, "thioester acyl-enzyme")
    return d, {"name": "cys_acyl_enzyme", "residues": ["Cys151", "His176"],
               "interactions": [{"type": "covalent_thioester", "a": "Cys151.SG"},
                                {"type": "hbond", "a": "bb.NH1", "b": "acyl.O"},
                                {"type": "hbond", "a": "bb.NH2", "b": "acyl.O"}]}

def _g4():
    d = Doc(); og = d.node(80, 160, 8, "O"); p = d.node(94, 160, 15, "P"); d.bond(og, p)
    prev = p; x = 108
    for i in range(6):  # zigzag ppant arm (no wavy bonds)
        n = d.node(x, 152 if i % 2 == 0 else 160); d.bond(prev, n); prev = n; x += 13
    s = d.node(x, 152, 16, "S"); d.bond(prev, s)
    c1 = d.node(x + 13, 160); oo = d.node(x + 13, 174, 8, "O"); c2 = d.node(x + 26, 152)
    c3 = d.node(x + 39, 160); o3 = d.node(x + 39, 174, 8, "O-")
    d.bond(s, c1); d.bond(c1, oo, "2"); d.bond(c1, c2); d.bond(c2, c3); d.bond(c3, o3)
    d.text(60, 190, "Ser36 (ACP carrier)"); d.text(150, 125, "ppant arm"); d.text(220, 200, "malonyl-S\u2013ACP")
    return d, {"name": "acp_ppant_tether", "ppant": {"mode": "wavy_arm", "anchor": "Ser36"},
               "acyl": "malonyl", "carrier": "ACP", "notes": ["Ser36 carrier"]}

GOLDEN = [("golden_01_serine_protease_triad.cdxml", _g1), ("golden_02_plp_lys_schiff_base.cdxml", _g2),
          ("golden_03_cys_acyl_enzyme.cdxml", _g3), ("golden_04_acp_ppant_tether.cdxml", _g4)]

def build_golden_examples(out_dir):
    res = []
    for name, fn in GOLDEN:
        d, spec = fn()
        side = {"style": "ACS-1996", "file": name, "margins_min_pt": MARGIN,
                "source": spec.get("source"), "generator": "golden_active_site_builder"}
        res.append(_write(out_dir, name, d, spec, side))
    return res

def build_cd22_roundtrip_probes(out_dir):
    out = []
    d = Doc(); a = d.node(100, 160); b = d.node(114, 152); x = d.node(128, 160, None, None,
                                                                       NodeType="ExternalConnectionPoint")
    d.bond(a, b); d.bond(b, x); out.append(_write(out_dir, "probe_01_external_connection_point.cdxml", d))
    d = Doc(); h1 = d.node(86, 160, 1, "H"); o = d.node(100, 160, 8, "O"); h2 = d.node(114, 160, 1, "H")
    o2 = d.node(140, 160, 8, "O"); c = d.node(154, 160); m = d.node(168, 152)
    d.bond(h1, o); d.bond(o, h2); d.bond(h2, o2, "hydrogen"); d.bond(o2, c, "2"); d.bond(c, m)
    out.append(_write(out_dir, "probe_02_order_hydrogen.cdxml", d))
    d = Doc(); fe = d.node(150, 160, 26, "Fe"); n = d.node(120, 160, 7, "NH3")
    cl = d.node(180, 160, 17, "Cl-"); d.bond(n, fe, "dative"); d.bond(fe, cl, "1")
    out.append(_write(out_dir, "probe_03_order_dative.cdxml", d))
    return out

def _coords(root):
    for e in root.iter():
        if "p" in e.attrib:
            yield tuple(map(float, e.attrib["p"].split()))
        if e.tag == "graphic":
            v = list(map(float, e.attrib["BoundingBox"].split()))
            yield v[0], v[1]; yield v[2], v[3]

def selftest():
    tmp = tempfile.mkdtemp(); checks = []
    g = build_golden_examples(tmp); p = build_cd22_roundtrip_probes(tmp); allf = g + p
    roots = {}
    for f in allf:
        try: roots[os.path.basename(f)] = ET.parse(f).getroot()
        except ET.ParseError: roots[os.path.basename(f)] = None
    checks.append(("7 files parse", len(allf) == 7 and all(r is not None for r in roots.values())))
    rs = [r for r in roots.values() if r is not None]
    checks.append(("ACS attrs", all(r.get("BondLength") == "14.40" and r.get("BondSpacing") == "18"
                                    and r.get("LineWidth") == "0.60" and r.get("BoundingBox") == "0 0 400 320"
                                    for r in rs)))
    checks.append(("margins>=28.8", all(MARGIN <= x <= W - MARGIN and MARGIN <= y <= H - MARGIN
                                        for r in rs for x, y in _coords(r))))
    checks.append(("no wavy bonds", all(b.get("Display") != "Wavy" for r in rs for b in r.iter("b"))))
    txt = lambda n: "".join(roots[n].itertext())
    checks.append(("triad residues", all(k in txt(GOLDEN[0][0]) for k in ("Ser195", "His57", "Asp102", "2.8"))))
    s1 = json.load(open(os.path.join(tmp, "golden_01_serine_protease_triad.spec.json")))
    checks.append(("triad spec", s1["source"] == {"pdb": "1ACB", "kind": "xray"} and "proton_relay" in s1
                   and "pocket" in s1))
    checks.append(("sidecars", all(os.path.exists(f[:-6] + ".asr_sidecar.json") for f in g)))
    checks.append(("PLP/Lys258/Asp222", all(k in txt(GOLDEN[1][0]) for k in ("PLP", "Lys258", "Asp222", "N+"))))
    checks.append(("Cys151/His176", all(k in txt(GOLDEN[2][0]) for k in ("Cys151", "His176", "oxyanion"))))
    s4 = json.load(open(os.path.join(tmp, "golden_04_acp_ppant_tether.spec.json")))
    checks.append(("ppant wavy_arm", s4["ppant"]["mode"] == "wavy_arm" and "Ser36" in txt(GOLDEN[3][0])))
    r1, r2, r3 = (roots["probe_0%d" % i + s] for i, s in
                  ((1, "_external_connection_point.cdxml"), (2, "_order_hydrogen.cdxml"), (3, "_order_dative.cdxml")))
    checks.append(("ECP node", any(n.get("NodeType") == "ExternalConnectionPoint" for n in r1.iter("n"))))
    checks.append(("Order=hydrogen", any(b.get("Order") == "hydrogen" for b in r2.iter("b"))))
    orders = [b.get("Order") for b in r3.iter("b")]
    checks.append(("dative + Order=1", "dative" in orders and "1" in orders
                   and any(n.get("Element") == "26" for n in r3.iter("n"))))
    ok = 0
    for n, c in checks:
        print(("PASS " if c else "FAIL ") + n); ok += bool(c)
    print("GOLDEN_ACTIVE_SITE_BUILDER SELFTEST: %d/%d %s" % (ok, len(checks), "PASS" if ok == len(checks) else "FAIL"))
    return 0 if ok == len(checks) else 1

def main(a):
    if "--selftest" in a: return selftest()
    done = False
    if "--build-golden" in a:
        for f in build_golden_examples(a[a.index("--build-golden") + 1]): print(f)
        done = True
    if "--build-probes" in a:
        for f in build_cd22_roundtrip_probes(a[a.index("--build-probes") + 1]): print(f)
        done = True
    if not done:
        print("usage: --build-golden DIR | --build-probes DIR | --selftest"); return 2
    return 0

if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
