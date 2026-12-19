#!/usr/bin/env python3
# metallocluster_templates.py (P1-5) - MIT License, clean-room implementation.
"""CDXML templates for [4Fe-4S] rSAM cubane, P450 Compound I, and 2-His-1-carboxylate facial triad."""
import math, os, sys, xml.etree.ElementTree as ET

MARGIN = 28.8
EDGE = 20.0
SHIFT = (10.0, -8.0)
_Z_MAP = {"H": "1", "C": "6", "N": "7", "O": "8", "S": "16", "Fe": "26", "Cu": "29", "Zn": "30", "Mn": "25", "Co": "27", "Ni": "28", "Mo": "42"}
_Z_TO_SYM = {v: k for k, v in _Z_MAP.items()}


def _sym(val):
    return _Z_TO_SYM.get(str(val or ""), str(val or ""))

class _Doc:
    def __init__(s):
        s.nodes, s.bonds, s.texts, s.tags, s._id = [], [], [], [], 1
    def nid(s):
        s._id += 1; return s._id
    def node(s, x, y, el="C", label=None, charge=0, extra=None):
        i = s.nid(); s.nodes.append(dict(id=i, x=x, y=y, el=el, label=label or el, charge=charge, extra=extra or {})); return i
    def bond(s, a, b, order="1", extra=None, tags=None):
        i = s.nid(); s.bonds.append(dict(id=i, a=a, b=b, order=order, extra=extra or {}, tags=tags or {})); return i
    def text(s, x, y, t):
        s.texts.append((s.nid(), x, y, t))
    def tag(s, k, v):
        s.tags.append((k, v))
    def bbox(s):
        xs = [n["x"] for n in s.nodes] + [t[1] for t in s.texts]
        ys = [n["y"] for n in s.nodes] + [t[2] for t in s.texts]
        return min(xs), min(ys), max(xs), max(ys)
    def xml(s):
        x0, y0, x1, y1 = s.bbox()
        dx, dy = max(0, MARGIN - x0) + 2, max(0, MARGIN - y0) + 2  # guarantee margins
        W, H = x1 + dx + MARGIN + 2, y1 + dy + MARGIN + 2
        r = ET.Element("CDXML", BoundingBox=f"0 0 {W:.2f} {H:.2f}")
        pg = ET.SubElement(r, "page", BoundingBox=f"0 0 {W:.2f} {H:.2f}", Width=f"{W:.2f}", Height=f"{H:.2f}")
        fr = ET.SubElement(pg, "fragment", id="1")
        for k, v in s.tags: ET.SubElement(fr, "objecttag", Name=k, Value=str(v))
        for n in s.nodes:
            a = dict(id=str(n["id"]), p=f"{n['x']+dx:.2f} {n['y']+dy:.2f}", Element=_Z_MAP.get(n["el"], n["el"]), Label=n["label"])
            if n["charge"]: a["Charge"] = str(n["charge"])
            a.update({k: str(v) for k, v in n["extra"].items()})
            e = ET.SubElement(fr, "n", **a)
            ET.SubElement(ET.SubElement(e, "t"), "s").text = n["label"]
        for b in s.bonds:
            a = dict(id=str(b["id"]), B=str(b["a"]), E=str(b["b"]), Order=b["order"])
            a.update({k: str(v) for k, v in b["extra"].items()})
            e = ET.SubElement(fr, "b", **a)
            for k, v in b["tags"].items(): ET.SubElement(e, "objecttag", Name=k, Value=str(v))
        for i, x, y, t in s.texts:
            e = ET.SubElement(pg, "t", id=str(i), p=f"{x+dx:.2f} {y+dy:.2f}")
            ET.SubElement(e, "s").text = t
        return '<?xml version="1.0" encoding="UTF-8"?>\n' + ET.tostring(r, encoding="unicode")

def _off(c, d, k=1.0):
    return c[0] + k * d[0], c[1] + k * d[1]

def _unit(p, c):
    dx, dy = p[0] - c[0], p[1] - c[1]; L = math.hypot(dx, dy) or 1.0
    return dx / L, dy / L

def build_rsam_4fe4s_cdxml(cx=150, cy=150):
    d = _Doc(); d.tag("kind", "rsam_4fe4s"); d.tag("RS-02", "3xCys-S-"); d.tag("RS-03", "SAM_chelate_unique_Fe")
    h = EDGE / 2
    sq = [(-h, -h), (h, -h), (h, h), (-h, h)]
    back = [(cx + ox - SHIFT[0] / 2, cy + oy - SHIFT[1] / 2) for ox, oy in sq]
    front = [_off(p, SHIFT) for p in back]
    # alternate Fe/S on cube vertices
    be = ["Fe", "S", "Fe", "S"]; fe_ = ["S", "Fe", "S", "Fe"]
    bi = [d.node(*p, el=e) for p, e in zip(back, be)]
    fi = [d.node(*p, el=e) for p, e in zip(front, fe_)]
    for k in range(4):
        ex = {}; tg = {}
        if k == 3:  # back left edge hidden behind front face
            ex = {"CrossingBonds": "1", "Display": "Dash"}; tg = {"designed_crossing": "1"}
        d.bond(bi[k], bi[(k + 1) % 4], extra=ex, tags=tg)
        d.bond(fi[k], fi[(k + 1) % 4]); d.bond(bi[k], fi[k])
    c3 = ((sum(p[0] for p in back + front) / 8), (sum(p[1] for p in back + front) / 8))
    fes = [(bi[0], back[0]), (bi[2], back[2]), (fi[1], front[1]), (fi[3], front[3])]
    unique = fes[3]
    for idx, p in fes[:3]:
        u = _unit(p, c3); q = _off(p, u, 22)
        s = d.node(*q, el="S", label="Cys-S", charge=-1, extra={"ligand": "Cys"})
        d.bond(idx, s, "1", tags={"RS-02": "1"})
    idx, p = unique; u = _unit(p, c3); perp = (-u[1], u[0])
    n = d.node(*_off(_off(p, u, 22), perp, 10), el="N", label="N", extra={"ligand": "SAM"})
    o = d.node(*_off(_off(p, u, 22), perp, -10), el="O", label="O", charge=-1, extra={"ligand": "SAM"})
    ca = d.node(*_off(_off(p, u, 36), perp, 9), el="C", label="C", extra={"ligand": "SAM_backbone"})
    cc = d.node(*_off(_off(p, u, 36), perp, -9), el="C", label="C", extra={"ligand": "SAM_backbone"})
    # Donor B -> metal acceptor E (strictly inward), 5-membered N-Calpha-C(=O)-O chelate (no bogus N-O bond!)
    d.bond(n, idx, "dative", tags={"RS-03": "1"}); d.bond(o, idx, "1", tags={"RS-03": "1"})
    d.bond(n, ca, "1"); d.bond(ca, cc, "1"); d.bond(cc, o, "1")
    d.text(*_off(p, u, 48), "SAM")
    return d.xml()

def build_p450_compound_i_cdxml(cx=150, cy=150):
    d = _Doc(); d.tag("kind", "p450_cpd_i"); d.tag("BIOSYN-001", "Compound I")
    fe = d.node(cx, cy, el="Fe", extra={"ox_state": "IV"})
    for k in range(4):
        a = math.pi / 4 + k * math.pi / 2
        n = d.node(cx + 18 * math.cos(a), cy + 18 * math.sin(a), el="N", label="N", extra={"ligand": "pyrrole"})
        d.bond(n, fe, "dative")  # Donor N -> metal Fe (uniform inward coordination)
    o = d.node(cx, cy - 22, el="O", label="O", extra={"ligand": "oxo"})
    d.bond(fe, o, "2")
    s = d.node(cx, cy + 26, el="S", label="Cys-S", charge=-1, extra={"ligand": "Cys", "axial": "1"})
    d.bond(fe, s, "1")
    d.text(cx + 24, cy - 24, "Fe(IV)=O, porphyrin radical cation (Cpd I)")
    return d.xml()

def build_facial_triad_cdxml(cx=150, cy=150):
    d = _Doc(); d.tag("kind", "facial_triad")
    fe = d.node(cx, cy, el="Fe", extra={"ox_state": "II"})
    for (ox, oy), lab, el, order, lig in [((-20, 10), "His-N", "N", "dative", "His"),
                                         ((20, 10), "His-N", "N", "dative", "His"),
                                         ((0, 22), "Asp/Glu-COO", "O", "1", "carboxylate")]:
        a = d.node(cx + ox, cy + oy, el=el, label=lab, charge=-1 if el == "O" else 0, extra={"ligand": lig})
        d.bond(a, fe, order)  # Donor -> metal Fe (strictly inward)
    d.text(cx - 40, cy - 14, "2-OG"); d.text(cx + 26, cy - 14, "open O2 site")
    return d.xml()

def _root(x):
    if not x.lstrip().startswith("<") and os.path.exists(x):
        with open(x, encoding="utf-8") as f: x = f.read()
    return ET.fromstring(x)

def margins_ok(xml):
    r = _root(xml); pg = r.find("page"); W, H = float(pg.get("Width")), float(pg.get("Height"))
    pts = [tuple(map(float, e.get("p").split())) for e in r.iter() if e.get("p")]
    return all(MARGIN <= x <= W - MARGIN and MARGIN <= y <= H - MARGIN for x, y in pts)

def check_metallocenter_cdxml(xml_or_path, kind):
    err = []
    try: r = _root(xml_or_path)
    except Exception as e: return False, [f"parse: {e}"]
    N = {n.get("id"): n for n in r.iter("n")}; B = list(r.iter("b"))
    tags = {t.get("Name"): t.get("Value") for t in r.iter("objecttag")}
    texts = " ".join((s.text or "") for s in r.iter("s"))
    el = lambda i: _sym(N.get(i, ET.Element("x")).get("Element"))
    def fe_bonds():
        for b in B:
            a, e = b.get("B"), b.get("E")
            if el(a) == "Fe" and el(e) != "Fe": yield b, N[e]
            elif el(e) == "Fe" and el(a) != "Fe": yield b, N[a]
    fes = [n for n in N.values() if _sym(n.get("Element")) == "Fe"]
    if not fes: err.append("no Fe")
    if not margins_ok(xml_or_path): err.append("margins")
    if kind == "rsam_4fe4s":
        if len(fes) != 4 or sum(_sym(n.get("Element")) == "S" and not n.get("ligand") for n in N.values()) != 4: err.append("cubane")
        cys = [b for b, n in fe_bonds() if n.get("ligand") == "Cys" and b.get("Order") == "1" and n.get("Charge") == "-1"]
        if len(cys) != 3 or "RS-02" not in tags: err.append("RS-02")
        sam = {(b.get("Order"), _sym(n.get("Element"))) for b, n in fe_bonds() if n.get("ligand") == "SAM"}
        if not {("dative", "N"), ("1", "O")} <= sam or "RS-03" not in tags or "SAM" not in texts: err.append("RS-03")
        if not any(b.get("CrossingBonds") and any(t.get("Name") == "designed_crossing" and t.get("Value") == "1"
                                                  for t in b.iter("objecttag")) for b in B): err.append("designed_crossing")
    elif kind == "p450_cpd_i":
        if "BIOSYN-001" not in tags: err.append("BIOSYN-001")
        if not any(f.get("ox_state") == "IV" for f in fes): err.append("ox_state")
        L = list(fe_bonds())
        if sum(n.get("ligand") == "pyrrole" for _, n in L) != 4: err.append("pyrrole N")
        if not any(n.get("ligand") == "Cys" and _sym(n.get("Element")) == "S" for _, n in L): err.append("axial Cys")
        if not any(_sym(n.get("Element")) == "O" and b.get("Order") == "2" for b, n in L): err.append("Fe=O")
    elif kind == "facial_triad":
        L = list(fe_bonds())
        if sum(n.get("ligand") == "His" and _sym(n.get("Element")) == "N" and b.get("Order") == "dative" for b, n in L) != 2: err.append("2 His")
        if sum(n.get("ligand") == "carboxylate" and _sym(n.get("Element")) == "O" for _, n in L) != 1: err.append("carboxylate")
        if not any(f.get("ox_state") in ("II", "IV") for f in fes): err.append("ox_state")
        if "2-OG" not in texts or "O2" not in texts: err.append("site labels")
    else: err.append(f"unknown kind {kind}")
    return not err, err

BUILDERS = {"rsam_4fe4s": build_rsam_4fe4s_cdxml, "p450_cpd_i": build_p450_compound_i_cdxml,
            "facial_triad": build_facial_triad_cdxml}

def _selftest():
    res = []
    def ck(name, cond): res.append((name, bool(cond))); print(("PASS " if cond else "FAIL ") + name)
    docs = {k: f() for k, f in BUILDERS.items()}
    for k, x in docs.items():
        try: ET.fromstring(x); ok = True
        except Exception: ok = False
        ck(f"{k} XML parse", ok); ck(f"{k} margins>=28.8", margins_ok(x))
        ck(f"{k} valid", check_metallocenter_cdxml(x, k)[0])
    r = docs["rsam_4fe4s"]; p = docs["p450_cpd_i"]; f = docs["facial_triad"]
    ck("rsam missing crossing tag FAIL", not check_metallocenter_cdxml(r.replace('Name="designed_crossing"', 'Name="x"'), "rsam_4fe4s")[0])
    ck("rsam missing Cys ligand FAIL", not check_metallocenter_cdxml(r.replace('ligand="Cys"', 'ligand="X"', 1), "rsam_4fe4s")[0])
    ck("rsam missing SAM dative FAIL", not check_metallocenter_cdxml(r.replace('Order="dative"', 'Order="1"'), "rsam_4fe4s")[0])
    ck("p450 missing BIOSYN tag FAIL", not check_metallocenter_cdxml(p.replace('Name="BIOSYN-001"', 'Name="x"'), "p450_cpd_i")[0])
    ck("p450 missing ox_state FAIL", not check_metallocenter_cdxml(p.replace('ox_state="IV"', ''), "p450_cpd_i")[0])
    ck("p450 missing axial Cys FAIL", not check_metallocenter_cdxml(p.replace('ligand="Cys"', 'ligand="X"'), "p450_cpd_i")[0])
    ck("triad missing His FAIL", not check_metallocenter_cdxml(f.replace('ligand="His"', 'ligand="X"', 1), "facial_triad")[0])
    ck("triad missing carboxylate FAIL", not check_metallocenter_cdxml(f.replace('ligand="carboxylate"', 'ligand="X"'), "facial_triad")[0])
    ck("triad missing ox_state FAIL", not check_metallocenter_cdxml(f.replace('ox_state="II"', ''), "facial_triad")[0])
    ck("bad XML FAIL", not check_metallocenter_cdxml("<CDXML><page>", "facial_triad")[0])
    ck("custom center valid", check_metallocenter_cdxml(build_rsam_4fe4s_cdxml(120, 120), "rsam_4fe4s")[0])
    n = sum(ok for _, ok in res)
    print(f"METALLOCLUSTER_TEMPLATES SELFTEST: {n}/{len(res)} PASS")
    return 0 if n == len(res) else 1

def main(argv):
    if "--selftest" in argv: return _selftest()
    if "--emit" in argv:
        i = argv.index("--emit"); out = argv[i + 1] if i + 1 < len(argv) else "."
        os.makedirs(out, exist_ok=True)
        for k, fn in BUILDERS.items():
            x = fn(); pth = os.path.join(out, f"{k}.cdxml")
            with open(pth, "w", encoding="utf-8") as fh: fh.write(x)
            ok, e = check_metallocenter_cdxml(pth, k); print(pth, "OK" if ok else f"FAIL {e}")
        return 0
    print("usage: metallocluster_templates.py --emit <dir> | --selftest"); return 2

if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
