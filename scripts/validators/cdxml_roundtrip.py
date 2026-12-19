#!/usr/bin/env python3
"""cdxml_roundtrip.py (P0-4): CDXML -> rich step dict + round-trip fidelity audit. MIT, clean-room."""
import sys, os, re, math, json, argparse
import xml.etree.ElementTree as ET
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    import cdxml_common as cc  # noqa: F401  (shared helpers; optional at runtime)
except ImportError:
    cc = None

SYM = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
       "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe").split()
RES_RE = re.compile(r"^(?:Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val)\d+$")
LP_PAIR, ANCHOR, ALL_HEAD = 15.0, 12.0, 9.8
MAP_NAMES = ("atom_map", "map", "AtomMap")

def _pt(s):
    if not s: return None
    v = [float(x) for x in s.split()]
    return (v[0], v[1]) if len(v) >= 2 else None
def _bbc(s):
    v = [float(x) for x in s.split()] if s else []
    return ((v[0] + v[2]) / 2, (v[1] + v[3]) / 2) if len(v) == 4 else None
def _d(a, b): return math.hypot(a[0] - b[0], a[1] - b[1])
def _segd(p, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]; L = dx * dx + dy * dy
    t = 0 if L == 0 else max(0, min(1, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / L))
    return _d(p, (a[0] + t * dx, a[1] + t * dy))
def _cross(a, b, c, d):
    o = lambda p, q, r: (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    return o(a, b, c) * o(a, b, d) < 0 and o(c, d, a) * o(c, d, b) < 0
def _tags(el):
    return {t.get("Name"): t.get("Value", (t.findtext("t/s") or "").strip()) for t in el.findall("objecttag")}
def _text(el): return "".join(s.text or "" for s in el.iter("s")).strip()

def cdxml_to_step(src):
    if isinstance(src, str) and src.lstrip().startswith("<"): root = ET.fromstring(src)
    else: root = ET.parse(src).getroot()
    par = {c: p for p in root.iter() for c in p}
    atoms, bonds, arrows, ovals, lps, labels, pocket = [], [], [], [], [], [], []
    for n in root.iter("n"):
        fr = par.get(n); tg = _tags(n); z = int(n.get("Element", "6"))
        rad = n.get("Radical")
        atoms.append(dict(id=n.get("id"), frag_id=fr.get("id") if fr is not None and fr.tag == "fragment" else None,
            p=_pt(n.get("p")), element=SYM[z] if z < len(SYM) else str(z), atomic_num=z,
            label=_text(n) or None, charge=int(n.get("Charge", "0")),
            nh=int(n.get("NumHydrogens")) if n.get("NumHydrogens") is not None else None,
            radicals=(1 if rad in ("Doublet", "1") else 2 if rad in ("Singlet", "Triplet") else 0) if rad else 0,
            lone_pairs=0, atom_map=next((tg[k] for k in MAP_NAMES if k in tg), None),
            is_ext_cp=n.get("NodeType") == "ExternalConnectionPoint", residue_id=tg.get("residue_id")))
    amap = {a["id"]: a for a in atoms}
    for b in root.iter("b"):
        o, disp = b.get("Order", "1"), b.get("Display", "Solid")
        pa, pb = (amap.get(b.get(k), {}).get("p") for k in ("B", "E"))
        bonds.append(dict(id=b.get("id"), b=b.get("B"), e=b.get("E"), order=o, display=disp,
            is_dative=o == "dative" or "Dative" in disp, is_hydrogen=o == "hydrogen",
            is_wavy=disp == "Wavy", is_wedge=disp.startswith("Wedge") and "Hash" not in disp,
            is_hash="Hash" in disp, length_pt=_d(pa, pb) if pa and pb else None, crossing_bonds=[], _pp=(pa, pb)))
    for i, x in enumerate(bonds):
        for y in bonds[i + 1:]:
            if None in x["_pp"] + y["_pp"] or {x["b"], x["e"]} & {y["b"], y["e"]}: continue
            if _cross(*x["_pp"], *y["_pp"]): x["crossing_bonds"].append(y["id"]); y["crossing_bonds"].append(x["id"])
    nonc = [dict(kind="hbond_bond", id=b["id"]) for b in bonds if b["is_hydrogen"] or b["display"] == "Dash"]
    for g in root.iter("graphic"):
        gt, c = g.get("GraphicType"), _bbc(g.get("BoundingBox"))
        if gt == "Oval" and g.get("OvalType", "").find("Filled") >= 0: ovals.append(dict(id=g.get("id"), center=c))
        elif gt == "Symbol" and g.get("SymbolType") == "LonePair" and c:
            near = min(atoms, key=lambda a: _d(a["p"], c), default=None) if atoms else None
            if near and near["p"] and _d(near["p"], c) <= LP_PAIR:
                near["lone_pairs"] += 1; lps.append(dict(id=g.get("id"), p=c, atom=near["id"]))
            else: lps.append(dict(id=g.get("id"), p=c, atom=None))
        elif gt == "Line" and g.get("LineType", "") in ("Dashed", "Dotted"):
            nonc.append(dict(kind="dashed_line", id=g.get("id")))
    def anchor(p):
        if not p: return None
        c = [(_d(a["p"], p), "atom", a["id"]) for a in atoms if a["p"]]
        c += [(_segd(p, *b["_pp"]), "bond", b["id"]) for b in bonds if None not in b["_pp"]]
        c += [(_d(l["p"], p), "lp", l["id"]) for l in lps]
        c = [x for x in c if x[0] <= ANCHOR]
        return dict(kind=min(c)[1], id=min(c)[2], dist=round(min(c)[0], 2)) if c else None
    for el in [e for e in root.iter() if e.tag in ("arrow", "curve")]:
        tg, h, t = _tags(el), el.get("ArrowheadHead"), el.get("ArrowheadTail")
        if el.tag == "curve":
            cp = [float(v) for v in (el.get("CurvePoints") or "").split()]
            pts = list(zip(cp[0::2], cp[1::2])); tail, head = (pts[0], pts[-1]) if pts else (None, None)
            alen = sum(_d(pts[i], pts[i + 1]) for i in range(len(pts) - 1)); curved = True
        else:
            tail, head = _pt(el.get("Tail3D")), _pt(el.get("Head3D"))
            ang = float(el.get("AngularSize", "0") or 0); curved = abs(ang) > 0
            cen, maj = _pt(el.get("Center3D")), _pt(el.get("MajorAxisEnd3D"))
            alen = (_d(cen, maj) * abs(ang) * math.pi / 180 if cen and maj else 0) if curved else (_d(tail, head) if tail and head else 0)
        if tg.get("role") == "pocket_arc" or (el.tag == "curve" and not h and not t):
            pocket.append(dict(id=el.get("id"), kind="deloc_arc_not_arrow")); continue
        if h and t and not curved:
            kind, e = ("equilibrium" if el.get("ArrowShaftSpacing") else "resonance"), 0
        elif h in ("HalfLeft", "HalfRight"): kind, e = "fishhook", 1
        else: kind, e = ("curved" if curved else "straight"), (2 if curved else 0)
        arrows.append(dict(id=el.get("id"), kind=kind, electrons=e, tail_pt=tail, head_pt=head,
            tail_anchor=anchor(tail) if kind in ("curved", "fishhook") else None,
            head_anchor=anchor(head) if kind in ("curved", "fishhook") else None,
            arc_len=round(alen, 2), all_head=alen < ALL_HEAD))
    for t in root.iter("t"):
        if par.get(t) is not None and par[t].tag == "n": continue
        s = _text(t); labels.append(dict(id=t.get("id"), text=s, p=_pt(t.get("p")), is_residue_tag=bool(RES_RE.match(s))))
    for b in bonds: b.pop("_pp")
    nonc += [dict(kind="pocket_arc", id=p["id"]) for p in pocket]
    return dict(atoms=atoms, bonds=bonds, arrows=arrows, oval_lp_fakes=ovals,
                lp_unpaired=[l for l in lps if l["atom"] is None], lone_pairs=lps,
                labels=labels, non_covalent=nonc, pocket_arcs=pocket)

def audit_roundtrip_fidelity(step, orig_spec=None):
    iss = []
    mech = [a for a in step["arrows"] if a["kind"] in ("curved", "fishhook")]
    for a in mech:
        if not a["tail_anchor"] or not a["head_anchor"]: iss.append(dict(code="ENZ-ARROW-01", id=a["id"], msg="unanchored arrow"))
        if a["all_head"]: iss.append(dict(code="ARROW-ALL-HEAD", id=a["id"], msg="arc_len < %.1f pt" % ALL_HEAD))
    iss += [dict(code="OVAL-LP-FAKE", id=o["id"], msg="filled oval used as LP") for o in step["oval_lp_fakes"]]
    iss += [dict(code="LP-UNPAIRED", id=l["id"], msg="lone pair >15 pt from atom") for l in step["lp_unpaired"]]
    ne = sum(a["electrons"] for a in mech)
    if orig_spec:
        oa = orig_spec.get("arrows") or []
        on = orig_spec.get("n_arrows", len(oa)); oe = orig_spec.get("electrons", sum(x.get("electrons", 2) for x in oa))
        if on != len(mech): iss.append(dict(code="ARROW-COUNT-DIFF", id=None, msg="%d vs %d" % (len(mech), on)))
        if oe != ne: iss.append(dict(code="ELECTRON-DIFF", id=None, msg="%d vs %d" % (ne, oe)))
    return dict(ok=not iss, issues=iss, n_arrows=len(mech), electrons=ne)

_X = """<CDXML><page id="1"><fragment id="10">
<n id="1" p="100 100" Element="8" Charge="-1" NumHydrogens="0"><objecttag Name="atom_map" Value="3"/></n>
<n id="2" p="130 100"/><n id="3" p="160 100" NodeType="ExternalConnectionPoint"/>
<n id="4" p="115 80"/><n id="5" p="115 120"/>
<b id="20" B="1" E="2" Order="1"/><b id="21" B="2" E="3" Order="2" Display="WedgeBegin"/>
<b id="22" B="4" E="5" Order="hydrogen"/></fragment>
<graphic id="30" GraphicType="Symbol" SymbolType="LonePair" BoundingBox="98 90 102 94"/>
<graphic id="31" GraphicType="Symbol" SymbolType="LonePair" BoundingBox="300 300 304 304"/>
<graphic id="32" GraphicType="Oval" OvalType="Filled" BoundingBox="50 50 54 54"/>
<arrow id="40" ArrowheadHead="Full" Tail3D="100 96 0" Head3D="130 102 0" Center3D="115 110 0" MajorAxisEnd3D="130 110 0" AngularSize="120"/>
<arrow id="41" ArrowheadHead="HalfLeft" Tail3D="131 100 0" Head3D="159 100 0" Center3D="145 110 0" MajorAxisEnd3D="160 110 0" AngularSize="90"/>
<arrow id="42" ArrowheadHead="Full" Tail3D="400 400 0" Head3D="402 400 0" Center3D="401 401 0" MajorAxisEnd3D="403 401 0" AngularSize="60"/>
<arrow id="43" ArrowheadHead="Full" ArrowheadTail="Full" ArrowShaftSpacing="4" Tail3D="0 0 0" Head3D="50 0 0"/>
<curve id="44" CurvePoints="100 100 110 90 120 100"/>
<arrow id="45" ArrowheadHead="Full" Tail3D="0 0 0" Head3D="9 9 0" Center3D="5 5 0" MajorAxisEnd3D="9 5 0" AngularSize="90"><objecttag Name="role" Value="pocket_arc"/></arrow>
<t id="50" p="200 200"><s>His57</s></t><t id="51" p="0 0"><s>pH 7</s></t></page></CDXML>"""

def _selftest():
    s = cdxml_to_step(_X); A = {a["id"]: a for a in s["arrows"]}; at = {a["id"]: a for a in s["atoms"]}
    au = audit_roundtrip_fidelity(s, {"n_arrows": 3, "electrons": 5}); codes = {i["code"] for i in au["issues"]}
    au2 = audit_roundtrip_fidelity(s, {"n_arrows": 2, "electrons": 3})
    checks = [
        ("2e curved arrow", A["40"]["kind"] == "curved" and A["40"]["electrons"] == 2),
        ("anchors atom", A["40"]["tail_anchor"]["id"] == "1"),
        ("1e fishhook", A["41"]["kind"] == "fishhook" and A["41"]["electrons"] == 1),
        ("equilibrium 0e", A["43"]["kind"] == "equilibrium" and A["43"]["electrons"] == 0),
        ("LP paired", at["1"]["lone_pairs"] == 1),
        ("LP unpaired", [l["id"] for l in s["lp_unpaired"]] == ["31"]),
        ("oval fake", s["oval_lp_fakes"][0]["id"] == "32"),
        ("pocket arcs ignored", {p["id"] for p in s["pocket_arcs"]} == {"44", "45"} and "44" not in A and "45" not in A),
        ("all_head", A["42"]["all_head"] and not A["40"]["all_head"]),
        ("residue tag", [l["is_residue_tag"] for l in s["labels"]] == [True, False]),
        ("ext cp", at["3"]["is_ext_cp"] and not at["1"]["is_ext_cp"]),
        ("atom_map/element/charge", at["1"]["atom_map"] == "3" and at["1"]["element"] == "O" and at["1"]["charge"] == -1),
        ("bonds wedge/hbond/crossing", s["bonds"][1]["is_wedge"] and s["bonds"][2]["is_hydrogen"] and "22" in s["bonds"][0]["crossing_bonds"]),
        ("audit codes", {"ENZ-ARROW-01", "OVAL-LP-FAKE", "LP-UNPAIRED", "ARROW-ALL-HEAD"} <= codes),
        ("audit diff", "ELECTRON-DIFF" not in codes and "ARROW-COUNT-DIFF" not in codes and "ELECTRON-DIFF" in {i["code"] for i in au2["issues"]} and au2["electrons"] == 5),
    ]
    for n, ok in checks: print(("PASS" if ok else "FAIL"), n)
    np_ = sum(ok for _, ok in checks)
    print("CDXML_ROUNDTRIP SELFTEST: %d/%d PASS" % (np_, len(checks)))
    return 0 if np_ == len(checks) else 1

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--cdxml"); ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest: sys.exit(_selftest())
    if a.cdxml:
        st = cdxml_to_step(a.cdxml); st["audit"] = audit_roundtrip_fidelity(st)
        print(json.dumps(st, indent=1)); sys.exit(0)
    ap.print_help()
