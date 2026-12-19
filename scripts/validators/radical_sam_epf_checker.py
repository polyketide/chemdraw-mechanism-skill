#!/usr/bin/env python3
# MIT License - clean-room radical SAM / EPF step checker
import json, sys, argparse

NAME = "radical_sam_epf_checker"
RULES = ["EVAL-SRC-01","RAD-ARROW-01","RAD-SIG-01","RAD-SPIN-01","STEP-REPLAY-01","RES-ARROW-01",
         "MAP-01","ENZ-ARROW-01","RS-02","RS-03","RS-04","RS-05","RS-06","RS-07","RS-08","RS-09",
         "RS-10","RS-11","RS-14"]
HALF = {"half","HalfLeft","HalfRight"}
DN = {"homolysis":2,"recombination":-2}

def _iss(out, r, m, s="ERROR"): out.append({"rule": r, "severity": s, "message": m})
def _arrows(st): return st.get("arrows") or []
def _ishalf(a): return a.get("arrowhead") in HALF or a.get("ArrowheadHead") in HALF
def _rad(side): return sum(int(m.get("radicals", 0)) for m in side or [])
def _chg(side): return sum(int(m.get("charge", 0)) for m in side or [])

def r_src(st, o):
    s = st.get("source")
    if not s: return
    kw = {k.lower() for k in s.get("claimed_keywords", [])}
    txt = (s.get("title", "") + " " + s.get("abstract", "")).lower()
    if kw and not any(k in txt for k in kw):
        _iss(o, "EVAL-SRC-01", "source_mismatch: claimed topic not in title/abstract")

def r_arrow(st, o):
    k, a = st.get("kind"), _arrows(st)
    if not a or k not in ("radical","polar"): return
    h = [_ishalf(x) for x in a]
    if any(h) and not all(h): _iss(o, "RAD-ARROW-01", "mixed half/full arrows in one step")
    elif k == "radical" and not all(h): _iss(o, "RAD-ARROW-01", "radical step uses full (2e) arrows")
    elif k == "polar" and any(h): _iss(o, "RAD-ARROW-01", "polar step uses half arrows")

def _allowed(c, k):
    if c in ("homolysis","recombination"): return lambda n: n == 2
    if c in ("abstraction","addition","retro-addition"): return lambda n: n == 3
    if c == "pi_resonance": return lambda n: n >= 3 and (n-3) % 2 == 0
    if c == "alpha_resonance": return lambda n: n in (1, 2)
    return None

def r_sig(st, o):
    c = st.get("step_class_7")
    f = _allowed(c, None) if c else None
    if not f: return
    n = sum(1 for a in _arrows(st) if _ishalf(a))
    if not f(n): _iss(o, "RAD-SIG-01", f"{c}: {n} half arrows not in signature set")

def r_spin(st, o):
    c = st.get("step_class_7")
    if not c or "reactants" not in st or "products" not in st: return
    dn = _rad(st["products"]) - _rad(st["reactants"])
    if dn != DN.get(c, 0): _iss(o, "RAD-SPIN-01", f"Δn={dn} invalid for {c}")
    rp = st.get("s4_replay_dn")
    if rp is not None and rp != dn: _iss(o, "RAD-SPIN-01", f"Δn {dn} != replay {rp}")

def _formula(side):
    t = {}
    for m in side or []:
        for e, n in (m.get("formula") or {}).items(): t[e] = t.get(e, 0) + n
    return t

def r_replay(st, o):
    if "reactants" not in st or "products" not in st: return
    R, P = st["reactants"], st["products"]
    if any("formula" in m for m in R + P) and _formula(R) != _formula(P):
        _iss(o, "STEP-REPLAY-01", "mass not conserved")
    if any("charge" in m for m in R + P) and _chg(R) != _chg(P):
        _iss(o, "STEP-REPLAY-01", "charge not conserved")
    g, d = st.get("replay_graph"), st.get("drawn_product_graph")
    if g is not None and d is not None:
        norm = lambda x: sorted(tuple(sorted(map(str, e))) for e in x)
        if norm(g) != norm(d): _iss(o, "STEP-REPLAY-01", "replayed graph not isomorphic to drawn product")

def r_res(st, o):
    s1, s2 = st.get("sigma_left"), st.get("sigma_right")
    if s1 is None or s2 is None: return
    same = sorted(map(sorted, s1)) == sorted(map(sorted, s2))
    if same and (st.get("connector") != "↔" or st.get("counted_as_step") or st.get("is_ts")):
        _iss(o, "RES-ARROW-01", "resonance drawn/counted as reaction step")

def r_map(st, o):
    mp = st.get("atom_maps")
    if mp is None: return
    if any(m in (None, 0) for m in mp) or len(set(mp)) != len(mp):
        _iss(o, "MAP-01", "missing or duplicate atom map numbers")
    S = set(mp)
    for a in _arrows(st):
        for e in ("from", "to"):
            for x in (a.get(e) if isinstance(a.get(e), list) else [a.get(e)]):
                if isinstance(x, int) and x not in S:
                    _iss(o, "MAP-01", f"arrow endpoint {x} not mapped")

def r_enz(st, o):
    for a in st.get("cdxml_arrows") or []:
        if a.get("type") not in ("arrow", "curve"):
            _iss(o, "ENZ-ARROW-01", f"arrow object type {a.get('type')} not native")
        elif not a.get("head_attach") or not a.get("tail_attach"):
            _iss(o, "ENZ-ARROW-01", "arrow head/tail not anchored to atom/bond")

def r_rs02(st, o):
    c = st.get("cluster")
    if not c or c.get("role") != "RS": return
    fe = [e["fe"] for e in c.get("cys_fe_edges", [])]
    if len(fe) != 3 or len(set(fe)) != 3: _iss(o, "RS-02", "need exactly 3 Cys-S→Fe on distinct Fe")
    u = c.get("unique_fe")
    if u is not None and u in fe: _iss(o, "RS-02", "unique Fe has Cys ligand")

def r_rs03(st, o):
    s = st.get("sam_binding")
    if not s: return
    u = s.get("unique_fe")
    if s.get("n_fe") != u or s.get("o_fe") != u: _iss(o, "RS-03", "N and O not both on unique Fe")
    if s.get("ring_size") not in (None, 5): _iss(o, "RS-03", "chelate ring size != 5")
    for b in s.get("s_fe_bonds", []):
        if b.get("Display") not in ("Dashed", "Dotted"): _iss(o, "RS-03", "solid sulfonium S–Fe bond")

def r_rs04(st, o):
    for m in (st.get("reactants") or []) + (st.get("products") or []):
        nm, S = m.get("name"), m.get("S")
        if not S: continue
        exp = {"SAM": (1, 3), "Met": (0, 2), "MTA": (0, 2)}.get(nm)
        if exp and (S.get("Charge"), S.get("nC")) != exp:
            _iss(o, "RS-04", f"{nm} S charge/valence inconsistent")

def r_rs05(st, o):
    if st.get("mode") not in ("radical", "ET") or not st.get("cleaves_SC"): return
    sc = [a for a in _arrows(st) if a.get("acts_on") == "S-C"]
    if any(not _ishalf(a) for a in sc): _iss(o, "RS-05", "S–C arrow not single-electron")
    a = _arrows(st)
    e_in = any(_ishalf(x) and x.get("from") in ("cluster", "e-") and x.get("to") == "S" for x in a)
    hook = any(_ishalf(x) and x.get("from") == "S-C" and x.get("to") == "C" for x in a)
    if not (e_in and hook): _iss(o, "RS-05", "missing e⁻→S arrow or S–C→C hook")

def r_rs06(st, o):
    if not st.get("cleavage_step") or "reactants" not in st: return
    R, P = st["reactants"], st["products"]
    if _chg(R) != _chg(P): _iss(o, "RS-06", "total charge unbalanced")
    cl = lambda s: sum(m.get("charge", 0) for m in s if m.get("is_cluster"))
    if cl(P) - cl(R) != 1: _iss(o, "RS-06", "cluster Δcharge != +1")
    org = lambda s: sum(m.get("radicals", 0) for m in s if not m.get("is_cluster"))
    if org(P) - org(R) != 1: _iss(o, "RS-06", "organic doublet Δ != +1")

def r_rs07(st, o):
    b = st.get("cleaved_bond")
    if not b: return
    if b == "S-CH3" and st.get("mode") == "radical": _iss(o, "RS-07", "S–CH3 cleavage in radical mode")
    elif b == "S-Cgamma" and not (st.get("enzyme_tag") in ("GD-AE", "Dph2") or st.get("alt_cleavage")):
        _iss(o, "RS-07", "S–Cγ cleavage not whitelisted")
    elif b not in ("S-C5'", "S-Cgamma", "S-CH3"): _iss(o, "RS-07", f"unknown cleaved bond {b}")

def r_rs08(st, o):
    b, names = st.get("cleaved_bond"), {m.get("name") for m in st.get("products") or []}
    if b == "S-C5'" and st.get("cleavage_step") and not {"Met", "dAdo•"} <= names:
        _iss(o, "RS-08", "S–C5′ products must be Met + dAdo•")
    if b == "S-Cgamma" and st.get("cleavage_step") and not {"MTA", "ACP•"} <= names:
        _iss(o, "RS-08", "S–Cγ products must be MTA + ACP•")
    for m in st.get("products") or []:
        if m.get("name") == "dAdoH" and "C5" in m and (m["C5"].get("nH") != 3 or m["C5"].get("nO", 0)):
            _iss(o, "RS-08", "dAdoH C5′ must be CH3 without O")
    if st.get("ribose_inchi_before") and st.get("ribose_inchi_before") != st.get("ribose_inchi_after"):
        _iss(o, "RS-08", "ribose InChI changed")

def r_rs09(st, o):
    if st.get("mode") != "HAT": return
    a = [x for x in _arrows(st) if _ishalf(x)]
    want = {("dAdo•", "C5'-H"), ("sub_C-H", "H-C5'"), ("sub_C-H", "sub_C")}
    got = {(x.get("from"), x.get("to")) for x in a}
    if len(a) != 3 or got != want: _iss(o, "RS-09", "HAT needs 3 template fishhooks")
    hm = st.get("h_map")
    if hm and (hm.get("from") != "sub_C" or hm.get("to") != "C5'"):
        _iss(o, "RS-09", "H map must move substrate C → C5′")

def r_rs10(st, o):
    if "reactants" not in st or "products" not in st: return
    org = lambda s: sum(m.get("radicals", 0) for m in s if not m.get("is_cluster"))
    d = org(st["products"]) - org(st["reactants"])
    ok = {0}
    if st.get("has_e_source_sink"): ok |= {1, -1}
    if st.get("step_class_7") == "recombination" or st.get("mode") == "recombination": ok |= {-2}
    if st.get("mode") in ("HAT", "rearrangement", "addition"): ok = {0}
    if d not in ok: _iss(o, "RS-10", f"organic radical Δ={d} not allowed")

def r_rs11(st, o):
    role, mech = st.get("sam_role"), st.get("mechanism")
    if not role or mech is None: return
    if role == "S":
        n = mech.get("n_products", 1)
        if n < 1 or mech.get("n_met") != n or mech.get("n_dadoh") != n or mech.get("has_regen"):
            _iss(o, "RS-11", "role S: Met/dAdoH stoichiometry or regen step wrong")
    elif role == "C":
        if not (mech.get("has_back_hat") and mech.get("has_regen") and mech.get("cluster_final") == 1):
            _iss(o, "RS-11", "role C: catalytic cycle not closed")

def r_rs14(st, o):
    h = st.get("abstraction_site")
    if h:
        if h.get("prochiral_CH2"):
            if h.get("h_bond_display") not in ("Wedge", "Hash"):
                _iss(o, "RS-14", "abstracted H not drawn with wedge/hash")
            if h.get("label") and h.get("cip") and h["label"] != h["cip"]:
                _iss(o, "RS-14", "pro-R/pro-S label disagrees with CIP")
    for b in st.get("radical_center_bonds") or []:
        if b in ("Wedge", "Hash"): _iss(o, "RS-14", "stereo bond on sp² radical center")

CHECKS = [r_src, r_arrow, r_sig, r_spin, r_replay, r_res, r_map, r_enz, r_rs02, r_rs03, r_rs04,
          r_rs05, r_rs06, r_rs07, r_rs08, r_rs09, r_rs10, r_rs11, r_rs14]

def check_step(st):
    o = []
    for f in CHECKS:
        try: f(st, o)
        except Exception as e: _iss(o, "INTERNAL", f"{f.__name__}: {e}", "WARN")
    return {"validator": NAME, "ok": not any(i["severity"] == "ERROR" for i in o),
            "checked_rules": RULES, "issues": o}

H = lambda f, t, **k: dict(arrowhead="half", **{"from": f, "to": t}, **k)
SAM = {"name": "SAM", "charge": 1, "S": {"Charge": 1, "nC": 3}}
CASES = [
 ("EVAL-SRC-01", {"source": {"claimed_keywords": ["EPF"], "title": "EPF study"}},
                 {"source": {"claimed_keywords": ["EPF"], "title": "Protein folding"}}),
 ("RAD-ARROW-01", {"kind": "radical", "arrows": [{"arrowhead": "half"}]},
                  {"kind": "radical", "arrows": [{"arrowhead": "half"}, {"arrowhead": "full"}]}),
 ("RAD-SIG-01", {"step_class_7": "homolysis", "arrows": [{"arrowhead": "half"}] * 2},
                {"step_class_7": "addition", "arrows": [{"arrowhead": "half"}] * 2}),
 ("RAD-SPIN-01", {"step_class_7": "homolysis", "reactants": [{}], "products": [{"radicals": 1}] * 2},
                 {"step_class_7": "addition", "reactants": [{}], "products": [{"radicals": 2}]}),
 ("STEP-REPLAY-01", {"reactants": [{"formula": {"C": 1}}], "products": [{"formula": {"C": 1}}]},
                    {"reactants": [{"formula": {"C": 1}}], "products": [{"formula": {"C": 2}}]}),
 ("RES-ARROW-01", {"sigma_left": [[1, 2]], "sigma_right": [[2, 1]], "connector": "↔"},
                  {"sigma_left": [[1, 2]], "sigma_right": [[1, 2]], "connector": "→"}),
 ("MAP-01", {"atom_maps": [1, 2], "arrows": [{"from": 1, "to": 2}]},
            {"atom_maps": [1, 1], "arrows": [{"from": 1, "to": 9}]}),
 ("ENZ-ARROW-01", {"cdxml_arrows": [{"type": "curve", "head_attach": "a1", "tail_attach": "b2"}]},
                  {"cdxml_arrows": [{"type": "graphic"}]}),
 ("RS-02", {"cluster": {"role": "RS", "unique_fe": 4, "cys_fe_edges": [{"fe": 1}, {"fe": 2}, {"fe": 3}]}},
           {"cluster": {"role": "RS", "unique_fe": 4, "cys_fe_edges": [{"fe": 1}, {"fe": 1}, {"fe": 4}]}}),
 ("RS-03", {"sam_binding": {"unique_fe": 4, "n_fe": 4, "o_fe": 4, "ring_size": 5, "s_fe_bonds": [{"Display": "Dashed"}]}},
           {"sam_binding": {"unique_fe": 4, "n_fe": 4, "o_fe": 3, "ring_size": 5, "s_fe_bonds": [{"Display": "Solid"}]}}),
 ("RS-04", {"reactants": [SAM]}, {"reactants": [{"name": "SAM", "S": {"Charge": 0, "nC": 3}}]}),
 ("RS-05", {"mode": "radical", "cleaves_SC": True, "arrows": [H("cluster", "S"), H("S-C", "C", acts_on="S-C")]},
           {"mode": "radical", "cleaves_SC": True, "arrows": [{"arrowhead": "full", "acts_on": "S-C", "from": "S-C", "to": "C"}]}),
 ("RS-06", {"cleavage_step": True, "reactants": [{"is_cluster": 1, "charge": 1}, {"charge": 1}],
            "products": [{"is_cluster": 1, "charge": 2}, {"charge": 0}, {"radicals": 1}]},
           {"cleavage_step": True, "reactants": [{"is_cluster": 1, "charge": 1}, {"charge": 1}],
            "products": [{"is_cluster": 1, "charge": 1}, {"charge": 0}]}),
 ("RS-07", {"cleaved_bond": "S-Cgamma", "enzyme_tag": "Dph2"}, {"cleaved_bond": "S-CH3", "mode": "radical"}),
 ("RS-08", {"products": [{"name": "dAdoH", "C5": {"nH": 3}}]}, {"products": [{"name": "dAdoH", "C5": {"nH": 2, "nO": 1}}]}),
 ("RS-09", {"mode": "HAT", "arrows": [H("dAdo•", "C5'-H"), H("sub_C-H", "H-C5'"), H("sub_C-H", "sub_C")],
            "h_map": {"from": "sub_C", "to": "C5'"}},
           {"mode": "HAT", "arrows": [H("dAdo•", "C5'-H")]}),
 ("RS-10", {"mode": "HAT", "reactants": [{"radicals": 1}], "products": [{"radicals": 1}]},
           {"mode": "HAT", "reactants": [{"radicals": 1}], "products": [{"radicals": 0}]}),
 ("RS-11", {"sam_role": "C", "mechanism": {"has_back_hat": 1, "has_regen": 1, "cluster_final": 1}},
           {"sam_role": "S", "mechanism": {"n_products": 1, "n_met": 1, "n_dadoh": 1, "has_regen": 1}}),
 ("RS-14", {"abstraction_site": {"prochiral_CH2": 1, "h_bond_display": "Wedge", "label": "pro-S", "cip": "pro-S"}},
           {"abstraction_site": {"prochiral_CH2": 1, "h_bond_display": "Single"}, "radical_center_bonds": ["Wedge"]}),
]

def selftest():
    p = t = 0
    for rid, good, bad in CASES:
        for d, exp in ((good, False), (bad, True)):
            t += 1
            hit = any(i["rule"] == rid and i["severity"] == "ERROR" for i in check_step(d)["issues"])
            if hit == exp: p += 1
            else: print(f"FAIL {rid} expect_issue={exp}")
    print(f"{p}/{t} PASS")
    return 0 if p == t else 1

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input"); ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest: sys.exit(selftest())
    if not a.input: ap.error("--input or --selftest required")
    with open(a.input, encoding="utf-8") as f: d = json.load(f)
    res = [check_step(s) for s in d] if isinstance(d, list) else check_step(d)
    print(json.dumps(res, ensure_ascii=False, indent=2))
    sys.exit(0 if all(r["ok"] for r in (res if isinstance(res, list) else [res])) else 1)

if __name__ == "__main__":
    main()
