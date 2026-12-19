#!/usr/bin/env python3
"""biosyn_diagram_a.py - BIOSYN diagram-quality / mechanism-annotation validator. MIT License (clean-room)."""
import sys

def _l(s, k): v = s.get(k); return v if isinstance(v, list) else []
def _low(x): return str(x or "").strip().lower()
def _has(s, k): return bool(s.get(k))

def r002(s):
    p = s.get("p450") or {}
    if not p.get("hydroxylation"): return None
    if not (p.get("hat") and p.get("fishhooks") and p.get("rebound")):
        return "P450 hydroxylation lacks HAT(1e fishhooks)+rebound"

def r006(s):
    f = s.get("flavin") or {}
    if not f: return None
    if f.get("cofactor") not in ("FAD", "FMN"): return "flavin cofactor must be FAD or FMN"
    if _low(f.get("ox_in")) == _low(f.get("ox_out")) and f.get("ox_in") is not None and not f.get("regenerated"):
        return None
    if not f.get("balanced"): return "flavin redox state not balanced"
    if not f.get("n5_site"): return "flavin N5 hydride site not shown"

def r008(s):
    p = s.get("pks") or {}
    if not p: return None
    if _low(p.get("type")) not in ("type i cis-at", "type i trans-at", "iterative", "type ii", "type iii"):
        return "PKS type missing/invalid"
    if not p.get("starter") or not p.get("extenders"): return "PKS starter/extender units missing"

def r010(s):
    ext = [e for e in _l(s, "claisen_steps") if _low(e.get("extender")) in ("malonyl", "methylmalonyl")]
    if any(not e.get("co2_shown") for e in ext): return "decarboxylated CO2 not tracked"

def r012(s):
    for a in _l(s, "nrps_loading"):
        if not (a.get("atp") and a.get("ppi") and a.get("aminoacyl_amp")): return "missing ATP->PPi+aminoacyl-AMP"
        if _l(s, "nrps_loading") and a.get("order", ["A", "T"]) != ["A", "T"]: return "adenylation must precede thiolation"

def r013(s):
    for d in _l(s, "nrps_domains"):
        if _low(d.get("domain")) == "e":
            fr, to = _low(d.get("from_config")), _low(d.get("to_config"))
            if not (fr in ("l", "d") and to in ("l", "d") and fr != to and d.get("wedge_switch")):
                return "E domain without explicit D/L wedge switch"

def r014(s):
    te = s.get("te_release")
    if te is None: return None
    if _low((te or {}).get("nucleophile")) not in ("h2o", "internal_oh", "internal_nh", "nadph"):
        return "TE release nucleophile not explicit"

def r015(s):
    for c in _l(s, "ripp_crosslinks"):
        if not (c.get("antiparallel") and c.get("ca_stereo") and c.get("residue_numbers")):
            return "RiPP crosslink lacks antiparallel/stereo/numbering"
        if c.get("label_crossings", 0) and not c.get("halos"): return "crossing labels without halos"

def r016(s):
    for d in _l(s, "ripp_dehydrations"):
        if _low(d.get("activation")) not in ("phosphorylation", "glutamylation"): return "Ser/Thr activation not denoted"
        if _low(d.get("residue")) == "thr" and d.get("dhb_geometry") not in ("E", "Z"): return "Dhb E/Z undefined"

def r018(s):
    for g in _l(s, "glycosylations"):
        a, b, m = _low(g.get("donor_anomer")), _low(g.get("product_anomer")), _low(g.get("mechanism"))
        if a not in ("alpha", "beta") or b not in ("alpha", "beta") or m not in ("inverting", "retaining"):
            return "glycosylation anomer/mechanism undeclared"
        if (m == "inverting") != (a != b): return "declared %s inconsistent with %s->%s" % (m, a, b)

def r020(s):
    t = s.get("terpene_cascade") or {}
    if not t: return None
    n = [x.get("n") for x in _l(t, "arrows")]
    if not t.get("stepwise") and n != list(range(1, len(n) + 1)): return "carbocation arrows not stepwise/numbered"
    if _low(t.get("terminator")) not in ("h2o", "deprotonation"): return "no explicit cascade terminator"

def r021(s):
    bb = _l(s, "terpene_building_blocks")
    if not bb: return None
    o = {_low(b.get("origin")) for b in bb}
    if not o <= {"mva", "mep"} or "" in o: return "building block origin unlabeled"
    if len(o) > 1 and not s.get("mixed_origin_declared"): return "inconsistent MVA/MEP labels"

RULES = [("BIOSYN-002", "P450_rebound", "P1", r002), ("BIOSYN-006", "Flavin_redox_balance", "P1", r006),
         ("BIOSYN-008", "PKS_type_distinction", "P1", r008), ("BIOSYN-010", "PKS_malonyl_decarbox", "P1", r010),
         ("BIOSYN-012", "NRPS_adenylation_ATP", "P1", r012), ("BIOSYN-013", "NRPS_epimerization_E", "P1", r013),
         ("BIOSYN-014", "NRPS_TE_release", "P1", r014), ("BIOSYN-015", "RiPP_crosslink_stereo", "P1", r015),
         ("BIOSYN-016", "RiPP_dehydration_Dha", "P1", r016), ("BIOSYN-018", "Glyco_ret_inv", "P1", r018),
         ("BIOSYN-020", "Terpene_carbocation_step", "P1", r020), ("BIOSYN-021", "Terpene_MVA_MEP", "P2", r021)]

def check_spec(spec):
    spec = spec if isinstance(spec, dict) else {}
    issues, rc = [], {}
    for rid, name, pr, fn in RULES:
        m = fn(spec)
        rc[rid] = 1 if m else 0
        if m: issues.append({"rule": rid, "name": name, "severity": "error" if pr == "P1" else "warn", "msg": m})
    e = sum(i["severity"] == "error" for i in issues); w = len(issues) - e
    return {"ok": e == 0, "error_count": e, "warn_count": w, "issues": issues, "rule_counts": rc}

FIX = {
 "BIOSYN-002": ({"p450": {"hydroxylation": 1, "hat": 1, "fishhooks": 1, "rebound": 1}}, {"p450": {"hydroxylation": 1, "hat": 1}}),
 "BIOSYN-006": ({"flavin": {"cofactor": "FAD", "balanced": 1, "n5_site": 1}}, {"flavin": {"cofactor": "FAD", "balanced": 1}}),
 "BIOSYN-008": ({"pks": {"type": "Type III", "starter": "acetyl", "extenders": ["malonyl"]}}, {"pks": {"type": "Type IV"}}),
 "BIOSYN-010": ({"claisen_steps": [{"extender": "malonyl", "co2_shown": 1}]}, {"claisen_steps": [{"extender": "methylmalonyl"}]}),
 "BIOSYN-012": ({"nrps_loading": [{"atp": 1, "ppi": 1, "aminoacyl_amp": 1}]}, {"nrps_loading": [{"atp": 1}]}),
 "BIOSYN-013": ({"nrps_domains": [{"domain": "E", "from_config": "L", "to_config": "D", "wedge_switch": 1}]}, {"nrps_domains": [{"domain": "E"}]}),
 "BIOSYN-014": ({"te_release": {"nucleophile": "internal_OH"}}, {"te_release": {}}),
 "BIOSYN-015": ({"ripp_crosslinks": [{"antiparallel": 1, "ca_stereo": 1, "residue_numbers": 1}]}, {"ripp_crosslinks": [{"antiparallel": 1, "ca_stereo": 1, "residue_numbers": 1, "label_crossings": 2}]}),
 "BIOSYN-016": ({"ripp_dehydrations": [{"residue": "Thr", "activation": "phosphorylation", "dhb_geometry": "Z"}]}, {"ripp_dehydrations": [{"residue": "Thr", "activation": "glutamylation"}]}),
 "BIOSYN-018": ({"glycosylations": [{"donor_anomer": "alpha", "product_anomer": "beta", "mechanism": "inverting"}]}, {"glycosylations": [{"donor_anomer": "alpha", "product_anomer": "alpha", "mechanism": "inverting"}]}),
 "BIOSYN-020": ({"terpene_cascade": {"arrows": [{"n": 1}, {"n": 2}], "terminator": "H2O"}}, {"terpene_cascade": {"arrows": [{"n": 2}, {"n": 1}], "terminator": "H2O"}}),
 "BIOSYN-021": ({"terpene_building_blocks": [{"origin": "MEP"}, {"origin": "MEP"}]}, {"terpene_building_blocks": [{"origin": "MVA"}, {"origin": "MEP"}]}),
}

def selftest():
    res = []
    r = check_spec({}); res.append(("empty", r["ok"] and not r["issues"]))
    for rid, (good, bad) in FIX.items():
        res.append((rid + " pass", check_spec(good)["rule_counts"][rid] == 0))
        res.append((rid + " fail", check_spec(bad)["rule_counts"][rid] == 1))
    n = sum(ok for _, ok in res)
    for name, ok in res:
        if not ok: print("FAIL", name)
    print("BIOSYN_DIAGRAM_A SELFTEST: %d/%d PASS" % (n, len(res)))
    return 0 if n == len(res) else 1

if __name__ == "__main__":
    if "--selftest" in sys.argv: sys.exit(selftest())
    import json
    print(json.dumps(check_spec(json.load(sys.stdin) if not sys.stdin.isatty() else {}), indent=2))
