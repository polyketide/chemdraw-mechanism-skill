#!/usr/bin/env python3
"""biosyn_diagram_b.py - BIOSYN extension-B diagram/mechanism annotation validator. MIT License. Clean-room."""
import sys, json

RULES = {
    "BIOSYN-022": ("RSAM_4Fe4S_cluster", "P1", "RadicalSAM"),
    "BIOSYN-023": ("RSAM_5dA_fishhook", "P1", "RadicalSAM"),
    "BIOSYN-024": ("RSAM_B12_cobalamin", "P1", "RadicalSAM"),
    "BIOSYN-025": ("Pericyclase_concerted", "P1", "Pericyclase"),
    "BIOSYN-026": ("Methyltrans_SAM_SAH", "P1", "Methyltransferase"),
    "BIOSYN-029": ("Lipoate_disulfide", "P1", "Cofactor"),
    "BIOSYN-030": ("CoA_acyl_carrier", "P1", "Cofactor"),
    "BIOSYN-031": ("PLP_aldimine_sink", "P1", "PLP"),
    "BIOSYN-032": ("TPP_ylide_C2", "P1", "TPP"),
    "BIOSYN-033": ("NADPH_hydride_side_arrow", "P1", "Cofactor_Layout"),
    "BIOSYN-035": ("ATP_Pi_PPi_pH7", "P1", "Phosphate"),
    "BIOSYN-036": ("New_bond_color_highlight", "P2", "Visual"),
}

def _d(s, k):
    v = s.get(k)
    return v if isinstance(v, dict) else None

def _arrows(blk):
    a = blk.get("arrows")
    return [x for x in a if isinstance(x, dict)] if isinstance(a, list) else []

def _kinds(blk, step):
    return [a.get("type") for a in _arrows(blk) if a.get("step") == step]

def _fishhook_ok(kinds):
    return bool(kinds) and all(k == "fishhook" for k in kinds) and len(kinds) % 2 == 0

def r022(s):
    c = _d(s, "rsam_cluster")
    if c is None: return []
    m = []
    if c.get("charge") not in ("2+/+", "2+", "+", "[4Fe-4S]2+/+"): m.append("redox charge annotation")
    if "cys_ligands" in c and c["cys_ligands"] != 3: m.append("3 Cys ligands")
    if "sam_chelation" in c and set(c["sam_chelation"] or []) != {"N", "O"}: m.append("N/O bidentate SAM chelation")
    if "unique_fe" in c and not c["unique_fe"]: m.append("unique Fe chelation")
    return m

def r023(s):
    c = _d(s, "rsam_cleavage")
    if c is None: return []
    m = []
    for st in ("sam_cleavage", "hat"):
        k = _kinds(c, st)
        if k and not _fishhook_ok(k): m.append("paired fishhooks for " + st)
    p = c.get("products")
    if isinstance(p, list) and not {"Met", "5'-dA•"} <= set(p): m.append("Met + 5'-dA• products")
    return m

def r024(s):
    c = _d(s, "cobalamin")
    if c is None: return []
    mode, k = c.get("mode"), [a.get("type") for a in _arrows(c)]
    m = []
    if mode not in ("radical", "nucleophilic"): m.append("mechanism mode label")
    elif mode == "radical" and k and not _fishhook_ok(k): m.append("radical Co-C homolysis needs paired fishhooks")
    elif mode == "nucleophilic" and k and any(x != "full" for x in k): m.append("nucleophilic SN2 needs 2e arrows")
    return m

def r025(s):
    c = _d(s, "pericyclic")
    if c is None: return []
    m = []
    if c.get("catalysis") not in ("enzyme", "thermal", "photochemical"): m.append("enzyme/spontaneous label")
    if "closed_loop" in c and not c["closed_loop"]: m.append("closed-loop arrows")
    if c.get("ambimodal") and not c.get("bifurcation_note"): m.append("ambimodal/bifurcating TS note")
    return m

def r026(s):
    c = _d(s, "methyltransfer")
    if c is None: return []
    m = []
    if not c.get("sulfonium_label"): m.append("S+ sulfonium label")
    if c.get("class") in ("C", "N", "O", "S"):
        if not c.get("attacking_atom"): m.append("attacking atom")
        if not c.get("sah_label"): m.append("SAH byproduct")
    elif c.get("class") not in ("radical", "scaffold"): m.append("MT class C/N/O/S vs radical/scaffold")
    return m

def r029(s):
    c = _d(s, "lipoate")
    if c is None: return []
    m = []
    if not c.get("disulfide_drawn"): m.append("cyclic S-S disulfide")
    if not c.get("acyl_thioester"): m.append("acyl-S-dihydrolipoamide thioester")
    return m

def r030(s):
    l = s.get("acyl_coa")
    if not isinstance(l, list): return []
    return ["explicit C(=O)-S-CoA bond for %s" % x.get("name", i)
            for i, x in enumerate(l) if isinstance(x, dict) and not x.get("explicit_thioester")]

def r031(s):
    c = _d(s, "plp")
    if c is None: return []
    return [n for k, n in (("external_aldimine", "external aldimine C=N"), ("lys_switch", "Lys switch"),
                           ("n1_protonated", "N1+ electron sink")) if k in c and not c[k]]

def r032(s):
    c = _d(s, "tpp")
    if c is None: return []
    return [n for k, n in (("ylide_c2", "C2-/N+ ylide"), ("breslow", "Breslow enamine"))
            if k in c and not c[k]]

def r033(s):
    c = _d(s, "nadph")
    if c is None: return []
    m = []
    if c.get("layout") != "side_arrow": m.append("curved side-arrow layout")
    if c.get("mechanistic") and not c.get("c4_h_expanded"): m.append("C4-H expansion")
    return m

PHOS_OK = {("alpha-beta", "AMP"): "PPi", ("beta-gamma", "ADP"): "Pi"}
def r035(s):
    c = _d(s, "phosphate")
    if c is None: return []
    m = []
    sp = c.get("species")
    if isinstance(sp, list):
        for x in sp:
            if x in ("Pi", "PPi") and not (c.get("ionization") or {}).get(x): m.append("ionization of " + x)
    site, prod = c.get("cleavage_site"), c.get("products")
    if site and isinstance(prod, list):
        ok = [(k, v) for (st, k), v in PHOS_OK.items() if st == site]
        if ok and not any(k in prod and v in prod for k, v in ok): m.append("P-O-P site/product mismatch")
    return m

def r036(s):
    c = _d(s, "highlight")
    if c is None: return []
    m = []
    cols = c.get("colors")
    if isinstance(cols, list) and len(set(cols)) > 1: m.append("single accent color")
    if cols and not c.get("legend"): m.append("legend")
    return m

CHECKS = {"BIOSYN-022": r022, "BIOSYN-023": r023, "BIOSYN-024": r024, "BIOSYN-025": r025, "BIOSYN-026": r026,
          "BIOSYN-029": r029, "BIOSYN-030": r030, "BIOSYN-031": r031, "BIOSYN-032": r032, "BIOSYN-033": r033,
          "BIOSYN-035": r035, "BIOSYN-036": r036}

def check_spec(spec):
    spec = spec if isinstance(spec, dict) else {}
    issues, rc = [], {r: 0 for r in RULES}
    for rid, fn in CHECKS.items():
        name, pr, cat = RULES[rid]
        for msg in fn(spec):
            sev = "error" if pr == "P1" else "warn"
            issues.append({"rule": rid, "name": name, "category": cat, "severity": sev, "message": msg})
            rc[rid] += 1
    e = sum(i["severity"] == "error" for i in issues)
    return {"ok": e == 0, "error_count": e, "warn_count": len(issues) - e, "issues": issues, "rule_counts": rc}

FH = lambda st, n: [{"step": st, "type": "fishhook"}] * n
FIX = {
    "BIOSYN-022": ({"rsam_cluster": {"charge": "2+/+", "cys_ligands": 3, "sam_chelation": ["N", "O"], "unique_fe": True}},
                 {"rsam_cluster": {"charge": "2+", "cys_ligands": 4}}),
    "BIOSYN-023": ({"rsam_cleavage": {"arrows": FH("sam_cleavage", 2) + FH("hat", 2), "products": ["Met", "5'-dA•"]}},
                 {"rsam_cleavage": {"arrows": [{"step": "hat", "type": "full"}]}}),
    "BIOSYN-024": ({"cobalamin": {"mode": "nucleophilic", "arrows": [{"type": "full"}]}},
                 {"cobalamin": {"mode": "radical", "arrows": [{"type": "full"}]}}),
    "BIOSYN-025": ({"pericyclic": {"catalysis": "enzyme", "closed_loop": True, "ambimodal": True, "bifurcation_note": True}},
                 {"pericyclic": {"catalysis": "enzyme", "ambimodal": True}}),
    "BIOSYN-026": ({"methyltransfer": {"sulfonium_label": True, "class": "O", "attacking_atom": "O", "sah_label": True}},
                 {"methyltransfer": {"sulfonium_label": True, "class": "N"}}),
    "BIOSYN-029": ({"lipoate": {"disulfide_drawn": True, "acyl_thioester": True}}, {"lipoate": {"disulfide_drawn": True}}),
    "BIOSYN-030": ({"acyl_coa": [{"name": "acetyl", "explicit_thioester": True}]}, {"acyl_coa": [{"name": "malonyl"}]}),
    "BIOSYN-031": ({"plp": {"external_aldimine": True, "lys_switch": True, "n1_protonated": True}}, {"plp": {"n1_protonated": False}}),
    "BIOSYN-032": ({"tpp": {"ylide_c2": True, "breslow": True}}, {"tpp": {"breslow": False}}),
    "BIOSYN-033": ({"nadph": {"layout": "side_arrow", "mechanistic": True, "c4_h_expanded": True}},
                 {"nadph": {"layout": "inline"}}),
    "BIOSYN-035": ({"phosphate": {"species": ["PPi"], "ionization": {"PPi": "HP2O7^3-"}, "cleavage_site": "alpha-beta", "products": ["AMP", "PPi"]}},
                 {"phosphate": {"species": ["Pi"], "cleavage_site": "beta-gamma", "products": ["AMP", "PPi"]}}),
    "BIOSYN-036": ({"highlight": {"colors": ["#d33"], "legend": True}}, {"highlight": {"colors": ["#d33", "#33d"]}}),
}

def selftest():
    res = []
    r = check_spec({}); res.append(("empty", r["ok"] and not r["issues"]))
    for rid, (good, bad) in FIX.items():
        res.append((rid + " pass", check_spec(good)["rule_counts"][rid] == 0 and not check_spec(good)["issues"]))
        res.append((rid + " fail", check_spec(bad)["rule_counts"][rid] > 0))
    for n, ok in res:
        if not ok: print("FAIL", n)
    p = sum(ok for _, ok in res)
    print("BIOSYN_DIAGRAM_B SELFTEST: %d/%d PASS" % (p, len(res)))
    return p == len(res)

if __name__ == "__main__":
    if "--selftest" in sys.argv: sys.exit(0 if selftest() else 1)
    src = open(sys.argv[1]) if len(sys.argv) > 1 else sys.stdin
    out = check_spec(json.load(src)); print(json.dumps(out, indent=1)); sys.exit(0 if out["ok"] else 1)
