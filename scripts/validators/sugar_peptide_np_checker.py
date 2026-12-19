#!/usr/bin/env python3
"""sugar_peptide_np_checker: deterministic rule checks for amino acid, peptide,
carbohydrate and natural-product drawing specs. Stdlib only.

check_spec(spec) -> {ok, error_count, warn_count, issues, rule_counts}
Every key is optional. A rule runs only when its key is present, so an empty dict
yields no issues.
"""
import sys

AA_CIP = {"ala": "S", "arg": "S", "asn": "S", "asp": "S", "cys": "R", "gln": "S",
          "glu": "S", "his": "S", "ile": "S", "leu": "S", "lys": "S", "met": "S",
          "phe": "S", "pro": "S", "ser": "S", "thr": "S", "trp": "S", "tyr": "S",
          "val": "S"}
DUAL = {"thr": ("S", "R"), "ile": ("S", "S")}
SIDE_CHARGE = {"asp": -1, "glu": -1, "lys": 1, "arg": 1, "his": 0}
HEXOSE = {"allose": "RRRR", "altrose": "LRRR", "glucose": "RLRR", "mannose": "LLRR",
          "gulose": "RRLR", "idose": "LRLR", "galactose": "RLLR", "talose": "LLLR"}
PENT = {"ribose": "RRR", "arabinose": "LRR", "xylose": "RLR", "lyxose": "LLR",
        "erythrose": "RR", "threose": "LR"}
ALDOSES = dict(HEXOSE, **PENT)
GLY_LABELS = {"a", "b", "alpha", "beta"}


def _flip(c):
    return {"R": "S", "S": "R"}.get(c, c)


def _check_amino_acids(spec, add):
    for i, r in enumerate(spec.get("amino_acids", [])):
        n = str(r.get("name", "")).lower()[:3]
        d = r.get("series", "L")
        if n == "gly":
            if r.get("wedges", 0) or r.get("cip"):
                add("AA-003", "E", f"aa[{i}] Gly drawn with stereo")
            continue
        if "wedges" in r and r["wedges"] != 2:
            add("AA-001", "E", f"aa[{i}] C-alpha needs 1 wedge + 1 hash")
        if n in AA_CIP and r.get("cip"):
            exp = AA_CIP[n] if d == "L" else _flip(AA_CIP[n])
            if str(r["cip"]).upper() != exp:
                add("AA-002", "E", f"aa[{i}] {d}-{n} should be {exp}")
        if n in DUAL and "cip2" in r:
            e = DUAL[n] if d == "L" else tuple(map(_flip, DUAL[n]))
            if (str(r.get("cip", e[0])).upper(), str(r["cip2"]).upper()) != e:
                add("AA-004", "E", f"aa[{i}] {n} must be ({e[0]},{e[1]}) at both centres")
        elif n in DUAL and r.get("cip") and "cip2" not in r:
            add("AA-004", "W", f"aa[{i}] {n} second centre unspecified")
        if n == "pro" and r.get("in_ring") is False:
            add("AA-007", "E", f"aa[{i}] Pro N/C-alpha must be in pyrrolidine")


def _check_zwitterion(spec, add):
    z = spec.get("zwitterion")
    if not z:
        return
    if z.get("pH", 7.4) < 6 or z.get("pH", 7.4) > 8:
        return
    if z.get("n_charge", 1) != 1 or z.get("c_charge", -1) != -1:
        add("AA-005", "E", "termini must be NH3+ / CO2- at physiological pH")
    if "net" in z:
        exp = 0
        for s in z.get("sides", []):
            exp += SIDE_CHARGE.get(str(s).lower()[:3], 0)
        if z["net"] != exp:
            add("AA-005", "E", f"net charge {z['net']} != {exp}")
    for s, q in z.get("side_charges", {}).items():
        k = s.lower()[:3]
        if k in SIDE_CHARGE and q != SIDE_CHARGE[k]:
            add("AA-006", "E", f"{s} side chain charge {q} != {SIDE_CHARGE[k]}")


def _check_peptide(spec, add):
    p = spec.get("peptide")
    if not p:
        return
    n = len(p.get("sequence", []))
    if "amide_bonds" in p and n and p["amide_bonds"] != n - 1 + p.get("cyclic", 0):
        add("PEP-001", "E", f"{n} residues need {n - 1 + p.get('cyclic', 0)} amide bonds")
    if p.get("n_term_side") and p["n_term_side"] != "left":
        add("PEP-002", "W", "N-terminus should be drawn on the left")
    if "omega_deg" in p and abs(abs(p["omega_deg"]) - 180) > 20:
        add("PEP-003", "E", "amide must be planar trans (~180 deg)")
    if p.get("truncated") and p.get("terminal_charges"):
        add("PEP-004", "E", "truncated chain end carries a free terminal charge")
    if p.get("c_amide") and p.get("c_term_charge", 0) != 0:
        add("PEP-005", "E", "C-terminal amide must be neutral")


def _check_disulfide(spec, add):
    for i, b in enumerate(spec.get("disulfides", [])):
        if b.get("s_h", 0):
            add("SS-001", "E", f"ss[{i}] bridged S carries H")
        a, c = b.get("res1", "Cys"), b.get("res2", "Cys")
        if a[:3].lower() != "cys" or c[:3].lower() != "cys":
            add("SS-001", "E", f"ss[{i}] bridge must join two Cys")
        if b.get("order", 1) != 1:
            add("SS-001", "E", f"ss[{i}] S-S must be a single bond")


def _check_fischer(spec, add):
    f = spec.get("fischer")
    if not f:
        return
    if f.get("rotation_deg") is not None and f["rotation_deg"] % 180:
        add("FISCH-002", "E", "90/270 rotation inverts the projection")
    if "swaps" in f and "same_config" in f and (f["swaps"] % 2 == 0) != f["same_config"]:
        add("FISCH-003", "E", "swap parity inconsistent with configuration claim")
    if f.get("carbonyl_pos") and f["carbonyl_pos"] != "top":
        add("FISCH-004", "W", "carbonyl should be at the top")


def _check_sugar(spec, add):
    s = spec.get("sugar")
    if not s:
        return
    pat = s.get("oh_pattern")
    name = str(s.get("name", "")).lower()
    if pat:
        dl = "D" if pat[-1] == "R" else "L"
        if s.get("series") and s["series"] != dl:
            add("DL-001", "E", f"bottom centre OH gives {dl}, labelled {s['series']}")
        if name in ALDOSES:
            exp = ALDOSES[name] if dl == "D" else ALDOSES[name].translate(str.maketrans("RL", "LR"))
            if pat != exp:
                add("ALDO-001", "E", f"{dl}-{name} pattern {pat} != {exp}")
    if "stereoisomers" in s and "n_centres" in s and s["stereoisomers"] != 2 ** s["n_centres"]:
        add("ALDO-001", "E", "stereoisomer count must equal 2^n")
    if "ring_size" in s and "ring_type" in s:
        if {"pyranose": 6, "furanose": 5}.get(s["ring_type"]) != s["ring_size"]:
            add("CYC-001", "E", "ring size inconsistent with pyranose/furanose")
    if s.get("ring_o_pos") and s["ring_o_pos"] != "right_rear":
        add("HAW-001", "W", "ring O should be at right rear")
    ser, c5 = s.get("series"), s.get("c5_face")
    if ser and c5 and c5 != ("up" if ser == "D" else "down"):
        add("HAW-003", "E", f"{ser}-pyranose C5 group must point {'up' if ser == 'D' else 'down'}")
    for pos, side in s.get("fischer_sides", {}).items():
        face = s.get("ring_faces", {}).get(pos)
        if face and face != ("down" if side == "right" else "up"):
            add("HAW-002", "E", f"C{pos}: Fischer {side} must map to {'down' if side == 'right' else 'up'}")
    an, af = s.get("anomer"), s.get("anomeric_face")
    if an and af and c5:
        cis = af == c5
        if (an.lower().startswith("b")) != cis:
            add("ANOM-002", "E", "anomer label inconsistent with face relative to C5")
    if s.get("ring_closed") and not an and not s.get("anomer_wavy"):
        add("ANOM-001", "W", "anomeric centre lacks alpha/beta or wavy bond")
    if s.get("glycoside") and an is None and not s.get("anomeric_face"):
        add("GLY-001", "E", "glycoside anomeric configuration must be fixed")
    ax = s.get("chair_axial_count")
    if name == "glucose" and an and an.lower().startswith("b") and ser == "D" and ax:
        add("CHAIR-003", "W", "beta-D-glucopyranose 4C1 should be all-equatorial")


def _check_glycosides(spec, add):
    for i, g in enumerate(spec.get("linkages", [])):
        lab = str(g.get("anomer", "")).lower()
        if lab not in GLY_LABELS or "from" not in g or "to" not in g:
            add("GLY-002", "E", f"link[{i}] needs anomer + positions (e.g. a1->4)")
        elif g["from"] not in (1, 2):
            add("GLY-002", "E", f"link[{i}] must start at anomeric C1/C2")
        if g.get("bridge_o", 1) != 1:
            add("GLY-002", "E", f"link[{i}] needs exactly one bridging O")


def _check_np(spec, add):
    np_ = spec.get("natural_product")
    if not np_:
        return
    iso = np_.get("isoprene_links")
    if iso:
        bad = [l for l in iso if l not in ("head-to-tail", "tail-to-tail")]
        if bad:
            add("NP-ISO", "E", f"non head-to-tail isoprene link(s): {bad}")
        if "carbons" in np_ and np_["carbons"] % 5:
            add("NP-ISO", "E", "terpene carbon count not a multiple of 5")
    j = np_.get("steroid_junctions")
    if j:
        for k, v in j.items():
            if k in ("B/C", "C/D") and v != "trans":
                add("NP-001", "E", f"steroid {k} junction should be trans")
    if "polyketide_carbons" in np_ and np_["polyketide_carbons"] % 2:
        add("NP-PK", "E", "acetate-derived chain should have even carbon count")
    if "ring_size" in np_ and np_.get("macrolide") and np_.get("ring_o", 1) != 1:
        add("NP-RING-002", "E", "macrolide ring must contain exactly one ester O")
    if np_.get("unspecified_stereocentres", 0):
        add("NP-STEREO-001", "E", "stereocentre(s) left without wedge/hash")
    if np_.get("radical_new_bonds") is not None and np_["radical_new_bonds"] != 1:
        add("NP-MECH-003", "E", "two radicals must form exactly one bond")
    if np_.get("beta_lactam_fusion") and np_["beta_lactam_fusion"] != "cis":
        add("NP-RING-004", "E", "penicillin ring fusion H must be cis")


RULES = [_check_amino_acids, _check_zwitterion, _check_peptide, _check_disulfide,
         _check_fischer, _check_sugar, _check_glycosides, _check_np]


def check_spec(spec):
    issues = []

    def add(rule, sev, msg):
        issues.append({"rule": rule, "severity": "error" if sev == "E" else "warn", "msg": msg})

    if not isinstance(spec, dict):
        add("SPEC", "E", "spec must be a dict")
    else:
        for fn in RULES:
            try:
                fn(spec, add)
            except (TypeError, AttributeError, ValueError, KeyError) as e:
                add("SPEC", "E", f"{fn.__name__}: malformed input ({e})")
    rc = {}
    for x in issues:
        rc[x["rule"]] = rc.get(x["rule"], 0) + 1
    ec = sum(x["severity"] == "error" for x in issues)
    return {"ok": ec == 0, "error_count": ec,
            "warn_count": len(issues) - ec, "issues": issues, "rule_counts": rc}


FIXTURES = [  # (rule, passing spec, failing spec)
    ("AA-001", {"amino_acids": [{"name": "Ala", "wedges": 2}]}, {"amino_acids": [{"name": "Ala", "wedges": 1}]}),
    ("AA-002", {"amino_acids": [{"name": "Cys", "cip": "R"}]}, {"amino_acids": [{"name": "Cys", "cip": "S"}]}),
    ("AA-003", {"amino_acids": [{"name": "Gly"}]}, {"amino_acids": [{"name": "Gly", "wedges": 2}]}),
    ("AA-004", {"amino_acids": [{"name": "Thr", "cip": "S", "cip2": "R"}]}, {"amino_acids": [{"name": "Thr", "cip": "S", "cip2": "S"}]}),
    ("AA-005", {"zwitterion": {"n_charge": 1, "c_charge": -1, "net": -1, "sides": ["Asp"]}}, {"zwitterion": {"n_charge": 0, "c_charge": 0}}),
    ("AA-006", {"zwitterion": {"side_charges": {"Lys": 1}}}, {"zwitterion": {"side_charges": {"Glu": 0}}}),
    ("AA-007", {"amino_acids": [{"name": "Pro", "in_ring": True}]}, {"amino_acids": [{"name": "Pro", "in_ring": False}]}),
    ("PEP-001", {"peptide": {"sequence": ["A", "S", "G"], "amide_bonds": 2}}, {"peptide": {"sequence": ["A", "S", "G"], "amide_bonds": 3}}),
    ("PEP-002", {"peptide": {"n_term_side": "left"}}, {"peptide": {"n_term_side": "right"}}),
    ("PEP-003", {"peptide": {"omega_deg": 178}}, {"peptide": {"omega_deg": 60}}),
    ("PEP-004", {"peptide": {"truncated": True}}, {"peptide": {"truncated": True, "terminal_charges": True}}),
    ("PEP-005", {"peptide": {"c_amide": True}}, {"peptide": {"c_amide": True, "c_term_charge": -1}}),
    ("SS-001", {"disulfides": [{"res1": "Cys3", "res2": "Cys9"}]}, {"disulfides": [{"res1": "Cys3", "res2": "Ser9"}]}),
    ("FISCH-002", {"fischer": {"rotation_deg": 180}}, {"fischer": {"rotation_deg": 90}}),
    ("FISCH-003", {"fischer": {"swaps": 2, "same_config": True}}, {"fischer": {"swaps": 1, "same_config": True}}),
    ("FISCH-004", {"fischer": {"carbonyl_pos": "top"}}, {"fischer": {"carbonyl_pos": "bottom"}}),
    ("DL-001", {"sugar": {"oh_pattern": "RLRR", "series": "D"}}, {"sugar": {"oh_pattern": "RLRL", "series": "D"}}),
    ("ALDO-001", {"sugar": {"name": "glucose", "oh_pattern": "RLRR"}}, {"sugar": {"name": "glucose", "oh_pattern": "RRRR"}}),
    ("CYC-001", {"sugar": {"ring_type": "pyranose", "ring_size": 6}}, {"sugar": {"ring_type": "furanose", "ring_size": 6}}),
    ("HAW-001", {"sugar": {"ring_o_pos": "right_rear"}}, {"sugar": {"ring_o_pos": "left_front"}}),
    ("HAW-002", {"sugar": {"fischer_sides": {2: "right"}, "ring_faces": {2: "down"}}}, {"sugar": {"fischer_sides": {2: "right"}, "ring_faces": {2: "up"}}}),
    ("HAW-003", {"sugar": {"series": "D", "c5_face": "up"}}, {"sugar": {"series": "D", "c5_face": "down"}}),
    ("ANOM-001", {"sugar": {"ring_closed": True, "anomer": "alpha"}}, {"sugar": {"ring_closed": True}}),
    ("ANOM-002", {"sugar": {"anomer": "beta", "anomeric_face": "up", "c5_face": "up"}}, {"sugar": {"anomer": "alpha", "anomeric_face": "up", "c5_face": "up"}}),
    ("GLY-001", {"sugar": {"glycoside": True, "anomer": "beta"}}, {"sugar": {"glycoside": True}}),
    ("GLY-002", {"linkages": [{"anomer": "a", "from": 1, "to": 4}]}, {"linkages": [{"anomer": "a", "from": 3, "to": 4}]}),
    ("NP-ISO", {"natural_product": {"isoprene_links": ["head-to-tail"], "carbons": 10}}, {"natural_product": {"isoprene_links": ["head-to-head"], "carbons": 10}}),
    ("NP-001", {"natural_product": {"steroid_junctions": {"B/C": "trans", "C/D": "trans"}}}, {"natural_product": {"steroid_junctions": {"B/C": "cis"}}}),
    ("NP-PK", {"natural_product": {"polyketide_carbons": 14}}, {"natural_product": {"polyketide_carbons": 13}}),
    ("NP-RING-002", {"natural_product": {"macrolide": True, "ring_size": 14}}, {"natural_product": {"macrolide": True, "ring_size": 14, "ring_o": 2}}),
    ("NP-STEREO-001", {"natural_product": {"unspecified_stereocentres": 0}}, {"natural_product": {"unspecified_stereocentres": 2}}),
    ("NP-MECH-003", {"natural_product": {"radical_new_bonds": 1}}, {"natural_product": {"radical_new_bonds": 2}}),
    ("NP-RING-004", {"natural_product": {"beta_lactam_fusion": "cis"}}, {"natural_product": {"beta_lactam_fusion": "trans"}}),
]


def selftest():
    total = passed = 0
    total += 1
    r = check_spec({})
    if not r["issues"] and r["ok"]:
        passed += 1
    else:
        print("FAIL empty-dict:", r["issues"])
    for rule, good, bad in FIXTURES:
        total += 2
        g, b = check_spec(good), check_spec(bad)
        if rule not in g["rule_counts"]:
            passed += 1
        else:
            print("FAIL pass-fixture", rule, g["issues"])
        if rule in b["rule_counts"]:
            passed += 1
        else:
            print("FAIL fail-fixture", rule)
    print(f"SUGAR_PEPTIDE_NP_CHECKER SELFTEST: {passed}/{total} PASS")
    return passed == total


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        sys.exit(0 if selftest() else 1)
    import json
    print(json.dumps(check_spec(json.load(sys.stdin)), indent=2))
