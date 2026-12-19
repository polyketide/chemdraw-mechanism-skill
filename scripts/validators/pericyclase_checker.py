#!/usr/bin/env python3
"""pericyclase_checker.py - MIT License, clean-room validator for pericyclic step rules (PCY-*)."""
import argparse, copy, json, re, sys

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:
    Chem = None

NAME = "pericyclase_checker"
RULES = ["PCY-01", "PCY-02", "PCY-03", "PCY-04", "PCY-05", "PCY-06",
         "PCY-08", "PCY-12", "PCY-14", "PCY-21"]
N_EXP = {"[4+2]": 3, "da": 3, "diels-alder": 3, "hda": 3, "aza-da": 3, "oxa-da": 3,
         "[6+4]": 5, "cope": 3, "claisen": 3, "[3,3]": 3, "[2,3]": 3,
         "1,5-h shift": 3, "alder-ene": 3, "1,3-dipolar": 3,
         "6pi-electrocyclic": 3, "4pi-electrocyclic": 2}
CYCLOADD = {"[4+2]", "da", "diels-alder", "hda", "aza-da", "oxa-da",
            "[6+4]", "[2+2]", "1,3-dipolar"}
HETERO_DA = {"hda", "oxa-da", "aza-da"}


def _rt(s):
    return str(s.get("reaction_type", "")).strip().lower()


def _conds(s):
    c = s.get("conditions", [])
    c = [c] if isinstance(c, str) else list(c or [])
    return " ".join(str(x).lower() for x in c)


def _photo(s):
    c = _conds(s)
    return "hν" in c or "hv" in c or "light" in c or "photo" in c


def _aset(x):
    return set(x if isinstance(x, (list, tuple)) else [x])


def _strip_inchi(i):
    if not i:
        return None
    return "/".join(p for p in str(i).split("/") if not re.match(r"^[tmsbr]", p) or p.startswith("InChI"))


def _inchi(s, key):
    if s.get(key + "_inchi"):
        return _strip_inchi(s[key + "_inchi"])
    smi = s.get(key + "_smiles")
    if smi and Chem is not None:
        m = Chem.MolFromSmiles(smi)
        if m is not None:
            return _strip_inchi(Chem.MolToInchi(m))
    return None


def check_step(step):
    issues, checked = [], []

    def add(rule, msg, sev="ERROR"):
        issues.append({"rule": rule, "severity": sev, "message": msg})

    arrows = step.get("arrows") or []
    rt = _rt(step)
    peri = bool(step.get("pericyclic"))

    # PCY-01 closed arrow loop
    if peri and arrows:
        checked.append("PCY-01")
        n = len(arrows)
        succ, ok = {}, True
        for i, a in enumerate(arrows):
            d = _aset(a.get("dst", []))
            js = [j for j, b in enumerate(arrows) if j != i and d & _aset(b.get("src", []))]
            if len(js) != 1:
                ok = False
                break
            succ[i] = js[0]
        if ok and len(set(succ.values())) == n:
            seen, cur = set(), 0
            while cur not in seen:
                seen.add(cur)
                cur = succ[cur]
            ok = len(seen) == n and cur == 0
        else:
            ok = False
        if not ok:
            add("PCY-01", "pericyclic arrows do not form a single closed loop")
        atoms = set()
        for a in arrows:
            atoms |= _aset(a.get("src", [])) | _aset(a.get("dst", []))
        if len(atoms) < 4:
            add("PCY-01", f"loop covers {len(atoms)} atoms (<4)")
        cb, ca = step.get("charges_before"), step.get("charges_after")
        if isinstance(cb, dict) and isinstance(ca, dict):
            for k in set(cb) | set(ca):
                if cb.get(k, 0) != ca.get(k, 0):
                    add("PCY-01", f"formal charge changes on atom {k}")

    # PCY-02 arrow count
    if peri and rt in N_EXP and arrows:
        checked.append("PCY-02")
        ne, n = N_EXP[rt], len(arrows)
        if n != ne:
            add("PCY-02", f"{rt}: {n} arrows, expected {ne}")
        ec = step.get("e_count")
        if ec is not None and ec != 2 * n:
            add("PCY-02", f"e_count {ec} != 2*n_arrows ({2*n})")

    # PCY-03 thermal supra/supra 4q+2
    ec = step.get("e_count", 2 * len(arrows) if arrows else None)
    if rt in CYCLOADD and ec:
        checked.append("PCY-03")
        if not _photo(step) and not step.get("antarafacial") and ec % 4 != 2:
            add("PCY-03", f"thermal supra/supra cycloaddition with {ec} e (not 4q+2)")

    # PCY-04 pericyclase vs intermediates
    ecl = str(step.get("enzyme_class", "")).lower()
    if ecl == "pericyclase":
        checked.append("PCY-04")
        path = step.get("path") or {}
        if path.get("intermediates"):
            add("PCY-04", "pericyclase label but explicit intermediates on path")
        if any(x is False for x in path.get("arrow_sets_closed", [])):
            add("PCY-04", "pericyclase label but non-closed (polar stepwise) arrow set")
    elif ecl == "diels-alderase":
        checked.append("PCY-04")
        if step.get("net_transform") and step["net_transform"] != "diene+dienophile->cyclohexene":
            add("PCY-04", "Diels-Alderase label but net transform is not diene+dienophile->cyclohexene")

    # PCY-05 replay vs drawn product
    rp, dp = _inchi(step, "replay"), _inchi(step, "drawn")
    if rp and dp:
        checked.append("PCY-05")
        if rp != dp:
            add("PCY-05", "replayed product InChI differs from drawn product")

    # PCY-06 dienophile stereospecificity
    dn = step.get("dienophile") or {}
    if dn.get("geometry") and dn.get("product_relation"):
        checked.append("PCY-06")
        exp = {"Z": "cis", "E": "trans"}.get(str(dn["geometry"]).upper())
        if exp and str(dn["product_relation"]).lower() != exp:
            add("PCY-06", f"dienophile {dn['geometry']} should give {exp}, got {dn['product_relation']}")

    # PCY-08 electrocyclic con/dis
    el = step.get("electrocyclic") or {}
    if el.get("electrons") and el.get("mode"):
        checked.append("PCY-08")
        e = int(el["electrons"])
        thermal = "con" if e % 4 == 0 else "dis"
        exp = thermal if not _photo(step) else ("dis" if thermal == "con" else "con")
        if str(el["mode"]).lower()[:3] != exp:
            add("PCY-08", f"{e}π {'hν' if _photo(step) else 'thermal'} requires {exp}rotatory, got {el['mode']}")

    # PCY-12 heteroatom in new ring
    if rt in HETERO_DA and step.get("new_ring") and step.get("atoms"):
        checked.append("PCY-12")
        at = step["atoms"]
        het = [a for a in step["new_ring"] if str((at.get(str(a)) or {}).get("el", "")).upper() in ("O", "N")]
        arrow_atoms = set()
        for a in arrows:
            arrow_atoms |= {str(x) for x in _aset(a.get("src", [])) | _aset(a.get("dst", []))}
        if not het:
            add("PCY-12", f"{rt}: new ring lacks O/N")
        elif arrows and not any(str(h) in arrow_atoms for h in het):
            add("PCY-12", f"{rt}: ring heteroatom not in arrow loop")

    # PCY-14 SAM not methyl donor
    if str(step.get("cofactor", "")).upper() == "SAM":
        role = str(step.get("cofactor_role", "unknown")).lower()
        if role in ("electrostatic", "template", "unknown"):
            checked.append("PCY-14")
            at = step.get("atoms") or {}
            for a in arrows:
                s = [str(x) for x in _aset(a.get("src", []))]
                if a.get("src_tag") == "S-CH3" or (len(s) == 2 and
                        {str((at.get(x) or {}).get("sam", "")) for x in s} == {"S", "CH3"}):
                    add("PCY-14", f"arrow from SAM S–CH3 bond while role={role}")

    # PCY-21 declared stereo needs full depiction
    claims = step.get("stereo_claims") or []
    if claims:
        checked.append("PCY-21")
        wh = step.get("stereo_atoms") or {}
        db = step.get("double_bonds") or {}
        for c in claims:
            for a in c.get("atoms", []):
                if str(wh.get(str(a), "")).lower() not in ("wedge", "hash"):
                    add("PCY-21", f"claim '{c.get('claim')}': atom {a} lacks wedge/hash")
            for b in c.get("bonds", []):
                if str(db.get(str(b), "undefined")).lower() in ("crossed", "wavy", "undefined"):
                    add("PCY-21", f"claim '{c.get('claim')}': double bond {b} geometry undetermined")

    return {"validator": NAME, "ok": not any(i["severity"] == "ERROR" for i in issues),
            "checked_rules": checked, "issues": issues}


BASE = {
    "pericyclic": True, "reaction_type": "DA", "conditions": ["thermal"], "e_count": 6,
    "arrows": [{"src": [1, 2], "dst": [1, 6]}, {"src": [5, 6], "dst": [4, 5]},
               {"src": [3, 4], "dst": [2, 3]}],
    "charges_before": {"1": 0, "6": 0}, "charges_after": {"1": 0, "6": 0},
    "enzyme_class": "pericyclase", "path": {"intermediates": [], "arrow_sets_closed": [True]},
    "replay_inchi": "InChI=1S/C6H10/c1-2-4-6-5-3-1/h1-2H,3-6H2",
    "drawn_inchi": "InChI=1S/C6H10/c1-2-4-6-5-3-1/h1-2H,3-6H2",
    "dienophile": {"geometry": "Z", "product_relation": "cis"},
    "stereo_claims": [{"claim": "cis", "atoms": [5, 6], "bonds": []}],
    "stereo_atoms": {"5": "wedge", "6": "wedge"},
}


def _mut(**kw):
    s = copy.deepcopy(BASE)
    for k, v in kw.items():
        if v is None:
            s.pop(k, None)
        else:
            s[k] = v
    return s


def _hda(ring_el):
    atoms = {str(i): {"el": "C"} for i in range(1, 7)}
    atoms["1"]["el"] = ring_el
    return _mut(reaction_type="HDA", new_ring=[1, 2, 3, 4, 5, 6], atoms=atoms)


def _sam(tagged):
    a = copy.deepcopy(BASE["arrows"])
    if tagged:
        a.append({"src": ["S1", "C9"], "dst": ["C9"]})
    return _mut(cofactor="SAM", cofactor_role="electrostatic", arrows=a,
                atoms={"S1": {"sam": "S"}, "C9": {"sam": "CH3"}}, pericyclic=False)


def selftest():
    cases = [
        ("PCY-01", BASE, True),
        ("PCY-01", _mut(arrows=BASE["arrows"][:2]), False),
        ("PCY-01", _mut(charges_after={"1": 1, "6": -1}), False),
        ("PCY-02", BASE, True),
        ("PCY-02", _mut(reaction_type="Cope", e_count=4, arrows=BASE["arrows"][:2]), False),
        ("PCY-03", BASE, True),
        ("PCY-03", _mut(reaction_type="[2+2]", e_count=4), False),
        ("PCY-03", _mut(reaction_type="[2+2]", e_count=4, conditions=["hν"]), True),
        ("PCY-04", BASE, True),
        ("PCY-04", _mut(path={"intermediates": ["zwitterion"]}), False),
        ("PCY-05", BASE, True),
        ("PCY-05", _mut(drawn_inchi="InChI=1S/C6H12/c1-2-4-6-5-3-1/h1-6H2"), False),
        ("PCY-06", BASE, True),
        ("PCY-06", _mut(dienophile={"geometry": "E", "product_relation": "cis"}), False),
        ("PCY-08", _mut(electrocyclic={"electrons": 4, "mode": "con"}), True),
        ("PCY-08", _mut(electrocyclic={"electrons": 6, "mode": "con"}), False),
        ("PCY-08", _mut(electrocyclic={"electrons": 6, "mode": "con"}, conditions="hv"), True),
        ("PCY-12", _hda("O"), True),
        ("PCY-12", _hda("C"), False),
        ("PCY-14", _sam(False), True),
        ("PCY-14", _sam(True), False),
        ("PCY-21", BASE, True),
        ("PCY-21", _mut(stereo_atoms={"5": "wedge"}), False),
        ("PCY-21", _mut(stereo_claims=[{"claim": "E", "bonds": ["b1"]}],
                        double_bonds={"b1": "crossed"}), False),
    ]
    passed = 0
    for rule, step, expect_ok in cases:
        r = check_step(step)
        bad = [i for i in r["issues"] if i["rule"] == rule and i["severity"] == "ERROR"]
        ok = rule in r["checked_rules"] and ((not bad) == expect_ok)
        passed += ok
        print(f"{'PASS' if ok else 'FAIL'} {rule} expect_ok={expect_ok} issues={[i['message'] for i in bad]}")
    print(f"{passed}/{len(cases)} PASS")
    return 0 if passed == len(cases) else 1


def main():
    ap = argparse.ArgumentParser(description=NAME)
    ap.add_argument("--input")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    if not a.input:
        ap.error("--input or --selftest required")
    with open(a.input, encoding="utf-8") as f:
        data = json.load(f)
    res = [check_step(s) for s in data] if isinstance(data, list) else check_step(data)
    print(json.dumps(res, ensure_ascii=False, indent=2))
    ok = all(r["ok"] for r in res) if isinstance(res, list) else res["ok"]
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
