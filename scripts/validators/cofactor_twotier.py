#!/usr/bin/env python3
"""cofactor_twotier.py (P1-4) - two-tier cofactor depiction policy checker.
MIT License. Clean-room implementation, stdlib only.

Tier 1 (side_arc / pathway): cofactor abbreviations allowed.
Tier 2 (mechanism): active catalytic moiety must be expanded with reactive atoms.
"""
import re, sys, xml.etree.ElementTree as ET

ABBREV_PANELS = {"side_arc", "pathway"}
# canonical -> (aliases, moiety, required reactive atom labels, rule code)
_T = {
 "NAD": (("NADPH","NADP+","NADH","NAD+","NADP","NAD"), "nicotinamide ring", ("C4","N1"), "MB-NAD-01"),
 "FAD": (("FADH2","FMNH2","FAD","FMN"), "isoalloxazine ring", ("N5","C4a","N1"), "BIOSYN-027"),
 "SAM": (("AdoMet","AdoHcy","SAM","SAH"), "sulfonium + methyl + Ado 5'-C", ("S+","CH3","C5'"), "BIOSYN-027"),
 "PLP": (("PMP","PLP"), "pyridoxal ring, C4' aldimine, pyridinium N1", ("C4'","N1H+","N1"), "MB-PLP-01"),
 "TPP": (("ThDP","TPP"), "thiazolium ring", ("C2","N3"), "BIOSYN-027"),
 "CoA": (("Ppant","CoASH","CoA"), "terminal thiol/thioester C(=O)-S", ("S","C=O"), "BIOSYN-027"),
 "ATP": (("ATP","ADP","AMP"), "alpha/beta/gamma phosphates", ("Pa","Pb","Pg","O"), "BIOSYN-027"),
 "THF": (("THF","H4folate"), "pterin N5/N10", ("N5","N10"), "BIOSYN-027"),
 "B12": (("AdoCbl","MeCbl","B12","cobalamin"), "corrin + Co center", ("Co","corrin"), "BIOSYN-027"),
 "heme": (("heme","haem"), "porphyrin + Fe center", ("Fe","porphyrin"), "BIOSYN-027"),
}
_ALIAS = {a.lower(): k for k, v in _T.items() for a in v[0]}
# PLP: N1 OR N1H+ acceptable; treat alternatives
_ALT = {"PLP": [("C4'",), ("N1", "N1H+")]}

def canonical(name):
    return _ALIAS.get(str(name).strip().lower())

def get_expansion_template(cofactor_name):
    k = canonical(cofactor_name)
    if not k:
        raise KeyError("unknown cofactor: %r" % cofactor_name)
    al, moi, atoms, code = _T[k]
    return {"cofactor": k, "aliases": list(al), "moiety": moi,
            "reactive_atoms": list(atoms), "rule": code, "abbrev_ok_in": sorted(ABBREV_PANELS)}

def _issue(level, code, cof, msg):
    return {"level": level, "code": code, "cofactor": cof, "message": msg}

def _missing(k, atoms):
    s = {a.strip() for a in atoms}
    groups = _ALT.get(k) or [(a,) for a in _T[k][2]]
    return [g[0] for g in groups if not any(x in s for x in g)]

def _evaluate(found, panel_type):
    """found: list of (name, expanded_bool, atoms)"""
    issues = []
    for name, expanded, atoms in found:
        k = canonical(name)
        if not k:
            continue
        code = _T[k][3]
        if panel_type in ABBREV_PANELS:
            issues.append(_issue("PASS", "BIOSYN-028", k, "%s abbreviation allowed in %s" % (name, panel_type)))
        elif not expanded:
            issues.append(_issue("ERROR", code, k, "black_box_cofactor: %s must expand %s" % (name, _T[k][1])))
        else:
            miss = _missing(k, atoms)
            if miss:
                issues.append(_issue("WARN", code, k, "%s expanded but missing reactive atoms %s" % (name, miss)))
            else:
                issues.append(_issue("PASS", code, k, "%s active moiety expanded" % name))
    return issues

def check_spec(spec, panel_type="mechanism"):
    panel_type = spec.get("panel_type", panel_type) if isinstance(spec, dict) else panel_type
    found = []
    for c in (spec.get("cofactors", []) if isinstance(spec, dict) else []):
        if isinstance(c, str):
            found.append((c, False, []))
        else:
            atoms = list(c.get("atoms", []))
            found.append((c.get("name", ""), bool(c.get("expanded")) or bool(atoms), atoms))
    return _evaluate(found, panel_type)

_TOK = re.compile(r"[A-Za-z0-9+'=]+")

def check_cdxml(path_or_xml, panel_type="mechanism"):
    s = path_or_xml
    if not s.lstrip().startswith("<"):
        with open(s, encoding="utf-8") as f:
            s = f.read()
    root = ET.fromstring(s)
    labels, atoms = [], []
    for el in root.iter():
        if el.tag == "t" and el.find("..") is None:
            pass
        if el.tag in ("t", "n"):
            txt = "".join(el.itertext()).strip()
            if el.tag == "n":
                lab = el.get("label") or el.get("AtomLabel") or txt
                if lab: atoms.append(lab)
                cof = el.get("cofactor")
                if cof: labels.append((cof, el.get("expanded") == "1"))
            elif txt:
                labels.append((txt, False))
    found = []
    for txt, exp_attr in labels:
        for tok in _TOK.findall(txt) if not canonical(txt) else [txt]:
            if canonical(tok):
                found.append((tok, exp_attr or bool(atoms) and not _missing(canonical(tok), atoms)
                              or bool(set(atoms) & set(_T[canonical(tok)][2])), atoms))
    return _evaluate(found, panel_type)

def _selftest():
    R = []
    def t(n, c): R.append((n, bool(c)))
    lv = lambda iss: [i["level"] for i in iss]
    for k in _T:  # 10 cofactors blocked in mechanism, allowed in side_arc
        t("block_"+k, lv(check_spec({"cofactors": [k]}))==["ERROR"])
        t("allow_"+k, lv(check_spec({"cofactors": [k]}, "side_arc"))==["PASS"])
        tpl = get_expansion_template(k)
        t("expand_"+k, lv(check_spec({"cofactors": [{"name": k, "atoms": tpl["reactive_atoms"]}]}))==["PASS"])
    t("nad_code", check_spec({"cofactors": ["NADPH"]})[0]["code"]=="MB-NAD-01")
    t("plp_code", check_spec({"cofactors": ["PLP"]})[0]["code"]=="MB-PLP-01")
    t("partial_warn", lv(check_spec({"cofactors": [{"name": "FAD", "atoms": ["N5"]}]}))==["WARN"])
    t("pathway_ok", lv(check_spec({"panel_type": "pathway", "cofactors": ["SAM"]}))==["PASS"])
    x = '<CDXML><page><t><s>NADPH</s></t></page></CDXML>'
    t("cdxml_black_box", lv(check_cdxml(x))==["ERROR"])
    t("cdxml_side", lv(check_cdxml(x, "side_arc"))==["PASS"])
    x2 = '<CDXML><page><n label="C4"/><n label="N1"/><t><s>NADPH</s></t></page></CDXML>'
    t("cdxml_expanded", lv(check_cdxml(x2))==["PASS"])
    t("fmn_alias", get_expansion_template("FMN")["cofactor"]=="FAD")
    try: get_expansion_template("xyz"); t("unknown", False)
    except KeyError: t("unknown", True)
    for n, ok in R:
        if not ok: print("FAIL", n)
    p = sum(ok for _, ok in R)
    print("COFACTOR_TWOTIER SELFTEST: %d/%d PASS" % (p, len(R)))
    return 0 if p == len(R) else 1

if __name__ == "__main__":
    if "--selftest" in sys.argv:
        sys.exit(_selftest())
    import json
    if len(sys.argv) > 1:
        print(json.dumps(check_cdxml(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "mechanism"), indent=1))
