#!/usr/bin/env python3
"""biosyn_cofactor_checker.py: clean-room validator for biosynthetic cofactor mechanism steps. MIT License.

Input step JSON (abstract, tool-neutral). Arrow endpoints use this form:
  {"type": "bond"|"atom"|"lp"|"text", "atoms": ["C","H"], "site": "C4", "label": "..."}
Each arrow: {"tail": EP, "head": EP, "kind": "full"|"half"}.
Only the standard library is required. RDKit is optional and used for SMARTS and InChIKey checks.
"""
import argparse, json, sys, xml.etree.ElementTree as ET

try:
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    HAS_RDKIT = True
except Exception:  # pragma: no cover
    HAS_RDKIT = False

V = "biosyn_cofactor"
NADS = {"NADH", "NAD+", "NADPH", "NADP+", "NAD(P)H", "NAD(P)+"}
CARRIERS = {"ACP", "PCP", "COA", "S-ACP", "S-PCP", "S-COA", "COASH"}
ELECTROPHILES = {"C=O_C", "C=N+_C", "enone_beta_C"}
DECARB_SINKS = {"beta_C=O_O", "C=N+_N", "thiazolium_N", "PLP_N1", "phosphate_O", "O-O"}
NIC_SMARTS = "[#7]1~[#6]~[#6](~[#6](=O)[#7])~[#6]~[#6]~[#6]1"
ATP_MAP = {  # site -> (required any-of groups, forbidden)
    "P_alpha": ([{"PPi"}], {"ADP", "GDP"}),
    "P_beta": ([{"AMP"}], {"ADP", "PPi"}),
    "P_gamma": ([{"ADP", "GDP"}], {"PPi", "AMP"}),
    "C5'": ([{"PPi"}, {"Pi"}], {"ADP", "AMP"}),
}
CARRIER_BASES = "His/Asp/Glu/Lys/Tyr/Cys/H2O/B:/BH+"


def _site(ep):
    return (ep or {}).get("site", "")


def _atoms(ep):
    return set((ep or {}).get("atoms", []))


def _is_ch(ep):
    return (ep or {}).get("type") == "bond" and _atoms(ep) == {"C", "H"}


def _label(ep):
    return str((ep or {}).get("label", "")).strip()


def _endpoints(step):
    for a in step.get("arrows", []):
        yield a.get("tail", {})
        yield a.get("head", {})


def _text_labels(step):
    return {_label(e).upper() for e in _endpoints(step) if e.get("type") == "text"}


def rdkit_has(smiles, smarts):
    """Return True/False if RDKit is available and the SMILES parses, otherwise None."""
    if not HAS_RDKIT or not smiles:
        return None
    try:
        m = Chem.MolFromSmiles(smiles, sanitize=False)
        if m is None:
            return None
        try:
            m.UpdatePropertyCache(strict=False)
        except Exception:
            pass
        for a in m.GetAtoms():
            a.SetAtomMapNum(0)
        p = Chem.MolFromSmarts(smarts)
        return bool(m.HasSubstructMatch(p))
    except Exception:
        return None


def same_core_inchikey(s1, s2):
    """Compare connectivity (parts[0]) and stereo/isotope layer (parts[1]).
    The protonation letter in parts[2] is deliberately ignored. Returns None if undecidable."""
    if not HAS_RDKIT:
        return None
    try:
        k = []
        for s in (s1, s2):
            m = Chem.MolFromSmiles(s)
            if m is None:
                return None
            k.append(Chem.MolToInchiKey(m).split("-"))
        return k[0][0] == k[1][0] and k[0][1] == k[1][1]
    except Exception:
        return None


class R:
    def __init__(self):
        self.checked, self.issues = [], []

    def chk(self, rule):
        if rule not in self.checked:
            self.checked.append(rule)

    def add(self, rule, sev, msg):
        self.chk(rule)
        self.issues.append({"rule": rule, "severity": sev, "message": msg})


def _nad(step, r, cof, arrows, frags):
    if not (cof in NADS and step.get("hydride_transfer")):
        return
    r.chk("MB-NAD-01"); r.chk("MB-NAD-02")
    if step.get("mo_enzyme"):
        r.add("MB-NAD-01", "INFO", "Mo-enzyme hydride to S=Mo accepted by analogy")
    else:
        hit = rdkit_has(step.get("smiles", ""), NIC_SMARTS)
        if not ("nicotinamide" in frags or hit):
            r.add("MB-NAD-01", "ERROR", "nicotinamide C4/N1 not expanded")
        if _text_labels(step) & NADS:
            r.add("MB-NAD-01", "ERROR", "arrow attached to black-box NAD(P) text")
        d = step.get("direction")
        if d == "oxidation":
            if not any(_is_ch(a.get("tail")) and _site(a.get("head")) == "C4" for a in arrows):
                r.add("MB-NAD-01", "ERROR", "oxidation needs arrow tail=substrate C-H, head=C4")
            if step.get("c4_h_after", 2) != 2:
                r.add("MB-NAD-01", "ERROR", "product C4 must be sp3 CH2")
            if (step.get("n1_charge_before", 1), step.get("n1_charge_after", 0)) != (1, 0):
                r.add("MB-NAD-01", "ERROR", "N1 charge must go +1 -> 0")
        elif d == "reduction":
            if not any(_is_ch(a.get("tail")) and _site(a.get("tail")) == "C4"
                       and _site(a.get("head")) in ELECTROPHILES for a in arrows):
                r.add("MB-NAD-01", "ERROR", "reduction needs tail=C4-H bond, head=electrophilic C")
    for a in arrows:
        t, h = a.get("tail", {}), a.get("head", {})
        if "C4" in (_site(t), _site(h)) or a.get("transfer") == "hydride":
            if t.get("type") == "atom" and _atoms(t) == {"H"}:
                r.add("MB-NAD-02", "ERROR", "hydride arrow must start at C-H bond, not H atom")
    if any("H+" in str(x) for x in step.get("h_labels", [])):
        r.add("MB-NAD-02", "ERROR", "transferred hydride labelled as H+")
    if step.get("oh_deprotonation") and not any(
            _site(a.get("tail")) in ("B:", "base") and "H" in _atoms(a.get("head")) for a in arrows):
        r.add("MB-NAD-02", "ERROR", "O-H deprotonation lacks B: -> H arrow")


def _tpp(step, r, arrows):
    r.chk("MB-TPP-01")
    t = step.get("tpp", {})
    if t.get("carbene"):
        r.add("MB-TPP-01", "INFO", "carbene resonance normalized to ylide")
    else:
        c2, n3 = t.get("C2_charge"), t.get("N3_charge")
        if c2 != -1 or n3 != 1:
            r.add("MB-TPP-01", "ERROR", "ylide requires C2(-1) and N3(+1)")
        elif c2 + n3 != 0:
            r.add("MB-TPP-01", "ERROR", "thiazolium fragment net charge must be 0")
    if step.get("first_step"):
        if not arrows or not (_site(arrows[0].get("tail")) == "C2"
                              and _site(arrows[0].get("head")) == "ketone_C"):
            r.add("MB-TPP-01", "ERROR", "first arrow must go C2 -> ketone carbonyl C")
    s0, s1 = step.get("cycle_start_smiles"), step.get("cycle_end_smiles")
    if s0 and s1:
        same = same_core_inchikey(s0, s1)
        if same is None:
            same = s0 == s1
        if not same:
            r.add("MB-TPP-01", "ERROR", "TPP not regenerated at cycle end")


def _decarb(step, r, arrows):
    r.chk("MB-DECARB-01")
    if any(a.get("kind") == "half" for a in arrows):
        r.add("MB-DECARB-01", "INFO", "radical decarboxylation skipped")
        return
    brk = [a for a in arrows if {"C_carboxyl", "C_alpha"} <= set(a.get("tail", {}).get("sites", []))
           or _site(a.get("tail")) == "C_carboxyl-C_alpha"]
    if not brk:
        r.add("MB-DECARB-01", "ERROR", "no C(carboxyl)-Calpha bond-breaking arrow")
    elif _site(arrows[-1].get("head")) not in DECARB_SINKS:
        r.add("MB-DECARB-01", "ERROR", "electron sink beta to carboxyl not reached")


def _plp(step, r, arrows, frags):
    r.chk("MB-PLP-01")
    if "PLP" in _text_labels(step):
        r.add("MB-PLP-01", "ERROR", "black-box 'PLP' text used as electron sink")
    if step.get("quinonoid_abbrev"):
        return
    if "C4'=N" not in frags:
        r.add("MB-PLP-01", "ERROR", "external aldimine C4'=N not drawn")
    end = _site(arrows[-1].get("head")) if arrows else ""
    if step.get("elimination_followup") and end == "leaving_group":
        return
    if end != "PLP_N1" or not step.get("n1_protonated"):
        r.add("MB-PLP-01", "ERROR", "electron sink must reach protonated pyridine N1+")


def _atp(step, r):
    r.chk("MB-ATP-01")
    site, bp = step.get("atp_attack"), set(step.get("byproducts", []))
    if site not in ATP_MAP:
        r.add("MB-ATP-01", "ERROR", f"unknown ATP attack site {site!r}")
        return
    req, forb = ATP_MAP[site]
    if any(not (g & bp) for g in req) or (forb & bp):
        r.add("MB-ATP-01", "ERROR", f"byproducts {sorted(bp)} inconsistent with attack at {site}")


def _sam(step, r, arrows, cof):
    role = step.get("cofactor_role", step.get("sam_role_desc", "unknown"))
    if cof in ("SAM", "SE-SAM") and step.get("methyl_transfer") and role == "methyl_donor":
        r.chk("MB-SAM-01")
        if step.get("attack_site") in ("C_gamma_ACC", "aminopropyl"):
            r.add("MB-SAM-01", "INFO", "whitelisted non-methyl site")
        else:
            s = step.get("sam_S", {})
            if s.get("charge") != 1 or s.get("n_C") != 3:
                r.add("MB-SAM-01", "ERROR", "SAM S must be tricoordinate S+")
            if not any(_site(a.get("head")) == "S_CH3_C" for a in arrows):
                r.add("MB-SAM-01", "ERROR", "nucleophile arrow must hit S-CH3 carbon")
            if not any(_site(a.get("tail")) == "C-S" and _site(a.get("head")) == "S" for a in arrows):
                r.add("MB-SAM-01", "ERROR", "concurrent C-S cleavage toward S missing")
            if step.get("sah_S_charge", 0) != 0:
                r.add("MB-SAM-01", "ERROR", "SAH S must be neutral")
    if cof == "SAM" and role in ("electrostatic", "template", "unknown", "pericyclase_scaffold"):
        r.chk("PCY-14")
        if any(_site(a.get("tail")) in ("S-CH3", "C-S") for a in arrows):
            r.add("PCY-14", "ERROR", f"SAM role={role} but S-CH3 arrow drawn")
    for s in step.get("s_nodes", []):
        r.chk("RS-04")
        exp = (1, 3) if s.get("name") in ("SAM", "Se-SAM") else (0, 2)
        if (s.get("charge"), s.get("n_C")) != exp:
            r.add("RS-04", "ERROR", f"{s.get('name')} S/Se expects charge {exp[0]}, {exp[1]} C")
    if step.get("radical_sam") and step.get("sam_bound"):
        r.chk("RS-03")
        f = step.get("fe_chelation", {})
        if not (f.get("N_to_Fe") and f.get("O_to_Fe") and f.get("same_fe") and f.get("ring_size") == 5):
            r.add("RS-03", "ERROR", "SAM must N,O-chelate unique Fe in a 5-membered ring")
        if any(d not in ("Dashed", "Dotted") for d in step.get("s_fe_bond_display", [])):
            r.add("RS-03", "ERROR", "solid S-Fe bond drawn")
    _rs11(step, r)


def _rs11(step, r):
    sr = step.get("sam_role")
    if not sr:
        return
    r.chk("RS-11")
    if sr == "S":
        need = 2 if step.get("enzyme", "").upper() in ("BIOB", "LIPA") else 1
        for p in step.get("products", []):
            if p.get("met", 0) < need or p.get("dadoh", 0) < need or p.get("met") != p.get("dadoh"):
                r.add("RS-11", "ERROR", f"stoichiometric SAM needs Met=dAdoH>={need} per product")
        if step.get("sam_regeneration"):
            r.add("RS-11", "ERROR", "stoichiometric role must not regenerate SAM")
    elif sr == "C":
        for k in ("h_reabstraction", "sam_regeneration", "cycle_closed"):
            if not step.get(k):
                r.add("RS-11", "ERROR", f"catalytic SAM missing {k}")
        if step.get("cluster_final_charge") != 1:
            r.add("RS-11", "ERROR", "cluster must return to +1")


def _b12(step, r, arrows):
    r.chk("MB-B12-01")
    kinds = {a.get("kind", "full") for a in arrows}
    if len(kinds) > 1:
        r.add("MB-B12-01", "ERROR", "half and full arrows mixed in one step")
        return
    mode = step.get("mode")
    if mode == "radical" or step.get("radical"):
        if kinds and kinds != {"half"}:
            r.add("MB-B12-01", "ERROR", "radical step must use fishhooks only")
        if step.get("co_c_homolysis") and sum(1 for a in arrows if _site(a.get("tail")) == "Co-C") != 2:
            r.add("MB-B12-01", "ERROR", "Co-C homolysis needs exactly 2 fishhooks")
        if step.get("unpaired_before") != step.get("unpaired_after"):
            r.add("MB-B12-01", "ERROR", "unpaired electron count not conserved")
    elif mode == "methylcobalamin":
        if kinds and kinds != {"full"}:
            r.add("MB-B12-01", "ERROR", "methyl transfer must use full arrows")
        if not any(_site(a.get("tail")) == "Co(I)" for a in arrows):
            r.add("MB-B12-01", "ERROR", "Co(I) must act as nucleophile")


def check_biosyn_step(step):
    r = R()
    try:
        cof = str(step.get("cofactor", "")).upper().replace("SE-SAM", "SE-SAM")
        cof = {"NAD(P)H": "NAD(P)H"}.get(cof, cof)
        arrows = step.get("arrows", []) or []
        frags = set(step.get("fragments", []))
        _nad(step, r, cof, arrows, frags)
        if cof == "TPP":
            _tpp(step, r, arrows)
        if step.get("decarboxylation"):
            _decarb(step, r, arrows)
        if cof == "PLP":
            _plp(step, r, arrows, frags)
        if cof in ("ATP", "GTP") and "atp_attack" in step:
            _atp(step, r)
        _sam(step, r, arrows, cof)
        if cof in ("B12", "COBALAMIN", "ADOCBL", "MECBL"):
            _b12(step, r, arrows)
        carriers = {str(c).upper() for c in step.get("carriers", [])}
        if carriers & CARRIERS:
            r.chk("WT-THIOESTER-EXPAND")
            if _text_labels(step) & CARRIERS or "C(=O)S" not in frags:
                r.add("WT-THIOESTER-EXPAND", "ERROR", "acyl carrier thioester C(=O)-S- not expanded")
        if cof in ("FAD", "FMN", "FADH2", "FMNH2") and arrows:
            r.chk("WT-FAD-ACTIVE")
            sites = {_site(e) for e in _endpoints(step)} | frags
            if not {"N5", "C4a"} <= sites:
                r.add("WT-FAD-ACTIVE", "ERROR", "isoalloxazine N5/C4a not expanded")
        if step.get("enzymatic", True):
            r.chk("WT-NO-NAKED-PROTON")
            if any(_label(e) in ("H+", "[H+]") for e in _endpoints(step)) or step.get("proton_source") in ("H+", "[H+]"):
                r.add("WT-NO-NAKED-PROTON", "WARN", f"naked H+; use explicit carrier ({CARRIER_BASES})")
    except Exception as ex:  # never crash
        r.add("INTERNAL", "ERROR", f"checker exception: {ex!r}")
    return {"validator": V, "ok": not any(i["severity"] == "ERROR" for i in r.issues),
            "checked_rules": r.checked, "issues": r.issues}


def cdxml_to_step(path):
    """Minimal CDXML reader: arrows (half vs full), text labels, node charges."""
    root = ET.parse(path).getroot()
    arrows, labels = [], []
    for el in root.iter():
        tag = el.tag.split("}")[-1]
        if tag == "arrow" or (tag == "graphic" and el.get("GraphicType") == "Line" and el.get("ArrowType")):
            head = el.get("ArrowheadType", "") + el.get("ArrowheadHead", "") + el.get("ArrowType", "")
            arrows.append({"tail": {}, "head": {}, "kind": "half" if "Half" in head else "full"})
        elif tag == "t":
            labels.append("".join(el.itertext()).strip())
    step = {"arrows": arrows, "h_labels": [], "fragments": [], "cdxml_labels": labels}
    for lb in labels:
        if lb.upper() in NADS | {"TPP", "PLP", "ATP", "SAM", "B12", "FAD", "FMN"}:
            step.setdefault("cofactor", lb.upper())
    return step


def A(t, h, kind="full", **kw):
    d = {"tail": t, "head": h, "kind": kind}
    d.update(kw)
    return d


def B(site, atoms=("C", "H")):
    return {"type": "bond", "atoms": list(atoms), "site": site}


def S(site, label=""):
    return {"type": "atom", "atoms": [], "site": site, "label": label}


def T(label):
    return {"type": "text", "label": label}


def _cases():
    nad_ok = {"cofactor": "NAD+", "hydride_transfer": True, "direction": "oxidation", "fragments": ["nicotinamide"],
              "arrows": [A(B("substrate_CH"), S("C4"))], "c4_h_after": 2, "n1_charge_before": 1, "n1_charge_after": 0}
    nad_red = {"cofactor": "NADPH", "hydride_transfer": True, "direction": "reduction", "fragments": ["nicotinamide"],
               "arrows": [A(B("C4"), S("C=O_C"))]}
    tpp = {"cofactor": "TPP", "tpp": {"C2_charge": -1, "N3_charge": 1}, "first_step": True,
           "arrows": [A(S("C2"), S("ketone_C"))], "cycle_start_smiles": "C", "cycle_end_smiles": "C"}
    dec = {"decarboxylation": True, "arrows": [A(B("C_carboxyl-C_alpha", ("C", "C")), S("C_alpha")),
                                               A(B("C=O"), S("beta_C=O_O"))]}
    plp = {"cofactor": "PLP", "fragments": ["C4'=N"], "n1_protonated": True,
           "arrows": [A(B("Ca-H"), S("Ca")), A(B("ring"), S("PLP_N1"))]}
    sam = {"cofactor": "SAM", "cofactor_role": "methyl_donor", "methyl_transfer": True,
           "sam_S": {"charge": 1, "n_C": 3}, "sah_S_charge": 0,
           "arrows": [A(S("Nu"), S("S_CH3_C")), A(S("C-S"), S("S"))]}
    rs = {"cofactor": "SAM", "cofactor_role": "radical", "radical_sam": True, "sam_bound": True,
          "fe_chelation": {"N_to_Fe": 1, "O_to_Fe": 1, "same_fe": 1, "ring_size": 5}, "s_fe_bond_display": ["Dashed"]}
    b12r = {"cofactor": "B12", "mode": "radical", "co_c_homolysis": True, "unpaired_before": 0, "unpaired_after": 0,
            "arrows": [A(S("Co-C"), S("Co"), "half"), A(S("Co-C"), S("C5'"), "half")]}
    b12m = {"cofactor": "B12", "mode": "methylcobalamin", "arrows": [A(S("Co(I)"), S("CH3"))]}
    pks = {"carriers": ["ACP"], "fragments": ["C(=O)S"], "arrows": [A(S("enolate"), S("C=O_C"))]}
    fad = {"cofactor": "FAD", "arrows": [A(B("C4"), S("N5"))], "fragments": ["C4a"]}
    upd = lambda d, **k: {**d, **k}
    return [
        ("NAD-01 ox pos", nad_ok, "MB-NAD-01", False),
        ("NAD-01 red pos", nad_red, "MB-NAD-01", False),
        ("NAD-01 blackbox neg", upd(nad_ok, fragments=[], arrows=[A(B("x"), T("NADH"))]), "MB-NAD-01", True),
        ("NAD-01 Mo exception", upd(nad_ok, fragments=[], mo_enzyme=True, arrows=[]), "MB-NAD-01", False),
        ("NAD-02 pos byproduct H+", upd(nad_ok, byproducts=["NADH + H+"]), "MB-NAD-02", False),
        ("NAD-02 H atom tail neg", upd(nad_red, arrows=[A({"type": "atom", "atoms": ["H"]}, S("C4"))]), "MB-NAD-02", True),
        ("NAD-02 H+ label neg", upd(nad_ok, h_labels=["H+"]), "MB-NAD-02", True),
        ("TPP pos", tpp, "MB-TPP-01", False),
        ("TPP charge neg", upd(tpp, tpp={"C2_charge": 0, "N3_charge": 1}), "MB-TPP-01", True),
        ("TPP regen neg", upd(tpp, cycle_end_smiles="CC"), "MB-TPP-01", True),
        ("DECARB pos", dec, "MB-DECARB-01", False),
        ("DECARB neg", upd(dec, arrows=dec["arrows"][:1]), "MB-DECARB-01", True),
        ("PLP pos", plp, "MB-PLP-01", False),
        ("PLP neg", upd(plp, n1_protonated=False), "MB-PLP-01", True),
        ("ATP Pa pos", {"cofactor": "ATP", "atp_attack": "P_alpha", "byproducts": ["PPi"]}, "MB-ATP-01", False),
        ("ATP Pg neg", {"cofactor": "ATP", "atp_attack": "P_gamma", "byproducts": ["PPi"]}, "MB-ATP-01", True),
        ("SAM-01 pos", sam, "MB-SAM-01", False),
        ("SAM-01 neg", upd(sam, sam_S={"charge": 0, "n_C": 2}), "MB-SAM-01", True),
        ("PCY-14 pos", {"cofactor": "SAM", "cofactor_role": "electrostatic", "arrows": []}, "PCY-14", False),
        ("PCY-14 neg", {"cofactor": "SAM", "cofactor_role": "template", "arrows": [A(S("S-CH3"), S("C"))]}, "PCY-14", True),
        ("RS-03 pos", rs, "RS-03", False),
        ("RS-03 neg", upd(rs, s_fe_bond_display=["Solid"]), "RS-03", True),
        ("RS-04 pos", {"s_nodes": [{"name": "SAM", "charge": 1, "n_C": 3}, {"name": "Met", "charge": 0, "n_C": 2}]}, "RS-04", False),
        ("RS-04 neg", {"s_nodes": [{"name": "MTA", "charge": 1, "n_C": 3}]}, "RS-04", True),
        ("RS-11 BioB pos", {"sam_role": "S", "enzyme": "BioB", "products": [{"met": 2, "dadoh": 2}]}, "RS-11", False),
        ("RS-11 BioB neg", {"sam_role": "S", "enzyme": "BioB", "products": [{"met": 1, "dadoh": 1}]}, "RS-11", True),
        ("RS-11 C neg", {"sam_role": "C", "h_reabstraction": True, "cluster_final_charge": 1}, "RS-11", True),
        ("B12 radical pos", b12r, "MB-B12-01", False),
        ("B12 MeCbl pos", b12m, "MB-B12-01", False),
        ("B12 mixed neg", upd(b12r, arrows=b12r["arrows"] + [A(S("x"), S("y"))]), "MB-B12-01", True),
        ("THIOESTER pos", pks, "WT-THIOESTER-EXPAND", False),
        ("THIOESTER neg", upd(pks, fragments=[], arrows=[A(S("x"), T("ACP"))]), "WT-THIOESTER-EXPAND", True),
        ("FAD pos", fad, "WT-FAD-ACTIVE", False),
        ("FAD neg", upd(fad, fragments=[]), "WT-FAD-ACTIVE", True),
        ("PROTON pos", {"arrows": [A(S("His"), B("O-H", ("O", "H")))]}, "WT-NO-NAKED-PROTON", False),
        ("PROTON neg", {"arrows": [A(S("C=O", "H+"), S("O"))]}, "WT-NO-NAKED-PROTON", True),
        ("robust bad smiles", upd(nad_ok, smiles="[C:1](F)(F)(F)(F)(F)"), "INTERNAL", False),
    ]


def selftest():
    cases, n = _cases(), 0
    for name, step, rule, expect_fail in cases:
        res = check_biosyn_step(step)
        hit = any(i["rule"] == rule and i["severity"] in ("ERROR", "WARN") for i in res["issues"])
        good = hit == expect_fail
        n += good
        if not good:
            print(f"FAIL {name}: {res['issues']}")
    print(f"{n}/{len(cases)} PASS")
    return 0 if n == len(cases) else 1


def main():
    ap = argparse.ArgumentParser(description="Biosynthetic cofactor mechanism checker")
    ap.add_argument("--input")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    if not a.input:
        ap.error("--input or --selftest required")
    try:
        if a.input.lower().endswith(".cdxml"):
            data = cdxml_to_step(a.input)
        else:
            with open(a.input, encoding="utf-8") as fh:
                data = json.load(fh)
    except Exception as ex:
        print(json.dumps({"validator": V, "ok": False, "checked_rules": [],
                          "issues": [{"rule": "INPUT", "severity": "ERROR", "message": str(ex)}]}, indent=2))
        sys.exit(2)
    steps = data if isinstance(data, list) else data.get("steps", [data])
    out = [check_biosyn_step(s) for s in steps]
    print(json.dumps(out[0] if len(out) == 1 else out, indent=2, ensure_ascii=False))
    sys.exit(0 if all(o["ok"] for o in out) else 1)


if __name__ == "__main__":
    main()
