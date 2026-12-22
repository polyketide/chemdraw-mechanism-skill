#!/usr/bin/env python3
"""cascade_consistency_checker.py (P1-8) - cross-step reaction-cascade consistency validator.
MIT License. Clean-room. Stdlib-only; RDKit optional (used if importable)."""
import sys, re, json, math, argparse
try:
    from rdkit import Chem  # optional
except Exception:
    Chem = None

STRONG_BASES = ["t-BuOK", "LDA", "NaH", "BuLi", "RO-", "OH-", "NR2-", "RLi", "RMgBr"]
STRONG_ACIDS = ["H2SO4", "HCl", "TsOH", "TFA", "BF3", "H3O+"]
EXC = {"exception_gas_phase", "exception_bridged_nonclassical"}

def _issue(code, msg, step=None, sev="error"):
    return {"code": code, "message": msg, "step": step, "severity": sev}

def _has(tok, text):
    return re.search(r"(?<![A-Za-z0-9])" + re.escape(tok) + r"(?![A-Za-z0-9+\-])", text) is not None

def _step_text(st):
    parts = []
    for k in ("reagents", "conditions", "species"):
        v = st.get(k, [])
        parts.extend(v if isinstance(v, list) else [str(v)])
    return " ".join(map(str, parts))

# ---------- carbocations ----------
_CAT = re.compile(r"\[([^\]]*?)\+\]")

def _classify_regex(smi):
    """Return list of (code,msg) for bad cations via bracket-atom heuristic."""
    out = []
    for m in _CAT.finditer(smi):
        body = m.group(1)
        if body in ("CH3", "CH3+"):
            out.append(("CH3-CAT-METHYL", "methyl cation"))
            continue
        if body.startswith("c"):
            out.append(("CH3-CAT-VINYL-ARYL", "aryl cation")); continue
        if not body.startswith("C") or body.startswith(("Cl", "Ca", "Cu", "Co", "Cr", "Cs")):
            continue
        hm = re.match(r"C(H(\d?))?", body)
        nh = 0 if not hm.group(1) else int(hm.group(2) or 1)
        s, e = m.start(), m.end()
        before, after = smi[:s], smi[e:]
        if before.endswith("=") or after.startswith("=") or after.startswith("#") or before.endswith("#"):
            out.append(("CH3-CAT-VINYL-ARYL", "vinyl cation")); continue
        if nh == 3 and (before == "" or after == ""):
            if smi == m.group(0):
                out.append(("CH3-CAT-METHYL", "methyl cation")); continue
        if nh == 2:
            nb = (before[-1:] if before else "") + (after[:1] if after else "")
            stabil = re.search(r"(C=C|c\d*|O|N|S)$", before) or re.match(r"^(C=C|c\d*|O|N|S|\(c)", after)
            if not stabil:
                out.append(("CH3-CAT-PRIMARY", "unstabilized primary alkyl cation"))
    return out

def _classify_rdkit(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    out = []
    for a in mol.GetAtoms():
        if a.GetSymbol() != "C" or a.GetFormalCharge() != 1:
            continue
        heavy = [n for n in a.GetNeighbors()]
        if a.GetIsAromatic() or any(b.GetBondTypeAsDouble() >= 2 for b in a.GetBonds()):
            out.append(("CH3-CAT-VINYL-ARYL", "vinyl/aryl cation")); continue
        if not heavy:
            out.append(("CH3-CAT-METHYL", "methyl cation")); continue
        if len(heavy) == 1:
            n = heavy[0]
            stab = n.GetSymbol() in ("O", "N", "S") or n.GetIsAromatic() or any(
                b.GetBondTypeAsDouble() >= 2 for b in n.GetBonds())
            if not stab:
                out.append(("CH3-CAT-PRIMARY", "unstabilized primary alkyl cation"))
    return out

def check_carbocations(smiles_list, flags=None):
    flags = set(flags or [])
    if flags & EXC:
        return []
    res = []
    for i, smi in enumerate(smiles_list or []):
        found = _classify_rdkit(smi) if Chem is not None else None
        if found is None:
            found = _classify_regex(smi)
        for code, msg in found:
            res.append(_issue(code, "%s in %s" % (msg, smi), i))
    return res

# ---------- pericyclic arrows ----------
def _cent(pts):
    n = float(len(pts))
    return (sum(p[0] for p in pts) / n, sum(p[1] for p in pts) / n)

def check_pericyclic_arrows(arrows, ring_pts):
    if not arrows or not ring_pts:
        return [_issue("PCY-GEOM-DIR", "no arrows or ring points")]
    cx, cy = _cent(ring_pts)
    issues, signs = [], []
    for i, a in enumerate(arrows):
        tx, ty = a["tail_pt"]; hx, hy = a["head_pt"]
        cr = (tx - cx) * (hy - cy) - (ty - cy) * (hx - cx)
        s = 1 if cr > 0 else (-1 if cr < 0 else 0)
        signs.append(s)
        # bow side: chord normal pointing left of tail->head has sign +1 per bow_sign convention
        dx, dy = hx - tx, hy - ty
        nx, ny = -dy, dx  # left normal
        mx, my = (tx + hx) / 2.0, (ty + hy) / 2.0
        inward = 1 if (nx * (cx - mx) + ny * (cy - my)) > 0 else -1
        if a.get("bow_sign", 0) != inward:
            issues.append(_issue("PCY-GEOM-INSIDE", "arrow %d bows away from ring interior" % i, i))
    if 0 in signs or len(set(signs)) > 1:
        issues.append(_issue("PCY-GEOM-DIR", "arrows lack uniform CW/CCW sense: %s" % signs))
    return issues

# ---------- mass / charge ----------
def _formula(f):
    c = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", f or ""):
        c[el] = c.get(el, 0) + int(n or 1)
    return c

def _counts(st):
    if "atoms" in st: return dict(st["atoms"])
    if "formula" in st: return _formula(st["formula"])
    return None

def _balance(steps):
    out, prev = [], None
    for i, st in enumerate(steps):
        cur = _counts(st)
        ch = st.get("net_charge")
        if prev is not None:
            pc, pch, pst = prev
            add = _formula(st.get("added", "")) if isinstance(st.get("added", ""), str) else dict(st.get("added", {}))
            rem = _formula(st.get("removed", "")) if isinstance(st.get("removed", ""), str) else dict(st.get("removed", {}))
            if cur is not None and pc is not None:
                exp = dict(pc)
                for k, v in add.items(): exp[k] = exp.get(k, 0) + v
                for k, v in rem.items(): exp[k] = exp.get(k, 0) - v
                exp = {k: v for k, v in exp.items() if v}
                cc = {k: v for k, v in cur.items() if v}
                if exp != cc:
                    out.append(_issue("MASS-DELTA", "atom imbalance step %d: expected %s got %s" % (i, exp, cc), i))
            if ch is not None and pch is not None:
                exp_ch = pch + st.get("charge_added", 0)
                if ch != exp_ch:
                    out.append(_issue("CHARGE-DELTA", "charge %s != expected %s at step %d" % (ch, exp_ch, i), i))
        prev = (cur, ch, st)
    return out

# ---------- cascade ----------
def check_cascade(spec):
    issues = []
    medium = (spec.get("medium") or "").lower()
    steps = spec.get("steps", [])
    gflags = set(spec.get("flags", []))
    for i, st in enumerate(steps):
        txt = _step_text(st)
        smis = st.get("smiles", [])
        if medium == "acidic":
            for b in STRONG_BASES:
                if _has(b, txt):
                    issues.append(_issue("CHEM-AB-CONFLICT", "strong base %s in acidic cascade" % b, i))
        elif medium == "basic":
            for a in STRONG_ACIDS:
                if _has(a, txt):
                    issues.append(_issue("CHEM-AB-CONFLICT", "strong acid %s in basic cascade" % a, i))
            if st.get("carbocation") or any(_CAT.search(s) and re.search(r"\[C[^\]]*\+\]", s) for s in smis):
                issues.append(_issue("CHEM-AB-CONFLICT", "bare carbocation in basic cascade", i))
        for c in check_carbocations(smis, gflags | set(st.get("flags", []))):
            c["step"] = i; issues.append(c)
        if st.get("arrows"):
            for c in check_pericyclic_arrows(st["arrows"], st.get("ring_pts", [])):
                c["step"] = i; issues.append(c)
    issues += _balance(steps)
    return {"ok": not issues, "issues": issues, "n_steps": len(steps)}

# ---------- selftest ----------
def _ring(n=6, r=1.0):
    return [(r * math.cos(2 * math.pi * k / n), r * math.sin(2 * math.pi * k / n)) for k in range(n)]

def _arrows(ccw=True, bow=None):
    p = _ring(); idx = [0, 2, 4] if ccw else [4, 2, 0]
    out = []
    for k in idx:
        t = p[k]; h = p[(k + 1) % 6] if ccw else p[(k - 1) % 6]
        dx, dy = h[0] - t[0], h[1] - t[1]; mx, my = (t[0] + h[0]) / 2, (t[1] + h[1]) / 2
        inward = 1 if (-dy * (0 - mx) + dx * (0 - my)) > 0 else -1
        out.append({"tail_pt": t, "head_pt": h, "bow_sign": inward if bow is None else bow * inward})
    return out

def _codes(r):
    return {i["code"] for i in (r["issues"] if isinstance(r, dict) else r)}

def selftest():
    T = []
    def t(name, cond): T.append((name, bool(cond)))
    t("AB acidic pass", check_cascade({"medium": "acidic", "steps": [{"reagents": ["H2SO4"]}]})["ok"])
    t("AB acidic LDA fail", "CHEM-AB-CONFLICT" in _codes(check_cascade({"medium": "acidic", "steps": [{"reagents": ["LDA"]}]})))
    t("AB basic pass", check_cascade({"medium": "basic", "steps": [{"reagents": ["t-BuOK"]}]})["ok"])
    t("AB basic TFA fail", "CHEM-AB-CONFLICT" in _codes(check_cascade({"medium": "basic", "steps": [{"reagents": ["TFA"]}]})))
    t("AB basic cation fail", "CHEM-AB-CONFLICT" in _codes(check_cascade({"medium": "basic", "steps": [{"smiles": ["C[C+](C)C"]}]})))
    t("tert cation pass", check_carbocations(["C[C+](C)C"]) == [])
    t("methyl fail", "CH3-CAT-METHYL" in _codes(check_carbocations(["[CH3+]"])))
    t("primary fail", "CH3-CAT-PRIMARY" in _codes(check_carbocations(["CC[CH2+]"])))
    t("benzyl pass", check_carbocations(["c1ccccc1[CH2+]"]) == [])
    t("vinyl fail", "CH3-CAT-VINYL-ARYL" in _codes(check_carbocations(["C=[CH+]"])))
    t("aryl fail", "CH3-CAT-VINYL-ARYL" in _codes(check_carbocations(["c1cc[c+]cc1"])))
    t("exception pass", check_carbocations(["[CH3+]"], ["exception_gas_phase"]) == [])
    t("pcy ccw pass", check_pericyclic_arrows(_arrows(True), _ring()) == [])
    t("pcy cw pass", check_pericyclic_arrows(_arrows(False), _ring()) == [])
    mix = _arrows(True); mix[1] = _arrows(False)[1]
    t("pcy dir fail", "PCY-GEOM-DIR" in _codes(check_pericyclic_arrows(mix, _ring())))
    t("pcy inside fail", "PCY-GEOM-INSIDE" in _codes(check_pericyclic_arrows(_arrows(True, -1), _ring())))
    good = {"steps": [{"formula": "C2H5Br", "net_charge": 0},
                      {"formula": "C2H5", "removed": "Br", "net_charge": 1, "charge_added": 1}]}
    t("mass pass", check_cascade(good)["ok"])
    bad = {"steps": [{"formula": "C2H5Br", "net_charge": 0}, {"formula": "C2H4", "net_charge": 0}]}
    t("mass fail", "MASS-DELTA" in _codes(check_cascade(bad)))
    badc = {"steps": [{"atoms": {"C": 1}, "net_charge": 0}, {"atoms": {"C": 1}, "net_charge": 1}]}
    t("charge fail", "CHARGE-DELTA" in _codes(check_cascade(badc)))
    t("cascade arrows integrated", check_cascade({"steps": [{"arrows": _arrows(True), "ring_pts": _ring()}]})["ok"])
    n = sum(ok for _, ok in T)
    for name, ok in T:
        print(("PASS " if ok else "FAIL ") + name)
    print("CASCADE_CONSISTENCY_CHECKER SELFTEST: %d/%d PASS" % (n, len(T)))
    return 0 if n == len(T) else 1

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--spec", help="JSON spec file")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        return selftest()
    if a.spec:
        with open(a.spec) as f:
            r = check_cascade(json.load(f))
        print(json.dumps(r, indent=2))
        return 0 if r["ok"] else 2
    ap.print_help(); return 1

if __name__ == "__main__":
    sys.exit(main())
