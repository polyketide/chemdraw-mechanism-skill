#!/usr/bin/env python3
"""stereo_gate — a drawn structure must carry a pinned SMILES and a defined absolute configuration.

AGENT-CONDUCT-SOP rule 7 says a compound mention carries canonical SMILES +
InChIKey. Drawing is where that rule is easiest to break and most expensive to
break: a SMILES missing one `@` renders as a perfectly confident picture of the
WRONG stereoisomer, and nothing downstream -- not the renderer, not the eye, not
a reviewer -- can tell it from the right one. RDKit will happily draw it.

So: every structure that goes into a figure passes through here first.

  * undefined stereocentres are a HARD ERROR by default, listing the atom indices;
  * an exception must be DECLARED BY ATOM INDEX (`allow=[1]`), never by a blanket
    flag. A molecule later edited so that a DIFFERENT centre goes undefined then
    still fails, which a blanket flag would have hidden. (Live case: the author
    ruled that SAM's sulfur stereocentre is not drawn in this review -- that is
    atom 1, declared; any other undefined centre is a bug.)
  * the exact strings are written to a sidecar next to the image, so the figure
    and the identity that produced it never drift apart.
"""
import json, os, sys

_HERE = os.path.dirname(os.path.abspath(__file__))


def _validate(smiles):
    """Standalone pure-RDKit SMILES/CXSMILES validator & InChIKey generator.

    Computes canonical SMILES (preserving CXSMILES enhanced-stereo groups),
    InChIKey (withheld when racemic '&' or relative 'o' groups are present,
    recording `inchikey_drawn_enantiomer` instead), formula, molecular weight,
    and undefined tetrahedral stereocenters by atom index.
    """
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import Descriptors, rdMolDescriptors
        from rdkit.Chem.inchi import MolToInchiKey
        RDLogger.DisableLog("rdApp.*")
    except Exception as e:
        sys.exit(f"ERROR: RDKit unavailable ({e}). Install rdkit in your Python environment.")

    if not smiles or not isinstance(smiles, str):
        return {"valid": False, "note": "empty SMILES"}

    ps = Chem.SmilesParserParams()
    ps.removeHs = True
    mol = Chem.MolFromSmiles(smiles, ps)
    if mol is None:
        return {"valid": False, "note": "RDKit failed to parse SMILES"}

    Chem.AssignStereochemistry(mol, cleanIt=True, force=True, flagPossibleStereoCenters=True)
    # Detect enhanced stereo groups (racemic AND / relative OR; ABS is equivalent to plain pinned stereo)
    enh_groups = []
    for sg in mol.GetStereoGroups():
        st = sg.GetGroupType()
        atoms = sorted(a.GetIdx() for a in sg.GetAtoms())
        if st == Chem.StereoGroupType.STEREO_AND:
            enh_groups.append({"type": "and", "atoms": atoms})
        elif st == Chem.StereoGroupType.STEREO_OR:
            enh_groups.append({"type": "or", "atoms": atoms})

    # Detect undefined tetrahedral stereocenters
    chiral_centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    undef_idx = sorted(idx for idx, tag in chiral_centers if tag == "?")

    # Canonical SMILES (preserve CXSMILES if enhanced stereo groups present)
    if enh_groups:
        can_smi = Chem.MolToCXSmiles(mol, isomericSmiles=True, canonical=True)
    else:
        can_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)

    drawn_ik = MolToInchiKey(mol) or None
    formula = rdMolDescriptors.CalcMolFormula(mol)
    mw = round(float(Descriptors.ExactMolWt(mol)), 4)

    res = {
        "valid": True,
        "canonical_smiles": can_smi,
        "formula": formula,
        "mol_weight": mw,
        "n_stereocentres_undefined": len(undef_idx),
    }
    if undef_idx:
        res["stereo_warning"] = f"Undefined tetrahedral stereocentre(s) at atom idx {undef_idx}"
    if enh_groups:
        res["enhanced_stereo"] = enh_groups
        res["inchikey"] = None
        res["inchikey_drawn_enantiomer"] = drawn_ik
        res["inchikey_note"] = "InChIKey withheld because structure carries racemic/relative enhanced stereo"
    else:
        res["inchikey"] = drawn_ik
    return res


_REAGENT_ANCHOR_SMILES = {
    "dmap": "CN(C)c1ccncc1",
    "4-dmap": "CN(C)c1ccncc1",
    "4-dimethylaminopyridine": "CN(C)c1ccncc1",
    "4-(dimethylamino)pyridine": "CN(C)c1ccncc1",
    "2,6-dimethylmorpholine": "CC1CNCC(C)O1",
    "dmf": "CN(C)C=O",
    "thf": "C1CCOC1",
    "dmso": "CS(C)=O",
    "dcm": "ClCCl",
    "tfa": "O=C(O)C(F)(F)F",
    "et3n": "CCN(CC)CC",
    "boc2o": "CC(C)(C)OC(=O)OC(=O)OC(C)(C)C",
    "pph3": "c1ccc(P(c2ccccc2)c2ccccc2)cc1",
    "pyridine": "c1ccncc1",
    "aspirin": "CC(=O)Oc1ccccc1C(=O)O",
    "l-alanine": "C[C@H](N)C(=O)O",
    "d-alanine": "C[C@@H](N)C(=O)O",
}


def _check_name_match_offline(name, r):
    """Cross-check `name` against `r['inchikey']` using offline anchors + name2smiles cache/NP Atlas."""
    if not name or not isinstance(name, str):
        return None
    import re
    cleaned = re.sub(r"\s*\(\s*\d{1,3}[a-z]?['’]{0,2}\s*\)\s*$", "", name.replace("*", "").strip()).strip()
    if not cleaned or re.fullmatch(r"\d+[a-z]?|[A-Za-z]\d{0,2}", cleaned):
        return None
    if _HERE not in sys.path:
        sys.path.insert(0, _HERE)
    import name2smiles
    norm, _ = name2smiles.normalize_typography(cleaned)
    key = name2smiles.transliterate_greek(norm).casefold()
    ref_smi, src = _REAGENT_ANCHOR_SMILES.get(key), "local_reagent_anchor"
    if ref_smi is None:
        npatlas = os.environ.get("CHEM_NPATLAS_DB")
        if not npatlas:
            cand = os.environ.get("CHEM_NPATLAS_DB", "")
            if os.path.isfile(cand):
                npatlas = cand
        res = name2smiles.Resolver(offline=True, npatlas=npatlas).resolve(norm)
        if res.get("status") == "refused":
            sys.exit(f"INFEASIBLE: name {name!r} is not a single compound ({res.get('reason')})")
        if res.get("status") != "resolved" or not res.get("smiles"):
            return {"status": "unverified_offline", "name": cleaned}
        ref_smi, src = res["smiles"], res.get("source")
    ref = _validate(ref_smi)
    ik_in, ik_ref = r.get("inchikey"), ref.get("inchikey")
    if ik_in and ik_ref:
        if ik_in[:14] != ik_ref[:14]:
            sys.exit(
                f"ERROR: name {name!r} resolves via {src} to {ref.get('formula')} ({ik_ref}), "
                f"which does NOT match SMILES connectivity {r.get('formula')} ({ik_in})."
            )
        p_in, p_ref = ik_in.split("-"), ik_ref.split("-")
        if len(p_in) >= 2 and len(p_ref) >= 2 and p_in[1] != p_ref[1] and "UHFFFAOYSA" not in (p_in[1], p_ref[1]):
            sys.exit(
                f"ERROR: name {name!r} resolves via {src} to stereoisomer {ik_ref}, "
                f"which differs from SMILES stereoisomer {ik_in}."
            )
    return {"status": "matched", "source": src, "expected_inchikey": ik_ref}


def check(smiles, allow=None, name="", allow_enhanced=False, check_name_match=False):
    """-> identity dict. Exits with a specific message if the structure is not pinned.

    `allow_enhanced` (v41): a SMILES carrying a racemic (`|&1:..|`) or relative (`|o1:..|`) stereo
    group is refused unless this is set. The drawing tools here strip the enhanced-stereo marks
    (`cdxml_scheme` writes `ShowAtomEnhancedStereo="no"`), so the picture shows ONE enantiomer with
    nothing saying "rac" or "rel" -- the declaration is the author saying the caption will."""
    allow = sorted(set(allow or []))
    r = _validate(smiles)
    if not r.get("valid"):
        sys.exit(f"ERROR: invalid SMILES for {name or smiles!r}: {r.get('note', '')}")
    if r.get("enhanced_stereo") and not allow_enhanced:
        kinds = ", ".join(f"{'racemic (&)' if g['type'] == 'and' else 'relative (or)'} at atom {g['atoms']}"
                          for g in r["enhanced_stereo"])
        sys.exit(
            f"ERROR: {name or 'structure'} carries enhanced stereo ({kinds}). The drawing shows the "
            f"enantiomer as written, with no 'rac'/'rel' mark, and an InChIKey for it would name one "
            f"absolute configuration that this SMILES does not claim.\n"
            f"  If the absolute configuration is known, give the plain SMILES (drop the |...| part).\n"
            f"  If it really is racemic / relative, declare it (allow_enhanced=True; in a scheme spec "
            f"`\"allow_enhanced\": true` on the cell) and say so in the caption: the identity file then "
            f"records the group and withholds the InChIKey.")
    n = r.get("n_stereocentres_undefined", 0)
    if n:
        warn = r.get("stereo_warning", "")
        idx = []
        import re
        m = re.search(r"atom idx \[([^\]]*)\]", warn)
        if m and m.group(1).strip():
            idx = sorted(int(x) for x in m.group(1).split(","))
        undeclared = [i for i in idx if i not in allow]
        if undeclared or not idx:
            sys.exit(
                f"ERROR: {name or 'structure'} has {n} undefined stereocentre(s) at atom "
                f"{undeclared or idx} — a drawing of it would be a confident picture of an "
                f"unspecified stereoisomer, and nothing downstream can catch that.\n"
                f"  Pin them in the SMILES, or declare them by index if they are deliberately "
                f"not drawn (allow={undeclared or idx}).\n"
                f"  {warn}")
        # declared: allowed, but it goes on the record
        r["undefined_declared"] = idx
    if check_name_match:
        r["name_match"] = _check_name_match_offline(name, r)
    r["input_smiles"] = smiles
    r["name"] = name
    return r


def sidecar(image_path, entries, extra=None):
    """Write <image>.identity.json — what was drawn, as structure codes.

    A figure without this is a picture of a molecule nobody can name exactly."""
    out = os.path.splitext(image_path)[0] + ".identity.json"
    doc = {"image": os.path.basename(image_path),
           "tool": "chemdraw-mechanism-skill / stereo_gate",
           "compounds": [{k: e.get(k) for k in
                          ("name", "input_smiles", "canonical_smiles", "inchikey",
                           "formula", "mol_weight", "undefined_declared")}
                         | {k: e[k] for k in ("enhanced_stereo", "inchikey_drawn_enantiomer", "inchikey_note")
                            if e.get(k)}
                         for e in entries]}
    if extra:
        doc.update(extra)
    with open(out, "w", encoding="utf-8") as f:
        json.dump(doc, f, ensure_ascii=False, indent=2)
    return out



def _reexec_with_rdkit(script=None):
    """Re-run a script under an interpreter that has RDKit, if the current one lacks it.

    🔴 `script` is NOT optional for a caller in another file. `__file__` here is stereo_gate.py, so a
    bare call from another module re-runs THIS file's selftest and prints its OK. Measured
    2026-10-15: `normalize_bond_length.py --selftest` under a bare `python3` (how
    `reference-script-guard.py` runs a selftest) printed `SELFTEST OK — 5/5` and exited 0 — this
    suite, not the caller's, with nothing of the new tool exercised. Callers pass
    `os.path.abspath(__file__)`.

    A committed script's `--selftest` has to actually RUN, whichever python the
    caller or a guard used. Skipping with exit 0 would satisfy the guard while
    testing nothing -- silence is not success. So find a real interpreter instead.
    """
    try:
        import rdkit  # noqa: F401
        return
    except ImportError:
        pass
    import subprocess
    here = os.path.dirname(os.path.abspath(__file__))
    cands = [os.environ.get("CHEM_PY"), sys.executable]
    for c in cands:
        if not c or not os.path.exists(c):
            continue
        probe = subprocess.run([c, "-c", "import rdkit"], capture_output=True)
        if probe.returncode == 0:
            sys.stderr.write(f"[selftest] this interpreter has no RDKit; re-running under {c}\n")
            r = subprocess.run([c, script or os.path.abspath(__file__)] + sys.argv[1:])
            sys.exit(r.returncode)
    sys.exit("ERROR: no interpreter with RDKit found (set $CHEM_PY or install rdkit in the active env). "
             "The selftest cannot run, and reporting OK without running it would be a lie.")

def selftest():
    _reexec_with_rdkit()
    fails, n = [], 0
    import subprocess, tempfile
    # fully pinned -> passes
    n += 1
    try:
        r = check("CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O", name="L-menthol")
        if r["inchikey"] != "NOOLISFMXDJSKH-KXUCPTDWSA-N":
            fails.append(f"1: wrong InChIKey {r['inchikey']}")
    except SystemExit as e:
        fails.append(f"1: a fully pinned structure was rejected: {e}")
    # MUTATION CONTROL: an undefined centre must be REFUSED, in a subprocess
    # because check() exits.
    code = ("import sys; sys.path.insert(0, %r)\n"
            "import stereo_gate; stereo_gate.check('CC(O)C(N)C(=O)O', name='x')\n" % _HERE)
    n += 1
    p = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    if p.returncode == 0:
        fails.append("2: an undefined stereocentre was NOT refused")
    elif "undefined stereocentre" not in (p.stdout + p.stderr):
        fails.append(f"2: refused, but not for the stereo reason: {(p.stdout + p.stderr)[:120]}")
    # a DECLARED exception passes, and is recorded
    n += 1
    try:
        r = check("C[S+](CC[C@H](N)C(=O)[O-])C[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1O",
                  allow=[1], name="SAM (S centre not drawn)")
        if r.get("undefined_declared") != [1]:
            fails.append(f"3: declaration not recorded: {r.get('undefined_declared')}")
    except SystemExit as e:
        fails.append(f"3: a declared exception was rejected: {e}")
    # declaring the WRONG index must still fail -- this is what a blanket flag loses
    n += 1
    code2 = ("import sys; sys.path.insert(0, %r)\n"
             "import stereo_gate; stereo_gate.check("
             "'C[S+](CC[C@H](N)C(=O)[O-])C[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1O',"
             " allow=[99], name='x')\n" % _HERE)
    p2 = subprocess.run([sys.executable, "-c", code2], capture_output=True, text=True)
    if p2.returncode == 0:
        fails.append("4: declaring an unrelated atom index was accepted")
    # sidecar round-trip
    n += 1
    d = tempfile.mkdtemp()
    try:
        e = check("CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O", name="t")
        path = sidecar(os.path.join(d, "fig.png"), [e])
        got = json.load(open(path))
        if got["compounds"][0]["inchikey"] != "NOOLISFMXDJSKH-KXUCPTDWSA-N":
            fails.append("5: sidecar lost the InChIKey")
    finally:
        import shutil; shutil.rmtree(d, ignore_errors=True)
    # v41 -- enhanced stereo. L-alanine, C[C@H](N)C(=O)O, QNAYBMKLOCPYGJ-REOHCLBHSA-N (computed).
    # 6: a racemic and a relative string are REFUSED (subprocess: check() exits)
    for tag, cx in (("racemic", "C[C@H](N)C(=O)O |&1:1|"), ("relative", "C[C@H](N)C(=O)O |o1:1|")):
        n += 1
        code6 = ("import sys; sys.path.insert(0, %r)\n"
                 "import stereo_gate; stereo_gate.check(%r, name='x')\n" % (_HERE, cx))
        p6 = subprocess.run([sys.executable, "-c", code6], capture_output=True, text=True)
        if p6.returncode == 0:
            fails.append(f"6: a {tag} SMILES was NOT refused")
        elif "enhanced stereo" not in (p6.stdout + p6.stderr):
            fails.append(f"6: {tag} refused, but not for the enhanced-stereo reason: {(p6.stdout + p6.stderr)[:120]}")
    # 7: declared -> passes, the group is on record, and NO InChIKey claims one enantiomer
    n += 1
    try:
        r = check("C[C@H](N)C(=O)O |&1:1|", name="rac-alanine", allow_enhanced=True)
        if r.get("inchikey") is not None:
            fails.append(f"7: a racemic string still got an InChIKey: {r.get('inchikey')}")
        if r.get("inchikey_drawn_enantiomer") != "QNAYBMKLOCPYGJ-REOHCLBHSA-N":
            fails.append(f"7: the key of the configuration as written is not kept: {r.get('inchikey_drawn_enantiomer')}")
        if r.get("enhanced_stereo") != [{"type": "and", "atoms": [1]}]:
            fails.append(f"7: group not recorded: {r.get('enhanced_stereo')}")
        if "&1" not in (r.get("canonical_smiles") or ""):
            fails.append(f"7: the canonical string dropped the group: {r.get('canonical_smiles')}")
        d7 = tempfile.mkdtemp()
        try:
            got = json.load(open(sidecar(os.path.join(d7, "f.png"), [r])))["compounds"][0]
            if got.get("inchikey") is not None or got.get("enhanced_stereo") != [{"type": "and", "atoms": [1]}]:
                fails.append(f"7: sidecar does not carry the group / still carries a key: {got}")
        finally:
            import shutil; shutil.rmtree(d7, ignore_errors=True)
    except SystemExit as e:
        fails.append(f"7: a declared racemate was rejected: {e}")
    # 8: positive control -- the plain strings are untouched by any of this
    n += 1
    try:
        r = check("C[C@H](N)C(=O)O", name="L-Ala")
        if r["inchikey"] != "QNAYBMKLOCPYGJ-REOHCLBHSA-N" or r.get("enhanced_stereo") or "|" in r["canonical_smiles"]:
            fails.append(f"8: a plain SMILES changed: {r['inchikey']} {r.get('enhanced_stereo')} {r['canonical_smiles']}")
        r2 = check("C[C@H](N)C(=O)O |a:1|", name="abs group")      # an ABSOLUTE group claims what the key claims
        if r2["inchikey"] != "QNAYBMKLOCPYGJ-REOHCLBHSA-N":
            fails.append(f"8: an absolute stereo group lost its InChIKey: {r2.get('inchikey')}")
    except SystemExit as e:
        fails.append(f"8: a plain / absolute-group SMILES was rejected: {e}")
    # 9 (v53): offline name <-> SMILES mismatch must fail when check_name_match=True
    n += 1
    code9 = ("import sys; sys.path.insert(0, %r)\n"
             "import stereo_gate; stereo_gate.check('CN(C)c1cccnc1', name='DMAP', check_name_match=True)\n" % _HERE)
    p9 = subprocess.run([sys.executable, "-c", code9], capture_output=True, text=True)
    if p9.returncode == 0:
        fails.append("9: 3-DMAP SMILES under name='DMAP' was NOT refused by check_name_match")
    # 10 (v53): positive control -- 4-DMAP passes with check_name_match=True
    n += 1
    try:
        r9 = check("CN(C)c1ccncc1", name="DMAP", check_name_match=True)
        if (r9.get("name_match") or {}).get("status") != "matched":
            fails.append(f"10: valid 4-DMAP name_match status={r9.get('name_match')}")
    except SystemExit as e:
        fails.append(f"10: valid 4-DMAP was rejected: {e}")
    for f in fails:
        print("  [FAIL]", f)
    if fails:
        print(f"SELFTEST FAILED — {len(fails)} of {n}")
        return 1
    print(f"SELFTEST OK — {n}/{n} (incl. 5 mutation controls)")
    return 0


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        sys.exit(selftest())
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--smiles", required=True)
    ap.add_argument("--allow", default="", help="comma-separated atom indices deliberately left undefined")
    ap.add_argument("--name", default="")
    ap.add_argument("--allow-enhanced", dest="allow_enhanced", action="store_true",
                    help="accept a racemic (|&1:..|) or relative (|o1:..|) stereo group; the InChIKey is withheld")
    ap.add_argument("--check-name", dest="check_name", action="store_true",
                    help="v53: cross-check --name against --smiles using offline reagent anchors, cache, and NP Atlas")
    a = ap.parse_args()
    allow = [int(x) for x in a.allow.split(",") if x.strip()]
    r = check(a.smiles, allow=allow, name=a.name, allow_enhanced=a.allow_enhanced, check_name_match=a.check_name)
    print(json.dumps({k: r.get(k) for k in ("name", "canonical_smiles", "inchikey", "formula",
                                            "mol_weight", "undefined_declared", "enhanced_stereo",
                                            "inchikey_drawn_enantiomer", "inchikey_note", "name_match")
                      if k in r or k == "inchikey"},
                     ensure_ascii=False, indent=2))
