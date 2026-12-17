#!/usr/bin/env python3
"""img2smi — image -> SMILES (optical structure recognition), offline.

Wraps the isolated DECIMER worker (its own TensorFlow venv, quarantined from RDKit;
the image never leaves the host). This wrapper runs in the RDKit venv so it can
canonicalize / validate the returned SMILES and optionally re-render it for a
visual round-trip check.

  python img2smi.py --image scan.png
  python img2smi.py --image handdrawn.png --hand-drawn        # scanned/hand-drawn
  python img2smi.py --image scan.png --verify roundtrip.png   # re-render for QC
  python img2smi.py --image scan.png --consensus              # several reads, stereo voted per centre
  python img2smi.py --selftest                                # voting logic, no DECIMER needed

--consensus: if the plain read marks >= 4 stereocentres (--min-centres), the same image is also read by
the hand-drawn model and rotated by 10 degrees, in ONE model load (osr_tta_worker.py). Reads with the
plain read's skeleton vote, centre by centre, on its configuration (2:1 inverts); every centre on which
any read disagrees is DISPUTED (atom-map numbers in `disputed_smiles`, indices in `disputed_atoms`).
Every result also carries `stereo` = marked / unmarked tetrahedral centres. studio.py `read` turns
--consensus on and prints one STEREO CHECK line from these. CONSENSUS_NOTE: what was measured.
"""
import argparse, json, os, subprocess, sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _resolve import resolve
# DECIMER OSR venv + worker: $CHEM_OSR_PY / $CHEM_OSR_WORKER override,
# else <CHEM_SKILL_HOME>/osr/.venv and <CHEM_SKILL_HOME>/osr/run_decimer.py
OSR_PY = resolve("CHEM_OSR_PY", "osr", ".venv", "bin", "python")
WORKER = resolve("CHEM_OSR_WORKER", "osr", "run_decimer.py")
TTA_WORKER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "osr_tta_worker.py")
DEFAULT_VARIANTS = "orig,hand,rot10"   # chosen on the tuning half only; see CONSENSUS_NOTE
DEFAULT_MIN_CENTRES = 4
MIRRORED = {"flipH", "flipV"}
CONSENSUS_NOTE = """\
Measured 2026-12-12 on 190 clean renders of textbook natural products (PubChem SMILES -> PNG), split 95/95
by stereocentre count. Plain reads: 168 exact, 20 right skeleton / wrong stereo, 2 wrong skeleton; 103 of
the 104 plain reads that mark < 4 centres were exact, so the extra reads are taken only at >= 4 (the gate).
Of the 20 stereo errors, 17 were only inverted centres (1-3 among 6-26 in 16; alpha-pinene read as its
enantiomer) and 3 left one centre unmarked (one also had 2 inverted): a wedge COUNT check cannot see an
inversion, a per-centre vote can.
Tuning half (43 gated images, 35 exact): 6 variants (hand, rot+-4, rot+-10, s75) read, 63 subsets x
skeleton rule x margin compared; chosen: hand + rot10, plain read's skeleton kept, invert at 2:1.
  tuning half:   exact 35 -> 37, 0 made wrong; flag caught 8/8 wrong reads, raised on 4/35 right ones.
  held-out half: exact 30 -> 32, 0 made wrong; flag caught 13/13 wrong reads, raised on 6/30 right ones;
                 11 of the 14 wrongly configured centres were among the disputed ones.
  flag = any disputed centre, or an extra read giving another skeleton, or >= 4 centres marked with one
  or more potential centres left unmarked. No unflagged result was wrong in either half (55 results).
  Disclosure: the "another skeleton" term was added AFTER the held-out reads were seen (it never fired on
  the tuning half). The rule fixed on the tuning half alone caught 12/13 held-out wrong reads (missed one
  wrong-skeleton read), with the same 6/30 false alarms.
Not shipped: mirrored and 90/180-degree reads (labels are read as other elements: 13C, Hg, Ga, I);
the token probability of the @/@@ decision (all 12 wrong centres of the tuning half were < 0.9, but so
were 61 right ones). Not measured: scans, photos, hand-drawn input (there the plain read is the
hand-drawn model and 'orig' a variant). The vote fixed 4 of the 21 wrong gated reads; the flag is the gain.
v46 (verifier, same reads): with --hand-drawn a 2:1 vote of the two printed-model reads broke right
hand-drawn reads (86 gated clean renders: 75 -> 70 exact), so there the vote only flags (no inversion). The
"no unflagged result was wrong" above holds for clean RDKit renders: on a ChemDraw render (Daunorubicin) all
three reads gave the same wrong regioisomer, and the skeleton is never voted."""


def _osr_env():
    return {**os.environ, "HF_HUB_OFFLINE": "1", "TRANSFORMERS_OFFLINE": "1", "TF_CPP_MIN_LOG_LEVEL": "3"}


def _check_osr(img):
    if not os.path.exists(img):
        sys.exit(f"ERROR: image not found: {img}")
    if not os.path.exists(OSR_PY):
        sys.exit(f"ERROR: OSR venv not found at {OSR_PY}. Set $CHEM_OSR_PY or "
                 f"$CHEM_SKILL_HOME, or set up DECIMER (see references/offline-toolchain.md).")


def recognize(img, hand_drawn=False):
    _check_osr(img)
    cmd = [OSR_PY, WORKER, img] + (["--hand-drawn"] if hand_drawn else [])
    r = subprocess.run(cmd, capture_output=True, text=True, env=_osr_env(), timeout=600)
    lines = [l for l in r.stdout.strip().splitlines() if l.strip().startswith("{")]
    if not lines:
        sys.exit(f"ERROR: OSR produced no result.\nSTDOUT:\n{r.stdout[-800:]}\n"
                 f"STDERR:\n{r.stderr[-800:]}")
    return json.loads(lines[-1])


def recognize_variants(img, variants, min_centres=0):
    """All reads of one image in one DECIMER load: {"ok", "reads": [{variant, smiles, conf}, ...], "gated"}.
    With min_centres the worker stops after the plain read if it marks fewer tetrahedral centres."""
    _check_osr(img)
    cmd = [OSR_PY, TTA_WORKER, img, "--variants", ",".join(variants)]
    if min_centres:
        cmd += ["--min-centres", str(int(min_centres))]
    r = subprocess.run(cmd, capture_output=True, text=True, env=_osr_env(), timeout=1800)
    lines = [l for l in r.stdout.strip().splitlines() if l.strip().startswith("{")]
    if not lines:
        sys.exit(f"ERROR: OSR (consensus) produced no result.\nSTDOUT:\n{r.stdout[-800:]}\n"
                 f"STDERR:\n{r.stderr[-800:]}")
    return json.loads(lines[-1])


# ----------------------------------------------------------------------------------------------
# voting (RDKit side). Pure functions: the selftest exercises them without DECIMER.
# ----------------------------------------------------------------------------------------------
_TET = None


def _tet():
    global _TET
    if _TET is None:
        from rdkit import Chem
        _TET = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    return _TET


def unmirror(smi):
    """A mirrored drawing reads as the enantiomer: invert every tetrahedral mark (E/Z is unchanged)."""
    return smi.replace("@@", "\x00").replace("@", "@@").replace("\x00", "@")


def _skeleton(m):
    from rdkit import Chem
    c = Chem.Mol(m)
    Chem.RemoveStereochemistry(c)
    return Chem.MolToSmiles(c)


def _parity(a, b):
    pos = {x: k for k, x in enumerate(a)}
    p = [pos[x] for x in b]
    sw = 0
    for k in range(len(p)):
        while p[k] != k:
            t = p[k]
            p[k], p[t] = p[t], p[k]
            sw += 1
    return sw % 2


def _same_config(ref, i, mem, f, inv):
    """Configuration of ref atom i vs its image f[i] in mem: +1 same, -1 opposite, 0 undefined in one.
    Compared by the parity of the neighbour order, so it needs no CIP label (identical constitution)."""
    ar, am = ref.GetAtomWithIdx(i), mem.GetAtomWithIdx(f[i])
    tr, tm = ar.GetChiralTag(), am.GetChiralTag()
    if tr not in _tet() or tm not in _tet():
        return 0
    lr = [b.GetOtherAtomIdx(i) for b in ar.GetBonds()]
    lm = [inv[b.GetOtherAtomIdx(f[i])] for b in am.GetBonds()]
    if sorted(lr) != sorted(lm):
        return 0
    return 1 if (tr == tm) ^ bool(_parity(lr, lm)) else -1


def _centres(m):
    return [a.GetIdx() for a in m.GetAtoms() if a.GetChiralTag() in _tet()]


def stereo_marks(m):
    """(marked, unmarked): tetrahedral stereocentres the read specifies, and potential ones it leaves open
    (RDKit's FindPotentialStereo). Costs no extra read. A read that marks many centres and leaves one open
    has often dropped a wedge; but the drawing may genuinely leave it open, so this is a prompt to look."""
    from rdkit import Chem
    marked = unmarked = 0
    for si in Chem.FindPotentialStereo(Chem.Mol(m)):
        if si.type != Chem.StereoType.Atom_Tetrahedral:
            continue
        if si.specified == Chem.StereoSpecified.Specified:
            marked += 1
        elif si.specified == Chem.StereoSpecified.Unspecified:
            unmarked += 1
    return marked, unmarked


def _best_map(ref, mem, cs, max_matches=2000):
    """Atom map ref -> mem (same constitution). Among symmetry-equivalent maps take the one that agrees
    most with ref, so a swapped pair of equivalent atoms is not counted as a disagreement."""
    best, best_s = None, None
    for f in mem.GetSubstructMatches(ref, useChirality=False, uniquify=False, maxMatches=max_matches):
        inv = {v: k for k, v in enumerate(f)}
        s = sum(_same_config(ref, i, mem, f, inv) for i in cs)
        if best_s is None or s > best_s:
            best, best_s = (f, inv), s
    return best


def vote(reads, min_margin=1):
    """reads: [{variant, smiles}], reads[0] = the plain read. Returns a dict or None if nothing parses.

    1. parse every read (a mirrored variant is un-mirrored first); 2. the skeleton (constitution, stereo
    removed) is the plain read's whenever it parses: the extra reads vote on stereo only, never on the
    constitution (on the tuning half no read changed a skeleton, so a skeleton vote had nothing to gain
    and a wrong one would be a larger error). Only if the plain read does not parse does the skeleton most
    reads give stand in; 3. the reads with that skeleton vote per tetrahedral centre of the reference read:
    a centre is inverted when `opposite - same >= min_margin`; 4. every centre with at least one opposite
    vote is DISPUTED (`disputed_atoms` = its atom indices in the reference read, which is the plain read
    unless `skeleton_changed`). E/Z is not voted (none of the measured errors was E/Z)."""
    from rdkit import Chem
    parsed = []
    for k, rd in enumerate(reads):
        s = rd.get("smiles") or ""
        if rd.get("variant") in MIRRORED:
            s = unmirror(s)
        m = Chem.MolFromSmiles(s) if s else None
        if m is None:
            continue
        parsed.append({"k": k, "variant": rd.get("variant", str(k)), "mol": m, "sk": _skeleton(m)})
    if not parsed:
        return None
    plain = next((p for p in parsed if p["k"] == 0), None)
    if plain is not None:
        sk = plain["sk"]
    else:
        cnt = Counter(p["sk"] for p in parsed)
        top = max(cnt.values())
        sk = next(p["sk"] for p in parsed if cnt[p["sk"]] == top)
    members = [p for p in parsed if p["sk"] == sk]
    ref = plain if (plain is not None and plain["sk"] == sk) else members[0]
    rm = Chem.Mol(ref["mol"])
    cs = _centres(rm)
    votes = {i: [0, 0] for i in cs}
    for p in members:
        if p is ref:
            for i in cs:
                votes[i][0] += 1
            continue
        bm = _best_map(rm, p["mol"], cs)
        if bm is None:
            continue
        f, inv = bm
        for i in cs:
            s = _same_config(rm, i, p["mol"], f, inv)
            if s > 0:
                votes[i][0] += 1
            elif s < 0:
                votes[i][1] += 1
    flipped, disputed = [], []
    for i in cs:
        same, opp = votes[i]
        if opp > 0:
            disputed.append(i)
        if opp - same >= min_margin:
            rm.GetAtomWithIdx(i).InvertChirality()
            flipped.append(i)
    try:
        Chem.SanitizeMol(rm)
        Chem.AssignStereochemistry(rm, cleanIt=True, force=True)
    except Exception:  # noqa: BLE001 - fall back to the reference read, unchanged
        rm, flipped = Chem.Mol(ref["mol"]), []
    tagged = Chem.Mol(rm)
    for n, i in enumerate(disputed, 1):
        tagged.GetAtomWithIdx(i).SetAtomMapNum(n)
    plain_smi = Chem.MolToSmiles(plain["mol"]) if plain is not None else None
    out_smi = Chem.MolToSmiles(rm)
    return {"smiles": out_smi, "plain_smiles": plain_smi, "changed": out_smi != plain_smi,
            "skeleton_changed": plain is None or plain["sk"] != sk,
            "reads": len(reads), "parsed": len(parsed), "agree_skeleton": len(members),
            "other_skeleton": len(parsed) - len(members),
            "variants_agreeing": [p["variant"] for p in members],
            "centres": len(cs), "inverted": len(flipped), "disputed": len(disputed),
            "disputed_atoms": list(disputed),
            "disputed_votes": [{"map": n, "element": rm.GetAtomWithIdx(i).GetSymbol(),
                                "same": votes[i][0], "opposite": votes[i][1],
                                "inverted": i in flipped} for n, i in enumerate(disputed, 1)],
            "disputed_smiles": Chem.MolToSmiles(tagged) if disputed else ""}


def build_result(reads, hand_drawn=False, consensus=False, gated=False, min_centres=0):
    """The JSON object img2smi prints, from the reads (reads[0] = the plain read). Pure: no DECIMER.
    `stereo` = marked/unmarked tetrahedral centres of the reported SMILES (stereo_marks). With consensus,
    `consensus` holds vote()'s result, or {"gated": true, ...} when the plain read marked too few centres
    for the extra reads to be taken."""
    raw = reads[0].get("smiles", "") if reads else ""
    canon, warn, cons = raw, "", None
    try:
        from rdkit import Chem
        m = Chem.MolFromSmiles(raw) if raw else None
        if m is not None:
            canon = Chem.MolToSmiles(m)
        else:
            warn = "RDKit could not parse the recognized SMILES (review manually)"
    except Exception as e:  # noqa: BLE001
        return {"ok": True, "raw_smiles": raw, "canonical_smiles": raw, "hand_drawn": hand_drawn,
                "warning": f"RDKit unavailable ({e})"}
    if consensus:
        if gated:
            cons = {"gated": True, "min_centres": min_centres,
                    "note": f"the plain read marks fewer than {min_centres} tetrahedral centres; no extra reads "
                            f"were taken (measured: such plain reads were exact for 103 of 104 renders, CONSENSUS_NOTE)"}
        else:
            try:
                # v46 (osr verifier): with --hand-drawn the plain read is the hand-drawn model, and the two
                # printed-model reads (orig, rot10) err together: their 2:1 vote broke right hand-drawn reads
                # (86 gated clean renders: 75 -> 70 exact). There the vote only FLAGS disputed centres.
                cons = vote(reads, min_margin=(len(reads) + 1) if hand_drawn else 1)
                if cons is not None and hand_drawn:
                    cons["flag_only"] = True
            except Exception as e:  # noqa: BLE001
                cons = {"error": f"voting failed: {e}"}
            if cons and cons.get("smiles"):
                canon = cons["smiles"]
                if cons.get("skeleton_changed"):
                    warn = ("the plain read did not parse; the SMILES shown is the skeleton most of the extra "
                            "reads gave (review manually)")
    out = {"ok": True, "raw_smiles": raw, "canonical_smiles": canon, "hand_drawn": hand_drawn}
    mc = Chem.MolFromSmiles(canon) if canon else None
    if mc is not None:
        mk, um = stereo_marks(mc)
        out["stereo"] = {"marked": mk, "unmarked": um}
    if consensus:
        out["consensus"] = cons
    if warn:
        out["warning"] = warn
    return out


def _selftest():
    from rdkit import Chem
    ok = []

    def check(name, cond):
        ok.append(bool(cond))
        print(("PASS " if cond else "FAIL ") + name)

    ik = lambda s: Chem.MolToInchiKey(Chem.MolFromSmiles(s))
    # (1) per-centre majority: three reads, each wrong at a DIFFERENT centre of a 3-centre molecule; no read
    # is right, the vote is (the plain read is wrong at centre 1).
    truth = "C[C@H](O)[C@@H](N)[C@H](F)CC"
    r0 = "C[C@@H](O)[C@@H](N)[C@H](F)CC"
    r1 = "C[C@H](O)[C@H](N)[C@H](F)CC"
    r2 = "C[C@H](O)[C@@H](N)[C@@H](F)CC"
    v = vote([{"variant": "orig", "smiles": r0}, {"variant": "a", "smiles": r1}, {"variant": "b", "smiles": r2}])
    check("per-centre vote recovers a stereoisomer no single read gave", ik(v["smiles"]) == ik(truth))
    check("all three centres disputed, one inverted", v["disputed"] == 3 and v["inverted"] == 1)
    # (2) a tie keeps the plain read
    v = vote([{"variant": "orig", "smiles": r0}, {"variant": "a", "smiles": truth}])
    check("1:1 tie keeps the plain read", ik(v["smiles"]) == ik(r0) and v["disputed"] == 1 and v["inverted"] == 0)
    # (3) a mirrored read is un-mirrored before it votes: the mirror image of the truth, read correctly,
    # is the enantiomer; after un-mirroring it must agree with the truth
    ent = unmirror(truth)
    v = vote([{"variant": "orig", "smiles": truth}, {"variant": "flipH", "smiles": ent}])
    check("mirrored read is un-mirrored (no dispute)", v["disputed"] == 0 and ik(v["smiles"]) == ik(truth))
    # (4) the extra reads never change the constitution: two reads of another skeleton outnumber the plain
    # read, but the plain read stands and they do not vote (they are counted in other_skeleton)
    v = vote([{"variant": "orig", "smiles": r0}, {"variant": "a", "smiles": "CCO"}, {"variant": "b", "smiles": "CCO"}])
    check("plain read's skeleton kept against a 2:1 majority of another skeleton",
          not v["skeleton_changed"] and ik(v["smiles"]) == ik(r0) and v["other_skeleton"] == 2 and v["disputed"] == 0)
    # (4b) only when the plain read does not parse does the most frequent skeleton stand in
    v = vote([{"variant": "orig", "smiles": "C1CC"}, {"variant": "a", "smiles": r1}, {"variant": "b", "smiles": r1},
              {"variant": "c", "smiles": "CCO"}])
    check("unparseable plain read: most frequent skeleton stands in", v["skeleton_changed"] and ik(v["smiles"]) == ik(r1))
    # (5) symmetry: meso cis-1,2-dimethylcyclopentane has an atom map (the end-to-end swap) under which
    # both centres look inverted; the same molecule read twice must not be a dispute -- also when the second
    # read writes it in another atom order (v46, osr verifier: a 'first match only' _best_map passed before)
    meso = "C[C@@H]1CCC[C@@H]1C"
    mm = Chem.MolFromSmiles(meso)
    swaps = [f for f in mm.GetSubstructMatches(mm, useChirality=False, uniquify=False)
             if sum(_same_config(mm, i, mm, f, {x: k for k, x in enumerate(f)}) for i in _centres(mm)) < 0]
    v = vote([{"variant": "orig", "smiles": meso}, {"variant": "x", "smiles": meso}])
    v2 = vote([{"variant": "orig", "smiles": "C[C@H]1CCC[C@H]1C"}, {"variant": "x", "smiles": meso}])
    check("meso: a swapped atom map exists but is not counted as a dispute (same order and reordered read)",
          swaps and v["disputed"] == 0 and v2["disputed"] == 0)
    # (6) unparseable reads are skipped, not fatal; nothing parseable -> None
    v = vote([{"variant": "orig", "smiles": "C1CC"}, {"variant": "a", "smiles": truth}])
    check("unparseable plain read: the parseable one stands", v is not None and ik(v["smiles"]) == ik(truth))
    check("nothing parseable -> None", vote([{"variant": "orig", "smiles": "(("}]) is None)
    # (7) disputed centres are tagged with atom-map numbers in the output
    v = vote([{"variant": "orig", "smiles": r0}, {"variant": "a", "smiles": r1}, {"variant": "b", "smiles": r2}])
    tagged = Chem.MolFromSmiles(v["disputed_smiles"])
    check("disputed_smiles carries 3 atom maps", sum(1 for x in tagged.GetAtoms() if x.GetAtomMapNum()) == 3)
    # (8) the measured case: the plain read is wrong at ONE centre and both extra reads agree on the truth;
    # that centre (atom 1 of the plain read) is the only one disputed, and it is inverted (2:1)
    v = vote([{"variant": "orig", "smiles": r0}, {"variant": "hand", "smiles": truth},
              {"variant": "rot10", "smiles": truth}])
    check("one wrong centre: disputed_atoms == [1], inverted, result is the truth",
          v["disputed_atoms"] == [1] and v["inverted"] == 1 and ik(v["smiles"]) == ik(truth))
    # (9) stereo_marks counts marked and open tetrahedral centres
    check("stereo_marks: one marked, one left open",
          stereo_marks(Chem.MolFromSmiles("C[C@H](O)C(N)CC")) == (1, 1))
    check("stereo_marks: none in ethanol", stereo_marks(Chem.MolFromSmiles("CCO")) == (0, 0))
    # (10) the worker's gate counts '@' atoms on the SMILES text (it has no RDKit)
    from osr_tta_worker import marked_centres
    check("worker gate: 3 marked atoms in r0, 0 in an ammonium",
          marked_centres(r0) == 3 and marked_centres("[NH4+].[Cl-]") == 0 and marked_centres("") == 0)
    # (11) build_result: gated, voted, and plain paths
    o = build_result([{"variant": "orig", "smiles": "OCC"}], consensus=True, gated=True, min_centres=4)
    check("build_result gated: plain read kept, consensus says gated",
          o["canonical_smiles"] == "CCO" and o["consensus"]["gated"] and o["stereo"] == {"marked": 0, "unmarked": 0})
    o = build_result([{"variant": "orig", "smiles": r0}, {"variant": "hand", "smiles": truth},
                      {"variant": "rot10", "smiles": truth}], consensus=True)
    check("build_result voted: canonical is the voted SMILES, raw is the plain read",
          ik(o["canonical_smiles"]) == ik(truth) and o["raw_smiles"] == r0 and o["consensus"]["disputed"] == 1
          and o["stereo"]["marked"] == 3)
    o = build_result([{"variant": "orig", "smiles": "C1CC"}])
    check("build_result plain: unparseable read kept raw with a warning",
          o["canonical_smiles"] == "C1CC" and "warning" in o and "consensus" not in o)
    # v46 (osr verifier): with --hand-drawn the vote flags but never inverts (the plain read is the hand-drawn
    # model); [control] the same reads without --hand-drawn invert by 2:1
    rh = [{"variant": "hand", "smiles": r0}, {"variant": "orig", "smiles": truth}, {"variant": "rot10", "smiles": truth}]
    oh, oo = build_result(rh, True, consensus=True), build_result(rh, False, consensus=True)
    check("build_result --hand-drawn: disputed centre flagged, NOT inverted; without it, inverted [control]",
          ik(oh["canonical_smiles"]) == ik(r0) and oh["consensus"]["disputed"] == 1 and oh["consensus"]["inverted"] == 0
          and oh["consensus"].get("flag_only") and ik(oo["canonical_smiles"]) == ik(truth))
    # (12) the real worker, run against a stub DECIMER module (no TensorFlow, no model): the gate stops after
    # the plain read when it marks too few centres, and takes every variant otherwise
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        os.makedirs(os.path.join(td, "DECIMER"))
        with open(os.path.join(td, "DECIMER", "__init__.py"), "w") as fh:
            fh.write("import os\ndef predict_SMILES(arr, confidence=False, hand_drawn=False):\n"
                     "    s = os.environ['STUB_SMILES']\n"
                     "    return (s, [(c, 0.9) for c in s]) if confidence else s\n")
        png = os.path.join(td, "x.png")
        try:
            from PIL import Image
            Image.new("RGB", (40, 30), (255, 255, 255)).save(png)
        except Exception as e:  # noqa: BLE001
            png = None
            check(f"worker stub test needs PIL ({e})", False)
        if png:
            def worker(smi, mc):
                env = {**os.environ, "PYTHONPATH": td, "STUB_SMILES": smi}
                r = subprocess.run([sys.executable, TTA_WORKER, png, "--variants", "orig,hand,rot10",
                                    "--min-centres", str(mc)], capture_output=True, text=True, env=env, timeout=120)
                ln = [x for x in r.stdout.splitlines() if x.startswith("{")]
                return json.loads(ln[-1]) if ln else {"ok": False, "error": r.stderr[-300:]}
            g = worker("C[C@H](O)CC", 4)
            check("worker: 1 marked centre < 4 -> gated, plain read only",
                  g.get("ok") and g.get("gated") is True and [x["variant"] for x in g["reads"]] == ["orig"])
            g = worker(r0, 3)
            check("worker: 3 marked centres >= 3 -> all three variants read",
                  g.get("ok") and g.get("gated") is False and [x["variant"] for x in g["reads"]] == ["orig", "hand", "rot10"])
    n = sum(ok)
    print(f"img2smi selftest: {n}/{len(ok)} passed")
    return 0 if n == len(ok) else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--image")
    ap.add_argument("--hand-drawn", action="store_true",
                    help="use DECIMER hand-drawn model (scanned/hand-drawn input)")
    ap.add_argument("--verify", help="re-render recognized SMILES to this PNG for QC")
    ap.add_argument("--consensus", action="store_true",
                    help="also read the image with the hand-drawn model and rotated by 10 degrees (one model "
                         "load) and vote the stereo per centre; reports the disputed centres (CONSENSUS_NOTE)")
    ap.add_argument("--variants", default=DEFAULT_VARIANTS,
                    help=f"comma list for --consensus (first is the plain read); default {DEFAULT_VARIANTS}")
    ap.add_argument("--min-centres", type=int, default=DEFAULT_MIN_CENTRES,
                    help="--consensus takes the extra reads only if the plain read marks at least this many "
                         f"tetrahedral centres (0 = always); default {DEFAULT_MIN_CENTRES}")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(_selftest())
    if not a.image:
        ap.error("--image is required")

    if a.consensus:
        variants = [v for v in a.variants.split(",") if v]
        if a.hand_drawn:   # the plain read is the hand-drawn model; 'orig' (printed model) becomes a variant
            variants = ["hand"] + [v for v in variants if v != "hand"]
        res = recognize_variants(a.image, variants, a.min_centres)
        if not res.get("ok"):
            print(json.dumps(res))
            sys.exit(f"OSR failed: {res.get('error')}")
        out = build_result(res["reads"], a.hand_drawn, consensus=True, gated=res.get("gated", False),
                           min_centres=a.min_centres)
    else:
        res = recognize(a.image, a.hand_drawn)
        if not res.get("ok"):
            print(json.dumps(res))
            sys.exit(f"OSR failed: {res.get('error')}")
        out = build_result([{"variant": "hand" if a.hand_drawn else "orig", "smiles": res["smiles"]}],
                           a.hand_drawn)
    canon = out["canonical_smiles"]
    print(json.dumps(out, ensure_ascii=False))

    if a.verify and canon:
        here = os.path.dirname(os.path.abspath(__file__))
        rr = subprocess.run([sys.executable, os.path.join(here, "smi2img.py"),
                             "--smiles", canon, "--legend", "OSR round-trip",
                             "--out", a.verify], capture_output=True, text=True)
        sys.stderr.write(rr.stdout + rr.stderr)


if __name__ == "__main__":
    main()
