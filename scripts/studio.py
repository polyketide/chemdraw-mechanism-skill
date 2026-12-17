#!/usr/bin/env python3
"""studio — ONE deterministic front door for chem-structure-studio.

Low-tier-executable router: a cheap model (Haiku/Sonnet) only (1) matches the user's
intent to a command verb, (2) fills schema-validated slots via FLAT repeatable flags
(never hand-authors JSON), (3) reads back the SELF-VERIFY line. No flag reasoning, no
open-ended judgment. Shells into the six underlying scripts with the same interpreter.

  python studio.py list                      # prints the decision table (self-describing)
  python studio.py draw --smiles "CCO" --out a.png [--legend X] [--svg] [--atom-index]
  python studio.py draw --grid "CCO;CCN" --legends "A;B" --out g.png
  python studio.py read --image scan.png --out rec [--hand-drawn] [--no-consensus]  # OSR + trust check
  python studio.py model3d --smiles "C[C@@H](O)CC" --out m --png
  python studio.py scheme --rxn "CC(=O)O.CCO>[H+]>CC(=O)OCC" --out r.png
  python studio.py scheme --steps "smiles=CCO;label=A || reagents=PCC;conditions=DCM || smiles=CC=O;label=B" --out route.png
  python studio.py scheme --rows --align --title "Stereodivergence" \\
        --row "smiles=...;number=1;size=substrate || above=EnzymeA;below=-H2O || smiles=...;number=3;caption=(cis);size=product" \\
        --row "smiles=...;number=2;size=substrate || above=VioH;below=-MTA || smiles=...;number=4;caption=(trans);size=product" --out scheme.png
  python studio.py mechanism --smiles "CC(=O)OC" --title "B: addition" \\
        --arrow "from=atom:3,to=bond:1-3,kind=2e,bow=42,color=red" \\
        --arrow "from=bond:1-2,to=atom:2,kind=2e,bow=42,color=blue" --out step.png
  python studio.py concept --title "pathway" --layout hierarchical \\
        --node "id=A;label=alpha-LeA;group=substrate" --node "id=B;label=JA;group=hormone" \\
        --edge "src=A;dst=B;label=LOX/AOS/AOC" --out c.png
  python studio.py rasterize --in figure.emf --out figure.png   # EMF/WMF metafile -> PNG (local)
"""
import argparse, json, os, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable  # inherit the venv interpreter

DECISION_TABLE = [
    ("draw (single)", "draw --smiles \"<SMILES>\" --out x.png [--legend L]", "one valid SMILES + --out(.png/.svg)"),
    ("REAL ChemDraw render (ACS 1996)", "chemdraw --smiles \"<SMILES>\" --out x.png [--format PDF] [--keep-cdxml y.cdxml]", "macOS + ChemDraw INSTALLED AND LICENSED; drives it over AppleScript, so the output IS ChemDraw's. `chemdraw --check` reports availability"),
    ("draw (grid)", "draw --grid \"s1;s2;s3\" --legends \"A;B;C\" --out g.png", "';'-SMILES; legends plural for grid"),
    ("read image -> SMILES", "read --image <path> --out stem [--hand-drawn] [--no-consensus]", "existing image; --hand-drawn for scans; with >= 4 stereocentres two extra reads vote the stereo and a STEREO CHECK line names the centres to compare"),
    ("3D / stereochemistry", "model3d --smiles \"<SMILES>\" --out stem --png", "SMILES with @/@@ wedges; --out is a STEM"),
    ("single reaction", "scheme --rxn \"R1.R2>agents>P\" --out r.png", "reaction SMILES, exactly two '>'"),
    ("synthesis route", "scheme --steps \"smiles=A;label=A || reagents=r;conditions=c || smiles=C\" --out route.png", "cells '||'-sep, ALTERNATE mol|arrow|mol"),
    ("stereodivergence / stacked rows", "scheme --rows --row \"smiles=A;number=1;size=substrate || above=Enz;below=-X || smiles=B;number=2;size=product\" [--align] [--panel A] --out fig.png", "parallel/stacked reactions; enzyme ABOVE & side-product BELOW arrow; bold numbers; per-class size norm"),
    ("electron-pushing mechanism (1 step)", "mechanism --smiles \"<SMILES>\" --title T --arrow \"from=atom:i,to=bond:i-j,kind=2e\" ... --out s.png", "run draw --atom-index first; 2e/1e"),
    ("full mechanism CASCADE (circled-charge style)", "cascade --spec cascade.json --out mech.png [--overlay] [--style circled] [--panels-dir D]", "JSON: steps[] of structure(arrows) | {arrow,reagents,conditions}; + legend[]; ChemDraw route by default; --panels-dir reuses panels drawn before"),
    ("concept map / 概念图", "concept --node \"id=..;label=..;group=..\" --edge \"src=..;dst=..;label=..\" --out c.png", "repeatable --node/--edge"),
    ("drawing file -> PNG (rasterize)", "rasterize --in fig.{emf,cdxml} --out fig.png [--scale 2.0]", "EMF/WMF → builtin parser (APPROXIMATE); CDXML/CDX/MOL/RXN/SDF → Indigo (ChemDraw-style, layout preserved)"),
    ("ChemDraw-style reaction + CDXML", "scheme --rxn \"A.B>>C\" --engine indigo --cdxml r.cdxml --out r.png", "Indigo render; CDXML opens in ChemDraw; pipeline SMILES→CDXML→PNG"),
    ("net charge–pH / pKa / pI", "charge --smiles \"<SMILES>\" [--at 7.0,7.4] [--engine auto(=A only)|dimorphite|protonify|all] [--out stem]", "ROUTES to optional external charge_vs_ph script ($CHARGE_VS_PH_SCRIPT); fails loud if unset"),
    ("probe vocabularies (offline)", "probe --abbrev [KEY] | --name \"<NAME>\" | --preset [NAME]", "v53: inspect 66 abbreviation keys, offline name anchors/NP Atlas, or acs1996/slide/print75 presets"),
]


def run(script, args):
    cmd = [PY, os.path.join(HERE, script)] + args
    r = subprocess.run(cmd, capture_output=True, text=True)
    sys.stdout.write(r.stdout)
    # v1.1.1: the child's stderr is passed on ALWAYS. Before, it was shown only when the child failed, and every
    # WARNING of a run that exited 0 was dropped (measured on a bridged dimer through `studio.py chemdraw`: four
    # warnings printed by chemdraw_render.py, among them ChemDraw reading another stereoisomer, never reached the
    # caller).
    sys.stderr.write(r.stderr)
    if r.returncode != 0:
        sys.exit(f"[studio] {script} failed (exit {r.returncode})")
    return r


def kv(cell, sep=";"):
    out = {}
    for part in cell.split(sep):
        part = part.strip()
        if not part or "=" not in part:
            continue
        k, v = part.split("=", 1)
        out[k.strip()] = v.strip()
    return out


def parse_endpoint(tok):
    """'atom:3' -> {'atom':3}; 'bond:1-2' -> {'bond':[1,2]}"""
    kind, val = tok.split(":", 1)
    if kind == "atom":
        return {"atom": int(val)}
    if kind == "bond":
        i, j = val.split("-")
        return {"bond": [int(i), int(j)]}
    sys.exit(f"[studio] bad endpoint '{tok}' (use atom:i or bond:i-j)")


def selfverify(path):
    print(f"SELF-VERIFY: Read {path} and confirm connectivity/stereochemistry before delivering.")


def cmd_draw(rest):
    selfverify_out = None
    for i, a in enumerate(rest):
        if a == "--out" and i + 1 < len(rest):
            selfverify_out = rest[i + 1]
    run("smi2img.py", rest)
    if selfverify_out:
        selfverify(selfverify_out)


def cmd_charge(rest):
    """Net charge–pH / pKa / pI, by ROUTING to an optional external charge_vs_ph script ($CHARGE_VS_PH_SCRIPT)
    (single source of truth: engine A Dimorphite by default; engine B Uni-pKa only with --engine protonify|all). This
    skill does NOT duplicate the pKa/charge logic. Fails LOUD if that tool is unreachable, so the
    skill stays portable. All flags pass straight through (--smiles/--ph/--at/--engine/--out …)."""
    script = os.environ.get("CHARGE_VS_PH_SCRIPT")
    if not script:
        d = HERE
        for _ in range(8):
            cand = os.path.join(d, "scripts", "charge-vs-ph", "charge_vs_ph.py")
            if os.path.isfile(cand):
                script = cand
                break
            d = os.path.dirname(d)
    if not script or not os.path.isfile(script):
        sys.stderr.write(
            "charge: charge_vs_ph.py not found. Set CHARGE_VS_PH_SCRIPT=/path/to/charge_vs_ph.py.\n")
        return 2
    # Optional external interpreter override via $CHARGE_VS_PH_PY.
    py = os.environ.get("CHARGE_VS_PH_PY")
    if not py:
        repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(script))))
        cand = os.path.join(repo, ".venv", "bin", "python")
        py = cand if os.path.isfile(cand) else PY
    return subprocess.call([py, script] + (rest or ["--help"]))


def read_trust_lines(res, m):
    """TRUST lines about stereo for one img2smi result `res` (its JSON) and the RDKit mol `m` of the
    reported SMILES. Pure (no DECIMER): `read --selftest` exercises it.

    With a vote (studio read's default when the plain read marks >= 4 centres; img2smi.CONSENSUS_NOTE)
    ONE line: STEREO CHECK naming the centres to look at, or "stereo consensus" when nothing was found.
    Measured on 86 gated renders (two halves): the check caught all 21 wrong reads and was raised on 10 of
    65 right ones; none of the 55 results without it was wrong. The "another skeleton" term was added after
    the held-out half was seen; without it 20 of 21 (12 of 13 held out). Without a vote, the v45 line stays."""
    from rdkit import Chem
    lines = []
    st = res.get("stereo") or {}
    marked, unmarked = st.get("marked", 0), st.get("unmarked", 0)
    incomplete = marked >= 4 and unmarked >= 1
    cons = res.get("consensus")
    voted = isinstance(cons, dict) and "disputed" in cons
    if voted:
        why = []
        if cons["disputed"]:
            maps = "atom-map number 1" if cons["disputed"] == 1 else f"atom-map numbers 1-{cons['disputed']}"
            why.append(f"the {cons['agree_skeleton']} reads disagree at {cons['disputed']} of {cons['centres']} "
                       f"stereocentres ({maps} in {cons['disputed_smiles']})")
        if cons.get("other_skeleton"):
            why.append(f"{cons['other_skeleton']} of {cons['reads']} reads gave another skeleton, so the skeleton "
                       f"itself may be wrong")
        if incomplete:
            why.append(f"{unmarked} potential stereocentre(s) left unmarked while {marked} are marked "
                       f"(a dropped wedge, unless the drawing leaves them open)")
        if cons.get("inverted"):
            why.append(f"{cons['inverted']} centre(s) were inverted by a 2:1 vote (plain_read_smiles is the read "
                       f"before the vote)")
        if cons.get("skeleton_changed"):
            # v46 (osr verifier): the plain read did not parse -- never measured, never a "consensus"
            lines.append(f"TRUST: LOW — the plain read did not parse; this SMILES comes from the extra reads "
                         f"({cons.get('agree_skeleton', 0)} of {cons.get('parsed', 0)} parsed reads give its skeleton). "
                         f"This case was never measured: treat it as a guess and compare the round-trip with the image.")
            return lines
        if why:
            lines.append("TRUST: STEREO CHECK — " + "; ".join(why) + ". In the test this check caught all 21 "
                         "wrong reads (20 by the rule fixed before the held-out half was read) and was raised on 10 of "
                         "65 right ones: compare these centres with the image.")
        else:
            # v46 (osr verifier): stereo only -- the skeleton is the plain read's and is not voted; the measured
            # "none wrong" held on clean RDKit renders, and a ChemDraw render gave a counterexample
            lines.append(f"TRUST: stereo consensus — {cons.get('agree_skeleton', 0)} of {cons.get('parsed', 0)} parsed reads "
                         f"({', '.join(cons.get('variants_agreeing', []))}) agree on all {cons['centres']} stereocentres and "
                         f"none is left unmarked. This covers STEREO only: the skeleton is the plain read's and is not "
                         f"voted (three reads can share one wrong skeleton). Measured on clean RDKit renders only; compare "
                         f"the round-trip with the image.")
        return lines
    # no vote: the plain read alone (v45 line), plus the unmarked-centre count, which costs nothing
    # v45: where the local reader is weak, measured 2026-12-12 on 190 clean renders of natural products
    # from a textbook: right skeleton but WRONG stereo for 19 of 91 with >= 4 stereocentres (2 more read
    # as another skeleton) and for 10 of 20 with >= 50 heavy atoms; exact for 98 of 99 with fewer than 4.
    try:
        n_st = len(Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False))
        if n_st >= 4 or m.GetNumHeavyAtoms() >= 50:
            lines.append(f"TRUST: STEREO UNRELIABLE — {n_st} stereocentre(s), {m.GetNumHeavyAtoms()} heavy atoms. In a test on "
                         f"190 natural products the reader returned the right skeleton with a different stereoisomer for "
                         f"about 1 in 4 such structures (1 in 2 above 50 heavy atoms). Check every wedge against the image.")
    except Exception:
        pass
    if incomplete:
        lines.append(f"TRUST: STEREO INCOMPLETE — {unmarked} potential stereocentre(s) left unmarked while {marked} "
                     f"are marked: if the image marks them, the reader dropped a wedge.")
    if isinstance(cons, dict) and cons.get("gated"):
        lines.append("consensus: not run — the plain read marks fewer than "
                     f"{cons.get('min_centres', 4)} stereocentres (such reads were exact for 103 of 104 test renders).")
    elif isinstance(cons, dict) and cons.get("error"):
        lines.append(f"consensus: failed ({cons['error']}); the plain read is reported.")
    return lines


def _read_selftest():
    from rdkit import Chem
    ok = []

    def check(name, cond):
        ok.append(bool(cond))
        print(("PASS " if cond else "FAIL ") + name)

    m = Chem.MolFromSmiles("C[C@H](O)[C@@H](N)[C@H](F)[C@@H](Cl)CC")
    base = {"stereo": {"marked": 4, "unmarked": 0}}
    agree = {**base, "consensus": {"disputed": 0, "centres": 4, "reads": 3, "agree_skeleton": 3, "parsed": 3,
                                   "variants_agreeing": ["orig", "hand", "rot10"],
                                   "other_skeleton": 0, "inverted": 0, "disputed_smiles": ""}}
    L = read_trust_lines(agree, m)
    check("vote, all agree: one 'stereo consensus' line, no v45 blanket line",
          len(L) == 1 and L[0].startswith("TRUST: stereo consensus") and "UNRELIABLE" not in L[0]
          and "(orig, hand, rot10)" in L[0])
    disp = {**base, "consensus": {**agree["consensus"], "disputed": 1, "inverted": 1,
                                  "disputed_smiles": "C[C@H](O)[C@@H](N)[C@H:1](F)[C@@H](Cl)CC"}}
    L = read_trust_lines(disp, m)
    check("vote, one disputed centre: STEREO CHECK names it and the inversion",
          len(L) == 1 and L[0].startswith("TRUST: STEREO CHECK") and "[C@H:1]" in L[0] and "atom-map number 1 " in L[0]
          and "inverted by a 2:1" in L[0])
    other = {**base, "consensus": {**agree["consensus"], "other_skeleton": 2}}
    L = read_trust_lines(other, m)
    check("vote, extra reads gave another skeleton: STEREO CHECK", L[0].startswith("TRUST: STEREO CHECK")
          and "another skeleton" in L[0])
    inc = {"stereo": {"marked": 4, "unmarked": 1}, "consensus": agree["consensus"]}
    L = read_trust_lines(inc, m)
    check("vote agrees but a centre is unmarked: STEREO CHECK", L[0].startswith("TRUST: STEREO CHECK")
          and "unmarked" in L[0])
    L = read_trust_lines({"stereo": {"marked": 4, "unmarked": 1}}, m)
    check("no vote: v45 UNRELIABLE line kept, plus STEREO INCOMPLETE",
          any("STEREO UNRELIABLE" in x for x in L) and any("STEREO INCOMPLETE" in x for x in L))
    L = read_trust_lines({**base, "consensus": {**agree["consensus"], "skeleton_changed": True, "agree_skeleton": 2,
                                                 "parsed": 2, "variants_agreeing": ["hand", "rot10"]}}, m)
    check("vote after an unparseable plain read: a LOW line, never 'stereo consensus' (v46)",
          len(L) == 1 and L[0].startswith("TRUST: LOW") and "did not parse" in L[0] and "2 of 2 parsed" in L[0])
    L = read_trust_lines(agree, m)
    check("the 'stereo consensus' line says it covers stereo only and that the skeleton is not voted (v46)",
          "STEREO only" in L[0] and "not voted" in L[0] and "none of the 55" not in L[0])
    small = Chem.MolFromSmiles("C[C@H](O)CC")
    L = read_trust_lines({"stereo": {"marked": 1, "unmarked": 0},
                          "consensus": {"gated": True, "min_centres": 4}}, small)
    check("gated (1 centre): no stereo warning, says consensus not run",
          len(L) == 1 and L[0].startswith("consensus: not run"))
    n = sum(ok)
    print(f"studio read selftest: {n}/{len(ok)} passed")
    return 0 if n == len(ok) else 1


def cmd_read(a, rest):
    # OSR + deterministic trust check (round-trip render + RDKit validation)
    if a.selftest:
        sys.exit(_read_selftest())
    if not a.image or not a.out:
        sys.exit("read: --image and --out are required")
    stem = a.out
    verify = stem + "_roundtrip.png"
    args = ["--image", a.image, "--verify", verify]
    if a.hand_drawn:
        args.append("--hand-drawn")
    if not a.no_consensus:
        args.append("--consensus")
    r = run("img2smi.py", args)
    # img2smi prints a JSON line on stdout
    line = [l for l in r.stdout.strip().splitlines() if l.strip().startswith("{")]
    res = json.loads(line[-1]) if line else {"ok": False}
    smi = res.get("canonical_smiles", "")
    formula, parse_ok, m = "", bool(smi), None
    try:
        from rdkit import Chem
        from rdkit.Chem import rdMolDescriptors
        m = Chem.MolFromSmiles(smi) if smi else None
        parse_ok = m is not None
        if m is not None:
            formula = rdMolDescriptors.CalcMolFormula(m)
    except Exception:
        pass
    summary = {"ok": res.get("ok", False), "smiles": smi, "formula": formula,
               "rdkit_parse_ok": parse_ok, "roundtrip_png": verify, "hand_drawn": a.hand_drawn}
    if isinstance(res.get("consensus"), dict) and res["consensus"].get("changed"):
        summary["plain_read_smiles"] = res["consensus"].get("plain_smiles")   # the vote changed the stereo
    if res.get("consensus") is not None:
        summary["consensus"] = res["consensus"]
    print(json.dumps(summary, ensure_ascii=False))
    if res.get("warning"):
        print(f"WARNING (img2smi): {res['warning']}")     # v46: img2smi's own warning reaches the user
    if not parse_ok:
        print("TRUST: LOW — RDKit could not validate the recognized SMILES; treat as a guess, do NOT present as fact.")
    else:
        print(f"TRUST: round-trip rendered to {verify}. "
              f"OSR is fallible — Read {verify}, compare to the source image; if they differ, flag it (do NOT fabricate).")
        for ln in read_trust_lines(res, m):
            print(ln)


def cmd_model3d(rest):
    run("smi2mol3d.py", rest)


def _build_rows_spec(a):
    """Parse the flat --row / --size / --panel / --align flags into a rows-spec JSON."""
    sizes = {}
    for s in a.size:
        d = kv(s)
        for k, v in d.items():
            sizes[k] = int(v) if v.strip().isdigit() else v
    rows = []
    for rowstr in a.row:
        row = {"cells": []}
        for cell in rowstr.split("||"):
            d = kv(cell)
            if not d:
                continue
            if "rowcolor" in d:
                row["color"] = [int(x) for x in d["rowcolor"].split(",")]
                if len(d) == 1:
                    continue
            if "header" in d and "smiles" not in d and not (d.keys() & {"above", "enzyme", "arrow", "below"}):
                row["header"] = d["header"]
                continue
            if "smiles" in d:
                mc = {"smiles": d["smiles"]}
                if "name" in d:
                    mc["name"] = d["name"]
                if "num" in d or "number" in d:
                    mc["number"] = d.get("number", d.get("num"))
                if "caption" in d or "cap" in d:
                    mc["caption"] = d.get("caption", d.get("cap"))
                if "size" in d:
                    mc["size"] = d["size"]
                if "stereo" in d:
                    mc["stereo"] = d["stereo"].lower() not in ("0", "false", "no")
                row["cells"].append(mc)
            else:
                ac = {"above": d.get("above", d.get("enzyme", "")), "below": d.get("below", "")}
                if "length" in d or "len" in d:
                    ac["length"] = int(d.get("length", d.get("len")))
                row["cells"].append(ac)
        rows.append(row)
    spec = {"title": a.title or "", "panel": a.panel or "",
            "align_columns": bool(a.align), "rows": rows,
            "arrow_length": a.arrow_len}
    if getattr(a, "bond_px", None):
        spec["bond_px"] = float(a.bond_px)
    if getattr(a, "scaffold", None):
        spec["scaffold"] = a.scaffold
    if getattr(a, "scaffold_geom", None):
        spec["scaffold_geometry_from"] = a.scaffold_geom
    if sizes:
        spec["sizes"] = sizes
    if a.enzyme_color:
        spec["enzyme_color"] = [int(x) for x in a.enzyme_color.split(",")]
    return spec


def cmd_scheme(a, rest):
    if a.rows:
        if not a.row:
            sys.exit("[studio] scheme --rows needs at least one --row")
        spec = _build_rows_spec(a)
        with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
            json.dump(spec, f); p = f.name
        try:
            run("reaction_scheme.py", ["--rows-spec", p, "--out", a.out])
        finally:
            os.unlink(p)
        selfverify(a.out)
        return
    if a.rxn:
        if getattr(a, "engine", "rdkit") == "indigo" or getattr(a, "cdxml", None):
            # ChemDraw-aesthetic reaction via Indigo; optional CDXML (ChemDraw-native)
            args = ["--engine", "indigo", "--rxn", a.rxn, "--out", a.out]
            if a.cdxml:
                args += ["--cdxml", a.cdxml]
            run("smi2img.py", args)
        else:
            run("reaction_scheme.py", ["--rxn", a.rxn, "--out", a.out])
        selfverify(a.out)
        return
    if a.steps:
        steps = []
        for cell in a.steps.split("||"):
            d = kv(cell)
            if "smiles" in d:
                steps.append({"smiles": d["smiles"], "label": d.get("label", "")})
            else:
                steps.append({"reagents": d.get("reagents", ""),
                              "conditions": d.get("conditions", "")})
        spec = {"title": a.title or "", "steps": steps}
        with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
            json.dump(spec, f); p = f.name
        try:
            run("reaction_scheme.py", ["--route", p, "--out", a.out])
        finally:
            os.unlink(p)
        selfverify(a.out)
        return
    sys.exit("[studio] scheme needs --rxn or --steps")


def _chemdraw_ready():
    r = subprocess.run([PY, os.path.join(HERE, "chemdraw_render.py"), "--check"], capture_output=True, text=True)
    return r.returncode == 0


def _quarantine_failed(out_path, reason):
    """v53: fail-closed delivery -- move broken/exit-2 artifacts to .FAILED.<ext>."""
    import shutil
    moved = []
    for cand in (out_path, os.path.splitext(out_path)[0] + ".cdxml"):
        if cand and os.path.exists(cand):
            stem, ext = os.path.splitext(cand)
            dst = stem + ".FAILED" + ext
            shutil.move(cand, dst)
            moved.append(dst)
    verdict = os.path.splitext(out_path)[0] + ".gate_verdict.json"
    with open(verdict, "w", encoding="utf-8") as fh:
        json.dump({"deliverable": False, "reason": reason, "quarantined": moved}, fh, ensure_ascii=False, indent=2)
    return moved, verdict


def cmd_probe(a):
    if HERE not in sys.path:
        sys.path.insert(0, HERE)
    if a.abbrev is not None:
        import mechanism_step
        key = a.abbrev.strip()
        if key:
            if key in mechanism_step.ABBREVIATIONS:
                smi, desc = mechanism_step.ABBREVIATIONS[key]
                print(json.dumps({"key": key, "found": True, "smiles_template": smi, "description": desc},
                                 ensure_ascii=False, indent=2))
                return 0
            print(json.dumps({"key": key, "found": False, "available_keys": sorted(mechanism_step.ABBREVIATIONS)},
                             ensure_ascii=False, indent=2))
            return 1
        print(json.dumps({"count": len(mechanism_step.ABBREVIATIONS),
                          "keys": sorted(mechanism_step.ABBREVIATIONS)}, ensure_ascii=False, indent=2))
        return 0
    if a.name is not None:
        import name2smiles
        npatlas = os.environ.get("CHEM_NPATLAS_DB")
        if not npatlas:
            cand = os.environ.get("CHEM_NPATLAS_DB", "")
            if os.path.isfile(cand):
                npatlas = cand
        res = name2smiles.Resolver(offline=True, npatlas=npatlas).resolve(a.name)
        print(json.dumps(res, ensure_ascii=False, indent=2))
        return 0 if res.get("status") == "resolved" else 1
    if a.preset is not None:
        import acs1996
        if a.preset in ("", "all"):
            print(json.dumps(acs1996.PRESETS, ensure_ascii=False, indent=2))
            return 0
        ns = acs1996.preset(a.preset)
        print(json.dumps({k: getattr(ns, k) for k in dir(ns) if not k.startswith("_")}, ensure_ascii=False, indent=2))
        return 0
    sys.stderr.write("probe requires --abbrev, --name, or --preset\n")
    return 2


def cmd_mechanism(a):
    """v44: one step with curly arrows is drawn BY CHEMDRAW (mechanism_step.py) when it can be --
    arrows placed clear of labels and bonds, lone pairs and charges drawn, the result measured and
    its species checked against the SMILES. The PNG overlay (arrow_pushing.py) stays for what only
    it has (--label, --title, --atom-index) and for a machine without ChemDraw."""
    only_overlay = [n for n, v in (("--label", a.label), ("--title", a.title), ("--atom-index", a.atom_index)) if v]
    why = None
    if a.overlay:
        why = "--overlay was asked for"
    elif only_overlay:
        why = f"{', '.join(only_overlay)} exist(s) only in the overlay route"
    elif not _chemdraw_ready():
        why = "ChemDraw is not available on this machine (studio.py chemdraw --check says why)"
    if why is None:
        args = ["--smiles", a.smiles, "--out", a.out]
        for spec in a.arrow:
            keep = [part for part in spec.split(",") if part.strip().partition("=")[0] in
                    ("from", "to", "kind", "angle", "side", "lone_pair", "shape")]
            args += ["--arrow", ",".join(keep)]
        if a.colour:
            args += ["--colour", a.colour]
        if a.style:
            args += ["--style", a.style]
        for ab in a.abbrev:                  # v46: a * in the SMILES drawn as a label (OPP, SCoA, Ado ...)
            args += ["--abbrev", ab]
        print("[studio] mechanism: drawn by ChemDraw (mechanism_step.py); --overlay gives the old PNG overlay")
        r = subprocess.run([PY, os.path.join(HERE, "mechanism_step.py")] + args, capture_output=True, text=True)
        sys.stdout.write(r.stdout)
        sys.stderr.write(r.stderr)
        if r.returncode == 2:
            if getattr(a, "strict_deliver", False):
                moved, verdict = _quarantine_failed(a.out, "mechanism_step exited 2 (ruler/identity/layout problem)")
                sys.stderr.write(f"[studio] --strict-deliver quarantined {moved}; verdict={verdict}\n")
            sys.exit("[studio] the step was drawn, but the report above names a problem (a flag of the ruler, species "
                     "that are not the SMILES, or reacting atoms that could not be put face to face). Exit status 2.")
        if r.returncode != 0:
            sys.exit(f"[studio] mechanism_step.py failed (exit {r.returncode})")
        selfverify(a.out)
        return
    if a.abbrev:
        sys.exit(f"[studio] mechanism: --abbrev exists only in the ChemDraw route, and this step goes to the PNG overlay "
                 f"({why}).")
    print(f"[studio] mechanism: PNG overlay route (arrow_pushing.py) -- {why}. Its arrows are NOT placed against "
          f"labels and bonds and nothing measures them: look at the picture before using it.")
    arrows = []
    for spec in a.arrow:
        d = kv(spec, sep=",")
        arrows.append({"from": parse_endpoint(d["from"]), "to": parse_endpoint(d["to"]),
                       "kind": d.get("kind", "2e"),
                       "curve": float(d.get("curve", d.get("bow", 0.32))),
                       "color": d.get("color", "crimson")})
    labels = []
    for spec in a.label:
        d = kv(spec, sep=",")
        ep = {"atom": int(d["atom"])} if "atom" in d else parse_endpoint(d["bond"])
        labels.append({**ep, "text": d.get("text", ""), "color": d.get("color", "black"),
                       "dx": float(d.get("dx", 0)), "dy": float(d.get("dy", 0))})
    js = {"smiles": a.smiles, "title": a.title or "", "atom_index": a.atom_index,
          "arrows": arrows, "labels": labels}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
        json.dump(js, f); p = f.name
    try:
        extra = ["--atom-index"] if a.atom_index else []
        run("arrow_pushing.py", ["--spec", p, "--out", a.out] + extra)
    finally:
        os.unlink(p)
    selfverify(a.out)


def cmd_concept(a):
    nodes = [kv(n) for n in a.node]
    for n in nodes:
        n.setdefault("label", n.get("id", "")); n.setdefault("group", "")
    edges = []
    for e in a.edge:
        d = kv(e)
        edges.append({"src": d.get("src", d.get("from")), "dst": d.get("dst", d.get("to")),
                      "label": d.get("label", "")})
    js = {"title": a.title or "", "layout": a.layout, "nodes": nodes, "edges": edges}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
        json.dump(js, f); p = f.name
    try:
        run("concept_diagram.py", ["--spec", p, "--out", a.out])
    finally:
        os.unlink(p)
    selfverify(a.out)


def main():
    ap = argparse.ArgumentParser(add_help=True)
    sub = ap.add_subparsers(dest="cmd")

    sub.add_parser("list")
    sub.add_parser("draw")      # passthrough handled below
    sub.add_parser("chemdraw")  # passthrough to chemdraw_render.py
    pr = sub.add_parser("read"); pr.add_argument("--image"); pr.add_argument("--out"); pr.add_argument("--hand-drawn", action="store_true")
    pr.add_argument("--selftest", action="store_true", help="trust-line logic only (no DECIMER)")
    pr.add_argument("--no-consensus", action="store_true",
                    help="one plain read only (default: with >= 4 stereocentres, two extra reads vote the stereo "
                         "and point at the centres to check; img2smi.CONSENSUS_NOTE)")
    sub.add_parser("model3d")
    ps = sub.add_parser("scheme"); ps.add_argument("--rxn"); ps.add_argument("--steps"); ps.add_argument("--title", default=""); ps.add_argument("--out", required=True)
    ps.add_argument("--rows", action="store_true", help="multi-row layout (stereodivergence / stacked)")
    ps.add_argument("--row", action="append", default=[], help="one reaction row; cells '||'-sep")
    ps.add_argument("--panel", default="", help="bold panel tag, top-left (e.g. A)")
    ps.add_argument("--align", action="store_true", help="grid-align columns across rows")
    ps.add_argument("--size", action="append", default=[], help="size class 'substrate=210' (target px height)")
    ps.add_argument("--enzyme-color", dest="enzyme_color", default="", help="over-arrow enzyme colour 'r,g,b' (global fallback)")
    ps.add_argument("--bond-px", dest="bond_px", type=float, default=None,
                    help="JOURNAL NORMALIZATION: scale every structure so its mean BOND LENGTH is this "
                         "many px, instead of forcing equal heights. Bond length is what a published "
                         "scheme holds constant; height is not. Prefer this over --size")
    ps.add_argument("--scaffold", default="",
                    help="SMILES/SMARTS of the shared core; every structure containing it is drawn in "
                         "the SAME orientation (a published scheme never re-orients the common core "
                         "between panels). Molecules without the core are laid out normally")
    ps.add_argument("--scaffold-geometry-from", dest="scaffold_geom", default="",
                    help="SMILES of the MOST SUBSTITUTED member; the shared core takes its geometry "
                         "from that molecule's layout, so substituents have room. Without it the bare "
                         "core is laid out alone and the first substituent can land on a neighbouring "
                         "atom label (measured)")
    ps.add_argument("--arrow-len", dest="arrow_len", type=int, default=230)
    ps.add_argument("--engine", choices=["rdkit", "indigo"], default="rdkit", help="indigo = ChemDraw-aesthetic (--rxn only)")
    ps.add_argument("--cdxml", help="(indigo --rxn) also write a ChemDraw-openable CDXML")
    pm = sub.add_parser("mechanism"); pm.add_argument("--smiles", required=True); pm.add_argument("--title", default=""); pm.add_argument("--arrow", action="append", default=[]); pm.add_argument("--label", action="append", default=[]); pm.add_argument("--atom-index", action="store_true"); pm.add_argument("--out", required=True); pm.add_argument("--overlay", action="store_true", help="the old PNG overlay instead of ChemDraw"); pm.add_argument("--colour", choices=("black", "blue", "red"), help="arrow colour (ChemDraw route)"); pm.add_argument("--style", choices=("author", "circled"), help="arrow house style (ChemDraw route; default author)"); pm.add_argument("--abbrev", action="append", default=[], help="text for each * in the SMILES, in order (ChemDraw route): OPP, SCoA, Ado ... or TEXT=group SMILES; see mechanism_step.py --help"); pm.add_argument("--strict-deliver", dest="strict_deliver", action="store_true", help="v53: quarantine output to .FAILED.* on exit 2")
    pc = sub.add_parser("concept"); pc.add_argument("--title", default=""); pc.add_argument("--layout", default="hierarchical"); pc.add_argument("--node", action="append", default=[]); pc.add_argument("--edge", action="append", default=[]); pc.add_argument("--out", required=True)
    pcas = sub.add_parser("cascade"); pcas.add_argument("--spec"); pcas.add_argument("--name"); pcas.add_argument("--list", action="store_true"); pcas.add_argument("--out"); pcas.add_argument("--overlay", action="store_true", help="the old PNG overlay instead of ChemDraw"); pcas.add_argument("--style", choices=("author", "circled"), help="arrow house style (ChemDraw route; default author)"); pcas.add_argument("--colour", choices=("black", "blue", "red"), help="arrow colour (ChemDraw route)"); pcas.add_argument("--panels-dir", help="(ChemDraw route) keep each panel here and reuse a panel kept there from the same input by the same code"); pcas.add_argument("--strict-deliver", dest="strict_deliver", action="store_true", help="v53: quarantine output to .FAILED.* on exit 2")
    pras = sub.add_parser("rasterize"); pras.add_argument("--in", dest="inp", required=True); pras.add_argument("--out", required=True); pras.add_argument("--scale", type=float, default=2.0); pras.add_argument("--dpi", type=int); pras.add_argument("--backend", default="auto"); pras.add_argument("--bg", default="white")
    ppr = sub.add_parser("probe", help="v53: probe offline abbreviation, name, or preset vocabularies"); ppr.add_argument("--abbrev", nargs="?", const="", default=None); ppr.add_argument("--name", default=None); ppr.add_argument("--preset", nargs="?", const="all", default=None)
    sub.add_parser("charge")  # optional passthrough to external charge_vs_ph.py
    # v47: every PNG is padded to >= 28.8 pt margins by the script that writes it, and prints its four margins.
    # --no-pad (for a caller that tiles PNGs itself) goes to those scripts through the environment; `draw`,
    # `chemdraw` and `model3d` pass their arguments on as they are, so --no-pad reaches them directly
    for _p in (ps, pm, pc, pcas, pras):
        _p.add_argument("--no-pad", dest="no_pad", action="store_true",
                        help="do NOT pad the PNG's canvas to 28.8 pt margins (they are still measured and printed)")

    args, rest = ap.parse_known_args()
    if getattr(args, "no_pad", False):
        import png_margin
        os.environ[png_margin.NO_PAD_ENV] = "1"
    c = args.cmd
    if c in (None, "list"):
        print("chem-structure-studio router — commands (intent -> command -> required):")
        for intent, cmd, req in DECISION_TABLE:
            print(f"  {intent:28s} {cmd}\n  {'':28s} [{req}]")
        return
    if c == "chemdraw":
        run("chemdraw_render.py", rest)
        return
    if c == "draw":
        cmd_draw(rest)
    elif c == "charge":
        sys.exit(cmd_charge(rest))
    elif c == "probe":
        sys.exit(cmd_probe(args))
    elif c == "read":
        cmd_read(args, rest)
    elif c == "model3d":
        cmd_model3d(rest)
    elif c == "scheme":
        cmd_scheme(args, rest)
    elif c == "mechanism":
        cmd_mechanism(args)
    elif c == "concept":
        cmd_concept(args)
    elif c == "rasterize":
        ext = os.path.splitext(args.inp)[1].lower()
        if ext in (".cdxml", ".cdx", ".mol", ".rxn", ".sdf"):
            # ChemDraw/MDL drawing file -> PNG via Indigo (preserves any drawn layout)
            run("smi2img.py", ["--engine", "indigo", "--infile", args.inp, "--out", args.out])
        else:
            ras = ["--in", args.inp, "--out", args.out, "--scale", str(args.scale),
                   "--backend", args.backend, "--bg", args.bg]
            if args.dpi:
                ras += ["--dpi", str(args.dpi)]
            run("emf2png.py", ras)
        selfverify(args.out)
    elif c == "cascade":
        # --name X loads a canonical multi-step mechanism from references/mechanism_specs.json
        # (no need to hand-author the SMILES sequence); --list shows the library; --spec FILE = custom.
        import json as _json, tempfile as _tmp
        here = os.path.dirname(os.path.abspath(__file__))
        lib_path = os.path.join(here, "..", "references", "mechanism_specs.json")
        if args.list or (not args.spec and not args.name):
            lib = _json.load(open(lib_path, encoding="utf-8")) if os.path.exists(lib_path) else {}
            print("named mechanisms (cascade --name X --out fig.png):")
            for k, v in lib.items():
                print(f"  {k:24s} {v.get('title','')[:70]}")
            return
        spec_file = args.spec
        if args.name:
            lib = _json.load(open(lib_path, encoding="utf-8"))
            key = args.name.lower().replace(" ", "_")
            if key not in lib:
                print(f"unknown mechanism {args.name!r}; try `cascade --list`. known: {', '.join(lib)}")
                return
            tf = _tmp.NamedTemporaryFile("w", suffix=".json", delete=False, encoding="utf-8")
            _json.dump(lib[key], tf, ensure_ascii=False); tf.close()
            spec_file = tf.name
        out = args.out or f"{(args.name or 'mechanism').lower().replace(' ', '_')}.png"
        # 2026-12-12: mechanism_cascade.py routes by itself, like `mechanism`: ChemDraw when it is there (each
        # panel by mechanism_step, the whole cascade one ChemDraw document), the PNG overlay otherwise
        extra = (["--overlay"] if args.overlay else []) + (["--style", args.style] if args.style else []) \
            + (["--colour", args.colour] if args.colour else []) + (["--panels-dir", args.panels_dir] if args.panels_dir else [])
        r = subprocess.run([PY, os.path.join(HERE, "mechanism_cascade.py"), "--spec", spec_file, "--out", out] + extra,
                           capture_output=True, text=True)
        sys.stdout.write(r.stdout)
        sys.stderr.write(r.stderr)
        if r.returncode == 2:
            if getattr(args, "strict_deliver", False):
                moved, verdict = _quarantine_failed(out, "mechanism_cascade exited 2 (ruler/identity/layout problem)")
                sys.stderr.write(f"[studio] --strict-deliver quarantined {moved}; verdict={verdict}\n")
            sys.stderr.write("[studio] the cascade was drawn, but the report above names a problem (a panel whose species "
                             "are not its SMILES, a flag of the ruler, reacting atoms not face to face, something drawn on "
                             "top of something, or a margin under 28.8 pt). Exit status 2.\n")
            sys.exit(2)
        if r.returncode != 0:
            sys.exit(f"[studio] mechanism_cascade.py failed (exit {r.returncode})")
        selfverify(out)


if __name__ == "__main__":
    main()
