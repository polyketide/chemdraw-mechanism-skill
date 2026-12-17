#!/usr/bin/env bash
# selftest — one-command health check for chemdraw-mechanism-skill (token-cheap debug).
# Usage:  bash scripts/selftest.sh    (exits non-zero if any tool is broken)
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
# RDKit venv: $CHEM_PY override, else <CHEM_SKILL_HOME>/.venv, else
# auto-detect CHEM_SKILL_HOME by walking up for a .venv marker, else python3.
if [ -n "${CHEM_PY:-}" ]; then PY="$CHEM_PY"
else
  HOME_DIR="${CHEM_SKILL_HOME:-}"
  if [ -z "$HOME_DIR" ]; then
    d="$HERE"; while [ "$d" != "/" ]; do [ -d "$d/.venv" ] && HOME_DIR="$d" && break; d="$(dirname "$d")"; done
  fi
  PY="${HOME_DIR:+$HOME_DIR/.venv/bin/python}"
  [ -x "$PY" ] || PY="${CHEM_PY:-$(command -v python3)}"
  [ -x "$PY" ] || PY=python3
fi
REPO_PY="$PY"
T="$(mktemp -d)"; pass=0; fail=0
run(){ d="$1"; shift; if "$@" >"$T/o" 2>"$T/e"; then echo "  PASS  $d"; pass=$((pass+1));
       else echo "  FAIL  $d :: $(tail -1 "$T/e")"; grep -E "FAIL|\[FAIL\]|Error|Traceback|Assertion" "$T/o" "$T/e" 2>/dev/null | tail -n 10 | sed 's/^/        /'; fail=$((fail+1)); fi; }
# mutation control: the command MUST fail. A highlight silently dropped would ship a
# figure marking the wrong bond, so "not a bond" has to be an error, not a skip.
runfail(){ d="$1"; shift; if "$@" >/dev/null 2>"$T/e"; then
         echo "  FAIL  $d :: expected non-zero exit, got 0"; fail=$((fail+1));
       else echo "  PASS  $d (correctly refused)"; pass=$((pass+1)); fi; }
echo "== chemdraw-mechanism-skill selftest =="
# v46: CSS_NO_CHEMDRAW=1 runs every check without driving ChemDraw (the scripts take their no-ChemDraw
# path). Parallel agents and CI must use it; the full run with ChemDraw is done ONCE, by whoever merges.
if [ "${CSS_NO_CHEMDRAW:-}" != "" ] && [ "${CSS_NO_CHEMDRAW:-}" != "0" ]; then
  echo "   (CSS_NO_CHEMDRAW set: ChemDraw is not driven; its checks report NOT RUN/SKIP)"
fi
run "studio list"            $PY "$HERE/studio.py" list
run "draw RDKit-ACS"         $PY "$HERE/studio.py" draw --smiles "CC(=O)Oc1ccccc1C(=O)O" --legend x --out "$T/a.png"
run "draw grid"              $PY "$HERE/studio.py" draw --grid "CCO;CCN" --legends "A;B" --out "$T/g.png"
if [ -n "${CHEM_INDIGO_PY:-}" ] && [ -x "${CHEM_INDIGO_PY:-}" ]; then
  run "draw engine=indigo"     $PY "$HERE/smi2img.py" --smiles "CCO" --engine indigo --out "$T/i.png"
  run "indigo +cdxml"          $PY "$HERE/smi2img.py" --smiles "CCO" --engine indigo --out "$T/i2.png" --cdxml "$T/i.cdxml"
else echo "  SKIP  indigo checks (set CHEM_INDIGO_PY to enable)"; fi
run "cdxml_mechanism selftest" $PY "$HERE/cdxml_mechanism.py" --selftest
run "curly arrows (place + ruler)" $PY "$HERE/curly_arrows.py" --selftest
run "mechanism (default route)" $PY "$HERE/studio.py" mechanism --smiles "CC(=O)OC" --arrow "from=atom:3,to=bond:1-3,kind=2e" --out "$T/m.png"
run "mechanism --overlay"    $PY "$HERE/studio.py" mechanism --overlay --smiles "CC(=O)OC" --arrow "from=atom:3,to=bond:1-3,kind=2e" --out "$T/mo.png"
# v44: an H written out in the SMILES (the proton that moves) used to end in an IndexError
run "mechanism --overlay, explicit H" $PY "$HERE/studio.py" mechanism --overlay --smiles "O.[H]Cl" --arrow "from=atom:0,to=atom:1" --arrow "from=bond:1-2,to=atom:2" --out "$T/mh.png"
# drives ChemDraw when it is there; without it only the checks that need no drawing run, and it says how many did not
run "mechanism_step (ChemDraw route)" $PY "$HERE/mechanism_step.py" --selftest
# v46: the overlay has no abbreviation labels: --abbrev there is refused, not dropped (offline). The ChemDraw route
# of --abbrev is drawn once, by mechanism_step's own selftest (OPP), not again here
runfail "mechanism --overlay --abbrev (mutation)" $PY "$HERE/studio.py" mechanism --overlay --smiles "CC(C)=CC*" --arrow "from=bond:4-5,to=atom:5" --abbrev OPP --out "$T/mabo.png"
# cascade: only the checks that need no ChemDraw (its ChemDraw checks: mechanism_cascade.py --selftest, 5 ChemDraw calls)
run "mechanism_cascade (offline checks)" $PY "$HERE/mechanism_cascade.py" --selftest --offline
run "cascade --overlay (library e1)" $PY "$HERE/studio.py" cascade --name e1 --overlay --out "$T/cas.png"
run "author_copy (copies of the author's files)" $PY "$HERE/author_copy.py" --selftest
run "scheme --steps"         $PY "$HERE/studio.py" scheme --steps "smiles=CCO;label=A || reagents=PCC || smiles=CC=O;label=B" --out "$T/sc.png"
run "scheme --rxn"           $PY "$HERE/studio.py" scheme --rxn "CC(=O)O.CCO>[H+]>CC(=O)OCC.O" --out "$T/rx.png"
run "scheme --rows"          $PY "$HERE/studio.py" scheme --rows --align --panel A --size "substrate=160" --size "product=110" --row "smiles=CCO;number=1;size=substrate || above=EnzA;below=-X || smiles=CC=O;number=3;caption=(cis);size=product" --row "smiles=CCN;number=2;size=substrate || above=EnzB;below=-X || smiles=CC#N;number=4;caption=(trans);size=product" --out "$T/rows.png"
run "draw --highlight-bonds"  $PY "$HERE/smi2img.py" --smiles "CC(=O)Oc1ccccc1C(=O)O" --highlight-bonds "0-1,1-3" --highlight-color "200,30,30|30,90,200" --out "$T/hl.png"
run "grid --highlight-bonds"  $PY "$HERE/smi2img.py" --grid "CCO;CCN" --legends "A;B" --highlight-bonds "0-1;1-2" --out "$T/hlg.png"
runfail "highlight non-bond (mutation)" $PY "$HERE/smi2img.py" --smiles "CCO" --highlight-bonds "0-2" --out "$T/hlx.png"
runfail "non-ASCII legend (mutation)" $PY "$HERE/smi2img.py" --smiles "CCO" --legend "S–Cγ → MTA" --out "$T/ua.png"
run "non-ASCII legend w/ override" $PY "$HERE/smi2img.py" --smiles "CCO" --legend "S–Cγ → MTA" --allow-nonascii --out "$T/ub.png"
run "chemdraw_render (normalizer)" $PY "$HERE/chemdraw_render.py" --selftest
# v46: more layouts for cages, morphinans and macrocycles (relaxation, class templates, planar embedding, 3D views)
run "cage_layout (more layouts)" $PY "$HERE/cage_layout.py" --selftest
run "stereo gate (identity)"   $REPO_PY "$HERE/stereo_gate.py" --selftest
run "cdxml_scheme composer"    $REPO_PY "$HERE/cdxml_scheme.py" --selftest
run "bond length (measured)" $REPO_PY "$HERE/normalize_bond_length.py" --selftest
run "ACS1996 preset module"    $PY "$HERE/acs1996.py"
# v47: the named presets (acs1996 / slide / print75) and the gate that judges a document by its preset
run "drawing presets + gate"   $PY "$HERE/acs1996.py" --selftest
# label/bond measured from PIXELS at acs_scale 1, 4 and 6, plus a mutation control (the label left pinned
# at 10 px must be caught). Before 2026-11-18 nothing measured a rendered label: the labels stayed 10 px at every scale.
run "ACS label/bond from pixels" $PY "$HERE/acs1996.py" --selftest-rdkit
run "scheme geometry (numeric)" $PY "$HERE/reaction_scheme.py" --selftest
run "scheme --rows --bond-px"  $PY "$HERE/studio.py" scheme --rows --bond-px 30 --row "smiles=CCO;name=A || above=E || smiles=C1CCCCC1;name=B" --out "$T/bp.png"
run "scheme --scaffold"        $PY "$HERE/studio.py" scheme --rows --bond-px 30 --scaffold "C1CCCCC1" --scaffold-geometry-from "CCC1CCCCC1" --row "smiles=C1CCCCC1;name=A || above=E || smiles=CCC1CCCCC1;name=B" --out "$T/sc2.png"
run "emf2png fallback"       $PY "$HERE/emf2png.py" --selftest
# v47: every PNG's four margins are >= 28.8 pt and printed: synthetic PNGs (2 pt border at 300 and 72 dpi, clear
# background, already wide, no dpi ...) and every offline exporter run once padded, once with --no-pad as its control
run "png margins (pad + ruler)" $PY "$HERE/png_margin.py" --selftest
run "svg2emf (SVG -> EMF)"   $PY "$HERE/svg2emf.py" --selftest
# name -> SMILES: offline, canned PubChem answers and a fake clock (no request is made)
run "name2smiles (offline, canned PubChem)" $PY "$HERE/name2smiles.py" --selftest
if [ -n "${CHEM_INDIGO_PY:-}" ] && [ -x "${CHEM_INDIGO_PY:-}" ]; then
  run "rxn->cdxml+png (indigo)" $PY "$HERE/studio.py" scheme --rxn "CC(=O)O.CCO>>CC(=O)OCC.O" --engine indigo --cdxml "$T/r.cdxml" --out "$T/ri.png"
  run "cdxml->png (rasterize)" $PY "$HERE/studio.py" rasterize --in "$T/r.cdxml" --out "$T/rc.png"
else echo "  SKIP  indigo rxn/rasterize checks (set CHEM_INDIGO_PY to enable)"; fi
run "concept flat"           $PY "$HERE/studio.py" concept --node "id=A;label=a" --node "id=B;label=b" --edge "src=A;dst=B" --out "$T/co.png"
if command -v pymol >/dev/null 2>&1; then
  run "3D + PyMOL"             $PY "$HERE/smi2mol3d.py" --smiles "C[C@@H](O)CC" --out "$T/d3" --png
else echo "  SKIP  3D + PyMOL (pymol binary not installed)"; fi
run "img2smi stereo vote (no DECIMER)" $PY "$HERE/img2smi.py" --selftest
run "studio read trust lines (no DECIMER)" $PY "$HERE/studio.py" read --selftest
echo "== $pass passed, $fail failed =="
rm -rf "$T"
[ "$fail" -eq 0 ]
