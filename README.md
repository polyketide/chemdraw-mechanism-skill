# chemdraw-mechanism-skill

[![CI](https://github.com/polyketide/chemdraw-mechanism-skill/actions/workflows/ci.yml/badge.svg)](https://github.com/polyketide/chemdraw-mechanism-skill/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/polyketide/chemdraw-mechanism-skill?display_name=tag)](https://github.com/polyketide/chemdraw-mechanism-skill/releases/tag/v1.0.0)
[![Companion DB](https://img.shields.io/badge/Companion_Corpus-mechstage--db_(1,378_stages)-0a6a44)](https://polyketide.github.io/mechstage-db/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**`chemdraw-mechanism-skill`** is a clean-room, local-first AI Agent Skill and Python CLI toolkit for publication-grade 2D chemical structures, scaffold-locked reaction schemes, and zero-occlusion curved-arrow electron-pushing mechanisms.

## Visual Preview (100% Offline, `CSS_NO_CHEMDRAW=1`)

| Stereocenter-Pinned ACS-1996 Render (`stereo_gate` + `studio.py draw`) | Scaffold-Locked Reaction Scheme (`--scaffold` + `--bond-px 32`) |
| :---: | :---: |
| <img src="assets/demo_menthol.png" alt="L-menthol ACS-1996 2D structure with CIP annotations and 30 pt margins" width="320"> | <img src="assets/demo_scheme.png" alt="Scaffold-locked salicylic acid acetylation ACS-1996 reaction scheme" width="460"> |
| `(1R,2S,5R)-L-menthol` (`NOOLISFMXDJSKH-KXUCPTDWSA-N`), verified 4-side margins `30.0 pt` | Shared core locked via `--scaffold-geometry-from`, uniform bond length, margins `30.0 pt` |

## Example Gallery (macOS ChemDraw 22 route)

Every open example in [`examples/open_examples.json`](examples/open_examples.json), drawn by `studio.py mechanism` exactly as a user would run it. Each figure is the PNG that ChemDraw rendered, put on a white background, with its editable `.cdxml` beside it. The run report (exit status, identity check, ruler flags, measured margins) is in [`assets/gallery/README_gallery.json`](assets/gallery/README_gallery.json).

<p align="center"><img src="assets/gallery_overview.png" alt="Overview of the eight open curved-arrow examples" width="900"></p>

<table>
<tr><td align="center" valign="top" width="50%"><img src="assets/gallery/orgsyn_benzoin_step1.png" width="300" alt="Benzoin condensation: cyanide nucleophilic addition to benzaldehyde"><br><b>Benzoin condensation: cyanide nucleophilic addition to benzaldehyde</b><br><code>O=Cc1ccccc1.[C-]#N</code><br><code>from=atom:8,to=atom:1</code><br><code>from=bond:0-1,to=atom:0</code><br><sub><a href="https://doi.org/10.15227/orgsyn.001.0033">doi:10.15227/orgsyn.001.0033</a> · margin ≥ 30.2 pt · ruler flags: none · <a href="assets/gallery/orgsyn_benzoin_step1.cdxml">.cdxml</a></sub></td><td align="center" valign="top" width="50%"><img src="assets/gallery/orgsyn_grignard_ester_step1.png" width="300" alt="Grignard addition: phenylmagnesium bromide C-Mg bond adds to the ethyl acetate carbonyl"><br><b>Grignard addition: phenylmagnesium bromide C-Mg bond adds to the ethyl acetate carbonyl</b><br><code>CCOC(C)=O.Br[Mg]c1ccccc1</code><br><code>from=bond:7-8,to=atom:3</code><br><code>from=bond:3-5,to=atom:5</code><br><sub><a href="https://doi.org/10.15227/orgsyn.006.0032">doi:10.15227/orgsyn.006.0032</a> · margin ≥ 30.2 pt · ruler flags: none · <a href="assets/gallery/orgsyn_grignard_ester_step1.cdxml">.cdxml</a></sub></td></tr>
<tr><td align="center" valign="top" width="50%"><img src="assets/gallery/orgsyn_fischer_ester_activation.png" width="300" alt="Fischer esterification: methanol addition to protonated benzoic acid"><br><b>Fischer esterification: methanol addition to protonated benzoic acid</b><br><code>[OH+]=C(O)c1ccccc1.CO</code><br><code>from=atom:10,to=atom:1</code><br><code>from=bond:0-1,to=atom:0</code><br><sub><a href="https://doi.org/10.1002/cber.189502803176">doi:10.1002/cber.189502803176</a> · margin ≥ 30.2 pt · ruler flags: none · <a href="assets/gallery/orgsyn_fischer_ester_activation.cdxml">.cdxml</a></sub></td><td align="center" valign="top" width="50%"><img src="assets/gallery/mcsa_0001_glutamate_racemase_model.png" width="300" alt="Glutamate racemase model: thiolate deprotonation at C-alpha"><br><b>Glutamate racemase model: thiolate deprotonation at C-alpha</b><br><code>C[S-].[H]C(N)C(=O)[O-]</code><br><code>from=atom:1,to=atom:2</code><br><code>from=bond:2-3,to=atom:3</code><br><sub>M-CSA entry 1 (EC 5.1.1.3), CC BY 4.0 · margin ≥ 30.1 pt · ruler flags: none · <a href="assets/gallery/mcsa_0001_glutamate_racemase_model.cdxml">.cdxml</a></sub></td></tr>
<tr><td align="center" valign="top" width="50%"><img src="assets/gallery/mcsa_0002_serine_protease_model.png" width="300" alt="Serine protease acylation model: alkoxide attack on amide carbonyl"><br><b>Serine protease acylation model: alkoxide attack on amide carbonyl</b><br><code>C[O-].CC(=O)NC</code><br><code>from=atom:1,to=atom:3</code><br><code>from=bond:3-4,to=atom:4</code><br><sub>M-CSA entry 182 (EC 3.4.21.1), CC BY 4.0 · margin ≥ 30.0 pt · ruler flags: none · <a href="assets/gallery/mcsa_0002_serine_protease_model.cdxml">.cdxml</a></sub></td><td align="center" valign="top" width="50%"><img src="assets/gallery/mcsa_0003_chorismate_claisen.png" width="300" alt="Chorismate mutase [3,3]-sigmatropic rearrangement (allyl vinyl ether model)"><br><b>Chorismate mutase [3,3]-sigmatropic rearrangement (allyl vinyl ether model)</b><br><code>C=COCC=C</code><br><code>from=bond:4-5,to=between:5-0</code><br><code>from=bond:0-1,to=bond:1-2</code><br><code>from=bond:2-3,to=bond:3-4</code><br><sub>M-CSA entry 421 (EC 5.4.99.5), CC BY 4.0 · margin ≥ 30.1 pt · ruler flags: none · <a href="assets/gallery/mcsa_0003_chorismate_claisen.cdxml">.cdxml</a></sub></td></tr>
<tr><td align="center" valign="top" width="50%"><img src="assets/gallery/canonical_dmapp_ionization.png" width="300" alt="Allylic diphosphate (DMAPP) ionization to dimethylallyl cation"><br><b>Allylic diphosphate (DMAPP) ionization to dimethylallyl cation</b><br><code>CC(C)=CCOP(=O)([O-])OP(=O)([O-])[O-]</code><br><code>from=bond:4-5,to=atom:5</code><br><sub>Public-domain biochemical archetype · margin ≥ 30.1 pt · ruler flags: none · <a href="assets/gallery/canonical_dmapp_ionization.cdxml">.cdxml</a></sub></td><td align="center" valign="top" width="50%"><img src="assets/gallery/canonical_diels_alder.png" width="300" alt="Concerted [4+2] Diels-Alder cycloaddition (cyclopentadiene + acrylonitrile)"><br><b>Concerted [4+2] Diels-Alder cycloaddition (cyclopentadiene + acrylonitrile)</b><br><code>C1=CC=CC1.C=CC#N</code><br><code>from=bond:5-6,to=between:6-0</code><br><code>from=bond:0-1,to=bond:1-2</code><br><code>from=bond:2-3,to=between:3-5</code><br><sub>Public-domain pericyclic archetype · margin ≥ 30.1 pt · ruler flags: none · <a href="assets/gallery/canonical_diels_alder.cdxml">.cdxml</a></sub></td></tr>
</table>

Atom indices follow SMILES order, with explicit hydrogens counted (`studio.py draw --atom-index` prints them). `bond:i-j` between two atoms that are not bonded, or `between:i-j`, is the place where a new bond forms.

```bash
# Redraw the gallery (needs licensed macOS ChemDraw 22; not run in CI)
CHEM_PY=.venv/bin/python .venv/bin/python examples/render_gallery.py
```

## How the Drawing Works

### Pipeline

```mermaid
flowchart LR
    A["SMILES + arrow specs<br/>(atom / bond / between,<br/>SMILES indices)"] --> B["stereo_gate.py<br/>identity, stereocentres,<br/>InChIKey"]
    B --> C["Fold layout<br/>a ring that closes or a<br/>[4+2] pair set face to face"]
    C --> D["ChemDraw pass 1<br/>structures only;<br/>returns every label box"]
    D --> E["curly_arrows.place()<br/>score candidate arcs on<br/>ChemDraw's own geometry"]
    E --> F["ChemDraw pass 2<br/>arrows, charges, lone pairs<br/>written in; no re-clean"]
    F --> G["Ruler: curly_arrows.audit()<br/>+ identity re-read<br/>from the saved CDXML"]
    G --> H["png_margin.py<br/>≥ 28.8 pt on every side"]
    H --> I["PNG + editable .cdxml"]
    G -. "any flag: exit 2" .-> X["reported, not hidden"]
```

What is chemistry and what is geometry are kept apart. **The caller decides which electrons move** (the arrow specs). The toolkit decides only where each arrow sits: where its tail and head stop short of the ink, which way it bows, and how far it stays from labels, bonds and other arrows. `place()` never moves an arrow to a different atom or bond.

### How one arrow is chosen

For each arrow, `place()` builds candidate arcs: every arc angle (60–270°) × both bow sides × every lone-pair site on the source atom × every aim point on the target. It scores each candidate with `_score()`, a sum of costs a reader would see: crossing a bond, running over a label, brushing a bare atom, crossing another arrow, an arc too short to read, a head that misses its target, and so on. Free room around the arc earns a small bonus. The arc-angle preference comes from 732 curved arrows measured in hand-drawn ChemDraw files: about 180° for chords under 1.1 bond lengths, 120° up to 2.5 bond lengths, and 90° beyond that. The lowest total wins. The arrows are re-chosen against each other for up to three sweeps. An S-shaped curve is tried only when every arc still crosses something.

Run `mechanism_step.py --explain-json` to record what `place()` actually weighed. [`examples/explain_arrow_placement.py`](examples/explain_arrow_placement.py) draws that record in four panels: the scene, every candidate coloured by score, the cost breakdown of the best candidates, and the finished ChemDraw drawing.

<p align="center"><img src="assets/explain/orgsyn_benzoin_step1_arrow1.png" alt="Four-panel explanation of how the cyanide-to-carbonyl arrow was placed" width="900"></p>

**Benzoin, arrow 1 (cyanide lone pair to carbonyl C).** Of 48 candidates, the 180° arc bowing to side − wins with a score of 16.3. The runner-up (150°, side +, 33.1) runs through the place reserved for the cyanide's minus charge (15 points under `label`). Most other candidates lose on `lone_pair`: the lone-pair dots would have to sit in a crowded place.

<p align="center"><img src="assets/explain/canonical_diels_alder_arrow1.png" alt="Four-panel explanation of how the dienophile pi-bond arrow was placed in the Diels-Alder example" width="900"></p>

**Diels–Alder, arrow 1 (dienophile π bond to the forming C–C bond).** Of 16 candidates, the arcs that cross a bond (`bond_cross`) or lie on their own bond (`own_bond`) score 50–72. The 120° arc (side −) wins with −4.4: its only part is the room bonus. The 90° arc next to it (−2.2) also pays 3 for the angle preference.

```bash
# Explain any arrow of any example (needs macOS ChemDraw 22)
CHEM_PY=.venv/bin/python .venv/bin/python examples/explain_arrow_placement.py --example canonical_diels_alder --arrow 1
```

`--explain-json` only records. On the Diels–Alder example, the PNG was byte-for-byte identical with and without it, and the `.cdxml` differed only in ChemDraw's temporary document name.

## Why This Exists
- **Strict Chemical Identity (`stereo_gate.py`)**: Catches unspecified stereocenters, racemic/relative enhanced-stereo leaks, and name-to-structure mismatches before anything is drawn.
- **Zero-Occlusion Curved Arrows (`curly_arrows.py`, `arrow_occlusion_gate.py`)**: Places editable ChemDraw curved arrows (2e & 1e fishhooks, `author` and `circled` geometric presets, two-lobe S-curve fallback) and audits every shaft and arrowhead against bonds, atom labels, lone pairs, radicals, and formal charges.
- **Anti-Clipping Margin Gate (`png_margin.py`)**: Enforces >= 28.8 pt margins on all four sides of every PNG and CDXML export.
- **Native macOS ChemDraw 22 + Full Offline Fallback**: Drives licensed macOS ChemDraw 22 via single-locked AppleScript (`cssrender-*` safe isolation that never closes user documents), or runs fully headless via RDKit (`CSS_NO_CHEMDRAW=1`) on macOS and Linux.
- **Clean-Room Open-Source Hygiene**: Contains zero copyrighted textbook problem sets, zero scanned images, and zero verbatim third-party prose (enforced on every CI run via `scripts/cleanroom_gate.py`).

## Quickstart
```bash
python3 -m venv .venv
.venv/bin/pip install rdkit pillow numpy networkx matplotlib pymupdf
export CHEM_PY="$(pwd)/.venv/bin/python"

# 1. Run the reproducible offline demo (L-menthol stereo gate, ACS-1996 render, margin gate)
bash examples/run_demo.sh

# 2. Generate the scaffold-locked scheme preview above
CSS_NO_CHEMDRAW=1 "$CHEM_PY" scripts/studio.py scheme --rows --bond-px 32 \
  --scaffold "O=C(O)c1ccccc1O" --scaffold-geometry-from "CC(=O)Oc1ccccc1C(=O)O" \
  --row "smiles=O=C(O)c1ccccc1O;number=1 || above=Ac2O;below=cat. H2SO4 || smiles=CC(=O)Oc1ccccc1C(=O)O;number=2" \
  --out scheme.png

# 3. Run the full offline self-test suite + clean-room gate
CSS_NO_CHEMDRAW=1 bash scripts/selftest.sh
"$CHEM_PY" scripts/cleanroom_gate.py
```

## Companion Open Mechanism Corpus
Looking for replay-verified organic and enzymatic electron-pushing datasets to pair with this skill?
- **[`polyketide/mechstage-db`](https://github.com/polyketide/mechstage-db)** (**1,378** replay-verified stages, **5,615** steps, **15,919** curved arrows across 7 open cohorts — EMBL-EBI M-CSA `CC BY 4.0`, *Organic Syntheses* OA, and primary DOI literature, zero bare `[H+]`)
- **[Live Online SVG Mechanism Explorer](https://polyketide.github.io/mechstage-db/)**

## Repository Layout
- `SKILL.md`: Agent skill manifest (compatible with Claude Code, Antigravity, and Codex).
- `scripts/`: Core standalone Python modules (`studio.py`, `stereo_gate.py`, `chemdraw_render.py`, `cdxml_scheme.py`, `mechanism_step.py`, `mechanism_cascade.py`, `curly_arrows.py`, `arrow_occlusion_gate.py`, `cage_layout.py`, `png_margin.py`, `svg2emf.py`, `emf2png.py`, `cleanroom_gate.py`, `selftest.sh`).
- `references/`: Concise engineering specifications and canonical public-domain model specs.
- `examples/`: 8 open-licensed examples (*Organic Syntheses* OA, EMBL-EBI M-CSA `CC BY 4.0`, and public-domain archetypes), `run_demo.sh` (offline), `render_gallery.py` and `explain_arrow_placement.py` (ChemDraw route).
- `assets/`: Metadata-stripped offline demo previews (`demo_menthol.png`, `demo_scheme.png`), the ChemDraw gallery (`gallery/*.png` + `*.cdxml`, `gallery_overview.png`) and the placement explainers (`explain/*.png`).
- `THIRD_PARTY_NOTICES.md` & `DATA_GOVERNANCE_AND_TAKEDOWN.md`: Attribution and governance policy.
