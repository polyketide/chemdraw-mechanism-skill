---
name: chemdraw-mechanism-skill
version: 1.4.0
description: >-
  Local-first organic & bioorganic structure, reaction-scheme, and curved-arrow mechanism
  drawing toolkit for AI agents. Drives RDKit ACS-1996, optional EPAM Indigo, optional PyMOL 3D,
  and licensed macOS ChemDraw 22 (via AppleScript) with strict stereochemistry gating,
  zero-occlusion curved-arrow checking, and 4-side >= 28.8 pt margin enforcement.
---

# chemdraw-mechanism-skill

Local-first chemical structure, reaction-scheme, and curved-arrow mechanism renderer for AI coding agents.

## Capabilities
- **2D Structures (`studio.py draw`)**: ACS Document 1996 proportions via RDKit, optional Indigo CDXML backend, or native macOS ChemDraw 22.
- **Stereochemistry & Identity Gate (`stereo_gate.py`)**: Refuses undefined tetrahedral stereocenters unless explicitly declared by atom index, withholds single-enantiomer InChIKeys for racemic/relative enhanced stereo (`|&1:..|`, `|o1:..|`), and writes `.identity.json` sidecars.
- **Reaction Schemes (`cdxml_scheme.py`, `reaction_scheme.py`)**: Multi-step synthesis routes and multi-row stereodivergence panels with measured bond-length normalization (`normalize_bond_length.py`) and scaffold locking (`--template`).
- **Curved-Arrow Mechanisms (`mechanism_step.py`, `mechanism_cascade.py`, `curly_arrows.py`, `arrow_occlusion_gate.py`)**:
  - 2-electron (double-barb) and 1-electron (fishhook) curved arrows in editable `.cdxml` or offline PNG overlay mode;
  - Two built-in geometric house presets: `--style author` (default plain charges + lone-pair dots) and `--style circled` (circled `(+)`/`(-)` charges with calibrated arc schedule);
  - Zero-occlusion geometric auditing against bonds, atoms, labels, lone pairs, radicals, brackets, and formal charges.
- **Placement Explainer (`mechanism_step.py --explain-json`, `examples/explain_arrow_placement.py`)**: records every candidate arc `curly_arrows.place()` scored and why the drawn one won; opt-in, changes nothing in the figure. Gallery of all open examples: `examples/render_gallery.py` → `assets/gallery/`.
- **Four-Side Margin Gate (`png_margin.py`)**: Automatically measures and pads exported PNGs to >= 28.8 pt on every edge to prevent label clipping.
- **23 Clean-Room MIT Validators (`scripts/validators/run_all_validators.py`, v1.4.0)**: Zero-dependency suite covering CDXML round-trip (`cdxml_common.py`, `cdxml_roundtrip.py`), pre-render naked `[H+]` interception (`proton_gate.py`), CDXML layout/markup/face=96/row_gaps_bl/label-flip & anti-stale gating (`cdxml_layout_gate.py`), IUPAC 2008 top-level bond/label geometry (`iupac_gr16_checker.py`, `iupac_gr_ext_checker.py`, `iupac_gr212_conflict_checker.py`), cofactor two-tier expansion (`cofactor_twotier.py`), radical/pericyclic/metallocluster checks (`radical_sam_epf_checker.py`, `pericyclase_checker.py`, `biosyn_cofactor_checker.py`, `biosyn_diagram_{core,a,b,c}.py`, `metallocluster_templates.py`), cross-step cascade consistency & organic mechanism anti-patterns (`cascade_consistency_checker.py`, `org_mech_antipatterns.py`, `sugar_peptide_np_checker.py`), caged-bond crossing halos (`cage_perspective_halo.py`), and protein-residue active-site layers + 9 `ASR-*` gates (incl. `ASR-DATIVE-DIR`) (`residue_layer.py`, `golden_active_site_builder.py`, `asr_checker.py`).
- **Deterministic RDKit CIP `E/Z` `BondDir` Solver (`scripts/rdkit_ez_bonddir.py`, optional RDKit)**: Applies discrete `{bond_idx: "E" | "Z"}` assignments onto `STEREONONE` double bonds (acyclic and `>=8`-membered rings) using `ENDUPRIGHT`/`ENDDOWNRIGHT` basis backtracking while verifying `InChIKey[:14]`, tetrahedral stereocenter count, unchanged pre-existing `E/Z` bonds, and SMILES round-trip stereochemistry.
- **Active-Site & Metalloenzyme Vector Examples (`examples/build_authentic_v13_examples.py` → `assets/examples_v12/`)**: 7 standalone SVG + editable CDXML examples (Ser-His-Asp triad, PLP–Lys Schiff base, Cys acyl-enzyme, ACP–Ppant tether, `[4Fe–4S]` Radical SAM cubane, P450 Compound I, 2-His-1-carboxylate facial triad) plus 3 ChemDraw 22 live round-trip probe CDXMLs (`examples/cd22_roundtrip_probes/`).

## Quick Commands
```bash
# 1. Validate stereochemistry & emit canonical SMILES / InChIKey
python3 scripts/stereo_gate.py --smiles "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O" --name "L-menthol"

# 2. Draw an ACS-1996 2D structure
python3 scripts/studio.py draw --smiles "CC(=O)Oc1ccccc1C(=O)O" --legend "Aspirin" --out aspirin.png

# 3. Draw an elementary curved-arrow mechanism step (offline overlay or macOS ChemDraw 22)
python3 scripts/studio.py mechanism --smiles "O=Cc1ccccc1.[C-]#N" \
  --arrow "from=atom:8,to=atom:1" --arrow "from=bond:0-1,to=atom:0" --out step.png

# 4. Run full offline self-test, 23-validator suite, RDKit E/Z solver & clean-room gate
CSS_NO_CHEMDRAW=1 bash scripts/selftest.sh
python3 scripts/validators/run_all_validators.py
python3 scripts/rdkit_ez_bonddir.py --selftest
python3 scripts/cleanroom_gate.py
```

## Offline & Privacy Guarantee
- 100% local by default; zero structures leave the machine.
- Online name lookup (`name2smiles.py --online`) is opt-in only and rate-limited.
- Set `CSS_NO_CHEMDRAW=1` in CI or headless environments to exercise all offline gates without launching ChemDraw 22.
