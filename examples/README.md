# Examples — Walkthrough Guide (v1.3.0)

This directory contains runnable examples for **chemdraw-mechanism-skill**. It covers the open gallery, the v1.3.0 RCSB-PDB-verified active-site and metalloenzyme examples, the clean-room validator suite, and the ChemDraw 22 round-trip probes.

- **Repository:** <https://github.com/polyketide/chemdraw-mechanism-skill> (MIT, v1.3.0)
- **CI:** `.github/workflows/ci.yml`
- **Docs / Pages:** <https://polyketide.github.io/chemdraw-mechanism-skill/>
- **Companion open corpus:** [mechstage-db](https://github.com/polyketide/mechstage-db)
  - 1,378 replay-verified stages, 5,615 steps and 15,919 curved arrows across 7 open cohorts.
  - [Live explorer](https://polyketide.github.io/mechstage-db/)

All commands below run from the **repository root** with plain `python3`. The validators need no external dependencies.

---

## Contents

1. [Quick Start](#0-quick-start)
2. [Reproducing the 7 v1.3.0 Active-Site & Metalloenzyme Examples](#1-reproducing-the-7-v130-active-site--metalloenzyme-examples)
3. [Step-by-Step CLI Examples](#2-step-by-step-cli-examples)
4. [ChemDraw 22 Live Round-Trip Probes](#3-chemdraw-22-live-round-trip-probes)
5. [Existing Open Gallery (v1.1.1)](#4-existing-open-gallery-v111)
6. [Standards & Provenance](#5-standards--provenance)

---

## 0. Quick Start

```bash
git clone https://github.com/polyketide/chemdraw-mechanism-skill.git
cd chemdraw-mechanism-skill

# 1) Run the full clean-room validator suite
python3 scripts/validators/run_all_validators.py

# 2) Regenerate the 7 v1.3.0 authentic SVG+CDXML examples
python3 examples/build_authentic_v13_examples.py
```

Expected results:

- **Step 1:** `22/22 PASS`, `590/590 assertions`.
- **Step 2:** 7 SVG+CDXML examples written to `assets/examples_v12/`, with zero errors across all 6 CDXML gates and margins >= 38.6 pt.

---

## 1. Reproducing the 7 v1.3.0 Active-Site & Metalloenzyme Examples

```bash
python3 examples/build_authentic_v13_examples.py
```

**What happens:**

- Each example is built and written to `assets/examples_v12/` as `.svg` + `.cdxml`.
- Golden 01 also ships a `.spec.json` and an `.asr_sidecar.json`.
- Every CDXML passes all 6 CDXML gates with **zero errors** (including `ASR-DATIVE-DIR`).
- The script reports one line per example and finishes with a zero-error summary.

| # | File (`assets/examples_v12/`) | Demonstrates | Key rules / gates satisfied |
|---|---|---|---|
| 1 | `golden_01_serine_protease_triad.svg` (+ `.cdxml`, `.spec.json`, `.asr_sidecar.json`) | Ser195–His57–Asp102 catalytic triad with oxyanion hole (Gly193/Ser195 NH) & dashed nucleophilic approach arrow (`PDB:1ACB` chain E, 2.0 Å: `2.95 Å` / `2.87 Å`). | `ExternalConnectionPoint` wavy-curve truncations with zero bond `Display="Wavy"` collision. Passes all 9 `ASR-*` gates plus `GR12.3-POCKET-ARROW`. |
| 2 | `golden_02_plp_lys_schiff_base.svg` | Full PLP–Lys258 internal aldimine (C2-Me, C3-O⁻, C4' iminium, C5'-phosphate), Asp222 salt bridge (`2.62 Å`), intramolecular H-bond (`2.68 Å`), Tyr225 phenol (`2.76 Å`) (`PDB:1AJS` chain B, 1.60 Å). | Active end expanded; Asp222 salt bridge drawn non-covalently (`GR7-001`), zero ring double-bond errors. |
| 3 | `golden_03_cys_acyl_enzyme.svg` | Papain Cys25–His159–Asn175 covalent thioester acyl-enzyme, Gln19/Cys25 oxyanion hole, Asn175 amide (`2.55 Å`), and non-bonded dashed resting-state `S···Nδ1` (`3.80 Å*`, `PDB:1PPN` chain A, 1.60 Å). | Explicit resting-state caveat (`ASR-COV`, `ASR-HB`). |
| 4 | `golden_04_acp_ppant_tether.svg` | Full ACP–Ser36 phosphopantetheine malonyl thioester arm with RDKit-verified `(2R)`-pantoate dashed hash stereocenter and solid ACP domain link. | Avoids the ChemDraw nickname trap where `ACP` expands to Ala-Cys-Pro. |
| 5 | `rsam_4fe4s.svg` | Tilted 3D `[4Fe–4S]` Radical SAM cubane with 3× Cys thiolate (`2.25–2.31 Å`) and complete L-Met/β-D-Ado (`C4'(S)`; nominal `PDB:1R30` chain A, 3.40 Å). | `CrossingBonds` + white halo; strictly inward bidentate `SAM.N→Fe2` (`2.35 Å`) and `SAM.O⁻→Fe2` (`2.51 Å`) `Order="dative"` arrows (`ASR-DATIVE-DIR`). |
| 6 | `p450_cpd_i.svg` | P450 Compound I (`[Por•⁺]Fe(IV)=O`): closed 20C+4N protoporphyrin IX tilted 32°, exact 4 Me / 2 vinyl / 2 propionate, axial Cys357 thiolate (`2.23 Å`; Fe–O₂ scaffold `PDB:1DZ8`, 1.90 Å). | Valence-asserted 11 double bonds; 4 uniform inward `N→Fe` arrows; axial white break halos. |
| 7 | `facial_triad.svg` | Non-heme `Fe(II)` 2-His-1-carboxylate facial triad (`TauD`) resting `Fe(II)·2-OG` complex with unoccupied `open O₂ site` (`PDB:1OS7` chain D, 2.50 Å: `2.29/2.43/2.37/1.97/2.46 Å`). | Uniform inward coordination arrows; zero `Fe(IV)=O` + intact `2-OG` contradiction. |

---

## 2. Step-by-Step CLI Examples

All validators live in `scripts/validators/`.

Every validator also runs its own built-in self-test when invoked with no arguments, for example:

```bash
python3 scripts/validators/proton_gate.py
```

### 2.1 `proton_gate.py` — block bare `[H+]`

```bash
python3 scripts/validators/proton_gate.py --smiles "CC(=O)O.[H+]" --mode enzyme
```

**Expected output:**

- **Result:** BLOCKED. A bare `[H+]` was detected. Free protons are never drawn.
- **Compliant carrier rewrites offered (3):**
  1. General base/acid: `B:` / `BH+`
  2. Solvent: `H2O` / `H3O+`
  3. Enzyme residue: His / Asp / Glu / Lys. In `--mode enzyme`, the residue carrier is the recommended choice.
- **Self-test:** 18/18.

### 2.2 `asr_checker.py` — active-site representation gates

```bash
python3 scripts/validators/asr_checker.py \
  --cdxml assets/examples_v12/golden_01_serine_protease_triad.cdxml \
  --spec  assets/examples_v12/golden_01_serine_protease_triad.spec.json
```

**Expected output:** PASS on all 8 `ASR-*` gates plus `GR12.3-POCKET-ARROW`, with zero errors.

| Gate | Checks |
|---|---|
| `ASR-TRUNC` | Residue truncations use an `ExternalConnectionPoint` and a wavy `<curve>`. |
| `ASR-ID` | Residue identifiers are present (Ser195, His57, Asp102). |
| `ASR-LABEL` | Residue labels are legible. |
| `ASR-PROT` | Protonation states are consistent. |
| `ASR-RELAY` | The proton relay runs Asp→His→Ser. |
| `ASR-COV` | Covalent bonds appear only where the spec declares them. |
| `ASR-HB` | H-bond graphics are present and correctly drawn. |
| `ASR-DIST` | Distances are consistent with the provenance (`PDB:1ACB`, 2.8 Å). |
| `GR12.3-POCKET-ARROW` | Arrows respect the pocket arc. |

- **Self-test:** 27/27.

### 2.3 IUPAC geometry & label checkers

```bash
python3 scripts/validators/iupac_gr16_checker.py
python3 scripts/validators/iupac_gr212_conflict_checker.py
python3 scripts/validators/iupac_gr_ext_checker.py
```

- **`iupac_gr16_checker.py`** (10/10)
  - Measures the real coordinates of **top-level** bonds to check bond spacing.
  - Deliberately skips nested Nickname superatom trees, so abbreviations cannot cause false hits.
- **`iupac_gr212_conflict_checker.py`** (24/24) checks:
  - Me/CH3 label consistency.
  - Bare terminal carbon labels.
  - Collinear and offset labels.
  - Stretched bonds. This check is aware of crossings and metal bonds, so cluster bonds are not falsely flagged.
- **`iupac_gr_ext_checker.py`** (19/19) applies extended IUPAC 2008 graphical-representation rules.

Pass `--cdxml <file>` to check your own drawing.

### 2.4 `cofactor_twotier.py` — `side_arc` vs `mechanism` panels

```bash
python3 scripts/validators/cofactor_twotier.py
```

This checker enforces two drawing tiers for 10 cofactors:

- **`side_arc`:** the cofactor stays **abbreviated** (for example NADPH → NADP⁺ on a side arc).
- **`mechanism`:** the panel must **expand the active end**, so the arrows have real atoms to start and end on.

**Expected output:** 39/39 PASS. An unexpanded cofactor inside a mechanism panel is reported as a violation.

### 2.5 `cascade_consistency_checker.py`

```bash
python3 scripts/validators/cascade_consistency_checker.py
```

Checks consistency across multiple steps:

- **Acid/base bookkeeping:** a base protonated in step *n* must appear as its conjugate acid later.
- **Carbocation stability guard:** flags rearrangements to a less stable cation that lack justification.
- **Pericyclic arrow chirality:** curved arrows must run consistently clockwise or counter-clockwise.

**Expected output:** 20/20 PASS.

### 2.6 `cage_perspective_halo.py`

```bash
python3 scripts/validators/cage_perspective_halo.py
```

Checks two things in caged polycycles:

- **Crossing halos:** back bonds that cross front bonds receive a white halo based on z-depth.
- **Delocalisation arcs:** `GR6-CURVE-*` checks enforce arc hygiene (endpoints, curvature, no overlap with bonds).

**Expected output:** 17/17 PASS.

### 2.7 `cdxml_roundtrip.py`

```bash
python3 scripts/validators/cdxml_roundtrip.py
```

- Parses CDXML back into the abstract mechanism step (atoms, bonds, charges and arrow source/sink).
- Checks fidelity against the original step.

**Expected output:** 15/15 PASS, with no loss of arrows or charges.

### 2.8 `run_all_validators.py` — the full suite

```bash
python3 scripts/validators/run_all_validators.py
```

**Expected output:** one PASS line per validator, then the summary **20/20 PASS, 461/461 assertions**. CI runs the same command (`.github/workflows/ci.yml`).

| Group | Validator | Assertions |
|---|---|---|
| Core / round-trip | `cdxml_common.py` | 27 |
| | `cdxml_roundtrip.py` | 15 |
| | `proton_gate.py` | 18 |
| IUPAC 2008 | `iupac_gr16_checker.py` | 10 |
| | `iupac_gr_ext_checker.py` | 19 |
| | `iupac_gr212_conflict_checker.py` | 24 |
| Enzyme / cofactor / radical / pericyclic | `radical_sam_epf_checker.py` | 38 |
| | `pericyclase_checker.py` | 24 |
| | `biosyn_cofactor_checker.py` | 37 |
| | `biosyn_diagram_core.py` | 28 |
| | `biosyn_diagram_a.py` | 25 |
| | `biosyn_diagram_b.py` | 25 |
| | `biosyn_diagram_c.py` | 21 |
| | `cofactor_twotier.py` | 39 |
| | `metallocluster_templates.py` | 20 |
| | `cascade_consistency_checker.py` | 20 |
| Cages / active sites | `cage_perspective_halo.py` | 17 |
| | `residue_layer.py` | 14 |
| | `golden_active_site_builder.py` | 13 |
| | `asr_checker.py` | 27 |
| **Total** | **20 validators** | **461** |

---

## 3. ChemDraw 22 Live Round-Trip Probes

The probes live in `examples/cd22_roundtrip_probes/`. They are minimal files for manual verification in a licensed copy of **ChemDraw 22 on macOS**. ChemDraw is not required for anything else in this repository.

**Procedure for each probe:**

1. Open the probe in ChemDraw 22.
2. Save it as a new CDXML file.
3. Export it to SMILES.
4. Inspect the results against the checklist below.

### `probe_01_external_connection_point.cdxml`

- [ ] The truncation point is shown as a wavy curve, with no stray atom label.
- [ ] After saving, the node is still `NodeType="ExternalConnectionPoint"`. It has not been converted to a carbon or a generic `R`.
- [ ] The residue fragment has not been merged into a bond with `Display="Wavy"`.
- [ ] The SMILES export treats the cut as an attachment point and does not add a phantom methyl group.

### `probe_02_order_hydrogen.cdxml`

- [ ] The H-bond is drawn dashed and is not rendered as a covalent single bond.
- [ ] After saving, the bond still has `Order="hydrogen"`.
- [ ] The SMILES export splits the molecule at the H-bond, giving two dot-separated components.

### `probe_03_order_dative.cdxml`

- [ ] The dative bond is rendered with its arrowhead pointing from the donor to the metal.
- [ ] After saving, the bond still has `Order="dative"`. It has not been rewritten as `Order="1"`.
- [ ] The donor N stays neutral, with no formal charge added by ChemDraw.
- [ ] The SMILES export keeps the ligand intact. Note whether the dative bond is dropped or written as a single bond.

Please report any deviations as a GitHub issue, including the ChemDraw build number.

---

## 4. Existing Open Gallery (v1.1.1)

```bash
python3 examples/render_gallery.py          # regenerates assets/gallery/*.png + gallery_overview.png
python3 examples/explain_arrow_placement.py # writes assets/explain/*_arrow1.png
bash    examples/run_demo.sh                # demo_menthol.png + demo_scheme.png
```

### Gallery (`assets/gallery/`)

| Source | Image |
|---|---|
| Canonical | [`canonical_diels_alder.png`](../assets/gallery/canonical_diels_alder.png) |
| Canonical | [`canonical_dmapp_ionization.png`](../assets/gallery/canonical_dmapp_ionization.png) |
| Organic Syntheses (OA) | [`orgsyn_benzoin_step1.png`](../assets/gallery/orgsyn_benzoin_step1.png) |
| Organic Syntheses (OA) | [`orgsyn_fischer_ester_activation.png`](../assets/gallery/orgsyn_fischer_ester_activation.png) |
| Organic Syntheses (OA) | [`orgsyn_grignard_ester_step1.png`](../assets/gallery/orgsyn_grignard_ester_step1.png) |
| M-CSA (CC BY 4.0) | [`mcsa_0001_glutamate_racemase_model.png`](../assets/gallery/mcsa_0001_glutamate_racemase_model.png) |
| M-CSA (CC BY 4.0) | [`mcsa_0002_serine_protease_model.png`](../assets/gallery/mcsa_0002_serine_protease_model.png) |
| M-CSA (CC BY 4.0) | [`mcsa_0003_chorismate_claisen.png`](../assets/gallery/mcsa_0003_chorismate_claisen.png) |

### Overview, demos and arrow-placement explainers

- Overview: [`assets/gallery_overview.png`](../assets/gallery_overview.png)
- Demos:
  - [`assets/demo_menthol.png`](../assets/demo_menthol.png)
  - [`assets/demo_scheme.png`](../assets/demo_scheme.png)
- Arrow-placement explainers:
  - [`assets/explain/orgsyn_benzoin_step1_arrow1.png`](../assets/explain/orgsyn_benzoin_step1_arrow1.png)
  - [`assets/explain/canonical_diels_alder_arrow1.png`](../assets/explain/canonical_diels_alder_arrow1.png)

---

## 5. Standards & Provenance

- **IUPAC 2008 Recommendations** on graphical representation of chemical structures. Implemented as clean-room rule checks; no rule text is copied.
- **EMBL-EBI M-CSA** (CC BY 4.0): source of the enzyme mechanism models.
- **Organic Syntheses** (open access): source of the synthetic examples.
- **RCSB PDB entry 1ACB**: public structure used for the serine-protease triad provenance tag.

All code and validators are original clean-room engineering under the MIT license.
