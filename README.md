# chemdraw-mechanism-skill

[![CI](https://github.com/polyketide/chemdraw-mechanism-skill/actions/workflows/ci.yml/badge.svg)](https://github.com/polyketide/chemdraw-mechanism-skill/actions/workflows/ci.yml)
[![Pages](https://img.shields.io/badge/GitHub_Pages-Live_Showcase-0969da?logo=github)](https://polyketide.github.io/chemdraw-mechanism-skill/)
[![Release](https://img.shields.io/github/v/release/polyketide/chemdraw-mechanism-skill?display_name=tag)](https://github.com/polyketide/chemdraw-mechanism-skill/releases/tag/v1.4.0)
[![Companion DB](https://img.shields.io/badge/Companion_Corpus-mechstage--db_(1,378_stages)-0a6a44)](https://polyketide.github.io/mechstage-db/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**`chemdraw-mechanism-skill`** is a clean-room, local-first AI Agent Skill and Python CLI toolkit for publication-grade 2D chemical structures, scaffold-locked reaction schemes, and zero-occlusion curved-arrow electron-pushing mechanisms.

**Live showcase:** <https://polyketide.github.io/chemdraw-mechanism-skill/>

---

## What's New in v1.4.0: CDXML Layout/Markup Gate (#23) & Deterministic RDKit `E/Z` Solver

[![Validators](https://img.shields.io/badge/Validators-23%2F23_PASS-2ea44f)](scripts/validators/run_all_validators.py)
[![Assertions](https://img.shields.io/badge/Assertions-616%2F616-2ea44f)](scripts/validators/)
[![Examples](https://img.shields.io/badge/Active--Site_Examples-7_SVG%2BCDXML-8250df)](assets/examples_v12/)
[![CDXML Gates](https://img.shields.io/badge/CDXML_Gates-0_errors_across_6-2ea44f)](examples/README.md)
[![Dependencies](https://img.shields.io/badge/Validator_Deps-zero-lightgrey)](scripts/validators/)
[![Proton Gate](https://img.shields.io/badge/bare_%5BH%2B%5D-0-critical)](scripts/validators/proton_gate.py)

v1.4.0 adds the 23rd zero-dependency validator **`scripts/validators/cdxml_layout_gate.py`** (26/26 checks: `face & 96` Formula bitmask, native `_{...}`/`^{...}` markup hygiene, `row_gaps_bl` override detection, collision-aware `LabelDisplay` `Left ↔ Right` flipper, and anti-stale mtime guard), adds the deterministic **`scripts/rdkit_ez_bonddir.py`** CIP `E/Z` `BondDir` solver (acyclic & `>=8`-membered rings, optional RDKit), fixes the stdlib-only benzyl cation regex in `cascade_consistency_checker.py`, and expands the **23-module clean-room validator suite** to **616/616 assertions**.

### v1.3.0 Example Gallery (SVG + editable CDXML)

Built from **RCSB-PDB-verified coordinates** (`1ACB`, `1AJS`, `1PPN`, `1R30`, `1DZ8`, `1OS7`) with `ASR-DATIVE-DIR` checking (`donor B → metal E`); full notes are in [`examples/README.md`](examples/README.md).

<table>
<tr>
<td align="center" valign="top" width="50%">
<img src="assets/examples_v12/golden_01_serine_protease_triad.svg" width="380" alt="Ser195–His57–Asp102 serine protease catalytic triad with oxyanion hole"><br>
<b>01 · Serine protease catalytic triad</b><br>
Complete His57 imidazole, Asp102 carboxylate, oxyanion hole (Gly193/Ser195 NH), dashed nucleophilic approach arrow, and <code>ExternalConnectionPoint</code> wavy truncations. Real crystal distances: <code>PDB:1ACB</code> chain E (2.0 Å): <code>2.95 Å</code> / <code>2.87 Å</code>.<br>
<sub><a href="assets/examples_v12/golden_01_serine_protease_triad.cdxml">.cdxml</a> · <a href="assets/examples_v12/golden_01_serine_protease_triad.spec.json">.spec.json</a> · <a href="assets/examples_v12/golden_01_serine_protease_triad.asr_sidecar.json">.asr_sidecar.json</a></sub>
</td>
<td align="center" valign="top" width="50%">
<img src="assets/examples_v12/golden_02_plp_lys_schiff_base.svg" width="380" alt="PLP–Lys258 internal aldimine Schiff base with Tyr225 and Asp222 salt bridge"><br>
<b>02 · PLP–Lys258 internal aldimine</b><br>
Full PLP cofactor (C2-Me, C3-O⁻, C4' iminium, C5'-phosphate), Asp222 salt bridge (<code>2.62 Å</code>), intramolecular H-bond (<code>2.68 Å</code>), and complete Tyr225 phenol (<code>2.76 Å</code>). Source: <code>PDB:1AJS</code> chain B (1.60 Å, LLP258).<br>
<sub><a href="assets/examples_v12/golden_02_plp_lys_schiff_base.cdxml">.cdxml</a></sub>
</td>
</tr>
<tr>
<td align="center" valign="top" width="50%">
<img src="assets/examples_v12/golden_03_cys_acyl_enzyme.svg" width="380" alt="Papain Cys25–His159–Asn175 thioester acyl-enzyme with oxyanion hole"><br>
<b>03 · Papain acyl-enzyme intermediate</b><br>
Cys25 covalent thioester, Gln19/Cys25 oxyanion hole, Asn175 amide (<code>2.55 Å</code>), and non-bonded dashed resting-state <code>S···Nδ1</code> contact (<code>3.80 Å*</code>). Source: <code>PDB:1PPN</code> chain A (1.60 Å).<br>
<sub><a href="assets/examples_v12/golden_03_cys_acyl_enzyme.cdxml">.cdxml</a></sub>
</td>
<td align="center" valign="top" width="50%">
<img src="assets/examples_v12/golden_04_acp_ppant_tether.svg" width="380" alt="ACP–Ser36 phosphopantetheine malonyl thioester arm"><br>
<b>04 · ACP–Ser36 Ppant malonyl thioester</b><br>
Complete covalent prosthetic arm with RDKit-verified <code>(2R)</code>-pantoate dashed hash stereocenter and solid ACP domain link (avoids the ChemDraw <code>ACP</code> → Ala-Cys-Pro trap).<br>
<sub><a href="assets/examples_v12/golden_04_acp_ppant_tether.cdxml">.cdxml</a></sub>
</td>
</tr>
<tr>
<td align="center" valign="top" width="50%">
<img src="assets/examples_v12/rsam_4fe4s.svg" width="380" alt="Radical SAM [4Fe-4S] tilted cubane with complete SAM chelation"><br>
<b>05 · Radical SAM <code>[4Fe–4S]</code> cubane</b><br>
Tilted 3D cubane with white crossing halos, 3× Cys thiolate (<code>2.25–2.31 Å</code>), inward bidentate <code>SAM.N→Fe2</code> (<code>2.35 Å</code>) &amp; <code>SAM.O⁻→Fe2</code> (<code>2.51 Å</code>) arrows, and full L-Met/β-D-Ado (<code>C4'(S)</code>; nominal <code>PDB:1R30</code> 3.40 Å).<br>
<sub><a href="assets/examples_v12/rsam_4fe4s.cdxml">.cdxml</a></sub>
</td>
<td align="center" valign="top" width="50%">
<img src="assets/examples_v12/p450_cpd_i.svg" width="380" alt="Cytochrome P450 Compound I Fe(IV)=O protoporphyrin IX with axial Cys357"><br>
<b>06 · P450 Compound I (<code>[Por•⁺]Fe(IV)=O</code>)</b><br>
Closed 20C+4N protoporphyrin IX tilted 32° (valence-asserted 11 double bonds, exact 4 Me / 2 vinyl / 2 propionate), 4 uniform <code>N→Fe</code> arrows, and axial Cys357 thiolate (<code>2.23 Å</code>; Fe–O₂ scaffold <code>PDB:1DZ8</code>, 1.90 Å).<br>
<sub><a href="assets/examples_v12/p450_cpd_i.cdxml">.cdxml</a></sub>
</td>
</tr>
<tr>
<td align="center" valign="top" width="50%">
<img src="assets/examples_v12/facial_triad.svg" width="380" alt="TauD non-heme Fe(II) 2-His-1-carboxylate facial triad with 2-OG and open O2 site"><br>
<b>07 · Non-heme Fe(II) facial triad (TauD)</b><br>
Resting <code>Fe(II)·2-OG</code> complex with unoccupied <code>open O₂ site</code>, complete His99/His255 imidazoles, Asp101, and bidentate AKG504. Source: <code>PDB:1OS7</code> chain D (2.50 Å: <code>2.29/2.43/2.37/1.97/2.46 Å</code>).<br>
<sub><a href="assets/examples_v12/facial_triad.cdxml">.cdxml</a></sub>
</td>
<td align="center" valign="top" width="50%">
<b>ChemDraw 22 minimal round-trip probes</b><br><br>
<a href="examples/cd22_roundtrip_probes/probe_01_external_connection_point.cdxml"><code>probe_01_external_connection_point.cdxml</code></a><br>
<a href="examples/cd22_roundtrip_probes/probe_02_order_hydrogen.cdxml"><code>probe_02_order_hydrogen.cdxml</code></a><br>
<a href="examples/cd22_roundtrip_probes/probe_03_order_dative.cdxml"><code>probe_03_order_dative.cdxml</code></a><br><br>
<sub>Each probe is the smallest file that tests one ChemDraw 22 open-and-save round-trip of a single CDXML feature. See <a href="examples/README.md">examples/README.md</a>.</sub>
</td>
</tr>
</table>

Reproduce all 7 SVGs &amp; CDXMLs offline:

```bash
python3 examples/build_authentic_v13_examples.py
```

---

## 23-Module Zero-Dependency Validator Suite

All validators are clean-room, MIT-licensed modules in [`scripts/validators/`](scripts/validators/). They need **no external dependencies** (measured below with RDKit enabled; `iupac_gr16_checker.py` skips 2 RDKit checks in pure stdlib mode).

```bash
python3 scripts/validators/run_all_validators.py
# -> 23/23 PASS, 616/616 assertions (with RDKit)
```

| Category | Module | Assertions | Focus |
| :--- | :--- | :---: | :--- |
| **Core, Round-trip & Layout** | `cdxml_common.py` | 27/27 | Shared CDXML parsing and geometry primitives |
| | `cdxml_roundtrip.py` | 15/15 | Lossless write → read → write round-trip |
| | `proton_gate.py` | 18/18 | Zero bare `[H+]`. Three compliant carrier rewrites: `B:/BH+`, solvent `H2O/H3O+`, enzyme `His/Asp/Glu/Lys` |
| | `cdxml_layout_gate.py` | 26/26 | `face & 96` Formula bitmask, native `_{...}`/`^{...}` markup hygiene, `row_gaps_bl` overrides, `LabelDisplay` `Left ↔ Right` flipper, anti-stale mtime guard |
| **IUPAC 2008 Geometry & Labels** | `iupac_gr16_checker.py` | 10/10 | Measures actual top-level bond coordinates; skips nested Nickname superatom trees |
| | `iupac_gr_ext_checker.py` | 19/19 | Extended graphical-representation rules |
| | `iupac_gr212_conflict_checker.py` | 24/24 | Me/CH3 consistency, bare-C terminal check, collinear/offset labels, stretched-bond check that is aware of crossings and metal bonds |
| **Enzymology, Cofactors & Cascades** | `radical_sam_epf_checker.py` | 38/38 | Radical SAM electron-pushing form |
| | `pericyclase_checker.py` | 24/24 | Pericyclic enzyme mechanisms |
| | `biosyn_cofactor_checker.py` | 37/37 | Cofactor depiction rules |
| | `biosyn_diagram_core.py` | 28/28 | Biosynthetic diagram core |
| | `biosyn_diagram_a.py` | 25/25 | Biosynthetic diagram set A |
| | `biosyn_diagram_b.py` | 25/25 | Biosynthetic diagram set B |
| | `biosyn_diagram_c.py` | 21/21 | Biosynthetic diagram set C |
| | `cofactor_twotier.py` | 39/39 | Abbreviated side-arc form vs. expanded active-end mechanism panel, for 10 cofactors |
| | `metallocluster_templates.py` | 20/20 | Metallocluster templates |
| | `cascade_consistency_checker.py` | 20/20 | Cross-step acid/base consistency, carbocation-stability guard, CW/CCW chirality of pericyclic arrows |
| | `org_mech_antipatterns.py` | 60/60 | Organic mechanism anti-patterns (`MECH-AP-*`) |
| | `sugar_peptide_np_checker.py` | 67/67 | Amino acid, peptide, carbohydrate, terpene, steroid, and polyketide checks |
| **Caged Polycycles & Protein-Residue Active Sites** | `cage_perspective_halo.py` | 17/17 | Halos where z-depth back bonds cross, plus `GR6-CURVE-*` delocalization-arc hygiene |
| | `residue_layer.py` | 14/14 | `ExternalConnectionPoint` + wavy `<curve>` truncation, pocket arcs, H-bond / salt-bridge / π–π centroid graphics, 3-tier Ppant |
| | `golden_active_site_builder.py` | 13/13 | Builder for the golden active-site examples |
| | `asr_checker.py` | 29/29 | 9 `ASR-*` gates (incl. `ASR-DATIVE-DIR`) + `GR12.3-POCKET-ARROW` |
| **Total** | **23 modules** | **616/616** | **23/23 PASS** |

### Key Design Rules

- **3-way `Display="Wavy"` decoupling.** Residue truncations use an `ExternalConnectionPoint` plus a separate wavy `<curve>`. Bond-level `Display="Wavy"` therefore never collides with the truncation mark or with stereo wavy bonds.
- **Nested superatom coordinate isolation.** Geometry checkers measure only top-level bond coordinates. Nested Nickname superatom trees are skipped, so their internal coordinates cannot produce false bond-length or angle results.
- **`ASR-*` 8 gates.** `asr_checker.py` enforces `ASR-TRUNC`, `ASR-ID`, `ASR-LABEL`, `ASR-PROT`, `ASR-RELAY`, `ASR-COV`, `ASR-HB`, and `ASR-DIST`, plus `GR12.3-POCKET-ARROW`.
- **`dative` vs `GR8` main-group split.** Neutral donor → metal bonds (His-N, SAM amino N) use `Order="dative"`. Anionic ligands (Cys-S⁻, carboxylato O⁻) use `Order="1"`. Main-group bonding follows the separate IUPAC 2008 `GR8` rules.
- **Zero bare `[H+]`.** Every proton transfer names its carrier: a base `B:/BH+`, solvent `H2O/H3O+`, or an enzyme residue (`His/Asp/Glu/Lys`).
- **Non-covalent ≠ covalent.** Salt bridges (`GR7-001`) and hydrogen bonds are drawn as interaction graphics, never as bonds.

---

## Quickstart

```bash
git clone https://github.com/polyketide/chemdraw-mechanism-skill.git
cd chemdraw-mechanism-skill

# 1. Offline self-test (no ChemDraw required)
CSS_NO_CHEMDRAW=1 python3 scripts/studio.py selftest

# 2. Full 23-module validator suite  -> 23/23 PASS, 616/616 assertions (with RDKit)
python3 scripts/validators/run_all_validators.py

# 3. Reproduce the 7 authentic active-site / metalloenzyme SVGs + CDXMLs
python3 examples/build_authentic_v13_examples.py

# 4. Individual gates & deterministic E/Z BondDir solver
python3 scripts/validators/proton_gate.py --selftest       # zero bare [H+]
python3 scripts/validators/cdxml_layout_gate.py --selftest # layout, markup, face=96, label flip
python3 scripts/validators/asr_checker.py --selftest       # 9 ASR-* active-site gates
python3 scripts/rdkit_ez_bonddir.py --selftest             # RDKit BondDir CIP E/Z solver
python3 scripts/cleanroom_gate.py                          # clean-room provenance gate
```

> The self-test subcommand and the location of `cleanroom_gate.py` above may not match your checkout. If either command fails, run `python3 scripts/studio.py --help` and check the repository tree.

---

## Visual Preview (100% Offline, `CSS_NO_CHEMDRAW=1`)

| Stereocenter-Pinned ACS-1996 Render (`stereo_gate` + `studio.py draw`) | Scaffold-Locked Reaction Scheme (`--scaffold` + `--bond-px 32`) |
| :---: | :---: |
| <img src="assets/demo_menthol.png" alt="L-menthol ACS-1996 2D structure with CIP annotations and 30 pt margins" width="320"> | <img src="assets/demo_scheme.png" alt="Scaffold-locked salicylic acid acetylation ACS-1996 reaction scheme" width="460"> |
| `(1R,2S,5R)-L-menthol` (`NOOLISFMXDJSKH-KXUCPTDWSA-N`), verified 4-side margins `30.0 pt` | Shared core locked via `--scaffold-geometry-from`, uniform bond length, margins `30.0 pt` |

---

## How Arrow Placement Works

Each curved arrow is given as a source and a sink. A source is either a lone pair on an atom (`from=atom:i`) or a bond (`from=bond:i-j`). A sink is an atom or a bond. The placer then fits a Bézier curve with these constraints:

1. The tail starts at the source electrons: the bond midpoint, or the lone-pair side of the atom.
2. The head ends at the sink without overlapping atom labels.
3. The curve bends away from the molecular framework. Its control points are adjusted until it does not cross other bonds, labels, or arrows.
4. A ruler pass measures the margins and flags any occlusion that remains.

| Lone pair → atom (Benzoin, arrow 1) | π bond → new σ bond (Diels–Alder, arrow 1) |
| :---: | :---: |
| <img src="assets/explain/orgsyn_benzoin_step1_arrow1.png" width="360" alt="Arrow placement explainer: cyanide lone pair to carbonyl carbon"> | <img src="assets/explain/canonical_diels_alder_arrow1.png" width="360" alt="Arrow placement explainer: diene pi bond to dienophile"> |

---

## Example Gallery (macOS ChemDraw 22 route)

Every open example in [`examples/open_examples.json`](examples/open_examples.json) is drawn by `studio.py mechanism`, exactly as a user would run it. Each figure is the PNG that ChemDraw rendered, placed on a white background, with its editable `.cdxml` beside it. The run report (exit status, identity check, ruler flags, measured margins) is in [`assets/gallery/README_gallery.json`](assets/gallery/README_gallery.json).

<p align="center"><img src="assets/gallery_overview.png" alt="Overview of the eight open curved-arrow examples" width="900"></p>

<table>
<tr>
<td align="center" valign="top" width="50%"><img src="assets/gallery/canonical_diels_alder.png" width="300" alt="Diels–Alder cycloaddition"><br><b>Diels–Alder cycloaddition</b><br><sub><a href="assets/gallery/canonical_diels_alder.cdxml">.cdxml</a></sub></td>
<td align="center" valign="top" width="50%"><img src="assets/gallery/canonical_dmapp_ionization.png" width="300" alt="DMAPP ionization"><br><b>DMAPP ionization</b><br><sub><a href="assets/gallery/canonical_dmapp_ionization.cdxml">.cdxml</a></sub></td>
</tr>
<tr>
<td align="center" valign="top" width="50%"><img src="assets/gallery/orgsyn_benzoin_step1.png" width="300" alt="Benzoin condensation: cyanide nucleophilic addition to benzaldehyde"><br><b>Benzoin condensation: cyanide nucleophilic addition to benzaldehyde</b><br><code>O=Cc1ccccc1.[C-]#N</code><br><code>from=atom:8,to=atom:1</code><br><code>from=bond:0-1,to=atom:0</code><br><sub><a href="https://doi.org/10.15227/orgsyn.001.0033">doi:10.15227/orgsyn.001.0033</a> · margin ≥ 30.2 pt · ruler flags: none · <a href="assets/gallery/orgsyn_benzoin_step1.cdxml">.cdxml</a></sub></td>
<td align="center" valign="top" width="50%"><img src="assets/gallery/orgsyn_grignard_ester_step1.png" width="300" alt="Grignard addition: phenylmagnesium bromide C-Mg bond adds to the ethyl acetate carbonyl"><br><b>Grignard addition: phenylmagnesium bromide C-Mg bond adds to the ethyl acetate carbonyl</b><br><code>CCOC(C)=O.Br[Mg]c1ccccc1</code><br><code>from=bond:7-8,to=atom:3</code><br><code>from=bond:3-5,to=atom:5</code><br><sub><a href="https://doi.org/10.15227/orgsyn.006.0032">doi:10.15227/orgsyn.006.0032</a> · margin ≥ 30.2 pt · ruler flags: none · <a href="assets/gallery/orgsyn_grignard_ester_step1.cdxml">.cdxml</a></sub></td>
</tr>
<tr>
<td align="center" valign="top" width="50%"><img src="assets/gallery/orgsyn_fischer_ester_activation.png" width="300" alt="Fischer esterification: methanol addition to protonated benzoic acid"><br><b>Fischer esterification: methanol addition to protonated benzoic acid</b><br><code>[OH+]=C(O)c1ccccc1.CO</code><br><code>from=atom:10,to=atom:1</code><br><code>from=bond:0-1,to=atom:0</code><br><sub><a href="https://doi.org/10.1002/cber.189502803176">doi:10.1002/cber.189502803176</a> · margin ≥ 30.2 pt · ruler flags: none · <a href="assets/gallery/orgsyn_fischer_ester_activation.cdxml">.cdxml</a></sub></td>
<td align="center" valign="top" width="50%"><img src="assets/gallery/mcsa_0001_glutamate_racemase_model.png" width="300" alt="Glutamate racemase model: thiolate deprotonation at C-alpha"><br><b>Glutamate racemase model: thiolate deprotonation at C-alpha</b><br><code>C[S-].[H]C(N)C(=O)[O-]</code><br><code>from=atom:1,to=atom:2</code><br><code>from=bond:2-3,to=atom:3</code><br><sub>M-CSA entry 1 (EC 5.1.1.3), CC BY 4.0 · margin ≥ 30.1 pt · ruler flags: none · <a href="assets/gallery/mcsa_0001_glutamate_racemase_model.cdxml">.cdxml</a></sub></td>
</tr>
<tr>
<td align="center" valign="top" width="50%"><img src="assets/gallery/mcsa_0002_serine_protease_model.png" width="300" alt="Serine protease model"><br><b>Serine protease model</b><br><sub>M-CSA entry 2, CC BY 4.0 · <a href="assets/gallery/mcsa_0002_serine_protease_model.cdxml">.cdxml</a></sub></td>
<td align="center" valign="top" width="50%"><img src="assets/gallery/mcsa_0003_chorismate_claisen.png" width="300" alt="Chorismate Claisen rearrangement"><br><b>Chorismate Claisen rearrangement</b><br><sub>M-CSA entry 3, CC BY 4.0 · <a href="assets/gallery/mcsa_0003_chorismate_claisen.cdxml">.cdxml</a></sub></td>
</tr>
</table>

---

## Companion Corpus: `mechstage-db`

[**mechstage-db**](https://github.com/polyketide/mechstage-db) is the open, replay-verified mechanism corpus that goes with this skill. It contains **1,378 stages**, **5,615 steps**, and **15,919 curved arrows** across **7 open cohorts**.
Live explorer: <https://polyketide.github.io/mechstage-db/>

---

## Sources & Standards

Only open standards and openly licensed sources are used:

- **IUPAC 2008 Recommendations** for graphical representation of chemical structures (the `GR*` rule families)
- **EMBL-EBI M-CSA** enzyme mechanism entries, CC BY 4.0
- **Organic Syntheses**, open-access procedures (DOIs cited per example)
- **RCSB PDB** public entry **1ACB**, provenance for the serine protease triad geometry

All validators and renderers are clean-room engineering designs.

## License

[MIT](LICENSE) © polyketide contributors
