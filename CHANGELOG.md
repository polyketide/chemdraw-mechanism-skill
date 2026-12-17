# Changelog

## v1.1.1 (2026-12-17)
- **`studio.py` now passes on its children's warnings.** `run()` relayed a child's stderr only when the child failed, so every WARNING from a run that exited 0 was dropped. For one bridged indoline dimer, `studio.py chemdraw` showed none of the four warnings that `chemdraw_render.py` printed. One of them said ChemDraw's own reader saw another stereoisomer, while RDKit and Indigo read the pinned one.
- **`overlap_report` text/bond now catches a bond grazing a label near the bond's end.** For a bond that does not belong to the label, the check used to sample only t = 0.12–0.88, against the label box shrunk by 0.8 pt. A ring CH2 bond grazing the H of an "NH" at t = 0.13 read "0 text/bond". The bond is now sampled along its whole length, leaving out only 1 pt round each of its own end atoms, against the box as ChemDraw saved it. New selftest 36e fails on v1.1.0.
- Measured: `chemdraw_render` 216/216 offline and 221/221 with ChemDraw 22. Re-scored with the new check, 30 of 1,027 ChemDraw-written CDXML files gained text/bond hits and none lost any. Rendered spot checks were real overlaps. A reaction cascade with such a hit now exits 2.

## v1.1.0 (2026-12-17)
- **Example gallery.** All 8 open examples are drawn through the macOS ChemDraw 22 route (`examples/render_gallery.py`) into `assets/gallery/` (PNG on white, plus editable `.cdxml`) and `assets/gallery_overview.png`. Every run exits 0, the identity check reads `same`, the ruler reports no flags, and the smallest measured margin is 30.0 pt.
- **Placement made visible.** `curly_arrows.place(..., trace=[])` and `mechanism_step.py --explain-json PATH` record the scene and every scored candidate arc. Both are opt-in and record only: the Diels–Alder PNG is byte-identical with and without them. `examples/explain_arrow_placement.py` draws a four-panel explainer (`assets/explain/`). The README gains a pipeline diagram and a section on how one arrow is chosen.
- **Example data corrected** (old → new; all checked by RDKit atom indexing, all DOIs resolved on Crossref):
  - `orgsyn_grignard_ester_step1`: the arrows pointed at the ester O (atom 2) and named a bond 2-4 that does not exist. The nucleophile is now drawn as PhMgBr (`CCOC(C)=O.Br[Mg]c1ccccc1`), with arrows `bond:7-8 → atom:3` and `bond:3-5 → atom:5`. The free phenyl anion (`[c-]1ccccc1`, and its Kekulé form) failed ChemDraw's identity check: the ring came back as benzene, with the charge left outside it.
  - `orgsyn_fischer_ester_activation`: the title says protonated benzoic acid, but the SMILES was neutral. It is now `[OH+]=C(O)c1ccccc1.CO`, with the same arrows.
  - `mcsa_0003_chorismate_claisen`: `C=COC=CC` is not an allyl vinyl ether, and its arrows closed a five-membered ring. It is now `C=COCC=C`, with arrows `bond:4-5 → between:5-0`, `bond:0-1 → bond:1-2` and `bond:2-3 → bond:3-4` (the [3,3] shift).
- `cleanroom_gate.py` now scans `.cdxml` files too (56 files, 0 violations).

## v1.0.0 (2026-12-17)
- Initial clean-room open-source release of `chemdraw-mechanism-skill`.
- Standalone pure-RDKit stereochemistry & enhanced-stereo identity gate (`stereo_gate.py`).
- Full offline RDKit ACS-1996 rendering, CDXML scheme composer, bond-length normalizer, 4-side >= 28.8 pt PNG margin enforcer, and SVG-to-EMF converter.
- Curved-arrow placement & zero-occlusion geometric audit (`author` and `circled` presets, 2e & 1e fishhook support, S-curve fallback).
- Added 8 open-licensed examples (*Organic Syntheses* OA, EMBL-EBI M-CSA CC BY 4.0, canonical archetypes) and automated `scripts/cleanroom_gate.py` + GitHub Actions CI.
