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
- `examples/`: 8 open-licensed examples (*Organic Syntheses* OA, EMBL-EBI M-CSA `CC BY 4.0`, and public-domain archetypes) plus `run_demo.sh`.
- `assets/`: Metadata-stripped offline demo previews (`demo_menthol.png`, `demo_scheme.png`).
- `THIRD_PARTY_NOTICES.md` & `DATA_GOVERNANCE_AND_TAKEDOWN.md`: Attribution and governance policy.
