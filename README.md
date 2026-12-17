# chemdraw-mechanism-skill

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**`chemdraw-mechanism-skill`** is a clean-room, local-first AI Agent Skill and Python CLI toolkit for publication-grade 2D chemical structures, reaction schemes, and curved-arrow electron-pushing mechanisms.

## Why This Exists
- **Strict Chemical Identity (`stereo_gate.py`)**: Catches unspecified stereocenters, racemic/relative enhanced-stereo leaks, and name-to-structure mismatches before anything is drawn.
- **Zero-Occlusion Curved Arrows (`curly_arrows.py`, `arrow_occlusion_gate.py`)**: Places editable ChemDraw curved arrows (2e & 1e fishhooks, `author` and `circled` geometric presets, two-lobe S-curve fallback) and audits every shaft and arrowhead against bonds, atom labels, lone pairs, radicals, and formal charges.
- **Anti-Clipping Margin Gate (`png_margin.py`)**: Enforces >= 28.8 pt margins on all four sides of every PNG and CDXML export.
- **Native macOS ChemDraw 22 + Full Offline Fallback**: Drives licensed macOS ChemDraw 22 via single-locked AppleScript (`cssrender-*` safe isolation that never closes user documents), or runs fully headless via RDKit (`CSS_NO_CHEMDRAW=1`).
- **Clean-Room Open-Source Hygiene**: Contains zero copyrighted textbook problem sets, zero scanned images, and zero verbatim third-party prose (enforced on every CI run via `scripts/cleanroom_gate.py`).

## Quickstart
```bash
python3 -m venv .venv
.venv/bin/pip install rdkit pillow numpy networkx matplotlib
export CHEM_PY="$(pwd)/.venv/bin/python"

# Run the reproducible offline demo
bash examples/run_demo.sh

# Run the full offline self-test suite + clean-room gate
CSS_NO_CHEMDRAW=1 bash scripts/selftest.sh
"$CHEM_PY" scripts/cleanroom_gate.py
```

## Repository Layout
- `SKILL.md`: Agent skill manifest (compatible with Claude Code, Antigravity, and Codex).
- `scripts/`: Core standalone Python modules (`studio.py`, `stereo_gate.py`, `chemdraw_render.py`, `cdxml_scheme.py`, `mechanism_step.py`, `mechanism_cascade.py`, `curly_arrows.py`, `arrow_occlusion_gate.py`, `cage_layout.py`, `png_margin.py`, `svg2emf.py`, `emf2png.py`, `cleanroom_gate.py`, `selftest.sh`).
- `references/`: Concise engineering specifications and canonical public-domain model specs.
- `examples/`: 8 open-licensed examples (*Organic Syntheses* OA, EMBL-EBI M-CSA `CC BY 4.0`, and public-domain archetypes) plus `run_demo.sh`.
- `THIRD_PARTY_NOTICES.md` & `DATA_GOVERNANCE_AND_TAKEDOWN.md`: Attribution and governance policy.
