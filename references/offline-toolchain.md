# Offline Toolchain Setup & Quarantine Rules

All core workflows run **100% locally and offline** (no network calls unless `--online` is explicitly passed to `name2smiles.py` for public compound names).

## Core Python Environment (Required)
```bash
python3 -m venv .venv
.venv/bin/pip install rdkit pillow numpy networkx matplotlib
export CHEM_PY="$(pwd)/.venv/bin/python"
```

## Optional Backends (Keep Isolated)
- **macOS ChemDraw 22 Automation**: drives a locally licensed ChemDraw 22 via AppleScript (`CSS_NO_CHEMDRAW=1` disables GUI calls for CI and headless runs). Uses a single-process file lock at `~/.cache/chem-structure-studio/chemdraw.lock`.
- **EPAM Indigo (optional CDXML/2D backend)**: install `epam.indigo` in a separate venv and set `CHEM_INDIGO_PY`.
- **DECIMER OSR (optional image-to-SMILES)**: install `decimer` + TensorFlow in a separate venv (never mix TensorFlow with the RDKit venv) and set `CHEM_OSR_PY` / `CHEM_OSR_WORKER`.
- **PyMOL (optional 3D rendering)**: install `pymol` on `PATH` for `smi2mol3d.py --png`.
- **Local NP Atlas SQLite (optional offline natural-product lookup)**: set `CHEM_NPATLAS_DB=/path/to/npatlas.sqlite`.
