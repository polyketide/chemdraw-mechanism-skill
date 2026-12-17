#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="${CHEM_PY:-python3}"
OUT="${1:-$ROOT/examples/demo_out}"
mkdir -p "$OUT"
export CSS_NO_CHEMDRAW="${CSS_NO_CHEMDRAW:-1}"

echo "== 1. Stereo Gate Check ((1R,2S,5R)-L-menthol) =="
"$PY" "$ROOT/scripts/stereo_gate.py" --smiles "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O" --name "L-menthol"

echo "== 2. ACS-1996 2D Structure Render + 4-Side Margin Verification =="
"$PY" "$ROOT/scripts/studio.py" draw --smiles "CC(=O)Oc1ccccc1C(=O)O" --out "$OUT/aspirin.png"
"$PY" "$ROOT/scripts/png_margin.py" "$OUT/aspirin.png"

echo "== 3. Curved-Arrow Mechanism Headless Preview (Organic Syntheses OA: Benzoin Step 1) =="
echo "   (Note: --overlay is the headless RDKit preview; omit --overlay on macOS with ChemDraw 22 for zero-occlusion CDXML arrows)"
"$PY" "$ROOT/scripts/studio.py" mechanism --overlay \
  --smiles "O=Cc1ccccc1.[C-]#N" \
  --arrow "from=atom:8,to=atom:1" \
  --arrow "from=bond:0-1,to=atom:0" \
  --title "Benzoin Addition Preview (DOI: 10.15227/orgsyn.001.0033)" \
  --out "$OUT/benzoin_step1.png"

echo "== 4. Clean-Room IP & Privacy Gate =="
"$PY" "$ROOT/scripts/cleanroom_gate.py"
echo "Demo outputs written to $OUT"
