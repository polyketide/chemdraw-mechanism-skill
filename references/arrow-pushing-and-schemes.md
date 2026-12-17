# Curved-Arrow & Reaction-Scheme Geometric Conventions

This reference summarizes the geometric placement rules implemented in `scripts/curly_arrows.py`,
`scripts/mechanism_step.py`, and `scripts/arrow_occlusion_gate.py`.

## Electron-Flow Primitives
- **2-electron (heterolytic)** steps use full double-barbed curved arrows (`kind=2e`).
- **1-electron (radical / SET)** steps use single-barbed fishhooks (`kind=1e`).
- **Tail anchors**: originate at a drawn lone pair (`from=atom:i`) or adjacent to a sigma/pi bond midpoint (`from=bond:i-j`).
- **Head anchors**: terminate at the acceptor atom (`to=atom:j`), an existing bond (`to=bond:j-k`), or a forming bond midpoint (`to=between:i-j`).

## Built-in Geometric Presets (`--style`)
| Parameter | `author` (default) | `circled` |
| :--- | :--- | :--- |
| Charge glyphs | Plain `+` / `-` upper right | Circled `(+)` / `(-)` (~7.2 pt diameter) |
| Anion arrow tail | Drawn lone-pair dots | Leaves edge of circled negative charge |
| Arc angle schedule | 180 deg (<1.1 bl), 120 deg (1.1-2.5 bl), 90 deg (>2.5 bl) | 9-bin turn schedule 185 deg down to 120 deg |
| Arrowhead (at 0.60 pt line) | `800 / 700 / 200` (scaled inversely with line width) | `833 / 671 / 248` (scaled inversely with line width) |
| Lone-pair geometry | 4.4 pt dot spacing, 8.3 pt offset | 3.73 pt dot spacing, 7.0 pt offset |
| Crowded-center fallback | Two-lobe S-shaped editable ChemDraw `<curve>` | Two-lobe S-shaped editable ChemDraw `<curve>` |

## Zero-Occlusion & Margin Invariants
1. **Zero occlusion (`arrow_occlusion_gate.py`)**: every curved arrow shaft and arrowhead polygon is checked against atoms, other arrows, brackets, bonds, atom-label text boxes, captions, radicals, lone pairs, and formal charges.
2. **Perpendicular-bisector lone pairs**: tails launch cleanly from the perpendicular bisector of drawn lone pairs.
3. **Four-side canvas margin (`png_margin.py`)**: every exported PNG guarantees >= 28.8 pt (two ACS 1996 bond lengths) clearance on all four edges; CDXML minimum coordinates stay >= 28.8 pt from origin.
