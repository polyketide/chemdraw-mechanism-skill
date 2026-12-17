# Natural-Product Structure & Stereochemistry Traps

Guidelines enforced by `scripts/stereo_gate.py`, `scripts/cage_layout.py`, and `scripts/chemdraw_render.py`:

1. **Pin every stereocenter before drawing**: undefined tetrahedral centers are refused by `stereo_gate.py` unless explicitly declared by atom index (`--allow`).
2. **Enhanced stereo (`|&1:..|`, `|o1:..|`)**: racemic or relative CXSMILES groups are refused unless `--allow-enhanced` is set; when accepted, the single-enantiomer `InChIKey` is withheld so metadata never falsely claims absolute configuration.
3. **Unspecified double bonds**: rendered using the IUPAC 2006 ST-4.4 wavy mark (`CSS_EITHER_STYLE=wavy`, default) or crossed double bond (`crossed`).
4. **Axial chirality (biaryls & allenes)**: standard InChIKey does not distinguish hindered biaryl atropisomers; declare axis orientation explicitly and verify in captions.
5. **Customary scaffold orientations**:
   - **Steroids**: built-in template enforces standard IUPAC orientation (rings A/B bottom-left, D top-right) so wedges/hashes correspond to beta/alpha.
   - **Bridged cages & morphinans**: `cage_layout.py` provides deterministic 2D templates for bornane/camphor and morphinan skeletons and proportional ring layouts for macrocycles.
   - **Series consistency**: pass `--template scaffold.cdxml` to align congeneric scaffolds by MCS (>= 60% overlap).
6. **Abbreviation safety (`--abbrev`)**: `mechanism_step.py` maps 66 registered abbreviations (`OPP`, `SCoA`, `Ado`, `OTBS`, `NHBoc`, etc.) to true expanded ChemDraw nickname fragments so round-trip identity verification parses the real chemical structure (never guessing ambiguous abbreviations).
