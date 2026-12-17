# Journal scheme contract — what makes a drawn scheme look published

> Written 2026-10-09 after an author rejected a scheme of ours as "still ugly" and asked for a
> comparison against real chemistry-journal figures. Everything below is **measured** against three
> comparators and the ACS drawing preset, not asserted from taste `[L]`. Pixel numbers are this
> session's own measurements `[L]` and are reproducible with `reaction_scheme.py --selftest`.
>
> **Evidence tiers used below**: `[P]` the published comparator itself · `[V]` the ACS Document 1996
> preset values, which reached me through a **search summary of secondary sources** (vendor support
> pages, university handouts) that disagreed on the font face — *not* the ACS Style Guide read
> directly · `[L]` measured in this session · `[C]` arithmetic on those · `[J]` my judgment.

## 0. The comparators

| # | Source | Why it is the right ruler |
|---|---|---|
| 1 | **ACS Catal. 2025, 15, 18556 — TOC graphic** | Published stereodivergent enzymatic cascade TOC graphic pairing a large cofactor with a small-ring heterocycle product; serves as a clean ACS layout ruler. |
| 2 | Same paper, **Scheme 1(A)/(B)** in the body | Body-scheme conventions, which differ from a TOC graphic (no frame, panel letters, numbered caption). |
| 3 | **Angew. Chem. Int. Ed. 2025 (Jiang), Figure 1** | A five-panel figure from a different publisher, to separate ACS house habits from field-wide rules. |

⚠ **Use the comparator's own file as the gate, and separate "rule" from "that author's hand habit".**
Bold compound names are ACS habit; Wiley sets them light. Bond-length invariance is in all three.

## 0b. The shortest route: use ChemDraw itself `[L]`

Before approximating ACS geometry, check whether this machine can just **be** ChemDraw:

```bash
studio.py chemdraw --check                                   # macOS + licensed ChemDraw?
studio.py chemdraw --smiles "<SMILES>" --out fig.png         # or --format PDF (vector)
```

ChemDraw 22 ships `NSAppleScriptEnabled = true` and a real `ChemDraw.sdef`, and its `document` class
exposes **every** ACS drawing setting as a writable property, so the preset is applied numerically
rather than through menus `[L]`. The output then *is* ChemDraw output — R1–R9 below stop being
approximations to police. Verified here on ChemDraw **22.0.0.22**.

⚠ **It does not remove the need for the rest of this file.** ChemDraw fixes the *drawing* of one
structure; it does not decide bond-length consistency across a multi-panel figure, shared
orientation, what colour means, or which species is written once. R1 and R3–R6 are layout decisions
that are yours either way.

🔴 **The three defects the pipeline has to normalize away are OURS, not ChemDraw's** `[L]` — Indigo's
CDXML writes aromatic rings as `Order="1.5"`/`Display="Dash"`, hard-codes **Times New Roman** on every
text run (overriding the document's LabelFont, so labels come out serif however the document is set),
and marks every stereocentre `EnhancedStereoType="Absolute"` plus an `Abs` corner symbol. Opening an
un-normalized Indigo CDXML in ChemDraw shows all three.
⚠ `margin width` (ACS 1.6 pt) is **the one ACS setting missing from the AppleScript dictionary**;
every other is present. PNG/TIFF/PDF verified; the literal names `EPS` and `SVG` were rejected.

## 0c. Where will this be edited? Decide before rendering `[L]`

| Format | For | Editable where |
|---|---|---|
| `.cdxml` | the structures | **ChemDraw** — the only route that edits the *chemistry* |
| `.emf` | the figure in a slide | **PowerPoint**: a vector picture, sharp at any zoom. 🔴 **Ungroup is a no-op on PowerPoint for Mac 16.114** (measured 2026-10-16 on two of our EMFs; skill v23) |
| `.pdf` | submission artwork | vector, not meant to be taken apart; always an A4 page. Gated since skill v24 (labels present) and v40 (its ink = the ink of the PNG of the same open document) `[M]` |
| `.svg` | vector artwork cropped to the drawing; the route for a figure larger than A4 (v38) | Illustrator / Inkscape / Affinity: labels are real text. PowerPoint *Convert to Shape*: untested |
| `.eps` | a journal that asks for EPS (v38) | vector, cropped; no gate |
| `.png` | preview | not editable; transparent background (v41: `--flatten` for a JPEG / TIFF conversion) |
| `.identity.json` | what was drawn | SMILES + InChIKey per structure (`stereo_gate`); since v41 every render compares ChemDraw's own reading of the drawing with it (`--readback`), in full on a page without reaction arrows, in part on one with them |

🔴 **ChemDraw on macOS cannot write EMF or WMF; it CAN write SVG and EPS** `[M]` (corrected in skill v38,
2026-12-08; this line said "all four refused" until then). `save … as` wants the type name from ChemDraw's
`Info.plist` — `"Scalable Vector Graphics (SVG)"`, `"Encapsulated PostScript"` — and the bare `"SVG"` that
was tried in v11 fails with error −50. The SVG is cropped to the drawing (no A4 page, so no clipping and no
pagination) and keeps every label as `<text>`: `chemdraw_render.py --format SVG`, gated against the CDXML
and the PNG. EMF goes **ChemDraw → PDF → LibreOffice → EMF** by default (`--format EMF`); SVG → LibreOffice → EMF
was measured and declares a frame 20.63 mm short both ways, so it is not used. Since skill v39 a second route,
`--format EMF --emf-via svg`, writes the EMF from ChemDraw's SVG directly (`svg2emf.py`): no page, so a
drawing larger than A4 gets an EMF; frame = the drawing, not the padded frame of the PDF route `[M]`.
🔴 **`pdftocairo -svg` is the obvious shortcut and it is wrong** `[L]`: honest vector output, but every
label becomes outlines — measured on Figure 2, **136 paths and zero `<text>`**. It would ungroup in
PowerPoint and still not let anyone retype an atom label, which is the only reason to ship EMF
instead of a picture. The LibreOffice route keeps them (**50 `EXTTEXTOUTW` + 50 font records** for
Figure 2, 84 for Figure 4 `[L]`), and the tool refuses an EMF with zero text records — because a
flattened one looks exactly like a working one until somebody tries to edit it `[J]`.
🔴 **And the PDF can be CLIPPED with nothing in the file saying so** `[L]` (measured 2026-10-15).
ChemDraw 22's **PDF** export lays the drawing on a printer page whose origin is (0,0) and cuts what
falls outside; its **PNG** export crops to content and therefore *cannot* clip. The margin cannot be
computed from the declared geometry either, because ChemDraw paints glyphs **outside** the
`BoundingBox` they declare — measured ~10 pt above the declared top `[L]`. One figure, one geometry:

| page margin | exported ink |
|---|---|
| 1.0 pt | PDF **103.55 × 34.46 mm** — a carbonyl O gone, its bond cut at the edge |
| 20.0 pt | PDF **103.55 × 38.10 mm** — complete |
| — | PNG **104.77 × 39.51 mm** (cropped to content) |

(all `[L]`.) ⇒ **the fix is not a bigger constant; it is the comparison.** 1 pt was smaller than the
error of the measurement it was derived from `[J]`, so the margin number is not what makes the
export safe. Render BOTH, measure each one's ink box, and fail when the PDF is smaller than the PNG
by more than 2 mm (antialias plus ChemDraw's own PNG padding). A lost glyph costs over 10 % of the
height, which is well clear of that tolerance `[C]`. Both gates were checked with a negative control
— margin back to 1.0 pt, exit 1 `[L]`.

⚠ Ask the question **before** rendering. Re-rendering later is not free: the stereochemistry has to be
re-verified at the new size, and that zoom-in check is the one that cannot be skipped.

## 1. The rules that are in all three comparators

### R1 — ONE bond length for the whole display item (the loudest tell)
Every molecule in a published scheme shares one bond length; a small product is drawn **small**,
because it *is* small — molecule size varies, bond length does not `[P]` (all three comparators).

🔴 **Measured failure.** Our row composer normalized rendered **height** per size class — its docstring
called this "size normalization" and treated it as a feature. Result in a delivered figure:

| | bond length |
|---|---|
| Large cofactor substrate (`size=substrate`, 150 px tall) | **34.8 px** |
| Substituted cofactor analogue (`size=substrate`, 150 px tall) | 38.3 px |
| Small-ring heterocycle product (`size=product`, 140 px) | **80.8 px** |

(all three `[L]`, this session)

**2.33×.** The eye reads inconsistent bond length as pasted-together clip art before it reads any
chemistry. ⇒ Use `--bond-px`; never equalize heights across molecules of different size. `--size`
survives only for a row of genuine same-size analogues.
🔴 **The second failure path, and it ships with a GREEN gate** `[L]` (measured 2026-10-15). A figure
built by lifting fragments out of two existing ChemDraw documents had **two bond lengths** while
every check passed, because `BondLength="14.40"` in a CDXML header is a document **default**, not a
property of any fragment:

| fragment | source | drawn bond length |
|---|---|---|
| 11532 | figure A, side chain | 14.399 pt |
| 9429 | figure A, product | 14.400 pt |
| 113301 | figure B, lifted in | **17.145 pt (×1.1906)** |

(all three `[L]`, this session.) On that one fragment both R2 invariants broke at once `[C]`:
line/bond 0.60/17.145 = **0.0350** (ACS 0.0417) and label/bond 10/17.145 = **0.583** (ACS 0.694).
Scaling its **coordinates** to 14.40 pt repairs all three numbers in one move, because the line
width and the label size are document-level and stay where they are `[C]`.

⇒ **A bond-length gate must measure bonds from node coordinates. Reading the declaration tests
nothing** — the same shape as §3's circular self-test `[J]`. The gate is
`scripts/normalize_bond_length.py --gate <doc>`; the repair is `--write`, a similarity transform
whose self-test asserts that every pairwise node distance scaled by one factor and that the
InChIKey is unchanged. The traps in writing either of them are in §4.

### R2 — the ACS Document 1996 preset, in full

**Verbatim from ACS's own author guidelines** (Chemical Reviews → "Structural Drawings", page opened
and read directly 2026-10-09) — evidence tier `[M]`. Machine-readable copy: `scripts/acs1996.py`,
which is the single source both renderers and their gates read from.

| Drawing setting | ACS value | as a ratio to bond length |
|---|---|---|
| chain angle | **120°** | — |
| bond spacing | **18 % of width** | 0.18 |
| **fixed length (bond)** | **14.4 pt** (0.508 cm, 0.2 in.) | 1.000 |
| bold width | **2.0 pt** (0.071 cm, 0.0278 in.) | 0.139 |
| **line width** | **0.6 pt** (0.021 cm, 0.0084 in.) | **0.0417** |
| margin width | **1.6 pt** (0.056 cm, 0.0222 in.) | 0.111 |
| hash spacing | **2.5 pt** (0.088 cm, 0.0347 in.) | 0.174 |
| **text font / size** | **Arial/Helvetica, 10 pt** | **0.694** |
| preferences | units **points**, tolerances **5 pixels** | — |
| page setup | **US Letter**, scale **100 %** | — |

ACS adds: *"Authors using other drawing packages should, in as far as possible, modify their
program's parameters so that they reflect the above guidelines."* `[M]` — which is exactly what
this toolbox has to do, since it is not ChemDraw `[J]`.

🔴 **Two of these are the whole game, because they are ratios that survive any output scale** `[J]`**:**
**line/bond = 0.0417** and **label/bond = 0.694** `[C]`. A renderer may draw at any size; if it does
not hold those two, the drawing is off-spec at every size `[J]`.

⭐ **Independent corroboration**: RDKit's own `SetACS1996Mode` returns `bondLineWidth = 0.6` and
`multipleBondOffset = 0.18` `[L]` — a separate implementation agreeing with ACS on the line width
and the 18 % bond spacing. But it leaves `baseFontSize` on **auto (−1)**, which is *not* the ACS
10 pt-on-14.4 pt rule, so the label ratio must be set explicitly. Not verified: how ACS's "margin
width" maps onto RDKit's `additionalAtomLabelPadding` (the two are documented in different units) —
do not translate 1.6 pt into that option without checking it.

⚠ **How this entry got its evidence tier, and why that mattered.** The numbers first reached me
through a **search summary** that attributed them to a specific vendor support page. Opening that
page showed it **contains no settings table at all** — it only explains how to switch fixed lengths
off. The summary's attribution was wrong while its numbers were right, and only the direct read
told the two apart `[L]`. Same shape as §4k: *a summary of a source is not the source.* The table
above is now from ACS, read directly `[M]`.

🔴 **Measured failure this spec caught.** `reaction_scheme.render_mol_pil` multiplied
`scalingFactor` and `bondLineWidth` by `acs_scale` but **not** `fixedBondLength`. Consequence: the
drawn bond stayed at **~14.7 px at every acs_scale from 2 to 12** `[L]` while the stroke grew with
it → **line/bond = 3.6/14.7 = 24 %, 5.7× the spec** `[C]`. That is the "ink blob" look `[J]`.
Meanwhile `smi2img.py` *did* scale `fixedBondLength`, so **two renderers in one toolbox disagreed on
what `acs_scale` means** and only one obeyed the ACS ratio. Also: `smi2img`'s `--font-scale`
defaulted to **0.8** `[L]`, 15 % over the 0.694 `[C]`. Both now read the ratio from `acs1996.py`.

#### R2 addendum — what published schemes measure, per journal `[EXT]` (v38)

`[EXT]` = measured by someone else and **not re-measured here**. Source: the house-style cards and the
rebuilt-figure presets of the community `chemdraw-skill` (ZiChenWang114514, CC BY-SA 4.0;
`showcase/house-styles/*/README.md`, `skill/chemdraw-figures/data/presets.json`), read 2026-12-08.
They are ratios taken from printed open-access figures, so they describe **what survives production**,
not what an author should set in ChemDraw.

| Family | line / bond | bond / cap height | reaction arrow, in bonds | measured from |
|---|---|---|---|---|
| ACS Document 1996 preset (ours, R2) | **0.0417** | — | — | the preset itself |
| ACS organic journals card (J. Am. Chem. Soc., Org. Lett., JACS Au) | ≈ 0.055 | ≈ 2.2 (2.1–2.3) | 11.1 (crops: 6, 7, 11, 11) | 3 papers, 4 crops |
| Org. Lett. card | 0.065 | 2.2 | 6.5 (median of 8; 3.3–11.0) | 4 papers |
| Wiley card (Angew. Chem., Chem. Eur. J.) | ≈ 0.09 | ≈ 2.1 | 8.4 (6.2–12.2) | 2 papers, 3 crops |
| JACS, rebuilt CDXML | 1.0 / 14.57 pt = 0.069 | — | — | 38 rebuilt figures |
| Angew, rebuilt CDXML | 0.47 / 13.21 pt = 0.036 | — | — | **2 figures of one paper** |

How far to trust it: every published ACS-family figure here is **heavier** than the 1996 preset
(0.055–0.069 against 0.0417) `[J]` — my reading of the `[EXT]` rows, not a measurement; consistent across three rows. The two Angew
rows **contradict each other** (0.09 against 0.036), so there is no Angew number. Arrow length varies
three-fold inside one journal. ⇒ nothing here changes R2: draw at the ACS 1996 preset, which is what
ACS asks authors for. The use of this table is narrower — when a scheme of ours looks thin beside a
printed JACS figure, that is expected, and 2.2 bond/cap is a second check on label size.

### R3 — one scaffold, one orientation
The shared core is drawn **identically** in every structure, so the reader sees only what changed.
RDKit lays each molecule out independently and will flip a ribose or swing a side chain between
adjacent panels. ⇒ `--scaffold <SMILES|SMARTS>`.

🔴 **And take the core's geometry from the MOST SUBSTITUTED member** (`--scaffold-geometry-from`).
Laying the bare core out alone produces a geometry with no room for substituents: measured `[L]`, a newly
installed methyl substituent collided directly with an adjacent `HO` label and became unreadable — deleting the one
feature the structure existed to show.

### R4 — colour is a variable, not decoration
In both ACS comparators colour **is** the branch `[P]`: one colour runs consistently along the first
stereochemical branch and its installed substituent, and a second colour along the opposing branch.
Angew uses **no colour at all** except to mark the new/this-work content `[P]`.
⇒ Either colour carries one variable consistently, or the figure is black. Colouring every enzyme
name the same blue (what we did) carries zero information and just looks busy.

### R5 — a shared species is written once
`+ MTA` appears **once**, vertically centred to the right of both products; the shared cofactor
`Me-Cbl` **once** between the two arrows `[P]`. Repeating it under every arrow says "these are two
unrelated reactions", which is the opposite of a divergence figure's claim.

### R6 — one starting material drawn once, with the branch fanning out
Both ACS comparators draw the shared starting material **once** and fan two arrows from it `[P]`. Two parallel rows that
each begin with a copy of the same substrate cost roughly a third of the width `[C]`, and blur the
actual claim — "same molecule, two fates" `[J]`.
⚠ Not yet supported by `scheme --rows` — this needs a branch composer. Until then, say so rather
than pretending the two-row version is equivalent.

### R7 — annotate only the stereocentres under discussion
`addStereoAnnotation` is all-or-nothing and puts `(R)`/`(S)` on every centre, including four ribose
carbons nobody is arguing about. The comparators label **two** centres, small, italic, in
parentheses `[P]`, and carry the rest in the compound name below. ⇒ render with `stereo=0` and put
the descriptors in the name (`(1R,2S,5R)-menthol`), or annotate selectively by hand.

### R8 — condensed group labels
`CO₂H`, `NH₂`, `CH₃`, `OH` as condensed labels, not expanded to O/OH skeletons. Both ACS comparators
also draw the **neutral** carboxyl with only the sulfonium charged, rather than the zwitterion.
That is a drawing convention, not a chemical claim — but choose it **explicitly**, and keep the
structure record (SMILES + InChIKey) for whatever you actually drew.

### R9 — text in the artwork must be ASCII (this toolbox)
`smi2img` legends have no glyph for `– ′ γ • → ₃` and render empty boxes; setting `fontFile` does
**not** fix it `[L]`. `scheme --rows` composes labels through PIL and **does** render
`γ ″ − → •`, failing only on subscripts `[L]`. **The two paths have different unicode limits — do not
carry a conclusion from one to the other.** Typographic text belongs in the figure **caption**
(manuscript text), which has no such limit.

## 2. The reusable command

```bash
studio.py scheme --rows --align \
  --bond-px 34 \                                   # R1/R2: one bond length, ACS stroke ratio
  --scaffold "<common core SMILES/SMARTS>" \       # R3: one orientation
  --scaffold-geometry-from "<most substituted>" \  # R3: room for substituents
  --row "rowcolor=200,30,30 || smiles=…;stereo=0 || above=Enz;below=−X || smiles=…;stereo=0" \
  --row "rowcolor=20,60,190 || …" \
  --out fig.png
```

Then **look at the PNG**, and zoom every position where a substituent was added — R3's collision was
invisible at full-figure scale.

## 3. The gate

`reaction_scheme.py --selftest` asserts, on five **label-free** molecules (no heteroatom label ⇒ the
bitmap bbox *is* the coordinate bbox, so bond length is measurable independently of the renderer's
own formula):

1. bond-length spread across molecules ≤ 1.10 (measured **1.064** `[L]`);
2. the achieved bond length is the one requested, within 5 % (measured **−0.5 %** `[L]`);
3. line-width/bond-length inside 3.0–5.5 % (measured **4.3 %** `[L]`, against the 4.2 % above);
4. **mutation control** — the old height normalization must still give a spread > 1.50, otherwise
   cases 1–2 are passing for some unrelated reason;
5. scaffold-aligned rendering produces a non-empty image.

🔴 **Why label-free molecules.** The first version of this check measured bond length with the same
bitmap-height formula the scaler used, and reported a beautiful 1.025 — **circular, and false**. An
independent measurement (different axis, line width subtracted) showed the real figure was **1.348,
worse than doing nothing (1.060)**. A self-test that reuses the implementation's own formula tests
nothing.
## 4. Lifting a fragment out of another CDXML — the four traps `[L]`

All measured 2026-10-15 `[M]`, while rebuilding a figure from two of the author's own ChemDraw
files instead of redrawing them. The tool is `scripts/normalize_bond_length.py` `[L]`; this section
is why it is shaped the way it is, and what to watch for in any new code that scales or measures a
fragment.

### 4a. Scale element-aware; never `p *= k` over the file

| CDXML attribute | what happens to it | why |
|---|---|---|
| `<n p>` | **scaled** | an atom centre is a coordinate |
| `<t p>` | **scaled** | the label anchor follows its atom |
| `<t BoundingBox>` | **translated, not scaled** | the glyph box keeps its size: the font is still 10 pt |
| `<graphic BoundingBox>` | **translated, not scaled** | a charge symbol ⊕/⊖ is a glyph, same reason |
| `<s size="10">` | **untouched** | font size is a document setting, not geometry |
| `<fragment BoundingBox>` | **recomputed** | see 4b |

A naive `p *= k` shrinks the label boxes and the charge symbols below their own glyphs `[J]`. And
scaling *only* the coordinates is what makes the repair cheap: the line width and the label size are
document-level, so `0.60/14.40 = 0.0417` and `10/14.40 = 0.694` come back by themselves `[C]`.

### 4b. Strip the fragment's own BoundingBox BEFORE re-measuring it

`ink_bbox` unions every `BoundingBox` in the text. Measure first and the stale pre-scale box stays in
the union, so the recomputed box keeps the old bottom-right corner: **161.16 × 92.16 pt for a
fragment that is really 58.9 × 46.0 pt** after a 0.84× scale `[L]` — the box GREW while the drawing
shrank. Write exactly one box, too: a second `BoundingBox` attribute makes the file unparseable and
turns a measurable defect into a crash somewhere else `[L]`.

### 4c. Do not cut a fragment out with a non-greedy regex

`<fragment\b.*?</fragment>` stops at the first closing tag, and in a ChemDraw-authored file that tag
belongs to a **nested condensed-label sub-fragment**. Measured on a side chain whose own geometry is
8 bonds (11 counting the label's expansion): the non-greedy span reported **3 bonds at 14.35 pt**
`[L]` — the wrong object, and it **agreed with the target**, so nothing looked wrong. Count
`<fragment` / `</fragment>` depth, which preserves the exact bytes where an ElementTree round-trip
would rewrite them, or parse and take only the **direct children** `n`/`b` of a top-level
`<fragment>` `[J]`.

### 4d. Median, and only the fragment's own bonds

A bond that ends on a condensed label (`Ado`, `CO₂H`) is placed by the label box, not by the bond
length: one measured **18.72 pt** in a 14.40 pt figure `[L]`. A median ignores it; a mean or a max
does not `[C]`.

### 4e. The gate, and its sabotages

`normalize_bond_length.py --selftest` — **9 cases, four of them mutation controls** `[L]`: the
fixture must measure OFF target (else the "it landed on 14.40" cases pass for free); the non-greedy
regex must measure the nested label *and* agree with the target; skipping 4b's strip must inflate
the box; and the document gate must fire on the mixed document **and not** on the normalized one —
an equality judgement needs its inequality partner, as §3 and the v16 CHANGELOG entry both record
`[J]`. Each sabotage was run and each failed for its own reason `[L]`.
