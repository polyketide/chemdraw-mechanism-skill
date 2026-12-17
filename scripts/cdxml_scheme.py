#!/usr/bin/env python3
"""cdxml_scheme — compose a WHOLE multi-structure scheme as one CDXML, for ChemDraw to render.

Rendering each structure through ChemDraw and then compositing the panels in PIL
gives a figure of mixed provenance: ChemDraw drew the molecules, we drew the
arrows, the fonts and the spacing. This builds the entire figure as a single
CDXML -- fragments, arrows, captions, colours -- so ChemDraw renders all of it.

What that buys, beyond looks: one `BondLength` governs every fragment on the page,
which is the rule all three published comparators agree on and the one our own row
composer used to break by 2.33x.
🔴 That is the document's DECLARATION, not a measurement, and the difference shipped a
defect (2026-10-15): a fragment composed in from ANOTHER ChemDraw document keeps the
bond length it was DRAWN at, while the header goes on declaring 14.40. Two source
figures both declared 14.40 pt; one lifted fragment measured 17.145 pt. So bond-length
invariance is still something we POLICE -- `parse_fragment` below measures every
fragment it reads, and `normalize_bond_length.py --gate <doc>` measures a finished
document before it is rendered.

Document attributes are ACS Document 1996, taken from `acs1996.py` and confirmed
by a ChemDraw round-trip (open a file, set the properties over AppleScript, save
back as CDXML, read what ChemDraw wrote): BondLength 14.40, LineWidth 0.60,
BoldWidth 2, HashSpacing 2.50, BondSpacing 18, ChainAngle 120, LabelSize 10.
🔴 That round-trip also showed `MarginWidth` sitting at **2**, not the ACS 1.6 --
it is the one ACS setting absent from the AppleScript dictionary. It IS a CDXML
attribute, so it is written here instead, which closes the last gap.

Every structure passes `stereo_gate` first: undefined stereocentres are refused
unless declared by atom index, and the identity of everything drawn is written to
an `.identity.json` sidecar beside the image.

v47 (see `compose`): ACS Document 1996 is the DEFAULT preset, not the only one --
`--preset slide | print75` (acs1996.PRESETS) draws and checks by that preset, and the
identity file says which; `--spacing synthesis` is the opt-in row spacing of a synthesis
route; text on an arrow may run over several lines; an arrow has no line width of its
own; a spec key this tool does not use is refused; one compound number is one structure
(`"number"`, `--numbers-from`, and `--check-numbers a.identity.json b.identity.json`).

v47, second batch (all opt-in, see `compose`): arrow kinds (retro, resonance, dashed, nogo, hollow) as
ChemDraw's own arrow objects; a reagent structure over / under an arrow; `"abbreviate"` -- condensed labels
(OTBS, NHBoc ...) that hold their atoms, the identity staying that of the whole compound and read back from
the finished document; colour by origin and highlight; frames, brackets and position numbers.

    cdxml_scheme.py --spec scheme.json --out scheme.cdxml [--preset slide] [--spacing synthesis]
                    [--numbers-from other_figure.identity.json ...]
    cdxml_scheme.py --check-numbers fig1.identity.json fig2.identity.json ...
    cdxml_scheme.py --selftest
"""
import argparse, contextlib, json, math, os, re, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import acs1996, normalize_bond_length as nbl, stereo_gate

A = acs1996             # the drawing preset every function here reads (v47: swapped per figure, see drawing_preset)
BOND_PT = A.FIXED_LENGTH_PT
# v47: the page margin is the author's rule in POINTS (nothing is drawn at the edge: >= 28.8 pt, two ACS
# bond lengths) and not two bond lengths of whichever preset is in use -- under print75 that would be 21.6.
PAGE_MARGIN_PT = 2 * acs1996.PRESETS[acs1996.DEFAULT_PRESET]["FIXED_LENGTH_PT"]

# colour indices: the CDXML colortable's first entry is index 2 (0/1 are reserved
# for background/foreground). Verified by rendering and looking.
BASE_COLORS = [(1, 1, 1), (0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
               (0, 1, 1), (0, 0, 1), (1, 0, 1), (0.5, 0.5, 0.5)]
COLOR_OFFSET = 2
BLACK = COLOR_OFFSET + 1

# v46: colours by NAME or [r, g, b] in a spec. An int is still a colortable index (the old form). The
# lab's own files (2026-12-12): red H labels (1, 0, 0), magenta and purple OH labels (1, 0, 1) and
# (0.4902, 0, 0.4902), blue D (0, 0, 1), green and red marks over enzyme names (0, 1, 0) / (1, 0, 0).
COLOR_NAMES = {"white": (1, 1, 1), "black": (0, 0, 0), "red": (1, 0, 0), "yellow": (1, 1, 0),
               "green": (0, 1, 0), "cyan": (0, 1, 1), "blue": (0, 0, 1), "magenta": (1, 0, 1),
               "grey": (0.5, 0.5, 0.5), "gray": (0.5, 0.5, 0.5), "purple": (0.4902, 0, 0.4902)}


def color_index(c, colors):
    """A spec colour -> its colortable index. int: taken as an index (the pre-v46 form, unchanged);
    a name or [r, g, b]: looked up in `colors` (the document's colour list) and appended when new."""
    if c is None:
        return BLACK
    if isinstance(c, bool):
        sys.exit(f"ERROR: colour {c!r} is neither a name, [r, g, b] nor a colortable index")
    if isinstance(c, int):
        return c
    if isinstance(c, str):
        if c.lower() not in COLOR_NAMES:
            sys.exit(f"ERROR: unknown colour name {c!r}; use one of {sorted(COLOR_NAMES)} or [r, g, b] in 0..1")
        rgb = COLOR_NAMES[c.lower()]
    else:
        rgb = tuple(float(v) for v in c)
        if len(rgb) != 3 or not all(0.0 <= v <= 1.0 for v in rgb):
            sys.exit(f"ERROR: colour {c!r} is not [r, g, b] with each in 0..1")
    for k, have in enumerate(colors):
        if all(abs(float(a) - float(b)) < 1e-4 for a, b in zip(have, rgb)):
            return COLOR_OFFSET + k
    colors.append(tuple(rgb))
    return COLOR_OFFSET + len(colors) - 1


def _run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"ERROR: {' '.join(cmd[:3])}… failed: {r.stderr or r.stdout}")
    return r


DEFAULT_TEMPLATE = None   # v45: a hand-drawn scaffold every structure of the scheme is laid out on


def mol_cdxml(smiles, tmp, tag, template=None, series=None):
    """SMILES -> Indigo CDXML (Kekule, so ChemDraw does not draw dashed rings). `template` (or the spec's
    "template"): a hand-drawn ChemDraw/MOL file whose scaffold keeps one orientation across the scheme.
    `series` (v46): the CDXML files of the structures already built for this figure; a structure sharing
    >= 60 % of its atoms with one of them is laid out on that drawing (chemdraw_render.series_layout)."""
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(tmp, f"{tag}.cdxml")
    try:
        # v43: the engine whose DRAWING reads back as this SMILES with the fewest measured defects
        # (chemdraw_render.build_from_smiles). Indigo alone when its drawing is clean.
        import chemdraw_render
        eng, note = chemdraw_render.build_from_smiles(smiles, path, tmp, tag=tag, template=template or DEFAULT_TEMPLATE,
                                                      series=None if (template or DEFAULT_TEMPLATE) else series)
        if note:
            LAYOUT_NOTES.append(note)
        if eng != "indigo":
            # v45: a layout that came through a MOL file (template, steroid template, RDKit, CoordGen) is
            # drawn at a scale of its own while the header says 30 pt (measured: 45.0 pt under a declared
            # 30.0), and parse_fragment rightly refuses a declaration that does not match the drawing.
            # Bring the drawing and its declaration to the ACS bond length together.
            chemdraw_render.scale_own_cdxml(path)
        return path
    except ImportError:
        pass
    _run([sys.executable, os.path.join(here, "smi2img.py"), "--smiles", smiles,
          "--engine", "indigo", "--kekule", "--cdxml", path,
          "--out", os.path.join(tmp, f"{tag}.png")])
    return path


LAYOUT_NOTES = []


def _text_w(txt, size=None):
    """Width of a run of Arial at `size`, on the wide side (0.56 em per character, measured against
    ChemDraw's own caption boxes: 0.50-0.55). Markup braces are not characters.
    v46: a text written on several lines ("ATP\\nThr") is as wide as its widest line."""
    size = A.FONT_SIZE_PT if size is None else size
    if "\n" in str(txt):
        return max(_text_w(line, size) for line in str(txt).split("\n"))
    return len(re.sub(r"[_^]\{([^}]*)\}", r"\1", str(txt))) * size * 0.56


# a text is anchored on its BASELINE; this puts the middle of a capital letter on a given y
BASELINE_DROP = A.FONT_SIZE_PT * 0.36
# v46: baseline to baseline of a text on several lines, at 10 pt. Measured on the lab's own two- and
# three-line texts (ChemDraw 19, LineHeight auto): boxes 23 pt tall for two lines, 34 pt for three.
LINE_PITCH = A.FONT_SIZE_PT * 1.15


@contextlib.contextmanager
def drawing_preset(name=None):
    """v47: draw under a named preset of acs1996.PRESETS (None / "acs1996": ACS Document 1996, the default,
    for which nothing is touched). For the duration `A` is that preset's values and the lengths this module
    derives from them follow; they are put back afterwards, also when the figure is refused. Only THIS
    module is switched: the structures are still built by chemdraw_render at ACS size and scaled onto the
    preset's bond length here, so a preset never changes which layout engine a structure gets."""
    global A, BOND_PT, BASELINE_DROP, LINE_PITCH
    P = acs1996.preset(name)
    if P.NAME == getattr(A, "NAME", acs1996.ACTIVE):
        yield P
        return
    saved = (A, BOND_PT, BASELINE_DROP, LINE_PITCH)
    A, BOND_PT = P, P.FIXED_LENGTH_PT
    BASELINE_DROP, LINE_PITCH = P.FONT_SIZE_PT * 0.36, P.FONT_SIZE_PT * 1.15
    try:
        yield P
    finally:
        A, BOND_PT, BASELINE_DROP, LINE_PITCH = saved


def _fmt_size(v):
    v = float(v)
    return str(int(v)) if v.is_integer() else f"{v:g}"


def parse_fragment(path):
    """The first TOP-LEVEL fragment, plus the bond length it is ACTUALLY DRAWN AT.

    🔴 Both halves of this were wrong in a way nothing downstream could see (measured 2026-10-15):

    * `BondLength="14.40"` in the header is a document DEFAULT and says nothing about how large a
      given fragment was drawn. Two source figures both declared 14.40 pt while one lifted fragment
      measured 17.145 pt (x1.1906), taking `line/bond` to 0.0350 and `label/bond` to 0.583 with it
      -- R1 broken, and the gate that read the declaration stayed green. The length returned here is
      therefore the MEASURED one, so a sub-threshold discrepancy is absorbed by the scale instead of
      being carried onto the page; a gross one is refused below. Indigo's own CDXML (this script's
      normal input) declares 30.000 pt and draws 30.0000 pt, so neither path fires there.
    * `<fragment\\b.*?</fragment>` is non-greedy and stops at the first closing tag, which in a
      ChemDraw-authored file belongs to a NESTED condensed-label sub-fragment: a side chain whose own
      geometry is 8 bonds (11 counting the label's expansion) came back as 3 bonds at 14.35 pt --
      the wrong object, and it agreed with the target. `nbl.first_fragment_span` counts depth instead.
    """
    s = open(path, encoding="utf-8").read()
    declared = float(re.search(r'BondLength="([\d.]+)"', s).group(1))
    i, j = nbl.first_fragment_span(s)
    frag = s[i:j]
    drawn = nbl.fragment_bond_median(frag)
    if drawn and abs(drawn - declared) / declared > 0.02:
        sys.exit(f"ERROR: {os.path.basename(path)} declares BondLength={declared:.2f} pt but its "
                 f"first fragment is DRAWN at {drawn:.3f} pt (x{drawn / declared:.4f}). Composing "
                 f"it would put two bond lengths in one figure (R1) under a header that says "
                 f"otherwise. Normalize it first:\n"
                 f"  normalize_bond_length.py --write {path} <normalized>.xml")
    return frag, (drawn or declared)


def node_elements(frag):
    """[(id, element_symbol)] in document order."""
    out = []
    for m in re.finditer(r'<n\s+id="(\d+)"([^>]*)>|<n\s+id="(\d+)"([^>]*)/>', frag):
        nid = m.group(1) or m.group(3)
        attrs = m.group(2) or m.group(4) or ""
        el = re.search(r'Element="(\d+)"', attrs)
        out.append((int(nid), int(el.group(1)) if el else 6))
    return out


_Z = {1: "H", 6: "C", 7: "N", 8: "O", 15: "P", 16: "S", 9: "F", 17: "Cl", 35: "Br", 53: "I"}


def _element_symbol(z):
    """Atomic number -> element symbol, for ANY element (v47). Through v46 only the ten of `_Z` were known
    and everything else became "Z14" / "Z5" / "Z50", which can never equal RDKit's symbol: every silyl
    ether, boronic acid and stannane was refused as "node order does not follow SMILES atom order"."""
    if z in _Z:
        return _Z[z]
    from rdkit import Chem
    try:
        return Chem.GetPeriodicTable().GetElementSymbol(int(z))
    except Exception:
        return f"Z{z}"


def verify_node_order(frag, smiles, info=None):
    """🔴 Indigo is ASSUMED to emit nodes in SMILES atom order; this checks it.

    Bond colouring addresses bonds by RDKit atom index, so a silent reordering
    would colour the wrong bond and produce a confident, wrong figure. Checked
    element by element rather than assumed.

    v46: an H written out in the SMILES (`[H]`, the atom a figure colours red) is an atom here, as it is
    a node in Indigo's drawing -- through v45 RDKit dropped it and every such SMILES stopped with
    "CDXML has 5 nodes, molecule has 4 atoms". An `*` (an R group, a generic label) is Indigo's
    GenericNickname node and is matched as `*`.

    The returned list is indexed by the atoms of the SMILES AS WRITTEN (a written [H] counts). A layout
    engine that goes through a MOL file of the H-stripped molecule (the steroid template, RDKit, CoordGen,
    a series layout) draws no node for a written [H]: the drawing is then matched against the H-stripped
    molecule (the pre-v46 check) and the dropped H get None. `info` (a dict), when given, receives
    "dropped_h": the SMILES indices of the written H that are not drawn (empty when every atom is a node)."""
    from rdkit import Chem
    ps = Chem.SmilesParserParams()
    ps.removeHs = False
    m = Chem.MolFromSmiles(smiles, ps)
    nodes = node_elements(frag)
    generic = {int(g) for g in re.findall(r'<n\s+id="(\d+)"[^>]*\bNodeType="GenericNickname"', frag)}
    order = list(range(m.GetNumAtoms()))           # drawn node k <-> SMILES atom order[k]
    if len(nodes) != m.GetNumAtoms():
        for a in m.GetAtoms():
            a.SetIntProp("_vno_idx", a.GetIdx())
        try:
            stripped = Chem.RemoveHs(m)
        except Exception:
            stripped = None
        if stripped is None or len(nodes) != stripped.GetNumAtoms():
            sys.exit(f"ERROR: CDXML has {len(nodes)} nodes, molecule has {m.GetNumAtoms()} atoms"
                     + (f" ({stripped.GetNumAtoms()} without its written H)" if stripped is not None
                        and stripped.GetNumAtoms() != m.GetNumAtoms() else "")
                     + " — cannot map atom indices onto node ids")
        order = [a.GetIntProp("_vno_idx") for a in stripped.GetAtoms()]
    for k, (nid, z) in enumerate(nodes):
        i = order[k]
        want = m.GetAtomWithIdx(i).GetSymbol()
        got = "*" if nid in generic else _element_symbol(z)
        if want != got:
            sys.exit(f"ERROR: node order does not follow SMILES atom order at index {i} "
                     f"(CDXML says {got}, molecule says {want}). Bond colouring by atom index "
                     "would hit the wrong bond.")
    out = [None] * m.GetNumAtoms()
    for k, (nid, _z) in enumerate(nodes):
        out[order[k]] = nid
    if info is not None:
        info["dropped_h"] = [i for i, v in enumerate(out) if v is None]
    return out


def _bond_triple(e):
    """v47: a bond colour written [i, j, colour] in a JSON list (the adoption list's form) -> ((i, j), colour);
    None for any other entry."""
    if isinstance(e, (list, tuple)) and len(e) == 3 and all(isinstance(t, int) and not isinstance(t, bool) for t in e[:2]):
        return (int(e[0]), int(e[1])), e[2]
    return None


def _cell_atom_indices(cell):
    """Every atom index a molecule cell names (colours, radial arrows, v47: origin / highlight index lists
    and locants), for the checks that an index still means the atom the author counted."""
    idx = []
    for k in (cell.get("atom_colors") or {}) if isinstance(cell.get("atom_colors"), dict) else []:
        idx.append(int(k))
    if isinstance(cell.get("atom_colors"), list):
        for e in cell["atom_colors"]:
            idx += [int(a) for a in (e.get("atoms") or [e.get("bond")])]
    bc = cell.get("bond_colors")
    if isinstance(bc, dict):
        for k in bc:
            idx += ([int(t) for t in re.split(r"[-,\s]+", k.strip())] if isinstance(k, str) else [int(t) for t in k])
    elif isinstance(bc, list):
        for e in bc:
            tr = _bond_triple(e)
            idx += [int(t) for t in (tr[0] if tr else e.get("bond") if isinstance(e, dict) else e[0])]
    for sp in cell.get("radial") or []:
        idx.append(int(sp["from_atom"]))
    for key in ("origin", "highlight"):
        v = cell.get(key)
        for val in (v.values() if isinstance(v, dict) else []):
            if isinstance(val, (list, tuple)):
                idx += [int(t) for t in val]
    for k in (cell.get("locants") or {}):
        idx.append(int(k))
    return idx


def _refuse_dropped_h_indices(cell, dropped, where):
    """A written [H] that the layout engine did not draw: an index at or after it means one atom in the SMILES
    as written (v46: [H] counts) and another in the H-stripped molecule (v45: it did not). Refused, not
    guessed -- a confident, wrong colour is the failure this tool exists to prevent."""
    if not dropped:
        return
    first = min(dropped)
    idx = _cell_atom_indices(cell)
    bad = sorted({i for i in idx if i >= first})
    if bad:
        sys.exit(f"ERROR: {where}: the layout engine did not draw the [H] written at SMILES index "
                 f"{', '.join(map(str, dropped))}, so atom index(es) {bad} would mean different atoms counted with "
                 "and without that H. Write the SMILES without the explicit [H], or colour by indices before it.")


def color_atoms(frag, atom_colors, node_ids):
    """v46: colour atoms given by RDKit atom index -> colortable index, on the node AND on every run of its
    label. Measured through ChemDraw 22 (2026-12-12): a colour on the <n> alone leaves its label black;
    the lab's own files put it on both (red H, magenta/purple OH, blue D). An atom drawn without a label
    (a skeletal carbon) shows nothing coloured: such an index is refused -- colour its bonds instead."""
    for i, cidx in atom_colors.items():
        if not (0 <= i < len(node_ids)):
            sys.exit(f"ERROR: atom_colors index {i} is out of range for a {len(node_ids)}-atom molecule")
        nid = node_ids[i]
        m = re.search(r'<n\s+id="%d"[^>]*?(?:/>|>.*?</n>)' % nid, frag, re.S)
        if not m:
            sys.exit(f"ERROR: atom {i} (node {nid}) not found in the CDXML")
        node = m.group(0)
        if "<s " not in node:
            sys.exit(f"ERROR: atom {i} is drawn without a label (a skeletal carbon), so colouring it shows "
                     "nothing; colour its bonds (bond_colors) or write the atom with a label")
        node = re.sub(r'^<n\b', f'<n color="{cidx}"', node, count=1)
        node = re.sub(r'<s\b', f'<s color="{cidx}"', node)
        frag = frag[:m.start()] + node + frag[m.end():]
    return frag


def wavy_bonds(frag, pairs, node_ids):
    """v46: draw the bonds between the given RDKit atom index pairs wavy (Display="Wavy"). The R-group
    definition uses it for its attachment bond, the way the lab draws "R = ~~C(=O)...".
    🔴 Measured 2026-12-12 through ChemDraw 22: its Clean Up Structure turns EVERY wavy bond into a plain
    one (4 of 4 variants: in a molecule, isolated, to an unspecified node, to a blank label); without
    Clean Up all survive. A scheme with a wavy bond is to be rendered with --no-clean (compose says so)."""
    for i, j in pairs:
        a, b = node_ids[i], node_ids[j]
        def wav(mm):
            tagtxt = mm.group(1)
            B = re.search(r'\bB="(\d+)"', tagtxt)
            E = re.search(r'\bE="(\d+)"', tagtxt)
            if B and E and {int(B.group(1)), int(E.group(1))} == {a, b}:
                return f'{tagtxt} Display="Wavy"{mm.group(2)}'
            return mm.group(0)
        new = re.sub(r'(<b\b[^>]*?)(/?>)', wav, frag)
        if new == frag:
            sys.exit(f"ERROR: no bond between atoms {i} and {j} to draw wavy")
        frag = new
    return frag


def transform(frag, scale, dx, dy, id_off, bond_colors=None, node_ids=None, atom_colors=None):
    """Scale + translate a fragment and renumber every id it uses."""
    if atom_colors and node_ids:
        frag = color_atoms(frag, atom_colors, node_ids)
    # v47: the generators write atom labels at the ACS 10 pt; under a preset with another label size
    # (print75: 7 pt) every run follows it. Under ACS and slide nothing is rewritten.
    acs_size = acs1996.PRESETS[acs1996.DEFAULT_PRESET]["FONT_SIZE_PT"]
    if abs(A.FONT_SIZE_PT - acs_size) > 1e-9:
        k = A.FONT_SIZE_PT / acs_size
        frag = re.sub(r'(<s\b[^>]*?\bsize=")([\d.]+)(")',
                      lambda mm: mm.group(1) + _fmt_size(float(mm.group(2)) * k) + mm.group(3), frag)
    def ren(mm):
        return f'{mm.group(1)}"{int(mm.group(2)) + id_off}"'
    def ren_list(mm):
        return mm.group(1) + '"' + " ".join(str(int(v) + id_off) for v in mm.group(2).split()) + '"'
    def pts(mm):
        vals = [float(v) for v in mm.group(2).split()]
        out = []
        for k, v in enumerate(vals):
            if k % 2 == 0:
                out.append(v * scale + dx)
            else:
                out.append(v * scale + dy)
        return mm.group(1) + '"' + " ".join(f"{v:.4f}" for v in out) + '"'

    # colour the requested bonds BEFORE renumbering (ids still original)
    if bond_colors and node_ids:
        for (i, j), cidx in bond_colors.items():
            a, b = node_ids[i], node_ids[j]
            pat = re.compile(r'(<b\b[^>]*?)(/?>)')
            def addcol(mm):
                tagtxt = mm.group(1)
                B = re.search(r'\bB="(\d+)"', tagtxt)
                E = re.search(r'\bE="(\d+)"', tagtxt)
                if B and E and {int(B.group(1)), int(E.group(1))} == {a, b}:
                    return f'{tagtxt} color="{cidx}"{mm.group(2)}'
                return mm.group(0)
            new = pat.sub(addcol, frag)
            if new == frag:
                sys.exit(f"ERROR: no bond between atoms {i} and {j} in the CDXML — "
                         "run smi2img --atom-index and re-read the indices")
            frag = new

    # 🔴 Strip Indigo's per-atom enhanced-stereo markers here, not downstream.
    # Left in, ChemDraw draws an "Abs" indicator next to EVERY stereocentre and a
    # boxed "Abs" per fragment -- which collides with neighbouring atom labels and
    # makes it lay out and collision-resolve one indicator per centre. Measured:
    # a three-structure page took 69 s with them and is fast without.
    frag = re.sub(r'\s*EnhancedStereoType="[^"]*"', "", frag)
    frag = re.sub(r'\s*EnhancedStereoGroupNum="[^"]*"', "", frag)

    frag = re.sub(r'\b(id=)"(\d+)"', ren, frag)
    frag = re.sub(r'\b(B=)"(\d+)"', ren, frag)
    frag = re.sub(r'\b(E=)"(\d+)"', ren, frag)
    frag = re.sub(r'\b(object=)"(\d+)"', ren, frag)
    frag = re.sub(r'\b(BondOrdering=)"([\d\s]+)"', ren_list, frag)
    for attr in ("p", "BoundingBox", "Head3D", "Tail3D", "Center3D",
                 "MajorAxisEnd3D", "MinorAxisEnd3D"):
        frag = re.sub(r'\b(%s=)"([-\d.\se]+)"' % attr, pts, frag)
    return frag


# ChemDraw 22's PDF page when the CDXML carries no MacPrintInfo: A4 portrait (measured 2026-10-16;
# `<page>` Width/Height/DrawingSpace/WidthPages do not change it). The PNG is cropped to content, so
# where the drawing sits on this page only matters for the PDF and for the EMF made from it.
PAGE_W_PT, PAGE_H_PT = 595.0, 842.0


def _translate(xml, dx, dy):
    """Move every coordinate in a CDXML snippet by (dx, dy). x/y pairs only: the z of a 3D point
    (Head3D/Tail3D/...) is kept, unlike `transform`, which alternates x/y over all three values."""
    f = lambda v, d: f"{float(v) + d:.4f}"
    xml = re.sub(r'\bBoundingBox="([-\d.e]+) ([-\d.e]+) ([-\d.e]+) ([-\d.e]+)"',
                 lambda m: f'BoundingBox="{f(m[1], dx)} {f(m[2], dy)} {f(m[3], dx)} {f(m[4], dy)}"', xml)
    xml = re.sub(r'\b(Head3D|Tail3D|Center3D|MajorAxisEnd3D|MinorAxisEnd3D)="([-\d.e]+) ([-\d.e]+) ([-\d.e]+)"',
                 lambda m: f'{m[1]}="{f(m[2], dx)} {f(m[3], dy)} {m[4]}"', xml)
    return re.sub(r'(\sp)="([-\d.e]+)\s+([-\d.e]+)"', lambda m: f'{m[1]}="{f(m[2], dx)} {f(m[3], dy)}"', xml)


def _declared_extent(body):
    xs, ys = [], []
    for b in body:
        for m in re.finditer(r'\bp="([-\d.]+)\s+([-\d.]+)"', b):
            xs.append(float(m.group(1))); ys.append(float(m.group(2)))
        for m in re.finditer(r'\bBoundingBox="([-\d.]+) ([-\d.]+) ([-\d.]+) ([-\d.]+)"', b):
            xs += [float(m.group(1)), float(m.group(3))]
            ys += [float(m.group(2)), float(m.group(4))]
    return (min(xs), min(ys), max(xs), max(ys)) if xs else None


def place_on_page(body, margin=None, extra=()):
    """-> (body, info). Move the whole drawing so it starts inside ChemDraw's A4 page.

    🔴 Until v26 the composed coordinates were written as laid out, and the page box was set to
    content-minus-2-BL. A radial figure therefore started at (-114.9, -58.5) pt and ChemDraw's PDF
    cut away three of its four labelled arrows while the PNG looked whole (2026-10-16). Vertically the
    declared top is moved to `margin`: glyphs reach ~10.5 pt above the declared boxes (measured on two
    figures), so 2 BL leaves ~18 pt. Horizontally a drawing that fits gets the same left margin; one
    that does not is CENTRED (a 586 pt scheme then fits a 595 pt page) and reported, because the PDF
    gate in chemdraw_render will refuse it if its ink still leaves the page. A landscape MacPrintInfo
    is the known way to a wider page (chem-structure-studio v25)."""
    margin = PAGE_MARGIN_PT if margin is None else margin
    ext = _declared_extent(body)
    if ext is None:
        return body, {"dx": 0.0, "dy": 0.0, "warnings": []}
    x0, y0, x1, y1 = ext
    if extra:
        # v47: ink that no attribute declares (the shadow of a frame reaches past its box) counts too
        x0, y0 = min([x0] + [q[0] for q in extra]), min([y0] + [q[1] for q in extra])
        x1, y1 = max([x1] + [q[0] for q in extra]), max([y1] + [q[1] for q in extra])
    w, h = x1 - x0, y1 - y0
    warn = []
    # v43 -- author, 2026-12-08, a second time: "the habit of drawing at the edge is still there".
    # Through v42 a drawing too wide for A4 with margins was CENTRED on the page, i.e. deliberately
    # put with less than the margin each side (4.5 pt for a 586 pt scheme), and one wider than the
    # page itself went to a NEGATIVE x (a caption at -15.5 pt, measured 2026-12-08). The left margin
    # is now the margin, always; what does not fit is said, and is laid out narrower or given a
    # landscape page -- never squeezed (AGENT-CONDUCT discipline 13).
    dx = margin - x0
    if w + 2 * margin > PAGE_W_PT:
        right = PAGE_W_PT - (w + margin)
        warn.append(f"TOO WIDE FOR THE PAGE WITH MARGINS: the drawing is {w:.1f} pt wide and ChemDraw's A4 "
                    f"portrait page is {PAGE_W_PT:.0f} pt, so with the {margin:.1f} pt left margin "
                    + (f"only {right:.1f} pt is left on the right" if right >= 0 else
                       f"it runs {-right:.1f} pt past the right edge")
                    + ". It is NOT centred to squeeze it in. chemdraw_render (v43) gives such a drawing an A4 "
                    f"landscape page by itself when it fits one ({PAGE_H_PT:.0f} pt wide with the margin), and more "
                    f"sheets when it does not -- then the PDF has several pages and the PDF gate refuses it: lay "
                    f"it out narrower (fewer cells per row)")
    dy = margin - y0
    if h + 2 * margin > PAGE_H_PT:
        warn.append(f"the drawing is {h:.1f} pt tall; the page is {PAGE_H_PT:.0f} pt, so the PDF will be split")
    return [_translate(b, dx, dy) for b in body], {"dx": dx, "dy": dy, "warnings": warn}


def frag_bbox(frag):
    xs, ys = [], []
    for m in re.finditer(r'\bp="([-\d.]+)\s+([-\d.]+)"', frag):
        xs.append(float(m.group(1))); ys.append(float(m.group(2)))
    return (min(xs), min(ys), max(xs), max(ys)) if xs else (0, 0, 0, 0)


_MARKUP = re.compile(r"_\{([^}]*)\}|\^\{([^}]*)\}|((?:[^_^]|[_^](?!\{))+)")
_ITALIC = re.compile(
    r"(?<![A-Za-z0-9*])\*(?=[^\s*])(?:([^\s*]+)\*(?!\*)|([^*]*?[^\s*])\*(?![A-Za-z0-9*]))"
    r"|(?<=[0-9'])\*(RS|SR|[RSEZ])\*(?![A-Za-z0-9*])"
)


def runs_from_markup(t, base_face=0):
    """`H_{2}O` / `Cu^{2+}` -> [(txt, face)] with face 32 = subscript, 64 = superscript.

    WHY THIS EXISTS (2026-12-04, measured on FIG3 of the SAM review). A label written with
    the Unicode subscript characters (U+2080-U+2089, e.g. `S-CH₃`) is NOT typeset by ChemDraw
    as a subscript: it stays one ordinary character in the run, so the glyph comes out smaller
    than a real subscript AND sits below the baseline, visibly unlike the `5` in a neighbouring
    `S-C5'` on the same figure. ChemDraw's own subscript is the face bit, nothing else.
    Backward compatible: a string with no `_{`/`^{` returns exactly [(t, base_face)] as before.

    v45: `**5**` is bold (face 1) -- compound numbers and enzyme names are bold in the lab's own schemes
    (measured 2026-12-12 on five of its ChemDraw files: "Arial Bold" runs on numbers and enzyme labels).

    v46: `*Escherichia coli*` is italic (face 2) -- organism names and notes are italic in the lab's
    schemes (a note on where a compound is made, a strain name). A single `*` is italic only as a pair that opens before
    a non-space and closes after one, with no letter or digit outside either star, so `C*-C*` (a
    labelled carbon) and `5*` stay literal."""
    if "**" in t:
        out = []
        for i, part in enumerate(t.split("**")):
            if part:
                out += runs_from_markup(part, base_face | (1 if i % 2 else 0))
        return out
    if "*" in t and _ITALIC.search(t):
        out, pos = [], 0
        for m in _ITALIC.finditer(t):
            if m.start() > pos:
                out += runs_from_markup(t[pos:m.start()], base_face)
            inner = next(g for g in m.groups() if g is not None)
            out += runs_from_markup(inner, base_face | 2)
            pos = m.end()
        if pos < len(t):
            out += runs_from_markup(t[pos:], base_face)
        return out
    if "_{" not in t and "^{" not in t:
        return [(t, base_face)]
    out = []
    for m in _MARKUP.finditer(t):
        if m.group(1) is not None:
            out.append((m.group(1), base_face | 32))
        elif m.group(2) is not None:
            out.append((m.group(2), base_face | 64))
        elif m.group(3):
            out.append((m.group(3), base_face))
    return [r for r in out if r[0]]


def text_obj(x, y, runs, font_id, size=None, color=BLACK, justify="Center"):
    """A caption gets an explicit, generous BoundingBox.

    Without one ChemDraw wraps at a default width and a compound name like
    `(1R,2S,5R)-menthol` breaks across two lines mid-name (measured)."""
    size = A.FONT_SIZE_PT if size is None else size      # v47: the preset's size (10 pt under ACS, as before)
    # v46: a run may carry its own colour and size -- (text, face[, colour[, size]]) -- for a coloured
    # mark beside black text in one line; a 2-tuple is exactly what it was.
    def _run(r):
        txt, face = r[0], r[1]
        col = r[2] if len(r) > 2 and r[2] is not None else color
        sz = r[3] if len(r) > 3 and r[3] is not None else size
        return (f'<s font="{font_id}" size="{_fmt_size(sz)}" face="{face}" color="{col}">{_esc(txt)}</s>')
    inner = "".join(_run(r) for r in runs)
    # v43: the BOX is the text's own width (0.56 em per character, measured against ChemDraw's boxes:
    # 0.50-0.55); the WRAP width stays generous. Through v42 one number served both, so the box of a
    # 46-character caption was 483 pt wide, the "extent" of the drawing started 240 pt left of its
    # ink, and the placement that reads that extent pushed the whole figure 143 pt to the right.
    # v46: a text on several lines is as wide as its widest line and as tall as its lines.
    lines = "".join(r[0] for r in runs).split("\n")
    n_ch = max(len(line) for line in lines)
    size = max([size] + [r[3] for r in runs if len(r) > 3 and r[3] is not None])
    wrap = max(n_ch * size * 1.05, 60.0)
    w = max(n_ch * size * 0.56 + 4.0, 12.0)
    if len(lines) > 1 or justify != "Center":
        x0 = x - w / 2 if justify == "Center" else (x - w if justify == "Right" else x)
        y1 = y + size * 0.4 + (len(lines) - 1) * LINE_PITCH * size / A.FONT_SIZE_PT
        return (f'<t p="{x:.4f} {y:.4f}" BoundingBox="{x0:.4f} {y-size:.4f} '
                f'{x0 + w:.4f} {y1:.4f}" WrapWidth="{int(wrap*100)}" InterpretChemically="no" '
                f'Justification="{justify}" LineHeight="auto">{inner}</t>')
    # WrapWidth (in 1/100 pt) is what ChemDraw actually wraps on; a BoundingBox
    # alone does not stop it breaking a compound name mid-string (measured).
    # 🔴 InterpretChemically="no" (v38): without it ChemDraw 22 turns a caption that reads
    # like a formula into a STRUCTURE the moment it opens the file -- measured 2026-12-08:
    # one molecule plus the captions "MeOH" and "Et3N" went in as 1 fragment and was saved
    # back as 5 (each caption a node holding its own fragment), with no Clean Up involved;
    # with the attribute, 1. The picture does not change (0 of 228,290 pixels), which is
    # why nobody saw it: the author opening the shipped CDXML gets reagent captions that
    # are molecules -- counted by Analysis, moved by Clean Up Reaction.
    return (f'<t p="{x:.4f} {y:.4f}" BoundingBox="{x-w/2:.4f} {y-size:.4f} '
            f'{x+w/2:.4f} {y+size*0.4:.4f}" WrapWidth="{int(wrap*100)}" InterpretChemically="no" '
            f'Justification="{justify}" LineHeight="auto">{inner}</t>')


def _esc(t):
    return (t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


# 🔴 Arrowhead geometry, settled by sweeping rather than by copying.
# Indigo writes -- and a ChemDraw round-trip PRESERVES -- HeadSize="2250". In
# ChemDraw's units that is 22.5 pt: longer than a 30 pt arrow shaft, so the head
# degenerates into two hairlines that look like no head at all. ChemDraw's OWN
# round-tripped arrow renders the same way, so copying its attributes copies the
# defect. Swept HeadSize 100 / 300 / 500 / 600 / 800 / 900 / 1200 / 2250 against
# FillType None|Solid|Shaded and ArrowheadType Solid|Angle|Hollow, inspecting the
# PDF (the PNG export makes a hairline head invisible, which hid the signal for
# several rounds): 600-900 gives a clean, visible head.
# 🔴 v43 -- the sweep above was run with the head's CENTRE size held at 25, and THAT is what made
# every "Solid" head an open V: the centre size is how far the back of the head is filled in. The
# conclusion "Angle is cleanest" was a conclusion about a hollow head. What ChemDraw itself writes
# for a reaction arrow, counted over 866 arrows in 86 files the author drew (ChemDraw 20-25.5,
# 2026-12-08): ArrowheadType="Solid" in every one, and always centre = 0.875 x head, width =
# 0.25 x head (800/700/200: 440 arrows; 1000/875/250: 259; 1500/1313/375: 131). A filled head is
# what a journal scheme shows. The author, 2026-12-08: "fix the reaction arrows".
HEAD_SIZE = 1000         # ChemDraw's own numbers: head 1000, centre 875, width 250
HEAD_CENTER = 875
HEAD_WIDTH = 250
HEAD_TYPE = "Solid"


# v46: an equilibrium arrow is ChemDraw's own: two half-heads on two shafts. These are the attributes
# ChemDraw 19 wrote for the lab's equilibrium arrows (2026-12-12; both of the file's two), on this tool's
# head proportions; rendered through ChemDraw 22 horizontally and vertically and looked at.
EQUILIBRIUM_ATTRS = 'ArrowheadHead="HalfLeft" ArrowheadTail="HalfLeft" ArrowShaftSpacing="300"'


# v47: an arrow carries NO LineWidth / BoldWidth of its own. Through v46 every arrow said LineWidth="0.60"
# BoldWidth="2", an object-level override: under any other line width (the slide preset's 1.19 pt, or a
# width the author sets in ChemDraw's document settings afterwards) the arrows stayed 0.6 pt among heavier
# bonds. The width is set once, in the document header (wrap_document), and the head, which ChemDraw sizes
# in percent of the line width, follows it.
ARROW_WIDTH_ATTRS = ""


# v47 (batch 2, R10): arrow kinds beyond the reaction arrow and the equilibrium, each ChemDraw's own arrow
# object -- nothing is drawn from lines. "plain" and "equilibrium" write exactly what they wrote before.
#   retro       two shafts and an open angle head. The numbers are the adoption list's (R10): shaft spacing
#               600, head 600 / 600 / 150 of type Angle, default length 2 bond lengths -- there hand-written
#               into CDXML and drawn by ChemDraw 22 (4 arrows); not read here from a file ChemDraw saved.
#   resonance   one shaft, a full head at each end
#   dashed      LineType="Dashed"
#   nogo        NoGo="Cross": the reaction arrow crossed out ("no reaction")
#   hollow      ArrowheadType="Hollow"
# The attribute names and values are CDXML's own; which of them were seen in a ChemDraw-written file is in
# the v47 notes (equilibrium: yes, v46; the five above: no -- the merger's ChemDraw check draws each once).
ARROW_KINDS = {
    "retro":     dict(heads='ArrowheadHead="Full"', type="Angle", size=(600, 600, 150),
                      extra='ArrowShaftSpacing="600" ', pad=3.0, length_bl=2.0),
    "resonance": dict(heads='ArrowheadHead="Full" ArrowheadTail="Full"'),
    "dashed":    dict(heads='ArrowheadHead="Full"', extra='LineType="Dashed" '),
    "nogo":      dict(heads='ArrowheadHead="Full"', extra='NoGo="Cross" ', pad=3.0),
    "hollow":    dict(heads='ArrowheadHead="Full"', type="Hollow"),
}
ARROW_KIND_NAMES = ("plain", "equilibrium") + tuple(ARROW_KINDS)


def arrow_kind(kind, equilibrium=False, where="an arrow"):
    """The kind an arrow is drawn as -> one of ARROW_KIND_NAMES. `equilibrium` is the v46 flag; it and a
    `kind` that says something else are refused, as is a kind this tool does not draw."""
    if kind is None or kind == "":
        return "equilibrium" if equilibrium else "plain"
    kind = str(kind)
    if kind not in ARROW_KIND_NAMES:
        sys.exit(f"ERROR: {where}: unknown arrow kind {kind!r}; the kinds are {', '.join(ARROW_KIND_NAMES)}")
    if equilibrium and kind != "equilibrium":
        sys.exit(f"ERROR: {where}: \"equilibrium\": true and \"kind\": {kind!r} say two different arrows")
    return kind


def _arrow_style(equilibrium, kind):
    """-> (heads, head type, head size, centre, width, extra attributes, box pad) of an arrow kind."""
    kind = arrow_kind(kind, equilibrium)
    if kind == "equilibrium":
        return EQUILIBRIUM_ATTRS, HEAD_TYPE, HEAD_SIZE, HEAD_CENTER, HEAD_WIDTH, "", 3.0
    k = ARROW_KINDS.get(kind, {})
    hs, hc, hw = k.get("size", (HEAD_SIZE, HEAD_CENTER, HEAD_WIDTH))
    return (k.get("heads", 'ArrowheadHead="Full"'), k.get("type", HEAD_TYPE), hs, hc, hw, k.get("extra", ""),
            k.get("pad", 0.0))


def arrow_obj(x1, y, x2, aid, equilibrium=False, kind=None):
    heads, htype, hs, hc, hw, extra, _pad = _arrow_style(equilibrium, kind)
    return (f'<arrow id="{aid}" BoundingBox="{x1:.4f} {y-6:.4f} {x2:.4f} {y+6:.4f}" '
            f'FillType="None" {heads} ArrowheadType="{htype}" '
            f'HeadSize="{hs}" ArrowheadCenterSize="{hc}" ArrowheadWidth="{hw}" '
            f'{ARROW_WIDTH_ATTRS}{extra}'
            f'Head3D="{x2:.4f} {y:.4f} 0" Tail3D="{x1:.4f} {y:.4f} 0"/>')


def node_point(frag, nid):
    """A node's own (x, y). Attribute order is not guaranteed, so the tags are scanned."""
    for m in re.finditer(r'<n\s+([^>]*?)/?>', frag):
        attrs = m.group(1)
        i = re.search(r'\bid="(\d+)"', attrs)
        pp = re.search(r'\bp="([-\d.]+)\s+([-\d.]+)"', attrs)
        if i and pp and int(i.group(1)) == nid:
            return float(pp.group(1)), float(pp.group(2))
    sys.exit(f"ERROR: node id {nid} has no p=\"x y\" in the CDXML — cannot anchor an arrow to it")


def arrow_xy(x1, y1, x2, y2, aid, equilibrium=False, kind=None):
    """An arrow at any angle. `arrow_obj` shares one `y` between Head3D and Tail3D, so it can
    only draw a horizontal one, and a radial spoke has to go diagonally. The BoundingBox is the
    min/max of both ends so that the page-extent pass at the end of `compose` sees it -- without
    that the diagonal arrows are clipped and ChemDraw falls back to a US-Letter page.
    v46: `equilibrium` -- two half-headed shafts (see EQUILIBRIUM_ATTRS); the box then has 3 pt either side."""
    heads, htype, hs, hc, hw, extra, pad = _arrow_style(equilibrium, kind)
    return (f'<arrow id="{aid}" BoundingBox="{min(x1,x2) - pad:.4f} {min(y1,y2) - pad:.4f} '
            f'{max(x1,x2) + pad:.4f} {max(y1,y2) + pad:.4f}" '
            f'FillType="None" {heads} ArrowheadType="{htype}" '
            f'HeadSize="{hs}" ArrowheadCenterSize="{hc}" ArrowheadWidth="{hw}" '
            f'{ARROW_WIDTH_ATTRS}{extra}'
            f'Head3D="{x2:.4f} {y2:.4f} 0" Tail3D="{x1:.4f} {y1:.4f} 0"/>')


def wrap_document(body, colors, extra=()):
    """A whole CDXML document around `body` (fragments, texts, arrows as XML strings), with the
    ACS Document 1996 header and a page large enough for the drawing plus the margin. Taken out of
    `compose` unchanged in v44 so that `mechanism_step` writes the SAME header instead of a second one.
    v47: the header is the preset in use (drawing_preset; ACS Document 1996 unless one was asked for), and
    it is the ONLY place a line width is written -- no arrow overrides it."""
    # 🔴 Give the page an explicit extent. Without it ChemDraw falls back to a
    # US-Letter page (612 pt wide): a scheme wider than that gets clipped on
    # export, and the layout work to paginate it is what made a wide figure
    # hang past the default AppleEvent timeout. Measured both.
    # ⚠ 2026-10-16: on ChemDraw 22 this extent did NOT change the PDF page (A4 portrait with it,
    # and with DrawingSpace="Pages" WidthPages="2" alike); kept because it is harmless.
    xs, ys = [], []
    for b in body:
        for m in re.finditer(r'\bp="([-\d.]+)\s+([-\d.]+)"', b):
            xs.append(float(m.group(1))); ys.append(float(m.group(2)))
        for m in re.finditer(r'\bBoundingBox="([-\d.]+) ([-\d.]+) ([-\d.]+) ([-\d.]+)"', b):
            xs += [float(m.group(1)), float(m.group(3))]
            ys += [float(m.group(2)), float(m.group(4))]
    for q in extra:               # v47: ink no attribute declares (a frame's shadow), already on the page
        xs.append(float(q[0])); ys.append(float(q[1]))
    pad = PAGE_MARGIN_PT
    x0, y0 = (min(xs) - pad if xs else 0), (min(ys) - pad if ys else 0)
    x1, y1 = (max(xs) + pad if xs else 100), (max(ys) + pad if ys else 100)
    pw, ph = max(x1 - x0, 50.0), max(y1 - y0, 50.0)
    # v43: enough SHEETS for the drawing plus the margin (x1, y1 already carry `pad` = the margin).
    # ChemDraw re-places a label that touches the page's right edge ("OH" came out as O over H,
    # measured 2026-12-08), also when this file is opened by hand and never goes through
    # chemdraw_render -- which, when it does, may replace this by one landscape sheet.
    n_wp = max(1, int(math.ceil(x1 / PAGE_W_PT - 1e-9)))
    n_hp = max(1, int(math.ceil(y1 / PAGE_H_PT - 1e-9)))

    ct = "".join(f'<color r="{r}" g="{g}" b="{b}"/>' for r, g, b in colors)
    # v45b: no DrawingSpace on the page. v40-v45 wrote DrawingSpace="Poster" with a capital P, which ChemDraw
    # ignores (re-measured 2026-12-12: saved back as an ordinary sheet, without the attribute), so these
    # figures were always paged documents with zero margins; the attribute only misled this tool's own checks.
    doc = f'''<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd">
<CDXML CreationProgram="chem-structure-studio cdxml_scheme"
 BondLength="{A.FIXED_LENGTH_PT:.2f}" LineWidth="{A.LINE_WIDTH_PT:.2f}"
 BoldWidth="{A.BOLD_WIDTH_PT:.2f}" HashSpacing="{A.HASH_SPACING_PT:.2f}"
 MarginWidth="{A.MARGIN_WIDTH_PT:.2f}" BondSpacing="{A.BOND_SPACING_FRAC*100:.0f}"
 ChainAngle="{A.CHAIN_ANGLE_DEG:.0f}" LabelFont="{FONT_ID}" LabelSize="{_fmt_size(A.FONT_SIZE_PT)}"
 CaptionFont="{FONT_ID}" CaptionSize="{_fmt_size(A.FONT_SIZE_PT)}"
 ShowAtomEnhancedStereo="no" ShowAtomStereo="no" ShowBondStereo="no"
 LabelJustification="Auto" FractionalWidths="yes" InterpretChemically="yes"
 BoundingBox="{x0:.2f} {y0:.2f} {x1:.2f} {y1:.2f}"
 WindowPosition="0 0" WindowSize="0 0" PrintMargins="0 0 0 0">
  <colortable>{ct}</colortable>
  <fonttable id="1"><font id="{FONT_ID}" charset="utf-8" name="{A.FONT_FAMILY[0]}"/></fonttable>
  <page HeightPages="{n_hp}" WidthPages="{n_wp}" BoundingBox="{x0:.2f} {y0:.2f} {x1:.2f} {y1:.2f}"
        Width="{pw:.2f}" Height="{ph:.2f}">
{chr(10).join("    " + b for b in body)}
  </page>
</CDXML>
'''
    return doc


ELECTRON_MASS = 0.000548579909      # u, CODATA 2018
EXACT_MASS_LABEL = "Exact Mass: "    # ChemDraw's own prefix (ChemPropExactMass in the lab's files)


def exact_mass(smiles):
    """v46: the monoisotopic mass of what a SMILES draws, the way ChemDraw's "Exact Mass" chemical property
    shows it: most abundant isotope of each element (or the isotope written), implicit H included, and the
    mass of one electron taken off per positive charge (added per negative one).

    Measured 2026-12-12 against ChemDraw's own numbers in the lab's "exact mass" table (35 property
    objects, 33 structures RDKit reads): 31 of 33 agree to the 4th decimal, every one an ion (a charged
    N-H or a carboxylate). Without the electron term NONE of the 31 agrees (each is 0.0005 off); the two
    others differ by exactly one electron mass the other way, i.e. ChemDraw counted those two as neutral.
    Computed here atom by atom rather than with Descriptors.ExactMolWt, whose treatment of the electron
    has not been the same in every RDKit release."""
    from rdkit import Chem
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        sys.exit(f"ERROR: exact mass: RDKit cannot read {smiles!r}")
    pt = Chem.GetPeriodicTable()
    tot = 0.0
    for a in m.GetAtoms():
        z = a.GetAtomicNum()
        if z == 0:
            sys.exit(f"ERROR: exact mass: {smiles!r} holds an R group / generic atom (*), which has no mass")
        tot += pt.GetMassForIsotope(z, a.GetIsotope()) if a.GetIsotope() else pt.GetMostCommonIsotopeMass(z)
        tot += a.GetTotalNumHs() * pt.GetMostCommonIsotopeMass(1)
    return tot - Chem.GetFormalCharge(m) * ELECTRON_MASS


def exact_mass_caption(smiles, label=None):
    return f"{EXACT_MASS_LABEL if label is None else label}{exact_mass(smiles):.4f}"


# ---- v46: text on several lines (marks, enzyme names, cofactors, captions, notes) ---------------------
def _line(item, base_face, colors):
    """One line of a stacked text -> dict(runs, size, w). `item`: a string (markup: **bold**, *italic*,
    _{sub}, ^{sup}) or {"text", "color", "size", "bold", "italic"}."""
    if isinstance(item, dict):
        txt = str(item.get("text", ""))
        size = float(item.get("size", A.FONT_SIZE_PT))
        face = base_face | (1 if item.get("bold") else 0) | (2 if item.get("italic") else 0)
        col = color_index(item.get("color"), colors) if item.get("color") is not None else BLACK
    else:
        txt, size, face, col = str(item), float(A.FONT_SIZE_PT), base_face, BLACK
    runs = [(t, f, col, size) for t, f in runs_from_markup(txt, face)]
    return dict(runs=runs, size=size, w=_text_w(txt, size), text=txt)


def _lines(spec, base_face, colors):
    """A text given as a string (it may hold "\\n") or a list of lines -> [line]. Markup does not span lines."""
    out = []
    for it in (spec if isinstance(spec, list) else [spec]):
        if isinstance(it, dict):
            out += [_line(dict(it, text=part), base_face, colors) for part in str(it.get("text", "")).split("\n")]
        else:
            out += [_line(part, base_face, colors) for part in str(it).split("\n")]
    return out


def _block_baselines(lines, y, anchor):
    """-> (baselines, (top, bottom)). A line of size s is taken to reach 0.9 s above its baseline and 0.25 s
    below it (ChemDraw's own boxes for the lab's texts: 8.95 / 2.55 pt at 10 pt), and consecutive lines touch
    those boxes: 11.5 pt baseline to baseline at 10 pt, as measured (LINE_PITCH). anchor: 'top' -- `y` is the
    first line's baseline; 'bottom' -- `y` is the last line's (the block grows upward); 'middle' -- the
    block is centred on `y`."""
    rel = [0.0]
    for a, b in zip(lines, lines[1:]):
        sub_pad = 0.12 * a["size"] if any(r[1] & 32 for r in a["runs"]) else 0.0
        sup_pad = 0.25 * b["size"] if any(r[1] & 64 for r in b["runs"]) else 0.0
        rel.append(rel[-1] + 0.25 * a["size"] + sub_pad + 0.9 * b["size"] + sup_pad)
    top, bottom = -0.9 * lines[0]["size"], rel[-1] + 0.25 * lines[-1]["size"]
    off = y if anchor == "top" else (y - rel[-1] if anchor == "bottom" else y - (top + bottom) / 2.0)
    return [off + r for r in rel], (off + top, off + bottom)


def _block(x, y, lines, anchor, justify="Center"):
    """Text objects for stacked lines, one <t> per line, and the block's box."""
    bls, (top, bottom) = _block_baselines(lines, y, anchor)
    objs = [text_obj(x, b, ln["runs"], FONT_ID, justify=justify) for b, ln in zip(bls, lines)]
    w = max(ln["w"] for ln in lines)
    x0 = x - w / 2.0 if justify == "Center" else (x - w if justify == "Right" else x)
    return objs, (x0, top, x0 + w, bottom)


def ink_box(frag, scale, dx, dy):
    """v46: the box of a placed fragment INCLUDING its atom labels, for links to stop short of. The layout's
    own box is the atom centres (frag_bbox), so an arrow aimed at it ended on the "H2N" of the structure
    (seen 2026-12-12). A label may run either way from its atom (ChemDraw justifies it when it opens the
    file), so it is taken to reach its full width to each side, and 6 pt up and down."""
    xs, ys = [], []
    for m in re.finditer(r'<n\b([^>]*?)(/>|>(.*?)</n>)', frag, re.S):
        pm = re.search(r'\bp="([-\d.]+)\s+([-\d.]+)"', m.group(1))
        if not pm:
            continue
        x, y = float(pm.group(1)) * scale + dx, float(pm.group(2)) * scale + dy
        txt = "".join(re.findall(r"<s\b[^>]*>([^<]*)</s>", m.group(3) or ""))
        if txt:
            half = max(4.0, (len(txt) - 0.5) * A.FONT_SIZE_PT * 0.67)   # the first letter sits on the atom
            xs += [x - half, x + half]; ys += [y - 6.0, y + 6.0]
        else:
            xs.append(x); ys.append(y)
    return (min(xs), min(ys), max(xs), max(ys)) if xs else None


def _node_span(frag, nid):
    m = re.search(r'<n\s+id="%d"[^>]*?(?:/>|>.*?</n>)' % nid, frag, re.S)
    if not m:
        sys.exit(f"ERROR: node {nid} not found in the CDXML")
    return m


def label_dummies(frag, nids, labels):
    """v46: the n-th `*` of a SMILES is drawn as the n-th text of `labels` (default "R"), as ChemDraw's
    generic label (the lab writes R on an acylated N). Indigo draws `*` as a generic node
    labelled "*"."""
    if len(labels) > len(nids):
        sys.exit(f"ERROR: {len(labels)} abbrev text(s) but only {len(nids)} `*` atom(s) in the SMILES")
    for k, nid in enumerate(nids):
        text = _esc(str(labels[k]) if k < len(labels) else "R")
        m = _node_span(frag, nid)
        tag = re.match(r'<n\b[^>]*?(?=/?>)', m.group(0)).group(0)
        p = re.search(r'\bp="([^"]*)"', tag).group(1)
        tag = re.sub(r'\s(?:GenericNickname|NodeType)="[^"]*"', "", tag)
        new = (f'{tag} NodeType="GenericNickname" GenericNickname="{text}">'
               f'<t p="{p}" LabelJustification="Left"><s font="3" size="10" face="96">{text}</s></t></n>')
        frag = frag[:m.start()] + new + frag[m.end():]
    return frag


def bare_end(frag, nid):
    """v46: a node drawn as the open end of a bond (no label, no element): the far end of the wavy
    attachment bond of an R-group definition."""
    m = _node_span(frag, nid)
    tag = re.match(r'<n\b[^>]*?(?=/?>)', m.group(0)).group(0)
    tag = re.sub(r'\s(?:GenericNickname|NodeType|Element|NumHydrogens)="[^"]*"', "", tag)
    return frag[:m.start()] + tag + "/>" + frag[m.end():]


def _color_map(spec, colors, what):
    """{"5": "red"} | {5: 4} | [{"atoms": [5, 6], "color": "red"}] -> {5: index}; bonds: keys "0-1" or [0, 1]."""
    out = {}
    if spec is None:
        return out
    items = spec.items() if isinstance(spec, dict) else [
        _bond_triple(e) if (what != "atoms" and _bond_triple(e)) else
        ((tuple(e.get("atoms") or [e.get("bond")]) if what == "atoms" else tuple(e["bond"]), e["color"])) for e in spec]
    for k, v in items:
        if what == "atoms":
            ks = k if isinstance(k, tuple) else (k,)
            for a in ks:
                out[int(a)] = color_index(v, colors)
        else:
            key = (tuple(int(t) for t in re.split(r"[-,\s]+", k.strip())) if isinstance(k, str) else tuple(int(t) for t in k))
            if len(key) != 2:
                sys.exit(f"ERROR: bond_colors key {k!r} is not a pair of atom indices")
            out[key] = color_index(v, colors)
    return out


# ---- v47 (batch 2): colour by origin, highlight, abbreviations, locants, frames, brackets ----------------
def _labelled(frag, nid):
    m = re.search(r'<n\s+id="%d"[^>]*?(?:/>|>.*?</n>)' % nid, frag, re.S)
    return bool(m and "<s " in m.group(0))


def _set_node_attr(frag, nid, attr, val, runs=False):
    """Write attr="val" on node `nid` (and, with runs, on every run of its label, as color_atoms does)."""
    m = _node_span(frag, nid)
    node = re.sub(r'^<n\b', f'<n {attr}="{val}"', m.group(0), count=1)
    if runs:
        node = re.sub(r'<s\b', f'<s {attr}="{val}"', node)
    return frag[:m.start()] + node + frag[m.end():]


def _set_bond_attr(frag, a, b, attr, val):
    """Write attr="val" on the bond between nodes a and b; -> (frag, found)."""
    hit = []
    def add(mm):
        tagtxt = mm.group(1)
        B = re.search(r'\bB="(\d+)"', tagtxt)
        E = re.search(r'\bE="(\d+)"', tagtxt)
        if B and E and {int(B.group(1)), int(E.group(1))} == {a, b}:
            hit.append(1)
            return f'{tagtxt} {attr}="{val}"{mm.group(2)}'
        return mm.group(0)
    return re.sub(r'(<b\b[^>]*?)(/?>)', add, frag), bool(hit)


# The attribute a highlight is written as. "highlightColor" is the adoption list's spelling (R19); it was NOT
# read here from a file ChemDraw saved -- an attribute ChemDraw does not know is dropped when it saves, and
# the merger's ChemDraw check counts what is left.
HIGHLIGHT_ATTR = "highlightColor"
ORIGIN_MCS_MIN = 0.6          # a building block is followed when >= 60 % of its heavy atoms are found again


def origin_atoms(pm, value, where):
    """An "origin" / "highlight" value of a CELL -> sorted atom indices. A list is atom indices of the SMILES
    as written; a string is a SMARTS and every match counts (it must match: a pattern that colours nothing
    is refused, not skipped)."""
    from rdkit import Chem
    n = pm.GetNumAtoms()
    if isinstance(value, str):
        q = Chem.MolFromSmarts(value)
        if q is None:
            sys.exit(f"ERROR: {where}: {value!r} is not a SMARTS")
        ms = pm.GetSubstructMatches(q, uniquify=True)
        if not ms:
            sys.exit(f"ERROR: {where}: the SMARTS {value!r} matches nothing in this structure")
        return sorted({i for mt in ms for i in mt})
    if isinstance(value, (list, tuple)) and all(isinstance(t, int) and not isinstance(t, bool) for t in value):
        bad = [t for t in value if not 0 <= t < n]
        if bad:
            sys.exit(f"ERROR: {where}: atom index(es) {bad} out of range for a {n}-atom structure")
        return sorted(set(value))
    sys.exit(f"ERROR: {where}: give a SMARTS string or a list of atom indices, not {value!r}")


def origin_by_mcs(pm, block):
    """Where the building block `block` (a SMILES) is in the structure `pm`, by maximum common substructure
    (elements must agree, bond orders need not: a C=O that became C-O is still the same two atoms; ring atoms
    match ring atoms). -> (sorted atom indices or None, why). None when under ORIGIN_MCS_MIN of the block is
    found, when the search timed out, or when the block can be laid on the structure in more than one place
    -- an ambiguous origin is said and left black, never guessed."""
    from rdkit import Chem
    from rdkit.Chem import rdFMCS
    bm = Chem.MolFromSmiles(block)
    if bm is None:
        sys.exit(f"ERROR: origin: RDKit cannot read the building block {block!r}")
    res = rdFMCS.FindMCS([bm, pm], ringMatchesRingOnly=True, completeRingsOnly=True, timeout=5,
                         bondCompare=rdFMCS.BondCompare.CompareAny)
    if res.canceled:
        return None, "the search timed out"
    nb = sum(1 for a in bm.GetAtoms() if a.GetAtomicNum() > 1)
    if res.numAtoms < max(2, math.ceil(ORIGIN_MCS_MIN * nb - 1e-9)):
        return None, f"only {res.numAtoms} of its {nb} atoms are found"
    q = Chem.MolFromSmarts(res.smartsString)
    sets = {frozenset(mt) for mt in pm.GetSubstructMatches(q, uniquify=True, maxMatches=64)}
    if len(sets) != 1:
        return None, f"it can be laid on the structure in {len(sets)} places"
    return sorted(next(iter(sets))), f"{res.numAtoms} of its {nb} atoms"


def apply_origin(frag, pm, nids, cell, fig_origin, colors, abbr, where, warns):
    """Colour a structure by where its atoms come from (R19) -> (frag, records). One colour is written on the
    LABELS of the atoms named, on every BOND between two of them and on a condensed label whose whole group
    is named -- a skeletal carbon has nothing of its own to colour, its bonds carry it. A cell's own
    "origin": {colour: SMARTS | [atom indices]} must hit; the figure's "origin": {colour: building-block
    SMILES} is followed into each structure by maximum common substructure and, where that is ambiguous or
    too little is found, is left black and SAID (`warns`). "highlight" takes the same values and writes
    HIGHLIGHT_ATTR instead of the ink colour. What atom_colors / bond_colors set by hand is not overwritten.
    An atom claimed by two colours is refused: one colour, one meaning."""
    own, hl = cell.get("origin"), cell.get("highlight")
    for name, v in (("origin", own), ("highlight", hl)):
        if v is not None and v is not False and not isinstance(v, dict):
            sys.exit(f"ERROR: {where}: \"{name}\" is an object {{colour: SMARTS or [atom indices]}}")
    hand_atoms = set(_color_map(cell.get("atom_colors"), list(colors), "atoms"))
    hand_bonds = {frozenset(k) for k in _color_map(cell.get("bond_colors"), list(colors), "bonds")}
    group_of = [(lab, nb, g) for lab, nb, g in (abbr or [])]
    rec = []

    def paint(atoms, attr, cidx):
        nonlocal frag
        aset = set(atoms)
        for i in sorted(aset):
            nid = nids[i]
            if nid is None:
                continue
            if attr == "color":
                if i not in hand_atoms and _labelled(frag, nid):
                    frag = _set_node_attr(frag, nid, attr, cidx, runs=True)
            else:
                frag = _set_node_attr(frag, nid, attr, cidx)
        for b in pm.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            if i in aset and j in aset and nids[i] is not None and nids[j] is not None \
                    and not (attr == "color" and frozenset((i, j)) in hand_bonds):
                frag, _found = _set_bond_attr(frag, nids[i], nids[j], attr, cidx)
        for lab, nb, g in group_of:
            if set(g["atoms"]) <= aset:
                frag = _set_node_attr(frag, lab, attr, cidx, runs=(attr == "color"))
                if g["attach"] in aset:
                    frag, _found = _set_bond_attr(frag, lab, nb, attr, cidx)

    claimed = {}

    def claim(atoms, colour, strict):
        clash = sorted(i for i in atoms if claimed.get(i, colour) != colour)
        if clash:
            if strict:
                sys.exit(f"ERROR: {where}: atom(s) {clash} are given two origin colours ({claimed[clash[0]]!r} and "
                         f"{colour!r}); one colour, one meaning")
            return False
        for i in atoms:
            claimed[i] = colour
        return True

    if isinstance(own, dict):
        for colour, value in own.items():
            atoms = origin_atoms(pm, value, f"{where}, origin {colour!r}")
            claim(atoms, colour, True)
            paint(atoms, "color", color_index(colour, colors))
            rec.append(dict(where=where, kind="origin", colour=colour, atoms=atoms,
                            by=("SMARTS " + value) if isinstance(value, str) else "atom indices"))
    elif own is None and fig_origin:
        for colour, block in fig_origin.items():
            atoms, why = origin_by_mcs(pm, str(block))
            if atoms is not None and not claim(atoms, colour, False):
                atoms, why = None, "its atoms are already another origin colour's"
            if atoms is None:
                warns.append(f"{where}: origin {colour!r} ({block}) is NOT coloured here: {why}")
                continue
            paint(atoms, "color", color_index(colour, colors))
            rec.append(dict(where=where, kind="origin", colour=colour, atoms=atoms,
                            by=f"maximum common substructure with {block} ({why})"))
    if isinstance(hl, dict):
        for colour, value in hl.items():
            atoms = origin_atoms(pm, value, f"{where}, highlight {colour!r}")
            paint(atoms, HIGHLIGHT_ATTR, color_index(colour, colors))
            rec.append(dict(where=where, kind="highlight", colour=colour, atoms=atoms,
                            by=("SMARTS " + value) if isinstance(value, str) else "atom indices"))
    return frag, rec


def abbreviation_gate(path, cells):
    """The gate of R16: the finished document is READ BACK (RDKit, the labels with the expansion they hold)
    and every compound drawn with a label must come back with the InChIKey of its SMILES as written. A
    compound whose stereo was declared open (allow_undefined / allow_enhanced) is compared on the first 14
    characters. When one does not come back the document is removed and the run stops."""
    import chemdraw_render as CR
    rd = CR.offline_read(path)
    keys = [k for k in (rd.get("keys") or []) if k]
    bad = []
    for c in cells:
        ok = c["inchikey"] in keys or (c["loose"] and any(k[:14] == c["inchikey"][:14] for k in keys))
        c["read_back"] = bool(ok)
        if not ok:
            bad.append(c)
    if bad or not rd.get("ok"):
        try:
            os.remove(path)
        except OSError:
            pass
        sys.exit("ERROR: abbreviation gate: " + (f"the document could not be read back ({rd.get('why')})" if not rd.get("ok")
                 else "; ".join(f"{c['where']} ({', '.join(c['labels'])}) does not read back as {c['inchikey']}" for c in bad))
                 + ". Nothing is written.")
    return cells


def condense(smiles, labels):
    """v47 (R16): the SMILES of a whole compound with the groups named in `labels` (texts of
    mechanism_step.ABBREVIATIONS -- the ONE table -- or "Text=*group SMILES") each replaced by a `*`, to be
    drawn as that label. Every occurrence of a group is condensed; a label listed earlier wins where two
    overlap. -> dict(smiles, groups=[dict(text, group, what, atoms, attach, dummy)], index={written atom ->
    atom of the condensed SMILES}), `dummy` being the group's `*` in the condensed SMILES.
    The identity of the compound stays that of the SMILES as written; a label with no known expansion is
    REFUSED (never drawn as a bare text ChemDraw would have to guess), and so is a group that is not there.
    Before anything is drawn the condensed SMILES is expanded back (mechanism_step.expand_smiles) and must
    give the InChIKey of the SMILES as written."""
    import mechanism_step as MS
    from rdkit import Chem
    from rdkit.Chem import inchi
    ps = Chem.SmilesParserParams()
    ps.removeHs = False
    pm = Chem.MolFromSmiles(smiles, ps)
    if pm is None:
        sys.exit(f"ERROR: RDKit cannot read {smiles!r}")
    if any(a.GetAtomicNum() == 0 for a in pm.GetAtoms()):
        sys.exit("ERROR: \"abbreviate\" takes the SMILES of the WHOLE compound; this one has a `*` "
                 "(\"abbrev\" names the label of a `*` and pins no identity)")
    if not isinstance(labels, (list, tuple)) or not labels:
        sys.exit("ERROR: \"abbreviate\" is a list of labels, e.g. [\"OTBS\", \"Ph\"]")
    qp = Chem.AdjustQueryParameters.NoAdjustments()
    qp.makeDummiesQueries = True
    qp.adjustDegree = True
    qp.adjustDegreeFlags = Chem.ADJUST_IGNOREDUMMIES
    taken, atts, found = set(), set(), []
    for entry in labels:
        try:
            text, group, what = MS.parse_abbrev(str(entry))
        except ValueError as ex:
            sys.exit(f"ERROR: abbreviate: {ex}")
        if group is None:
            sys.exit(f"ERROR: abbreviate: the expansion of {text!r} is not known, so it is not drawn (a label "
                     f"without its atoms pins no identity). Known: {', '.join(sorted(MS.ABBREVIATIONS))}; or give "
                     f"the group yourself: \"{text}=*<group SMILES>\"")
        gm = Chem.MolFromSmiles(group)
        if any(a.GetAtomicNum() == 0 for a in gm.GetAtoms() if a.GetIdx()):
            sys.exit(f"ERROR: abbreviate: {text!r} holds an unspecified group (R), so it cannot be found in a compound")
        first_q = gm.GetAtomWithIdx(0).GetNeighbors()[0].GetIdx()
        q = Chem.AdjustQueryProperties(gm, qp)
        hits = 0
        for mt in pm.GetSubstructMatches(q, useChirality=True, uniquify=True):
            att, grp = mt[0], set(mt[1:])
            if att in taken or grp & taken or grp & atts:
                continue
            taken |= grp
            atts.add(att)
            found.append(dict(text=text, group=group, what=what, atoms=sorted(grp), attach=att, first=mt[first_q]))
            hits += 1
        if not hits:
            sys.exit(f"ERROR: abbreviate: no {text} ({group}) in {smiles!r}"
                     + (" that is not already inside another label" if taken else ""))
    rw = Chem.RWMol(pm)
    for a in rw.GetAtoms():
        a.SetIntProp("_full", a.GetIdx())
    kill = []
    for k, f in enumerate(found):
        a = rw.GetAtomWithIdx(f["first"])
        a.SetAtomicNum(0)
        a.SetFormalCharge(0)
        # two labels on one centre are two different ligands: written plain, both are `*` and RDKit drops the
        # centre's @ (seen on Boc-Ala-OMe: 'CC(*)*'). An isotope number keeps them apart in the SMILES; the
        # layout engine draws [1*] as it draws *.
        a.SetIsotope(k + 1 if len(found) > 1 else 0)
        a.SetNumExplicitHs(0)
        a.SetNoImplicit(False)
        a.SetIsAromatic(False)
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        a.SetIntProp("_grp", k)
        kill += [i for i in f["atoms"] if i != f["first"]]
    for i in sorted(kill, reverse=True):
        rw.RemoveAtom(i)
    cm = rw.GetMol()
    Chem.Kekulize(cm, clearAromaticFlags=True)
    csm = Chem.MolToSmiles(cm, canonical=False, kekuleSmiles=True)
    order = list(cm.GetPropsAsDict(True, True)["_smilesAtomOutputOrder"])
    index, groups = {}, [None] * len(found)
    for k, ci in enumerate(order):
        a = cm.GetAtomWithIdx(ci)
        if a.HasProp("_grp"):
            groups[a.GetIntProp("_grp")] = k
        else:
            index[a.GetIntProp("_full")] = k
    by_dummy = sorted(range(len(found)), key=lambda g: groups[g])
    out = [dict(found[g], dummy=groups[g]) for g in by_dummy]
    key = lambda smi: inchi.MolToInchiKey(Chem.MolFromSmiles(smi))
    try:
        back = MS.expand_smiles(csm, [g["group"] for g in out])
        same = key(back) == key(smiles)
    except Exception as ex:
        back, same = f"{type(ex).__name__}: {ex}", False
    if not same:
        sys.exit(f"ERROR: abbreviate: {smiles!r} condensed to {csm!r} does not expand back to the same compound "
                 f"({back}); nothing is drawn")
    return dict(smiles=csm, groups=out, index=index)


def _refuse_abbreviated_indices(cell, cond, where):
    """An atom index that now lies inside a label names nothing that is drawn: refused, with the label."""
    inside = {i: g["text"] for g in cond["groups"] for i in g["atoms"]}
    bad = sorted({i for i in _cell_atom_indices(cell) if i in inside})
    if bad:
        sys.exit(f"ERROR: {where}: atom index(es) {bad} are inside the label(s) "
                 f"{sorted({inside[i] for i in bad})} and are not drawn; colour or mark atoms outside the label, "
                 "or leave that group out of \"abbreviate\"")


def attach_expansions(placed, abbr, id_off, tmp):
    """Turn the label nodes of a PLACED fragment (final coordinates and ids) into ChemDraw Nickname nodes
    that hold their expansion (mechanism_step.group_fragment / set_nickname: the v46 way, kept by ChemDraw
    through Clean Up and a second open). A label whose bond comes from its RIGHT is right-justified, so that
    ChemDraw shows the forward text turned round ("OTBS" as "TBSO"); only forward spellings are sent.
    `abbr`: [(label node id, neighbour node id, group dict)] with the ids as before `id_off`."""
    import xml.etree.ElementTree as ET
    import mechanism_step as MS
    top = max(int(v) for v in re.findall(r'\bid="(\d+)"', placed))
    nxt = max(top + 1, id_off + 1000)
    acs_bl = acs1996.PRESETS[acs1996.DEFAULT_PRESET]["FIXED_LENGTH_PT"]
    for nid, nb, g in abbr:
        node_p, nbr_p = node_point(placed, nid + id_off), node_point(placed, nb + id_off)
        try:
            inner, nxt = MS.group_fragment(g["group"], node_p, nbr_p, nxt, tmp)
        except ValueError as ex:
            sys.exit(f"ERROR: abbreviation {g['text']!r}: {ex}")
        if abs(BOND_PT - acs_bl) > 1e-9:          # the group is laid out at the ACS bond length; follow the preset
            k = BOND_PT / acs_bl
            for el in inner.iter():
                if el.tag in ("n", "t") and el.get("p"):
                    x, y = (float(v) for v in el.get("p").split()[:2])
                    el.set("p", f"{node_p[0] + (x - node_p[0]) * k:.4f} {node_p[1] + (y - node_p[1]) * k:.4f}")
            for el in inner.findall("n"):
                if el.get("NodeType") == "ExternalConnectionPoint":
                    el.set("p", f"{nbr_p[0]:.4f} {nbr_p[1]:.4f}")
        m = _node_span(placed, nid + id_off)
        nd = ET.fromstring(m.group(0))
        MS.set_nickname(nd, inner)
        t = nd.find("t")
        if t is not None and nbr_p[0] > node_p[0] + 0.5:
            t.set("LabelJustification", "Right")
            t.set("LabelAlignment", "Right")
        placed = placed[:m.start()] + ET.tostring(nd, encoding="unicode") + placed[m.end():]
    if nxt >= id_off + 2000:
        sys.exit("ERROR: the expansions of this structure's labels need more ids than one structure has room for")
    return placed


LOCANT_SIZE_FRAC = 0.7        # a position number is 0.7 of the label size, bold and grey
LOCANT_GREY = (0.5, 0.5, 0.5)


def locant_point(atom_xy, nbr_xy, labelled):
    """Where the number of an atom goes: 0.8 bond lengths from the atom (1.05 from a labelled one) in the
    direction, of twelve, that is furthest from every bond of the atom (ties: upward first). Bonds only --
    what else is near is not looked at; chemdraw_render's near check reads the finished page."""
    dirs = [math.atan2(y - atom_xy[1], x - atom_xy[0]) for x, y in nbr_xy]
    best, best_sep = -math.pi / 2, -1.0
    for k in (9, 3, 0, 6, 10, 8, 11, 7, 1, 5, 2, 4):
        th = k * math.pi / 6.0
        sep = min([abs((th - d + math.pi) % (2 * math.pi) - math.pi) for d in dirs] or [math.pi])
        if sep > best_sep + 1e-6:
            best, best_sep = th, sep
    r = (1.05 if labelled else 0.8) * BOND_PT
    return atom_xy[0] + r * math.cos(best), atom_xy[1] + r * math.sin(best)


FRAME_PAD_BL = 0.6
FRAME_CORNER = 500            # hundredths of a point, as the arrowhead sizes are written; NOT read from a ChemDraw file
FRAME_SHADOW_PT = 4.0         # the adoption list's shadow (R22: 4 pt)
BRACKET_TYPES = {"square": "SquarePair", "round": "RoundPair", "curly": "CurlyPair"}


def frame_obj(x0, y0, x1, y1, gid, rounded=True, shadow=True, color=None):
    """A frame as ChemDraw's own rectangle graphic -> (xml, extra extent points). The box is written far
    corner first, as ChemDraw writes a dragged graphic. A shadow is drawn FRAME_SHADOW_PT to the right of and
    below the box, outside what the box declares: those points are returned for the page-margin measurement.
    RectangleType / CornerRadius / ShadowSize are CDXML's names; not read here from a ChemDraw-written file."""
    kinds = (["RoundEdge"] if rounded else []) + (["Shadow"] if shadow else [])
    attrs = f'RectangleType="{" ".join(kinds) or "Plain"}"'
    if rounded:
        attrs += f' CornerRadius="{FRAME_CORNER}"'
    if shadow:
        attrs += f' ShadowSize="{int(round(FRAME_SHADOW_PT * 100))}"'
    if color is not None:
        attrs += f' color="{color}"'
    xml = (f'<graphic id="{gid}" BoundingBox="{x1:.4f} {y1:.4f} {x0:.4f} {y0:.4f}" '
           f'GraphicType="Rectangle" {attrs}/>')
    return xml, ([(x1 + FRAME_SHADOW_PT, y1 + FRAME_SHADOW_PT)] if shadow else [])


def bracket_obj(x0, y0, x1, y1, gid, kind="square", color=None):
    """A pair of brackets as ONE ChemDraw bracket graphic whose box holds both (BracketType "...Pair"; this
    is how chemdraw_render.near_report reads one). Not read here from a ChemDraw-written file."""
    if kind not in BRACKET_TYPES:
        sys.exit(f"ERROR: unknown bracket kind {kind!r}; the kinds are {', '.join(BRACKET_TYPES)}")
    col = f' color="{color}"' if color is not None else ""
    return (f'<graphic id="{gid}" BoundingBox="{x0:.4f} {y0:.4f} {x1:.4f} {y1:.4f}" '
            f'GraphicType="Bracket" BracketType="{BRACKET_TYPES[kind]}"{col}/>')


# ---- v47: what a spec may say. A key this tool does not use is refused, not skipped ---------------------
# Through v46 a cell was read with .get(): a spec written for a feature this tool lacks ("kind": "retro",
# "box": true, "above_smiles": ...) composed with exit 0 and no word, and drew a plain arrow.
SPEC_KEYS = {"rows", "extra_colors", "matrix", "row_gap_bl", "col_gap_bl", "caption_drop_bl", "arrow_len_bl",
             "links", "label_room", "row_gaps_bl", "series", "template", "preset", "spacing", "numbers_from",
             "origin", "boxes", "brackets"}
_ANY_CELL = {"id", "align", "dy_bl"}
CELL_KEYS = {
    "arrow":    {"arrow", "above", "below", "length", "equilibrium", "color",
                 "kind", "above_smiles", "below_smiles"} | _ANY_CELL,
    "plus":     {"plus", "color"} | _ANY_CELL,
    "blank":    {"blank", "width_bl"} | _ANY_CELL,
    "label":    {"label", "width_bl", "italic", "bold", "color", "size"} | _ANY_CELL,
    "molecule": {"smiles", "caption", "name", "number", "color", "allow_undefined", "allow_enhanced", "template",
                 "series", "exact_mass", "exact_mass_label", "atom_colors", "bond_colors", "abbrev", "cut", "rdef",
                 "radial", "abbreviate", "origin", "highlight", "locants"} | _ANY_CELL,
}
_KIND_FLAG = {"arrow": "arrow", "plus": "plus", "blank": "blank", "label": "label", "smiles": "molecule"}
RADIAL_KEYS = {"from_atom", "angle", "length_bl", "gap_bl", "label", "sublabel", "color"}
LINK_KEYS = {"from", "to", "equilibrium", "gap_bl", "left", "right", "above", "below", "kind"}
ON_ARROW_KEYS = {"smiles", "number", "allow_undefined", "allow_enhanced"}       # "above_smiles" / "below_smiles"
BOX_KEYS = {"cells", "pad_bl", "round", "shadow", "color"}
BRACKET_KEYS = {"cells", "pad_bl", "kind", "sub", "sup", "color"}
LINE_KEYS = {"text", "color", "size", "bold", "italic"}
COLOR_ENTRY_KEYS = {"atoms", "bond", "color"}


def _cell_kind(cell):
    """The kind compose() takes a cell for, in its own order of precedence; None when it is none of them."""
    if cell.get("arrow"):
        return "arrow"
    if cell.get("plus"):
        return "plus"
    if cell.get("blank"):
        return "blank"
    if cell.get("label") is not None:
        return "label"
    if "smiles" in cell:
        return "molecule"
    return None


def spec_problems(rows, links=None, top=None):
    """-> [(where, key, why)] for every key of a spec that this tool would not use. A key that starts
    with "_" is a comment. `top`: the whole spec dict, to check its own keys too (the command line does)."""
    out = []

    def keys_of(d):
        return [k for k in d if not str(k).startswith("_")]

    def sub_dicts(where, value, allowed, what):
        for k, it in enumerate(value if isinstance(value, (list, tuple)) else []):
            if isinstance(it, dict):
                out.extend((f"{where}, {what} {k}", key, f"not a key of {what}")
                           for key in keys_of(it) if key not in allowed)

    if top is not None:
        out.extend(("top level", k, "not a key of this tool") for k in keys_of(top) if k not in SPEC_KEYS)
    if not isinstance(rows, (list, tuple)) or not all(isinstance(r, (list, tuple)) for r in rows):
        return out + [("rows", "rows", "must be a list of rows, each a list of cells")]
    for ri, row in enumerate(rows):
        for ci, cell in enumerate(row):
            where = f"row {ri}, cell {ci}"
            if not isinstance(cell, dict):
                out.append((where, repr(cell)[:30], "a cell must be an object {...}"))
                continue
            kind = _cell_kind(cell)
            if kind is None:
                out.append((where, ", ".join(map(str, keys_of(cell))) or "{}",
                            "none of smiles / arrow / label / blank / plus: not a cell this tool draws"))
                continue
            where += f" ({kind})"
            for k in keys_of(cell):
                if k in CELL_KEYS[kind]:
                    continue
                if k in _KIND_FLAG and k != "smiles" and not cell[k]:
                    continue                      # "arrow": false and the like: a flag switched off
                owners = sorted(kk for kk, ks in CELL_KEYS.items() if k in ks)
                out.append((where, k, (f"a key of {' / '.join(owners)} cells; a cell of kind {kind} does not use it"
                                       if owners else "not a key of this tool")))
            for side in ("above", "below", "label", "caption"):
                sub_dicts(where, cell.get(side), LINE_KEYS, f"\"{side}\" line")
            sub_dicts(where, cell.get("radial"), RADIAL_KEYS, "\"radial\" arrow")
            sub_dicts(where, cell.get("atom_colors"), COLOR_ENTRY_KEYS, "\"atom_colors\" entry")
            sub_dicts(where, cell.get("bond_colors"), COLOR_ENTRY_KEYS, "\"bond_colors\" entry")
            for side in ("above_smiles", "below_smiles"):
                sub_dicts(where, [cell.get(side)], ON_ARROW_KEYS, f"\"{side}\"")
    for k, lk in enumerate(links or ()):
        where = f"link {k}"
        if not isinstance(lk, dict):
            out.append((where, repr(lk)[:30], "a link must be an object {...}"))
            continue
        out.extend((where, key, "not a key of a link") for key in keys_of(lk) if key not in LINK_KEYS)
        for side in ("left", "right", "above", "below"):
            sub_dicts(where, lk.get(side), LINE_KEYS, f"\"{side}\" line")
    if top is not None:
        for name, allowed in (("boxes", BOX_KEYS), ("brackets", BRACKET_KEYS)):
            v = top.get(name)
            if v is None:
                continue
            if not isinstance(v, (list, tuple)) or not all(isinstance(it, dict) for it in v):
                out.append((name, name, "must be a list of objects {\"cells\": [ids], ...}"))
                continue
            sub_dicts("top level", v, allowed, f"\"{name}\" entry")
    return out


def check_spec(rows, links=None, top=None):
    """Stop, listing them, when the spec has keys this tool does not use (see spec_problems)."""
    bad = spec_problems(rows, links, top)
    if not bad:
        return
    by = {}
    for where, key, why in bad:
        by.setdefault((where, why), []).append(str(key))
    lines = [f"  {where}: {', '.join(keys)} -- {why}" for (where, why), keys in by.items()]
    kinds = sorted({k for k in CELL_KEYS for (where, _why) in by if f"({k})" in where})
    takes = [f"  keys of a cell of kind {k}: {', '.join(sorted(CELL_KEYS[k]))}" for k in kinds]
    sys.exit(f"ERROR: the spec has {len(bad)} key(s) this tool does not use. Through v46 they were skipped "
             "without a word and the figure came out as if they were not there; v47 stops instead:\n"
             + "\n".join(lines + takes)
             + "\n  (a key that starts with \"_\" is a comment and is skipped)")


# ---- v47: named spacings of a reaction row -----------------------------------------------------------------
# "default" is what this tool has drawn since v43 and stays the default. "synthesis" is OPT-IN (spec
# "spacing": "synthesis", --spacing synthesis): the synthesis-route spacing of the 2026-12-12 adoption
# list (R12, counted there on 51 reaction arrows) -- a structure 1.05 bond lengths (15.1 pt) from its arrow, the arrow as long as its longest
# condition line plus one bond length each side, the box of the text above ending 7.4 pt over the shaft and
# the box of the text below starting 6.8 pt under it (0.74 / 0.68 em of the 10 pt text). With it a structure
# is measured with its atom labels (label_room), or 15.1 pt would be counted from an atom centre and the
# arrow would run into "OH". The author has not ruled on making it the default.
SPACINGS = {
    "default":   dict(col_gap_bl=1.6, arrow_pad_bl=1.0, arrow_floor=True, label_room=False,
                      above_bl=0.75, below_bl=1.1, above_em=None, below_em=None),
    "synthesis": dict(col_gap_bl=1.05, arrow_pad_bl=2.0, arrow_floor=False, label_room=True,
                      above_bl=None, below_bl=None, above_em=0.74, below_em=0.68),
}
# Text on an arrow, on one line or several: the block ABOVE is anchored by its LAST line and grows upward,
# the block BELOW by its FIRST line and grows downward. Through v46 a string with a line break was one text
# anchored by its first baseline at the one-line height, so its second line sat on the shaft.
ARROW_TEXT_ANCHOR = {"above": "bottom", "below": "top"}


def _spacing(name):
    name = "default" if name is None else str(name)
    if name not in SPACINGS:
        sys.exit(f"ERROR: unknown spacing {name!r}; the spacings are {', '.join(SPACINGS)}")
    return dict(SPACINGS[name], name=name)


def _arrow_text(cell, side, colors):
    """The text above / below an arrow cell -> (lines, tall); (None, False) without text. A list is taken
    line by line as written (v46); a string is split at its line breaks and keeps its meaning (above: bold).
    `tall`: the block counts in the row's height -- a list or several lines; one line of a string does not
    (it never did, and counting it would respace every existing scheme)."""
    v = cell.get(side)
    if v is None or v == "" or v == []:
        return None, False
    if isinstance(v, (list, dict)):
        return _lines(v if isinstance(v, list) else [v], 0, colors), True
    lines = _lines(str(v), 1 if side == "above" else 0, colors)
    return lines, len(lines) > 1


def _arrow_text_drop(side, lines, sp):
    """How far from the shaft the anchoring baseline of a text block is, in pt: the LAST line's baseline for
    the block above, the FIRST line's for the block below. default: 0.75 / 1.1 bond lengths (v43-v46).
    synthesis: by the line's BOX, taken as in _block_baselines (0.25 of its size under the baseline, 0.9 over
    it) -- the box above ends 0.74 em over the shaft, the box below starts 0.68 em under it."""
    if side == "above":
        if sp["above_em"] is None:
            return sp["above_bl"] * BOND_PT
        return sp["above_em"] * A.FONT_SIZE_PT + 0.25 * lines[-1]["size"]
    if sp["below_em"] is None:
        return sp["below_bl"] * BOND_PT
    return sp["below_em"] * A.FONT_SIZE_PT + 0.9 * lines[0]["size"]


# ---- v47: one compound number, one compound ---------------------------------------------------------------
_NUM = r"\d{1,3}[a-z]?'{0,2}"
_NUM_BOLD = re.compile(r"\*\*\(?(%s)\)?\*\*" % _NUM)
_NUM_WHOLE = re.compile(r"^\(?(%s)\)?$" % _NUM)
_NUM_TRAIL = re.compile(r"[A-Za-z\])]\s*\((%s)\)$" % _NUM)


def compound_number(cell):
    """The compound number a molecule cell is drawn under, or None.

    "number": "11" on the cell says it outright ("number": false: this cell has none, whatever its caption
    looks like). Without it the caption (then the name) is read, and only three shapes count as a number:
    the whole line is one (`12`, `**12**`, `(3)`, `12a`, `3'`), ONE bold number in it (`ester (**2**)`,
    `**12** (87%)`), or a name followed by one in brackets (`SAM (1)`). Anything else -- `C5`, `(2S)-2`,
    two bold numbers -- is not guessed at."""
    if "number" in cell:
        v = cell["number"]
        if v is None or v is False or v == "":
            return None
        if v is True:
            sys.exit("ERROR: \"number\": true says nothing; give the number (\"number\": \"11\") or false")
        return str(v).strip()
    for src in (cell.get("caption"), cell.get("name")):
        if not isinstance(src, str) or not src.strip():
            continue
        bold = set(_NUM_BOLD.findall(src))
        if len(bold) == 1:
            return bold.pop()
        if bold:
            return None
        found = set()
        for line in src.split("\n"):
            plain = line.replace("*", "").strip()
            m = _NUM_WHOLE.match(plain) or _NUM_TRAIL.search(plain)
            if m:
                found.add(m.group(1))
        return found.pop() if len(found) == 1 else None
    return None


def ledger_identity(smiles):
    """What a compound number is held to -> (identity, inchikey or None, canonical SMILES). The InChIKey is
    COMPUTED by RDKit from the SMILES (never typed). Two cases have no key, as in the identity file
    (stereo_gate, v41): a SMILES with a racemic / relative stereo group (`|&1:..|`, `|o1:..|`) -- a standard
    InChIKey would name ONE enantiomer, which the string does not claim -- is held to its canonical CXSMILES,
    so "rac-3" and "(S)-3" under one number are two structures; and a structure with an R group or a cut
    bond (`*`) has no InChI and is held to its canonical SMILES."""
    from rdkit import Chem, rdBase
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        sys.exit(f"ERROR: RDKit cannot read {smiles!r}")
    can = Chem.MolToSmiles(m)
    rel = [g for g in m.GetStereoGroups() if g.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE]
    if rel:
        try:                                    # an absolute group (|a:..|) says nothing a plain SMILES does not;
            rw = Chem.RWMol(m)                  # a racemate drawn as either enantiomer is one racemate
            rw.SetStereoGroups(rel)
            Chem.CanonicalizeEnhancedStereo(rw)
            cx = Chem.MolToCXSmiles(rw)
        except Exception:
            cx = Chem.MolToCXSmiles(m)
        return "CXSMILES " + cx, None, cx
    if any(a.GetAtomicNum() == 0 for a in m.GetAtoms()):
        return "SMILES " + can, None, can
    with rdBase.BlockLogs():
        key = Chem.MolToInchiKey(m)
    if not key:
        return "SMILES " + can, None, can
    return key, key, can


def numbers_of_figure(path):
    """The compound numbers a composed figure recorded -> [entry]. `path`: its .identity.json, or the figure
    itself (the sidecar is looked for beside it). A sidecar without the record (written before v47) is
    refused: a figure that cannot be checked is not reported as consistent."""
    side = path if path.endswith(".identity.json") else os.path.splitext(path)[0] + ".identity.json"
    if not os.path.exists(side):
        sys.exit(f"ERROR: no identity file {side} to read compound numbers from")
    doc = json.load(open(side, encoding="utf-8"))
    if "compound_numbers" not in doc:
        sys.exit(f"ERROR: {side} records no compound numbers (it was composed before v47); compose that figure "
                 "again, then check the set")
    fig = doc.get("image") or os.path.basename(side)
    return [dict(e, where=f"{fig}, {e.get('where', '')}".rstrip(", ")) for e in doc["compound_numbers"]]


def number_conflicts(entries):
    """entries: [dict(number, identity, canonical_smiles, where)] -> one message per compound number that
    stands for more than one identity ([] when every number is one compound)."""
    by = {}
    for e in entries:
        by.setdefault(str(e["number"]), []).append(e)
    out = []
    for num, es in by.items():
        if len({e["identity"] for e in es}) < 2:
            continue
        seen, rows = set(), []
        for e in es:
            if (e["identity"], e["where"]) not in seen:
                seen.add((e["identity"], e["where"]))
                rows.append(f"    {e['where']}: {e['identity']}  ({e.get('canonical_smiles', '')})")
        out.append(f"  compound number {num} stands for {len({e['identity'] for e in es})} different structures:\n"
                   + "\n".join(rows))
    return out


def check_numbers(entries):
    bad = number_conflicts(entries)
    if bad:
        sys.exit("ERROR: one compound number, one compound (v47):\n" + "\n".join(bad)
                 + "\n  Correct the structure that is wrong, or give the two different numbers (11a / 11b). "
                 "If a caption only LOOKS like a compound number, say so on that cell: \"number\": false.")


def compose(rows, out_cdxml, extra_colors=(), col_gap=None, row_gap=None,
            caption_drop=None, arrow_len=None, verbose=True, matrix=False, links=None, row_gaps=None,
            label_room=None, series=True, preset=None, spacing=None, numbers_from=(),
            origin=None, boxes=None, brackets=None):
    """matrix=True: lay the cells out on a COLUMN GRID instead of packing each row
    left-to-right by its own widths.

    Why it has to be a mode and not the default: a reaction row *should* pack tight --
    the arrow follows the molecule it starts from. A matrix must not. In a "ring type x
    activation mode" figure the EMPTY cells carry the argument ("which modes never build
    this ring"), and an empty cell only reads as empty if the cells above and below it
    line up. Packing by width slides every later cell leftwards, so the columns stop
    being columns exactly where the figure needs them most.

    Cell kinds, beyond the existing molecule / `arrow`:
      {"blank": true}            -- occupies its column slot, draws nothing
      {"plus": true}             -- a "+" between two structures, centred on the row (v43)
      {"label": "text"}          -- text-only cell (row and column headers);
                                    optional "width_bl" overrides the estimated width

    **Series (v46, on by default):** a molecule cell that shares >= 60 % of its atoms with a structure
    drawn EARLIER in the same figure is laid out on that drawing, so a pathway keeps one scaffold in one
    orientation (kept only when it reads back as the SMILES and has no more measured layout defects).
    Off for the whole figure with `series=False` (spec: `"series": false`), for one cell with
    `"series": false` in the cell; never used when a hand-drawn `"template"` is given.

    A molecule cell may also carry **`"radial"`**: arrows that start ON a named atom of
    that molecule and point outwards, each with its own caption. This is what a "map"
    panel needs -- one structure, its reactive centres called out where they actually sit --
    and it is why the arrow cannot be a sibling cell: a cell arrow is positioned by the
    layout, a radial arrow by the ATOM.
      "radial": [{"from_atom": 0, "angle": -135, "length_bl": 3.0,
                  "label": "heterolytic", "sublabel": "methyltransferase"}, ...]
    `from_atom` is the **RDKit atom index of the SMILES**, mapped to a CDXML node id through
    the same `verify_node_order` that bond colouring uses (so a silent reordering is refused,
    not drawn wrong). `angle` is degrees, 0 = to the right, and **positive turns DOWNWARD**
    because CDXML y grows downwards. Optional: `gap_bl` (default 0.6) keeps the tail off the
    atom label, `color`.

    v46 -- what the lab's own pathway and table figures need that this could not draw (measured on two
    of its ChemDraw files, 2026-12-12). Nothing below changes a spec that does not use it.
      any cell   "id": "name"        names the cell for `align` and for `links`
                 "align": "name"     (packed rows) centre this cell on the named cell's centre, in any row --
                                     a structure under the one it is made from; refused when the row has
                                     already got further right than that
                 "dy_bl": 2.5        move the cell off its row's line, down (up when negative), in bond
                                     lengths -- e.g. two structures one above the other in one row
      molecule   "exact_mass": true  one more caption line, "Exact Mass: 538.1854" (see exact_mass)
                 "caption": "a\\nb"  captions on several lines
                 "atom_colors": {"5": "red"} or [{"atoms": [5, 6], "color": "magenta"}]
                                     colour the LABELS of atoms by RDKit atom index ([H] in the SMILES is an atom)
                 "bond_colors": {"0-1": "red"}   as before, now also from a JSON spec, by name or [r, g, b]
                 "abbrev": ["R"]     the label of each `*` in the SMILES, in order (default R)
                 "cut": true         a PART of a larger structure: each `*` is a cut bond, drawn wavy to a bare
                                     end (render with --no-clean; chemdraw_render skips Clean Up for wavy bonds)
      R group    {"rdef": "R =", "smiles": "*C(C)=O"}  the text, then the group with a WAVY attachment
                                     bond in place of the `*`. Not a compound: no identity is recorded for it.
                                     ChemDraw's Clean Up straightens wavy bonds -- render with --no-clean.
                 (a plain {"label": "R = COCH_{2}CH_{2}CO_{2}H"} is the text-only form)
      label      a list of lines, or "\\n" in it; "italic"/"bold": true, "color", "size"
      blank      "width_bl": room for something drawn across it (a link's arrow and its text)
      arrow      "equilibrium": true (ChemDraw's two half-headed shafts); "above"/"below" as a LIST of
                 lines -- each a string (markup) or {"text", "color", "size", "bold", "italic"}, e.g. a
                 coloured mark over an enzyme name: [{"text": "X", "color": "green", "size": 20, "bold": true},
                 "(AspC)", "**EnzB**"]. A string keeps its old meaning (above: bold).
      markup     *italic* (v46) beside **bold**, _{sub}, ^{sup}
      links      (compose(links=...), spec "links") arrows between two NAMED cells in any direction -- down
                 to the next row, a branch (one structure to two), two converging on one:
                 {"from": "a", "to": "b", "equilibrium": false, "gap_bl": 0.5,
                  "left"|"right" (a steep arrow) or "above"|"below" (a flat one): text or lines}
                 The arrow runs between the two cells' boxes (structure plus captions), `gap_bl` clear of each.
      row_gaps   {row index: gap in pt} after that row (spec "row_gaps_bl": {"3": 4.0}) -- room for a link
                 down to the next row without spreading every row
      label_room (spec "label_room": true) a structure's cell is measured with its atom labels, not its atom
                 centres, so an arrow stops col_gap short of "HO", not of the O. Off by default: on, every
                 existing scheme would lay out differently.

    v47 (adoption list of 2026-12-12). A spec that worked in v46 draws exactly what it drew, with one
    exception: a key this tool does not use is refused where it used to be skipped.
      keys       a cell, a link, a radial arrow and a text line take only the keys this tool uses (CELL_KEYS,
                 LINK_KEYS, RADIAL_KEYS, LINE_KEYS); anything else stops the figure and is listed. A key that
                 starts with "_" is a comment.
      preset     (spec "preset", --preset) the drawing preset: "acs1996" (default) | "slide" (ACS geometry, line
                 1.19 pt) | "print75" (bond 10.8 pt, 7 pt labels) -- acs1996.PRESETS. The header, every text size
                 and the bond length follow it; the page margin stays 28.8 pt. The identity file says which
                 preset the figure was made with and checked against. Render it with the SAME --preset:
                 chemdraw_render sets ChemDraw's document settings from the preset it is given.
      spacing    (spec "spacing", --spacing) "synthesis": the row spacing of a synthesis route (SPACINGS). Opt-in.
      arrow text "above" / "below" on several lines, as "a\\nb" or as a list: the block above is anchored by
                 its LAST line and grows upward, the block below by its FIRST line; the arrow is as long as
                 the longest LINE; the row makes room for the block.
      arrows     carry no line width of their own: the header's is the only one.
      "number"   a molecule cell's compound number ("number": "11"; without it a caption or name that IS a
                 number is read, see compound_number). Within the figure -- and across the figures named in
                 numbers_from (spec "numbers_from", --numbers-from: their .identity.json) -- one number is one
                 structure (InChIKey computed by RDKit); a second structure under the same number is refused.
      elements   any element (Si, B, Sn ...): through v46 only H C N O P S F Cl Br I were let through.

    v47, second batch (adoption list R10 R16 R19 R21 R22). All opt-in: a spec without these keys composes to
    the same bytes as before.
      arrow / link  "kind": "retro" | "resonance" | "dashed" | "nogo" | "hollow" | "equilibrium" | "plain" --
                 ChemDraw's own arrow objects (ARROW_KINDS). A retro arrow is 2 bond lengths long unless a
                 length is given.
      arrow      "above_smiles" / "below_smiles": a reagent STRUCTURE over / under the shaft -- a SMILES or
                 {"smiles", "number", "allow_undefined", "allow_enhanced"}. It passes the stereo gate and is
                 in the identity file like any structure; the arrow is at least as long as it is wide; text on
                 the same side stays next to the shaft, the structure outside it, its number under it.
      molecule   "abbreviate": ["OTBS", "Ph", "Ad=*C12CC3CC(CC(C3)C1)C2"]  the SMILES is the WHOLE compound;
                 every such group is drawn as its label, a ChemDraw nickname holding its atoms. The identity
                 is that of the SMILES as written, and the finished document is read back against it
                 (abbreviation_gate). Labels: mechanism_step.ABBREVIATIONS; an unknown one is refused.
                 "origin": {"red": "[OH]"} or {"blue": [0, 1, 2]}  colour atom labels AND the bonds between
                 the atoms named; "origin": false keeps the figure's origin off this cell
                 "highlight": the same values, written as a highlight beside the ink colour
                 "bond_colors": [[0, 1, "red"]]  the list form
                 "locants": {"3": "3", "7": "7'"}  position numbers by atom index: small, bold, grey, placed
                 where the atom has no bond
      figure     origin={"purple": "<building-block SMILES>"}  (spec "origin") followed into every structure by
                 maximum common substructure; where that is ambiguous the structure stays black and it is said
                 boxes=[{"cells": [ids], "pad_bl": 0.6, "round": true, "shadow": true, "color"}]  a frame
                 round the named cells (ChemDraw's rectangle; its shadow counts in the page margin)
                 brackets=[{"cells": [ids], "kind": "square" | "round" | "curly", "sub": "n", "sup": "‡"}]
                 Arrow cells may be named too (give them an "id").
    """
    check_spec(rows, links, top={k: v for k, v in (("boxes", boxes), ("brackets", brackets)) if v is not None} or None)
    if origin is not None and not (isinstance(origin, dict) and all(isinstance(v, str) for v in origin.values())):
        sys.exit("ERROR: the figure's \"origin\" is an object {colour: building-block SMILES}")
    with drawing_preset(preset) as P:
        return _compose(rows, out_cdxml, extra_colors, col_gap, row_gap, caption_drop, arrow_len, verbose,
                        matrix, links, row_gaps, label_room, series, P, spacing, numbers_from,
                        origin, boxes, brackets)


def _compose(rows, out_cdxml, extra_colors, col_gap, row_gap, caption_drop, arrow_len, verbose, matrix, links,
             row_gaps, label_room, series, P, spacing, numbers_from, origin=None, frames=None, brackets=None):
    """compose(), once the spec's keys are checked, under the drawing preset P."""
    SP = _spacing(spacing)
    label_room = SP["label_room"] if label_room is None else label_room
    arrow_len_given = arrow_len is not None
    col_gap = col_gap if col_gap is not None else BOND_PT * SP["col_gap_bl"]
    row_gap = row_gap if row_gap is not None else BOND_PT * 4.5
    caption_drop = caption_drop if caption_drop is not None else BOND_PT * 1.4
    arrow_len = arrow_len if arrow_len is not None else BOND_PT * 4.0
    numbered = []           # v47: the compound numbers of this figure, for the ledger
    for fig in (numbers_from or ()):
        numbered += numbers_of_figure(fig)
    n_other_figures = len(numbered)

    colors = list(BASE_COLORS) + [tuple(c) for c in extra_colors]
    tmp = tempfile.mkdtemp(prefix="cdxscheme_")
    identities, body, idb = [], [], 1000
    drawn = []          # v46: the CDXML of every structure built so far, for series layout
    rdefs = []
    abbr_cells, origin_rec, origin_warns, extra_pts, regions = [], [], [], [], {}     # v47, second batch

    def on_arrow(cell, side, tag, where):
        """A reagent structure over / under an arrow (R21) -> its drawing and size, gated like any structure."""
        v = cell.get(side + "_smiles")
        if v is None or v == "":
            return None
        spec = {"smiles": v} if isinstance(v, str) else v
        if not isinstance(spec, dict) or not isinstance(spec.get("smiles"), str):
            sys.exit(f"ERROR: {where}: \"{side}_smiles\" is a SMILES or {{\"smiles\": ..., \"number\": ...}}")
        sm = spec["smiles"]
        if "*" in sm:
            sys.exit(f"ERROR: {where}: \"{side}_smiles\" must be a whole compound (no `*`)")
        _n = spec.get("number")
        num = None if (_n is None or _n is False) else str(_n)
        identities.append(stereo_gate.check(sm, allow=spec.get("allow_undefined"), name=num or "",
                                            allow_enhanced=bool(spec.get("allow_enhanced"))))
        if num is not None:
            lid, lkey, lcan = ledger_identity(sm)
            numbered.append(dict(number=num, identity=lid, inchikey=lkey, canonical_smiles=lcan,
                                 where=f"{where}, {side} the arrow"))
        frag, bl = parse_fragment(mol_cdxml(sm, tmp, tag, series=None))
        nids = verify_node_order(frag, sm)
        sc = BOND_PT / bl
        ib = ink_box(frag, sc, 0.0, 0.0)
        return dict(frag=frag, scale=sc, nids=nids, ib=ib, w=ib[2] - ib[0], h=ib[3] - ib[1], number=num)

    def arrow_stack(c, side):
        """What is stacked on one side of an arrow, as distances from the shaft: the text (next to the shaft,
        where it always was), then the structure with its number under it. -> dict(reach, text, lo, num);
        `reach` is None when the row need not make room (one line of text, as before)."""
        lines, tall = c["tx"][side]
        o = c["on"][side]
        text = None
        if lines:
            if side == "above":
                text = -_block_baselines(lines, -_arrow_text_drop("above", lines, SP), ARROW_TEXT_ANCHOR["above"])[1][0]
            else:
                text = _block_baselines(lines, _arrow_text_drop("below", lines, SP), ARROW_TEXT_ANCHOR["below"])[1][1]
        if not o:
            return dict(reach=text if tall else None, text=text, lo=None, num=None)
        fs = A.FONT_SIZE_PT
        lo = (text + 0.35 * BOND_PT) if lines else 0.6 * BOND_PT
        num = None
        if side == "above":
            if o["number"]:
                num = lo + 0.25 * fs                      # the number's baseline, under the structure
                lo = num + 0.9 * fs + 0.15 * BOND_PT
            return dict(reach=lo + o["h"], text=text, lo=lo, num=num)
        hi = lo + o["h"]
        if o["number"]:
            num = hi + 0.15 * BOND_PT + 0.9 * fs
            hi = num + 0.25 * fs
        return dict(reach=hi, text=text, lo=lo, num=num)

    try:
        from rdkit import Chem
        # ---- 1. build every fragment, gated and measured
        built, seen = [], set()
        for ri, row in enumerate(rows):
            br = []
            for ci, cell in enumerate(row):
                cid = cell.get("id")
                if cid is not None:
                    if cid in seen:
                        sys.exit(f"ERROR: two cells have the id {cid!r}")
                    seen.add(cid)
                dy = float(cell.get("dy_bl", 0.0)) * BOND_PT
                if cell.get("arrow"):
                    # v43: an arrow is never shorter than the text written on it (+1 bond of air);
                    # through v42 a long reagent line ran over the structures on both sides
                    # v47: the text is taken line by line (the longest LINE counts), and how much air is
                    # the spacing's: 1 bond length in all by default, 1 each side under "synthesis", where
                    # the arrow is exactly that long unless a length was asked for
                    tx = {side: _arrow_text(cell, side, colors) for side in ("above", "below")}
                    # v47, second batch: the arrow's kind (the cell's own "kind" is kept as akind -- "kind" is
                    # this list's name for what a cell is) and a reagent structure over / under it
                    akind = arrow_kind(cell.get("kind"), bool(cell.get("equilibrium")), f"row {ri} cell {ci}")
                    on = {side: on_arrow(cell, side, f"r{ri}c{ci}{side[0]}", f"row {ri} cell {ci}")
                          for side in ("above", "below")}
                    textw = max([ln["w"] for lines, _tall in tx.values() for ln in (lines or [])]
                                + [o["w"] for o in on.values() if o] or [0.0])
                    need = textw + SP["arrow_pad_bl"] * BOND_PT
                    base_len = cell.get("length", arrow_len)
                    if cell.get("length") is None and not arrow_len_given and ARROW_KINDS.get(akind, {}).get("length_bl"):
                        base_len = ARROW_KINDS[akind]["length_bl"] * BOND_PT
                    if SP["arrow_floor"] or not textw or cell.get("length") is not None or arrow_len_given:
                        aw = max(base_len, need)
                    else:
                        aw = need
                    br.append(dict(cell, kind="arrow", akind=akind, on=on, w=aw, dy=dy, tx=tx))
                    continue
                if cell.get("plus"):
                    br.append(dict(cell, kind="label", label="+", w=A.FONT_SIZE_PT * 0.6, h=A.FONT_SIZE_PT, dy=dy))
                    continue
                if cell.get("blank"):
                    br.append(dict(cell, kind="blank", w=float(cell.get("width_bl", 0.0)) * BOND_PT, h=0.0, dy=dy))
                    continue
                if cell.get("label") is not None:
                    lab = cell["label"]
                    fancy = (isinstance(lab, list) or "\n" in str(lab) or cell.get("italic") or cell.get("bold")
                             or cell.get("size") is not None
                             or (cell.get("color") is not None and not isinstance(cell.get("color"), int)))
                    if not fancy:
                        txt = str(lab)
                        w = (float(cell["width_bl"]) * BOND_PT if cell.get("width_bl")
                             else len(txt) * A.FONT_SIZE_PT * 0.52)
                        br.append(dict(cell, kind="label", w=w, h=A.FONT_SIZE_PT * 1.3, dy=dy))
                        continue
                    lines = _lines(lab if isinstance(lab, list) else
                                   [{"text": str(lab), "italic": cell.get("italic"), "bold": cell.get("bold"),
                                     "color": cell.get("color"), "size": cell.get("size", A.FONT_SIZE_PT)}], 0, colors)
                    _, (t0, t1) = _block_baselines(lines, 0.0, "middle")
                    w = float(cell["width_bl"]) * BOND_PT if cell.get("width_bl") else max(ln["w"] for ln in lines)
                    br.append(dict(cell, kind="label", lines=lines, w=w, h=t1 - t0, dy=dy))
                    continue
                smiles = cell["smiles"]
                is_rdef = cell.get("rdef") is not None
                ps = Chem.SmilesParserParams()
                ps.removeHs = False
                pm = Chem.MolFromSmiles(smiles, ps)
                if pm is None:
                    sys.exit(f"ERROR: RDKit cannot read {smiles!r}")
                dummies = [a.GetIdx() for a in pm.GetAtoms() if a.GetAtomicNum() == 0]
                cond = None
                if cell.get("abbreviate") is not None:
                    if is_rdef or cell.get("cut") or cell.get("abbrev"):
                        sys.exit(f"ERROR: row {ri} cell {ci}: \"abbreviate\" condenses groups of a whole compound; it "
                                 "does not go with \"rdef\", \"cut\" or \"abbrev\"")
                    cond = condense(smiles, cell["abbreviate"])
                draw_smiles = cond["smiles"] if cond else smiles
                if is_rdef:
                    if len(dummies) != 1 or pm.GetAtomWithIdx(dummies[0]).GetDegree() != 1:
                        sys.exit(f"ERROR: an R-group definition needs exactly one `*`, bonded to one atom: {smiles!r}")
                    if cell.get("exact_mass"):
                        sys.exit("ERROR: an R-group definition has no exact mass")
                    rdefs.append({"text": str(cell["rdef"]), "smiles": smiles})
                else:
                    ident = stereo_gate.check(smiles, allow=cell.get("allow_undefined"),
                                              name=cell.get("name") or cell.get("caption") or "",
                                              allow_enhanced=bool(cell.get("allow_enhanced")))
                    identities.append(ident)
                    num = compound_number(cell)
                    if num is not None:
                        lid, lkey, lcan = ledger_identity(smiles)
                        numbered.append(dict(number=num, identity=lid, inchikey=lkey, canonical_smiles=lcan,
                                             where=f"row {ri} cell {ci}"))
                # v46: an R-group definition is a fragment, not a member of the series: it is neither laid
                # out on an earlier structure nor offered as a drawing to lay later ones on
                use_series = series and cell.get("series", True) and not is_rdef
                p = mol_cdxml(draw_smiles, tmp, f"r{ri}c{ci}", template=cell.get("template"),
                              series=list(drawn) if use_series else None)
                if not is_rdef:
                    drawn.append(p)
                frag, bl = parse_fragment(p)
                vinfo = {}
                nids = verify_node_order(frag, draw_smiles, vinfo)
                abbr = None
                if cond:
                    # v47 (R16): the drawing is the condensed one; indices stay those of the SMILES as written
                    if vinfo["dropped_h"]:
                        sys.exit(f"ERROR: row {ri} cell {ci}: write the SMILES without explicit [H] when it has \"abbreviate\"")
                    _refuse_abbreviated_indices(cell, cond, f"row {ri} cell {ci}")
                    nids_c = nids
                    nids = [nids_c[cond["index"][i]] if i in cond["index"] else None for i in range(pm.GetNumAtoms())]
                    frag = label_dummies(frag, [nids_c[g["dummy"]] for g in cond["groups"]],
                                         [g["text"] for g in cond["groups"]])
                    abbr = [(nids_c[g["dummy"]], nids[g["attach"]], g) for g in cond["groups"]]
                    abbr_cells.append(dict(where=f"row {ri} cell {ci}", inchikey=ident["inchikey"],
                                           loose=bool(cell.get("allow_undefined") or cell.get("allow_enhanced")),
                                           labels=[g["text"] for g in cond["groups"]],
                                           groups=sorted({(g["text"], g["group"]) for g in cond["groups"]}),
                                           drawn_as=cond["smiles"]))
                else:
                    _refuse_dropped_h_indices(cell, vinfo["dropped_h"], f"row {ri} cell {ci}")
                rdef_end = None
                if is_rdef:
                    d0 = dummies[0]
                    nb = pm.GetAtomWithIdx(d0).GetNeighbors()[0].GetIdx()
                    frag = wavy_bonds(bare_end(frag, nids[d0]), [(d0, nb)], nids)
                    rdef_end = node_point(frag, nids[d0])
                elif dummies and cell.get("cut"):
                    # v46: a PART of a larger structure (a lab pathway's partial drawing of one pyrrole of a
                    # macrocycle): every `*` is where it is cut off -- the bond to it drawn wavy, its far end bare,
                    # as in an R-group definition. No identity can be pinned for a part (like any `*`).
                    if cell.get("abbrev"):
                        sys.exit("ERROR: a cell is either \"cut\" (its `*` are cut bonds) or has \"abbrev\" labels, not both")
                    for d0 in dummies:
                        if pm.GetAtomWithIdx(d0).GetDegree() != 1:
                            sys.exit(f"ERROR: \"cut\": the `*` at index {d0} must be bonded to exactly one atom: {smiles!r}")
                        nb = pm.GetAtomWithIdx(d0).GetNeighbors()[0].GetIdx()
                        frag = wavy_bonds(bare_end(frag, nids[d0]), [(d0, nb)], nids)
                elif dummies:
                    _ab_labels = list(cell.get("abbrev") or [])
                    frag = label_dummies(frag, [nids[i] for i in dummies], _ab_labels)
                    _non_chem = {
                        "RNA", "DNA", "tRNA", "mRNA", "rRNA", "siRNA", "dsRNA", "ssRNA", "cDNA",
                        "ACP", "PCP", "MCP", "CytC2", "BarA", "KtzC", "EF2", "TDP", "BPS",
                    }
                    for _k, _d0 in enumerate(dummies):
                        _lbl = str(_ab_labels[_k]) if _k < len(_ab_labels) else "R"
                        if _lbl in _non_chem and pm.GetAtomWithIdx(_d0).GetDegree() == 1:
                            _nb0 = pm.GetAtomWithIdx(_d0).GetNeighbors()[0].GetIdx()
                            abbr = abbr or []
                            abbr.append((nids[_d0], nids[_nb0], {"text": _lbl, "group": "*[*]", "atoms": [_d0], "attach": _nb0}))
                # v47 (R19, R22): colour by origin / highlight, and position numbers
                if not is_rdef and (cell.get("origin") or cell.get("highlight") or (origin and cell.get("origin") is None)):
                    frag, rec_ = apply_origin(frag, pm, nids, cell, origin, colors, abbr, f"row {ri} cell {ci}", origin_warns)
                    origin_rec += rec_
                loc = []
                if cell.get("locants"):
                    if not isinstance(cell["locants"], dict):
                        sys.exit(f"ERROR: row {ri} cell {ci}: \"locants\" is an object {{atom index: text}}")
                    lab_of = {i: lab for lab, _nb, g in (abbr or []) for i in g["atoms"]}
                    for k_, text_ in cell["locants"].items():
                        i_ = int(k_)
                        if not (0 <= i_ < pm.GetNumAtoms()) or nids[i_] is None:
                            sys.exit(f"ERROR: row {ri} cell {ci}: locant atom {i_} is not an atom of the drawing")
                        nb_ = [nids[a.GetIdx()] if nids[a.GetIdx()] is not None else lab_of.get(a.GetIdx())
                               for a in pm.GetAtomWithIdx(i_).GetNeighbors()]
                        loc.append((nids[i_], [q for q in nb_ if q is not None], str(text_)))
                sc = BOND_PT / bl
                x0, y0, x1, y1 = frag_bbox(frag)
                ox_, oy_, hh_ = x0 * sc, y0 * sc, (y1 - y0) * sc
                # v43: the cell is as wide as its caption when the caption is the wider of the two
                # (`pad` centres the structure in it); through v42 two long captions ran into each other
                mw = (x1 - x0) * sc
                if label_room:
                    # v46 (opt-in): the cell is measured with its atom LABELS, not its atom centres
                    ib = ink_box(frag, sc, 0.0, 0.0)
                    if ib:
                        ox_, oy_, mw, hh_ = ib[0], ib[1], ib[2] - ib[0], ib[3] - ib[1]
                cap = cell.get("caption")
                cap_lines = None
                if cell.get("exact_mass") or (cap and "\n" in str(cap)):
                    cap_lines = (_lines(cap, 0, colors) if cap else []) + (
                        [_line(exact_mass_caption(smiles, cell.get("exact_mass_label")), 0, colors)]
                        if cell.get("exact_mass") else [])
                    if cell.get("color") is not None:
                        ci_ = color_index(cell["color"], colors)
                        for ln in cap_lines:
                            ln["runs"] = [(t, f, ci_, s) for t, f, _c, s in ln["runs"]]
                    capw = max(ln["w"] for ln in cap_lines)
                else:
                    capw = _text_w(cap or "")
                lead = 0.0
                if is_rdef:
                    # the text ends 0.35 bond lengths left of the open end of the wavy bond
                    tw = _text_w(cell["rdef"])
                    lead = max(0.0, tw + 0.35 * BOND_PT - (rdef_end[0] * sc - ox_))
                    if rdef_end[0] * sc - x0 * sc > 0.5 * BOND_PT:
                        LAYOUT_NOTES.append(f"R definition {smiles!r}: the open end of its wavy bond is not at the "
                                            "left of the drawing, so its text may sit over the group; look at it")
                cw = max(mw + lead, capw)
                br.append(dict(cell, kind="mol", frag=frag, scale=sc, nids=nids,
                               w=cw, pad=(cw - mw - lead) / 2.0 + lead, mw=mw, h=hh_,
                               lone=(y1 - y0) * sc < 1.0 and (x1 - x0) * sc < 1.0,     # one atom: a label, no bonds
                               ox=ox_, oy=oy_, dy=dy, cap_lines=cap_lines, rdef_end=rdef_end, abbr=abbr, loc=loc,
                               bcol=_color_map(cell.get("bond_colors"), colors, "bonds"),
                               acol=_color_map(cell.get("atom_colors"), colors, "atoms")))
            built.append(br)
        # v47: one compound number, one compound -- in this figure and in those named in numbers_from
        check_numbers(numbered)

        # ---- 2. lay out
        # rows: a vertical extent above / below each row's line (v46; with nothing new in a row, it is
        # half the tallest structure each way, exactly the old row height)
        ext = []
        for r in built:
            base_half = max([c["h"] for c in r if c["kind"] in ("mol", "label") and not c["dy"]] or [BOND_PT]) / 2
            up, down = [base_half], [base_half]
            for c in r:
                extra = (len(c["cap_lines"]) - 1) * LINE_PITCH if c.get("cap_lines") else 0.0
                if c["kind"] in ("mol", "label") and c["dy"]:
                    up.append(c["h"] / 2 - c["dy"])
                    down.append(c["h"] / 2 + c["dy"] + extra)
                elif c["kind"] == "mol" and extra:
                    down.append(base_half + extra)
                elif c["kind"] == "arrow":
                    # v47: a string on several lines makes room in the row like a list does (v46: lists only)
                    # second batch: a structure over / under the arrow makes room the same way (arrow_stack)
                    st_a, st_b = arrow_stack(c, "above"), arrow_stack(c, "below")
                    if st_a["reach"] is not None:
                        up.append(st_a["reach"] - c["dy"])
                    if st_b["reach"] is not None:
                        down.append(st_b["reach"] + c["dy"])
            ext.append((base_half, max(up), max(down)))

        col_x = col_w = None
        if matrix:
            ncol = max((len(r) for r in built), default=0)
            col_w = [0.0] * ncol
            for r in built:
                for ci, c in enumerate(r):
                    col_w[ci] = max(col_w[ci], c["w"])
            col_x, acc = [], 0.0
            for ci in range(ncol):
                col_x.append(acc)
                acc += col_w[ci] + col_gap

        def vspan(c):
            """A cell's vertical extent about its row's line (structure or text, and a caption under it)."""
            if c["kind"] == "blank":
                return None
            if c["kind"] == "arrow":
                return (c["dy"] - BOND_PT, c["dy"] + BOND_PT)
            bottom = c["dy"] + c["h"] / 2
            if c.get("caption") or c.get("cap_lines"):
                bottom += caption_drop + LINE_PITCH * max(0, len(c.get("cap_lines") or [0]) - 1) + 0.25 * A.FONT_SIZE_PT
            return (c["dy"] - c["h"] / 2, bottom)

        def x_layout(prev):
            xs, missing = {}, []
            for ri, r in enumerate(built):
                x, taken = 0.0, []
                for ci, c in enumerate(r):
                    if matrix:
                        if c.get("align") is not None:
                            sys.exit("ERROR: \"align\" is for packed rows; in a matrix the columns already line up")
                        xs[(ri, ci)] = col_x[ci] + (col_w[ci] - c["w"]) / 2.0
                        continue
                    if c.get("align") is not None:
                        if c["align"] in prev:
                            tx = prev[c["align"]] - c["w"] / 2.0
                            if tx < x - 0.01:
                                # left of where the row has got: allowed only clear of everything above or below
                                # it in this row (a structure under another one, dy_bl apart)
                                me = vspan(c)
                                for (a0, a1, s0, s1) in taken:
                                    if min(a1, tx + c["w"]) - max(a0, tx) > 0 and me and min(s1, me[1]) - max(s0, me[0]) > 0:
                                        sys.exit(f"ERROR: cannot centre cell {ri},{ci} on {c['align']!r}: it would lie on "
                                                 "a cell of its own row. Move it to a later position in the row, or move "
                                                 "it off the row's line (dy_bl) far enough to clear what is there.")
                                xs[(ri, ci)] = tx
                                if me:
                                    taken.append((tx, tx + c["w"], me[0], me[1]))
                                x = max(x, tx + c["w"] + col_gap)
                                continue
                            x = tx
                        else:
                            missing.append(c["align"])
                    xs[(ri, ci)] = x
                    sp = vspan(c)
                    if sp:
                        taken.append((x, x + c["w"], sp[0], sp[1]))
                    x += c["w"] + col_gap
            cen = {c["id"]: xs[(ri, ci)] + c["w"] / 2.0
                   for ri, r in enumerate(built) for ci, c in enumerate(r) if c.get("id") is not None}
            return xs, cen, missing

        prev = {}
        for _ in range(8):
            xs, cen, missing = x_layout(prev)
            stable = not missing and all(abs(cen[k] - prev.get(k, 1e9)) < 0.01 for k in cen)
            prev = cen
            if stable:
                break
        else:
            sys.exit(f"ERROR: \"align\" does not settle (unknown or circular references: {sorted(set(missing))})")
        unknown = sorted({c["align"] for r in built for c in r if c.get("align") is not None} - set(cen))
        if unknown:
            sys.exit(f"ERROR: \"align\" names cell(s) no cell has as its id: {unknown}")

        boxes = {}
        y_cursor = 0.0
        for ri, r in enumerate(built):
            base_half, up_row, down_row = ext[ri]
            yc = y_cursor + up_row
            for ci, c in enumerate(r):
                x = xs[(ri, ci)]
                if c["kind"] == "blank":
                    continue
                if c["kind"] == "label":
                    if c.get("lines"):
                        objs, bb = _block(x + c["w"] / 2, yc + c["dy"], c["lines"], "middle")
                        body.extend(objs)
                    else:
                        body.append(text_obj(x + c["w"] / 2, yc + c["dy"] + BASELINE_DROP,
                                             runs_from_markup(str(c["label"])),
                                             FONT_ID, color=color_index(c.get("color"), colors)))
                        bb = (x, yc + c["dy"] - c["h"] / 2, x + c["w"], yc + c["dy"] + c["h"] / 2)
                    if c.get("id") is not None:
                        boxes[c["id"]] = dict(core=bb, full=bb, line=(x + c["w"] / 2, yc + c["dy"]))
                        regions[c["id"]] = bb
                    continue
                if c["kind"] == "mol":
                    h = c["h"]
                    dx, dy = x + c.get("pad", 0.0) - c["ox"], yc + c["dy"] - c["oy"] - h / 2
                    placed_ = transform(c["frag"], c["scale"], dx, dy, idb,
                                        c.get("bcol") or c.get("bond_colors"), c["nids"], c.get("acol"))
                    if c.get("abbr"):
                        placed_ = attach_expansions(placed_, c["abbr"], idb, tmp)
                    body.append(placed_)
                    idb += 2000
                    core = (ink_box(c["frag"], c["scale"], dx, dy)
                            or (x + c["pad"], yc + c["dy"] - h / 2, x + c["pad"] + c["mw"], yc + c["dy"] + h / 2))
                    full = core
                    # v43: ONE caption line per row, under the tallest structure of the row -- captions at five
                    # heights read as five rows. v46: a cell moved off the line (dy_bl) has its caption under itself.
                    cap_y = (yc + base_half + caption_drop) if not c["dy"] else (yc + c["dy"] + h / 2 + caption_drop)
                    if c.get("cap_lines"):
                        objs, cb = _block(x + c["w"] / 2, cap_y, c["cap_lines"], "top")
                        body.extend(objs)
                        full = (min(core[0], cb[0]), core[1], max(core[2], cb[2]), max(core[3], cb[3]))
                    elif c.get("caption"):
                        body.append(text_obj(x + c["w"] / 2, cap_y,
                                             runs_from_markup(c["caption"]), FONT_ID,
                                             color=color_index(c.get("color"), colors)))
                        cw_ = _text_w(c["caption"])
                        full = (min(core[0], x + c["w"] / 2 - cw_ / 2), core[1],
                                max(core[2], x + c["w"] / 2 + cw_ / 2), cap_y + 0.25 * A.FONT_SIZE_PT)
                    if c.get("rdef_end") is not None:
                        ex, ey = c["rdef_end"]
                        body.append(text_obj(ex * c["scale"] + dx - 0.35 * BOND_PT, ey * c["scale"] + dy + BASELINE_DROP,
                                             runs_from_markup(str(c["rdef"])), FONT_ID, justify="Right"))
                        full = (x, full[1], full[2], full[3])
                    for nid_, nbs_, text_ in (c.get("loc") or ()):
                        at_ = lambda q: (node_point(c["frag"], q)[0] * c["scale"] + dx,
                                         node_point(c["frag"], q)[1] * c["scale"] + dy)
                        lsz = A.FONT_SIZE_PT * LOCANT_SIZE_FRAC
                        lx, ly = locant_point(at_(nid_), [at_(q) for q in nbs_], _labelled(c["frag"], nid_))
                        body.append(text_obj(lx, ly + 0.36 * lsz, [(text_, 1)], FONT_ID, size=lsz,
                                             color=color_index(list(LOCANT_GREY), colors)))
                        full = (min(full[0], lx - lsz), min(full[1], ly - lsz), max(full[2], lx + lsz), max(full[3], ly + lsz))
                    if c.get("id") is not None:
                        boxes[c["id"]] = dict(core=core, full=full, line=(x + c["w"] / 2, yc + c["dy"]))
                        regions[c["id"]] = full
                    for spoke in (c.get("radial") or ()):
                        ai = int(spoke["from_atom"])
                        if not (0 <= ai < len(c["nids"])):
                            sys.exit(f"ERROR: radial from_atom {ai} is out of range for a "
                                     f"{len(c['nids'])}-atom molecule")
                        px, py = node_point(c["frag"], c["nids"][ai])
                        ax, ay = px * c["scale"] + dx, py * c["scale"] + dy
                        th = math.radians(float(spoke.get("angle", 0.0)))
                        gap = float(spoke.get("gap_bl", 0.6)) * BOND_PT
                        ln = float(spoke.get("length_bl", 3.0)) * BOND_PT
                        x0, y0 = ax + gap * math.cos(th), ay + gap * math.sin(th)
                        x1_, y1_ = ax + (gap + ln) * math.cos(th), ay + (gap + ln) * math.sin(th)
                        body.append(arrow_xy(x0, y0, x1_, y1_, idb)); idb += 1
                        rlines = []
                        for key, base_face in (("label", 1), ("sublabel", 0)):
                            val = spoke.get(key)
                            if not val:
                                continue
                            spec_val = ({"text": val, "color": spoke.get("color")}
                                        if not isinstance(val, (dict, list)) and spoke.get("color") is not None
                                        else val)
                            rlines += _lines(spec_val, base_face, colors)
                        if rlines:
                            cth, sth = math.cos(th), math.sin(th)
                            bls0, _ = _block_baselines(rlines, 0.0, "middle")
                            hw = max(max(ln["w"] for ln in rlines) + 4.0, 12.0) / 2.0
                            hh = max(-(bls0[0] - rlines[0]["size"]),
                                     bls0[-1] + 0.4 * rlines[-1]["size"])
                            t_out = min(hw / max(abs(cth), 1e-6), hh / max(abs(sth), 1e-6)) + BOND_PT * 0.35
                            objs, _ = _block(x1_ + t_out * cth, y1_ + t_out * sth, rlines, "middle")
                            body.extend(objs)
                    continue
                ay = yc + c["dy"]
                body.append(arrow_obj(x, ay, x + c["w"], idb, equilibrium=bool(c.get("equilibrium")),
                                      kind=c.get("akind"))); idb += 1
                # v47: one path for a list, a string and a string on several lines. The block above hangs
                # from its LAST line, the block below from its FIRST (ARROW_TEXT_ANCHOR); one line of a
                # string lands where v46 put it, to the hundredth of a point.
                la, lb = c["tx"]["above"][0], c["tx"]["below"][0]
                if la:
                    if isinstance(c.get("above"), str) and c.get("color") is not None:
                        ci_ = color_index(c["color"], colors)       # a string above takes the cell's colour
                        for ln in la:
                            ln["runs"] = [(t, f, ci_, sz) for t, f, _c, sz in ln["runs"]]
                    body.extend(_block(x + c["w"] / 2, ay - _arrow_text_drop("above", la, SP), la,
                                       ARROW_TEXT_ANCHOR["above"])[0])
                if lb:
                    body.extend(_block(x + c["w"] / 2, ay + _arrow_text_drop("below", lb, SP), lb,
                                       ARROW_TEXT_ANCHOR["below"])[0])
                # second batch: a reagent structure over / under the shaft, and the arrow's region for frames
                areg = [x, ay - 6.0, x + c["w"], ay + 6.0]
                for side, sgn in (("above", -1.0), ("below", 1.0)):
                    st = arrow_stack(c, side)
                    o = c["on"][side]
                    xc_ = x + c["w"] / 2
                    if st["text"] is not None:
                        tw_ = max(ln["w"] for ln in c["tx"][side][0])
                        areg = [min(areg[0], xc_ - tw_ / 2), min(areg[1], ay + sgn * st["text"]),
                                max(areg[2], xc_ + tw_ / 2), max(areg[3], ay + sgn * st["text"])]
                    if not o:
                        continue
                    ib = o["ib"]
                    ddx = xc_ - (ib[0] + ib[2]) / 2
                    ddy = (ay - st["lo"] - ib[3]) if side == "above" else (ay + st["lo"] - ib[1])
                    body.append(transform(o["frag"], o["scale"], ddx, ddy, idb, None, o["nids"], None))
                    idb += 2000
                    if o["number"]:
                        body.append(text_obj(xc_, ay + sgn * st["num"], [(o["number"], 1)], FONT_ID))
                    areg = [min(areg[0], ib[0] + ddx), min(areg[1], ay + sgn * st["reach"]),
                            max(areg[2], ib[2] + ddx), max(areg[3], ay + sgn * st["reach"])]
                if c.get("id") is not None:
                    regions[c["id"]] = tuple(areg)
            y_cursor = yc + down_row + (row_gaps or {}).get(ri, row_gap)

        # ---- 3. v46: arrows between named cells (down to another row, branches, two converging on one)
        for lk in (links or ()):
            for end in ("from", "to"):
                if lk.get(end) not in boxes:
                    sys.exit(f"ERROR: link {end} {lk.get(end)!r}: no structure or label has that id")
            A_, B_ = boxes[lk["from"]]["full"], boxes[lk["to"]]["full"]
            gap = float(lk.get("gap_bl", 0.5)) * BOND_PT
            # the cells' own centre line and centre column, not their boxes' middles: two cells of one row
            # are then joined by a level arrow, two centred on each other (align) by a plumb one
            ca, cb = boxes[lk["from"]]["line"], boxes[lk["to"]]["line"]
            # Ports, the way a scheme draws them: a target wholly to the right (left) is reached from the
            # source's right (left) side to the target's left (right) side, each end moved at most a quarter
            # of its box's height towards the other -- two arrows converging on one structure then end at
            # two points, not on top of each other; one wholly below (above) is reached bottom to top,
            # straight down when the two are centred on each other (align). Seen 2026-12-12: aimed centre
            # to centre, two converging arrows left their sources at the bottom corner and crossed the text
            # written between them.
            def clamp(v, lim):
                return max(-lim, min(lim, v))
            if B_[0] - A_[2] > 0 or A_[0] - B_[2] > 0:
                right = B_[0] - A_[2] > 0
                sx = A_[2] + gap if right else A_[0] - gap
                ex = B_[0] - gap if right else B_[2] + gap
                sy = ca[1] + clamp(cb[1] - ca[1], (A_[3] - A_[1]) / 4)
                ey = cb[1] + clamp(ca[1] - cb[1], (B_[3] - B_[1]) / 4)
            elif B_[1] - A_[3] > 0 or A_[1] - B_[3] > 0:
                down = B_[1] - A_[3] > 0
                sy = A_[3] + gap if down else A_[1] - gap
                ey = B_[1] - gap if down else B_[3] + gap
                sx = ca[0] + clamp(cb[0] - ca[0], (A_[2] - A_[0]) / 4)
                ex = cb[0] + clamp(ca[0] - cb[0], (B_[2] - B_[0]) / 4)
            else:
                sys.exit(f"ERROR: link {lk['from']} -> {lk['to']}: the two cells overlap; there is no room for an arrow")
            L = math.dist((sx, sy), (ex, ey))
            if L < BOND_PT:
                sys.exit(f"ERROR: link {lk['from']} -> {lk['to']}: only {L:.1f} pt between the two "
                         f"cells for the arrow (at least {BOND_PT} pt); give them more room (row_gap_bl, dy_bl, a blank)")
            ux, uy = (ex - sx) / L, (ey - sy) / L
            body.append(arrow_xy(sx, sy, ex, ey, idb, equilibrium=bool(lk.get("equilibrium")),
                                 kind=arrow_kind(lk.get("kind"), bool(lk.get("equilibrium")),
                                                 f"link {lk['from']} -> {lk['to']}"))); idb += 1
            mx, my = (sx + ex) / 2, (sy + ey) / 2
            for side in ("left", "right", "above", "below"):
                if lk.get(side) is None:
                    continue
                lines = _lines(lk[side], 0, colors)
                _, (t0, t1) = _block_baselines(lines, 0.0, "middle")
                bw, bh = max(ln["w"] for ln in lines), t1 - t0
                if side in ("left", "right"):
                    if abs(uy) < 0.3:
                        sys.exit(f"ERROR: link {lk['from']} -> {lk['to']} is nearly flat: write its text above/below")
                    shift = bh / 2 * abs(ux / uy)
                    if side == "left":
                        objs, _ = _block(mx - 0.5 * BOND_PT - shift, my, lines, "middle", "Right")
                    else:
                        objs, _ = _block(mx + 0.5 * BOND_PT + shift, my, lines, "middle", "Left")
                else:
                    if abs(ux) < 0.3:
                        sys.exit(f"ERROR: link {lk['from']} -> {lk['to']} is nearly vertical: write its text left/right")
                    shift = bw / 2 * abs(uy / ux)
                    if side == "above":
                        objs, _ = _block(mx, my - _arrow_text_drop("above", lines, SP) - shift, lines, "bottom")
                    else:
                        objs, _ = _block(mx, my + _arrow_text_drop("below", lines, SP) + shift, lines, "top")
                body.extend(objs)

        # ---- 4. v47 (R22): frames and brackets round named cells
        def region_of(entry, what, k):
            ids = entry.get("cells")
            if not isinstance(ids, (list, tuple)) or not ids:
                sys.exit(f"ERROR: {what} {k}: \"cells\" is the list of cell ids it goes round")
            miss = [i for i in ids if i not in regions]
            if miss:
                sys.exit(f"ERROR: {what} {k}: no structure, label or arrow has the id {miss}")
            pad = float(entry.get("pad_bl", FRAME_PAD_BL)) * BOND_PT
            rs = [regions[i] for i in ids]
            return (min(r[0] for r in rs) - pad, min(r[1] for r in rs) - pad,
                    max(r[2] for r in rs) + pad, max(r[3] for r in rs) + pad)
        frames_rec = []
        for k, bx in enumerate(frames or ()):
            fx0, fy0, fx1, fy1 = region_of(bx, "box", k)
            xml, pts = frame_obj(fx0, fy0, fx1, fy1, idb, rounded=bool(bx.get("round", True)),
                                 shadow=bool(bx.get("shadow", True)),
                                 color=color_index(bx["color"], colors) if bx.get("color") is not None else None)
            idb += 1
            body.append(xml)
            extra_pts += pts
            frames_rec.append(dict(kind="box", cells=list(bx["cells"])))
        for k, bk in enumerate(brackets or ()):
            fx0, fy0, fx1, fy1 = region_of(bk, "bracket", k)
            bcol_ = color_index(bk["color"], colors) if bk.get("color") is not None else None
            body.append(bracket_obj(fx0, fy0, fx1, fy1, idb, kind=str(bk.get("kind", "square")), color=bcol_))
            idb += 1
            ssz = A.FONT_SIZE_PT
            for key_, yb_ in (("sub", fy1 + 0.3 * ssz), ("sup", fy0 + 0.4 * ssz)):
                if bk.get(key_) not in (None, ""):
                    body.append(text_obj(fx1 + 2.5, yb_, runs_from_markup(str(bk[key_])), FONT_ID, size=ssz,
                                         color=BLACK if bcol_ is None else bcol_, justify="Left"))
            frames_rec.append(dict(kind="bracket " + str(bk.get("kind", "square")), cells=list(bk["cells"]),
                                   **{k_: str(bk[k_]) for k_ in ("sub", "sup") if bk.get(k_) not in (None, "")}))

        # v26: put the drawing ON the page first (see place_on_page).
        body, placed = place_on_page(body, extra=extra_pts) if extra_pts else place_on_page(body)
        extra_pts = [(q[0] + placed["dx"], q[1] + placed["dy"]) for q in extra_pts]
        if verbose:
            for w in placed["warnings"]:
                print(f"WARNING: {w}")
            for w in origin_warns:        # a block that is simply not in a structure is a note; an ambiguous one a warning
                print(("  note: " if "atoms are found" in w else "WARNING: ") + w)
            if rdefs:
                print(f"NOTE: {len(rdefs)} R-group definition(s) with a WAVY attachment bond. ChemDraw's Clean Up "
                      "Structure turns a wavy bond into a plain one (measured 2026-12-12, 4 of 4 variants): render "
                      "this CDXML with --no-clean.")
            while LAYOUT_NOTES:
                print(("WARNING: " if "limit of" in LAYOUT_NOTES[0] or "NO engine" in LAYOUT_NOTES[0] else "  ")
                      + LAYOUT_NOTES.pop(0))
        doc = wrap_document(body, colors, extra=extra_pts) if extra_pts else wrap_document(body, colors)
        open(out_cdxml, "w", encoding="utf-8").write(doc)
        # v47 (R16): a figure with condensed labels is read back before anything else is said about it
        if abbr_cells:
            abbreviation_gate(out_cdxml, abbr_cells)
        # 🔴 Until v18 the docstring above PROMISED an `.identity.json` sidecar and nothing wrote one
        # (found 2026-10-15: `grep identity` hit only the docstring; Figures 2 and 4 had sidecars
        # because someone called `stereo_gate.sidecar` by hand afterwards). A promised artefact that
        # does not exist is worse than no promise: downstream believes it has a structure-code record
        # for the figure. The CDXML and any render made from it share a stem, so ONE sidecar serves both.
        # v47: the finished document is MEASURED against the preset it was made with (every fragment's
        # drawn bond length; the header's line, bold, label and hash by that preset's own ratios), and the
        # identity file records which preset that was and what the check found.
        chk = nbl.gate_preset(out_cdxml, P.NAME)
        chk_ok = not chk["bad"] and chk["style_ok"]
        style_name = "ACS Document 1996" if P.NAME == acs1996.DEFAULT_PRESET else f"preset {P.NAME} -- {P.TITLE}"
        own = numbered[n_other_figures:]
        sid = stereo_gate.sidecar(out_cdxml, identities, {
            "composed_by": "cdxml_scheme.compose",
            "style": (f"{style_name} (acs1996.py): BondLength {A.FIXED_LENGTH_PT} pt for every "
                      f"fragment on the page; line/bond "
                      f"{A.LINE_WIDTH_PT / A.FIXED_LENGTH_PT:.4f}"),
            "preset": P.NAME,
            "preset_check": {"ok": chk_ok, "bond_length_pt": P.FIXED_LENGTH_PT, "fragments_measured": len(chk["rows"]),
                             "fragments_off": len(chk["bad"]), "style": chk["style"]},
            "spacing": SP["name"],
            "compound_numbers": [{k: e[k] for k in ("number", "identity", "inchikey", "canonical_smiles", "where")}
                                 for e in own],
            "compound_numbers_checked_with": [os.path.basename(f) for f in (numbers_from or ())],
            "note": "serves the CDXML and any render sharing its stem (.png/.pdf/.emf)",
            **({"r_group_definitions": rdefs,
                "r_group_note": "drawn as definitions, not compounds: no identity is pinned for them"} if rdefs else {}),
            **({"abbreviations": [dict(where=c["where"], inchikey=c["inchikey"], labels=c["labels"],
                                       groups=[{"label": t, "group": g} for t, g in c["groups"]],
                                       drawn_as=c["drawn_as"], read_back=c["read_back"]) for c in abbr_cells],
                "abbreviation_note": "the identity is that of the SMILES as written (expanded); each label is a "
                                     "ChemDraw nickname holding its atoms; the document was read back by RDKit "
                                     "and gave that InChIKey"} if abbr_cells else {}),
            **({"origin_colours": origin_rec} if origin_rec else {}),
            **({"origin_not_coloured": origin_warns} if origin_warns else {}),
            **({"frames": frames_rec} if frames_rec else {}),
        })
        if verbose:
            if not chk_ok:
                print(f"WARNING: the composed document does NOT conform to preset {P.NAME}: "
                      f"{len(chk['bad'])} of {len(chk['rows'])} fragment(s) off {P.FIXED_LENGTH_PT} pt; "
                      + "; ".join(m for m in chk["style"] if "OUT OF SPEC" in m))
            print(f"wrote {out_cdxml}  ({len(identities)} structures, "
                  f"BondLength {A.FIXED_LENGTH_PT} pt for all of them)")
            if abbr_cells:
                print(f"  abbreviations: {sum(len(c['labels']) for c in abbr_cells)} label(s) in {len(abbr_cells)} "
                      "structure(s), each holding its atoms; read back by RDKit: every one gives the InChIKey of "
                      "its SMILES as written")
            print(f"  checked against preset {P.NAME} ({P.TITLE}): {len(chk['rows'])} fragment(s) measured, "
                  f"{len(chk['bad'])} off {P.FIXED_LENGTH_PT} pt; line/bond {A.LINE_WIDTH_PT / A.FIXED_LENGTH_PT:.4f}"
                  + ("" if chk_ok else " -- NOT CONFORMING")
                  + (f"; spacing {SP['name']}" if SP["name"] != "default" else "")
                  + (f"; {len(own)} compound number(s), each one structure"
                     + (f" (also against {n_other_figures} from {len(numbers_from)} other figure(s))" if numbers_from else "")
                     if own or numbers_from else ""))
            if P.NAME != acs1996.DEFAULT_PRESET:
                print(f"  render it with the same preset: chemdraw_render.py --cdxml-in {out_cdxml} --preset {P.NAME} ...")
            print(f"wrote {sid}")
        return identities
    finally:
        import shutil; shutil.rmtree(tmp, ignore_errors=True)


FONT_ID = 2



def _reexec_with_rdkit():
    """Re-run this script under an interpreter that has RDKit, if the current one lacks it.

    A committed script's `--selftest` has to actually RUN, whichever python the
    caller or a guard used. Skipping with exit 0 would satisfy the guard while
    testing nothing -- silence is not success. So find a real interpreter instead.
    """
    try:
        import rdkit  # noqa: F401
        return
    except ImportError:
        pass
    import subprocess
    here = os.path.dirname(os.path.abspath(__file__))
    cands = [os.environ.get("CHEM_PY"), sys.executable]
    for c in cands:
        if not c or not os.path.exists(c):
            continue
        probe = subprocess.run([c, "-c", "import rdkit"], capture_output=True)
        if probe.returncode == 0:
            sys.stderr.write(f"[selftest] this interpreter has no RDKit; re-running under {c}\n")
            r = subprocess.run([c, os.path.abspath(__file__)] + sys.argv[1:])
            sys.exit(r.returncode)
    sys.exit("ERROR: no interpreter with RDKit found (set $CHEM_PY or install rdkit in the active env). "
             "The selftest cannot run, and reporting OK without running it would be a lie.")

def _frag_x_centres(cdxml_path):
    """Each <fragment>'s x centre, in document order -- for the self-test to measure columns."""
    txt = open(cdxml_path, encoding="utf-8").read()
    out = []
    for frag in re.findall(r"<fragment\b.*?</fragment>", txt, re.S):
        xs = [float(m.group(1)) for m in re.finditer(r'\bp="([-\d.]+)\s+[-\d.]+"', frag)]
        if xs:
            out.append((min(xs) + max(xs)) / 2.0)
    return out


def _arrow_tails(cdxml_path):
    """Each arrow's (tail_x, tail_y, head_x, head_y) -- anchor and direction, for the self-test."""
    txt = open(cdxml_path, encoding="utf-8").read()
    out = []
    for m in re.finditer(r'<arrow\b[^>]*?/?>', txt):
        t = re.search(r'Tail3D="([-\d.]+) ([-\d.]+)', m.group(0))
        h = re.search(r'Head3D="([-\d.]+) ([-\d.]+)', m.group(0))
        if t and h:
            out.append((float(t.group(1)), float(t.group(2)),
                        float(h.group(1)), float(h.group(2))))
    return out


def _selftest_v46(mod, d):
    """v46 checks, written against a MODULE so that the same checks can be run on the code before v46
    (each of them fails there -- that is their mutation control; run 2026-12-12 and reported in the
    CHANGELOG entry). -> (n, fails, n_in_suite_controls). Public compounds only."""
    from unittest import mock
    from rdkit import Chem
    fails, n, ctl = [], 0, 0

    def run(name, fn):
        nonlocal n
        n += 1
        try:
            msg = fn()
        except SystemExit as ex:
            msg = f"stopped: {str(ex)[:160]}"
        except Exception as ex:
            msg = f"{type(ex).__name__}: {str(ex)[:160]}"
        if msg:
            fails.append(f"v46 {n} {name}: {msg}")

    def doc(rows, tag, **kw):
        p = os.path.join(d, f"v46-{tag}.cdxml")
        mod.compose(rows, p, verbose=False, **kw)
        return open(p, encoding="utf-8").read()

    def arrows(xml):
        out = []
        for m in re.finditer(r"<arrow\b[^>]*?/?>", xml):
            t = re.search(r'Tail3D="([-\d.]+) ([-\d.]+)', m.group(0))
            h = re.search(r'Head3D="([-\d.]+) ([-\d.]+)', m.group(0))
            out.append((float(t.group(1)), float(t.group(2)), float(h.group(1)), float(h.group(2)), m.group(0)))
        return out

    def frag_centres(xml):
        out = []
        for fr in re.findall(r"<fragment\b.*?</fragment>", xml, re.S):
            pts = [(float(a), float(b)) for a, b in re.findall(r'<n\b[^>]*?\bp="([-\d.]+) ([-\d.]+)"', fr)]
            xs, ys = [p[0] for p in pts], [p[1] for p in pts]
            out.append(((min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2))
        return out

    # 1. equilibrium arrow (cell), ChemDraw's half heads; a plain arrow keeps its full head
    def t1():
        x = doc([[{"smiles": "CCO"}, {"arrow": True, "equilibrium": True}, {"smiles": "CC=O"},
                  {"arrow": True}, {"smiles": "CC(=O)O"}]], "eq")
        a = arrows(x)
        if len(a) != 2:
            return f"{len(a)} arrows"
        if not ('ArrowheadHead="HalfLeft"' in a[0][4] and 'ArrowheadTail="HalfLeft"' in a[0][4]
                and "ArrowShaftSpacing" in a[0][4]):
            return f"not an equilibrium arrow: {a[0][4][:160]}"
        if 'ArrowheadHead="Full"' not in a[1][4] or "ArrowheadTail" in a[1][4]:
            return "the plain arrow changed too"
    run("equilibrium arrow", t1)

    # 2. exact mass, as ChemDraw shows it: protonated L-lysine [M+H]+ C6H15N2O2+ 147.1128 (147.1134 without
    #    the electron), caffeine 194.0804, a carboxylate anion; the caption is in the document
    def t2():
        got = [round(mod.exact_mass(s), 4) for s in ("NCCCC[C@H]([NH3+])C(=O)O", "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
                                                     "CC(=O)[O-]")]
        if got != [147.1128, 194.0804, 59.0139]:
            return f"exact masses {got}, want [147.1128, 194.0804, 59.0139]"
        x = doc([[{"smiles": "NCCCC[C@H]([NH3+])C(=O)O", "caption": "**1**", "exact_mass": True}]], "em")
        if ">Exact Mass: 147.1128<" not in x:
            return "no 'Exact Mass: 147.1128' caption in the CDXML"
    run("exact mass caption", t2)

    def t2c():                     # in-suite control: without the electron the lysine cation is 0.0005 off
        with mock.patch.object(mod, "ELECTRON_MASS", 0.0):
            v = round(mod.exact_mass("NCCCC[C@H]([NH3+])C(=O)O"), 4)
        if v == 147.1128:
            return "the electron term changes nothing, so the check above proves nothing"
    run("exact mass control (no electron term)", t2c)
    ctl += 1

    # 3. italic markup, strict enough to leave a starred atom label alone
    def t3():
        r = mod.runs_from_markup("grown in *Escherichia coli*")
        if r != [("grown in ", 0), ("Escherichia coli", 2)]:
            return f"{r}"
        if mod.runs_from_markup("C*-C*") != [("C*-C*", 0)] or mod.runs_from_markup("5*") != [("5*", 0)]:
            return "a starred label was read as italic"
        if mod.runs_from_markup("**EnzB** *in vitro*") != [("EnzB", 1), (" ", 0), ("in vitro", 2)]:
            return f"bold + italic: {mod.runs_from_markup('**EnzB** *in vitro*')}"
        if mod.runs_from_markup("*K*_{i} *h*CB_{1}R") != [
            ("K", 2), ("i", 32), (" ", 0), ("h", 2), ("CB", 0), ("1", 32), ("R", 0)
        ]:
            return f"italic before sub/word: {mod.runs_from_markup('*K*_{i} *h*CB_{1}R')}"
        if mod.runs_from_markup("(*a) + (*b)") != [("(*a) + (*b)", 0)]:
            return f"unmatched starred parens: {mod.runs_from_markup('(*a) + (*b)')}"
        if mod.runs_from_markup("(3*S*)-OH (1*S*,2*R*) (4''*Z*)") != [
            ("(3", 0), ("S", 2), (")-OH (1", 0), ("S", 2), (",2", 0), ("R", 2), (") (4''", 0), ("Z", 2), (")", 0)
        ]:
            return f"locant stereo italic: {mod.runs_from_markup('(3*S*)-OH (1*S*,2*R*) (4\'\'*Z*)')}"
        tr = mod.transform('<fragment><n id="5" Radical="Doublet" p="0 0"/><graphic id="6" BoundingBox="0 -3 -9 -3" GraphicType="Symbol" SymbolType="Electron"><represent object="5" attribute="Radical"/></graphic></fragment>', 1.0, 0.0, 0.0, 100)
        if 'object="105"' not in tr or 'id="106"' not in tr:
            return f"transform did not renumber represent object=: {tr}"
    run("italic markup", t3)

    # 4. coloured atom labels by atom index, an [H] of the SMILES included; a skeletal carbon refused
    def t4():
        x = doc([[{"smiles": "[H]OC(=O)CCN", "atom_colors": {"0": "red", "1": "magenta"}}]], "ac")
        red, mag = 2 + mod.BASE_COLORS.index((1, 0, 0)), 2 + mod.BASE_COLORS.index((1, 0, 1))
        h = re.search(r'<n color="(\d+)"[^>]*Element="1"[^>]*>.*?</n>', x, re.S)
        o = re.search(r'<n color="(\d+)"[^>]*Element="8"[^>]*NumHydrogens="0"[^>]*>.*?</n>', x, re.S)
        if not h or int(h.group(1)) != red or f'color="{red}"' not in h.group(0).split("<s", 1)[1]:
            return "the H (atom 0) is not red on its node AND its label"
        if not o or int(o.group(1)) != mag:
            return "the O (atom 1) is not magenta"
        try:
            doc([[{"smiles": "CCO", "atom_colors": {"0": "red"}}]], "ac2")
        except SystemExit:
            return None
        return "a skeletal carbon was 'coloured' (nothing would show)"
    run("atom colours", t4)

    # 5. stacked text over an arrow: a big coloured mark, then the enzyme names; the arrow as long as the
    #    widest line; the stack goes UP from the arrow and a list keeps plain text plain
    def t5():
        x = doc([[{"smiles": "CCO"}, {"arrow": True, "above": [{"text": "X", "color": "green", "size": 20, "bold": True},
                                                                 "(AspC)", "**EnzB**"],
                                       "below": ["Fe^{2+}", "O_{2}, 2OG"]}, {"smiles": "CC=O"}]], "st")
        green = 2 + mod.BASE_COLORS.index((0, 1, 0))
        ys = {}
        for m in re.finditer(r'<t p="([-\d.]+) ([-\d.]+)"[^>]*>(.*?)</t>', x, re.S):
            txt = "".join(re.findall(r">([^<]*)</s>", m.group(3)))
            ys[txt] = (float(m.group(2)), m.group(3))
        need = ("X", "(AspC)", "EnzB", "Fe2+", "O2, 2OG")
        if any(k not in ys for k in need):
            return f"lines missing: {[k for k in need if k not in ys]}"
        if not (ys["X"][0] < ys["(AspC)"][0] < ys["EnzB"][0] < ys["Fe2+"][0] < ys["O2, 2OG"][0]):
            return f"lines not stacked top to bottom: {[round(ys[k][0], 1) for k in need]}"
        if f'size="20" face="1" color="{green}"' not in ys["X"][1] or 'face="0"' not in ys["(AspC)"][1]:
            return "the mark is not 20 pt bold green, or a plain line came out bold"
        a = arrows(x)[0]
        if a[2] - a[0] < mod._text_w("O_{2}, 2OG") + mod.BOND_PT - 0.01:
            return "the arrow is shorter than its widest line"
    run("stacked arrow text", t5)

    # 6. links: one structure to two (a branch: one along the row, one down to the next row), a link
    #    refused when it names no cell
    def t6():
        x = doc([[{"id": "a", "smiles": "CC(=O)O"}, {"blank": True, "width_bl": 3}, {"id": "b", "smiles": "CCO"}],
                 [{"id": "c", "smiles": "CC=O", "align": "a"}]], "ln",
                links=[{"from": "a", "to": "b", "above": "**E1**"}, {"from": "a", "to": "c", "left": "E2\nATP"}])
        a = arrows(x)
        if len(a) != 2:
            return f"{len(a)} arrows for two links"
        ab, ac = a
        if not (ab[2] > ab[0] + mod.BOND_PT and abs(ab[3] - ab[1]) < 1.0):
            return f"a -> b is not a rightward arrow along the row: {ab[:4]}"
        if not (ac[3] > ac[1] + mod.BOND_PT and abs(ac[2] - ac[0]) < 0.5):
            return f"a -> c is not straight down: {ac[:4]}"
        if ">E2</s>" not in x or ">ATP</s>" not in x or 'Justification="Right"' not in x:
            return "the down arrow's text is missing or not right-justified to its left"
        try:
            doc([[{"id": "a", "smiles": "CCO"}]], "ln2", links=[{"from": "a", "to": "nowhere"}])
        except SystemExit:
            return None
        return "a link to an unknown cell was drawn"
    run("links: branch and down", t6)

    # 7. two structures one above the other in ONE row (align + dy_bl), converging on a third: two heads,
    #    apart, on the target's left; an equilibrium between the stacked pair
    def t7():
        x = doc([[{"id": "u", "smiles": "NCCCC[C@H](N)C(=O)O", "dy_bl": -3}, {"id": "l", "smiles": "NCCC[C@H](N)C(=O)O",
                   "align": "u", "dy_bl": 3}, {"blank": True, "width_bl": 3}, {"id": "t", "smiles": "OC(=O)c1ccc(cc1)C(=O)O"}]], "cv",
                links=[{"from": "u", "to": "l", "equilibrium": True}, {"from": "u", "to": "t"}, {"from": "l", "to": "t"}])
        c = frag_centres(x)
        if abs(c[0][0] - c[1][0]) > 0.5 or c[1][1] - c[0][1] < 5 * mod.BOND_PT:
            return f"the pair is not stacked (centres {c[:2]})"
        a = arrows(x)
        if len(a) != 3 or "HalfLeft" not in a[0][4]:
            return f"{len(a)} arrows / the first is not an equilibrium"
        h1, h2 = a[1][2:4], a[2][2:4]
        if math.dist(h1, h2) < mod.BOND_PT or not (h1[1] < h2[1]) or max(h1[0], h2[0]) > c[2][0]:
            return f"converging heads {h1} {h2}: on top of each other, crossed, or past the target"
        try:
            doc([[{"id": "u", "smiles": "CCO"}, {"smiles": "CCN", "align": "u"}]], "cv2")
        except SystemExit:
            return None
        return "a cell centred onto another one of its own row (no dy) was drawn on top of it"
    run("stacked pair converging", t7)

    # 8. R group: `*` drawn as the label R; an R definition = text + the group with a WAVY attachment bond,
    #    not recorded as a compound
    def t8():
        p = os.path.join(d, "v46-rg.cdxml")
        ids = mod.compose([[{"rdef": "R =", "smiles": "*C(C)=O"}],
                           [{"smiles": "*N[C@@H](C)C(=O)O", "caption": "A"}]], p, verbose=False)
        x = open(p, encoding="utf-8").read()
        if len(ids) != 1:
            return f"{len(ids)} identities: the R definition must not be one"
        if x.count('Display="Wavy"') != 1:
            return "no wavy attachment bond"
        if 'GenericNickname="R"' not in x or ">R</s>" not in x:
            return "the * of the structure is not labelled R"
        if not re.search(r'Justification="Right"[^>]*><s[^>]*>R =</s>', x):
            return "no right-justified 'R =' before the group"
        side = json.load(open(os.path.splitext(p)[0] + ".identity.json"))
        if not side.get("r_group_definitions"):
            return "the sidecar does not say what the R definition is"
    run("R group label and definition", t8)

    # 9. row_gaps and label_room reach the layout through the spec (CLI)
    def t9():
        here = os.path.dirname(os.path.abspath(mod.__file__))
        rows = [[{"smiles": "OCCCO", "caption": "a"}, {"arrow": True}, {"smiles": "OCCO"}], [{"smiles": "C1CC1"}]]
        out = {}
        for tag, extra in (("plain", {}), ("knobs", {"row_gaps_bl": {"0": 9.0}, "label_room": True})):
            sf, of = os.path.join(d, f"v46-k-{tag}.json"), os.path.join(d, f"v46-k-{tag}.cdxml")
            json.dump(dict({"rows": rows}, **extra), open(sf, "w"))
            r = subprocess.run([sys.executable, os.path.join(here, "cdxml_scheme.py"), "--spec", sf, "--out", of],
                               capture_output=True, text=True)
            if r.returncode:
                return f"{tag}: {r.stderr[-160:]}"
            out[tag] = open(of, encoding="utf-8").read()
        cp, ck = frag_centres(out["plain"]), frag_centres(out["knobs"])
        ap, ak = arrows(out["plain"])[0], arrows(out["knobs"])[0]
        if not (ck[2][1] - ck[0][1] > cp[2][1] - cp[0][1] + 3 * mod.BOND_PT):
            return "row_gaps_bl did not open the gap after row 0"
        if not (ak[0] - ap[0] > 4.0):
            return f"label_room did not move the arrow clear of the 'OH' label ({ap[0]:.1f} -> {ak[0]:.1f})"
    run("row_gaps_bl / label_room from a spec", t9)
    return n, fails, ctl


def _selftest_v47(mod, d):
    """v47 checks (adoption list of 2026-12-12): any element, arrow text on several lines, drawing presets,
    the compound-number ledger, arrows without a width of their own, refused spec keys, the synthesis
    spacing, and the page margin under all of them. Each has a control that must fail.
    -> (n, fails, n_in_suite_controls). Public textbook compounds only; every InChIKey is computed here."""
    from unittest import mock
    from rdkit import Chem, rdBase
    fails, n, ctl = [], 0, 0
    BL, FS = acs1996.FIXED_LENGTH_PT, acs1996.FONT_SIZE_PT
    TBS, PBA, SNH = "CC(C)(C)[Si](C)(C)OC1CCCCC1", "OB(O)c1ccccc1", "CCCC[SnH](CCCC)CCCC"
    SAL, ASP, MES, CYOH = "OC(=O)c1ccccc1O", "CC(=O)Oc1ccccc1C(=O)O", "COC(=O)c1ccccc1O", "OC1CCCCC1"
    TWO = "TBSCl, imidazole\nDMF, rt"

    def run(name, fn):
        nonlocal n
        n += 1
        try:
            msg = fn()
        except SystemExit as ex:
            msg = f"stopped: {str(ex)[:200]}"
        except Exception as ex:
            msg = f"{type(ex).__name__}: {str(ex)[:200]}"
        if msg:
            fails.append(f"v47 {n} {name}: {msg}")

    # One layout per structure-in-its-row for the whole block: the same SMILES after the same structures is
    # the same drawing (the engine is deterministic), and a layout is a 0.45 s subprocess -- these checks
    # compose ~50 figures of a dozen compounds. A miss goes through the real mol_cdxml.
    real_mol_cdxml, built_as, memo = mod.mol_cdxml, {}, {}

    def mol_cdxml_once(smiles, tmp, tag, template=None, series=None):
        k = (smiles, template, tuple(built_as.get(q, q) for q in (series or ())))
        out = os.path.join(tmp, f"{tag}.cdxml")
        if k in memo:
            open(out, "w", encoding="utf-8").write(memo[k][0])
            mod.LAYOUT_NOTES.extend(memo[k][1])
        else:
            before = len(mod.LAYOUT_NOTES)
            out = real_mol_cdxml(smiles, tmp, tag, template=template, series=series)
            memo[k] = (open(out, encoding="utf-8").read(), list(mod.LAYOUT_NOTES[before:]))
        built_as[out] = k
        return out
    once = mock.patch.object(mod, "mol_cdxml", mol_cdxml_once)
    once.start()

    def path(tag):
        return os.path.join(d, f"v47-{tag}.cdxml")

    def doc(rows, tag, **kw):
        mod.compose(rows, path(tag), verbose=False, **kw)
        return open(path(tag), encoding="utf-8").read()

    def refused(rows, tag, **kw):
        """The message a figure is refused with, None when it composes."""
        try:
            mod.compose(rows, path(tag), verbose=False, **kw)
        except SystemExit as ex:
            return str(ex) or "stopped"
        return None

    def side(tag):
        return json.load(open(path(tag).replace(".cdxml", ".identity.json"), encoding="utf-8"))

    def key(smi):
        with rdBase.BlockLogs():
            return Chem.MolToInchiKey(Chem.MolFromSmiles(smi))

    def hdr(xml):
        return dict(re.findall(r'\b(BondLength|LineWidth|BoldWidth|HashSpacing|MarginWidth|LabelSize|CaptionSize)="([^"]*)"',
                               xml[:xml.index("<page")]))

    def shaft(xml, k=0):
        a = re.findall(r"<arrow\b[^>]*>", xml)[k]
        t = re.search(r'Tail3D="([-\d.]+) ([-\d.]+)', a)
        h = re.search(r'Head3D="([-\d.]+) ([-\d.]+)', a)
        return float(t.group(1)), float(t.group(2)), float(h.group(1))

    def free_texts(xml):
        """The texts that are not atom labels -> {text: (baseline y, box top, box bottom, box x0, box x1)}."""
        out = {}
        for m in re.finditer(r"<t\b([^>]*)>(.*?)</t>", re.sub(r"<fragment\b.*?</fragment>", "", xml, flags=re.S), re.S):
            bb = [float(v) for v in re.search(r'\bBoundingBox="([-\d. ]+)"', m.group(1)).group(1).split()]
            out["".join(re.findall(r">([^<]*)</s>", m.group(2)))] = (
                float(re.search(r'\bp="[-\d.]+ ([-\d.]+)"', m.group(1)).group(1)), bb[1], bb[3], bb[0], bb[2])
        return out

    def crossed(xml):
        """The texts whose box the first arrow's shaft runs through."""
        x1, y, x2 = shaft(xml)
        return sorted(t for t, (_b, top, bot, bx0, bx1) in free_texts(xml).items()
                      if top < y < bot and bx0 < x2 and bx1 > x1)

    def margins(xml):
        """(left, top, right, bottom) of everything the document declares, against its own page."""
        pg = re.search(r'<page\b[^>]*?BoundingBox="([-\d.]+) ([-\d.]+) ([-\d.]+) ([-\d.]+)"[^>]*>', xml)
        e = mod._declared_extent([xml[pg.end():xml.rindex("</page>")]])
        px0, py0, px1, py1 = (float(v) for v in pg.groups())
        return (e[0], e[1], px1 - e[2], py1 - e[3], px0, py0)

    # ---- any element (R01)
    def t1():
        for tag, smi in (("tbs", TBS), ("pba", PBA), ("snh", SNH)):
            msg = refused([[{"smiles": smi}]], "el-" + tag)
            if msg:
                return f"{tag} is refused: {msg[:140]}"
            with rdBase.BlockLogs():
                got = [Chem.MolToInchiKey(m) for m in Chem.MolsFromCDXMLFile(path("el-" + tag)) if m is not None]
            if got != [key(smi)]:
                return f"{tag}: the composed file reads back as {got}, not as {key(smi)}"
    run("a silyl ether, a boronic acid and a stannane compose and read back as themselves", t1)

    def t1c():                     # control: the ten-element table of v46 refuses the silyl ether
        with mock.patch.object(mod, "_element_symbol", lambda z: mod._Z.get(z, f"Z{z}")):
            if refused([[{"smiles": TBS}]], "el-ctl") is None:
                return "with the ten-element table the silyl ether still composes, so the check above proves nothing"
    run("control: without the periodic-table fallback Si is refused", t1c)
    ctl += 1

    # ---- arrow text on several lines (R02)
    def rxn(above=TWO, below="12 h\n95%"):
        return [[{"smiles": CYOH}, {"arrow": True, "above": above, "below": below}, {"smiles": TBS}]]

    def t2():
        x = doc(rxn(), "ml")
        if crossed(x):
            return f"the shaft runs through {crossed(x)}"
        x1, y, x2 = shaft(x)
        tx = free_texts(x)
        want = {"DMF, rt": -0.75 * BL, "TBSCl, imidazole": -0.75 * BL - 1.15 * FS, "12 h": 1.1 * BL, "95%": 1.1 * BL + 1.15 * FS}
        for t, dy in want.items():
            if t not in tx:
                return f"the line {t!r} is not a text of its own: {sorted(tx)}"
            if abs(tx[t][0] - y - dy) > 0.01:
                return f"{t!r} has its baseline {tx[t][0] - y:+.2f} pt from the shaft, want {dy:+.2f}"
        if abs((x2 - x1) - (mod._text_w("TBSCl, imidazole") + BL)) > 0.01:
            return f"the arrow is {x2 - x1:.2f} pt; the longest line plus one bond is {mod._text_w('TBSCl, imidazole') + BL:.2f}"
        # one line of a string stays where v46 put it
        x = doc(rxn("TBSCl", "DMF"), "ol")
        _x1, y, _x2 = shaft(x)
        tx = free_texts(x)
        if abs(tx["TBSCl"][0] - y + 0.75 * BL) > 0.01 or abs(tx["DMF"][0] - y - 1.1 * BL) > 0.01:
            return f"one-line text moved: {tx['TBSCl'][0] - y:+.2f} / {tx['DMF'][0] - y:+.2f}, want {-0.75 * BL:+.2f} / {1.1 * BL:+.2f}"
    run("text above an arrow hangs from its LAST line, text below from its FIRST; the shaft crosses neither", t2)

    def t2c():                     # control: anchored by the first line, as through v46, the second line is on the shaft
        with mock.patch.object(mod, "ARROW_TEXT_ANCHOR", {"above": "top", "below": "top"}):
            x = doc(rxn(), "ml-ctl")
        if not crossed(x):
            return "anchored by its first line the text above still clears the shaft, so the check above proves nothing"
    run("control: anchored by its first line the text above lies on the shaft", t2c)
    ctl += 1

    def rows_room(above):
        return [[{"smiles": "CCO", "caption": "ethanol"}], [{"smiles": "CCO"}, {"arrow": True, "above": above}, {"smiles": "CC=O"}]]

    def t3():                      # the row makes room for a block written as ONE string (v46: for a list only)
        y_list = shaft(doc(rows_room(["a", "b", "c", "d"]), "room-list"))[1]
        y_str = shaft(doc(rows_room("a\nb\nc\nd"), "room"))[1]
        if abs(y_str - y_list) > 0.01:
            return f"four lines as one string put the arrow at y {y_str:.2f}; as a list, at {y_list:.2f}"
        with mock.patch.object(mod, "_arrow_text", lambda c, sd, col, real=mod._arrow_text: (real(c, sd, col)[0], False)):
            y_ctl = shaft(doc(rows_room("a\nb\nc\nd"), "room-ctl"))[1]
        if not y_ctl < y_str - 3 * 1.15 * FS + 0.01:
            return f"control: uncounted, the row is only {y_str - y_ctl:.2f} pt higher, so the check proves nothing"
    run("a four-line string above an arrow gets the room in its row that a list gets (control: uncounted, it does not)", t3)
    ctl += 1

    # ---- presets (R04)
    def pair():
        return [[{"smiles": SAL, "caption": "**1**"}, {"arrow": True, "above": "Ac~2~O", "below": "H~2~SO~4~"},
                 {"smiles": ASP, "caption": "**2**"}]]

    def back_on_acs():
        if mod.A is not acs1996 or mod.BOND_PT != BL or abs(mod.LINE_PITCH - 1.15 * FS) > 1e-9 or acs1996.ACTIVE != "acs1996":
            return f"the module was left on another preset (bond {mod.BOND_PT})"

    def t4():
        x = doc(pair(), "slide", preset="slide")
        h = hdr(x)
        got = tuple(h[k] for k in ("BondLength", "LineWidth", "BoldWidth", "HashSpacing", "MarginWidth", "LabelSize"))
        if got != ("14.40", "1.19", "2.01", "2.49", "1.59", "10"):
            return f"slide header {got}"
        sd = side("slide")
        if sd.get("preset") != "slide" or not sd["preset_check"]["ok"] or "preset slide" not in sd["style"]:
            return f"the identity file does not say slide, checked and passed: {sd.get('preset')}, {sd.get('preset_check')}"
        g = nbl.gate_preset(path("slide"), "slide")
        if g["bad"] or not g["style_ok"] or acs1996.document_preset(x) != "slide":
            return f"the slide figure does not pass the slide gate: {g['style']}"
        if back_on_acs():
            return back_on_acs()
        x0 = doc(pair(), "acs")
        s0 = side("acs")
        if hdr(x0)["LineWidth"] != "0.60" or s0.get("preset") != "acs1996" or not s0["preset_check"]["ok"] \
                or not s0["style"].startswith("ACS Document 1996 (acs1996.py): BondLength 14.4 pt for every"):
            return f"the default figure is not ACS Document 1996 as before: {hdr(x0)}, {s0.get('style')}"
    run("preset slide: header, identity file and gate say slide; the default stays ACS Document 1996", t4)

    def t4b():
        x = doc(pair(), "print", preset="print75")
        h = hdr(x)
        got = tuple(h[k] for k in ("BondLength", "LineWidth", "BoldWidth", "HashSpacing", "MarginWidth", "LabelSize", "CaptionSize"))
        if got != ("10.80", "0.60", "1.56", "1.70", "1.19", "7", "7"):
            return f"print75 header {got}"
        sizes = set(re.findall(r'<s\b[^>]*\bsize="([\d.]+)"', x))
        if sizes != {"7"}:
            return f"text sizes {sorted(sizes)}, want 7 pt throughout"
        g = nbl.gate_preset(path("print"), "print75")
        if g["bad"] or not g["style_ok"] or len(g["rows"]) != 2 or abs(g["target"] - 10.8) > 1e-9:
            return f"the print75 figure does not pass its gate: {g['bad']} {g['style']}"
        m = margins(x)
        if min(m[:4]) < mod.PAGE_MARGIN_PT - 0.01 or abs(mod.PAGE_MARGIN_PT - 28.8) > 1e-9:
            return f"margins {[round(v, 2) for v in m[:4]]}: under 28.8 pt (two of THIS preset's bonds are 21.6)"
        # a figure refused half-way under a preset leaves the module on ACS
        if refused([[{"smiles": "CC(N)C(=O)O"}]], "print-stop", preset="print75") is None:
            return "fixture: an undefined stereocentre was not refused"
        return back_on_acs()
    run("preset print75: 10.8 pt bonds, 7 pt text, the page margin still 28.8 pt; the module returns to ACS", t4b)

    def t4c():                     # control: the same files judged as ACS are refused; an unknown preset is refused
        gp, gs = nbl.gate_preset(path("print"), "acs1996"), nbl.gate_preset(path("slide"), "acs1996")
        if not gp["bad"]:
            return "a 10.8 pt figure passes the ACS bond-length gate"
        if gs["style_ok"]:
            return "a 1.19 pt line passes as ACS: the gate does not judge by the preset's own ratios"
        if refused(pair(), "nopreset", preset="nature") is None:
            return "an unknown preset name was accepted"
    run("control: a slide / print75 figure fails the ACS gate; an unknown preset is refused", t4c)
    ctl += 1

    # ---- one compound number, one compound (R05)
    def numbered(second_one=SAL):
        return [[{"smiles": SAL, "caption": "**1**"}, {"arrow": True}, {"smiles": ASP, "caption": "aspirin (**2**)"}],
                [{"smiles": second_one, "caption": "salicylic acid (1)" if second_one == SAL else "(1)"}, {"arrow": True},
                 {"smiles": MES, "caption": "methyl salicylate", "number": "3"}]]

    def t5():
        other_spelling = "O=C(O)c1ccccc1O"
        rows = numbered()
        rows[1][0]["smiles"] = other_spelling
        msg = refused(rows, "num")
        if msg:
            return f"the same compound twice under one number is refused: {msg[:160]}"
        got = [(e["number"], e["inchikey"]) for e in side("num")["compound_numbers"]]
        want = [("1", key(SAL)), ("2", key(ASP)), ("1", key(SAL)), ("3", key(MES))]
        if got != want:
            return f"recorded {got}, want {want}"
        table = [("**12**", "12"), ("12a", "12a"), ("aspirin (2)", "2"), ("ester (**2**)", "2"), ("**12** (87%)", "12"),
                 ("(3)", "3"), ("3'", "3'"), ("**4**\nmethyl ester", "4"), ("C5", None), ("(2S)-2-aminopropanoic acid", None),
                 ("L-alanine", None), ("**1** + **2**", None), ("95%", None), ("1,4-dioxane", None), ("vitamin B12", None)]
        off = [(c, w, mod.compound_number({"smiles": "C", "caption": c})) for c, w in table
               if mod.compound_number({"smiles": "C", "caption": c}) != w]
        if off:
            return f"number read from a caption (caption, want, got): {off}"
        if (mod.compound_number({"smiles": "C", "caption": "**1**", "number": 7}),
                mod.compound_number({"smiles": "C", "caption": "**1**", "number": False}),
                mod.compound_number({"smiles": "C", "name": "salicylic acid (1)"})) != ("7", None, "1"):
            return "\"number\" does not override the caption, or false does not switch it off, or the name is not read"
    run("a number used twice for the same compound passes; the identity file lists number -> computed InChIKey", t5)

    def t5c():                     # control: the second "1" is another compound
        msg = refused(numbered(ASP), "num-bad")
        if msg is None:
            return "two structures under compound number 1 composed"
        need = ("compound number 1", key(SAL), key(ASP), "row 0 cell 0", "row 1 cell 0")
        if not all(t in msg for t in need):
            return f"the refusal does not name the number, both keys and both cells: {msg[:300]}"
        rows = numbered(ASP)
        rows[1][0]["number"] = False
        if refused(rows, "num-off") is not None:
            return "\"number\": false does not take a cell out of the ledger"
        ala = "C[C@H](N)C(=O)O"
        rac = [[{"smiles": ala + " |&1:1|", "allow_enhanced": True, "caption": "**4**"}, {"plus": True},
                {"smiles": ala, "caption": "**4**"}]]
        if refused(rac, "num-rac") is None:
            return "a racemate and one enantiomer passed under one number"
        rac[0][2] = {"smiles": "C[C@@H](N)C(=O)O |&1:1|", "allow_enhanced": True, "caption": "**4**"}
        if refused(rac, "num-rac2") is not None:
            return "one racemate drawn as either enantiomer is refused as two structures"
    run("control: a second structure under the same number is refused, naming number, keys and cells", t5c)
    ctl += 1

    def t5d():                     # across figures given together
        doc([[{"smiles": SAL, "caption": "**1**"}]], "figA")
        sa = path("figA").replace(".cdxml", ".identity.json")
        msg = refused([[{"smiles": ASP, "caption": "**1**"}]], "figB", numbers_from=[sa])
        if msg is None or "compound number 1" not in msg or "v47-figA" not in msg:
            return f"number 1 = another structure than in figure A was not refused with A named: {str(msg)[:200]}"
        doc([[{"smiles": SAL, "caption": "**1**"}, {"arrow": True}, {"smiles": ASP, "caption": "**2**"}]], "figC", numbers_from=[sa])
        sc = side("figC")
        if sc["compound_numbers_checked_with"] != [os.path.basename(sa)] or len(sc["compound_numbers"]) != 2:
            return f"figure C does not record what it was checked with: {sc.get('compound_numbers_checked_with')}"
        if mod.number_conflicts(mod.numbers_of_figure(sa) + mod.numbers_of_figure(path("figC"))):
            return "two consistent figures are reported as conflicting"
        doc([[{"smiles": ASP, "caption": "**1**"}]], "figD")
        if len(mod.number_conflicts(mod.numbers_of_figure(sa) + mod.numbers_of_figure(path("figD")))) != 1:
            return "control: --check-numbers does not find number 1 standing for two structures in two figures"
        old = dict(side("figA"))
        del old["compound_numbers"]
        po = os.path.join(d, "v47-old.identity.json")
        json.dump(old, open(po, "w", encoding="utf-8"))
        try:
            mod.numbers_of_figure(po)
            return "an identity file without the record was taken as 'no numbers' instead of refused"
        except SystemExit:
            pass
    run("numbers hold across figures given together (control: a conflicting second figure is refused)", t5d)
    ctl += 1

    # ---- arrows carry no width of their own (R06)
    def own_width(xml):
        return [a for a in re.findall(r"<arrow\b[^>]*>", xml) if re.search(r"\b(LineWidth|BoldWidth)=", a)]

    def grid():
        return dict(rows=[[{"smiles": CYOH, "id": "a"}, {"arrow": True, "above": "PCC"}, {"smiles": "O=C1CCCCC1", "id": "b"},
                           {"arrow": True, "equilibrium": True}, {"smiles": "OC1(O)CCCCC1"}],
                          [{"smiles": "c1ccccc1O", "id": "c", "radial": [{"from_atom": 6, "angle": 0, "label": "Ac~2~O"}]},
                           {"blank": True}, {"smiles": "CC1(O)CCCCC1", "id": "e"}]],
                    matrix=True, links=[{"from": "b", "to": "e", "right": ["MeMgBr", "THF"]}])

    def t6():
        for tag, kw, lw in (("aw", {}, "0.60"), ("aw-slide", {"preset": "slide"}, "1.19")):
            g = grid()
            x = doc(g.pop("rows"), tag, **g, **kw)
            k = len(re.findall(r"<arrow\b", x))
            if k < 4:
                return f"fixture: {k} arrows, want a cell arrow, an equilibrium, a link and a radial one"
            if own_width(x):
                return f"{tag}: {len(own_width(x))} of {k} arrows carry a width of their own: {own_width(x)[0][:120]}"
            if hdr(x)["LineWidth"] != lw or len(re.findall(r'\bLineWidth="', x)) != 1:
                return f"{tag}: the line width is not written once, in the header, as {lw}"
    run("no arrow carries a LineWidth / BoldWidth; the header's is the only one (ACS and slide)", t6)

    def t6c():                     # control: the v46 attributes on every arrow are found, and disagree with slide
        with mock.patch.object(mod, "ARROW_WIDTH_ATTRS", 'LineWidth="0.60" BoldWidth="2" '):
            g = grid()
            x = doc(g.pop("rows"), "aw-ctl", preset="slide", **g)
        got = own_width(x)
        if len(got) != len(re.findall(r"<arrow\b", x)) or hdr(x)["LineWidth"] != "1.19":
            return f"the check does not see arrows written as v46 wrote them ({len(got)} found)"
    run("control: arrows written as in v46 (0.60 pt of their own under a 1.19 pt header) are found", t6c)
    ctl += 1

    # ---- a key this tool does not use is refused (R07)
    def t7():
        good = [[{"smiles": "CCO", "id": "a", "_why": "a comment", "arrow": False},
                 {"arrow": True, "above": [{"text": "PCC", "bold": True}], "_todo": 1}, {"smiles": "CC=O", "id": "b"}]]
        if refused(good, "keys-ok", links=[{"from": "a", "to": "b", "above": "x", "_n": 0}]) is not None:
            return "a spec with only known keys, comments and a switched-off flag is refused"
        bad = [[{"smiles": "CCO", "id": "a", "box": True, "above": "x"},
                {"arrow": True, "style": "retro", "above": [{"text": "PCC", "colour": "red"}]},   # ("kind" is a key since batch 2)
                {"smiles": "CC=O", "id": "b", "radial": [{"from_atom": 1, "angle": 0, "len": 3}]}, {"caption": "nothing to draw"}]]
        links = [{"from": "a", "to": "b", "curve": 1}]
        got = {(w.split(" (")[0].split(",")[0] + ("" if "," not in w else "," + w.split(",", 1)[1].split(" (")[0]), k)
               for w, k, _why in mod.spec_problems(bad, links, top={"rows": bad, "links": links, "frobnicate": 1})}
        want = {("top level", "frobnicate"), ("row 0, cell 0", "box"), ("row 0, cell 0", "above"), ("row 0, cell 1", "style"),
                ("row 0, cell 3", "caption"), ("link 0", "curve")}
        if not want <= got or len(got) != 8:
            return f"problems found {sorted(got)}"
        msg = refused(bad, "keys-bad", links=links)
        if msg is None or os.path.exists(path("keys-bad")):
            return "a spec with unknown keys composed"
        if not all(t in msg for t in ("box", "style", "colour", "len", "curve", "row 0, cell 1", "link 0")):
            return f"the refusal does not list the keys and where they are: {msg[:300]}"
        # the command line: exit code and the top-level key
        sf = os.path.join(d, "v47-keys.json")
        json.dump({"rows": [[{"smiles": "CCO", "box": True}]], "frobnicate": 1}, open(sf, "w"))
        r = subprocess.run([sys.executable, os.path.abspath(mod.__file__), "--spec", sf, "--out", path("keys-cli")],
                           capture_output=True, text=True)
        if r.returncode == 0 or "frobnicate" not in r.stderr or "box" not in r.stderr or os.path.exists(path("keys-cli")):
            return f"command line: exit {r.returncode}, {r.stderr[-160:]!r}"
    run("unknown keys (cell, wrong kind of cell, text line, radial, link, top level) are refused and listed", t7)

    def t7c():                     # control: with the check off (v46) the same spec composes without a word
        bad = [[{"smiles": "CCO", "box": True}, {"arrow": True, "kind": "retro"}, {"smiles": "CC=O"}]]
        with mock.patch.object(mod, "spec_problems", lambda *a, **k: []):
            if refused(bad, "keys-ctl") is not None:
                return "the spec is refused for another reason than its keys, so the check above proves nothing"
    run("control: with the key check off the same spec composes, as it did in v46", t7c)
    ctl += 1

    def t7d():                     # the whitelist is what the code reads: no key compose() uses is refused
        src = open(os.path.abspath(mod.__file__), encoding="utf-8").read()
        allowed = set().union(*mod.CELL_KEYS.values())

        def strays(text):
            return sorted(set(re.findall(r'\bcell(?:\.get\(|\[)"(\w+)"', text)) - allowed)
        if strays(src):
            return f"compose() reads cell key(s) the whitelist would refuse: {strays(src)}"
        main = src[src.rindex('if __name__ == "__main__"'):]
        top = sorted(set(re.findall(r'\bsp(?:\.get\(|\[)"(\w+)"', main)) - mod.SPEC_KEYS)
        if top:
            return f"the command line reads top-level key(s) the whitelist would refuse: {top}"
        if strays("x = cell" + '.get("zz_planted")') != ["zz_planted"]:
            return "control: a planted key is not noticed"
    run("every key the composer reads is on the whitelist (control: a planted one is noticed)", t7d)
    ctl += 1

    # ---- the synthesis-route spacing, opt-in (R12)
    def ring_rxn(**cell):
        return [[{"smiles": "C1CCCCC1"}, dict({"arrow": True, "above": TWO, "below": "12 h\n95%"}, **cell),
                 {"smiles": "C1CCCCC1"}]]

    def measure(xml):
        x1, y, x2 = shaft(xml)
        fr = [mod.frag_bbox(f) for f in re.findall(r"<fragment\b.*?</fragment>", xml, re.S)]
        tx = free_texts(xml)
        return dict(gap_l=x1 - fr[0][2], gap_r=fr[1][0] - x2, arrow=x2 - x1,
                    above_box=y - (tx["DMF, rt"][0] + 0.25 * FS), below_box=(tx["12 h"][0] - 0.9 * FS) - y)

    def t12():
        w = mod._text_w("TBSCl, imidazole")
        m = measure(doc(ring_rxn(), "syn", spacing="synthesis"))
        want = dict(gap_l=1.05 * BL, gap_r=1.05 * BL, arrow=w + 2 * BL, above_box=7.4, below_box=6.8)
        off = {k: round(m[k], 2) for k in want if abs(m[k] - want[k]) > 0.01}
        if off:
            return f"synthesis spacing: {off}, want {({k: round(v, 2) for k, v in want.items()})}"
        if side("syn").get("spacing") != "synthesis" or crossed(open(path("syn")).read()):
            return "the identity file does not say spacing synthesis, or the shaft crosses the text"
        # what is asked for outright still wins
        m = measure(doc(ring_rxn(length=200.0), "syn-len", spacing="synthesis", col_gap=2 * BL))
        if abs(m["arrow"] - 200) > 0.01 or abs(m["gap_l"] - 2 * BL) > 0.01:
            return f"an explicit length / col_gap is overridden by the spacing: arrow {m['arrow']:.2f}, gap {m['gap_l']:.2f}"
    run("spacing synthesis: structure 1.05 bonds from the arrow, arrow = longest line + 2 bonds, text 7.4 over / 6.8 under", t12)

    def t12c():                    # control: it is opt-in -- the default spacing is what it was; an unknown name is refused
        m = measure(doc(ring_rxn(), "syn-ctl"))
        w = mod._text_w("TBSCl, imidazole")
        if abs(m["gap_l"] - 1.6 * BL) > 0.01 or abs(m["arrow"] - (w + BL)) > 0.01 or abs(m["above_box"] - (0.75 * BL - 0.25 * FS)) > 0.01:
            return f"the DEFAULT spacing changed: gap {m['gap_l']:.2f}, arrow {m['arrow']:.2f}, text {m['above_box']:.2f} over the shaft"
        if side("syn-ctl").get("spacing") != "default":
            return "the default figure does not record spacing default"
        if refused(ring_rxn(), "syn-bad", spacing="tight") is None:
            return "an unknown spacing name was accepted"
    run("control: without the option the spacing is the default one (1.6 bonds, longest line + 1 bond)", t12c)
    ctl += 1

    # ---- nothing at the page edge, with tall arrow text and under every preset
    def tall_scheme():
        return [[{"smiles": CYOH, "caption": "cyclohexanol (**1**)"},
                 {"arrow": True, "above": "TBSCl (1.2 equiv)\nimidazole (2.5 equiv)\nDMF, rt", "below": "12 h\n95%"},
                 {"smiles": TBS, "caption": "**2**"}]]

    def t13():
        for tag, kw in (("mg", {}), ("mg-slide", {"preset": "slide"}), ("mg-print", {"preset": "print75", "spacing": "synthesis"})):
            m = margins(doc(tall_scheme(), tag, **kw))
            if min(m[:4]) < 28.8 - 0.01 or abs(m[4]) > 0.01 or abs(m[5]) > 0.01:
                return f"{tag}: margins left/top/right/bottom {[round(v, 2) for v in m[:4]]} (page origin {m[4]:.1f}, {m[5]:.1f}); the rule is >= 28.8 pt"
        with mock.patch.object(mod, "PAGE_MARGIN_PT", 10.0):
            m = margins(doc(tall_scheme(), "mg-ctl"))
        if min(m[:4]) >= 28.8 - 0.01:
            return "control: with a 10 pt margin the ruler still reads >= 28.8 pt"
    run("three-line arrow text, slide and print75: every side >= 28.8 pt from the page (control: a 10 pt margin is seen)", t13)
    ctl += 1
    once.stop()
    return n, fails, ctl


def _selftest_batch2(mod, d):
    """v47, second batch (adoption list R10 R16 R19 R21 R22): arrow kinds, condensed labels that hold their
    atoms, colour by origin, a structure on an arrow, frames, brackets, position numbers. Each has a control
    that must fail. -> (n, fails, controls). Public textbook compounds; every InChIKey is computed here."""
    from unittest import mock
    from rdkit import Chem, rdBase
    import mechanism_step as MS
    fails, n, ctl = [], 0, 0
    BL = acs1996.FIXED_LENGTH_PT
    CYOH, TBS, ALA = "OC1CCCCC1", "CC(C)(C)[Si](C)(C)OC1CCCCC1", "C[C@H](NC(=O)OC(C)(C)C)C(=O)OC"
    IMID, ETHER = "c1c[nH]cn1", "CCOCC"

    def run(name, fn, control=False):
        nonlocal n, ctl
        n += 1
        ctl += 1 if control else 0
        try:
            msg = fn()
        except SystemExit as ex:
            msg = f"stopped: {str(ex)[:200]}"
        except Exception as ex:
            msg = f"{type(ex).__name__}: {str(ex)[:200]}"
        if msg:
            fails.append(f"batch2 {n} {name}: {msg}")

    def path(tag):
        return os.path.join(d, f"b2-{tag}.cdxml")

    def doc(rows, tag, **kw):
        mod.compose(rows, path(tag), verbose=False, **kw)
        return open(path(tag), encoding="utf-8").read()

    def refused(rows, tag, **kw):
        try:
            mod.compose(rows, path(tag), verbose=False, **kw)
        except SystemExit as ex:
            return str(ex) or "stopped"
        return None

    def side(tag):
        return json.load(open(path(tag).replace(".cdxml", ".identity.json"), encoding="utf-8"))

    def key(smi):
        with rdBase.BlockLogs():
            return Chem.MolToInchiKey(Chem.MolFromSmiles(smi))

    def read_back(tag):
        with rdBase.BlockLogs():
            return [Chem.MolToInchiKey(m) for m in Chem.MolsFromCDXMLFile(path(tag)) if m is not None]

    def arrows(xml):
        return re.findall(r"<arrow\b[^>]*>", xml)

    def box4(tag_xml):
        v = [float(t) for t in re.search(r'BoundingBox="([^"]+)"', tag_xml).group(1).split()]
        return min(v[0], v[2]), min(v[1], v[3]), max(v[0], v[2]), max(v[1], v[3])

    def step(**arrow):
        return [[{"smiles": CYOH, "id": "a"}, dict({"arrow": True, "id": "ar"}, **arrow), {"smiles": "O=C1CCCCC1", "id": "b"}]]

    # ---- R10 arrow kinds
    PLAIN = ('<arrow id="1" BoundingBox="0.0000 -6.0000 50.0000 6.0000" FillType="None" ArrowheadHead="Full" '
             'ArrowheadType="Solid" HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250" '
             'Head3D="50.0000 0.0000 0" Tail3D="0.0000 0.0000 0"/>')
    WANT = {"retro": ('ArrowheadType="Angle"', 'HeadSize="600"', 'ArrowheadCenterSize="600"', 'ArrowheadWidth="150"',
                      'ArrowShaftSpacing="600"'),
            "resonance": ('ArrowheadHead="Full"', 'ArrowheadTail="Full"', 'ArrowheadType="Solid"'),
            "dashed": ('LineType="Dashed"', 'ArrowheadHead="Full"'),
            "nogo": ('NoGo="Cross"', 'ArrowheadHead="Full"'),
            "hollow": ('ArrowheadType="Hollow"',),
            "equilibrium": ('ArrowheadHead="HalfLeft"', 'ArrowheadTail="HalfLeft"', 'ArrowShaftSpacing="300"')}

    MARKS = ("ArrowShaftSpacing", "ArrowheadTail", "LineType", "NoGo", "Hollow", "Angle", "HalfLeft")

    def t_kinds():
        if mod.arrow_obj(0, 0, 50, 1) != PLAIN or mod.arrow_obj(0, 0, 50, 1, kind="plain") != PLAIN:
            return "the plain reaction arrow is no longer written as it was"
        if mod.arrow_obj(0, 0, 50, 1, equilibrium=True) != mod.arrow_obj(0, 0, 50, 1, kind="equilibrium"):
            return "kind equilibrium is not the v46 equilibrium arrow"
        for kind, want in WANT.items():
            a = arrows(doc(step(kind=kind), "k-" + kind))
            if len(a) != 1 or any(w not in a[0] for w in want):
                return f"{kind}: written as {a}"
            stray = [w for w in MARKS if w in a[0] and not any(w in x for x in want)]
            if stray:                               # what makes another kind must not be on this one
                return f"{kind} also carries {stray}"
            if "LineWidth" in a[0]:
                return f"{kind}: the arrow has a line width of its own"
    run("arrow kinds retro / resonance / dashed / nogo / hollow are ChemDraw arrow objects; plain is byte-for-byte what it was", t_kinds)

    def t_kinds_c():
        msgs = [refused(step(kind="wavy"), "k-bad"), refused(step(kind="retro", equilibrium=True), "k-two"),
                refused([[{"smiles": CYOH, "kind": "retro"}]], "k-mol")]
        if any(m is None for m in msgs):
            return f"an unknown kind, a kind beside equilibrium, or \"kind\" on a structure was accepted: {msgs}"
        if 'NoGo' in arrows(doc(step(), "k-plain"))[0] or 'ArrowShaftSpacing' in arrows(doc(step(), "k-plain"))[0]:
            return "control: a plain arrow carries a kind's attribute"
    run("control: unknown kind, kind against equilibrium and kind on a structure are refused", t_kinds_c, True)

    def length(xml):
        b = box4(arrows(xml)[0])
        return b[2] - b[0]

    def t_retro_len():
        got = (length(doc(step(kind="retro"), "rl")), length(doc(step(), "rl-plain")),
               length(doc(step(kind="retro", length=70.0), "rl-len")))
        if abs(got[0] - 2 * BL) > 0.01 or abs(got[1] - 4 * BL) > 0.01 or abs(got[2] - 70.0) > 0.01:
            return f"retro / plain / retro with length 70: {[round(g, 2) for g in got]} pt, want {2 * BL}, {4 * BL}, 70"
    run("a retro arrow is 2 bond lengths by default (control: plain stays 4, a given length wins)", t_retro_len, True)

    def t_link_kind():
        rows = [[{"smiles": CYOH, "id": "a"}], [{"smiles": "O=C1CCCCC1", "id": "b", "align": "a"}]]
        a = arrows(doc(rows, "lk", links=[{"from": "a", "to": "b", "kind": "retro"}]))
        if len(a) != 1 or 'ArrowShaftSpacing="600"' not in a[0]:
            return f"a retro link is written {a}"
        if refused(rows, "lk-bad", links=[{"from": "a", "to": "b", "kind": "zigzag"}]) is None:
            return "control: an unknown kind on a link was accepted"
    run("a link takes a kind too (control: an unknown one is refused)", t_link_kind, True)

    # ---- R16 condensed labels
    def nick(xml):
        return re.findall(r'<n\b[^>]*NodeType="Nickname"[^>]*>', xml)

    def t_abbr():
        xml = doc([[{"smiles": TBS, "abbreviate": ["OTBS"], "number": "2"}]], "ab")
        sd = side("ab")
        if len(nick(xml)) != 1 or 'Element="14"' not in xml or ">OTBS<" not in xml:
            return "the silyl ether is not one nickname node holding a Si"
        if [i["inchikey"] for i in sd["identities"]] != [key(TBS)] if "identities" in sd else False:
            return "the identity file does not carry the key of the whole compound"
        ab = sd.get("abbreviations") or [{}]
        if ab[0].get("inchikey") != key(TBS) or ab[0].get("read_back") is not True or ab[0].get("drawn_as") != "*C1CCCCC1":
            return f"the identity file says {ab}"
        if sd["compound_numbers"][0]["inchikey"] != key(TBS):
            return "the number ledger holds another key than the whole compound's"
        if read_back("ab") != [key(TBS)]:
            return f"the document reads back as {read_back('ab')}, not as the silyl ether {key(TBS)}"
        if "abbreviations" in side("k-plain"):
            return "a figure without labels has an abbreviations record"
    run("\"abbreviate\": OTBS is one nickname holding its atoms; identity file, ledger and read-back give the key of the WHOLE compound", t_abbr)

    def t_abbr_stereo():
        xml = doc([[{"smiles": ALA, "abbreviate": ["NHBoc", "CO2Me"]}]], "ala")
        if len(nick(xml)) != 2 or read_back("ala") != [key(ALA)]:
            return f"Boc-Ala-OMe with two labels reads back as {read_back('ala')}, want {key(ALA)} ({len(nick(xml))} nicknames)"
        just = dict(re.findall(r'<t\b[^>]*LabelJustification="(\w+)"[^>]*><s[^>]*>([^<]*)', xml))
        sides = {}
        for m in re.finditer(r'<n id="(\d+)" p="([-\d.]+) [-\d.]+" NodeType="Nickname">', xml):
            sides[m.group(1)] = float(m.group(2))
        if sorted(just) != ["Left", "Right"]:
            return f"the two labels are justified {just}; one hangs from its right, one from its left"
        left_label = min(sides, key=sides.get)
        if f'<n id="{left_label}"' not in xml or not re.search(
                r'<n id="%s"[^>]*>.*?</fragment><t\b[^>]*LabelJustification="Right"' % left_label, xml, re.S):
            return "the label at the LEFT of the structure is not the right-justified one"
    run("two labels on a stereocentre keep it (read-back key with stereo); the left-hand label is right-justified", t_abbr_stereo)

    def t_abbr_gate():                 # control: an expansion that is not the group must stop the figure
        real = MS.group_fragment
        def wrong(group, *a, **k):
            return real("*O[Si](CC)(CC)CC" if "Si" in group else group, *a, **k)
        with mock.patch.object(MS, "group_fragment", wrong):
            msg = refused([[{"smiles": TBS, "abbreviate": ["OTBS"]}]], "ab-gate")
        if msg is None or "abbreviation gate" not in msg:
            return f"a label holding the atoms of ANOTHER group (TES for TBS) was let through: {msg}"
        if os.path.exists(path("ab-gate")):
            return "the refused document was left on disk"
        real_c = mod.condense
        def mirrored(smiles, labels):
            c = real_c(smiles, labels)
            c["smiles"] = c["smiles"].replace("@", "@@", 1) if "@@" not in c["smiles"] else c["smiles"].replace("@@", "@", 1)
            return c
        with mock.patch.object(mod, "condense", mirrored):
            msg = refused([[{"smiles": ALA, "abbreviate": ["NHBoc", "CO2Me"]}]], "ala-gate")
        if msg is None or "abbreviation gate" not in msg:
            return f"the mirror image of Boc-Ala-OMe under the same labels was let through: {msg}"
    run("control: a label holding another group's atoms, and the mirror image under the same labels, are stopped by the read-back gate", t_abbr_gate, True)

    def t_abbr_refuse():
        cases = {"unknown label": [[{"smiles": TBS, "abbreviate": ["OXyz"]}]],
                 "group not there": [[{"smiles": CYOH, "abbreviate": ["OTBS"]}]],
                 "a * in the SMILES": [[{"smiles": "*OC1CCCCC1", "abbreviate": ["OTBS"]}]],
                 "with abbrev": [[{"smiles": TBS, "abbreviate": ["OTBS"], "abbrev": ["R"]}]],
                 "index inside the label": [[{"smiles": TBS, "abbreviate": ["OTBS"], "bond_colors": {"4-5": "red"}}]],
                 "empty list": [[{"smiles": TBS, "abbreviate": []}]]}
        ok = [k for k, rows in cases.items() if refused(rows, "ab-ref") is None]
        if ok:
            return f"accepted: {ok}"
        xml = doc([[{"smiles": TBS, "abbreviate": ["OTBS"], "bond_colors": {"8-9": "red"}}]], "ab-col")
        if xml.count('color="4"') != 1 or read_back("ab-col") != [key(TBS)]:
            return "an index OUTSIDE the label (ring bond 8-9, counted on the SMILES as written) is not coloured once"
        own = doc([[{"smiles": "CC(C)(C)C(=O)OC1CCCCC1", "abbreviate": ["Xyz=*OC(=O)C(C)(C)C"]}]], "ab-own")
        if len(nick(own)) != 1 or read_back("ab-own") != [key("CC(C)(C)C(=O)OC1CCCCC1")]:
            return "a group given as Text=*SMILES is not drawn as a nickname that reads back"
    run("control: an unknown label, an absent group, a *, an index inside the label are refused (an index outside it, and a group given by hand, work)", t_abbr_refuse, True)

    def t_abbr_table():
        bad = []
        for text in ("OTBS", "TBS", "OBn", "Bn", "NHBoc", "Boc", "OPMB", "OAc", "Ac", "OTs", "Ts", "OMOM", "OTIPS",
                     "OPiv", "OBz", "OTr", "NHFmoc", "NHCbz", "Ph", "OMe", "CF3"):
            t, g, _w = MS.parse_abbrev(text)
            if g is None or Chem.MolFromSmiles(g) is None:
                bad.append(text)
        tbs = key(MS.expand_smiles("*C1CCCCC1", [MS.ABBREVIATIONS["OTBS"][0]]))
        if bad or tbs != key(TBS) or key(MS.expand_smiles("*C1CCCCC1", [MS.ABBREVIATIONS["OTES"][0]])) == key(TBS):
            return f"the one table lacks {bad}, or OTBS on cyclohexyl is not the silyl ether (control: OTES must differ)"
        if MS.parse_abbrev("OXyz")[1] is not None:
            return "control: an unregistered text has an expansion"
        old = doc([[{"smiles": "*OC1CCCCC1", "abbrev": ["TBS"]}]], "ab-old")
        if nick(old) or 'GenericNickname="TBS"' not in old:
            return "the v46 \"abbrev\" label of a * is no longer a plain generic label"
        rna = doc([[{"smiles": "*OC1CCCCC1", "abbrev": ["RNA"]}]], "ab-rna")
        if not nick(rna) or ">RNA</s>" not in rna or 'GenericNickname="R"' not in rna:
            return "non-chemical abbrev 'RNA' does not wrap unspecified group R as Nickname"
        acp = doc([[{"smiles": "*OC1CCCCC1", "abbrev": ["ACP"]}]], "ab-acp")
        if not nick(acp) or ">ACP</s>" not in acp or 'GenericNickname="R"' not in acp:
            return "non-chemical abbrev 'ACP' does not wrap unspecified group R as Nickname"
        bps = doc([[{"smiles": "*OC1CCCCC1", "abbrev": ["BPS"]}]], "ab-bps")
        if not nick(bps) or ">BPS</s>" not in bps or 'GenericNickname="R"' not in bps:
            return "element-collision abbrev 'BPS' does not wrap unspecified group R as Nickname"
    run("protecting groups are in mechanism_step's ONE table and expand to the right compound; \"abbrev\" on a * is unchanged (controls: OTES differs, OXyz unknown)", t_abbr_table, True)

    # ---- R19 colour by origin
    def t_origin():
        xml = doc([[{"smiles": CYOH, "origin": {"red": [0, 1, 2]}}]], "or")
        nodes = re.findall(r'<n\b[^>]*color="4"[^>]*>', xml)
        bonds = re.findall(r'<b\b[^>]*color="4"[^>]*>', xml)
        runs = re.findall(r'<s\b[^>]*color="4"[^>]*>OH?<', xml)
        if len(nodes) != 1 or len(bonds) != 2 or len(runs) != 1:
            return f"atoms 0-2 of cyclohexanol in red: {len(nodes)} labelled node(s), {len(bonds)} bond(s), {len(runs)} label run(s); want 1, 2, 1"
        sm = doc([[{"smiles": CYOH, "origin": {"red": "[OX2H]"}}]], "or-sm")
        if len(re.findall(r'<n\b[^>]*color="4"', sm)) != 1 or re.findall(r'<b\b[^>]*color="4"', sm):
            return "the SMARTS [OX2H] does not colour exactly the O label"
        if side("or")["origin_colours"][0]["atoms"] != [0, 1, 2]:
            return "the identity file does not say which atoms were coloured"
        plain = doc([[{"smiles": CYOH}]], "or-none")
        if re.search(r'<[nb]\b[^>]*\bcolor=', plain) or "origin_colours" in side("or-none"):
            return "control: without \"origin\" something is coloured"
        a = doc([[{"smiles": CYOH, "bond_colors": [[0, 1, "red"]]}]], "bc-list")
        b = doc([[{"smiles": CYOH, "bond_colors": {"0-1": "red"}}]], "bc-dict")
        if a != b or a.count('color="4"') != 1:
            return "bond_colors [[0, 1, \"red\"]] is not the same figure as {\"0-1\": \"red\"}"
    run("\"origin\" colours the label, the bonds between the named atoms and nothing else; [[i, j, colour]] bond colours (control: no origin, no colour)", t_origin, True)

    def t_origin_c():
        cases = {"SMARTS that matches nothing": {"red": "[Si]"}, "two colours on one atom": {"red": [0, 1], "blue": [1, 2]},
                 "index out of range": {"red": [0, 99]}, "not a SMARTS": {"red": "C(("}}
        ok = [k for k, v in cases.items() if refused([[{"smiles": CYOH, "origin": v}]], "or-ref") is None]
        if ok:
            return f"accepted: {ok}"
    run("control: an origin that hits nothing, two colours on one atom, a bad index are refused", t_origin_c, True)

    def t_origin_mcs():
        rows = [[{"smiles": CYOH}, {"arrow": True}, {"smiles": TBS}, {"plus": True}, {"smiles": ETHER}]]
        xml = doc(rows, "mcs", origin={"blue": CYOH, "green": "CCO"})
        sd = side("mcs")
        got = {(r["where"], r["colour"]): r["atoms"] for r in sd.get("origin_colours", [])}
        if got.get(("row 0 cell 0", "blue")) != list(range(7)) or got.get(("row 0 cell 2", "blue")) != list(range(7, 14)):
            return f"cyclohexanol is not followed into its silyl ether: {got}"
        if any(w == "row 0 cell 4" and c == "green" for w, c in got):
            return "CCO was laid on diethyl ether although it fits in two places"
        if not any("row 0 cell 4" in w and "2 places" in w for w in sd.get("origin_not_coloured", [])):
            return f"the ambiguous origin is not said: {sd.get('origin_not_coloured')}"
        nblue = len(re.findall(r'<b\b[^>]*color="8"', xml))
        if nblue != 14:
            return f"{nblue} blue bonds, want 14 (ring and C-O, in the alcohol and in its ether)"
        off = doc([[{"smiles": CYOH, "origin": False}]], "mcs-off", origin={"blue": CYOH})
        if re.search(r'<[nb]\b[^>]*\bcolor=', off):
            return "control: \"origin\": false on a cell does not keep the figure's origin off it"
    run("the figure's origin follows a building block by MCS; an ambiguous placement stays black and is said (control: \"origin\": false)", t_origin_mcs, True)

    def t_highlight():
        xml = doc([[{"smiles": "CC(C)=O", "highlight": {"yellow": "C=O"}}]], "hl")
        k = xml.count(f'{mod.HIGHLIGHT_ATTR}="5"')
        if k != 3 or re.search(r'<[nb]\b[^>]*\bcolor=', xml):
            return f"C=O highlighted: {k} highlight attribute(s) (want 2 atoms + 1 bond), or the ink colour changed"
        if mod.HIGHLIGHT_ATTR in doc([[{"smiles": "CC(C)=O"}]], "hl-none"):
            return "control: a highlight without the key"
    run("\"highlight\" marks atoms and bond beside the ink colour (control: none without the key)", t_highlight, True)

    # ---- R21 a structure on the arrow
    def frag_boxes(xml):
        out = []
        for m in re.finditer(r"<fragment\b.*?</fragment>", xml, re.S):
            pts = [(float(a), float(b)) for a, b in re.findall(r'<n\b[^>]*\bp="([-\d.]+) ([-\d.]+)"', m.group(0))]
            out.append((min(q[0] for q in pts), min(q[1] for q in pts), max(q[0] for q in pts), max(q[1] for q in pts)))
        return out

    def t_on_arrow():
        rows = step(above="TBSCl", above_smiles={"smiles": IMID, "number": "3"}, below_smiles="CN(C)C=O")
        xml = doc(rows, "on")
        sd = side("on")
        fb = frag_boxes(xml)
        ab = box4(arrows(xml)[0])
        shaft = (ab[1] + ab[3]) / 2
        if len(fb) != 4 or len(sd["identities"]) != 4 if "identities" in sd else len(fb) != 4:
            return f"{len(fb)} structures drawn, want 4"
        over = [b for b in fb if b[3] < shaft - 1 and ab[0] <= (b[0] + b[2]) / 2 <= ab[2] and b[2] - b[0] < ab[2] - ab[0]]
        under = [b for b in fb if b[1] > shaft + 1 and ab[0] <= (b[0] + b[2]) / 2 <= ab[2] and b[2] - b[0] < ab[2] - ab[0]]
        if len(over) != 1 or len(under) != 1:
            return f"{len(over)} structure(s) over and {len(under)} under the shaft, within its length; want 1 and 1"
        txt = re.search(r'<t p="[-\d.]+ ([-\d.]+)"[^>]*>(?:<s[^>]*>)TBSCl', xml)
        num = re.search(r'<t p="[-\d.]+ ([-\d.]+)"[^>]*><s[^>]*face="1"[^>]*>3<', xml)
        if not txt or not num or not (over[0][3] < float(num.group(1)) < float(txt.group(1)) < shaft):
            return "over the shaft the order is not: structure, its number, the text, the shaft"
        if abs((over[0][0] + over[0][2]) / 2 - (ab[0] + ab[2]) / 2) > 8.0:      # centred by its ink (NH label), read by its atoms
            return "the structure is not centred on the arrow"
        keys = [e["inchikey"] for e in sd["compound_numbers"]]
        if key(IMID) not in keys:
            return "the reagent's number is not in the ledger with its key"
        top = min(float(v) for v in re.findall(r'\bp="[-\d.]+ ([-\d.]+)"', xml))
        if top < 28.8 - 0.01:
            return f"the structure over the arrow starts {top:.1f} pt from the page top"
    run("a reagent structure over / under an arrow: gated, numbered, centred, outside the text, inside the page", t_on_arrow)

    def t_on_arrow_c():
        msgs = {"a *": refused(step(above_smiles="*c1ccccc1"), "on-star"),
                "an undefined stereocentre": refused(step(above_smiles="CC(O)C(N)C(=O)O"), "on-st"),
                "an unknown key": refused(step(above_smiles={"smiles": IMID, "caption": "x"}), "on-key"),
                "a number used for another structure": refused(
                    [[{"smiles": CYOH, "number": "3"}, {"arrow": True, "above_smiles": {"smiles": IMID, "number": "3"}},
                      {"smiles": TBS}]], "on-num")}
        ok = [k for k, m in msgs.items() if m is None]
        if ok:
            return f"accepted: {ok}"
        if len(frag_boxes(doc(step(above="TBSCl"), "on-none"))) != 2:
            return "control: an arrow without the key draws a third structure"
    run("control: on an arrow a *, an undefined stereocentre, an unknown key and a reused number are refused", t_on_arrow_c, True)

    # ---- R22 frames, brackets, position numbers
    def margins(xml, extra=()):
        pg = re.search(r'<page\b[^>]*?BoundingBox="([-\d.]+) ([-\d.]+) ([-\d.]+) ([-\d.]+)"[^>]*>', xml)
        e = mod._declared_extent([xml[pg.end():xml.rindex("</page>")]])
        px0, py0, px1, py1 = (float(v) for v in pg.groups())
        ex = max([e[2]] + [q[0] for q in extra])
        ey = max([e[3]] + [q[1] for q in extra])
        return (e[0], e[1], px1 - ex, py1 - ey, px0, py0)

    def t_frame():
        xml = doc(step(above="PCC"), "fr", boxes=[{"cells": ["a", "ar", "b"]}])
        g = re.findall(r'<graphic\b[^>]*GraphicType="Rectangle"[^>]*>', xml)
        if len(g) != 1 or 'RectangleType="RoundEdge Shadow"' not in g[0] or 'ShadowSize="400"' not in g[0]:
            return f"the frame is written {g}"
        fx0, fy0, fx1, fy1 = box4(g[0])
        inside = [b for b in frag_boxes(xml) if fx0 < b[0] and fy0 < b[1] and b[2] < fx1 and b[3] < fy1]
        ab = box4(arrows(xml)[0])
        if len(inside) != 2 or not (fx0 < ab[0] and ab[2] < fx1):
            return "the frame does not hold both structures and the arrow"
        m = margins(xml, [(fx1 + mod.FRAME_SHADOW_PT, fy1 + mod.FRAME_SHADOW_PT)])
        if min(m[:4]) < 28.8 - 0.01 or abs(m[4]) > 0.01 or abs(m[5]) > 0.01:
            return f"with the frame and its shadow the margins are {[round(v, 2) for v in m[:4]]}; the rule is >= 28.8 pt"
        t_frame.m = m
        with mock.patch.object(mod, "frame_obj", lambda *a, **k: (mod.__dict__["_frame_obj_real"](*a, **k)[0], [])):
            x2 = doc(step(above="PCC"), "fr-ctl", boxes=[{"cells": ["a", "ar", "b"]}])
        g2 = box4(re.search(r'<graphic\b[^>]*GraphicType="Rectangle"[^>]*>', x2).group(0))
        m2 = margins(x2, [(g2[2] + mod.FRAME_SHADOW_PT, g2[3] + mod.FRAME_SHADOW_PT)])
        if min(m2[:4]) >= 28.8 - 0.01:
            return "control: with the shadow left out of the page measurement the ruler still reads >= 28.8 pt"
        plain = doc(step(), "fr-plain", boxes=[{"cells": ["a"], "round": False, "shadow": False, "color": "red"}])
        gp = re.search(r'<graphic\b[^>]*GraphicType="Rectangle"[^>]*>', plain).group(0)
        if 'RectangleType="Plain"' not in gp or "ShadowSize" in gp or "CornerRadius" in gp or 'color="4"' not in gp:
            return f"a plain red frame is written {gp}"
    mod.__dict__["_frame_obj_real"] = mod.frame_obj
    run("a frame round two structures and their arrow is ChemDraw's rectangle; with its shadow every margin >= 28.8 pt (control: shadow not measured)", t_frame, True)
    mod.__dict__.pop("_frame_obj_real", None)

    def t_bracket():
        xml = doc(step(), "bk", brackets=[{"cells": ["b"], "sup": "‡"}, {"cells": ["a"], "kind": "round", "sub": "n"}])
        g = re.findall(r'<graphic\b[^>]*GraphicType="Bracket"[^>]*>', xml)
        if len(g) != 2 or 'BracketType="SquarePair"' not in g[0] or 'BracketType="RoundPair"' not in g[1]:
            return f"the brackets are written {g}"
        fb = frag_boxes(xml)
        for gx in g:
            b = box4(gx)
            if sum(1 for f in fb if b[0] < f[0] and b[1] < f[1] and f[2] < b[2] and f[3] < b[3]) != 1:
                return "a bracket pair does not hold exactly its one structure"
        b0 = box4(g[0])
        dag = re.search(r'<t p="([-\d.]+) ([-\d.]+)"[^>]*Justification="Left"[^>]*><s[^>]*>‡<', xml)
        sub = re.search(r'<t p="([-\d.]+) ([-\d.]+)"[^>]*Justification="Left"[^>]*><s[^>]*>n<', xml)
        if not dag or not sub or float(dag.group(1)) < b0[2] or float(dag.group(2)) > (b0[1] + b0[3]) / 2 \
                or float(sub.group(2)) < (box4(g[1])[1] + box4(g[1])[3]) / 2:
            return "the double dagger is not at the upper right of its bracket, or the n not at the lower right of its"
        m = margins(xml)
        if min(m[:4]) < 28.8 - 0.01:
            return f"with brackets the margins are {[round(v, 2) for v in m[:4]]}"
        t_bracket.m = m
    run("brackets (square with a double dagger, round with n) are ChemDraw bracket graphics round their cell, inside the margin", t_bracket)

    def t_frame_c():
        msgs = {"an id no cell has": refused(step(), "fr-id", boxes=[{"cells": ["zz"]}]),
                "no cells": refused(step(), "fr-no", boxes=[{"cells": []}]),
                "an unknown key of a box": refused(step(), "fr-key", boxes=[{"cells": ["a"], "dash": True}]),
                "an unknown bracket kind": refused(step(), "bk-kind", brackets=[{"cells": ["a"], "kind": "angle"}]),
                "an unknown key of a bracket": refused(step(), "bk-key", brackets=[{"cells": ["a"], "n": 3}])}
        ok = [k for k, m in msgs.items() if m is None]
        if ok:
            return f"accepted: {ok}"
        if "<graphic" in doc(step(), "fr-none").replace('GraphicType="Symbol"', ""):
            pass
        if re.search(r'GraphicType="(Rectangle|Bracket)"', doc(step(), "fr-none")):
            return "control: a figure without boxes / brackets has one"
        bad = mod.spec_problems(step(), None, top={"rows": [], "boxes": [{"cells": ["a"], "dash": True}], "frame": 1})
        if sorted(k for _w, k, _y in bad) != ["dash", "frame"]:
            return f"the command line's key check lists {bad}"
    run("control: a frame or bracket round an unknown id, with an unknown key or kind, is refused; none is drawn unasked", t_frame_c, True)

    def t_locant():
        xml = doc([[{"smiles": CYOH, "locants": {"1": "1", "4": "4'"}}]], "loc")
        ts = re.findall(r'<t p="([-\d.]+) ([-\d.]+)"[^>]*><s[^>]*size="7" face="1" color="10">([^<]*)<', xml)
        if sorted(t[2] for t in ts) != ["1", "4'"]:
            return f"position numbers written: {ts}"
        atoms = [(float(a), float(b)) for a, b in re.findall(r'<n\b[^>]*\bp="([-\d.]+) ([-\d.]+)"', xml)]
        for x, y, _t in ts:
            dmin = min(math.dist((float(x), float(y) - 0.36 * 7), q) for q in atoms)
            if dmin < 0.75 * BL:
                return f"a position number is {dmin:.1f} pt from an atom (want >= {0.75 * BL:.1f})"
        if refused([[{"smiles": TBS, "abbreviate": ["OTBS"], "locants": {"4": "x"}}]], "loc-in") is None \
                or refused([[{"smiles": CYOH, "locants": {"40": "x"}}]], "loc-out") is None:
            return "control: a position number on an atom inside a label, or on no atom, was accepted"
        p = mod.locant_point((0.0, 0.0), [(10.0, 0.0), (-5.0, 8.66)], False)
        if p[1] >= 0 or abs(math.dist(p, (0, 0)) - 0.8 * BL) > 1e-6:
            return f"with bonds to the right and lower left the number is put at {p}, not above"
    run("position numbers: small bold grey, 0.8 bond lengths out where the atom has no bond (control: inside a label / no atom refused)", t_locant, True)

    # ---- R12-gap (found in the ChemDraw round, 2026-12-13): under print75 + synthesis an arrow's tail was 4.3 pt
    # INSIDE the Br label of the structure before it in the file ChemDraw saved. What the composer writes is
    # checked here, with the label FACING the arrow on both sides (bromocyclohexane's Br at its right, then
    # cyclohexanol's OH at its left): from the label's ink -- taken as ChemDraw draws it, 0.47 em a letter, the
    # first letter centred on the atom (its own box of "Br" at 7 pt: 1.8 pt before the atom, 4.8 after) -- to
    # the arrow there is at least the spacing's 1.05 bond lengths, each side, under every preset.
    # (The 4.3 pt came after this: ChemDraw's Clean Up turned bromobenzene half a turn about its ring -- Br
    # from the far side to the arrow side, the structure's box one bond length nearer; see the v47 notes.)
    def gaps(xml, size):
        fr = re.findall(r"<fragment\b.*?</fragment>", xml, re.S)
        def reach(f, sign):
            best = None
            for m in re.finditer(r'<n\b([^>]*?)(/>|>(.*?)</n>)', f, re.S):
                x = float(re.search(r'\bp="([-\d.]+) ', m.group(1)).group(1))
                txt = "".join(re.findall(r"<s\b[^>]*>([^<]*)</s>", m.group(3) or ""))
                x += sign * ((0.47 * len(txt) - 0.26) * size if txt else 0.0)
                best = x if best is None else (max(best, x) if sign > 0 else min(best, x))
            return best
        a = re.search(r'<arrow\b[^>]*Head3D="([-\d.]+)[^"]*" Tail3D="([-\d.]+)', xml)
        return float(a.group(2)) - reach(fr[0], 1.0), reach(fr[1], -1.0) - float(a.group(1)), fr

    def t_gap():
        rows = [[{"smiles": "C1CCCCC1Br"}, {"arrow": True, "above": "Pd(PPh_{3})_{4}, K_{2}CO_{3}", "below": "16 h"},
                 {"smiles": CYOH}]]
        got = {}
        for tag, preset in (("p75", "print75"), ("acs", None), ("slide", "slide")):
            P = acs1996.preset(preset)
            gl, gr, fr = gaps(doc(rows, "gap-" + tag, preset=preset, spacing="synthesis", series=False), P.FONT_SIZE_PT)
            if ">Br<" not in fr[0] or ">OH<" not in fr[1]:
                return "fixture: the two structures are not bromocyclohexane and cyclohexanol in that order"
            xs0 = [float(v) for v in re.findall(r'<n\b[^>]*\bp="([-\d.]+) ', fr[0])]
            br = float(re.search(r'<n\b[^>]*\bp="([-\d.]+) [^>]*>\s*<t\b[^>]*>\s*<s\b[^>]*>Br<', fr[0]).group(1))
            if br < max(xs0) - 0.01:
                return "fixture: the Br is not the atom nearest the arrow, so the check would prove nothing"
            need = 1.05 * P.FIXED_LENGTH_PT
            got[tag] = (gl, gr, need)
            if gl < need - 0.01 or gr < need - 0.01:
                return f"{tag}: from label ink to the arrow {gl:.2f} pt before / {gr:.2f} pt after it; the spacing's minimum is {need:.2f}"
        t_gap.m = got
        real = mod.SPACINGS["synthesis"]
        with mock.patch.dict(mod.SPACINGS, {"synthesis": dict(real, label_room=False)}):
            gl, gr, _fr = gaps(doc(rows, "gap-ctl", preset="print75", spacing="synthesis", series=False), 7.0)
        if gl >= 1.05 * 10.8 - 0.01 and gr >= 1.05 * 10.8 - 0.01:
            return "control: measured from the atom centres (no label room) the ruler still reads >= the minimum"
    run("synthesis spacing: label ink to arrow >= 1.05 bond lengths on BOTH sides, labels facing the arrow, print75 / ACS / slide (control: without label room it is not)", t_gap, True)
    return n, fails, ctl, {"frame": getattr(t_frame, "m", None), "bracket": getattr(t_bracket, "m", None),
                           "gap": getattr(t_gap, "m", None)}


def selftest():
    _reexec_with_rdkit()
    fails, n, n_controls = [], 0, 5
    import shutil
    d = tempfile.mkdtemp()
    # v47: the checks compose ~130 figures of the same dozen compounds, and every structure is one Indigo
    # subprocess (measured: 229 calls, 0.54 s each, 123 of 132 s -- over the pre-commit guard's 120 s). The SAME
    # request (same arguments) is answered from memory for the length of this selftest only; a first request
    # always runs the real build. Nothing outside selftest() is touched.
    import chemdraw_render as _CR
    _real_indigo, _indigo_memo = _CR._indigo_build, {}

    def _indigo_once(args, dst, tmp, tag):
        k = tuple(args)
        if k not in _indigo_memo:
            ok, err = _real_indigo(args, dst, tmp, tag)
            _indigo_memo[k] = (ok, err, open(dst, encoding="utf-8").read() if ok else None)
            return ok, err
        ok, err, text = _indigo_memo[k]
        if ok:
            with open(dst, "w", encoding="utf-8") as fh:
                fh.write(text)
        return ok, err
    _CR._indigo_build = _indigo_once
    try:
        out = os.path.join(d, "s.cdxml")
        n += 1
        ids = compose([[{"smiles": "C[C@@H]1C[C@@H](C(=O)O)N1", "caption": "A"},
                        {"arrow": True, "above": "Enz", "below": "-X"},
                        {"smiles": "C1CCCCC1", "caption": "B"}]], out, verbose=False)
        s = open(out).read()
        # v45: **bold** in a caption or arrow label is ChemDraw's bold face (1), the markers gone
        n += 1
        ob = os.path.join(d, "bold.cdxml")
        compose([[{"smiles": "CCO", "caption": "**12**"}, {"arrow": True, "above": "**TolI**"}, {"smiles": "CC=O"}]], ob, verbose=False)
        tb = open(ob).read()
        if 'face="1"' not in tb or "**" in tb or ">12<" not in tb:
            fails.append("bold: **12** / **TolI** did not become bold runs")
        if len(ids) != 2:
            fails.append(f"1: {len(ids)} identities, expected 2")
        n += 1
        if s.count("<fragment") != 2:
            fails.append(f"2: {s.count('<fragment')} fragments, expected 2")
        n += 1
        if "<arrow" not in s:
            fails.append("3: no arrow emitted")
        n += 1
        if f'BondLength="{A.FIXED_LENGTH_PT:.2f}"' not in s:
            fails.append("4: document BondLength is not the ACS value")
        n += 1
        if f'MarginWidth="{A.MARGIN_WIDTH_PT:.2f}"' not in s:
            fails.append("5: MarginWidth not written (ChemDraw would leave it at 2, not 1.6)")
        # v45b: no DrawingSpace on the page -- the capital-P "Poster" written through v45 is ignored by ChemDraw
        n += 1
        pg5 = re.search(r"<page\b[^>]*>", s)
        if not pg5 or "DrawingSpace=" in pg5.group(0):
            fails.append(f"5b: the page declares a DrawingSpace ChemDraw does not use: {pg5.group(0) if pg5 else None}")
        # ids must not collide across fragments
        n += 1
        allids = re.findall(r'<n\s+id="(\d+)"', s)
        if len(allids) != len(set(allids)):
            fails.append("6: duplicate node ids across fragments")
        # MUTATION CONTROL: an undefined stereocentre must stop the whole compose
        n += 1
        code = ("import sys; sys.path.insert(0, %r)\n"
                "import cdxml_scheme\n"
                "cdxml_scheme.compose([[{'smiles':'CC(O)C(N)C(=O)O'}]], %r, verbose=False)\n"
                % (os.path.dirname(os.path.abspath(__file__)), os.path.join(d, "x.cdxml")))
        p = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
        if p.returncode == 0:
            fails.append("7: a scheme with an undefined stereocentre was composed anyway")
        # ---- matrix mode (v16): columns must line up, blank must only hold a slot ----
        # The two first-column labels differ in width ON PURPOSE: with matrix=False the second
        # column is then bound to be offset, with matrix=True it must still line up.
        rows_m = [[{"label": "A"},         {"smiles": "C1CC1"}, {"blank": True}],
                  [{"label": "BBBBBBBB"},  {"smiles": "C1CC1"}, {"smiles": "C1COC1"}]]
        pm = os.path.join(d, "mx.cdxml")
        compose([[dict(c) for c in r] for r in rows_m], pm, verbose=False, matrix=True)
        cm = _frag_x_centres(pm)
        pp = os.path.join(d, "pk.cdxml")
        compose([[dict(c) for c in r] for r in rows_m], pp, verbose=False, matrix=False)
        cp = _frag_x_centres(pp)
        n += 1
        if not (len(cm) == 3 and abs(cm[0] - cm[1]) < 0.01):
            fails.append(f"8: matrix=True did not align the second column (centres={cm})")
        n += 1
        # MUTATION CONTROL: with matrix off, the same spec must come out offset -- otherwise the
        # check above proves nothing.
        if not (len(cp) == 3 and abs(cp[0] - cp[1]) > 1.0):
            fails.append(f"9: mutation control -- matrix=False aligned too, so the column check "
                         f"is vacuous (centres={cp})")
        n += 1
        if len(cm) != 3:
            fails.append(f"10: blank must hold a slot without drawing: {len(cm)} fragments, expected 3")
        n += 1
        # Without this one, "same column is aligned" above is satisfiable by EVERYTHING COLLAPSING
        # ONTO x=0 -- measured 2026-10-15: short-circuit the centring line (matrix mode also stops
        # advancing x) and all three fragments land on 0 while the suite stays green. A judgement
        # that only asserts equality needs a partner that asserts the inequality.
        if not (len(cm) == 3 and abs(cm[2] - cm[1]) > BOND_PT):
            fails.append(f"11: matrix columns are not separated (col 3 should sit >1 BondLength "
                         f"right of col 2) (centres={cm})")
        # ---- radial mode (v17): anchored to the named atom, steered by angle, drawn diagonally ----
        # A and B share an angle and differ in atom (tests the anchor); A and C share an atom and
        # differ in angle (tests the direction).
        # The first version gave A and B DIFFERENT angles, and so "anchor everything to atom 0"
        # passed: a tail is `atom + gap x (cos, sin)`, and two gap offsets 160 degrees apart pull
        # the tails ~17 pt apart on their own. The judgement was measuring the gap, not the anchor,
        # and the suite stayed green under sabotage (measured 2026-10-15).
        rr = [[{"smiles": "CSCC", "name": "probe",
                "radial": [{"from_atom": 0, "angle": -120, "length_bl": 2.0, "label": "A"},
                           {"from_atom": 3, "angle": -120, "length_bl": 2.0, "label": "B"},
                           {"from_atom": 0, "angle": 40, "length_bl": 2.0, "label": "C"}]}]]
        pr = os.path.join(d, "rad.cdxml")
        compose([[dict(c) for c in r] for r in rr], pr, verbose=False)
        tails = _arrow_tails(pr)
        n += 1
        if len(tails) != 3:
            fails.append(f"12: radial should draw 3 arrows, got {len(tails)}")
        n += 1
        # A vs B: SAME angle, different atom -- the tails then differ only by atom position.
        # This is what catches "every spoke anchored to the same atom".
        if not (len(tails) == 3 and math.dist(tails[0][:2], tails[1][:2]) > BOND_PT):
            fails.append(f"13: two spokes with the same angle but different from_atom did not "
                         f"separate (both may be anchored to one atom) tails={tails}")
        n += 1
        # Diagonal: tail and head must differ in y. This catches a fall back to arrow_obj.
        if not (len(tails) == 3 and all(abs(t[1] - t[3]) > 0.5 for t in tails)):
            fails.append(f"14: radial arrows are horizontal (tail/head share y) tails={tails}")
        n += 1
        # A vs C: same atom, DIFFERENT angle -- the heads must separate. Catches `angle` ignored.
        if not (len(tails) == 3 and math.dist(tails[0][2:], tails[2][2:]) > BOND_PT):
            fails.append(f"15: two spokes with the same atom but different angle did not separate "
                         f"at the head (angle may be ignored) tails={tails}")
        # Multi-line radial label must split into separate <t> lines and clear the arrow tip.
        pmr = os.path.join(d, "rad_ml.cdxml")
        compose([[{"smiles": "c1ccccc1",
                   "radial": [{"from_atom": 0, "angle": -45, "length_bl": 1.4,
                               "label": "Metabolic\nsoft-spot"}]}]], pmr, verbose=False)
        rml = open(pmr, encoding="utf-8").read()
        t_boxes = [[float(v) for v in m.group(1).split()]
                   for m in re.finditer(r'<t\b[^>]*\bBoundingBox="([^"]+)"', rml)]
        ml_tails = _arrow_tails(pmr)
        n += 1
        if len(t_boxes) != 2 or len(ml_tails) != 1:
            fails.append(f"15b: multi-line radial should emit 2 <t> lines and 1 arrow, "
                         f"got {len(t_boxes)} <t> and {len(ml_tails)} arrows")
        else:
            ax0, ay0, ax1, ay1 = ml_tails[0]
            if any(not (b[2] < min(ax0, ax1) or b[0] > max(ax0, ax1)
                        or b[3] < min(ay0, ay1) or b[1] > max(ay0, ay1)) for b in t_boxes):
                fails.append(f"15b: multi-line radial label box overlaps arrow {ml_tails[0]}: {t_boxes}")
        # ---- identity sidecar (v18): the artefact the docstring promises must actually exist ----
        sp = os.path.join(d, "sc.cdxml")
        side = os.path.splitext(sp)[0] + ".identity.json"
        if os.path.exists(side):
            os.remove(side)          # never let a leftover satisfy "the file is there"
        probe = ["C[C@@H](O)CC", "C1CC1"]
        compose([[{"smiles": probe[0], "caption": "P"},
                  {"smiles": probe[1], "caption": "Q"}]], sp, verbose=False)
        n += 1
        exists = os.path.exists(side)
        if not exists:
            fails.append("16: compose wrote no .identity.json -- the docstring promises one")
        sdoc = json.load(open(side, encoding="utf-8")) if exists else {"compounds": []}
        n += 1
        if len(sdoc.get("compounds", [])) != len(probe):
            fails.append(f"17: sidecar lists {len(sdoc.get('compounds', []))} compounds, "
                         f"expected {len(probe)}")
        n += 1
        # 🔴 "the file exists" is satisfiable by a stale file, so the keys are RECOMPUTED here by a
        # different route (RDKit directly) and compared -- the sidecar has to agree with chemistry,
        # not merely be present.
        from rdkit import Chem
        want = {Chem.MolToInchiKey(Chem.MolFromSmiles(x)) for x in probe}
        got = {c.get("inchikey") for c in sdoc.get("compounds", [])}
        if got != want:
            fails.append(f"18: sidecar InChIKeys {sorted(got)} != independently recomputed {sorted(want)}")
        # ---- layout knobs reach compose THROUGH THE SPEC (v19) ----
        # Tested through the CLI on purpose: the parameters already worked, what was missing was the
        # spec -> compose wiring, and a function-level check would have passed all along.
        here = os.path.dirname(os.path.abspath(__file__))
        rows_g = [[{"smiles": "C1CC1", "caption": "a"}], [{"smiles": "C1CC1", "caption": "b"}]]
        spans = {}
        for tag, extra in (("wide", {}), ("tight", {"row_gap_bl": 0.5})):
            sf = os.path.join(d, f"g-{tag}.json")
            of = os.path.join(d, f"g-{tag}.cdxml")
            json.dump(dict({"rows": rows_g, "matrix": True}, **extra), open(sf, "w"))
            subprocess.run([sys.executable, os.path.join(here, "cdxml_scheme.py"),
                            "--spec", sf, "--out", of], capture_output=True, text=True)
            ys = [float(m.group(1)) for m in
                  re.finditer(r'\bp="[-\d.]+\s+([-\d.]+)"', open(of, encoding="utf-8").read())]
            spans[tag] = (max(ys) - min(ys)) if ys else 0.0
        n += 1
        if not (spans["tight"] > 0 and spans["wide"] > spans["tight"] + BOND_PT):
            fails.append(f"19: row_gap_bl in the spec did not tighten the layout "
                         f"(wide {spans['wide']:.1f} vs tight {spans['tight']:.1f} pt)")
        # ---- a LIFTED fragment is MEASURED, never read off the header (R1, v20) ----
        # Driven through parse_fragment, because that is where both defects lived. The fixtures are
        # normalize_bond_length's synthetic ones, so there is exactly ONE copy of them. The case
        # numbers come from the live `n` on purpose: two windows were editing this suite the day
        # these were written, and a hardcoded number is a merge conflict waiting to happen.
        honest, _kl, _bl0, _bl1 = nbl.normalize(nbl.FIXTURE_NESTED)
        pn = os.path.join(d, "lifted-nested.cdxml")
        open(pn, "w", encoding="utf-8").write(nbl.FIXTURE_HDR + honest + nbl.FIXTURE_FTR)
        frag_l, bl_l = parse_fragment(pn)
        n += 1
        own = len(nbl.bond_lengths(nbl.strip_nested_fragments(frag_l)))
        if own != 5:
            fails.append(f"{n}: parse_fragment returned {own} of the fragment's 5 own bonds -- the "
                         f"non-greedy regex stopped at the nested condensed label")
        n += 1
        if abs(bl_l - BOND_PT) > 0.05:
            fails.append(f"{n}: a fragment drawn at {BOND_PT} pt was reported as {bl_l:.3f} pt")
        n += 1
        # MUTATION CONTROL: a fragment DRAWN oversize under a header that declares the target must
        # stop the compose, and must name the tool that fixes it. This is the figure that shipped.
        po = os.path.join(d, "lifted-oversize.cdxml")
        open(po, "w", encoding="utf-8").write(nbl.FIXTURE_HDR + nbl.FIXTURE_OFF + nbl.FIXTURE_FTR)
        code_l = ("import sys; sys.path.insert(0, %r)\n"
                  "import cdxml_scheme; cdxml_scheme.parse_fragment(%r)\n"
                  % (os.path.dirname(os.path.abspath(__file__)), po))
        pl = subprocess.run([sys.executable, "-c", code_l], capture_output=True, text=True)
        if pl.returncode == 0:
            fails.append(f"{n}: a fragment drawn at 17.14 pt under a BondLength=\"14.40\" header "
                         f"was composed anyway")
        elif "normalize_bond_length" not in (pl.stdout + pl.stderr):
            fails.append(f"{n}: refused, but without naming the fix: "
                         f"{(pl.stdout + pl.stderr)[-140:]}")
        # ---- v26: the composed drawing starts ON the page ----
        n += 1
        pr = os.path.join(d, "radial-page.cdxml")
        compose([[{"smiles": "CCCCO", "caption": "R",
                   "radial": [{"from_atom": 0, "angle": -150, "length_bl": 4.0, "label": "far left"},
                              {"from_atom": 0, "angle": -100, "length_bl": 4.0, "label": "up"}]}]],
                pr, verbose=False)
        rs = open(pr).read()
        body_r = rs[rs.index("<page"):]
        body_r = body_r[body_r.index(">") + 1:]
        ext_r = _declared_extent([body_r])
        if ext_r[0] < 0 or ext_r[1] < 0:
            fails.append(f"{n}: a composed radial figure still has negative coordinates: {ext_r}")
        n += 1
        # the declared top-left sits exactly at the 2 BL margin (the drawing fits, so no centring)
        if not (abs(ext_r[0] - BOND_PT * 2) < 0.01 and abs(ext_r[1] - BOND_PT * 2) < 0.01):
            fails.append(f"{n}: the declared top-left is not at the 2 BL margin: {ext_r[:2]}")
        n += 1
        wide = ['<t p="0 0" BoundingBox="0 0 700 10"><s>x</s></t>']
        wb, wi = place_on_page(wide)
        we = _declared_extent(wb)
        # v43: NOT centred any more. The left margin is the margin; the overflow is said, in points.
        if (not any("TOO WIDE FOR THE PAGE" in w and "runs 133.8 pt past" in w for w in wi["warnings"])
                or abs(we[0] - BOND_PT * 2) > 0.01 or we[0] < 0):
            fails.append(f"{n}: a 700 pt drawing: want left = margin and the overflow reported; got {we} {wi}")
        # v42 -> v43 (author rule 2026-12-08: never draw at the edge). A 580 pt drawing fits A4 only with
        # 7.5 pt each side: v42 centred it and warned, v43 keeps the left margin and says it does not fit.
        n += 1
        eb, ei = place_on_page(['<t p="0 0" BoundingBox="0 0 580 10"><s>x</s></t>'])
        edge = ei["warnings"]
        roomy = place_on_page(['<t p="0 0" BoundingBox="0 0 300 10"><s>x</s></t>'])[1]["warnings"]
        if (not any("TOO WIDE FOR THE PAGE" in w and "runs 13.8 pt past" in w for w in edge) or roomy
                or abs(_declared_extent(eb)[0] - BOND_PT * 2) > 0.01):
            fails.append(f"{n}: 580 pt wide -> {edge} at x = {_declared_extent(eb)[0]}; 300 pt wide -> {roomy}")
        n += 1
        z = _translate('<arrow Head3D="1 2 0" Tail3D="3 4 0" BoundingBox="1 2 3 4"/>', 10, 20)
        if 'Head3D="11.0000 22.0000 0"' not in z or 'Tail3D="13.0000 24.0000 0"' not in z:
            fails.append(f"{n}: a 3D point was not moved in x/y only: {z}")
        n += 1
        # ---- v43 --------------------------------------------------------------------------------
        # reaction arrows carry ChemDraw's own filled head (centre 0.875 x head, width 0.25 x head)
        n += 1
        a43 = arrow_obj(0, 0, 50, 1)
        if ('ArrowheadType="Solid"' not in a43 or 'HeadSize="1000"' not in a43 or 'ArrowheadCenterSize="875"' not in a43
                or 'ArrowheadWidth="250"' not in a43 or 'ArrowheadCenterSize="875"' not in arrow_xy(0, 0, 9, 9, 2)):
            fails.append(f"{n}: the arrow is not ChemDraw's solid head: {a43}")
        # MUTATION CONTROL for the above: the v42 numbers are a hollow head, and this test tells them apart
        n += 1
        if HEAD_CENTER / HEAD_SIZE < 0.5 or abs(HEAD_WIDTH / HEAD_SIZE - 0.25) > 0.01:
            fails.append(f"{n}: head proportions {HEAD_CENTER}/{HEAD_SIZE}, {HEAD_WIDTH}/{HEAD_SIZE} are not a filled head")
        # a "+" cell, an arrow no shorter than its text, a cell no narrower than its caption, one caption line
        n += 1
        p43 = os.path.join(d, "v43.cdxml")
        longtxt = "a reagent line much longer than four bonds"
        compose([[{"smiles": "CCO", "caption": "a caption far wider than ethanol itself"}, {"plus": True},
                  {"smiles": "CC(C)(C)c1ccccc1", "caption": "B"},
                  {"arrow": True, "above": longtxt, "below": "H_{2}O"}, {"smiles": "CC=O"}]], p43, verbose=False)
        t43 = open(p43).read()
        ar = _arrow_tails(p43)
        caps = re.findall(r'<t p="([-\d.]+) ([-\d.]+)"[^>]*>(?:<s[^>]*>[^<]*</s>)*<s[^>]*>(a caption far wider|B)', t43)
        if ">+</s>" not in t43 or len(ar) != 1 or (ar[0][2] - ar[0][0]) < _text_w(longtxt):
            fails.append(f"{n}: plus cell missing or the arrow ({ar}) is shorter than its text ({_text_w(longtxt):.0f} pt)")
        n += 1
        if len(caps) != 2 or abs(float(caps[0][1]) - float(caps[1][1])) > 0.01:
            fails.append(f"{n}: the two captions of one row are not on one line: {caps}")
        n += 1
        if 'face="32"' not in t43[t43.index("H</s>") - 200:t43.index("H</s>") + 200] and ">2</s>" not in t43:
            fails.append(f"{n}: markup in an arrow's below-text was not typeset (H_{{2}}O)")
        n += 1
        b43 = text_obj(100, 50, [("x" * 46, 0)], FONT_ID)
        bw = [float(v) for v in re.search(r'BoundingBox="([^"]*)"', b43).group(1).split()]
        if not (200 < bw[2] - bw[0] < 300) or int(re.search(r'WrapWidth="(\d+)"', b43).group(1)) < 40000:
            fails.append(f"{n}: a 46-character caption got a {bw[2] - bw[0]:.0f} pt box (v42: 483) / wrap {b43[:120]}")
        # MUTATION CONTROL: without placement the radial fixture really does leave the page
        from unittest import mock
        with mock.patch(__name__ + ".place_on_page", lambda b, margin=None: (b, {"dx": 0, "dy": 0, "warnings": []})):
            pr0 = os.path.join(d, "radial-raw.cdxml")
            compose([[{"smiles": "CCCCO", "caption": "R",
                       "radial": [{"from_atom": 0, "angle": -150, "length_bl": 4.0, "label": "far left"},
                                  {"from_atom": 0, "angle": -100, "length_bl": 4.0, "label": "up"}]}]],
                    pr0, verbose=False)
        r0 = open(pr0).read()
        b0 = r0[r0.index("<page"):]
        b0 = b0[b0.index(">") + 1:]
        e0 = _declared_extent([b0])
        if not (e0[0] < 0 or e0[1] < 0):
            fails.append(f"{n}: the radial fixture never leaves the page unplaced ({e0}), so the "
                         "negative-coordinate case proves nothing")
        # runs_from_markup: 解析本体
        n += 1
        if runs_from_markup("S-CH_{3}") != [("S-CH", 0), ("3", 32)]:
            fails.append(f"{n}: _{{}} 未解析成下标 run: {runs_from_markup('S-CH_{3}')}")
        n += 1
        if runs_from_markup("Cu^{2+} aq") != [("Cu", 0), ("2+", 64), (" aq", 0)]:
            fails.append(f"{n}: ^{{}} 未解析成上标 run: {runs_from_markup('Cu^{2+} aq')}")
        # 阴性对照：没有标记的串必须逐字不变（向后兼容）
        n += 1
        if runs_from_markup("heterolytic at S-C5'") != [("heterolytic at S-C5'", 0)]:
            fails.append(f"{n}: 无标记串被改写了，向后兼容破了")
        n += 1
        if runs_from_markup("a_b^c") != [("a_b^c", 0)]:
            fails.append(f"{n}: 裸 _ 与 ^（无花括号）不该被当成标记")
        # 端到端：下标真的以 face=32 出现在 CDXML 里，且 Unicode 下标字符不会
        n += 1
        o2 = os.path.join(d, "m.cdxml")
        compose([[{"label": "S-CH_{3}"}, {"smiles": "C1CC1", "caption": "x_{2}"}]], o2, verbose=False)
        t2 = open(o2).read()
        if 'face="32"' not in t2:
            fails.append(f"{n}: 端到端：CDXML 里没有 face=\"32\" 的 run")
        n += 1
        o3 = os.path.join(d, "u.cdxml")
        compose([[{"label": "S-CH\u2083"}, {"smiles": "C1CC1", "caption": "y"}]], o3, verbose=False)
        if 'face="32"' in open(o3).read():
            fails.append(f"{n}: 阳性对照失效 —— Unicode 下标不该产生 face=32（它正是本次要修的病）")
        # v38：自由说明文字都带 InterpretChemically="no"；原子标签（在 <n> 里）一个都不带
        n += 1
        free = re.findall(r"<t\b[^>]*>", re.sub(r"<fragment\b.*?</fragment>", "", t2, flags=re.S))
        in_frag = re.findall(r"<t\b[^>]*>", "".join(re.findall(r"<fragment\b.*?</fragment>", t2, flags=re.S)))
        if not free or not all('InterpretChemically="no"' in x for x in free):
            fails.append(f"{n}: 有自由说明文字没有 InterpretChemically=\"no\"（ChemDraw 打开时会把它当成结构）: {free[:3]}")
        n += 1
        if any('InterpretChemically="no"' in x for x in in_frag):
            fails.append(f"{n}: 片段内的原子标签被标成了纯文本 —— 那会让 ChemDraw 不再按化学解释它")
        # v46: series. Uroporphyrinogen III -> coproporphyrinogen III: in one figure the second is laid out on
        # the first (their shared atoms where the first has them); "series": false, for the figure or for the
        # cell, gives each its own layout -- the propionates move (mutation control: > 1 bond apart); a
        # hand-drawn "template" is never mixed with a series.
        import chemdraw_render as CR
        from rdkit import Chem as _C, rdBase as _rB
        def pair_rmsd(path):
            with _rB.BlockLogs():
                ms = [x for x in _C.MolsFromCDXMLFile(path) if x is not None]
            return CR._shared_rmsd(ms[0], ms[1]) if len(ms) == 2 else float("nan")
        row = lambda **kw: [[dict({"smiles": CR._ST_URO3}, **kw), {"arrow": True, "above": "UROD"},
                             dict({"smiles": CR._ST_COPRO3}, **kw)]]
        n += 1
        s46, o46, c46 = (os.path.join(d, f"series46{x}.cdxml") for x in "abc")
        compose(row(), s46, verbose=False)
        compose(row(), o46, verbose=False, series=False)
        compose([[{"smiles": CR._ST_URO3}, {"arrow": True}, {"smiles": CR._ST_COPRO3, "series": False}]], c46, verbose=False)
        r46 = (pair_rmsd(s46), pair_rmsd(o46), pair_rmsd(c46))
        if not r46[0] <= 0.1:
            fails.append(f"{n}: series: the second structure is {r46[0]:.2f} bond off the first (want <= 0.1)")
        n += 1
        n_controls += 1
        if not (r46[1] > 1.0 and r46[2] > 1.0):
            fails.append(f"{n}: series off (figure / cell) still laid the second on the first: {r46[1]:.2f} / {r46[2]:.2f}")
        n += 1
        seen = []
        real = CR.build_from_smiles
        def spy(*a, **kw):
            seen.append(kw.get("series"))
            return real(*a, **kw)
        tp46 = os.path.join(d, "tpl46.mol")
        _C.MolToMolFile(CR.tetrapyrrole_template_mol(CR._ST_URO3), tp46)
        with mock.patch.object(CR, "build_from_smiles", spy):
            compose([[{"smiles": CR._ST_URO3, "template": tp46}, {"arrow": True},
                      {"smiles": CR._ST_COPRO3, "template": tp46}]], os.path.join(d, "t46.cdxml"), verbose=False)
            k46 = len(seen)
            compose(row(), os.path.join(d, "u46.cdxml"), verbose=False)
        if seen[:k46] != [None] * k46 or not (seen[k46 + 1:] and seen[k46 + 1][0].endswith(".cdxml")):
            fails.append(f"{n}: series given with a template, or not given to the second structure: {seen}")
        del LAYOUT_NOTES[:]
        # v46: what the lab's pathway and table figures need (see compose)
        n46, f46, c46 = _selftest_v46(sys.modules[__name__], d)
        n += n46
        n_controls += c46
        fails += f46
        # v46: "cut" -- each `*` of a partial structure is a wavy bond to a bare end, not an "R"; without
        # "cut" the same SMILES gets R labels (control)
        n += 1
        n_controls += 1
        oc, oa = os.path.join(d, "cut46.cdxml"), os.path.join(d, "cutR46.cdxml")
        compose([[{"smiles": "*Cc1cc(C)c(C*)[nH]1", "cut": True}]], oc, verbose=False)
        compose([[{"smiles": "*Cc1cc(C)c(C*)[nH]1"}]], oa, verbose=False)
        tc, ta = open(oc).read(), open(oa).read()
        nw_c, nw_a = len(re.findall(r'<b\b[^>]*Display="Wavy"', tc)), len(re.findall(r'<b\b[^>]*Display="Wavy"', ta))
        ng_c, ng_a = tc.count('NodeType="GenericNickname"'), ta.count('NodeType="GenericNickname"')
        if (nw_c, ng_c, nw_a, ng_a) != (2, 0, 0, 2):
            fails.append(f"{n}: cut: wavy/R nodes {nw_c}/{ng_c} with cut, {nw_a}/{ng_a} without (want 2/0, 0/2)")
        # v46: a SMILES with its ring-fusion H written out ([C@@]([H])). Composed through the steroid template,
        # which keeps the written H (v46), it reads back as cholesterol. Then the same SMILES laid out by an
        # engine that goes through the H-stripped molecule (RDKit's depictors do; the v45 steroid template did,
        # simulated below): the first v46 draft matched the drawing against the H-kept molecule only and stopped
        # ("CDXML has 28 nodes, molecule has 33 atoms"); 374ebef drew it. A colour index after the dropped H
        # means two different atoms with and without it: refused.
        n += 1
        from rdkit import Chem, rdBase
        chol0 = Chem.MolFromSmiles("C[C@H](CCCC(C)C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C")
        ring_ch = [a.GetIdx() for a in chol0.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
                   and a.GetTotalNumHs() == 1 and chol0.GetRingInfo().NumAtomRings(a.GetIdx())]
        chol_h = Chem.MolToSmiles(Chem.AddHs(chol0, onlyOnAtoms=tuple(ring_ch)), rootedAtAtom=0)
        oh = os.path.join(d, "chol_h.cdxml")
        del LAYOUT_NOTES[:]
        try:
            compose([[{"smiles": chol_h, "caption": "cholesterol"}]], oh, verbose=False)
            with rdBase.BlockLogs():
                got = [Chem.MolToInchiKey(x) for x in Chem.MolsFromCDXMLFile(oh) if x is not None]
            if got != ["HVYWMOMLDIMFJA-DPAQBDIFSA-N"] or not any("steroid" in t for t in LAYOUT_NOTES):
                fails.append(f"{n}: cholesterol with written [H]: read back {got}, layout notes {LAYOUT_NOTES[:1]}")
        except SystemExit as ex:
            fails.append(f"{n}: cholesterol with written [H] (steroid template) stopped: {ex}")
        del LAYOUT_NOTES[:]
        n += 1
        n_controls += 1
        kp = Chem.SmilesParserParams()
        kp.removeHs = False
        mk = Chem.MolFromSmiles(chol_h, kp)
        first_h = min(a.GetIdx() for a in mk.GetAtoms() if a.GetAtomicNum() == 1)
        after = next(b for b in mk.GetBonds() if min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) > first_h
                     and b.GetBeginAtom().GetAtomicNum() > 1 and b.GetEndAtom().GetAtomicNum() > 1)
        before = mk.GetBondBetweenAtoms(0, 1)
        if first_h < 2 or before is None:
            fails.append(f"{n}: fixture: the first written H is at index {first_h}; no bond lies before it")
        refused = []
        import chemdraw_render as CR
        from rdkit.Chem import rdDepictor
        from rdkit.Geometry import Point2D
        keep_st = CR.steroid_template_mol
        def st_dropping_h(smi):                 # the v45 steroid template: the written H removed on parsing
            m = Chem.MolFromSmiles(smi)
            mt = m.GetSubstructMatch(Chem.MolFromSmarts(CR._STEROID_Q)) if m is not None else ()
            if not mt:
                return None
            core = CR._steroid_core()
            rdDepictor.SetPreferCoordGen(False)
            rdDepictor.Compute2DCoords(m, coordMap={mt[i]: Point2D(*core[i]) for i in range(len(core))})
            return m
        CR.steroid_template_mol = st_dropping_h
        try:
            for k, bc in ((0, {f"{after.GetBeginAtomIdx()}-{after.GetEndAtomIdx()}": "red"}), (1, {"0-1": "red"})):
                try:
                    compose([[{"smiles": chol_h, "bond_colors": bc}]], os.path.join(d, f"chol_c{k}.cdxml"), verbose=False)
                    refused.append(False)
                except SystemExit:
                    refused.append(True)
        finally:
            CR.steroid_template_mol = keep_st
        if refused != [True, False]:
            fails.append(f"{n}: colour index after / before a dropped [H]: refused {refused}, want [True, False]")
        del LAYOUT_NOTES[:]
        # v47: any element, arrow text on several lines, presets, the number ledger, arrow widths, spec keys,
        # the synthesis spacing, the page margin (see _selftest_v47)
        n47, f47, c47 = _selftest_v47(sys.modules[__name__], d)
        n += n47
        n_controls += c47
        fails += f47
        del LAYOUT_NOTES[:]
        # v47, second batch: arrow kinds, condensed labels, colour by origin, a structure on an arrow, frames,
        # brackets, position numbers (see _selftest_batch2)
        nb2, fb2, cb2, mb2 = _selftest_batch2(sys.modules[__name__], d)
        n += nb2
        n_controls += cb2
        fails += fb2
        for tag_, g_ in (mb2.pop("gap", None) or {}).items():
            print(f"  measured: synthesis spacing, {tag_}: label ink to arrow {g_[0]:.2f} pt before / {g_[1]:.2f} pt after "
                  f"(minimum {g_[2]:.2f})")
        for what, m in mb2.items():
            if m:
                print(f"  measured: smallest page margin with a {what}: {min(m[:4]):.2f} pt "
                      f"(left/top/right/bottom {', '.join(f'{v:.2f}' for v in m[:4])}; the rule is >= 28.80)")
        del LAYOUT_NOTES[:]
        # v53: preflight_spec offline check + negative control
        n += 1
        pf_ok = preflight_spec({"rows": [[{"smiles": "CN(C)c1ccncc1", "name": "DMAP", "number": "1"}]]},
                               check_names=True)
        if not pf_ok["deliverable"] or "chemdraw_22_gui_render" not in pf_ok["not_checked"]:
            fails.append(f"{n}: preflight_spec valid case failed: {pf_ok}")
        n += 1
        n_controls += 1
        pf_bad = preflight_spec({"rows": [[{"smiles": "CN(C)c1cccnc1", "name": "DMAP", "number": "1"}]]},
                                check_names=True)
        if pf_bad["deliverable"]:
            fails.append(f"{n}: preflight_spec control did not catch 3-DMAP mismatch")
    finally:
        _CR._indigo_build = _real_indigo
        shutil.rmtree(d, ignore_errors=True)
    for f in fails:
        print("  [FAIL]", f)
    if fails:
        print(f"SELFTEST FAILED — {len(fails)} of {n}")
        return 1
    print(f"SELFTEST OK — {n}/{n} (incl. {n_controls} mutation controls)")
    return 0


def preflight_spec(sp, spec_path=None, numbers_from=None, check_names=False):
    """v53: zero-GUI preflight for a scheme spec -> structured report dict."""
    import contextlib, io
    checks_covered = ["spec_schema_unknown_keys", "stereo_gate", "abbreviation_registry", "compound_number_ledger"]
    if check_names:
        checks_covered.append("name_smiles_offline_crosscheck")
    not_checked = ["chemdraw_22_gui_render", "chemdraw_22_readback", "visual_600dpi_inspection"]
    errors = []

    def _run_cap(fn, *args, **kwargs):
        b1, b2 = io.StringIO(), io.StringIO()
        try:
            with contextlib.redirect_stdout(b1), contextlib.redirect_stderr(b2):
                return True, fn(*args, **kwargs), ""
        except SystemExit as e:
            return False, None, str(e.code) if e.code not in (None, 0) else (b1.getvalue() + b2.getvalue()).strip()

    if not isinstance(sp, dict) or not isinstance(sp.get("rows"), list):
        return {"status": "FAIL", "deliverable": False, "errors": ["spec has no 'rows' list"],
                "checks_covered": checks_covered, "not_checked": not_checked}
    ok, _, msg = _run_cap(check_spec, sp["rows"], sp.get("links"), top=sp)
    if not ok:
        errors.append(msg)
    if sp.get("preset") is not None:
        ok_p, _, msg_p = _run_cap(acs1996.preset, sp.get("preset"))
        if not ok_p:
            errors.append(msg_p)
    if sp.get("spacing") is not None and sp.get("spacing") not in SPACINGS:
        errors.append(f"unknown spacing {sp.get('spacing')!r}")
    numbered = []
    base_dir = os.path.dirname(os.path.abspath(spec_path)) if spec_path else os.getcwd()
    for nf in (numbers_from if numbers_from is not None else [os.path.join(base_dir, f) for f in (sp.get("numbers_from") or [])]):
        ok_nf, ents, msg_nf = _run_cap(numbers_of_figure, nf)
        if ok_nf:
            numbered.extend(ents)
        else:
            errors.append(msg_nf)
    for ri, row in enumerate(sp["rows"]):
        for ci, cell in enumerate(row):
            where = f"row {ri} cell {ci}"
            if cell.get("arrow"):
                for side in ("above_smiles", "below_smiles"):
                    v = cell.get(side)
                    if not v:
                        continue
                    sub = {"smiles": v} if isinstance(v, str) else v
                    sm = sub.get("smiles", "")
                    ok_sg, _, msg_sg = _run_cap(stereo_gate.check, sm, allow=sub.get("allow_undefined"),
                                                name=str(sub.get("number") or side),
                                                allow_enhanced=bool(sub.get("allow_enhanced")))
                    if not ok_sg:
                        errors.append(f"{where} {side}: {msg_sg}")
                    if sub.get("number") is not None:
                        ok_id, tup, msg_id = _run_cap(ledger_identity, sm)
                        if ok_id:
                            numbered.append(dict(number=str(sub["number"]), identity=tup[0], inchikey=tup[1],
                                                 canonical_smiles=tup[2], where=f"{where}, {side}"))
                        else:
                            errors.append(f"{where} {side}: {msg_id}")
                continue
            if "smiles" not in cell:
                continue
            sm = cell["smiles"]
            if cell.get("abbreviate") is not None:
                ok_ab, _, msg_ab = _run_cap(condense, sm, cell["abbreviate"])
                if not ok_ab:
                    errors.append(f"{where}: {msg_ab}")
            if cell.get("rdef") is None:
                nm_label = cell.get("name") or cell.get("caption") or ""
                ok_sg, _, msg_sg = _run_cap(stereo_gate.check, sm, allow=cell.get("allow_undefined"),
                                            name=nm_label, allow_enhanced=bool(cell.get("allow_enhanced")),
                                            check_name_match=bool(check_names and nm_label))
                if not ok_sg:
                    errors.append(f"{where}: {msg_sg}")
                ok_num, num, msg_num = _run_cap(compound_number, cell)
                if not ok_num:
                    errors.append(f"{where}: {msg_num}")
                elif num is not None:
                    ok_id, tup, msg_id = _run_cap(ledger_identity, sm)
                    if ok_id:
                        numbered.append(dict(number=num, identity=tup[0], inchikey=tup[1],
                                             canonical_smiles=tup[2], where=where))
                    else:
                        errors.append(f"{where}: {msg_id}")
    errors.extend(number_conflicts(numbered))
    return {"status": "FAIL" if errors else "PASS", "deliverable": not errors, "errors": errors,
            "checks_covered": checks_covered, "not_checked": not_checked}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--spec", help="JSON file: {rows:[[cell,…],…], extra_colors:[[r,g,b],…]}")
    ap.add_argument("--out", help="output .cdxml")
    ap.add_argument("--preset", default=None,
                    help="v47: the drawing preset (default acs1996, or the spec's \"preset\"): "
                         + " | ".join(acs1996.PRESETS) + ". Render the result with the same --preset")
    ap.add_argument("--spacing", default=None,
                    help="v47: the row spacing (default: default, or the spec's \"spacing\"): " + " | ".join(SPACINGS))
    ap.add_argument("--numbers-from", dest="numbers_from", nargs="+", default=None, metavar="IDENTITY_JSON",
                    help="v47: the .identity.json of other figures of the same set; a compound number used here "
                         "must be the same structure there")
    ap.add_argument("--check-numbers", dest="check_numbers", nargs="+", metavar="IDENTITY_JSON",
                    help="v47: no drawing -- check that across these figures' .identity.json one compound number "
                         "is one structure; exit 1 and list them when not")
    ap.add_argument("--preflight-only", dest="preflight_only", action="store_true",
                    help="v53: validate spec schema, stereo_gate, abbreviate, and number ledger with zero drawing")
    ap.add_argument("--check-names", dest="check_names", action="store_true",
                    help="v53: with --preflight-only, also cross-check cell name/caption against SMILES offline")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    if a.check_numbers:
        entries = [e for f in a.check_numbers for e in numbers_of_figure(f)]
        check_numbers(entries)
        print(f"compound numbers: {len({str(e['number']) for e in entries})} number(s) in "
              f"{len(a.check_numbers)} figure(s), each one structure")
        sys.exit(0)
    if a.preflight_only:
        if not a.spec:
            sys.exit("--spec is required with --preflight-only")
        sp = json.load(open(a.spec))
        rep = preflight_spec(sp, spec_path=a.spec, numbers_from=a.numbers_from, check_names=a.check_names)
        print(json.dumps(rep, ensure_ascii=False, indent=2))
        sys.exit(0 if rep["deliverable"] else 1)
    if not (a.spec and a.out):
        sys.exit("--spec and --out are required")
    sp = json.load(open(a.spec))
    if not isinstance(sp, dict) or "rows" not in sp:
        sys.exit(f"ERROR: {a.spec} is not a scheme spec: it has no \"rows\"")
    check_spec(sp["rows"], sp.get("links"), top=sp)
    spec_dir = os.path.dirname(os.path.abspath(a.spec))
    if sp.get("template"):
        DEFAULT_TEMPLATE = os.path.abspath(os.path.join(spec_dir, sp["template"]))
    for _r in sp["rows"]:
        if isinstance(_r, list):
            for _c in _r:
                if isinstance(_c, dict) and isinstance(_c.get("template"), str) and not os.path.isabs(_c["template"]):
                    _c["template"] = os.path.abspath(os.path.join(spec_dir, _c["template"]))
    # Layout knobs, in BondLength units so a spec reads in the same currency as `length_bl`/`width_bl`.
    # They existed as compose() parameters from the start but no spec could reach them, so the only way
    # to change a figure's row spacing was to edit the default in the source (v19).
    # v47: a bond length is the PRESET's (print75: 10.8 pt), so *_bl knobs scale with the figure
    preset_name = a.preset or sp.get("preset")
    bl_pt = acs1996.preset(preset_name).FIXED_LENGTH_PT

    def _bl(key, default=None):
        v = sp.get(key)
        return float(v) * bl_pt if v is not None else default
    ids = compose(sp["rows"], a.out, extra_colors=sp.get("extra_colors", ()),
                  matrix=bool(sp.get("matrix", False)),
                  row_gap=_bl("row_gap_bl"), col_gap=_bl("col_gap_bl"),
                  caption_drop=_bl("caption_drop_bl"), arrow_len=_bl("arrow_len_bl"),
                  links=sp.get("links"),
                  label_room=bool(sp["label_room"]) if sp.get("label_room") is not None else None,
                  row_gaps={int(k): float(v) * bl_pt for k, v in (sp.get("row_gaps_bl") or {}).items()},
                  series=bool(sp.get("series", True)),
                  preset=preset_name, spacing=a.spacing or sp.get("spacing"),
                  origin=sp.get("origin"), boxes=sp.get("boxes"), brackets=sp.get("brackets"),
                  numbers_from=(a.numbers_from if a.numbers_from is not None else
                                [os.path.join(os.path.dirname(os.path.abspath(a.spec)), f)
                                 for f in (sp.get("numbers_from") or [])]))
    print(json.dumps([{k: i.get(k) for k in ("name", "inchikey", "canonical_smiles")}
                      for i in ids], ensure_ascii=False, indent=2))
