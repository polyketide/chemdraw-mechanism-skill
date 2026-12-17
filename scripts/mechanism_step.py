#!/usr/bin/env python3
"""mechanism_step -- one mechanism step with electron-pushing arrows, as ChemDraw linework.

    SMILES (several species separated by ".", explicit [H] allowed) + the arrows  ->  PNG / PDF / SVG
    and the editable ChemDraw document beside it.

Why two passes through ChemDraw (v44, 2026-12-12). An arrow has to stop short of a label and go
round the others, and only ChemDraw knows where its labels end ("HO" to the left of its atom or
"OH" to the right, how wide "NH2" is). So:

    pass 1   the structures alone, tidied by ChemDraw; its own document comes back with the box of
             every label
    place    curly_arrows.place() on THAT geometry: tails, heads, arcs, lone pairs
    pass 2   the same document plus the arrows, NOT tidied again (tidying would move the atoms out
             from under the arrows)
    ruler    curly_arrows.audit() on what ChemDraw saved from pass 2; any flag is reported and the
             exit status is 2

Folds (v46). A ring that closes INSIDE one species (a cation-alkene cyclisation, an aldol, a [3,3]
shift, an intramolecular Pictet-Spengler) is drawn with that species laid out on the ring it closes,
the forming bond left out; two species that meet at two atoms (a Diels-Alder) are set face to face,
the forming bonds parallel, an open-chain diene drawn s-cis. Pass 1 then runs without ChemDraw's
Clean Up, which straightens a fold and turns a ring. `--no-fold` keeps the v45 layout.

What the caller decides, and this tool never does: which electrons move. An arrow is
    {"from": {"atom": i} | {"bond": [i, j]},  "to": {"atom": i} | {"bond": [i, j]} | {"between": [i, j]},
     "kind": "2e" | "1e"}
with atom indices in SMILES order, explicit hydrogens counted (`studio.py draw --atom-index`).
"bond" between two atoms that are not bonded means the place the new bond forms.

CLI
    mechanism_step.py --smiles "[OH-].CBr" --arrow "from=atom:0,to=atom:1" \\
                      --arrow "from=bond:1-2,to=atom:2" --out sn2.png
    mechanism_step.py --spec step.json --out step.pdf --format PDF
    mechanism_step.py --smiles "CN1C=C(C(N)=O)C([H])([H])C=C1.CC=O" --prochiral-h 8=R \\
                      --arrow "from=bond:7-8,to=between:8-13" ... --out nadh.png    # v46: the pro-R H moves
    mechanism_step.py --selftest            # needs ChemDraw

Radicals (v46): an atom with an unpaired electron in the SMILES ([CH2], [O]) gets ChemDraw's own radical
dot; a fishhook ("kind": "1e") from that atom leaves the dot, and two fishhooks that make one bond meet in
its middle.
"""
import argparse
import copy
import json
import math
import os
import re
import shutil
import sys
import tempfile
import xml.etree.ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cdxml_mechanism as M   # noqa: E402
import curly_arrows as CA     # noqa: E402

BL = CA.BL
COLOURS = {"black": None, "blue": (0, 0, 1), "red": (1, 0, 0)}


def split_components(smiles):
    out, cur, depth = [], "", 0
    for ch in smiles.split("|")[0].strip():
        if ch == "[":
            depth += 1
        elif ch == "]":
            depth -= 1
        if ch == "." and depth == 0:
            out.append(cur)
            cur = ""
        else:
            cur += ch
    out.append(cur)
    return [c for c in out if c]


def parse_arrow(text):
    """'from=atom:0,to=bond:1-2,kind=2e[,angle=120][,side=1][,lone_pair=no][,shape=auto|arc|s]' -> spec
    shape (v45): auto (default) = an arc, or an S-shaped curve when every arc crosses a bond, a label or
    another arrow; arc = never an S; s = an S-shaped curve."""
    spec = {"kind": "2e"}
    for part in text.split(","):
        k, _, v = part.strip().partition("=")
        if k in ("from", "to"):
            what, _, idx = v.partition(":")
            if what == "atom":
                spec[k] = {"atom": int(idx)}
            elif what in ("bond", "between"):
                i, j = idx.replace("-", " ").split()
                spec[k] = {what: [int(i), int(j)]}
            else:
                raise ValueError(f"arrow end {v!r}: use atom:i, bond:i-j or between:i-j")
        elif k == "kind":
            if v not in ("2e", "1e"):
                raise ValueError("kind is 2e (an electron pair) or 1e (one electron, a fishhook)")
            spec["kind"] = v
        elif k == "angle":
            spec["angle"] = int(v)
        elif k == "side":
            spec["side"] = 1 if int(v) > 0 else -1
        elif k == "lone_pair":
            spec["lone_pair"] = v.lower() in ("1", "yes", "true")
        elif k == "shape":
            if v not in ("auto", "arc", "s"):
                raise ValueError("shape is auto (default), arc or s (an S-shaped curve)")
            spec["shape"] = v
        elif k:
            raise ValueError(f"unknown arrow field {k!r}")
    if "from" not in spec or "to" not in spec:
        raise ValueError("an arrow needs from= and to=")
    if spec.get("shape") == "s" and ("angle" in spec or "side" in spec):
        # v46: angle= and side= set an ARC; with shape=s they were dropped without a word (an S was never tried)
        raise ValueError("shape=s takes no angle= or side= (those set an arc); give one or the other")
    return spec


def _spec_atoms(end):
    return [end["atom"]] if "atom" in end else list(end.get("bond") or end.get("between"))


# ----------------------------------------------------------------------------- components
DUMMY = re.compile(r"\[\*(?::\d+)?\]|\*")


def placeholder_smiles(smiles):
    """The SMILES with every abbreviation atom (*) replaced by H: what is left once the abbreviated group is
    taken away. The drawing is read the same way (`read_keys_without`), so the identity check compares
    the drawn skeleton up to the abbreviation, on both sides alike."""
    return DUMMY.sub("[H]", smiles)


# ----------------------------------------------------------------------------- abbreviations (v46)
# A "*" in the SMILES is drawn as an abbreviation label (v45). What ChemDraw makes of a label's TEXT when it
# opens the file (measured 2026-12-12, ChemDraw 22.0.0, the text sent as a generic label): "OPP" -> the atoms
# O, P, P with an invalid valence; "ACP" -> A, C, P; "Ado", "SEnz" -> "ChemDraw can't interpret this label";
# "Ad" -> ITS nickname adamantyl; "SCoA" -> S plus its own CoA, without stereo. The picture shows the text
# either way; the editable file holds what ChemDraw made of it.
# What ChemDraw KEEPS (measured the same day, through Clean Up and a second open alike): a node of type
# Nickname that already holds its expansion -- an inner <fragment> with the group's atoms and an
# ExternalConnectionPoint where the outer bond comes in, the way ChemDraw writes its own nicknames. It then
# neither re-reads the text nor replaces the expansion (also not for "Ad"), and its own MDL Molfile export
# writes the label as a superatom whose atoms are the group's. A label with InterpretChemically="no" is NOT
# such a way out: ChemDraw keeps the text but marks it "Chemical Interpretation is not possible" and stores
# no structure.
# A group is a SMILES whose FIRST atom is the attachment "*"; any further "*" is an unspecified group R (an
# enzyme, a carrier protein), drawn as ChemDraw's generic R inside the expansion. Checked 2026-12-12 by
# composing whole compounds and comparing InChIKeys with PubChem's records: IPP and GPP from OPP; CoA from
# SCoA and from HS + CoA; SAM from Ado.
_COA = ("CCNC(=O)CCNC(=O)[C@H](O)C(C)(C)COP(=O)(O)OP(=O)(O)OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)"
        "[C@H](O)[C@@H]1OP(=O)(O)O")
_ADO = "C[C@@H]1[C@H]([C@H]([C@@H](O1)n2cnc3c(N)ncnc32)O)O"
ABBREVIATIONS = {
    "OPP": ("*OP(=O)(O)OP(=O)(O)O", "diphosphate, written as the free acid (as PubChem writes IPP, DMAPP, GPP)"),
    "OP": ("*OP(=O)(O)O", "phosphate, written as the free acid"),
    "OPPP": ("*OP(=O)(O)OP(=O)(O)OP(=O)(O)O", "triphosphate, written as the free acid"),
    "SCoA": ("*S" + _COA, "coenzyme A thioester (S + CoA; stereo as PubChem CID 87642)"),
    "CoA": ("*" + _COA, "coenzyme A without its S (ChemDraw's own 'CoA' has the same atoms and no stereo)"),
    "Ado": ("*" + _ADO, "5'-deoxyadenosyl (stereo as in PubChem's SAM, CID 34755)"),
    "Ad": ("*" + _ADO, "5'-deoxyadenosyl, as biosynthetic schemes write it (ChemDraw's own 'Ad' is ADAMANTYL; "
                       "write Ad=<group SMILES> for another group)"),
    "SEnz": ("*S*", "the S of an enzyme; R = the enzyme"),
    "Enz": ("*[*]", "an enzyme, stored as an unspecified group R"),
    "SACP": ("*S*", "the S of an acyl carrier protein; R = the protein"),
    "ACP": ("*[*]", "an acyl carrier protein, stored as an unspecified group R"),
    "SPCP": ("*S*", "the S of a peptidyl carrier protein; R = the protein"),
    "PCP": ("*[*]", "a peptidyl carrier protein, stored as an unspecified group R"),
}
# v47: protecting groups and the common condensed labels of a synthesis scheme, in the SAME table (one table
# for the mechanism route's --abbrev and for cdxml_scheme's "abbreviate"). Each is written as read FROM its
# bond, forward only ("OTBS", never "TBSO": see the note below); an O-/N-linked form is its own entry because
# the label then sits ON the skeleton atom ("OTBS" on the carbon), which is how a scheme writes a silyl ether.
# Groups with a stereocentre of their own (THP) are left out: a label would hide which isomer is meant.
_PG = {
    "TMS": ("[Si](C)(C)C", "trimethylsilyl"),
    "TES": ("[Si](CC)(CC)CC", "triethylsilyl"),
    "TBS": ("[Si](C)(C)C(C)(C)C", "tert-butyldimethylsilyl"),
    "TIPS": ("[Si](C(C)C)(C(C)C)C(C)C", "triisopropylsilyl"),
    "TBDPS": ("[Si](c1ccccc1)(c1ccccc1)C(C)(C)C", "tert-butyldiphenylsilyl"),
    "Bn": ("Cc1ccccc1", "benzyl"),
    "PMB": ("Cc1ccc(OC)cc1", "4-methoxybenzyl"),
    "Tr": ("C(c1ccccc1)(c1ccccc1)c1ccccc1", "trityl"),
    "MOM": ("COC", "methoxymethyl"),
    "SEM": ("COCC[Si](C)(C)C", "2-(trimethylsilyl)ethoxymethyl"),
    "Ac": ("C(C)=O", "acetyl"),
    "Bz": ("C(=O)c1ccccc1", "benzoyl"),
    "Piv": ("C(=O)C(C)(C)C", "pivaloyl"),
    "Boc": ("C(=O)OC(C)(C)C", "tert-butoxycarbonyl"),
    "Cbz": ("C(=O)OCc1ccccc1", "benzyloxycarbonyl"),
    "Fmoc": ("C(=O)OCC1c2ccccc2-c2ccccc12", "9-fluorenylmethoxycarbonyl"),
    "Alloc": ("C(=O)OCC=C", "allyloxycarbonyl"),
    "Ts": ("S(=O)(=O)c1ccc(C)cc1", "tosyl"),
    "Ms": ("S(C)(=O)=O", "mesyl"),
    "Tf": ("S(=O)(=O)C(F)(F)F", "triflyl"),
}
PROTECTING_GROUPS = tuple(_PG)
for _t, (_g, _w) in _PG.items():
    ABBREVIATIONS[_t] = ("*" + _g, _w)
    ABBREVIATIONS["O" + _t] = ("*O" + _g, _w + " on O (ether / ester / sulfonate)")
for _t in ("Boc", "Cbz", "Fmoc", "Ac", "Ts", "Alloc"):
    ABBREVIATIONS["NH" + _t] = ("*N" + _PG[_t][0], _PG[_t][1] + " on NH")
ABBREVIATIONS.update({
    "Ph": ("*c1ccccc1", "phenyl"),
    "OMe": ("*OC", "methoxy"),
    "OEt": ("*OCC", "ethoxy"),
    "CF3": ("*C(F)(F)F", "trifluoromethyl"),
    "CO2Me": ("*C(=O)OC", "methyl ester"),
    "CO2Et": ("*C(=O)OCC", "ethyl ester"),
    "CO2H": ("*C(=O)O", "carboxylic acid"),
})
# A label is written as read FROM its bond ("SEnz", "OPP"). Where the bond comes from the right ChemDraw turns
# the text round by itself, group by group: "SEnz" was drawn "EnzS" (seen 2026-12-12). So no reversed
# spellings are registered: "EnzS" sent would be drawn "SEnz" there.


def parse_abbrev(entry):
    """'OPP' -> ('OPP', group, what) from ABBREVIATIONS; 'Ad=*C12CC3CC(CC(C3)C1)C2' -> a group of the
    caller's own; a text that is not registered -> (text, None, None): ChemDraw reads that text itself, as
    through v45, and what it made of it is reported. A group's first atom must be the attachment *, bonded
    once by a single bond."""
    text, sep, group = entry.partition("=")
    text = text.strip()
    if not text:
        raise ValueError(f"abbreviation {entry!r}: no label text")
    if not sep:
        g = ABBREVIATIONS.get(text)
        return (text, g[0], g[1]) if g else (text, None, None)
    from rdkit import Chem
    m = Chem.MolFromSmiles(group.strip())
    if m is None or m.GetNumAtoms() == 0:
        # an empty group ('Ad=') parsed as an empty molecule and GetAtomWithIdx(0) raised a bare RDKit error
        raise ValueError(f"abbreviation {entry!r}: the group {group!r} is not a SMILES")
    a0 = m.GetAtomWithIdx(0)
    if a0.GetAtomicNum() != 0 or a0.GetDegree() != 1 or a0.GetBonds()[0].GetBondType() != Chem.BondType.SINGLE \
            or a0.GetFormalCharge():
        raise ValueError(f"abbreviation {entry!r}: the group must START with the attachment * (uncharged, one "
                         f"single bond), e.g. Ad=*C12CC3CC(CC(C3)C1)C2")
    return text, group.strip(), "a group given on the command line"


def expand_smiles(smiles, groups):
    """The SMILES with its n-th * replaced by groups[n] (a group SMILES whose first atom is the attachment;
    None: the abbreviated part is taken away and its place gets an H). Any further * of a group (an
    unspecified R) becomes H too, as `read_keys_expanded` reads the drawing. -> SMILES
    v46: a * with no group is REMOVED (its bonds' places filled with H, as `read_keys_without` reads the drawing),
    not zipped with an H: a free, charged or double-bonded * ('[*-]' as "Nu", 'CC=*') made molzip raise after
    both ChemDraw passes had run (abbrev verifier, 2026-12-12)."""
    from rdkit import Chem
    ps = Chem.SmilesParserParams()
    ps.removeHs = False
    mol = Chem.MolFromSmiles(smiles, ps)
    if mol is None:
        raise ValueError(f"RDKit cannot read {smiles!r}")
    dummies = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummies) != len(groups):
        raise ValueError(f"{len(dummies)} abbreviation atom(s) in the SMILES, {len(groups)} group(s)")
    rw = Chem.RWMol(mol)
    pieces, gone = [], []
    for n, (idx, g) in enumerate(zip(dummies, groups)):
        if g is None:
            gone.append(idx)
            continue
        rw.GetAtomWithIdx(idx).SetAtomMapNum(900 + n)
        gm = Chem.RWMol(Chem.MolFromSmiles(g, ps))
        gm.GetAtomWithIdx(0).SetAtomMapNum(900 + n)
        for a in gm.GetAtoms():
            if a.GetIdx() and a.GetAtomicNum() == 0:
                a.SetAtomicNum(1)
                a.SetNoImplicit(True)
        pieces.append(gm.GetMol())
    for idx in sorted(gone, reverse=True):
        for nb in rw.GetAtomWithIdx(idx).GetNeighbors():
            if nb.GetNoImplicit():                     # a bracket atom: its H count is written, so raised by hand
                nb.SetNumExplicitHs(nb.GetNumExplicitHs() + 1)
        rw.RemoveAtom(idx)
    out = rw.GetMol()
    if pieces:
        groups_mol = pieces[0]
        for p in pieces[1:]:
            groups_mol = Chem.CombineMols(groups_mol, p)
        out = Chem.molzip(out, groups_mol)
    out = Chem.RemoveHs(out, sanitize=True)
    return Chem.MolToSmiles(out)


def group_fragment(group, node_p, nbr_p, first_id, tmp):
    """The expansion of an abbreviation as ChemDraw writes it inside a Nickname node: the group laid out
    by the same generator as the structures, at the ACS bond length, moved RIGIDLY (turned, never mirrored:
    its wedges keep their meaning) so that its attachment atom sits on the node and the
    ExternalConnectionPoint on the outer atom the node is bonded to -- where ChemDraw puts them in the
    files it saves. Further * become ChemDraw's generic "R". -> (<fragment> element, next free id)"""
    import chemdraw_render as C
    import cdxml_scheme as S
    raw = os.path.join(tmp, f"group{first_id}.cdxml")
    C.build_from_smiles(group, raw, tmp, tag=f"g{first_id}")
    C.scale_own_cdxml(raw)
    frag, _ = S.parse_fragment(raw)
    el = ET.fromstring(frag)
    nodes = el.findall("n")
    ecp = nodes[0]
    if ecp.get("NodeType") != "GenericNickname":
        raise ValueError(f"group {group!r}: the generator did not keep the attachment * as its first atom")
    bonds = [b for b in el.findall("b") if ecp.get("id") in (b.get("B"), b.get("E"))]
    if len(bonds) != 1:
        raise ValueError(f"group {group!r}: the attachment * must have exactly one bond")
    att_id = bonds[0].get("E") if bonds[0].get("B") == ecp.get("id") else bonds[0].get("B")
    pos = {n.get("id"): tuple(float(q) for q in n.get("p").split()[:2]) for n in nodes}
    e, a = pos[ecp.get("id")], pos[att_id]
    turn = math.atan2(node_p[1] - nbr_p[1], node_p[0] - nbr_p[0]) - math.atan2(a[1] - e[1], a[0] - e[0])
    c, s = math.cos(turn), math.sin(turn)
    for n in el.iter("n"):
        if not n.get("p"):
            continue
        x0, y0 = (float(q) for q in n.get("p").split()[:2])
        x, y = x0 - a[0], y0 - a[1]
        nx, ny = node_p[0] + x * c - y * s, node_p[1] + x * s + y * c
        n.set("p", f"{nx:.4f} {ny:.4f}")
        t = n.find("t")
        if t is not None and t.get("p"):
            tx, ty = (float(q) for q in t.get("p").split()[:2])
            t.set("p", f"{tx + nx - x0:.4f} {ty + ny - y0:.4f}")
            t.attrib.pop("BoundingBox", None)
    for k in list(ecp.attrib):
        if k not in ("id", "p"):
            del ecp.attrib[k]
    for ch in list(ecp):
        ecp.remove(ch)
    ecp.set("NodeType", "ExternalConnectionPoint")
    ecp.set("ExternalConnectionNum", "1")
    ecp.set("p", f"{nbr_p[0]:.4f} {nbr_p[1]:.4f}")          # exactly on the outer atom, as ChemDraw writes it
    for n in nodes[1:]:
        if n.get("NodeType") == "GenericNickname":
            n.set("GenericNickname", "R")
            t = n.find("t")
            if t is not None:
                runs = t.findall("s")
                for r in runs[1:]:
                    t.remove(r)
                if runs:
                    runs[0].text = "R"
    ids, nxt = {}, first_id
    for x in el.iter():
        if x.get("id"):
            ids[x.get("id")] = str(nxt)
            nxt += 1
    for x in el.iter():
        for k in ("id", "B", "E"):
            if x.get(k) in ids:
                x.set(k, ids[x.get(k)])
        for k in ("BondOrdering", "BondCircularOrdering"):
            if x.get(k):
                x.set(k, " ".join(ids.get(q, q) for q in x.get(k).split()))
    return el, nxt


def set_nickname(nd, inner):
    """Make node `nd` a Nickname holding `inner` (its expansion), the label text kept. ChemDraw writes the
    expansion BEFORE the label's <t>."""
    for old in nd.findall("fragment"):
        nd.remove(old)
    for k in ("GenericNickname", "Warning", "Element", "NumHydrogens"):
        nd.attrib.pop(k, None)
    nd.set("NodeType", "Nickname")
    t = nd.find("t")
    if t is not None:
        nd.remove(t)
    nd.append(inner)
    if t is not None:
        nd.append(t)


def _neighbour(root, nid):
    """The one node bonded to node `nid` (an abbreviation hangs on one bond)."""
    for b in root.iter("b"):
        if nid in (b.get("B"), b.get("E")):
            return b.get("E") if b.get("B") == nid else b.get("B")
    return None


def attach_groups(root, comps, offs, tmp, which="known"):
    """Put the expansion inside the abbreviation nodes of a whole document (`root`): which="known" for the
    labels with a group (before ChemDraw first sees the file), which="unspecified" for the labels ChemDraw
    could not read (after its first pass; an unspecified group R). New ids start above every id in use."""
    pos = {nd.get("id"): nd for nd in root.iter("n")}
    nxt = max([int(x.get("id")) for x in root.iter() if (x.get("id") or "").isdigit()] + [0]) + 1
    for k, c in enumerate(comps):
        for nid, ab in c["abbrev"].items():
            group = ab["group"] if which == "known" else ("*[*]" if ab.get("unspecified") else None)
            if not group:
                continue
            key = str(int(nid) + offs[k])
            nb = _neighbour(root, key)
            if which == "unspecified" and key in pos and nb is None:
                continue                         # v46: a free label (no bond) holds no group; left as ChemDraw read it
            if key not in pos or nb not in pos:
                sys.exit(f"ERROR: abbreviation '{ab['text']}': its node or the atom it hangs on is not in the document.")
            p = lambda n: tuple(float(q) for q in n.get("p").split()[:2])
            try:
                inner, nxt = group_fragment(group, p(pos[key]), p(pos[nb]), nxt, tmp)
            except ValueError as e:
                sys.exit(f"ERROR: abbreviation '{ab['text']}': {e}")
            set_nickname(pos[key], inner)


def stored_group(nd):
    """What a saved node holds as its expansion, as a SMILES with the attachment written * (an unspecified
    group, a nested label and anything ChemDraw could not place are * too); constitution only. -> (SMILES or
    None, sane): `sane` False when the atoms do not make a molecule (ChemDraw's "invalid valence")."""
    from rdkit import Chem
    inner = nd.find("fragment")
    if inner is None:
        return None, True
    rw, idx = Chem.RWMol(), {}
    for n in inner.findall("n"):
        if n.get("NodeType") in ("ExternalConnectionPoint", "GenericNickname", "Nickname", "Fragment", "Unspecified"):
            a = Chem.Atom(0)
        else:
            a = Chem.Atom(int(n.get("Element") or 6))
            if n.get("Charge"):
                a.SetFormalCharge(int(float(n.get("Charge"))))
            if n.get("NumHydrogens") is not None:
                a.SetNumExplicitHs(int(n.get("NumHydrogens")))
                a.SetNoImplicit(True)
        idx[n.get("id")] = rw.AddAtom(a)
    order = {"2": Chem.BondType.DOUBLE, "3": Chem.BondType.TRIPLE, "1.5": Chem.BondType.AROMATIC}
    for b in inner.findall("b"):
        if b.get("B") in idx and b.get("E") in idx:
            rw.AddBond(idx[b.get("B")], idx[b.get("E")], order.get(b.get("Order") or "1", Chem.BondType.SINGLE))
    m = rw.GetMol()
    try:
        Chem.SanitizeMol(m)
        return Chem.MolToSmiles(m, isomericSmiles=False), True
    except Exception:
        try:
            return Chem.MolToSmiles(m, isomericSmiles=False, canonical=False), False
        except Exception:
            return None, False


def same_constitution(a, b):
    """Two group SMILES (attachment and R written *) with the same atoms and bonds, stereo not compared."""
    from rdkit import Chem
    ma, mb = (Chem.MolFromSmiles(x) if x else None for x in (a, b))
    return bool(ma and mb) and Chem.MolToSmiles(ma, isomericSmiles=False) == Chem.MolToSmiles(mb, isomericSmiles=False)


def read_keys_expanded(path, drop_ids=(), group_ids=()):
    """InChIKeys of the species in a saved CDXML, read the way `expand_smiles` writes the expected SMILES:
    the abbreviations in `group_ids` with their expansion (an unspecified group R inside it read as H), those
    in `drop_ids` taken away with an H on the atom they hung on (`read_keys_without`)."""
    import chemdraw_render as C
    prolog, root = M.load(path)
    want = set(str(i) for i in group_ids)
    for nd in root.iter("n"):
        if nd.get("id") in want and nd.find("fragment") is not None:
            for x in nd.find("fragment").iter("n"):
                if x.get("NodeType") == "GenericNickname":
                    for k in ("NodeType", "GenericNickname"):
                        x.attrib.pop(k, None)
                    x.set("Element", "1")
                    x.set("NumHydrogens", "0")
                    for t in x.findall("t"):
                        x.remove(t)
    tmp = tempfile.mkdtemp(prefix="abbx_")
    try:
        p2 = os.path.join(tmp, "expanded.cdxml")
        M.save(p2, prolog, root)
        if drop_ids:
            return read_keys_without(p2, drop_ids)
        rd = C.offline_read(p2)
        return rd["keys"] if rd.get("ok") else []
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def read_keys_without(path, drop_ids):
    """InChIKeys of the species in a CDXML after removing the abbreviation nodes `drop_ids` and their
    bonds. v45: ChemDraw parses an abbreviation label into atoms on opening ("OPP" -> O, P, P, flagged
    invalid valence; "SCoA" likewise), with or without Clean Up, so the label node cannot be read as a
    placeholder; it is taken away on both sides instead."""
    import tempfile
    import chemdraw_render as C
    prolog, root = M.load(path)
    drop = set(str(i) for i in drop_ids)
    # the atom an abbreviation hung on gets an H in its place, as the SMILES side does ("*" -> "[H]");
    # a labelled atom carries an explicit H count, so it is raised by hand (seen on a sulfonium: S+ with
    # its Ad removed and no H read as another species)
    extra_h = {}
    for b in root.iter("b"):
        e1, e2 = b.get("B"), b.get("E")
        if (e1 in drop) != (e2 in drop):
            keep_end = e2 if e1 in drop else e1
            extra_h[keep_end] = extra_h.get(keep_end, 0) + 1
    for nd in root.iter("n"):
        if nd.get("id") in extra_h and nd.get("NumHydrogens") is not None:
            nd.set("NumHydrogens", str(int(nd.get("NumHydrogens")) + extra_h[nd.get("id")]))
    for parent in list(root.iter()):
        for child in list(parent):
            if child.tag == "n" and child.get("id") in drop:
                parent.remove(child)
            elif child.tag == "b" and (child.get("B") in drop or child.get("E") in drop):
                parent.remove(child)
    tmp = tempfile.mkdtemp(prefix="abbr_")
    p2 = os.path.join(tmp, "without.cdxml")
    M.save(p2, prolog, root)
    rd = C.offline_read(p2)
    shutil.rmtree(tmp, ignore_errors=True)
    return rd["keys"] if rd.get("ok") else []


# ----------------------------------------------------------------------------- folds (v46)
# A ring that closes INSIDE one species (a cation-alkene cyclisation, an intramolecular Pictet-Spengler,
# an aldol, a [3,3] shift) and two species that meet at two atoms at once (a Diels-Alder) cannot be
# drawn from the SMILES layout: it draws every chain stretched out (measured 2026-12-12: a neryl cation
# with its two reacting carbons 4 bond lengths apart, the arrow a long arc over the chain). A chemist
# draws the chain FOLDED, in the shape of the ring it is about to close. So the species is laid out on
# the coordinates of that ring: the forming bond is added, the whole is laid out, the forming bond is
# taken away again -- every drawn bond keeps its length, and the two atoms that will bond sit one bond
# length apart, where the arrow can show it.
FOLD_MIN_RING = 4          # a 3-membered "ring" is a 1,2-shift: drawn as it is, never folded


def _component_mols(smiles):
    from rdkit import Chem
    out = []
    for smi in split_components(smiles):
        ps = Chem.SmilesParserParams()
        ps.removeHs = False
        out.append(Chem.MolFromSmiles(smi, ps))
    return out


def forming_pairs(smiles, arrows):
    """The bonds the arrows FORM, by species. -> (inside, across):
    inside {k: [(i, j)]}: local atom indices of a bond that forms inside species k and closes a ring of
    at least FOLD_MIN_RING atoms; across {(k1, k2): [(i1, i2)]}: local indices of the bonds that form
    between two species (k1 < k2)."""
    from rdkit import Chem
    mols = _component_mols(smiles)
    if any(m is None for m in mols):
        return {}, {}
    starts, n = [], 0
    for m in mols:
        starts.append(n)
        n += m.GetNumAtoms()

    def where(g):
        for k in range(len(mols) - 1, -1, -1):
            if g >= starts[k]:
                return k, g - starts[k]
        raise ValueError(g)
    inside, across = {}, {}
    for a in arrows:
        end = a.get("to") or {}
        pair = end.get("between") or end.get("bond")
        atom_to_atom = False
        if not pair and "atom" in end and "atom" in (a.get("from") or {}):
            # v46: an attack written from=atom:i,to=atom:j (the way the docs' SN2 example writes a bond that
            # forms) closes a ring when i and j sit in one species: folded like to=between. Through the first
            # v46 draft it was neither folded nor reported (a hemiacetal's O and C stayed 4.4 bond lengths apart).
            pair, atom_to_atom = [a["from"]["atom"], end["atom"]], True
        if not pair or len(set(pair)) != 2 or max(pair) >= n:
            continue
        (ka, ia), (kb, ib) = where(pair[0]), where(pair[1])
        if atom_to_atom and ka != kb:
            continue                     # between two species an atom -> atom arrow is laid out as in v45
        if ka == kb:
            m = mols[ka]
            if m.GetBondBetweenAtoms(ia, ib) is not None:
                continue
            path = Chem.GetShortestPath(m, ia, ib)
            if path and len(path) >= FOLD_MIN_RING and (ia, ib) not in inside.get(ka, []) and (ib, ia) not in inside.get(ka, []):
                inside.setdefault(ka, []).append((ia, ib))
        else:
            key = (min(ka, kb), max(ka, kb))
            pr = (ia, ib) if ka < kb else (ib, ia)
            if pr not in across.get(key, []):
                across.setdefault(key, []).append(pr)
    return inside, across


def flexible_partners(smiles, across):
    """{k: (partner SMILES, [(i in k, j in partner)])} for each species that meets one partner at two or
    more atoms AND can turn between them: the reacting atoms are neither one bond nor all in one ring.
    Such a species (butadiene) is drawn from the SMILES in its stretched (s-trans) form, where its ends
    cannot both reach the partner; it is laid out with the partner on the ring the two close (v46).
    A ring diene (cyclopentadiene) or a C=C dienophile is rigid and keeps its own layout."""
    from rdkit import Chem
    mols = _component_mols(smiles)
    comps = split_components(smiles)
    out = {}
    for (k1, k2), prs in across.items():
        if len(prs) < 2:
            continue
        for k, other, mine in ((k1, k2, [(i, j) for i, j in prs]), (k2, k1, [(j, i) for i, j in prs])):
            m = mols[k]
            R = sorted({i for i, _ in mine})
            if len(R) < 2 or (len(R) == 2 and m.GetBondBetweenAtoms(R[0], R[1]) is not None):
                continue
            if any(set(R) <= set(ring) for ring in m.GetRingInfo().AtomRings()):
                continue
            out[k] = (comps[other], mine)
    return out


def bond_preferences(smiles, arrows, k):
    """{(i, j): order} for the AROMATIC bonds of species k that an arrow names: a tail on a ring bond
    is the pi bond the electrons leave, so it is drawn double; a head on a ring bond ("to bond") is
    where a pi bond forms, so it is drawn single. Which Kekule structure a generator picks is otherwise
    arbitrary (v46)."""
    mols = _component_mols(smiles)
    start = sum(m.GetNumAtoms() for m in mols[:k])
    m = mols[k]
    out = {}
    for a in arrows:
        for role, want in (("from", 2), ("to", 1)):
            pair = (a.get(role) or {}).get("bond")
            if not pair:
                continue
            i, j = pair[0] - start, pair[1] - start
            if not (0 <= i < m.GetNumAtoms() and 0 <= j < m.GetNumAtoms()):
                continue
            b = m.GetBondBetweenAtoms(i, j)
            if b is not None and b.GetIsAromatic():
                out[(min(i, j), max(i, j))] = want
    return out


def kekule_for(mol, prefer):
    """A Kekule copy of `mol` whose aromatic bonds follow `prefer` ({(i, j): 1|2}) as far as any Kekule
    structure allows; the default one when nothing is asked or nothing better exists. Only structures
    with every formal charge where the SMILES put it are considered (a resonance form that moves a
    charge is another drawing of the species, not a Kekule choice)."""
    from rdkit import Chem
    base = Chem.Mol(mol)
    Chem.Kekulize(base, clearAromaticFlags=True)
    if not prefer:
        return base

    def misses(m):
        return sum(1 for (i, j), o in prefer.items()
                   if (2 if m.GetBondBetweenAtoms(i, j).GetBondType() == Chem.BondType.DOUBLE else 1) != o)
    best = (misses(base), base)
    if best[0] == 0:
        return base
    q = [a.GetFormalCharge() for a in mol.GetAtoms()]
    try:
        sup = Chem.ResonanceMolSupplier(mol, Chem.KEKULE_ALL)
        for r in sup:
            if r is None or [a.GetFormalCharge() for a in r.GetAtoms()] != q:
                continue
            # the bond types of a resonance structure are already single/double; Kekulize() here would
            # put back the default structure, so only the aromatic flags are cleared
            r = Chem.RWMol(r)
            for x in list(r.GetBonds()) + list(r.GetAtoms()):
                x.SetIsAromatic(False)
            r = r.GetMol()
            if any(b.GetBondType() == Chem.BondType.AROMATIC for b in r.GetBonds()):
                continue
            if misses(r) < best[0]:
                best = (misses(r), r)
    except Exception:
        pass
    return best[1]


def _inside_rings(mol, P, only=None):
    """How many atoms (of `only`, default all) lie inside the polygon of a ring they are not part of.
    v46: RDKit's depictor put the methyl of an epoxide carbon INSIDE the six-membered ring a 6-endo
    opening closes (measured 2026-12-12); no overlap or crossing is counted for it, and the arrow then
    ran into the methyl's wedge."""
    def inside(q, poly):
        c = False
        for k in range(len(poly)):
            (x1, y1), (x2, y2) = poly[k - 1], poly[k]
            if (y1 > q[1]) != (y2 > q[1]) and q[0] < x1 + (q[1] - y1) * (x2 - x1) / ((y2 - y1) or 1e-12):
                c = not c
        return c
    n = 0
    atoms = range(mol.GetNumAtoms()) if only is None else only
    for ring in mol.GetRingInfo().AtomRings():
        poly = [P[i] for i in ring]
        n += sum(1 for a in atoms if a not in ring and inside(P[a], poly))
    return n


def fold_layout(smi, pairs, raw, tmp, tag, prefer=None, partner=None):
    """Lay species `smi` out on the ring(s) its forming bonds close, into the CDXML `raw`.
    pairs: [(i, j)] bonds that form inside the species; partner: (SMILES of another species,
    [(i here, j there)]) for bonds that form between the two -- a diene that must be drawn s-cis to
    meet its dienophile is laid out on the ring the two close together, and only its own atoms kept.
    -> (engine, note) when a folded drawing reads back as the SMILES with no measured layout defect,
    else (None, why). Three depictors are tried on the ring-closed graph; the one leaving the fewest
    atoms inside a ring wins, the earlier one on a tie."""
    import subprocess
    import chemdraw_render as C
    from rdkit import Chem, rdBase
    from rdkit.Chem import rdDepictor, rdchem
    mol = _component_mols(smi)[0]
    if mol is None:
        return None, "RDKit cannot read the species"
    kek = kekule_for(mol, prefer or {})
    n = kek.GetNumAtoms()
    rw = Chem.RWMol(kek)
    for i, j in pairs:
        rw.AddBond(int(i), int(j), Chem.BondType.SINGLE)
    if partner:
        other = _component_mols(partner[0])[0]
        if other is None:
            return None, "RDKit cannot read the partner species"
        other = kekule_for(other, {})
        rw = Chem.RWMol(Chem.CombineMols(rw.GetMol(), other))
        for i, j in partner[1]:
            rw.AddBond(int(i), n + int(j), Chem.BondType.SINGLE)
    closed = rw.GetMol()
    closed.UpdatePropertyCache(strict=False)
    Chem.GetSymmSSSR(closed)
    try:
        expected = C.expected_identities(smiles=smi)
    except Exception:
        expected = None
    tried, good = [], []
    engines = [("rdkit", {}), ("rdkit-templates", {"useRingTemplates": True}), ("coordgen", None)]
    for name, kw in engines:
        g = Chem.Mol(closed)
        try:
            with rdBase.BlockLogs():
                if kw is None:
                    from rdkit.Chem import rdCoordGen
                    rdCoordGen.AddCoords(g)
                else:
                    if kw.get("useRingTemplates"):
                        rdDepictor.LoadDefaultRingSystemTemplates()
                    rdDepictor.SetPreferCoordGen(False)
                    rdDepictor.Compute2DCoords(g, **kw)
        except Exception as ex:
            tried.append(f"{name}: {type(ex).__name__}")
            continue
        cg = g.GetConformer()
        P = [(cg.GetAtomPosition(a).x, cg.GetAtomPosition(a).y) for a in range(g.GetNumAtoms())]
        bl = sorted(math.dist(P[b.GetBeginAtomIdx()], P[b.GetEndAtomIdx()]) for b in g.GetBonds())
        med = bl[len(bl) // 2] or 1.0
        # the ring the chain closes must come out as a ring: the forming pair near one bond length
        if pairs:
            far = max(math.dist(P[i], P[j]) for i, j in pairs) / med
            if far > 1.6:
                tried.append(f"{name}: the reacting atoms {far:.1f} bond lengths apart")
                continue
        m = Chem.Mol(kek)
        conf = rdchem.Conformer(n)
        for a in range(n):
            conf.SetAtomPosition(a, (P[a][0], P[a][1], 0.0))
        m.RemoveAllConformers()
        m.AddConformer(conf, assignId=True)
        m.SetIntProp("_MolFileChiralFlag", 1)           # without it Indigo reads the centres as a racemate
        mol_path = os.path.join(tmp, f"{tag}-fold-{name}.mol")
        dst = os.path.join(tmp, f"{tag}-fold-{name}.cdxml")
        open(mol_path, "w").write(Chem.MolToMolBlock(m, kekulize=False))
        r = subprocess.run([sys.executable, os.path.join(HERE, "smi2img.py"), "--infile", mol_path, "--kekule",
                            "--cdxml", dst, "--out", os.path.join(tmp, f"{tag}-fold-{name}.png")],
                           capture_output=True, text=True)
        if r.returncode != 0 or not os.path.exists(dst):
            tried.append(f"{name}: the generator refused the folded drawing")
            continue
        rd = C.offline_read(dst)
        same = bool(rd.get("ok") and expected and all(k is not None for _, k in expected)
                    and C.compare_keys(rd["keys"], expected)["status"] == "same")
        if not same:
            # e.g. an E double bond inside the ring it would close: the fold cannot be drawn as that isomer
            tried.append(f"{name}: the folded drawing does not read back as the SMILES")
            continue
        d = C.layout_defects(dst)
        if d and (d["overlap"] or d["crossing"] or d["spread"] > 0.15):
            tried.append(f"{name}: {C._describe_defects(d)}")
            continue
        good.append((_inside_rings(g, P, only=range(n)), len(good), name, dst, P))
    if not good:
        return None, "; ".join(tried) or "no depictor"
    ins, _, name, dst, P = min(good, key=lambda t: t[:2])
    shutil.copy(dst, raw)
    trans = trans_in_small_ring(kek, pairs, P)
    return name, (f"laid out on the ring it closes ({name})" + (f"; {ins} atom(s) still inside a ring" if ins else "")
                  + "".join(f"; TRANS double bond {a}={b} inside the {size}-membered ring this step closes -- such a ring "
                            f"cannot hold it (an E alkene has to isomerise first: geranyl -> linalyl/neryl)"
                            for a, b, size in trans))


def trans_in_small_ring(mol, pairs, P):
    """[(a, b, ring size)] for each double bond on the ring a forming bond closes (fewer than 8 atoms)
    whose two ring neighbours are drawn TRANS -- the drawing reads back as the SMILES, so this is the
    SMILES's own E/Z. v46: a fold draws any chain, and a geranyl (E) cation folds as readily as a neryl (Z)
    one, though only the second can close the six-membered ring."""
    from rdkit import Chem
    out = []
    for i, j in pairs:
        path = list(Chem.GetShortestPath(mol, int(i), int(j)))
        size = len(path)
        if size >= 8:
            continue
        for t in range(size - 1):
            u, v = path[t], path[t + 1]
            bd = mol.GetBondBetweenAtoms(u, v)
            if bd is None or bd.GetBondType() != Chem.BondType.DOUBLE or bd.GetIsAromatic():
                continue
            # the ring neighbours of u and v; past either end of the path, the ring goes on through the
            # forming bond to the atom at the other end
            prev_, next_ = path[t - 1] if t > 0 else path[-1], path[t + 2] if t + 2 < size else path[0]
            ax = (P[v][0] - P[u][0], P[v][1] - P[u][1])

            def side(r):
                return ax[0] * (P[r][1] - P[u][1]) - ax[1] * (P[r][0] - P[u][0])
            if side(prev_) * side(next_) < 0:
                out.append((u, v, size))
    return out


def _build_components(smiles, tmp, abbrev=None, folds=None, prefer=None, partners=None):
    """-> [{"frag": xml, "ids": [node id per atom, SMILES order], "scene": Scene (keys = node ids)}]

    v45: an atom written `*` in the SMILES is an ABBREVIATION -- the n-th `*` is drawn as the n-th
    text of `abbrev` (OPP, SCoA, SEnz, ACP, Ad, R ...), the way biosynthetic schemes write carriers and
    cofactors. Through v44 the whole group had to be drawn (a diphosphate in full, CoA as a model).

    v46: `folds` {k: [(i, j)]} -- species k is laid out on the ring(s) those forming bonds close
    (`fold_layout`); when no folded drawing reads back clean, the usual layout is used and the step is
    reported as before. `prefer` {k: {(i, j): order}}: the Kekule structure the arrows need.
    `partners` {k: (SMILES of the partner, [(i in k, j in partner)])}: k meets that partner at two or
    more atoms and is laid out on the ring the two close together (a diene drawn s-cis).
    v46: each text is parsed (`parse_abbrev`); `abbrev` of a component maps node id -> {"text", "group",
    "what"}. The node stays a plain label here (the layout sees only its text); a known group is put
    inside it as its expansion just before ChemDraw sees the file (`attach_groups`)."""
    import chemdraw_render as C
    import cdxml_scheme as S
    from rdkit import Chem
    comps = []
    try:
        labels = [parse_abbrev(x) for x in (abbrev or [])]
    except ValueError as e:
        sys.exit(f"ERROR: {e}")
    n_dummy = 0
    for k, smi in enumerate(split_components(smiles)):
        ps = Chem.SmilesParserParams()
        ps.removeHs = False
        mol = Chem.MolFromSmiles(smi, ps)
        if mol is None:
            sys.exit(f"ERROR: RDKit cannot read component {k + 1}: {smi!r}")
        raw = os.path.join(tmp, f"c{k}.cdxml")
        fold = None
        pairs, partner = (folds or {}).get(k, []), (partners or {}).get(k)
        if pairs or partner:
            if DUMMY.search(smi):
                fold = {"engine": None, "why": "a species with an abbreviation (*) is not folded"}
            else:
                eng, why = fold_layout(smi, pairs, raw, tmp, f"c{k}", (prefer or {}).get(k), partner)
                fold = {"engine": eng, "why": why, "with_partner": bool(partner) and not pairs}
        if not (fold and fold["engine"]):
            C.build_from_smiles(smi, raw, tmp, tag=f"c{k}")
        C.scale_own_cdxml(raw)
        frag, _ = S.parse_fragment(raw)
        nodes = S.node_elements(frag)
        generic = set(int(x) for x in re.findall(r'<n\s+id="(\d+)"[^>]*NodeType="GenericNickname"', frag))
        nodes = [(nid, 0 if nid in generic else z) for nid, z in nodes]
        if len(nodes) != mol.GetNumAtoms() or any(z != a.GetAtomicNum() for (_, z), a in zip(nodes, mol.GetAtoms())):
            sys.exit(f"ERROR: component {k + 1} ({smi!r}): the drawing's atoms do not follow the SMILES atom order "
                     f"({len(nodes)} drawn, {mol.GetNumAtoms()} in the SMILES); an arrow given by atom index "
                     f"would land on another atom. Nothing drawn.")
        frag, charged = strip_label_charges(frag)
        # v46: the atoms the SMILES gives an unpaired electron ([CH2], [O]); the generator writes
        # Radical="Doublet" and nothing a reader sees -- the dot is added as ChemDraw's own symbol
        radicals = [(str(nid), a.GetNumRadicalElectrons()) for (nid, _), a in zip(nodes, mol.GetAtoms())
                    if a.GetNumRadicalElectrons()]
        frag = label_isolated_carbons(frag, {str(nid): a.GetTotalNumHs() for (nid, _), a in zip(nodes, mol.GetAtoms())
                                             if a.GetNumRadicalElectrons()})
        dummies = [nid for (nid, _), a in zip(nodes, mol.GetAtoms()) if a.GetAtomicNum() == 0]
        dummy_atom = {nid: a for (nid, _), a in zip(nodes, mol.GetAtoms()) if a.GetAtomicNum() == 0}
        abbrev_of = {}
        if dummies:
            el = ET.fromstring(frag)
            for nd in el.iter("n"):
                if int(nd.get("id")) not in dummies:
                    continue
                if n_dummy >= len(labels):
                    sys.exit(f"ERROR: the SMILES has more abbreviation atoms (*) than --abbrev texts ({len(labels)} given). "
                             f"Give one --abbrev per *, in SMILES order (e.g. --abbrev OPP --abbrev SCoA).")
                text, group, what = labels[n_dummy]
                n_dummy += 1
                if group:
                    # a group hangs on ONE single bond and carries no charge of its own: its expansion is
                    # written out in full, and a charge on the label would belong to no atom of it
                    da = dummy_atom[int(nd.get("id"))]
                    if da.GetFormalCharge() or da.GetDegree() != 1 or \
                            da.GetBonds()[0].GetBondType() != Chem.BondType.SINGLE:
                        sys.exit(f"ERROR: abbreviation '{text}' ({what}) is written out in the ChemDraw file as its "
                                 f"group, so its * must be uncharged and bonded once by a single bond (component "
                                 f"{k + 1}: {smi!r}). Put a charge on an atom of the structure. A group of your own "
                                 f"(--abbrev '{text}=<group SMILES>') is held to the same rule; a text that is no "
                                 f"registered group (e.g. 'Nu', 'B') is drawn as a label and taken away on both sides.")
                abbrev_of[nd.get("id")] = {"text": text, "group": group, "what": what}
                nd.set("NodeType", "GenericNickname")
                nd.set("GenericNickname", text)
                t = nd.find("t")
                if t is None:
                    t = ET.SubElement(nd, "t", {"p": nd.get("p")})
                for r in list(t):
                    t.remove(r)
                ET.SubElement(t, "s", {"font": "3", "size": "10", "face": "96"}).text = text
            frag = ET.tostring(el, encoding="unicode")
        comps.append({"smiles": smi, "frag": frag, "ids": [nid for nid, _ in nodes], "scene": _scene_of(frag),
                      "charged": charged, "abbrev": abbrev_of, "fold": fold, "radicals": radicals})
    if n_dummy < len(labels):
        sys.exit(f"ERROR: {len(labels)} --abbrev text(s) but only {n_dummy} abbreviation atom(s) (*) in the SMILES.")
    return comps


def _owner(comps, g):
    n = 0
    for k, c in enumerate(comps):
        if g < n + len(c["ids"]):
            return k, str(c["ids"][g - n])
        n += len(c["ids"])
    raise ValueError(f"atom index {g} is beyond the {n} atoms of the SMILES (explicit H counted)")


def _ring_side_gaps(sc, key):
    """The gaps between the bonds of atom `key`, in angle order: [(width in rad, bisector angle, inside a ring,
    worth)]. A gap is INSIDE A RING when the two neighbours that bound it are joined by a path that does not
    pass through `key` (they share a ring with it) and the gap is under 180 degrees. `worth` is the gap's width
    less 0.35 rad for each labelled neighbour, the measure Scene._bisector ranks gaps by."""
    p = sc.atoms[key]["p"]
    nb = [b["b"] if b["a"] == key else b["a"] for b in sc.bonds_of(key)]
    if len(nb) < 2:
        return []
    adj = {}
    for b in sc.bonds:
        if key not in (b["a"], b["b"]):
            adj.setdefault(b["a"], []).append(b["b"])
            adj.setdefault(b["b"], []).append(b["a"])

    def joined(u, w):
        seen, todo = {u}, [u]
        while todo:
            x = todo.pop()
            if x == w:
                return True
            for y in adj.get(x, ()):
                if y not in seen:
                    seen.add(y)
                    todo.append(y)
        return False
    ang = sorted((math.atan2(sc.atoms[k]["p"][1] - p[1], sc.atoms[k]["p"][0] - p[0]), k) for k in nb)
    out = []
    for i, (a, ka) in enumerate(ang):
        b, kb = ang[(i + 1) % len(ang)]
        if i == len(ang) - 1:
            b += 2 * math.pi
        width = b - a
        inside = width < math.pi - 1e-6 and joined(ka, kb)
        worth = width - 0.35 * ((sc.atoms[ka]["box"] is not None) + (sc.atoms[kb]["box"] is not None))
        out.append((width, (a + b) / 2.0, inside, worth))
    return out


def _open_sides(sc, key, label_aware=False):
    """The sides of an atom ANOTHER SPECIES can come to, best first: [direction, ...] ([] when it has none).
    One side, Scene.free_direction (the bisector of the widest gap between the atom's bonds) -- except when
    that gap is the inside of a ring and the atom has a gap outside every ring: then the bisector of each gap
    outside, the best first (`layout` tries the partner on every one of them).

    v47, measured 2026-12-13 on the Michael step of a Robinson annulation (the enolate of
    2-methylcyclohexane-1,3-dione + methyl vinyl ketone): the attacking ring carbon has three bonds exactly
    120 degrees apart, the three-way tie went to the gap between its two RING bonds, and the partner was
    tried only within 90 degrees of the inside of the ring -- 936 of 936 trials up to 1.3 times the distance
    asked for put it on the ring, the step came out 1.43 (before ChemDraw) and 0.95 (after) bond lengths off
    and was reported (exit status 2) as a step that cannot be laid out. A clear place 0.29 off existed in the
    gap beside the methyl. A seven-membered ring loses without a tie (128.6 against 115.7 degrees). Every
    gap outside, not only the best: with the enolate O- on one side of a cycloheptenolate carbon the partner
    only fits on the other (measured: 1.9 off on the first gap alone, 0.29 with both)."""
    d = sc.free_direction(key, label_aware=label_aware)
    if d is None:
        return []
    gaps = _ring_side_gaps(sc, key)
    outside = [g for g in gaps if not g[2]]
    if len(gaps) < 3 or not outside or len(outside) == len(gaps):
        return [d]
    da = math.atan2(d[1], d[0])

    def off(g):                                   # how far d is from the middle of gap g, against its half width
        return abs((da - g[1] + math.pi) % (2 * math.pi) - math.pi) - g[0] / 2.0
    if not min(gaps, key=off)[2]:
        return [d]                                # free_direction already points outside every ring
    return [(math.cos(g[1]), math.sin(g[1])) for g in sorted(outside, key=lambda g: -g[3])]


def _open_side(sc, key, label_aware=False):
    """The first of `_open_sides`, or None."""
    sides = _open_sides(sc, key, label_aware=label_aware)
    return sides[0] if sides else None


def _more_open_sides(comps, end, source=False):
    """The open sides of an arrow end's atom beyond the one `_end_point` returns (see `_open_sides`): [] for a
    bond end, and for every atom whose first open side was not corrected."""
    if "atom" not in end:
        return []
    k, key = _owner(comps, end["atom"])
    return _open_sides(comps[k]["scene"], key, label_aware=source)[1:]


def _end_point(comps, end, shifts, source=False):
    """(component set, point, outward direction or None) of an arrow end, in the laid-out frame.
    `source`: this end is where the electrons come from, so its direction must be one a lone pair
    can sit in."""
    pts, ks, dirs = [], set(), []
    for g in _spec_atoms(end):
        k, key = _owner(comps, g)
        sc = comps[k]["scene"]
        p = sc.atoms[key].get("g", sc.atoms[key]["p"]) if "atom" in end else sc.atoms[key]["p"]
        pts.append((p[0] + shifts[k][0], p[1] + shifts[k][1]))
        ks.add(k)
        dirs.append((k, key))
    pt = (sum(p[0] for p in pts) / len(pts), sum(p[1] for p in pts) / len(pts))
    out = None
    if len(ks) == 1:
        k = next(iter(ks))
        sc = comps[k]["scene"]
        if "atom" in end:
            out = _open_side(sc, dirs[0][1], label_aware=source)      # v47: never the inside of a ring
        else:
            a, b = sc.atoms[dirs[0][1]]["p"], sc.atoms[dirs[1][1]]["p"]
            ax = CA._unit(CA._sub(b, a))
            n = (-ax[1], ax[0])
            cx = sum(v["p"][0] for v in sc.atoms.values()) / len(sc.atoms)
            cy = sum(v["p"][1] for v in sc.atoms.values()) / len(sc.atoms)
            mid = ((a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0)
            side = (mid[0] - cx) * n[0] + (mid[1] - cy) * n[1]
            out = n if side > 1e-6 else ((-n[0], -n[1]) if side < -1e-6 else (0.0, -1.0))
    return ks, pt, out


ROTATIONS = (0, 30, -30, 60, -60, 90, -90, 120, -120, 150, -150, 180)


def bond_gap(arrow):
    """How far apart two species are drawn across a bond that forms between them, in pt. 1.9 bond lengths
    for a pair of electrons; v46: 2.4 for a fishhook, because a bond made by two fishhooks has TWO arrows
    meeting in that gap (one from each side). At 1.9 the fishhook leaving a phenoxyl O dot had 8 pt to
    reach the middle and was drawn as a small loop (2026-12-12). Below the ruler's 2.6 bond lengths, so
    the gap is still read as a forming bond."""
    return (2.4 if arrow.get("kind") == "1e" else 1.9) * BL
MIN_GAP = 1.15 * BL        # clear space between the ink of two species


def has_wedges(frag):
    return bool(re.search(r'\bDisplay="(Wedge|Hash|Bold|Wavy)', frag))


def rotate_fragment(frag, deg, pivot, mirror=False):
    """A fragment turned by `deg` about `pivot`, after an optional left-right mirror. The mirror is
    only ever asked for a fragment WITHOUT wedges (`has_wedges`): there it is the same compound
    seen from the back; with wedges it would be the enantiomer. Each label keeps its offset from
    its atom. v46: a label of more than one letter also loses its own LabelJustification /
    LabelAlignment, so the document's "Auto" decides which side its H goes: a pass without Clean Up
    (a folded or face-to-face step, a species turned back by restore_views) kept the generator's "Left"
    on an NH whose bond now ran to the right, and the H sat on that bond (fold verifier, 2026-12-12:
    cyclopentadiene + N-methylacrylamide)."""
    if not deg and not mirror:
        return frag
    if mirror and has_wedges(frag):
        raise ValueError("a fragment with wedge bonds is never mirrored")
    el = ET.fromstring(frag)
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    for n in el.iter("n"):
        if not n.get("p"):
            continue
        x, y = (float(q) for q in n.get("p").split()[:2])
        x0 = x
        if mirror:
            x = 2.0 * pivot[0] - x
        nx = pivot[0] + (x - pivot[0]) * c - (y - pivot[1]) * s
        ny = pivot[1] + (x - pivot[0]) * s + (y - pivot[1]) * c
        t = n.find("t")
        if t is not None and t.get("p"):
            tx, ty = (float(q) for q in t.get("p").split()[:2])
            t.set("p", f"{tx + nx - x0:.4f} {ty + ny - y:.4f}")
            t.attrib.pop("BoundingBox", None)
        _reset_label_justification(t)
        n.set("p", f"{nx:.4f} {ny:.4f}")
    return ET.tostring(el, encoding="unicode")


def _scene_of(frag):
    return CA.scene_from_cdxml(ET.fromstring("<CDXML><page>" + frag + "</page></CDXML>"))


def layout(comps, arrows, turn=True, real=False, fit=True, report=None):
    """Where each species goes. Species joined by an arrow face each other across about two bond
    lengths, along the open side of the atoms concerned; the rest go in a row. The first species
    stays as drawn; a later one may be TURNED in 30-degree steps (never mirrored) when as drawn its
    reacting atom faces away -- seen 2026-12-12 on an enolate whose carbon pointed away from the
    aldehyde: the arrow had to go all the way round the molecule. A turn costs, so a species that
    already faces the right way is left alone. -> ([(dx, dy)], [degrees turned], worst miss)

    Run twice: before ChemDraw (turn=True) on estimated labels, to choose the views; and after
    ChemDraw's first pass (turn=False, real=True) on ITS label boxes, to set the distances --
    only then is it known that "CH3" became "H3C" and how wide "HO" is. `worst miss`: how far, in
    bond lengths, the worst pair of reacting atoms is from the distance asked for.

    `fit` (v46): a species that meets a placed partner at two or more atoms (a Diels-Alder) is also
    tried at the turn, at ANY angle, that lays its reacting atoms parallel to the partner's, and at the
    offset that puts every pair at the distance asked for; the pairs' distances then weigh four times
    as much as keeping the species as drawn."""
    shifts = [None] * len(comps)
    turned = [0] * len(comps)
    shifts[0] = (0.0, 0.0)

    def boxes(k, sh):
        out = []
        for a in comps[k]["scene"].atoms.values():
            b = a["box"] or (a["p"][0] - 1.0, a["p"][1] - 1.0, a["p"][0] + 1.0, a["p"][1] + 1.0)
            if a["box"] and not real:
                # ChemDraw decides which side of the atom a label runs to ("CH3" became "H3C",
                # measured 2026-12-12: two species drawn 4 pt apart); room is kept for both
                reach = max(b[2] - a["p"][0], a["p"][0] - b[0])
                b = (a["p"][0] - reach, b[1], a["p"][0] + reach, b[3])
            out.append((b[0] + sh[0], b[1] + sh[1], b[2] + sh[0], b[3] + sh[1]))
            if a["charge"]:                                # its charge symbol takes room too
                out.append((a["p"][0] + 3.0 + sh[0], a["p"][1] - 8.0 + sh[1], a["p"][0] + 8.0 + sh[0], a["p"][1] - 3.0 + sh[1]))
        return out

    def box_gap(b1, b2):
        dx = max(b1[0] - b2[2], b2[0] - b1[2], 0.0)
        dy = max(b1[1] - b2[3], b2[1] - b1[3], 0.0)
        return math.hypot(dx, dy)

    def contacts_of(k):
        """[(point in a placed species, point in k as k now stands, wanted distance, their open side, k's open side,
        who, (their further open sides, k's further open sides: v47, see _open_sides))]"""
        out = []
        zero = [(0.0, 0.0)] * len(comps)
        now = [sh or (0.0, 0.0) for sh in shifts]
        for ar in arrows:
            ends = [(end, {_owner(comps, g)[0] for g in _spec_atoms(end)}) for end in (ar["from"], ar["to"])]
            spanning = False
            for end, owners in ends:                      # a new bond between k and a placed species
                if len(owners) == 2 and k in owners:
                    other = next(o for o in owners if o != k)
                    spanning = True
                    if shifts[other] is None:
                        continue
                    gk = next(g for g in _spec_atoms(end) if _owner(comps, g)[0] == k)
                    go = next(g for g in _spec_atoms(end) if _owner(comps, g)[0] == other)
                    _, pk, dk = _end_point(comps, {"atom": gk}, zero)
                    _, po, do = _end_point(comps, {"atom": go}, now)
                    out.append((po, pk, bond_gap(ar), do, dk, (k, _owner(comps, gk)[1], other, _owner(comps, go)[1]),
                                (_more_open_sides(comps, {"atom": go}), _more_open_sides(comps, {"atom": gk}))))
            if spanning:
                continue
            (e1, o1), (e2, o2) = ends
            if len(o1) == 1 and len(o2) == 1 and o1 != o2 and k in (o1 | o2):
                mine, theirs = (e1, e2) if k in o1 else (e2, e1)
                other = next(iter(o2 if k in o1 else o1))
                if shifts[other] is None:
                    continue
                _, pk, dk = _end_point(comps, mine, zero, source=mine is e1)
                _, po, do = _end_point(comps, theirs, now, source=theirs is e1)
                out.append((po, pk, 2.1 * BL, do, dk, None,
                            (_more_open_sides(comps, theirs, source=theirs is e1), _more_open_sides(comps, mine, source=mine is e1))))
        return out

    def _fit_targets(cons):
        """For two or more bonds forming between k and ONE placed partner: (normal, [target point per
        pair]) -- each target is the partner's atom moved by the wanted distance along the normal of the
        partner's reacting atoms (the side their open directions face; else the side away from the
        partner's centre). None for fewer than two such bonds."""
        sp = [c0 for c0 in cons if c0[5] is not None]
        if len(sp) < 2 or len({c0[5][2] for c0 in sp}) != 1:
            return None
        po = [c0[0] for c0 in sp]
        a, b = max(((p, q) for p in po for q in po), key=lambda pq: CA._dist(pq[0], pq[1]))
        if CA._dist(a, b) < 1e-6:
            return None
        ax = CA._unit(CA._sub(b, a))
        nrm = (-ax[1], ax[0])
        s = sum(c0[3][0] * nrm[0] + c0[3][1] * nrm[1] for c0 in sp if c0[3])
        if abs(s) < 0.3:
            other = sp[0][5][2]
            sco, sho = comps[other]["scene"], shifts[other]
            cx = sum(v["p"][0] for v in sco.atoms.values()) / len(sco.atoms) + sho[0]
            cy = sum(v["p"][1] for v in sco.atoms.values()) / len(sco.atoms) + sho[1]
            mx_ = sum(p[0] for p in po) / len(po)
            my_ = sum(p[1] for p in po) / len(po)
            s = (mx_ - cx) * nrm[0] + (my_ - cy) * nrm[1]
        if s < 0:
            nrm = (-nrm[0], -nrm[1])
        D = sp[0][2]
        return nrm, [(p[0] + D * nrm[0], p[1] + D * nrm[1]) for p in po]

    def _fit_views(cons, pivot, mirror_ok):
        """The turn (and, for a species without wedges, the mirror) that lays k's reacting atoms onto
        the targets of `_fit_targets` best, by least squares: [(degrees, mirrored)]."""
        ft = _fit_targets(cons)
        if not ft:
            return []
        _, tg = ft
        pk = [c0[1] for c0 in cons if c0[5] is not None]
        mt = (sum(p[0] for p in tg) / len(tg), sum(p[1] for p in tg) / len(tg))
        out = []
        for mirror in ((False, True) if mirror_ok else (False,)):
            q = [((2.0 * pivot[0] - p[0]) if mirror else p[0], p[1]) for p in pk]
            mq = (sum(p[0] for p in q) / len(q), sum(p[1] for p in q) / len(q))
            sxy = sdot = 0.0
            for p, t in zip(q, tg):
                u, w = (p[0] - mq[0], p[1] - mq[1]), (t[0] - mt[0], t[1] - mt[1])
                sxy += u[0] * w[1] - u[1] * w[0]
                sdot += u[0] * w[0] + u[1] * w[1]
            if abs(sxy) + abs(sdot) < 1e-9:
                continue
            out.append((round(math.degrees(math.atan2(sxy, sdot)), 1), mirror))
        return out

    for _ in range(len(comps)):
        progressed = False
        for k in range(len(comps)):
            if shifts[k] is not None or not contacts_of(k):
                continue
            original = comps[k].get("frag")
            sc0 = comps[k]["scene"]
            pivot = (sum(a["p"][0] for a in sc0.atoms.values()) / len(sc0.atoms), sum(a["p"][1] for a in sc0.atoms.values()) / len(sc0.atoms))
            placed_boxes = [b for j in range(len(comps)) if shifts[j] is not None for b in boxes(j, shifts[j])]
            best = None
            views = [(0, False)]
            if turn:
                views = [(r, False) for r in (ROTATIONS if len(sc0.atoms) > 1 else (0,))]
                if len(sc0.atoms) > 2 and not has_wedges(original):
                    views += [(r, True) for r in ROTATIONS]
                # v46: two species that meet at two or more atoms (a Diels-Alder): the view that lays the
                # reacting atoms of this one PARALLEL to those of its partner, at any angle -- the 30-degree
                # steps above miss it by up to 15 degrees, and the pairs then sit at unequal distances
                # (measured 2026-12-12: cyclopentadiene + acrylonitrile, forming bonds 1.8 and 2.6 bond lengths)
                if fit:
                    views += _fit_views(contacts_of(k), pivot, mirror_ok=len(sc0.atoms) > 2 and not has_wedges(original))
            for rot, mirror in views:
                frag = None
                if turn:
                    frag = rotate_fragment(original, rot, pivot, mirror)
                    comps[k]["frag"], comps[k]["scene"] = frag, _scene_of(frag)
                cons = contacts_of(k)
                w_meet = 4.0 if (fit and sum(1 for c0 in cons if c0[5] is not None) >= 2) else 1.0
                po, pk, D, do, dk, _, (more_o, more_k) = cons[0]

                def face(side):                               # 0 face to face, 2 back to back; v47: k may show
                    return min(1.0 + (side[0] * q[0] + side[1] * q[1]) for q in [dk] + more_k)   # any of its open sides
                if do is None and dk is None:
                    fans = [((1.0, 0.0), 0.0)]
                elif do is None:
                    fans = [((-dk[0], -dk[1]), 0.0)]
                elif dk is None:
                    fans = [(side, 0.0) for side in [do] + more_o]
                else:
                    fans = [(side, face(side)) for side in [do] + more_o]
                trials = []
                for u, facing in fans:                        # v47: one fan per open side (one, unless _open_sides gave more)
                    for mult in (1.0, 1.15, 1.3, 1.5, 1.75, 2.0, 2.5):
                        for phi in (0, 15, -15, 30, -30, 45, -45, 60, -60, 75, -75, 90, -90):
                            c, s = math.cos(math.radians(phi)), math.sin(math.radians(phi))
                            d = (u[0] * c - u[1] * s, u[0] * s + u[1] * c)
                            trials.append((mult, phi, facing, (po[0] + D * mult * d[0] - pk[0], po[1] + D * mult * d[1] - pk[1])))
                if len(cons) >= 2:
                    # several contacts (a cycloaddition): the SAME offset for every pair, so the pairs of
                    # atoms sit face to face and the new bonds come out parallel
                    mx = sum(c0[0][0] - c0[1][0] for c0 in cons) / len(cons)
                    my = sum(c0[0][1] - c0[1][1] for c0 in cons) / len(cons)
                    for mult in (1.0, 1.15, 1.3, 1.5):
                        for deg in range(0, 360, 15):
                            trials.append((mult, 0, 0.0, (mx + D * mult * math.cos(math.radians(deg)), my + D * mult * math.sin(math.radians(deg)))))
                    # v46: and the offset that puts every pair at the distance asked for, along the normal
                    # of the partner's reacting atoms (exact, where the 15-degree ring above is not)
                    ft = _fit_targets(cons) if fit else None
                    if ft:
                        nrm, tg = ft
                        for mult in (1.0, 1.15, 1.3, 1.5):
                            tx = sum(p[0] + D * (mult - 1.0) * nrm[0] for p in tg) / len(tg)
                            ty = sum(p[1] + D * (mult - 1.0) * nrm[1] for p in tg) / len(tg)
                            qx = sum(c0[1][0] for c0 in cons if c0[5] is not None) / len(tg)
                            qy = sum(c0[1][1] for c0 in cons if c0[5] is not None) / len(tg)
                            trials.append((mult, 0, 0.0, (tx - qx, ty - qy)))
                for mult, phi, face, sh in trials:
                    gap = min(box_gap(a, b) for a in boxes(k, sh) for b in placed_boxes)
                    cost = sum(abs(math.hypot(q[0] + sh[0] - p[0], q[1] + sh[1] - p[1]) - dd) / BL for p, q, dd, _, _, _, _ in cons)
                    # v46: when two species meet at two or more atoms, every pair at its distance comes before
                    # keeping a species as drawn (measured 2026-12-12: an acrylate kept 30 degrees from its
                    # drawing left one forming bond 2.4 bond lengths long; the fitted turn gave 1.9 and 1.9)
                    cost *= w_meet
                    # v45: across a forming bond the line between the two atoms must run clear of every
                    # OTHER atom (0.55 bond lengths): the arrow follows that line, and an atom on it is
                    # what the head appears to point at (seen 2026-12-12: a thioester turned so the
                    # approach to its carbonyl carbon ran past its S, and the arrow ended at the S).
                    # Not "the nearest atom": beyond one bond length a neighbour of a trigonal carbon is
                    # always nearer than the carbon itself, so that test told no layout from another.
                    for p, q, dd, _, _, who, _ in cons:
                        if who is None:
                            continue
                        kk, kkey, oo, okey = who
                        q2 = (q[0] + sh[0], q[1] + sh[1])
                        for key, a in comps[kk]["scene"].atoms.items():
                            if key != kkey and CA.seg_dist(p, q2, (a["p"][0] + sh[0], a["p"][1] + sh[1])) < 0.55 * BL:
                                cost += 4.0
                                break
                        for key, a in comps[oo]["scene"].atoms.items():
                            ap = (a["p"][0] + shifts[oo][0], a["p"][1] + shifts[oo][1])
                            if key != okey and CA.seg_dist(p, q2, ap) < 0.55 * BL:
                                cost += 4.0
                                break
                    cost += abs(phi) / 60.0 + (mult - 1.0) + 1.6 * face
                    cost += (0.9 + abs(rot) / 360.0) if rot else 0.0
                    cost += 0.5 if mirror else 0.0
                    cost += 1000.0 if gap < MIN_GAP else 0.0
                    if best is None or cost < best[0] - 1e-9:
                        best = (cost, sh, (f"{rot}, seen from the back" if mirror else rot), frag, gap)
                # v50: every trial of this view collided (the reacting atom sat in a cleft of a species that
                # could not be turned -- seen 2026-12-14 on a PLP aldimine re-laid on ChemDraw's own view in
                # pass 2: a methylamine ended 0.15 bond lengths from the C5' CH2). Further out and all round
                # before a collision is accepted; the collision penalty still decides.
                if best is not None and best[4] < MIN_GAP:
                    for u, _f in fans:
                        for mult in (3.0, 3.5, 4.0, 5.0, 6.0):
                            for phi in range(0, 360, 15):
                                c, s = math.cos(math.radians(phi)), math.sin(math.radians(phi))
                                d = (u[0] * c - u[1] * s, u[0] * s + u[1] * c)
                                sh = (po[0] + D * mult * d[0] - pk[0], po[1] + D * mult * d[1] - pk[1])
                                gap = min(box_gap(a, b) for a in boxes(k, sh) for b in placed_boxes)
                                cost = sum(abs(math.hypot(q[0] + sh[0] - p[0], q[1] + sh[1] - p[1]) - dd) / BL
                                           for p, q, dd, _, _, _, _ in cons) * w_meet
                                cost += min(phi, 360 - phi) / 60.0 + (mult - 1.0) + 1.6 * _f
                                cost += (0.9 + abs(rot) / 360.0) if rot else 0.0
                                cost += 0.5 if mirror else 0.0
                                cost += 1000.0 if gap < MIN_GAP else 0.0
                                if cost < best[0] - 1e-9:
                                    best = (cost, sh, (f"{rot}, seen from the back" if mirror else rot), frag, gap)
            if turn:
                comps[k]["frag"], comps[k]["scene"] = best[3], _scene_of(best[3])
            shifts[k], turned[k] = best[1], best[2]
            if best[4] < MIN_GAP and report is not None:
                report.setdefault("collided", []).append(k)
            progressed = True
        if not progressed:
            break
    for k in range(len(comps)):                       # species no arrow reaches: in a row to the right
        if shifts[k] is None:
            placed = [b for j in range(len(comps)) if shifts[j] is not None for b in boxes(j, shifts[j])]
            mine = boxes(k, (0.0, 0.0))
            right = max(b[2] for b in placed)
            mid = (min(b[1] for b in placed) + max(b[3] for b in placed)) / 2.0
            shifts[k] = (right + 2.5 * BL - min(b[0] for b in mine), mid - (min(b[1] for b in mine) + max(b[3] for b in mine)) / 2.0)
    # how well did it come out: every pair of reacting atoms against the distance asked for
    miss = 0.0
    done = [sh for sh in shifts]
    for ar in arrows:
        ends = [(end, {_owner(comps, g)[0] for g in _spec_atoms(end)}) for end in (ar["from"], ar["to"])]
        for end, owners in ends:
            if len(owners) == 1 and ("between" in end or "bond" in end):
                # v45: a bond that forms INSIDE one species (a cyclisation). A layout from a SMILES draws
                # the chain stretched out; measured 2026-12-12 on a neryl cation: the two ends 4 bond
                # lengths apart, the arrow a long arc over the chain. Reported, not hidden.
                ga, gb = _spec_atoms(end)
                k0, ka_ = _owner(comps, ga)
                _, kb_ = _owner(comps, gb)
                if comps[k0]["scene"].bond(ka_, kb_) is None:
                    _, pa, _ = _end_point(comps, {"atom": ga}, done)
                    _, pb, _ = _end_point(comps, {"atom": gb}, done)
                    miss = max(miss, (math.hypot(pa[0] - pb[0], pa[1] - pb[1]) - 2.6 * BL) / BL)
            if len(owners) == 2:
                ga, gb = _spec_atoms(end)
                _, pa, _ = _end_point(comps, {"atom": ga}, done)
                _, pb, _ = _end_point(comps, {"atom": gb}, done)
                miss = max(miss, abs(math.hypot(pa[0] - pb[0], pa[1] - pb[1]) - bond_gap(ar)) / BL)
        (e1, o1), (e2, o2) = ends
        if ("atom" in e1 and "atom" in e2 and e1["atom"] != e2["atom"] and len(o1) == 1 and o1 == o2):
            # v46: an intramolecular attack written atom -> atom forms a bond inside the species: its two ends
            # are held to the same 2.6 bond lengths as a to=between cyclisation, so a chain left stretched
            # out is reported (through the first v46 draft it passed with miss 0.0)
            k0, ka_ = _owner(comps, e1["atom"])
            _, kb_ = _owner(comps, e2["atom"])
            if comps[k0]["scene"].bond(ka_, kb_) is None:
                _, pa, _ = _end_point(comps, {"atom": e1["atom"]}, done)
                _, pb, _ = _end_point(comps, {"atom": e2["atom"]}, done)
                miss = max(miss, (math.hypot(pa[0] - pb[0], pa[1] - pb[1]) - 2.6 * BL) / BL)
        if len(o1) == 1 and len(o2) == 1 and o1 != o2:
            _, pa, _ = _end_point(comps, e1, done)
            _, pb, _ = _end_point(comps, e2, done)
            miss = max(miss, (math.hypot(pa[0] - pb[0], pa[1] - pb[1]) - 2.1 * BL) / BL)
    return shifts, turned, miss


def label_isolated_carbons(frag, hcount):
    """v46: a carbon with NO bond that the generator left without a label is drawn as nothing at all -- a bare
    vertex has no line to show where it is. For a radical carbon ({node id: H count}, e.g. a methyl radical) its
    dot then floats on its own: identity and ruler both passed it (radical verifier, 2026-12-12; v45 let ChemDraw
    write 'CH3' and the dot beside it). Such a carbon is written out with its H count ("CH3"), and radical_site
    puts the dot beside that label."""
    if not hcount:
        return frag
    el = ET.fromstring(frag)
    bonded = {x for b in el.findall("b") for x in (b.get("B"), b.get("E"))}
    changed = False
    for n in el.findall("n"):
        nid = n.get("id")
        if nid not in hcount or nid in bonded or n.find("t") is not None or n.get("Element") not in (None, "6") \
                or not n.get("p"):
            continue
        h = hcount[nid]
        t = ET.SubElement(n, "t", {"p": n.get("p"), "LabelJustification": "Left"})
        ET.SubElement(t, "s", {"font": "3", "size": "10", "face": "96"}).text = "C" + ("H" + (str(h) if h > 1 else "") if h else "")
        n.set("NumHydrogens", str(h))
        changed = True
    return ET.tostring(el, encoding="unicode") if changed else frag


def invisible_atoms(root):
    """Node ids of atoms drawn as NOTHING in a document: no bond in their (top-level) fragment and no label. The
    identity reading counts such an atom although a reader cannot see it, so it is checked on what ChemDraw saved
    (v46, after the floating methyl-radical dot)."""
    out = []

    def walk(el, in_node):
        for ch in el:
            if ch.tag == "fragment" and not in_node:
                bonded = {x for b in ch.findall("b") for x in (b.get("B"), b.get("E"))}
                out.extend(n.get("id") for n in ch.findall("n")
                           if n.get("id") not in bonded and n.find("t") is None and n.get("p"))
            walk(ch, in_node or ch.tag == "n")
    walk(root, False)
    return out


def _reset_label_justification(t):
    """A label of more than one letter on a species that was turned or mirrored loses its own LabelJustification /
    LabelAlignment, so the document's "Auto" decides which side its H goes (rotate_fragment, restore_views)."""
    if t is not None and len("".join(t.itertext()).strip()) > 1:
        t.attrib.pop("LabelJustification", None)
        t.attrib.pop("LabelAlignment", None)


def strip_label_charges(frag):
    """Take a single + or - out of the atom LABELS of a fragment; -> (frag, [(node id, charge)]).
    The caller MUST then tie a charge symbol to each of those atoms (`charge_element`) before
    ChemDraw sees the file: an atom whose label says "O" and that has no charge symbol is read by
    ChemDraw as neutral and its Charge is dropped (measured 2026-12-12: five charged test species
    came back as other compounds, and the identity check said so). A carbon in a chain whose label
    was only there to carry the charge loses the label too."""
    el = ET.fromstring(frag)
    degree, valence = {}, {}
    for b in el.findall("b"):
        order = {"2": 2, "3": 3}.get(b.get("Order") or "1", 1)
        for k in (b.get("B"), b.get("E")):
            degree[k] = degree.get(k, 0) + 1
            valence[k] = valence.get(k, 0) + order
    done = []
    for n in el.findall("n"):
        if n.get("Charge") not in ("1", "-1", "+1"):
            continue
        t = n.find("t")
        if t is None:
            # a charged carbon the generator left bare: in a chain it stays a bare vertex with its
            # charge beside it; at the END of a chain it is written out as C -- but only when it carries
            # no H (cyanide). A terminal CH2(+) written as "C" loses its two H: seen 2026-12-12 on an
            # allylic cation, and the identity check said so. Carbocation and carbanion: 3 bonds' worth.
            if n.get("Element") in (None, "6"):
                h = 3 - valence.get(n.get("id"), 0)
                if degree.get(n.get("id"), 0) <= 1 and n.get("p") and h <= 0:
                    t = ET.SubElement(n, "t", {"p": n.get("p"), "LabelJustification": "Left"})
                    ET.SubElement(t, "s", {"font": "3", "size": "10", "face": "96"}).text = "C"
                    n.set("NumHydrogens", n.get("NumHydrogens") or "0")
                done.append((n.get("id"), int(n.get("Charge"))))
            continue
        runs = list(t.findall("s"))
        last = (runs[-1].text or "").strip() if runs else ""
        if last in ("+", "-"):
            t.remove(runs[-1])
        elif len(last) > 1 and last[-1] in "+-" and last[:-1].isalpha():
            runs[-1].text = last[:-1]                      # "C-" written as one run
        else:
            continue
        done.append((n.get("id"), int(n.get("Charge"))))
        rest = "".join((r.text or "") for r in t.findall("s")).strip()
        if rest == "C" and degree.get(n.get("id"), 0) >= 2 and (n.get("Element") in (None, "6")):
            n.remove(t)
    return ET.tostring(el, encoding="unicode"), done


# ----------------------------------------------------------------------------- faces of a prochiral centre
# v46: a cofactor face. The two hydrogens at C4 of NAD(P)H are enantiotopic: the centre is not a
# stereocentre, so the SMILES cannot say which one moves, the InChIKey cannot see it, and a layout draws
# both as plain lines. A dehydrogenase transfers ONE of them (pro-R or pro-S), and a mechanism figure shows
# it with a wedge or a hash. Which of the two is pro-R depends on the drawing (its positions and wedges),
# so it is computed from the drawing: that H counted as deuterium, the centre's CIP label.
_STEREO_DISPLAY = {"WedgeBegin": (1, False), "WedgeEnd": (1, True), "WedgedHashBegin": (-1, False), "WedgedHashEnd": (-1, True)}


def face_label(smiles, pos, wedges, h):
    """CIP label ("R", "S" or None) of the atom that carries hydrogen `h` when that H is counted as D,
    from DRAWN positions and wedges. smiles: one species (explicit H kept, atom order = the drawing's);
    pos: {atom index: (x, y)} in CDXML coordinates (y down); wedges: {(B atom, E atom): Display} as the
    file writes them."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdCIPLabeler
    from rdkit.Geometry import Point3D
    RDLogger.DisableLog("rdApp.*")
    ps = Chem.SmilesParserParams()
    ps.removeHs = False
    m = Chem.MolFromSmiles(smiles, ps)
    rw = Chem.RWMol(m)
    rw.GetAtomWithIdx(h).SetIsotope(2)
    for a in rw.GetAtoms():
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for (b, e), disp in wedges.items():
        sign, flip = _STEREO_DISPLAY[disp]
        narrow, wide = (e, b) if flip else (b, e)
        bd = rw.GetBondBetweenAtoms(narrow, wide)
        if bd is None:
            continue
        if bd.GetBeginAtomIdx() != narrow:
            bt = bd.GetBondType()
            rw.RemoveBond(narrow, wide)
            rw.AddBond(narrow, wide, bt)
            bd = rw.GetBondBetweenAtoms(narrow, wide)
        bd.SetBondDir(Chem.BondDir.BEGINWEDGE if sign > 0 else Chem.BondDir.BEGINDASH)
    mm = rw.GetMol()
    Chem.SanitizeMol(mm)
    conf = Chem.Conformer(mm.GetNumAtoms())
    for i, (x, y) in pos.items():
        conf.SetAtomPosition(i, Point3D(x, -y, 0.0))           # CDXML y points down
    mm.AddConformer(conf, assignId=True)
    Chem.AssignChiralTypesFromBondDirs(mm)
    Chem.AssignStereochemistry(mm, cleanIt=True, force=True)
    rdCIPLabeler.AssignCIPLabels(mm)
    centre = mm.GetAtomWithIdx(h).GetNeighbors()[0]
    return centre.GetProp("_CIPCode") if centre.HasProp("_CIPCode") else None


def _species_geometry(el, ids):
    """({atom index: (x, y)}, {(B, E): Display}) of one species in a CDXML element; ids: node id per atom."""
    idx = {str(n): i for i, n in enumerate(ids)}
    pos, wedges = {}, {}
    for nd in el.iter("n"):
        if nd.get("id") in idx and nd.get("p"):
            pos[idx[nd.get("id")]] = tuple(float(v) for v in nd.get("p").split()[:2])
    for b in el.iter("b"):
        if b.get("Display") in _STEREO_DISPLAY and b.get("B") in idx and b.get("E") in idx:
            wedges[(idx[b.get("B")], idx[b.get("E")])] = b.get("Display")
    return pos, wedges


def prochiral_plan(comps, prochiral_h):
    """Check a {H atom index: "R" | "S"} request against the SMILES and say what each H is drawn as.
    -> [{"comp": k, "h": local H, "centre": local atom, "want": "R"|"S", "atom": global index, "partner": bool}]
    A partner: the other explicit H on the same centre, drawn on the other face (its label is then the
    opposite one). Exits with the reason when the request cannot be drawn."""
    from rdkit import Chem
    plan = []
    for g, want in (prochiral_h or {}).items():
        g = int(g)
        want = str(want).upper().replace("PRO-", "").replace("PRO", "")
        if want not in ("R", "S"):
            sys.exit(f"ERROR: prochiral H {g}: say R or S (pro-R / pro-S), not {want!r}")
        k, _ = _owner(comps, g)
        local = g - sum(len(c["ids"]) for c in comps[:k])
        ps = Chem.SmilesParserParams()
        ps.removeHs = False
        m = Chem.MolFromSmiles(comps[k]["smiles"], ps)
        a = m.GetAtomWithIdx(local)
        if a.GetAtomicNum() != 1 or a.GetDegree() != 1:
            sys.exit(f"ERROR: prochiral H {g}: atom {g} is not a hydrogen written out in the SMILES ([H]) with one bond.")
        centre = a.GetNeighbors()[0]
        m2 = Chem.RWMol(m)
        m2.GetAtomWithIdx(local).SetIsotope(2)
        Chem.SanitizeMol(m2)
        if not any(si.type == Chem.StereoType.Atom_Tetrahedral and si.centeredOn == centre.GetIdx()
                   for si in Chem.FindPotentialStereo(m2)):
            sys.exit(f"ERROR: prochiral H {g}: its carbon does not become a stereocentre when that H is counted as D "
                     f"(its two hydrogens are not enantiotopic); there is no pro-R / pro-S to draw.")
        plan.append({"comp": k, "h": local, "centre": centre.GetIdx(), "want": want, "atom": g, "partner": False})
    for p in list(plan):
        ps = Chem.SmilesParserParams()
        ps.removeHs = False
        m = Chem.MolFromSmiles(comps[p["comp"]]["smiles"], ps)
        for nb in m.GetAtomWithIdx(p["centre"]).GetNeighbors():
            if nb.GetAtomicNum() == 1 and nb.GetIdx() != p["h"]:
                other = next((q for q in plan if q["comp"] == p["comp"] and q["h"] == nb.GetIdx()), None)
                opp = "S" if p["want"] == "R" else "R"
                if other is None:
                    g0 = sum(len(c["ids"]) for c in comps[:p["comp"]]) + nb.GetIdx()
                    plan.append({"comp": p["comp"], "h": nb.GetIdx(), "centre": p["centre"], "want": opp, "atom": g0, "partner": True})
                elif other["want"] != opp:
                    sys.exit(f"ERROR: prochiral H {p['atom']} and {other['atom']} sit on one carbon and are both asked to be "
                             f"pro-{p['want']}; one of them is pro-R and the other pro-S.")
    return plan


def _set_display(el, ids, centre, h, display):
    """The bond centre-H of one species drawn as `display`, its narrow end on the centre."""
    a, b = str(ids[centre]), str(ids[h])
    for bd in el.iter("b"):
        if {bd.get("B"), bd.get("E")} == {a, b}:
            bd.set("B", a)
            bd.set("E", b)
            bd.set("Display", display)
            return True
    return False


def apply_faces(el, ids_of, plan, smiles_of):
    """Wedge or hash on each planned C-H so that the H drawn is the one asked for. el: a CDXML element
    holding the species; ids_of(k) -> node ids of species k; smiles_of(k) -> its SMILES.
    -> [{"atom", "want", "drawn", "display", "partner"}] as drawn now."""
    for p in plan:
        if p["partner"]:
            continue
        ids = ids_of(p["comp"])
        partners = [q for q in plan if q["comp"] == p["comp"] and q["centre"] == p["centre"] and q is not p]
        for disp, opp in (("WedgeBegin", "WedgedHashBegin"), ("WedgedHashBegin", "WedgeBegin")):
            _set_display(el, ids, p["centre"], p["h"], disp)
            for q in partners:
                _set_display(el, ids, q["centre"], q["h"], opp)
            pos, wedges = _species_geometry(el, ids)
            if face_label(smiles_of(p["comp"]), pos, wedges, p["h"]) == p["want"]:
                break
    return read_faces(el, ids_of, plan, smiles_of)


def read_faces(el, ids_of, plan, smiles_of):
    out = []
    for p in plan:
        ids = ids_of(p["comp"])
        pos, wedges = _species_geometry(el, ids)
        disp = next((d for (b, e), d in wedges.items() if {b, e} == {p["centre"], p["h"]}), None)
        drawn = face_label(smiles_of(p["comp"]), pos, wedges, p["h"]) if disp else None
        out.append({"atom": p["atom"], "want": p["want"], "drawn": drawn, "display": disp, "partner": p["partner"]})
    return out


# ----------------------------------------------------------------------------- stereo after pass 1 (v52)
def drawn_cip(smiles, pos, wedges):
    """{atom index: "R" | "S"} of one species as DRAWN (positions + wedges), and {(i, j): "E" | "Z"} of its double
    bonds; the same machinery as face_label, for every centre at once."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdCIPLabeler
    from rdkit.Geometry import Point3D
    RDLogger.DisableLog("rdApp.*")
    ps = Chem.SmilesParserParams()
    ps.removeHs = False
    m = Chem.MolFromSmiles(smiles, ps)
    rw = Chem.RWMol(m)
    for a in rw.GetAtoms():
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for b in rw.GetBonds():
        b.SetStereo(Chem.BondStereo.STEREONONE)
        b.SetBondDir(Chem.BondDir.NONE)
    for (b, e), disp in wedges.items():
        sign, flip = _STEREO_DISPLAY[disp]
        narrow, wide = (e, b) if flip else (b, e)
        bd = rw.GetBondBetweenAtoms(narrow, wide)
        if bd is None:
            continue
        if bd.GetBeginAtomIdx() != narrow:
            bt = bd.GetBondType()
            rw.RemoveBond(narrow, wide)
            rw.AddBond(narrow, wide, bt)
            bd = rw.GetBondBetweenAtoms(narrow, wide)
        bd.SetBondDir(Chem.BondDir.BEGINWEDGE if sign > 0 else Chem.BondDir.BEGINDASH)
    mm = rw.GetMol()
    Chem.SanitizeMol(mm)
    conf = Chem.Conformer(mm.GetNumAtoms())
    for i, (x, y) in pos.items():
        conf.SetAtomPosition(i, Point3D(x, -y, 0.0))
    mm.AddConformer(conf, assignId=True)
    Chem.AssignChiralTypesFromBondDirs(mm)
    Chem.DetectBondStereochemistry(mm)
    Chem.AssignStereochemistry(mm, cleanIt=True, force=True)
    rdCIPLabeler.AssignCIPLabels(mm)
    cen = {a.GetIdx(): a.GetProp("_CIPCode") for a in mm.GetAtoms() if a.HasProp("_CIPCode")}
    dbl = {(b.GetBeginAtomIdx(), b.GetEndAtomIdx()): b.GetProp("_CIPCode") for b in mm.GetBonds() if b.HasProp("_CIPCode")}
    return cen, dbl


def intended_cip(smiles):
    """{atom: label} and {(i, j): label} the SMILES itself gives (explicit H kept, atom order = the drawing's)."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdCIPLabeler
    RDLogger.DisableLog("rdApp.*")
    ps = Chem.SmilesParserParams()
    ps.removeHs = False
    m = Chem.MolFromSmiles(smiles, ps)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    rdCIPLabeler.AssignCIPLabels(m)
    cen = {a.GetIdx(): a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")}
    dbl = {(b.GetBeginAtomIdx(), b.GetEndAtomIdx()): b.GetProp("_CIPCode") for b in m.GetBonds() if b.HasProp("_CIPCode")}
    return cen, dbl


def _narrow_at(wedges, j):
    out = []
    for (b, e), disp in wedges.items():
        sign, flip = _STEREO_DISPLAY[disp]
        if (e if flip else b) == j:
            out.append((b, e))
    return out


def _clear_display(el, ids, a, b):
    sa, sb = str(ids[a]), str(ids[b])
    for bd in el.iter("b"):
        if {bd.get("B"), bd.get("E")} == {sa, sb} and bd.get("Display") in _STEREO_DISPLAY:
            bd.attrib.pop("Display", None)


def restore_stereo(el, comps, offs, skip=None, avoid=None):
    """v52 (2026-12-15). ChemDraw's Clean Up on pass 1 can (a) drop the wedge of a stereocentre -- measured on a
    hemithioacetal whose wedge sat on the C-H of a hydride arrow -- and (b) move a wedge onto a centre the SMILES
    leaves undefined (a TPP adduct carbon). The drawing then shows another stereoisomer than the SMILES; the identity
    check after pass 2 caught both, but nothing put them right. Here every species is read on ChemDraw's own pass-1
    geometry and compared centre by centre with its SMILES:
      * a centre the SMILES fixes but the drawing shows otherwise (or not at all): its own wedges are taken off and a
        wedge, else a hash, is put on one bond from it (an H first, then a neighbour that is no stereocentre) and the
        whole species is read again -- kept only when that centre is right and no other centre changed;
      * a centre the SMILES leaves open but the drawing fixes: the wedges whose narrow end is on it are taken off;
      * a double bond the SMILES leaves open but the drawing shows as E or Z: drawn crossed (Display="Wavy"), as the
        RDKit / CoordGen layouts already write it (the Indigo layout drew it plain, so the drawing claimed a geometry).
    skip: {(k, local atom)} prochiral centres handled by apply_faces.
    v53: with chemdraw_render.EITHER_STYLE "wavy" (the default) each such double bond is then drawn plain with a wavy
    bond beside it (IUPAC 2006 ST-4.4; chemdraw_render.iupac_wavy_either), never on a bond in `avoid` ({frozenset of
    two node ids}: where a curved arrow starts or ends) nor to a stereocentre; crossed only when no bond may carry it.
    The open double bonds are now found with the explicit H kept (the species' own atom order): v52 parsed without
    them, so an explicit [H] before the bond shifted the indices and that bond was silently left plain.
    -> {"restored", "cleared", "crossed", "wavy", "kept_crossed", "failed"}"""
    rep = {"restored": [], "cleared": [], "crossed": [], "wavy": [], "kept_crossed": [], "failed": []}
    skip = skip or set()
    for k, c in enumerate(comps):
        ids = [str(int(i) + offs[k]) for i in c["ids"]]
        smi = c["smiles"]
        try:
            want_c, want_d = intended_cip(smi)
            pos, wedges = _species_geometry(el, ids)
            got_c, got_d = drawn_cip(smi, pos, wedges)
        except Exception as e:  # noqa: BLE001
            rep["failed"].append({"comp": k + 1, "why": f"not readable: {type(e).__name__}"})
            continue
        from rdkit import Chem
        ps = Chem.SmilesParserParams()
        ps.removeHs = False
        mol = Chem.MolFromSmiles(smi, ps)
        atoms = set(want_c) | set(got_c)
        for j in sorted(atoms):
            if (k, j) in skip or want_c.get(j) == got_c.get(j):
                continue
            pos, wedges = _species_geometry(el, ids)
            for (b, e) in _narrow_at(wedges, j):
                _clear_display(el, ids, b, e)
            if j not in want_c:
                pos, wedges = _species_geometry(el, ids)
                now_c, _ = drawn_cip(smi, pos, wedges)
                (rep["cleared"] if j not in now_c else rep["failed"]).append({"comp": k + 1, "atom": j})
                continue
            nbrs = [n.GetIdx() for n in mol.GetAtomWithIdx(j).GetNeighbors()]
            nbrs.sort(key=lambda n: (mol.GetAtomWithIdx(n).GetAtomicNum() != 1, n in want_c, n))
            ok = False
            for n in nbrs:
                for disp in ("WedgeBegin", "WedgedHashBegin"):
                    _set_display(el, ids, j, n, disp)
                    pos, wedges = _species_geometry(el, ids)
                    now_c, _ = drawn_cip(smi, pos, wedges)
                    others_same = all(now_c.get(x) == got_c.get(x) for x in atoms if x != j and (k, x) not in skip
                                      and want_c.get(x) == got_c.get(x))
                    if now_c.get(j) == want_c[j] and others_same:
                        ok = True
                        break
                    _clear_display(el, ids, j, n)
                if ok:
                    break
            (rep["restored"] if ok else rep["failed"]).append({"comp": k + 1, "atom": j, "want": want_c[j]})
        # double bonds the SMILES leaves open: a plain double bond in 2D always shows a geometry, so every one of them
        # is drawn crossed (reading E/Z off the drawing first missed one bond of a conjugated diene, LTA4)
        import chemdraw_render as C
        open_dbl = []
        for i, j in C.unspecified_double_bonds(smi, keep_h=True):
            si, sj = ids[i], ids[j]
            for bd in el.iter("b"):
                if {bd.get("B"), bd.get("E")} == {si, sj} and bd.get("Order") == "2":
                    open_dbl.append((si, sj, i, j))
                    if bd.get("Display") != "Wavy":
                        bd.set("Display", "Wavy")
                        rep["crossed"].append({"comp": k + 1, "bond": [i, j]})
        if open_dbl and C.EITHER_STYLE == "wavy":
            centres = [ids[si.centeredOn] for si in Chem.FindPotentialStereo(mol)
                       if si.type == Chem.StereoType.Atom_Tetrahedral]
            res = C.iupac_wavy_either(el, [(a, b) for a, b, _, _ in open_dbl], stereo_nodes=centres,
                                      avoid=avoid or ())
            local = {str(ids[x]): x for x in range(len(ids))}
            for r in res:
                if "wavy" in r:
                    rep["wavy"].append({"comp": k + 1, "bond": [local[r["double"][0]], local[r["double"][1]]],
                                        "wavy": [[local.get(x), local.get(y)] for x, y in r["wavy"]]})
                else:
                    rep["kept_crossed"].append({"comp": k + 1, "bond": [local.get(r["double"][0]),
                                                                       local.get(r["double"][1])], "why": r["kept_crossed"]})
    return rep


def _arrow_bond_nodes(arrows, comps, offs):
    """v53: {frozenset(node id, node id)} of the bonds a curved arrow starts or ends on (`bond:` / `between:` ends),
    from the arrows' global atom indices (the species are numbered one after another, explicit H kept)."""
    from rdkit import Chem
    ps = Chem.SmilesParserParams()
    ps.removeHs = False
    starts, n = [], 0
    for c in comps:
        starts.append(n)
        m = Chem.MolFromSmiles(c["smiles"], ps)
        n += m.GetNumAtoms() if m is not None else len(c["ids"])

    def node(g):
        for k in range(len(comps) - 1, -1, -1):
            if g >= starts[k]:
                loc = g - starts[k]
                return str(int(comps[k]["ids"][loc]) + offs[k]) if loc < len(comps[k]["ids"]) else None
        return None
    out = set()
    for ar in arrows or []:
        for end in (ar.get("from") or {}, ar.get("to") or {}):
            pair = end.get("bond") or end.get("between")
            if pair:
                a, b = node(int(pair[0])), node(int(pair[1]))
                if a and b:
                    out.add(frozenset((a, b)))
    return out


# ----------------------------------------------------------------------------- views after Clean Up
def _real_species(root, sc, comps, offs):
    """Each species of ChemDraw's document as a scene of its own (keys = node ids), and its <fragment>."""
    real, frags = [], []
    for k, c in enumerate(comps):
        ids = [str(int(i) + offs[k]) for i in c["ids"]]
        fr = next((f for f in root.iter("fragment") if any(nd.get("id") == ids[0] for nd in f.findall("n"))), None)
        if fr is None or any(i not in sc.atoms for i in ids):
            sys.exit("ERROR: ChemDraw's document no longer has every atom that was sent; nothing drawn.")
        sub = CA.Scene()
        sub.atoms = {i: sc.atoms[i] for i in ids}
        sub.bonds = [b for b in sc.bonds if b["a"] in sub.atoms and b["b"] in sub.atoms]
        real.append({"ids": ids, "scene": sub})
        frags.append(fr)
    return real, frags


def view_change(sent, got, allow_mirror):
    """The turn (and mirror) that takes the positions ChemDraw saved, `got`, back onto those `sent`
    ({node id: (x, y)}, the same ids). -> (degrees, mirrored, rms in pt after the fit). Orthogonal 2-D
    Procrustes about the centroids."""
    keys = [k for k in sent if k in got]
    if len(keys) < 2:
        return 0.0, False, 0.0
    cs = (sum(sent[k][0] for k in keys) / len(keys), sum(sent[k][1] for k in keys) / len(keys))
    cg = (sum(got[k][0] for k in keys) / len(keys), sum(got[k][1] for k in keys) / len(keys))
    best = None
    for mirror in ((False, True) if allow_mirror else (False,)):
        sxy = sxx = 0.0
        for k in keys:
            gx, gy = got[k][0] - cg[0], got[k][1] - cg[1]
            if mirror:
                gx = -gx
            px, py = sent[k][0] - cs[0], sent[k][1] - cs[1]
            sxx += gx * px + gy * py
            sxy += gx * py - gy * px
        th = math.atan2(sxy, sxx)
        c, s_ = math.cos(th), math.sin(th)
        err = 0.0
        for k in keys:
            gx, gy = got[k][0] - cg[0], got[k][1] - cg[1]
            if mirror:
                gx = -gx
            px, py = sent[k][0] - cs[0], sent[k][1] - cs[1]
            err += (gx * c - gy * s_ - px) ** 2 + (gx * s_ + gy * c - py) ** 2
        rms = math.sqrt(err / len(keys))
        if best is None or rms < best[2] - 1e-6:
            best = (math.degrees(th), mirror, rms)
    return best


def restore_views(root, sent_root, comps, offs):
    """Turn (and, for a species with no wedge and only one-letter labels, mirror) each species in `root`
    back to the view it was sent in, about its own centre. A label keeps its offset from its atom (no
    letters are mirrored). -> [species index] that were changed."""
    sent = {nd.get("id"): tuple(float(v) for v in nd.get("p").split()[:2]) for nd in sent_root.iter("n") if nd.get("p")}
    changed = []
    for k, c in enumerate(comps):
        ids = [str(int(i) + offs[k]) for i in c["ids"]]
        fr = next((f for f in root.iter("fragment") if any(nd.get("id") == ids[0] for nd in f.findall("n"))), None)
        if fr is None:
            continue
        nodes = {nd.get("id"): nd for nd in fr.findall("n") if nd.get("p")}
        got = {i: tuple(float(v) for v in nodes[i].get("p").split()[:2]) for i in ids if i in nodes}
        one_letter = all(len("".join(s.text or "" for s in nd.iter("s")).strip()) <= 1 for nd in nodes.values())
        deg, mirror, _ = view_change({i: sent[i] for i in ids if i in sent}, got, allow_mirror=one_letter and not has_wedges(ET.tostring(fr, encoding="unicode")))
        if abs(deg) < 5.0 and not mirror:
            continue
        _turn_nodes(fr, nodes, got, deg, mirror)
        changed.append(k)
    return changed


def _turn_nodes(fr, nodes, got, deg, mirror=False):
    """Turn (and mirror) the nodes of one species' fragment `fr` about the centre of `got` (its atoms' positions);
    labels keep their offset from their atom, a symbol tied to an atom goes with it."""
    if True:
        cg = (sum(p[0] for p in got.values()) / len(got), sum(p[1] for p in got.values()) / len(got))
        cth, sth = math.cos(math.radians(deg)), math.sin(math.radians(deg))
        moved = {}
        for nid, nd in nodes.items():
            x, y = (float(v) for v in nd.get("p").split()[:2])
            gx, gy = x - cg[0], y - cg[1]
            if mirror:
                gx = -gx
            nx, ny = cg[0] + gx * cth - gy * sth, cg[1] + gx * sth + gy * cth
            moved[nid] = (nx - x, ny - y)
            nd.set("p", f"{nx:.2f} {ny:.2f}")
            t = nd.find("t")
            _reset_label_justification(t)          # one fix with rotate_fragment: pass 2 does not clean
            if t is not None:
                if t.get("p"):
                    tx, ty = (float(v) for v in t.get("p").split()[:2])
                    t.set("p", f"{tx + nx - x:.2f} {ty + ny - y:.2f}")
                if t.get("BoundingBox"):
                    v = [float(q) for q in t.get("BoundingBox").split()]
                    t.set("BoundingBox", " ".join(f"{q + (nx - x if i % 2 == 0 else ny - y):.2f}" for i, q in enumerate(v)))
        # a symbol tied to an atom goes with it (it is placed again before pass 2 anyway)
        for g in fr.iter("graphic"):
            r = g.find("represent")
            if r is not None and r.get("object") in moved and g.get("BoundingBox"):
                dx, dy = moved[r.get("object")]
                v = [float(q) for q in g.get("BoundingBox").split()]
                g.set("BoundingBox", " ".join(f"{q + (dx if i % 2 == 0 else dy):.2f}" for i, q in enumerate(v)))


def pass2_turn_search(root, comps, offs, arrows, fold=True):
    """v51: the best single turn of one species (not the first) in 30-degree steps on ChemDraw's document, each laid out
    again on its label boxes (turn=False, real=True). -> (worst pair off, document, scene, fragments, shifts, species,
    degrees) of the best turn that collides with nothing, or None."""
    best = None
    for kk in range(1, len(comps)):
        for deg in range(30, 360, 30):
            trial = copy.deepcopy(root)
            if not turn_species(trial, comps, offs, kk, deg):
                continue
            sc_t = CA.scene_from_cdxml(trial)
            real_t, frags_t = _real_species(trial, sc_t, comps, offs)
            rep_t = {}
            sh_t, _, miss_t = layout(real_t, arrows, turn=False, real=True, fit=fold, report=rep_t)
            if rep_t.get("collided"):
                continue
            if best is None or miss_t < best[0] - 1e-9:
                best = (miss_t, trial, sc_t, frags_t, sh_t, kk, deg)
    return best


def turn_species(root, comps, offs, k, deg):
    """v51: turn species k of ChemDraw's document by `deg` about its own centre (never mirrored). -> True if done."""
    ids = [str(int(i) + offs[k]) for i in comps[k]["ids"]]
    fr = next((f for f in root.iter("fragment") if any(nd.get("id") == ids[0] for nd in f.findall("n"))), None)
    if fr is None:
        return False
    nodes = {nd.get("id"): nd for nd in fr.findall("n") if nd.get("p")}
    got = {i: tuple(float(v) for v in nodes[i].get("p").split()[:2]) for i in ids if i in nodes}
    if not got:
        return False
    _turn_nodes(fr, nodes, got, deg, False)
    return True


# ----------------------------------------------------------------------------- the step
def abbrev_how(nd):
    """What ChemDraw stored for an abbreviation's label node (the <n> of the CDXML it saved, or None), in words.
    v45b: by what ChemDraw's Warning SAYS (as chemdraw_render.label_trap_report reads it). Through v45 any
    Warning read as "parsed into atoms, invalid valence" -- also "ChemDraw can't interpret this label" on
    'Ado', which ChemDraw keeps as plain text with no atoms behind it (seen 2026-12-12)."""
    kind = (nd.get("NodeType") if nd is not None else None) or "atom"
    warn = (nd.get("Warning") or "") if nd is not None else ""
    if kind == "Unspecified":
        if "interpret" in warn:
            return "ChemDraw could not interpret the text and keeps it as plain text (no atoms behind it)"
        return "ChemDraw parsed the text into atoms" + (" and marks an invalid valence" if "invalid valence" in warn
                                                        else f" and says \"{warn}\"" if warn else "")
    # v46 (abbrev): a Nickname is no longer only ChemDraw's own -- this tool sends a registered group as a
    # Nickname holding its expansion; the build report says which (stored_group / same_constitution)
    return {"Nickname": "stored as a nickname with a group's atoms behind the text",
            "GenericNickname": "kept as a generic label"}.get(kind, f"stored as {kind}")


def build(smiles, arrows, out, fmt="PNG", colour="black", lone_pairs=True, keep=None, verbose=True, timeout=600, abbrev=None,
          style="author", fold=True, prochiral_h=None, final_render=True, head_size=None, no_clean=False, explain=None):
    """-> report dict. Writes `out`, and the ChemDraw document as `<out stem>.cdxml` (or `keep`).
    head_size (v47, opt-in, for drawing candidates): another head for this style's curved arrows -- a HeadSize
    (800) or "HeadSize/ArrowheadCenterSize/ArrowheadWidth", written for 0.60 pt lines (`curly_arrows.set_head`).
    None, the default, is the style's own head; it is in force for this call only.
    `fold` (v46, default on): a species in which an arrow closes a ring is drawn folded on that ring,
    and two species that meet at two or more atoms are set face to face (see `fold_layout`, `layout`);
    False draws every species from its SMILES layout as through v45.
    prochiral_h (v46): {H atom index: "R" | "S"} -- that explicit H is drawn as the pro-R / pro-S one, with
    a wedge or a hash at its carbon (an NAD(P)H C4).

    `final_render=False` (2026-12-12, for mechanism_cascade): pass 2 is not run. `out` is not written
    (it may be None); `keep` is the document with the arrows as THIS tool wrote it on pass 1's geometry,
    and the identity and the ruler are read from that document. The caller renders it with ChemDraw
    itself, inside a larger document, and measures again what ChemDraw saved -- so each structure is
    drawn by ChemDraw twice, not three times."""
    if not final_render and not keep:
        sys.exit("ERROR: build(final_render=False) needs `keep`: the document is all it produces")
    import chemdraw_render as C
    import cdxml_scheme as S
    if colour not in COLOURS:
        sys.exit(f"ERROR: --colour {colour!r}: one of {', '.join(COLOURS)}")
    try:
        CA.set_style(style)                  # v45: "author" (default) or "circled"
        CA.set_head(style, head_size)        # v47: None puts the style's own head back
    except ValueError as e:
        sys.exit(f"ERROR: {e}")
    for n, a in enumerate(arrows):
        for end in (a["from"], a["to"]):
            if "atom" not in end and len(set(_spec_atoms(end))) != 2:
                sys.exit(f"ERROR: arrow {n + 1}: a bond needs two different atoms")
    tmp = tempfile.mkdtemp(prefix="mechstep_")
    pass2_turn, stereo_fix = None, None        # v52: in the report even on a path that skips them
    try:
        # v46: a ring that closes inside one species -> that species is drawn folded on the ring
        inside, across = forming_pairs(smiles, arrows) if fold else ({}, {})
        partners = flexible_partners(smiles, across)
        prefer = {k: bond_preferences(smiles, arrows, k) for k in set(inside) | set(partners)}
        comps = _build_components(smiles, tmp, abbrev, folds=inside, prefer=prefer, partners=partners)
        crossed = C.unspecified_double_bonds(smiles)
        if crossed and verbose:
            how = ("each is drawn plain with a WAVY bond beside it (IUPAC 2006 ST-4.4); ChemDraw's own SMILES of the "
                   "drawing will still say E or Z for it" if C.EITHER_STYLE == "wavy" else
                   "ChemDraw draws them CROSSED, which in a mechanism reads as a strike-through")
            print(f"  WARNING: double bond(s) {', '.join(f'{i}={j}' for i, j in crossed)} can be E or Z and the SMILES "
                  f"does not say which: {how}. Write / and \\ in the SMILES if the geometry is known.")
        for n, a in enumerate(arrows):
            for end in (a["from"], a["to"]):
                for g in _spec_atoms(end):
                    _owner(comps, g)
            if "bond" in a["from"]:
                # v45: electrons come out of a bond that EXISTS. A "bond" between two atoms that are not
                # bonded is a place a bond forms -- right for a head, meaningless for a tail. Seen
                # 2026-12-12: a mistyped tail (the methyl instead of the alkene carbon) was drawn
                # without a word, and the ruler passed it.
                (ka, ia), (kb, ib) = (_owner(comps, g) for g in a["from"]["bond"])
                if ka != kb or comps[ka]["scene"].bond(ia, ib) is None:
                    sys.exit(f"ERROR: arrow {n + 1} starts on bond {a['from']['bond'][0]}-{a['from']['bond'][1]}, "
                             f"but those two atoms are not bonded. Electrons leave an existing bond or a lone "
                             f"pair (from=atom:i); 'between:i-j' is for where a bond FORMS, at the head.")
        # v46: the face of a prochiral centre, set BEFORE the layout (a species with a wedge is then turned,
        # never mirrored) and read again on every document ChemDraw hands back
        plan = prochiral_plan(comps, prochiral_h)
        faces = []
        for k in sorted({p["comp"] for p in plan}):
            el = ET.fromstring(comps[k]["frag"])
            mine = [p for p in plan if p["comp"] == k]
            faces += apply_faces(el, lambda _k, c=comps[k]: c["ids"], mine, lambda _k, c=comps[k]: c["smiles"])
            comps[k]["frag"] = ET.tostring(el, encoding="unicode")
        bad = [f for f in faces if f["drawn"] != f["want"]]
        if bad:
            sys.exit(f"ERROR: prochiral H {', '.join(str(f['atom']) for f in bad)}: no wedge or hash on its bond draws it as "
                     f"the face asked for. Nothing drawn.")
        shifts, turned, miss0 = layout(comps, arrows, fit=fold)
        body, offs = [], []
        for k, c in enumerate(comps):
            off = (k + 1) * 1000
            offs.append(off)
            frag = S.transform(c["frag"], 1.0, shifts[k][0], shifts[k][1], off)
            # the charge symbols, tied to their atoms, inside the fragment (ChemDraw keeps the Charge then)
            extra = ""
            for m, (nid, q) in enumerate(c["charged"]):
                at = c["scene"].atoms[nid]["p"]
                g = CA.charge_element((at[0] + shifts[k][0] + 5.4, at[1] + shifts[k][1] - 5.5), q, int(nid) + off, off + 900 + m)
                extra += ET.tostring(g, encoding="unicode")
            # v46: the dot of each radical, as ChemDraw's own symbol tied to its atom (ChemDraw re-sets it on
            # Clean Up; without it the radical was lost or written into a label as "•H2C")
            for m, (nid, nrad) in enumerate(c.get("radicals", [])):
                if nrad != 1:
                    continue
                d0 = CA.radical_site(c["scene"], nid)
                g = CA.radical_element((d0[0] + shifts[k][0], d0[1] + shifts[k][1]), int(nid) + off, off + 950 + m)
                extra += ET.tostring(g, encoding="unicode")
            if extra:
                cut = frag.rindex("</fragment>")
                frag = frag[:cut] + extra + frag[cut:]
            body.append(frag)
        body, _ = S.place_on_page(body)
        s_path = os.path.join(tmp, "structures.cdxml")
        open(s_path, "w", encoding="utf-8").write(S.wrap_document(body, list(S.BASE_COLORS)))
        # v46: a known group goes INSIDE its label as the expansion, the way ChemDraw writes its own nicknames,
        # so that ChemDraw keeps it instead of reading the text. Put in after the page is laid out: the
        # expansion is not drawn, and must not take room on the page.
        if any(ab["group"] for c in comps for ab in c["abbrev"].values()):
            sprolog, sroot = M.load(s_path)
            attach_groups(sroot, comps, offs, tmp, which="known")
            M.save(s_path, sprolog, sroot)
        p1 = os.path.join(tmp, "pass1.cdxml")
        # v46: ChemDraw's Clean Up straightens a folded chain out again (measured 2026-12-12: a neryl cation
        # laid out with its reacting carbons 1.0 bond length apart came back 3.6 apart), and it turns a ring
        # (a cyclopentadiene set parallel to its dienophile came back turned, the forming bonds 2.8 bond
        # lengths long). Such a step goes through pass 1 untidied; its layout already has the ACS bond length.
        any_fold = any(c.get("fold") and c["fold"]["engine"] for c in comps)
        face_to_face = bool(fold) and any(len(v) >= 2 for v in across.values())
        clean1 = not (any_fold or face_to_face or no_clean)
        C.render(cdxml_in=s_path, out=os.path.join(tmp, "pass1.png"), clean=clean1, verbose=False,
                 readback="off", keep_chemdraw_cdxml=p1, timeout=timeout)
        if not os.path.exists(p1):
            sys.exit("ERROR: ChemDraw did not hand back its document after pass 1; the arrows cannot be placed "
                     "without its label boxes. Nothing drawn.")
        prolog, root = M.load(p1)
        sent_root = M.load(s_path)[1]
        # v45: ChemDraw's Clean Up can re-bind a charge symbol to ANOTHER atom. Measured 2026-12-12 on a
        # diphosphate: the minus of one P-O(-) moved to the P=O of the other phosphorus, which ChemDraw
        # itself then marked "invalid valence"; with Clean Up off it stayed put. Every charge is put back
        # on the atom it was sent on (pass 2 does not clean, so it stays there), and the count is reported.
        want, sym_for = {}, {}
        for k, c in enumerate(comps):
            for nd in ET.fromstring(c["frag"]).iter("n"):
                want[str(int(nd.get("id")) + offs[k])] = int(nd.get("Charge") or 0)
            for m, (nid, _q) in enumerate(c["charged"]):
                sym_for[str(offs[k] + 900 + m)] = str(int(nid) + offs[k])
        rebound = 0
        for nd in root.iter("n"):
            nid = nd.get("id")
            if nid in want and int(nd.get("Charge") or 0) != want[nid]:
                if want[nid]:
                    nd.set("Charge", str(want[nid]))
                else:
                    nd.attrib.pop("Charge", None)
                nd.attrib.pop("Warning", None)
                rebound += 1
        for g in root.iter("graphic"):
            r = g.find("represent")
            if r is not None and r.get("attribute") == "Charge" and g.get("id") in sym_for \
                    and r.get("object") != sym_for[g.get("id")]:
                r.set("object", sym_for[g.get("id")])
        # v46: the same for radicals -- the attribute on the atom and the dot tied to it
        rad_nodes, dot_for = {}, {}
        for k, c in enumerate(comps):
            for m, (nid, nrad) in enumerate(c.get("radicals", [])):
                rad_nodes[str(int(nid) + offs[k])] = nrad
                if nrad == 1:
                    dot_for[str(offs[k] + 950 + m)] = str(int(nid) + offs[k])
        rad_rebound = 0
        for nd in root.iter("n"):
            if rad_nodes.get(nd.get("id")) == 1 and nd.get("Radical") != "Doublet":
                nd.set("Radical", "Doublet")
                rad_rebound += 1
        for g in root.iter("graphic"):
            r = g.find("represent")
            if r is not None and r.get("attribute") == "Radical" and g.get("id") in dot_for \
                    and r.get("object") != dot_for[g.get("id")]:
                r.set("object", dot_for[g.get("id")])
                rad_rebound += 1
        # v52: stereo read back on ChemDraw's pass-1 geometry and put right where Clean Up lost or moved a wedge
        pass2_turn = None
        skip_pc = {(p["comp"], p["centre"]) for p in (plan or [])}
        stereo_fix = restore_stereo(root, comps, offs, skip=skip_pc, avoid=_arrow_bond_nodes(arrows, comps, offs))
        if verbose and any(stereo_fix[x] for x in ("restored", "cleared", "crossed", "wavy", "kept_crossed", "failed")):
            print(f"  stereo after pass 1: {len(stereo_fix['restored'])} centre(s) given back their wedge, "
                  f"{len(stereo_fix['cleared'])} wedge(s) taken off a centre the SMILES leaves open, "
                  f"{len(stereo_fix['wavy'])} open double bond(s) given a wavy bond (IUPAC), "
                  f"{len(stereo_fix['kept_crossed'])} kept crossed, {len(stereo_fix['failed'])} not put right")
        # v46: ChemDraw's Clean Up may move the hydrogens of a prochiral centre; the face is read on ITS
        # document and the wedge and hash swapped when it no longer draws the H asked for
        ids_of = lambda kk: [str(int(i) + offs[kk]) for i in comps[kk]["ids"]]
        smiles_of = lambda kk: comps[kk]["smiles"]
        faces_swapped = 0
        if plan:
            now = read_faces(root, ids_of, plan, smiles_of)
            if any(f["drawn"] != f["want"] for f in now):
                faces_swapped = sum(1 for f in now if f["drawn"] != f["want"])
                apply_faces(root, ids_of, plan, smiles_of)
        # v46: a label of no known group that ChemDraw could NOT read ("can't interpret this label", or text
        # parsed into atoms with an invalid valence) becomes a label for an unspecified group R before pass 2,
        # text kept: ChemDraw keeps that (measured), and the file no longer claims atoms the text never meant.
        # A text ChemDraw read cleanly (its own "Ac", "Me", a generic "R") is left as ChemDraw has it.
        p1_nodes = {nd.get("id"): nd for nd in root.iter("n")}
        for k, c in enumerate(comps):
            for nid, ab in c["abbrev"].items():
                nd = p1_nodes.get(str(int(nid) + offs[k]))
                if nd is not None and not ab["group"] and nd.get("Warning"):
                    ab["unspecified"] = nd.get("Warning")
        if any(ab.get("unspecified") for c in comps for ab in c["abbrev"].values()):
            attach_groups(root, comps, offs, tmp, which="unspecified")
        sc = CA.scene_from_cdxml(root)
        # the distances between the species, set again on ChemDraw's own label boxes. With ONE species
        # nothing is moved, and the first reading stands (v45: it was dropped, so a stretched-out chain
        # whose ends must meet passed as "face to face").
        miss = miss0
        restored = []
        # v46: a single species is measured again on ChemDraw's geometry too (nothing is moved): a fold
        # that did not survive pass 1 must not pass on the reading taken before ChemDraw saw it
        if len(comps) > 1 or inside:
            real, frags = _real_species(root, sc, comps, offs)
            # atom indices of the arrows -> the same atoms, by their position in the SMILES
            rep2 = {}
            sh2, _, miss = layout(real, arrows, turn=False, real=True, fit=fold, report=rep2)
            if rep2.get("collided"):
                # v50: said, not drawn silently -- no clear place was found for these species
                print(f"  WARNING: species {', '.join(str(k + 1) for k in rep2['collided'])} could not be placed clear of "
                      f"the others on ChemDraw's own view; look at the figure (a view turned back below may fix it).")
            if miss > 0.25 and len(comps) > 1:
                # v46: ChemDraw's Clean Up can turn or mirror a whole species, undoing the view the layout
                # chose (measured 2026-12-12: two phenoxyl radicals turned so that the carbons that bond no
                # longer faced each other -- the first species mirrored, the second turned 30 degrees; the
                # reacting atoms then ended 0.95 bond lengths off). Each species is turned back to the view
                # that was sent, ChemDraw's own tidying inside it kept, and the result kept only if the
                # reacting atoms then come closer. Not only when the step would be reported (> 0.8): at
                # 0.36 off, the two radical carbons of a phenol coupling ended 2.77 bond lengths apart, past
                # the 2.6 at which the ruler still reads a gap as a forming bond, and the meeting fishhooks
                # were flagged as pointing at nothing.
                trial = copy.deepcopy(root)
                turned_back = restore_views(trial, sent_root, comps, offs)
                if turned_back:
                    sc_t = CA.scene_from_cdxml(trial)
                    real_t, frags_t = _real_species(trial, sc_t, comps, offs)
                    sh_t, _, miss_t = layout(real_t, arrows, turn=False, real=True, fit=fold)
                    # ... and only when the views turned back put the reacting atoms nearly face to face. A
                    # step whose own layout was already off (a cycloaddition: 0.73 bond lengths before
                    # ChemDraw, 0.96 after) is NOT brought under the 0.8 at which it is reported.
                    if miss_t < miss - 0.2 and miss_t <= 0.5:
                        root, sc, frags, sh2, miss, restored = trial, sc_t, frags_t, sh_t, miss_t, turned_back
            if miss > 0.8 and len(comps) > 1:
                # v51: still far off after the views were turned back: one species at a time (not the first), turned in
                # 30-degree steps on ChemDraw's own drawing (never mirrored), laid out again on ChemDraw's label boxes;
                # the turn that brings the worst pair closest is kept when it gains 0.2 bond lengths and collides with
                # nothing. Seen 2026-12-14 (citrate synthase, both His drawn on Enz): the lower imidazole's N ended
                # 2.85 bond lengths from the enol O-H it takes, 1.90 asked for, and the arrow looped round the label.
                best_t = pass2_turn_search(root, comps, offs, arrows, fold)
                if best_t is not None and best_t[0] <= miss - 0.2:
                    print(f"  pass 2: species {best_t[5] + 1} turned {best_t[6]} degrees on ChemDraw's drawing (the worst "
                          f"pair {miss:.2f} -> {best_t[0]:.2f} bond lengths off)")
                    pass2_turn = {"species": best_t[5] + 1, "degrees": best_t[6], "before": round(miss, 2),
                                  "after": round(best_t[0], 2)}
                    miss, root, sc, frags, sh2 = best_t[0], best_t[1], best_t[2], best_t[3], best_t[4]
            for fr, (dx, dy) in zip(frags, sh2):
                if abs(dx) > 0.01 or abs(dy) > 0.01:
                    M.shift(fr, dx, dy)
            sc = CA.scene_from_cdxml(root)

        def node(g):
            k, key = _owner(comps, g)
            nid = str(int(key) + offs[k])
            if nid not in sc.atoms:
                sys.exit(f"ERROR: ChemDraw's document no longer has the node of atom {g}; nothing drawn.")
            return nid

        def conv(end):
            if "atom" in end:
                return {"atom": node(end["atom"])}
            key = "bond" if "bond" in end else "between"
            return {key: [node(g) for g in end[key]]}

        specs = [dict(a, **{"from": conv(a["from"]), "to": conv(a["to"])}) for a in arrows]
        top = max([int(x.get("id")) for x in root.iter() if (x.get("id") or "").isdigit()] + [0])
        page = root.find("page")
        # Each charge first RESERVES the place it would take with no arrow on the page (upper right,
        # as ChemDraw sets it), so the arrows and lone pairs keep off it; once they are placed, the
        # charge takes the first place that is clear of them -- nearly always the one it reserved.
        # (Seen 2026-12-12 without the reservation: an arrow took the upper right of a hydroxide O
        # and its minus ended straight above the O, where it reads as a macron.)
        n_charged = sum(1 for a in sc.atoms.values() if a["charge"])
        charges = []
        for g in root.iter("graphic"):
            r = g.find("represent")
            if r is not None and r.get("attribute") == "Charge" and r.get("object") in sc.atoms:
                charges.append((g, r.get("object")))
        sc.symbols = [sy for sy in sc.symbols if sy["kind"] not in ("Plus", "Minus", "CirclePlus", "CircleMinus")]
        rr = CA.CIRCLE_R if CA.STYLES[CA.STYLE]["circled"] else 2.2
        fixed = {}
        if not CA.STYLES[CA.STYLE]["anion_lone_pair"]:
            # circled-charge preset: an anion's arrow leaves its circled charge, so the charge is placed FIRST and the
            # arrow starts from it (no lone-pair dots)
            for sp in specs:
                key = str(sp["from"].get("atom")) if "atom" in sp["from"] else None
                if key in sc.atoms and sc.atoms[key]["charge"] < 0 and sp.get("lone_pair") is not True:
                    tgt = CA._anchor(sc, sp["to"], "to", source=sp["from"])["pt"]
                    fixed.setdefault(key, CA.charge_site(sc, key, toward=tgt))
                    sp["from"] = dict(sp["from"], from_charge=fixed[key])
        held = []
        for _, key in charges:
            c = fixed.get(key) or CA.charge_site(sc, key)
            held.append({"kind": "Reserved", "box": (c[0] - rr, c[1] - rr, c[0] + rr, c[1] + rr)})
        # v46: radical dots. A fishhook FROM a radical leaves its dot, so that dot is placed first, facing
        # where the electron goes; every other dot reserves its place as a charge does.
        dots = []
        for g in root.iter("graphic"):
            r = g.find("represent")
            if r is not None and r.get("attribute") == "Radical" and g.get("SymbolType") == "Electron" and r.get("object") in sc.atoms:
                dots.append((g, r.get("object")))
        sc.symbols = [sy for sy in sc.symbols if sy["kind"] != "Electron"]
        dot_fixed = {}
        dotted = {key for _, key in dots}
        for sp in specs:
            key = str(sp["from"].get("atom")) if "atom" in sp["from"] else None
            if sp.get("kind") == "1e" and key in dotted:
                tgt = CA._anchor(sc, sp["to"], "to", source=sp["from"], kind="1e")["pt"]
                dot_fixed.setdefault(key, CA.radical_site(sc, key, toward=tgt))
                sp["from"] = dict(sp["from"], from_dot=dot_fixed[key])
        for _, key in dots:
            c = dot_fixed.get(key) or CA.radical_site(sc, key)
            held.append({"kind": "Reserved", "box": (c[0] - 2.2, c[1] - 2.2, c[0] + 2.2, c[1] + 2.2), "owner": key})
        sc.symbols += held
        trace = [] if explain else None
        try:
            placed = CA.place(sc, specs, lone_pairs=lone_pairs, trace=trace)
        except ValueError as e:
            sys.exit(f"ERROR: {e}")
        if explain:
            # v1.1: opt-in record of what place() saw and weighed (examples/explain_arrow_placement.py draws it)
            smiles_index = {}
            for g in range(sum(len(c["ids"]) for c in comps)):
                k, key = _owner(comps, g)
                nid = str(int(key) + offs[k])
                if nid in sc.atoms:
                    smiles_index[nid] = g
            with open(explain, "w", encoding="utf-8") as fh:
                json.dump({"smiles": smiles, "bond_length_pt": sc.bl, "smiles_index_of_node": smiles_index,
                           "atoms": {k: {"p": list(a["p"]), "box": list(a["box"]) if a["box"] else None,
                                         "el": a["el"], "charge": a["charge"]} for k, a in sc.atoms.items()},
                           "bonds": [{"a": b["a"], "b": b["b"], "order": b["order"]} for b in sc.bonds],
                           "symbols": [{"kind": sy["kind"], "box": list(sy["box"])} for sy in sc.symbols],
                           "arrows": trace}, fh, indent=1)
        sc.symbols = [sy for sy in sc.symbols if sy["kind"] != "Reserved"]
        ink = []
        for c in placed:
            ink += CA.thin(c["arc"], 1.0) + c["head_poly"]
            if c["lp"]:
                ink += list(c["lp"]["ends"]) + [c["lp"]["centre"]]
        n_symbols = n_moved = 0
        for g, key in charges:
            v = [float(q) for q in g.get("BoundingBox").split()]
            c = fixed.get(key) or CA.charge_site(sc, key, extra=ink, loops=[pc["arc"] for pc in placed] if fold else ())
            if CA._dist(c, (v[0], v[1])) > 0.8:
                n_moved += 1
            g.set("BoundingBox", f"{c[0]:.2f} {c[1]:.2f} {c[0] - abs(v[0] - v[2]):.2f} {c[1]:.2f}")
            sc.symbols.append({"kind": "Charge", "box": (c[0] - rr, c[1] - rr, c[0] + rr, c[1] + rr)})
            n_symbols += 1
        n_dots = 0
        for g, key in dots:
            c = dot_fixed.get(key) or CA.radical_site(sc, key, extra=ink)
            g.set("BoundingBox", f"{c[0]:.2f} {c[1]:.2f} {c[0] - 9.0:.2f} {c[1]:.2f}")
            sc.symbols.append({"kind": "Electron", "box": (c[0] - 2.2, c[1] - 2.2, c[0] + 2.2, c[1] + 2.2)})
            n_dots += 1
        cidx = M.ensure_colour(root, COLOURS[colour]) if COLOURS[colour] else None
        for e in CA.elements(placed, colour=cidx, first_id=top + 1):
            page.append(e)
        final = os.path.join(tmp, "with-arrows.cdxml")
        M.save(final, prolog, root)
        if final_render:
            out = os.path.abspath(out)
            keep = keep or os.path.splitext(out)[0] + ".cdxml"
            C.render(cdxml_in=final, out=out, fmt=fmt, clean=False, verbose=verbose, readback="off",
                     keep_chemdraw_cdxml=keep, timeout=timeout)
            if not os.path.exists(keep):
                shutil.copy(final, keep)
        else:
            out = os.path.abspath(out) if out else None
            shutil.copy(final, keep)
        # identity: what the finished drawing reads as, against the SMILES it was asked for
        abbrev_report = []
        if DUMMY.search(smiles):
            # What ChemDraw holds for each abbreviation, read from the document it saved (v45 measured what it
            # made of bare texts; see ABBREVIATIONS). v46: a known group must come back as the Nickname that
            # was sent, holding the same atoms; then the identity is checked WITH the group written out, on
            # both sides: the SMILES with its * replaced by the group, against the saved file read with its
            # labels expanded (stereo of the group included). A text of no known group is still taken away
            # on both sides, as in v45.
            _, saved = M.load(keep)
            saved_nodes = {x.get("id"): x for x in saved.iter("n")}
            groups, drop, expand = [], [], []
            for k, c in enumerate(comps):
                for nid, ab in (c.get("abbrev") or {}).items():
                    key = str(int(nid) + offs[k])
                    nd = saved_nodes.get(key)
                    kind = (nd.get("NodeType") if nd is not None else None) or "atom"
                    stored, sane = stored_group(nd) if nd is not None else (None, True)
                    kept = None
                    if ab["group"]:
                        kept = kind == "Nickname" and same_constitution(stored, ab["group"])
                        how = (f"stored as a ChemDraw nickname holding {ab['what']} (the group's atoms, as sent)" if kept else
                               f"NOT kept as sent: ChemDraw stored it as {kind}" + (f" holding {stored}" if stored else "")
                               + "; exit status 2")
                        if kept and nd is not None and nd.get("Warning"):
                            # e.g. SEnz: the group holds a generic R, and ChemDraw says it cannot compute a formula
                            how += f" (ChemDraw notes: {nd.get('Warning').rstrip('.')})"
                        groups.append(ab["group"])
                        expand.append(key)
                    else:
                        if ab.get("unspecified") and kind == "Nickname":
                            how = (f"ChemDraw could not read '{ab['text']}' as a group ({ab['unspecified'].rstrip('.')}); "
                                   f"stored as a label for an unspecified group R. Give the group to have it written "
                                   f"out: --abbrev '{ab['text']}=<group SMILES starting with *>'")
                        elif kind in ("Nickname", "Fragment") and stored and sane:
                            how = f"ChemDraw read the text as its own abbreviation and stores {stored}; not checked against an intended group"
                        elif kind == "GenericNickname":
                            how = "kept as a generic label of ChemDraw's own (no structure behind it)"
                        elif nd is not None and kind == "Unspecified":
                            # o-checks: worded by what the Warning SAYS (can't interpret -> plain text; invalid
                            # valence -> parsed into atoms)
                            how = abbrev_how(nd) + (f"; it stores {stored}" if stored and "parsed" in abbrev_how(nd) else "")
                        elif nd is not None and nd.get("Warning"):
                            how = f"ChemDraw: {nd.get('Warning').rstrip('.')}" + (f"; it stores {stored}" if stored else "")
                        else:
                            how = f"stored as {kind}"
                        groups.append(None)
                        drop.append(key)
                    abbrev_report.append({"text": ab["text"], "group": ab["group"], "what": ab["what"], "chemdraw": kind,
                                          "stored": stored, "kept": kept, "how": how})
            expected = C.expected_identities(smiles=expand_smiles(smiles, groups))
            keys = read_keys_expanded(keep, drop_ids=drop, group_ids=expand)
            ident = C.compare_keys(keys, expected)["status"] if keys and expected else "unread"
        else:
            rd = C.offline_read(keep)
            expected = C.expected_identities(smiles=smiles)
            ident = C.compare_keys(rd["keys"], expected)["status"] if rd.get("ok") and expected else "unread"
        rep = CA.audit_file(keep, style=CA.STYLE)
        # v46: what ChemDraw SAVED -- every radical still a radical with its dot tied to it, every prochiral H
        # on the face asked for, and the two fishhooks of each new bond meeting there
        _, saved_root = M.load(keep)
        dots_saved = {}
        for g in saved_root.iter("graphic"):
            r = g.find("represent")
            if r is not None and r.get("attribute") == "Radical" and g.get("SymbolType") == "Electron":
                dots_saved[r.get("object")] = dots_saved.get(r.get("object"), 0) + 1
        rad_lost = []
        for nd in saved_root.iter("n"):
            if rad_nodes.get(nd.get("id")) == 1 and (nd.get("Radical") != "Doublet" or dots_saved.get(nd.get("id"), 0) != 1):
                rad_lost.append(nd.get("id"))
        rad_lost += [nid for nid, v in rad_nodes.items() if v == 1 and not any(nd.get("id") == nid for nd in saved_root.iter("n"))]
        invisible = invisible_atoms(saved_root)
        faces_final = read_faces(saved_root, ids_of, plan, smiles_of) if plan else []
        pairs = CA.fishhook_pairs(arrows)
        apart = CA.fishhooks_apart(placed, pairs)
        report = {
            "out": out, "cdxml": keep, "species": len(comps), "arrows": len(placed), "turned": turned,
            "charges": {"atoms": n_charged, "drawn_as_symbols": n_symbols, "moved": n_moved,
                        "put_back_after_clean_up": rebound},
            "layout_miss_bl": round(miss, 2),
            # v46: species drawn folded on the ring an arrow closes ({species index: depictor}), and the
            # ones for which no folded drawing read back clean ({species index: why})
            "folded": {k: c["fold"]["engine"] for k, c in enumerate(comps) if c.get("fold") and c["fold"]["engine"]},
            "not_folded": {k: c["fold"]["why"] for k, c in enumerate(comps) if c.get("fold") and not c["fold"]["engine"]},
            # v46: a TRANS double bond on a ring of fewer than 8 atoms that an arrow closes (the step as written
            # cannot happen; the drawing is still the SMILES)
            "trans_in_ring": {k: c["fold"]["why"].split("; TRANS ", 1)[1] for k, c in enumerate(comps)
                              if c.get("fold") and c["fold"]["engine"] and "; TRANS " in c["fold"]["why"]},
            "crossed_double_bonds": crossed,
            "stereo_after_pass1": stereo_fix, "pass2_turn": pass2_turn,
            "style": CA.STYLE,
            "abbreviations": abbrev_report,
            # v45: what each arrow is MEANT to do, checked against where it ended (the ruler cannot: it
            # reads any drawing, without the spec). 1-based arrow numbers.
            "intent": {"points_at_another_atom": [n + 1 for n, c in enumerate(placed) if c["parts"].get("wrong_target", 0) > 0],
                       "crosses_its_own_bond": [n + 1 for n, c in enumerate(placed) if c["parts"].get("own_bond", 0) > 0],
                       # v46: an arc round the far side of the letter its two bonds share (reads as circled)
                       "encircles_a_label": [n + 1 for n, c in enumerate(placed) if c["parts"].get("wrap", 0) > 0],
                       "fishhooks_apart": [[n + 1, m + 1] for n, m in apart],
                       "face_wrong": [f["atom"] for f in faces_final if f["drawn"] != f["want"]]},
            # v46
            "radicals": {"atoms": sum(1 for v in rad_nodes.values() if v == 1), "drawn_as_dots": n_dots,
                         "fishhooks_from_dot": sum(1 for sp in specs if sp["from"].get("from_dot")),
                         "put_back_after_clean_up": rad_rebound, "lost": rad_lost,
                         "not_drawn": sum(1 for v in rad_nodes.values() if v != 1)},
            "fishhook_pairs": [[n + 1, m + 1] for n, m in pairs],
            "invisible_atoms": invisible,
            "prochiral_h": faces_final, "faces_swapped_after_clean_up": faces_swapped,
            "views_turned_back_after_clean_up": restored,
            "identity": ident,
            "ruler": {k: v for k, v in rep.items() if k != "per_arrow"},
            "per_arrow": [{"angle": c["angle"], "length_pt": round(c["length"], 1), "chord_bl": round(c["chord_bl"], 2),
                           "lone_pair": bool(c["lp"]), "kind": c["kind"], "shape": c.get("shape", "arc"),
                           "cost": {k: round(v, 1) for k, v in c["parts"].items() if abs(v) > 0.05 and k != "room"}}
                          for c in placed],
        }
        if verbose:
            for n, r in enumerate(report["per_arrow"]):
                what = (f"S-shaped curve ({'asked for' if arrows[n].get('shape') == 's' else 'the best arc crossed a bond, a label or an arrow, or went the long way round'};"
                        f" a ChemDraw curve object)" if r["shape"] == "s" else f"{r['angle']} deg arc")
                print(f"  arrow {n + 1}: {what}, {r['length_pt']} pt long ({r['chord_bl']} bond lengths end to end)"
                      + (", from a drawn lone pair" if r["lone_pair"] else "") + (", fishhook" if r["kind"] == "1e" else "")
                      + (f"; could not avoid: {r['cost']}" if any(k not in ('angle',) for k in r["cost"]) else ""))
            if any(turned):
                print("  species turned to face their partner (degrees, in SMILES order): " + "; ".join(str(t) for t in turned))
            for k, eng in report["folded"].items():
                if comps[k]["fold"].get("with_partner"):
                    print(f"  species {k + 1} drawn in the shape it has in the ring it closes WITH its partner (an s-cis "
                          f"diene; depictor: {eng}), and set face to face with that partner")
                else:
                    print(f"  species {k + 1} drawn FOLDED on the ring its arrow closes (depictor: {eng}); the two atoms "
                          f"that bond sit about one bond length apart")
            for k, why in report["not_folded"].items():
                print(f"  species {k + 1} could not be drawn folded ({why}); its usual layout is used")
            for k, why in report["trans_in_ring"].items():
                print(f"  WARNING: species {k + 1}: TRANS {why}. Check the step.")
            if n_charged:
                print(f"  charges: {n_charged} charged atom(s), {n_symbols} drawn as a symbol beside the atom"
                      + (f" ({n_moved} not where ChemDraw first put it: clear of bonds, labels and arrows)" if n_moved else "")
                      + (f"; ChemDraw's Clean Up had moved {rebound} charge(s) to another atom -- put back" if rebound else ""))
            if miss > 0.8:
                print(f"  LAYOUT: the reacting atoms could not be put face to face (the worst pair is {miss:.1f} bond lengths "
                      f"from where it should be). A structure laid out from a SMILES cannot always be -- two species "
                      f"meeting at several atoms, or a chain that has to be drawn FOLDED for a ring to close: draw this "
                      f"step's structures by hand in ChemDraw. Exit status 2.")
            for ab in abbrev_report:
                print(f"  abbreviation '{ab['text']}': {ab['how']}.")
            if any(ab["group"] for ab in abbrev_report):
                print("  (the identity below is checked with the known groups written out, stereo included; a label of no "
                      "known group is taken away on both sides)")
            rad = report["radicals"]
            if rad["atoms"] or rad["not_drawn"]:
                print(f"  radicals: {rad['atoms']} atom(s) with one unpaired electron, {rad['drawn_as_dots']} drawn as ChemDraw's "
                      f"radical dot, {rad['fishhooks_from_dot']} fishhook(s) leaving a dot"
                      + (f"; ChemDraw's Clean Up had dropped or moved {rad_rebound} -- put back" if rad_rebound else "")
                      + (f"; {rad['not_drawn']} with two or more unpaired electrons (a carbene) NOT drawn as dots" if rad["not_drawn"] else ""))
                if rad["lost"]:
                    print(f"  RADICAL: in the document ChemDraw saved, atom node(s) {rad['lost']} are no longer a radical with "
                          f"one dot. Exit status 2.")
            if report["invisible_atoms"]:
                print(f"  INVISIBLE: in the document ChemDraw saved, atom node(s) {report['invisible_atoms']} have no bond and "
                      f"no label -- drawn as nothing, though the identity reading counts them. Exit status 2.")
            for f in report["prochiral_h"]:
                print(f"  face: H {f['atom']} is drawn as the pro-{f['drawn']} hydrogen ({f['display']}; asked pro-{f['want']}"
                      + (", the other H of that carbon" if f["partner"] else "") + ")"
                      + ("" if f["drawn"] == f["want"] else "  <-- FACE WRONG, exit status 2"))
            if restored:
                print(f"  ChemDraw's Clean Up had turned species {[k + 1 for k in restored]} away from their partner; turned back "
                      f"to the view that was sent (the reacting atoms now {miss:.1f} bond lengths from where they should be)")
            if faces_swapped:
                print(f"  face: ChemDraw's Clean Up had moved the hydrogens of {faces_swapped} prochiral H(s); wedge and hash swapped")
            it = report["intent"]
            if it["fishhooks_apart"]:
                print(f"  INTENT: fishhook pair(s) {it['fishhooks_apart']} make one bond but do not meet there. Exit status 2.")
            if it["points_at_another_atom"] or it["crosses_its_own_bond"] or it["encircles_a_label"]:
                print("  INTENT: " + "; ".join(
                    ([f"arrow(s) {it['points_at_another_atom']} end nearer another atom than the one they are meant for"]
                     if it["points_at_another_atom"] else []) +
                    ([f"arrow(s) {it['crosses_its_own_bond']} cross the bond they start from (reads as a strike-through)"]
                     if it["crosses_its_own_bond"] else []) +
                    ([f"arrow(s) {it['encircles_a_label']} go round the letter their two bonds share (reads as a circled atom)"]
                     if it["encircles_a_label"] else [])) + ". No placement avoided it here. Exit status 2.")
            f = rep["flags"]
            said = ", ".join(f"{k} {v}" for k, v in list(f.items()) + list(rep["page_flags"].items()) if v) or "none"
            print(f"  ruler on the finished drawing: {rep['arrows']} curved arrows, {rep['unread']} not followed, flags: {said}")
            print(f"  identity of the drawn species against the SMILES: {ident}")
            print(f"  editable ChemDraw document: {keep}")
        return report
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def _s_curve_step(out, sent):
    """SN2 with the hydroxide arrow asked as an S (shape=s). `sent`: gets the CurvePoints written to pass 2,
    so the selftest can see whether ChemDraw moved them."""
    real = CA.elements

    def spy(placed, **kw):
        els = real(placed, **kw)
        for e in els:
            if e.tag == "curve":
                sent["pts"] = e.get("CurvePoints")
            elif e.tag == "arrow":
                sent["arc_tail"] = e.get("Tail3D")
        return els
    CA.elements = spy
    try:
        return build("[OH-].CBr", [parse_arrow("from=atom:0,to=atom:1,shape=s"), parse_arrow("from=bond:1-2,to=atom:2")],
                     out, verbose=False)
    finally:
        CA.elements = real


def _selftest_head_size(check):
    """v47: `head_size` reaches the arrows that are written, the default head is untouched, and nothing is left
    over for the next call. No ChemDraw: pass 1 is stood in for by a copy of the document that would be sent
    (label boxes estimated instead of ChemDraw's), and pass 2 is not run."""
    import chemdraw_render as C
    from _resolve import resolve
    if not os.path.exists(resolve("CHEM_INDIGO_PY", ".indigovenv", "bin", "python")):
        print("  NOT RUN  head_size through build(): the Indigo venv is not found (set $CHEM_SKILL_HOME)")
        return
    real = C.render

    def stand_in(cdxml_in=None, keep_chemdraw_cdxml=None, **kw):
        shutil.copy(cdxml_in, keep_chemdraw_cdxml)
        return {}
    tmp = tempfile.mkdtemp(prefix="mechstep_head_")
    arrows = ["from=atom:0,to=atom:1", "from=bond:1-2,to=atom:2"]

    def heads(name, **kw):
        keep = os.path.join(tmp, name + ".cdxml")
        build("[OH-].CBr", [parse_arrow(x) for x in arrows], None, keep=keep, final_render=False, verbose=False, **kw)
        _, root = M.load(keep)
        els = [e for e in root.iter("arrow") if e.get("AngularSize")]
        return [(e.get("HeadSize"), e.get("ArrowheadCenterSize"), e.get("ArrowheadWidth")) for e in els], \
               [(e.get("Tail3D"), e.get("Head3D"), e.get("AngularSize")) for e in els]
    C.render = stand_in
    try:
        f0, g0 = heads("f0", style="circled")
        f8, g8 = heads("f8", style="circled", head_size=800)
        f3, _ = heads("f3", style="circled", head_size="790/671/248")
        f1, _ = heads("f1", style="circled")
        a0, _ = heads("a0")
        a6, _ = heads("a6", head_size=600)
        a1, _ = heads("a1")
        check("head_size (v47): without it the heads are the styles' own -- circled 833/671/248, author 800/700/200",
              f0 == [("833", "671", "248")] * 2 and a0 == [("800", "700", "200")] * 2)
        check("head_size: 800 in the circled-charge style writes 800/644/248 on both arrows, placed exactly as before; "
              "'790/671/248' is written as given",
              f8 == [("800", "644", "248")] * 2 and g8 == g0 and f3 == [("790", "671", "248")] * 2)
        check("control: the next call without head_size has the default head again (nothing is left over), in "
              "either style; a head_size differs from it",
              f1 == f0 and a1 == a0 and f8 != f0 and a6 == [("600", "525", "200")] * 2)
        try:
            heads("bad", style="circled", head_size="big")
            check("head_size: a value that is not a number is refused", False)
        except SystemExit as e:
            check("head_size: a value that is not a number is refused", "head" in str(e))
    finally:
        C.render = real
        CA.set_head("circled", None)
        CA.set_head("author", None)
        CA.set_style("author")
        shutil.rmtree(tmp, ignore_errors=True)


def _selftest_stereo_v52(check):
    """v52, no ChemDraw: the two ways ChemDraw's Clean Up spoiled stereo on pass 1, and the Indigo layout's plain
    double bond, are made by hand on a generated document; restore_stereo must put each right, and the drawing reads
    wrong before it does [controls]. Last, a crossed bond must read as 'not given' in the identity check."""
    import chemdraw_render as C
    old_style = C.EITHER_STYLE
    tmp = tempfile.mkdtemp(prefix="mechstep_v52_")
    try:
        def doc(smi):
            comps = _build_components(smi, tmp)
            root = ET.fromstring("<CDXML><page>" + comps[0]["frag"] + "</page></CDXML>")
            return root, comps
        def drawn(root, comps):
            ids = [str(i) for i in comps[0]["ids"]]
            pos, wedges = _species_geometry(root, ids)
            return drawn_cip(comps[0]["smiles"], pos, wedges)
        # 1. a wedge lost (the centre carries an explicit H that an arrow uses, as GAPDH's hemithioacetal C1)
        root, comps = doc("[H][C@@](C)(O)CC")
        for bd in root.iter("b"):
            bd.attrib.pop("Display", None)
        lost = drawn(root, comps)[0].get(1)
        rep = restore_stereo(root, comps, [0])
        back = drawn(root, comps)[0].get(1)
        want = intended_cip(comps[0]["smiles"])[0].get(1)
        check("v52 stereo after pass 1: a centre whose wedge Clean Up dropped is given one back, drawn as the SMILES "
              f"[control: unreadable before] ({lost} -> {back}, want {want})", lost is None and back == want and len(rep["restored"]) == 1)
        # 2. a wedge put on a centre the SMILES leaves open (a TPP adduct carbon)
        root, comps = doc("CC(O)CC")
        ids = [str(i) for i in comps[0]["ids"]]
        _set_display(root, ids, 1, 2, "WedgeBegin")
        before = drawn(root, comps)[0].get(1)
        rep = restore_stereo(root, comps, [0])
        after = drawn(root, comps)[0].get(1)
        check(f"v52 stereo after pass 1: a wedge on a centre the SMILES leaves open is taken off [control: {before} before]",
              before in ("R", "S") and after is None and len(rep["cleared"]) == 1)
        # 3. a double bond the SMILES leaves open: v53 (default) plain with ONE wavy bond beside it (IUPAC 2006
        #    ST-4.4); CSS_EITHER_STYLE=crossed gives v52's crossed bond back [control]
        def marks(root):
            crossed = [bd for bd in root.iter("b") if bd.get("Order") == "2" and bd.get("Display") == "Wavy"]
            wavy1 = [bd for bd in root.iter("b") if bd.get("Order", "1") == "1" and bd.get("Display") == "Wavy"]
            return crossed, wavy1
        def touches(bd, root):
            dbl = [x for x in root.iter("b") if x.get("Order") == "2"]
            return any({bd.get("B"), bd.get("E")} & {x.get("B"), x.get("E")} for x in dbl)
        try:
            C.EITHER_STYLE = "crossed"
            root, comps = doc("CCC=CCO")
            restore_stereo(root, comps, [0])
            xc, xw = marks(root)
        finally:
            C.EITHER_STYLE = old_style
        C.EITHER_STYLE = "wavy"              # v53 ships the wavy mark opt-in; the checks below test it explicitly
        root, comps = doc("CCC=CCO")
        ids = [str(i) for i in comps[0]["ids"]]
        rep = restore_stereo(root, comps, [0])
        crossed, wavy1 = marks(root)
        check("v53 open C=C: plain double bond with one wavy bond beside it (IUPAC ST-4.4) [control: crossed style "
              f"gives {len(xc)} crossed, {len(xw)} wavy]", not crossed and len(wavy1) == 1 and touches(wavy1[0], root)
              and len(rep["wavy"]) == 1 and len(xc) == 1 and not xw)
        # 3b. never next to a stereocentre: on C[C@H](O)C=CC the mark goes on the far end
        r2, c2 = doc("C[C@H](O)C=CC")
        i2 = [str(i) for i in c2[0]["ids"]]
        rep2 = restore_stereo(r2, c2, [0])
        _, w2 = marks(r2)
        check("v53 the wavy bond never joins the double bond to a stereocentre (C[C@H](O)C=CC: not on C1-C3) "
              f"[{[(b.get('B'), b.get('E')) for b in w2]}]",
              len(w2) == 1 and i2[1] not in (w2[0].get("B"), w2[0].get("E")) and len(rep2["wavy"]) == 1)
        # 3c. never on a bond a curved arrow uses: the same bond in `avoid` moves the mark to the other end
        r3, c3 = doc("CCC=CCO")
        i3 = [str(i) for i in c3[0]["ids"]]
        first = tuple(sorted(int(x) for x in rep["wavy"][0]["wavy"][0]))
        restore_stereo(r3, c3, [0], avoid={frozenset((i3[first[0]], i3[first[1]]))})
        _, w3 = marks(r3)
        moved = len(w3) == 1 and {w3[0].get("B"), w3[0].get("E")} != {i3[first[0]], i3[first[1]]}
        check(f"v53 the wavy mark avoids a bond an arrow starts or ends on (moved off {first})", moved)
        # 3d. v52 fault: an explicit [H] before the open bond shifted the indices and the bond was left PLAIN
        r4, c4 = doc("[H]OCC=CC")
        rep4 = restore_stereo(r4, c4, [0])
        x4, w4 = marks(r4)
        old = C.unspecified_double_bonds("[H]OCC=CC")
        check(f"v53 an explicit [H] before the open bond no longer hides it (H kept: "
              f"{C.unspecified_double_bonds('[H]OCC=CC', keep_h=True)}, v52's parse: {old}) [control: v52 indices differ]",
              len(rep4["wavy"]) + len(rep4["kept_crossed"]) == 1 and (len(w4) == 1 or len(x4) == 1)
              and C.unspecified_double_bonds("[H]OCC=CC", keep_h=True) != old)
        # 4. ... and the wavy-marked bond reads as 'not given' in the identity check; against an E SMILES it does
        #    not [control]
        p = os.path.join(tmp, "crossed.cdxml")
        open(p, "w").write(ET.tostring(root, encoding="unicode"))
        keys = C.offline_read(p)["keys"]
        same = C.compare_keys(keys, C.expected_identities(smiles="CCC=CCO"))["status"]
        ctrl = C.compare_keys(keys, C.expected_identities(smiles="CC/C=C/CO"))["status"]
        check(f"v52/v53 identity: a wavy-marked C=C reads the same as the SMILES that leaves it open ({same}); against an E SMILES "
              f"it does not [control: {ctrl}]", same == "same" and ctrl != "same")
    except Exception as e:  # noqa: BLE001
        check(f"v52 stereo checks ran ({type(e).__name__}: {e})", False)
    finally:
        C.EITHER_STYLE = old_style
        shutil.rmtree(tmp, ignore_errors=True)


def selftest():
    # v47: without ChemDraw the checks that draw nothing still run (through v46 the whole selftest was skipped
    # here, so the "NOT RUN ... only the checks below ran" branch further down was never reached)
    ok = []

    def check(name, cond):
        ok.append(bool(cond))
        print(("  PASS  " if cond else "  FAIL  ") + name)

    _selftest_head_size(check)               # v47: needs no ChemDraw

    check("split: a dot inside brackets does not split", split_components("[OH-].CBr") == ["[OH-]", "CBr"])
    check("parse: bond and atom ends", parse_arrow("from=bond:1-2,to=atom:2") == {"kind": "2e", "from": {"bond": [1, 2]}, "to": {"atom": 2}})
    try:
        parse_arrow("from=atom:1")
        check("parse: an arrow without a target is refused", False)
    except ValueError:
        check("parse: an arrow without a target is refused", True)
    try:
        bad_shape = False
        parse_arrow("from=atom:0,to=atom:1,shape=zigzag")
    except ValueError:
        bad_shape = True
    check("parse (v45): shape=s / shape=arc are read, another shape is refused",
          parse_arrow("from=atom:0,to=atom:1,shape=s").get("shape") == "s" and parse_arrow("from=atom:0,to=atom:1,shape=arc").get("shape") == "arc"
          and bad_shape)
    refused_s = 0
    for extra in ("side=1", "angle=120"):
        try:
            parse_arrow(f"from=atom:0,to=atom:1,shape=s,{extra}")
        except ValueError:
            refused_s += 1
    check("parse (v46): shape=s with side= or angle= is refused before ChemDraw is asked; shape=arc keeps them [control]",
          refused_s == 2 and parse_arrow("from=atom:0,to=atom:1,shape=arc,side=1").get("side") == 1)
    _selftest_stereo_v52(check)             # v52: needs no ChemDraw
    tmp = tempfile.mkdtemp(prefix="mechstep_st_")
    # v46 test steps: a Diels-Alder and a neryl-cation cyclisation (atom indices in SMILES order)
    da = [parse_arrow("from=bond:0-1,to=between:0-5"), parse_arrow("from=bond:2-3,to=bond:1-2"),
          parse_arrow("from=bond:5-6,to=between:6-3")]
    ner = [parse_arrow("from=bond:1-3,to=between:3-9")]
    import chemdraw_render as C
    have, detail = C.chemdraw_available()
    try:
        if not have:
            raise RuntimeError("no ChemDraw")
        r = build("[OH-].CBr", [parse_arrow("from=atom:0,to=atom:1"), parse_arrow("from=bond:1-2,to=atom:2")],
                  os.path.join(tmp, "sn2.png"), verbose=False)
        check("SN2: drawn, two arrows, both followed by the ruler", os.path.getsize(r["out"]) > 2000 and r["ruler"]["arrows"] == 2 and r["ruler"]["unread"] == 0)
        check("SN2: no flag on the finished drawing", r["ruler"]["flagged"] == 0)
        check("SN2: the drawn species are the SMILES", r["identity"] == "same")
        check("SN2: the hydroxide arrow starts from a drawn lone pair", r["per_arrow"][0]["lone_pair"] and not r["per_arrow"][1]["lone_pair"])
        r = build("O.[H]Cl", [parse_arrow("from=atom:0,to=atom:1"), parse_arrow("from=bond:1-2,to=atom:2")],
                  os.path.join(tmp, "hcl.png"), verbose=False)
        check("proton transfer with an explicit H: drawn, no flag", r["ruler"]["arrows"] == 2 and r["ruler"]["flagged"] == 0)
        r = build("BrBr", [parse_arrow("from=bond:0-1,to=atom:0,kind=1e"), parse_arrow("from=bond:0-1,to=atom:1,kind=1e")],
                  os.path.join(tmp, "br2.png"), verbose=False)
        root = M.load(r["cdxml"])[1]
        halves = [a.get("ArrowheadHead") for a in root.iter("arrow")]
        check("homolysis: two fishhooks, no lone pair added", sorted(h[:4] for h in halves) == ["Half", "Half"] and not any(p["lone_pair"] for p in r["per_arrow"]))
        # the charge of every species is drawn the same way, and is still there: a label without its
        # charge text and without a symbol made ChemDraw DROP the charge (seen 2026-12-12 on five species;
        # the identity check caught it), and a carbanion the generator left without a label got none
        r = build("[C-]#N.CC=O", [parse_arrow("from=atom:0,to=atom:3"), parse_arrow("from=bond:3-4,to=atom:4")],
                  os.path.join(tmp, "cn.png"), verbose=False)
        check("cyanide + aldehyde: the charge is a symbol beside the atom and the species are still the SMILES",
              r["charges"]["atoms"] == 1 and r["charges"]["drawn_as_symbols"] == 1 and r["identity"] == "same")
        check("cyanide + aldehyde: no flag, and the two species face each other", r["ruler"]["flagged"] == 0 and r["layout_miss_bl"] <= 0.8)
        # a step this tool CANNOT lay out says so instead of handing over a tidy-looking wrong picture
        r = build("C1=CC=CC1.C=CC#N", da, os.path.join(tmp, "da0.png"), verbose=False, fold=False)
        # v52: since v51 the pass-2 turn search can rescue this step even without the fit (measured 0.96 -> 0.11 with
        # v51 and v52 alike); the control is that the step is NOT face to face on its own: either it is reported, or
        # the report shows that the turn search was what brought it there
        t2 = r.get("pass2_turn") or {}
        check("control: without v46's face-to-face fit (fold=False) a cycloaddition is not face to face by itself -- "
              f"reported (layout miss over 0.8) or rescued only by v51's pass-2 turn ({t2.get('before')} -> {t2.get('after')})",
              r["layout_miss_bl"] > 0.8 or (t2.get("before") or 0) > 0.8)
        # v46: the dienophile turned (at any angle) so its C=C lies parallel to the diene's ends, both forming
        # bonds at the distance asked for; Clean Up is not run on the structures (it turned the ring)
        r = build("C1=CC=CC1.C=CC#N", da, os.path.join(tmp, "da.png"), verbose=False)
        sc_ = CA.load_scene(r["cdxml"])
        nd = sorted(sc_.atoms, key=int)
        v1 = CA._sub(sc_.atoms[nd[5]]["p"], sc_.atoms[nd[0]]["p"])
        v2 = CA._sub(sc_.atoms[nd[6]]["p"], sc_.atoms[nd[3]]["p"])     # both forming bonds read diene -> dienophile
        par = CA._angle_between(CA._unit(v1), CA._unit(v2))
        check(f"Diels-Alder (v46): face to face, forming bonds {math.hypot(*v1) / BL:.2f} and {math.hypot(*v2) / BL:.2f} bond lengths, "
              f"{par:.0f} deg apart; no flag; drawn as the SMILES",
              r["layout_miss_bl"] <= 0.8 and par <= 25.0 and r["ruler"]["flagged"] == 0 and r["identity"] == "same")
        # v45: a diphosphate keeps its three charges on the atoms they were sent on (ChemDraw's Clean Up moved one)
        r = build("CC(C)=CCOP(=O)([O-])OP(=O)([O-])[O-]", [parse_arrow("from=bond:4-5,to=atom:5")],
                  os.path.join(tmp, "dmapp.png"), verbose=False)
        check("DMAPP: three charges, the species is still DMAPP after ChemDraw's Clean Up", r["identity"] == "same" and r["charges"]["atoms"] == 3)
        # v45: a 1,2-methyl shift is drawn as a short arc onto the cation, no flag
        r = build("C[C+](C)C(C)(C)C", [parse_arrow("from=bond:3-4,to=between:4-1")], os.path.join(tmp, "me.png"), verbose=False)
        check("1,2-methyl shift: no flag, no intent problem", r["ruler"]["flagged"] == 0 and not r["intent"]["points_at_another_atom"])
        # v45: a ring closing inside one chain drawn stretched out is REPORTED
        r = build("CC(C)=CCC/C(C)=C\\[CH2+]", ner, os.path.join(tmp, "ner0.png"), verbose=False, fold=False)
        check("control: a cyclisation inside a stretched-out chain (fold=False) is REPORTED (layout miss over 0.8)", r["layout_miss_bl"] > 0.8)
        # v46: by default the chain is drawn FOLDED on the ring it closes, and stays folded through ChemDraw
        r = build("CC(C)=CCC/C(C)=C\\[CH2+]", ner, os.path.join(tmp, "ner.png"), verbose=False)
        sc_ = CA.load_scene(r["cdxml"])
        nd = sorted(sc_.atoms, key=int)
        gap = CA._dist(sc_.atoms[nd[3]]["p"], sc_.atoms[nd[9]]["p"]) / BL
        check(f"neryl -> alpha-terpinyl (v46): drawn folded, the reacting carbons {gap:.2f} bond lengths apart in ChemDraw's "
              f"document; no flag; drawn as the SMILES",
              0 in r["folded"] and gap <= 1.3 and r["layout_miss_bl"] <= 0.8
              and r["ruler"]["flagged"] == 0 and r["identity"] == "same" and not r["intent"]["points_at_another_atom"])
        # v46: an intramolecular Pictet-Spengler: folded, and the ring bond the arrow leaves is drawn DOUBLE
        r = build("C=[NH+]CCc1ccc(O)c(O)c1", [parse_arrow("from=atom:10,to=bond:9-10"), parse_arrow("from=bond:9-11,to=between:11-0"),
                                                parse_arrow("from=bond:0-1,to=atom:1")], os.path.join(tmp, "ps.png"), verbose=False)
        sc_ = CA.load_scene(r["cdxml"])
        nd = sorted(sc_.atoms, key=int)
        b911 = sc_.bond(nd[9], nd[11])
        check("Pictet-Spengler (v46): folded, the ring bond the arrow leaves is a drawn double bond, no flag, drawn as the SMILES",
              0 in r["folded"] and b911 is not None and b911["order"] == 2 and r["layout_miss_bl"] <= 0.8
              and r["ruler"]["flagged"] == 0 and r["identity"] == "same")
        # v46: a [3,3] (Claisen) drawn on its six-membered ring; the arrow from C-O onto O=C does not go round the O
        r = build("C=CCOC=C", [parse_arrow("from=bond:0-1,to=bond:1-2"), parse_arrow("from=bond:2-3,to=bond:3-4"),
                               parse_arrow("from=bond:4-5,to=between:5-0")], os.path.join(tmp, "cl.png"), verbose=False)
        check("Claisen (v46): folded, no arrow encircles the O, no flag, drawn as the SMILES",
              0 in r["folded"] and not r["intent"]["encircles_a_label"] and r["layout_miss_bl"] <= 0.8
              and r["ruler"]["flagged"] == 0 and r["identity"] == "same")
        # v45: an abbreviation (* in the SMILES) is drawn as its text, and what ChemDraw stored it as is reported.
        # v46: a known group is STORED as that group -- a Nickname holding the diphosphate (v45 code: ChemDraw parsed
        # "OPP" into O, P, P with an invalid valence) -- and the saved file, read with the label expanded, is DMAPP
        from rdkit import Chem
        from rdkit.Chem import inchi
        key = lambda s: inchi.MolToInchiKey(Chem.MolFromSmiles(s))
        r = build("CC(C)=CC*", [parse_arrow("from=bond:4-5,to=atom:5")], os.path.join(tmp, "opp.png"), verbose=False, abbrev=["OPP"])
        ab = r["abbreviations"]
        check("abbreviation: 'OPP' is stored as a ChemDraw nickname holding the diphosphate (not O, P, P)",
              [a["text"] for a in ab] == ["OPP"] and ab[0]["chemdraw"] == "Nickname" and ab[0]["kept"] is True)
        check("abbreviation: the saved file, label expanded, reads back as DMAPP (identity with the group written out)",
              r["identity"] == "same"
              and read_keys_expanded(r["cdxml"], group_ids=[]) == [key("CC(C)=CCOP(=O)(O)OP(=O)(O)O")])
        # v46: 'Ad' in a biosynthetic scheme is adenosyl; ChemDraw on its own stores ITS adamantyl. Sent as a
        # Nickname holding 5'-deoxyadenosyl it keeps ours, stereo included
        r = build("C[S+](C)*.[O-]c1ccccc1", [parse_arrow("from=atom:4,to=atom:0"), parse_arrow("from=bond:0-1,to=atom:1")],
                  os.path.join(tmp, "ad.png"), verbose=False, abbrev=["Ad"])
        ab = r["abbreviations"]
        check("abbreviation: 'Ad' is stored as 5'-deoxyadenosyl (not ChemDraw's adamantyl), stereo read back",
              ab[0]["kept"] is True and r["identity"] == "same"
              and key(expand_smiles("C[S+](C)*", [ABBREVIATIONS["Ad"][0]])) in read_keys_expanded(r["cdxml"]))
        # v46: a text of no known group that ChemDraw cannot read becomes a label for an unspecified group R
        r = build("CC(C)=CC*", [parse_arrow("from=bond:4-5,to=atom:5")], os.path.join(tmp, "xyz.png"), verbose=False, abbrev=["XYZ"])
        ab = r["abbreviations"]
        check("abbreviation: an unreadable text ('XYZ') is stored as a Nickname for an unspecified group R, text kept",
              ab[0]["chemdraw"] == "Nickname" and ab[0]["stored"] == "**" and ab[0]["kept"] is None
              and "unspecified" in ab[0]["how"] and r["identity"] == "same")
        # v46: a PDF with "SCoA" passes the PDF gate (v45: the 52 hidden labels of ChemDraw's expansion were
        # counted as labels missing from the page, and the PDF was refused); the CoA stereo is read back
        r = build("CC(=O)*.[OH-]", [parse_arrow("from=atom:4,to=atom:1"), parse_arrow("from=bond:1-2,to=atom:2")],
                  os.path.join(tmp, "scoa.pdf"), fmt="PDF", verbose=False, abbrev=["SCoA"])
        check("abbreviation: a PDF with 'SCoA' is written; the label holds CoA and the file reads back as acetyl-CoA + OH-",
              os.path.getsize(r["out"]) > 1000 and r["abbreviations"][0]["kept"] is True and r["identity"] == "same")
        try:
            build("CC(C)=CCC/C(C)=C\\[CH2+]", [parse_arrow("from=bond:2-3,to=between:3-9")], os.path.join(tmp, "bad.png"), verbose=False)
            check("control: a tail on a bond that does not exist is refused", False)
        except SystemExit:
            check("control: a tail on a bond that does not exist is refused", True)
        # v45: an S-shaped arrow goes to ChemDraw as a pen-tool <curve> with a head (an <arrow> cannot follow a
        # Bezier), comes back as one, unmoved, and the ruler on ChemDraw's own document reads it
        sent = {}
        r = _s_curve_step(os.path.join(tmp, "sn2s.png"), sent)
        _, saved = M.load(r["cdxml"])
        cv = [c for c in saved.iter("curve") if c.get("ArrowheadHead")]
        arcs = [a for a in saved.iter("arrow") if a.get("AngularSize")]

        def rel(pts, tail):           # the curve's points relative to the arc's tail: a page shift moves both
            v, t0 = [float(q) for q in pts.split()], [float(q) for q in tail.split()[:2]]
            return [x - t0[i % 2] for i, x in enumerate(v)]
        same_pts = (len(cv) == 1 and len(arcs) == 1 and sent.get("pts") and sent.get("arc_tail")
                    and all(abs(x - y) < 0.03 for x, y in zip(rel(cv[0].get("CurvePoints"), arcs[0].get("Tail3D")),
                                                               rel(sent["pts"], sent["arc_tail"]))))
        check("S-shaped arrow: ChemDraw keeps ONE curve with a full head and its points unmoved; the other arrow stays an arc",
              same_pts and cv[0].get("ArrowheadHead") == "Full" and [p["shape"] for p in r["per_arrow"]] == ["s", "arc"])
        check("S-shaped arrow: the ruler follows it in ChemDraw's document (1 S of 2 arrows, none unread, no flag); species unchanged",
              r["ruler"]["arrows"] == 2 and r["ruler"]["s_curves"] == 1 and r["ruler"]["unread"] == 0 and r["ruler"]["flagged"] == 0
              and r["identity"] == "same")
        # v46: two phenoxyl radicals coupling para to para. Each radical is ChemDraw's radical dot (still a radical in
        # the file ChemDraw saved), each fishhook leaves its dot, the two meet in the middle of the bond they make,
        # every barb is on the outside of its arc
        r = build("O=C1C=C[CH]C=C1.O=C1C=C[CH]C=C1", [parse_arrow("from=atom:4,to=between:4-11,kind=1e"),
                                                     parse_arrow("from=atom:11,to=between:11-4,kind=1e")],
                  os.path.join(tmp, "phenoxyl.png"), verbose=False)
        root = M.load(r["cdxml"])[1]
        check("radical coupling: two radical dots, both still radicals in ChemDraw's file, each fishhook leaving its dot, same species",
              r["radicals"]["atoms"] == 2 and r["radicals"]["drawn_as_dots"] == 2 and not r["radicals"]["lost"]
              and r["radicals"]["fishhooks_from_dot"] == 2 and r["identity"] == "same")
        check("radical coupling: the fishhooks meet at the bond they make, barbs outside, no flag, the rings face each other",
              r["fishhook_pairs"] == [[1, 2]] and not r["intent"]["fishhooks_apart"] and r["ruler"]["flagged"] == 0
              and all(CA.barb_outside(a) for a in root.iter("arrow") if a.get("AngularSize")) and r["layout_miss_bl"] <= 0.8)
        # v46: hydride from C4 of NADH, the H that moves drawn as the pro-R one (wedge or hash computed from the drawing),
        # and the N lone pair arrow a short hook, not a loop round the N-methyl
        r = build("CN1C=C(C(N)=O)C([H])([H])C=C1.CC=O", [parse_arrow("from=atom:1,to=bond:1-11"), parse_arrow("from=bond:10-11,to=bond:7-10"),
                                                         parse_arrow("from=bond:7-8,to=between:8-13"), parse_arrow("from=bond:13-14,to=atom:14")],
                  os.path.join(tmp, "nadh.png"), verbose=False, prochiral_h={8: "R"})
        check("NADH: H 8 is the pro-R and H 9 the pro-S hydrogen in ChemDraw's file, same species, no flag, a short lone-pair arrow",
              [(f["atom"], f["drawn"]) for f in r["prochiral_h"]] == [(8, "R"), (9, "S")] and not r["intent"]["face_wrong"]
              and r["identity"] == "same" and r["ruler"]["flagged"] == 0 and r["per_arrow"][0]["lone_pair"] and r["per_arrow"][0]["length_pt"] < 30)
        # v47: the Michael step of a Robinson annulation, through v46 "cannot be laid out" (0.95 off, exit status 2).
        # MEASURED 2026-12-13 with ChemDraw: the open-side change moves the layout BEFORE ChemDraw from 1.43 to 0.57
        # (checked below, with its controls), but on ChemDraw's own label boxes this step still reads 0.95 and still
        # exits 2. NOT FIXED. This check only holds the line: never worse than v46, and still the same species.
        r = build("CC1=C([O-])CCCC1=O.C=CC(C)=O",
                  [parse_arrow(t) for t in ("from=atom:3,to=bond:2-3", "from=bond:1-2,to=between:1-9",
                                            "from=bond:9-10,to=bond:10-11", "from=bond:11-13,to=atom:13")],
                  os.path.join(tmp, "michael.png"), verbose=False)
        check(f"Robinson's Michael step: still OPEN with ChemDraw ({r['layout_miss_bl']:.2f} bond lengths off; limit 0.8, "
              f"v46 read 0.95) -- not worse than v46, drawn as the SMILES", r["layout_miss_bl"] <= 0.96 and r["identity"] == "same")
    except RuntimeError:
        print(f"  NOT RUN  the 28 checks that draw with ChemDraw ({detail}); only the checks below ran")
    try:
        wedge = '<fragment><n id="1" p="0 0"/><n id="2" p="14.4 0"/><b B="1" E="2" Display="WedgeBegin"/></fragment>'
        plain = wedge.replace(' Display="WedgeBegin"', "")
        try:
            rotate_fragment(wedge, 0, (0.0, 0.0), mirror=True)
            check("control: a species with a wedge is never mirrored", False)
        except ValueError:
            check("control: a species with a wedge is never mirrored", True)
        check("a species without wedges may be seen from the back", 'p="-14.4000 0.0000"' in rotate_fragment(plain, 0, (0.0, 0.0), mirror=True))
        bare = '<fragment><n id="5" Charge="-1" p="0 0"/><n id="6" Element="7" p="14.4 0"><t p="14.4 0"><s font="3" size="10">N</s></t></n><b B="5" E="6" Order="3"/></fragment>'
        f2, got = strip_label_charges(bare)
        check("a charged carbon the generator left without a label still gets its charge symbol (and a C)", got == [("5", -1)] and ">C</s>" in f2)
        allyl = '<fragment><n id="5" Charge="1" p="0 0"/><n id="6" p="14.4 0"/><b B="5" E="6"/></fragment>'
        f3, got3 = strip_label_charges(allyl)
        check("control: a terminal CH2(+) keeps its charge symbol but is NOT written as a bare C (that would drop its H)",
              got3 == [("5", 1)] and "<t" not in f3)
        # v45b: what ChemDraw stored for an abbreviation, by its Warning's words
        mk = lambda w: ET.fromstring(f'<n id="1" NodeType="Unspecified" Warning="{w}"/>')
        check("an abbreviation ChemDraw 'can't interpret' is reported as kept as text; [control] 'invalid valence' as parsed into atoms",
              "plain text" in abbrev_how(mk("ChemDraw can&apos;t interpret this label."))
              and "parsed" not in abbrev_how(mk("ChemDraw can&apos;t interpret this label."))
              and "invalid valence" in abbrev_how(mk("An atom in this label has an invalid valence.")))
        # v46: which bonds the arrows form, by species; a 1,2-shift (a 3-membered "ring") is not a fold
        ins, acr = forming_pairs("CC(C)=CCC/C(C)=C\\[CH2+]", ner)
        ins2, _ = forming_pairs("C[C+](C)C(C)(C)C", [parse_arrow("from=bond:3-4,to=between:4-1")])
        ins3, acr3 = forming_pairs("C1=CC=CC1.C=CC#N", da)
        check("forming bonds: inside the neryl chain one (3-9); none for a 1,2-shift; two across a Diels-Alder",
              ins == {0: [(3, 9)]} and acr == {} and ins2 == {} and ins3 == {} and sorted(acr3[(0, 1)]) == [(0, 0), (3, 1)])
        # v46 (fold verifier): an intramolecular attack written atom -> atom forms a bond inside the species; an
        # atom -> atom arrow between two species (an SN2) is not counted [control]
        ins4, acr4 = forming_pairs("OCCCCC=O", [parse_arrow("from=atom:0,to=atom:5")])
        ins5, acr5 = forming_pairs("[OH-].CBr", [parse_arrow("from=atom:0,to=atom:1")])
        check("forming bonds: a hemiacetal's O -> C written atom:0 -> atom:5 folds (0-5); an SN2 atom -> atom does not",
              ins4 == {0: [(0, 5)]} and acr4 == {} and ins5 == {} and acr5 == {})
        # the same written that way is REPORTED when the chain stays stretched (no fold): miss over 0.8
        hm = tempfile.mkdtemp(prefix="aa_st_")
        try:
            cs = _build_components("OCCCCC=O", hm)
            _, _, miss_aa = layout([dict(c) for c in cs], [parse_arrow("from=atom:0,to=atom:5")], turn=False)
            _, _, miss_ok = layout([dict(c) for c in cs], [parse_arrow("from=atom:0,to=atom:2")], turn=False)
            check(f"layout miss: a stretched chain whose ends an atom -> atom arrow joins is reported ({miss_aa:.2f} bond "
                  f"lengths); control: two atoms 2 bonds apart are not ({miss_ok:.2f})", miss_aa > 0.8 and miss_ok <= 0.0)
        finally:
            shutil.rmtree(hm, ignore_errors=True)
        # v50: a species re-laid without turning (pass 2) never sits on its partner when a clear place exists.
        # The PLP aldimine + methylamine of a transamination step, the PLP turned 150 degrees (a view ChemDraw's
        # Clean Up can leave): through v49 every trial within 2.5 contact distances collided and the methylamine
        # was put 0.53 bond lengths from the C5' CH2. Control: the PLP as drawn (0 degrees) is laid out exactly as
        # before (no wider search, reacting atoms at their distance).
        pl = tempfile.mkdtemp(prefix="plp_st_")
        try:
            plp_smi = "CN[H].O=P(O)(O)OCc1c(/C=[N+](/[C@@](C)(C(=O)O)[H])[H])c(O)c(C)[nH+]c1"
            plp_ar = [parse_arrow(t) for t in ("from=atom:1,to=between:1-18", "from=bond:13-18,to=bond:13-12",
                                               "from=bond:12-11,to=bond:11-10", "from=bond:10-9,to=bond:9-25",
                                               "from=bond:25-24,to=atom:24")]
            cp = _build_components(plp_smi, pl)
            sc1 = cp[1]["scene"]
            piv = (sum(a["p"][0] for a in sc1.atoms.values()) / len(sc1.atoms), sum(a["p"][1] for a in sc1.atoms.values()) / len(sc1.atoms))

            def nearest(rot):
                cc = [dict(c) for c in cp]
                fr = rotate_fragment(cp[1]["frag"], rot, piv, False)
                cc[1] = dict(cp[1], frag=fr, scene=_scene_of(fr))
                rep = {}
                sh, _, mi = layout(cc, plp_ar, turn=False, report=rep)
                pts = lambda k: [(a["p"][0] + sh[k][0], a["p"][1] + sh[k][1]) for a in cc[k]["scene"].atoms.values()]
                return min(math.hypot(a[0] - b[0], a[1] - b[1]) for a in pts(0) for b in pts(1)) / BL, mi, rep
            d150, m150, r150 = nearest(150)
            d0, m0, r0 = nearest(0)
            check(f"v50 layout: a species that cannot be turned is moved clear of its partner rather than onto it (PLP "
                  f"turned 150 deg: nearest atoms {d150:.2f} bond lengths, none collided); control: as drawn it stays face "
                  f"to face ({d0:.2f}, miss {m0:.2f})",
                  d150 >= 1.0 and not r150.get("collided") and d0 >= 1.0 and m0 <= 0.25 and not r0.get("collided"))
        finally:
            shutil.rmtree(pl, ignore_errors=True)
        # v51: pass 2 turns one species back when ChemDraw left it facing away. Citrate synthase step 2 (oxaloacetate,
        # imidazolium on Enz, the enol of acetyl-CoA, imidazole on Enz), laid out with no ChemDraw and put in a
        # document; the last imidazole then turned 180 degrees (as ChemDraw's Clean Up can leave it): laid out again
        # without turning, its N ends far from the enol O-H it takes. Control: the document as laid out is not off.
        cs_d = tempfile.mkdtemp(prefix="p2_st_")
        import cdxml_scheme as S2
        try:
            cs_smi = "O=C(CC(=O)O)C(=O)O.c1(*)c[nH]c[n+]1[H].*SC(=C)O[H].c1c(*)nc[nH]1"
            cs_ar = [parse_arrow(t) for t in ("from=atom:25,to=between:25-21", "from=bond:21-20,to=atom:20",
                                              "from=atom:20,to=bond:20-18", "from=bond:18-19,to=between:19-1",
                                              "from=bond:1-0,to=atom:0", "from=atom:0,to=between:0-15",
                                              "from=bond:15-14,to=atom:14")]
            cs = _build_components(cs_smi, cs_d, ["Enz", "CoA", "Enz"])
            sh_cs, _, _ = layout(cs, cs_ar)
            cs_offs = [(k + 1) * 1000 for k in range(len(cs))]
            body = "".join(S2.transform(c["frag"], 1.0, sh_cs[k][0], sh_cs[k][1], cs_offs[k]) for k, c in enumerate(cs))
            cs_root = ET.fromstring(f'<CDXML BondLength="14.40"><page id="1">{body}</page></CDXML>')

            def p2_miss(r):
                real_cs, _ = _real_species(r, CA.scene_from_cdxml(r), cs, cs_offs)
                return layout(real_cs, cs_ar, turn=False, real=True)[2]
            m_ctl = p2_miss(cs_root)
            bad = copy.deepcopy(cs_root)
            turn_species(bad, cs, cs_offs, 3, 180)
            m_bad = p2_miss(bad)
            found = pass2_turn_search(bad, cs, cs_offs, cs_ar)
            check(f"v51 pass 2: a species ChemDraw left facing away is turned back (worst pair {m_bad:.2f} -> "
                  f"{found[0] if found else float('nan'):.2f} bond lengths, species {found[5] + 1 if found else '-'}); "
                  f"control: as laid out {m_ctl:.2f}",
                  m_ctl <= 0.8 and m_bad > 0.8 and found is not None and found[0] <= 0.6 and found[0] <= m_bad - 0.2)
        finally:
            shutil.rmtree(cs_d, ignore_errors=True)
        # v47: the open side of a ring atom is never the inside of its ring. The Michael step of a Robinson
        # annulation (ring carbon with three bonds 120 degrees apart) and a cycloheptenolate + MeI (the ring's
        # inside is the widest gap; the O- fills one of the two gaps outside) are laid out with no ChemDraw.
        # Controls: (a) Scene.free_direction alone points into the ring; (b) with the v46 open side the Michael
        # step is over 0.8 off; (c) with only the FIRST gap outside the seven-ring step is; (d) an atom outside a
        # ring keeps exactly free_direction
        rb = tempfile.mkdtemp(prefix="rob_st_")
        g_open, g_more = globals()["_open_side"], globals()["_more_open_sides"]
        try:
            rob_smi = "CC1=C([O-])CCCC1=O.C=CC(C)=O"
            rob = [parse_arrow(t) for t in ("from=atom:3,to=bond:2-3", "from=bond:1-2,to=between:1-9",
                                            "from=bond:9-10,to=bond:10-11", "from=bond:11-13,to=atom:13")]
            c7_smi = "CC1=C([O-])CCCCC1.CI"
            c7 = [parse_arrow(t) for t in ("from=atom:3,to=bond:2-3", "from=bond:1-2,to=between:1-9", "from=bond:9-10,to=atom:10")]
            cr = _build_components(rob_smi, rb)
            sc_r, key_r = cr[0]["scene"], str(cr[0]["ids"][1])
            pr = sc_r.atoms[key_r]["p"]
            ring = [sc_r.atoms[str(cr[0]["ids"][i])]["p"] for i in (1, 2, 4, 5, 6, 7)]
            cen = (sum(q[0] for q in ring) / 6.0 - pr[0], sum(q[1] for q in ring) / 6.0 - pr[1])
            into = lambda d: d[0] * cen[0] + d[1] * cen[1] > 0.5 * math.hypot(*cen)      # within 60 deg of the ring centre
            sides = _open_sides(sc_r, key_r)
            fd = sc_r.free_direction(key_r)
            sn2 = _build_components("[OH-].CBr", rb)
            k_c = str(sn2[1]["ids"][0])
            check(f"open side (v47): the enolate carbon of the Michael donor offers {len(sides)} sides, none into its ring; "
                  f"control: free_direction alone points into the ring; an atom outside a ring keeps free_direction",
                  len(sides) == 2 and not any(into(d) for d in sides) and into(fd)
                  and _open_sides(sn2[1]["scene"], k_c) == [sn2[1]["scene"].free_direction(k_c)])
            _, _, miss_rob = layout([dict(c) for c in cr], rob)
            cc7 = _build_components(c7_smi, rb)
            _, _, miss_c7 = layout([dict(c) for c in cc7], c7)
            globals()["_more_open_sides"] = lambda comps, end, source=False: []
            _, _, miss_c7_first = layout([dict(c) for c in _build_components(c7_smi, rb)], c7)
            globals()["_open_side"] = lambda sc, key, label_aware=False: sc.free_direction(key, label_aware=label_aware)
            _, _, miss_rob_v46 = layout([dict(c) for c in _build_components(rob_smi, rb)], rob)
            check(f"layout (v47): Robinson's Michael step {miss_rob:.2f} and a cycloheptenolate + MeI {miss_c7:.2f} bond lengths "
                  f"off (limit 0.8); controls: the v46 open side {miss_rob_v46:.2f}, the first outside gap alone {miss_c7_first:.2f}",
                  miss_rob <= 0.8 and miss_c7 <= 0.8 and miss_rob_v46 > 0.8 and miss_c7_first > 0.8)
        finally:
            globals()["_open_side"], globals()["_more_open_sides"] = g_open, g_more
            shutil.rmtree(rb, ignore_errors=True)
        # a turned species loses the justification of its multi-letter labels (the document's Auto decides);
        # a one-letter label and a species left as drawn keep theirs [control]
        fr = ('<fragment><n id="1" p="0 0"/><n id="2" p="14.4 0" Element="7" NumHydrogens="1">'
              '<t p="11 4" LabelJustification="Left"><s>NH</s></t></n><n id="3" p="28.8 0" Element="8">'
              '<t p="25.8 4" LabelJustification="Left"><s>O</s></t></n><b B="1" E="2"/><b B="2" E="3"/></fragment>')
        rt = rotate_fragment(fr, 180, (14.4, 0.0))
        check("rotate_fragment: the NH of a turned species has no LabelJustification left; the O keeps its; unturned keeps all",
              rt.count("LabelJustification") == 1 and rotate_fragment(fr, 0, (0.0, 0.0)) == fr)
        # v46 (radical verifier): a methyl radical, which has no bond, carries a label "CH3" (a bare vertex is drawn as
        # nothing and its dot floats); a bonded radical carbon stays a vertex [control]; and the saved-document guard
        # names an atom with no bond and no label, not a labelled one [control]
        hm = tempfile.mkdtemp(prefix="rad_st_")
        try:
            cm = _build_components("[CH3].[OH]", hm)
            me = ET.fromstring(cm[0]["frag"]).find("n")
            chain = ('<fragment><n id="1" p="0 0"/><n id="2" p="14.4 0" Radical="Doublet"/><n id="3" p="28.8 0"/>'
                     '<b B="1" E="2"/><b B="2" E="3"/></fragment>')
            check("isolated radical: the methyl radical is labelled CH3 with 3 H; a radical vertex inside a chain stays bare",
                  me is not None and me.find("t") is not None and "".join(me.find("t").itertext()) == "CH3"
                  and me.get("NumHydrogens") == "3" and label_isolated_carbons(chain, {"2": 1}) == chain)
        finally:
            shutil.rmtree(hm, ignore_errors=True)
        inv = ET.fromstring('<CDXML><page><fragment><n id="1" p="0 0"/></fragment><fragment><n id="2" p="30 0">'
                            '<t><s>CH3</s></t></n></fragment><fragment><n id="3" p="60 0"/><n id="4" p="74 0"/>'
                            '<b B="3" E="4"/></fragment></page></CDXML>')
        check("guard: an atom with no bond and no label is named (1); a labelled one and a bonded vertex are not",
              invisible_atoms(inv) == ["1"])
        bd = [parse_arrow("from=bond:4-5,to=between:5-0"), parse_arrow("from=bond:0-1,to=bond:1-2"), parse_arrow("from=bond:2-3,to=between:3-4")]
        fp = flexible_partners("C=CC=C.C=CC(=O)OC", forming_pairs("C=CC=C.C=CC(=O)OC", bd)[1])
        check("an open-chain diene is drawn in the shape it has with its dienophile; a ring diene and a C=C dienophile keep their own",
              list(fp) == [0] and flexible_partners("C1=CC=CC1.C=CC#N", acr3) == {})
        from rdkit import Chem as _Ch
        m_ = _component_mols("C=[NH+]CCc1ccc(O)c(O)c1")[0]
        k1, k0 = kekule_for(m_, {(9, 11): 2}), kekule_for(m_, {})
        dbl = lambda mm: mm.GetBondBetweenAtoms(9, 11).GetBondType() == _Ch.BondType.DOUBLE
        check("Kekule structure: the ring bond an arrow leaves is made double; control: RDKit's default has it single",
              dbl(k1) and not dbl(k0) and [a.GetFormalCharge() for a in k1.GetAtoms()] == [a.GetFormalCharge() for a in m_.GetAtoms()])
        # the fold itself, without ChemDraw (RDKit depictors + the generator)
        import chemdraw_render as C
        ft = tempfile.mkdtemp(prefix="fold_st_")
        try:
            raw = os.path.join(ft, "n.cdxml")
            eng, why = fold_layout("CC(C)=CCC/C(C)=C\\[CH2+]", [(3, 9)], raw, ft, "n")
            import cdxml_scheme as S
            if eng:
                C.scale_own_cdxml(raw)
            scn = _scene_of(S.parse_fragment(raw)[0]) if eng else None
            ndn = sorted(scn.atoms, key=int) if scn else []
            gapn = CA._dist(scn.atoms[ndn[3]]["p"], scn.atoms[ndn[9]]["p"]) / CA._dist(scn.atoms[ndn[0]]["p"], scn.atoms[ndn[1]]["p"]) if scn else 99
            check(f"fold_layout: the neryl cation laid out on its ring, reacting carbons {gapn:.2f} bond lengths apart, read back as the SMILES",
                  eng is not None and gapn <= 1.2 and C.compare_keys(C.offline_read(raw)["keys"], C.expected_identities(smiles="CC(C)=CCC/C(C)=C\\[CH2+]"))["status"] == "same")
            eng2, why2 = fold_layout("CC(C)=CCC/C(C)=C/[CH2+]", [(3, 9)], os.path.join(ft, "g.cdxml"), ft, "g")
            check("a geranyl (E) cation folds too, and the TRANS double bond in the six-membered ring is said", eng2 is not None and "TRANS double bond 6=8" in why2)
            from rdkit.Chem import rdDepictor as _D
            ep = _component_mols("OCCC[C@@H]1[OH+][C@H]1C")[0]
            rw_ = _Ch.RWMol(ep); rw_.AddBond(0, 6, _Ch.BondType.SINGLE); gg = rw_.GetMol(); gg.UpdatePropertyCache(strict=False); _Ch.GetSymmSSSR(gg)
            _D.SetPreferCoordGen(False); _D.Compute2DCoords(gg)
            cgg = gg.GetConformer()
            Pg = [(cgg.GetAtomPosition(i).x, cgg.GetAtomPosition(i).y) for i in range(gg.GetNumAtoms())]
            eng3, _ = fold_layout("OCCC[C@@H]1[OH+][C@H]1C", [(0, 6)], os.path.join(ft, "e.cdxml"), ft, "e")
            check("control: RDKit's depictor puts the epoxide methyl INSIDE the ring a 6-endo opening closes; the fold takes another depictor",
                  _inside_rings(gg, Pg) == 1 and eng3 not in (None, "rdkit"))
        finally:
            shutil.rmtree(ft, ignore_errors=True)
        # v46, no ChemDraw needed: the gap two fishhooks meet in, the faces of a prochiral CH2, a view turned back
        check("forming bond: two species 1.9 bond lengths apart for a pair of electrons, 2.4 for two fishhooks",
              abs(bond_gap({"kind": "2e"}) - 1.9 * BL) < 1e-9 and abs(bond_gap({"kind": "1e"}) - 2.4 * BL) < 1e-9)
        import contextlib
        import io
        from rdkit import Chem
        from rdkit.Chem import rdCIPLabeler
        # [H]C([H])(C)O drawn with the two H up-left (wedge) and up-right (hash); checked against RDKit's own reading
        # of the same drawing as a molfile, with that H as deuterium
        pos = {0: (-7.2, -12.47), 1: (0.0, 0.0), 2: (7.2, -12.47), 3: (-12.47, 7.2), 4: (12.47, 7.2)}
        wedges = {(1, 0): "WedgeBegin", (1, 2): "WedgedHashBegin"}

        def rdkit_label(h_d, wedge_to, hash_to):
            el = {0: "H", 1: "C", 2: "H", 3: "C", 4: "O"}
            rows = [f"{pos[i][0] / 14.4:10.4f}{-pos[i][1] / 14.4:10.4f}{0.0:10.4f} {el[i]:<3} 0  0  0  0  0  0  0  0  0  0  0  0" for i in range(5)]
            bl = [(2, wedge_to + 1, 1), (2, hash_to + 1, 6), (2, 4, 0), (2, 5, 0)]
            mb = "\n  test\n\n  5  4  0  0  0  0  0  0  0  0999 V2000\n" + "\n".join(rows) + "\n" + \
                 "\n".join(f"{a:3d}{b:3d}  1  {s}" for a, b, s in bl) + f"\nM  ISO  1{h_d + 1:4d}   2\nM  END\n"
            m = Chem.MolFromMolBlock(mb, removeHs=False)
            rdCIPLabeler.AssignCIPLabels(m)
            return m.GetAtomWithIdx(1).GetProp("_CIPCode") if m.GetAtomWithIdx(1).HasProp("_CIPCode") else None
        got0 = face_label("[H]C([H])(C)O", pos, wedges, 0)
        got2 = face_label("[H]C([H])(C)O", pos, wedges, 2)
        check("face: the wedged H and the hashed H of one CH2 are labelled pro-R / pro-S as RDKit reads the same drawing",
              got0 in ("R", "S") and {got0, got2} == {"R", "S"} and got0 == rdkit_label(0, 0, 2) and got2 == rdkit_label(2, 0, 2))
        swapped = {(1, 0): "WedgedHashBegin", (1, 2): "WedgeBegin"}
        check("control: swapping wedge and hash swaps the faces", face_label("[H]C([H])(C)O", pos, swapped, 0) == got2)
        nadh = [{"smiles": "CN1C=C(C(N)=O)C([H])([H])C=C1", "ids": list(range(12))}]
        plan = prochiral_plan(nadh, {8: "pro-R"})
        check("prochiral plan: H 8 of NADH asked pro-R, the other H of C4 (9) is drawn as pro-S",
              [(p["atom"], p["want"], p["partner"]) for p in plan] == [(8, "R", False), (9, "S", True)])
        for bad, why in (({0: "R"}, "a CH3 hydrogen (homotopic: no stereocentre when it is D)"), ({8: "R", 9: "R"}, "both H of one CH2 pro-R")):
            comps = [{"smiles": "[H]C([H])([H])Cl", "ids": list(range(5))}] if 0 in bad else nadh
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    prochiral_plan(comps, bad)
                check(f"control: refused -- {why}", False)
            except SystemExit:
                check(f"control: refused -- {why}", True)
        sent = {"a": (0.0, 0.0), "b": (14.4, 0.0), "c": (21.6, 12.47), "d": (14.4, 24.94)}
        t = math.radians(30.0)
        got = {k: (-(x * math.cos(t) - y * math.sin(t)) + 50.0, x * math.sin(t) + y * math.cos(t) + 7.0) for k, (x, y) in sent.items()}
        deg, mirrored, rms = view_change(sent, got, allow_mirror=True)
        check("view: a species ChemDraw turned 30 degrees and mirrored is recognised (turned back exactly)", mirrored and rms < 1e-6)
        check("control: with mirroring not allowed (a species with a wedge) it is not matched", view_change(sent, got, allow_mirror=False)[2] > 1.0)
        # v46: the registry's groups, composed into whole compounds, are PubChem's (InChIKeys computed from
        # PubChem's own SMILES: IPP CID 1195, CoA CID 87642, SAM CID 34755) -- and the control: Ado with its
        # stereo inverted at C4' is NOT SAM
        from rdkit import Chem
        from rdkit.Chem import inchi
        key = lambda s: inchi.MolToInchiKey(Chem.MolFromSmiles(s))
        coa = ("CC(C)(COP(=O)(O)OP(=O)(O)OC[C@@H]1[C@H]([C@H]([C@@H](O1)N2C=NC3=C(N=CN=C32)N)O)OP(=O)(O)O)"
               "[C@H](C(=O)NCCC(=O)NCCS)O")
        sam = "C[S+](CC[C@@H](C(=O)[O-])N)C[C@@H]1[C@H]([C@H]([C@@H](O1)N2C=NC3=C(N=CN=C32)N)O)O"
        check("registry: OPP, SCoA, CoA and Ado compose into PubChem's IPP, CoA (twice) and SAM",
              key(expand_smiles("C=C(C)CC*", [ABBREVIATIONS["OPP"][0]])) == key("CC(=C)CCOP(=O)(O)OP(=O)(O)O")
              and key(expand_smiles("[H]*", [ABBREVIATIONS["SCoA"][0]])) == key(coa)
              and key(expand_smiles("[H]S*", [ABBREVIATIONS["CoA"][0]])) == key(coa)
              and key(expand_smiles("C[S+](CC[C@@H](C(=O)[O-])N)*", [ABBREVIATIONS["Ado"][0]])) == key(sam))
        check("control: the same check tells an epimer of the adenosyl group from SAM",
              key(expand_smiles("C[S+](CC[C@@H](C(=O)[O-])N)*", [ABBREVIATIONS["Ado"][0].replace("C[C@@H]1", "C[C@H]1", 1)]))
              != key(sam))
        check("registry: every group starts with its attachment * on one single bond",
              all(parse_abbrev(t)[1] == g for t, (g, _) in ABBREVIATIONS.items()))
        # v47: the protecting groups of a synthesis scheme are in the SAME table (cdxml_scheme "abbreviate" reads
        # it). OTBS / OBn / NHBoc on cyclohexyl are the silyl ether, the benzyl ether and the carbamate (keys
        # computed from their full SMILES); [control] OTES is not the TBS ether; no reversed spelling is registered
        full = {"OTBS": "CC(C)(C)[Si](C)(C)OC1CCCCC1", "OBn": "C(OC1CCCCC1)c1ccccc1", "NHBoc": "CC(C)(C)OC(=O)NC1CCCCC1",
                "OAc": "CC(=O)OC1CCCCC1", "OTs": "Cc1ccc(S(=O)(=O)OC2CCCCC2)cc1", "Ph": "c1ccc(C2CCCCC2)cc1"}
        on_cy = lambda t: key(expand_smiles("*C1CCCCC1", [ABBREVIATIONS[t][0]]))
        check("registry (v47): OTBS, OBn, NHBoc, OAc, OTs, Ph on cyclohexyl expand to the compounds they name; "
              "[control] OTES is not the TBS ether; no reversed spelling (TBSO, BnO, AcO) is registered",
              all(on_cy(t) == key(smi) for t, smi in full.items()) and on_cy("OTES") != key(full["OTBS"])
              and not any(("O" + t)[::-1] in ABBREVIATIONS or t + "O" in ABBREVIATIONS for t in PROTECTING_GROUPS)
              and all("O" + t in ABBREVIATIONS for t in PROTECTING_GROUPS))
        # v46: the expansion is moved rigidly onto its label, never mirrored: Ado laid out on a bond pointing
        # anywhere reads back as 5'-deoxyadenosine with its stereo; mirrored (the control) it would not
        want = key(expand_smiles("[H]*", [ABBREVIATIONS["Ado"][0]]))
        import cdxml_scheme as S
        import chemdraw_render as C

        def read_inner(el, mirror=False):
            el = ET.fromstring(ET.tostring(el))
            for nd in el.iter("n"):
                if nd.get("NodeType") == "ExternalConnectionPoint":
                    for k in ("NodeType", "ExternalConnectionNum"):
                        nd.attrib.pop(k)
                    nd.set("Element", "1")
                    nd.set("NumHydrogens", "0")
                if mirror:
                    x, y = (float(q) for q in nd.get("p").split())
                    nd.set("p", f"{-x:.4f} {y:.4f}")
            p = os.path.join(tmp, "inner.cdxml")
            open(p, "w", encoding="utf-8").write(S.wrap_document([ET.tostring(el, encoding="unicode")], list(S.BASE_COLORS)))
            return C.offline_read(p)["keys"]
        gf, nxt = group_fragment(ABBREVIATIONS["Ado"][0], (200.0, 100.0), (190.0, 110.0), 7000, tmp)
        ecp = gf.find("n")
        check("expansion: attachment atom on the label, connection point on the outer atom, stereo kept (no mirror)",
              ecp.get("NodeType") == "ExternalConnectionPoint" and ecp.get("p") == "190.0000 110.0000"
              and read_inner(gf) == [want] and nxt == 7000 + len(list(x for x in gf.iter() if x.get("id"))))
        check("control: the same expansion mirrored reads as another stereoisomer", read_inner(gf, mirror=True) != [want])
        # a known group with a charged * is refused, not drawn with a charge that belongs to no atom
        try:
            _build_components("CC[*-]", tmp, ["OPP"])
            check("control: a charged * with a known group is refused", False)
        except SystemExit:
            check("control: a charged * with a known group is refused", True)
        # v46 (abbrev verifier): a label of NO group on a free, charged or double-bonded * is taken away on the
        # SMILES side without molzip (which raised after both ChemDraw passes); an empty custom group is a
        # ValueError, not an RDKit traceback; [control] a plain * still becomes an H
        try:
            got_x = [expand_smiles(x, [None]) for x in ("[*-].CBr", "CC=*", "C[S+](C)*")]
        except Exception as ex:
            got_x = [f"{type(ex).__name__}"]
        try:
            parse_abbrev("Ad=")
            empty_refused = False
        except ValueError:
            empty_refused = True
        check(f"abbreviation of no group on a free / charged / double-bonded * is taken away ({got_x}); 'Ad=' refused; "
              f"[control] C* -> methane",
              got_x == [Chem.MolToSmiles(Chem.MolFromSmiles(x)) for x in ("CBr", "CC", "C[SH+]C")] and empty_refused
              and expand_smiles("C*", [None]) == "C")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print(f"== mechanism_step selftest: {sum(ok)}/{len(ok)} ==")
    return 0 if all(ok) else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--smiles")
    ap.add_argument("--arrow", action="append", default=[])
    ap.add_argument("--spec", help='JSON: {"smiles": "...", "arrows": [{"from": {...}, "to": {...}, "kind": "2e"}]}')
    ap.add_argument("--out")
    ap.add_argument("--format", default="PNG")
    ap.add_argument("--colour", "--color", dest="colour", default="black", help="black (default) | blue | red")
    ap.add_argument("--no-lone-pairs", action="store_true")
    ap.add_argument("--keep-cdxml")
    ap.add_argument("--style", default="author", choices=("author", "circled"),
                    help="author (default: the author's own ChemDraw habit) | circled (circled-charge curved-arrow geometric preset)")
    ap.add_argument("--head-size", metavar="N | N/C/W",
                    help="v47, opt-in, for drawing candidates: the HeadSize of the curved arrows, in ChemDraw's %% of "
                         "the line width, written for 0.60 pt lines (the styles' own: author 800/700/200, circled "
                         "833/671/248). One number keeps the notch at the same fraction of the length and the width "
                         "as it is (circled 800 -> 800/644/248); or give all three. Spec key: head_size")
    ap.add_argument("--abbrev", action="append", default=[],
                    help="text for each * in the SMILES, in order: OPP, SCoA, SEnz, ACP, Ado ... (v45). v46: a known "
                         "text (" + ", ".join(sorted(ABBREVIATIONS)) + ") is stored in the ChemDraw file as its "
                         "group; TEXT=SMILES gives a group of your own (first atom the attachment *)")
    ap.add_argument("--no-fold", action="store_true",
                    help="v46: do NOT draw a chain folded on the ring an arrow closes, nor fit two species that meet "
                         "at two atoms face to face (the v45 layout; such steps are then reported, exit 2)")
    ap.add_argument("--prochiral-h", action="append", default=[], metavar="H=R|S",
                    help="explicit H atom index drawn as the pro-R or pro-S hydrogen of its carbon, e.g. 8=R (v46)")
    ap.add_argument("--explain-json", metavar="PATH",
                    help="v1.1: write the scene and every scored arrow candidate to PATH (drawn by "
                         "examples/explain_arrow_placement.py); changes nothing in the figure")
    ap.add_argument("--no-clean", action="store_true",
                    help="skip ChemDraw Clean Up on pass 1 (for panels where Clean Up causes label overlaps)")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    prochiral = {}
    for t in a.prochiral_h:
        h, _, lab = t.partition("=")
        if not h.strip().isdigit() or not lab:
            ap.error(f"--prochiral-h {t!r}: give H_INDEX=R or H_INDEX=S")
        prochiral[int(h)] = lab
    no_clean = bool(a.no_clean)
    if a.spec:
        sp = json.load(open(a.spec, encoding="utf-8"))
        smiles, arrows = sp["smiles"], sp.get("arrows", [])
        arrows = [parse_arrow(x) if isinstance(x, str) else x for x in arrows]
        a.abbrev = a.abbrev or sp.get("abbrev", [])
        a.style = sp.get("style", a.style)
        a.head_size = a.head_size or sp.get("head_size")
        prochiral = prochiral or {int(k): v for k, v in (sp.get("prochiral_h") or {}).items()}
        no_clean = bool(no_clean or sp.get("no_clean", False))
    else:
        smiles = a.smiles
        try:
            arrows = [parse_arrow(t) for t in a.arrow]
        except ValueError as e:
            ap.error(str(e))
    if not smiles or not a.out:
        ap.error("give --smiles (or --spec) and --out")
    if not arrows:
        ap.error("no arrow given; for a structure without arrows use `studio.py chemdraw --smiles`")
    r = build(smiles, arrows, a.out, fmt=a.format, colour=a.colour, lone_pairs=not a.no_lone_pairs, keep=a.keep_cdxml,
              abbrev=a.abbrev, style=a.style, fold=not a.no_fold, prochiral_h=prochiral, head_size=a.head_size,
              no_clean=no_clean, explain=a.explain_json)
    sys.exit(2 if (r["ruler"]["flagged"] or any(r["ruler"]["page_flags"].values()) or r["ruler"]["unread"]
                   or r["identity"] not in ("same",) or r["layout_miss_bl"] > 0.8
                   or r["intent"]["points_at_another_atom"] or r["intent"]["crosses_its_own_bond"]
                   or r["intent"].get("encircles_a_label") or r["intent"]["fishhooks_apart"]
                   or r["intent"]["face_wrong"] or r["radicals"]["lost"] or r.get("invisible_atoms")
                   or any(ab["kept"] is False for ab in r["abbreviations"])) else 0)


if __name__ == "__main__":
    main()
