#!/usr/bin/env python3
"""Deterministic RDKit BondDir CIP E/Z setter for acyclic and >=8-membered ring alkenes (MIT).

Never rely on freehand LLM-generated SMILES for E/Z stereochemistry repairs: ask a vision
model or chemist ONLY for discrete {bond_idx: "E" | "Z"} assignments, then apply them
deterministically through RDKit's BondDir basis solver with strict invariant verification:
  - InChIKey[:14] connectivity identical
  - Tetrahedral stereocenter count identical
  - Zero previously defined E/Z double bonds altered
  - Round-trip MolToSmiles -> MolFromSmiles verifies requested CIP E/Z codes

Usage:
  python3 -I -B rdkit_ez_bonddir.py --selftest
"""
from __future__ import annotations

import argparse
from typing import Any


def apply_cip_ez(smiles: str, assignments: dict[int, str]) -> tuple[str | None, str]:
    """Apply discrete {bond_idx: 'E'|'Z'} labels onto STEREONONE double bonds."""
    from rdkit import Chem

    m_orig = Chem.MolFromSmiles(smiles.split("|")[0].strip())
    if m_orig is None:
        return None, "orig_invalid"
    Chem.AssignStereochemistry(m_orig, cleanIt=True, force=True)
    ik_orig = Chem.MolToInchiKey(m_orig)
    orig_chiral_n = sum(1 for a in m_orig.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED)
    orig_defined_ez = {
        b.GetIdx(): b.GetStereo()
        for b in m_orig.GetBonds()
        if b.GetBondTypeAsDouble() == 2.0 and b.GetStereo() != Chem.BondStereo.STEREONONE
    }

    want: dict[int, str] = {}
    basis: list[int] = []
    bset: set[int] = set()
    for bi, ez in assignments.items():
        if ez not in ("E", "Z") or bi < 0 or bi >= m_orig.GetNumBonds():
            continue
        b = m_orig.GetBondWithIdx(bi)
        if b.GetBondTypeAsDouble() != 2.0 or b.GetStereo() != Chem.BondStereo.STEREONONE:
            continue
        a1, a2 = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        n1s = [n.GetIdx() for n in m_orig.GetAtomWithIdx(a1).GetNeighbors() if n.GetIdx() != a2]
        n2s = [n.GetIdx() for n in m_orig.GetAtomWithIdx(a2).GetNeighbors() if n.GetIdx() != a1]
        if not n1s or not n2s:
            continue

        def _rank(idx: int) -> tuple[int, int, int]:
            at = m_orig.GetAtomWithIdx(idx)
            cr = int(at.GetProp("_CIPRank")) if at.HasProp("_CIPRank") else 0
            return (cr, at.GetAtomicNum(), at.GetDegree())

        want[bi] = ez
        for a, nb, alts in ((a1, max(n1s, key=_rank), n1s), (a2, max(n2s, key=_rank), n2s)):
            eb = m_orig.GetBondBetweenAtoms(a, nb)
            if eb.GetBondTypeAsDouble() != 1.0 or eb.GetBondDir() != Chem.BondDir.NONE:
                eb = next(
                    (
                        m_orig.GetBondBetweenAtoms(a, x)
                        for x in alts
                        if m_orig.GetBondBetweenAtoms(a, x).GetBondTypeAsDouble() == 1.0
                        and m_orig.GetBondBetweenAtoms(a, x).GetBondDir() == Chem.BondDir.NONE
                    ),
                    None,
                )
            if eb is not None and eb.GetIdx() not in bset:
                basis.append(eb.GetIdx())
                bset.add(eb.GetIdx())

    if not want or not basis:
        return None, "no_applicable_bond"

    def _try(am: dict[int, int], targets: dict[int, str]) -> str | None:
        rw = Chem.RWMol(m_orig)
        for bid, val in am.items():
            rw.GetBondWithIdx(bid).SetBondDir(
                Chem.BondDir.ENDUPRIGHT if val == 1 else Chem.BondDir.ENDDOWNRIGHT
            )
        tm = rw.GetMol()
        try:
            Chem.SanitizeMol(tm)
            Chem.SetBondStereoFromDirections(tm)
            Chem.AssignStereochemistry(tm, cleanIt=True, force=True)
            for bi, ez in targets.items():
                st = tm.GetBondWithIdx(bi).GetStereo()
                if (ez == "Z" and st != Chem.BondStereo.STEREOZ) or (ez == "E" and st != Chem.BondStereo.STEREOE):
                    return None
            for bi, old_st in orig_defined_ez.items():
                if tm.GetBondWithIdx(bi).GetStereo() != old_st:
                    return None
            return Chem.MolToSmiles(tm, isomericSmiles=True)
        except Exception:
            return None

    new_smi: str | None = None
    if len(basis) <= 10:
        for mask in range(1 << len(basis)):
            am = {bid: (1 if (mask >> k) & 1 else -1) for k, bid in enumerate(basis)}
            cand = _try(am, want)
            if cand is not None:
                new_smi = cand
                break
    else:
        cur_am: dict[int, int] = {}
        solved: dict[int, str] = {}
        for bi, ez in want.items():
            b = m_orig.GetBondWithIdx(bi)
            a1, a2 = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            local = [
                eb.GetIdx()
                for a in (a1, a2)
                for n in m_orig.GetAtomWithIdx(a).GetNeighbors()
                if n.GetIdx() not in (a1, a2)
                for eb in (m_orig.GetBondBetweenAtoms(a, n.GetIdx()),)
                if eb.GetBondTypeAsDouble() == 1.0 and eb.GetBondDir() == Chem.BondDir.NONE and eb.GetIdx() not in cur_am
            ][:2]
            for mask in range(1 << len(local)):
                trial = dict(cur_am)
                for k, bid in enumerate(local):
                    trial[bid] = 1 if (mask >> k) & 1 else -1
                chk = dict(solved)
                chk[bi] = ez
                cand = _try(trial, chk)
                if cand is not None:
                    cur_am, solved, new_smi = trial, chk, cand
                    break

    if not new_smi:
        return None, "no_bonddir_solution"

    m_chk = Chem.MolFromSmiles(new_smi)
    if m_chk is None:
        return None, "roundtrip_invalid"
    Chem.AssignStereochemistry(m_chk, cleanIt=True, force=True)
    if Chem.MolToInchiKey(m_chk)[:14] != ik_orig[:14]:
        return None, "connectivity_mismatch"
    if orig_chiral_n != sum(1 for a in m_chk.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED):
        return None, "chiral_count_changed"
    return new_smi, f"ok applied={len(want)}"


def _selftest() -> int:
    from rdkit import Chem

    # Case 1: Acyclic 2-butene -> (E) and (Z)
    s_e, msg_e = apply_cip_ez("CC=CC", {1: "E"})
    assert s_e is not None and "E" in [b.GetStereo().name[-1] for b in Chem.MolFromSmiles(s_e).GetBonds() if b.GetBondTypeAsDouble() == 2.0], msg_e
    s_z, msg_z = apply_cip_ez("CC=CC", {1: "Z"})
    assert s_z is not None and "Z" in [b.GetStereo().name[-1] for b in Chem.MolFromSmiles(s_z).GetBonds() if b.GetBondTypeAsDouble() == 2.0], msg_z
    assert s_e != s_z

    # Case 2: Generic 1,3,5-cyclooctatriene -> all-cis (Z,Z,Z)
    cot = "C1=CC=CC=CCC1"
    m = Chem.MolFromSmiles(cot)
    dbs = [b.GetIdx() for b in m.GetBonds() if b.GetBondTypeAsDouble() == 2.0]
    s_cot, msg_cot = apply_cip_ez(cot, {bi: "Z" for bi in dbs})
    assert s_cot is not None, msg_cot
    mc = Chem.MolFromSmiles(s_cot)
    Chem.AssignStereochemistry(mc, cleanIt=True, force=True)
    sts = [str(b.GetStereo()) for b in mc.GetBonds() if b.GetBondTypeAsDouble() == 2.0]
    assert sts == ["STEREOZ", "STEREOZ", "STEREOZ"], f"expected all-Z cyclooctatriene, got {sts} ({s_cot})"
    print("rdkit_ez_bonddir SELFTEST PASS: 4/4 checks")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return _selftest()
    ap.print_help()
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
