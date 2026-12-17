#!/usr/bin/env python3
"""cage_layout -- more 2D layouts for the structures that no stock engine draws cleanly (v46).

Measured 2026-12-12 on the 1,263 compounds of a natural-product textbook (CHANGELOG v45): after the
four stock engines (Indigo, RDKit, CoordGen, RDKit ring templates) and the steroid template, 133 still
carried a measured layout defect -- bridged bicyclics (bornanes, tropanes, quinuclidines), trichothecenes,
morphinans (atoms on top of each other), taxanes, Strychnos/iboga alkaloids, polyether cages and the
macrocycles (bond lengths 13-160 % apart). ChemDraw's Clean Up removed none of them.

This module only PROPOSES coordinates; `chemdraw_render.build_from_smiles` judges every proposal the way
it judges the stock engines (drawn through Indigo, read back, compared by InChIKey, defects measured)
and keeps one only when it is better (`better()`). Proposals, cheapest first, inside a time budget; the
search stops at the first one with no measured defect and no atom sitting on a bond:

  1. class templates drawn in customary natural-product orientation: a bicyclo[2.2.1]heptane
     (bornane, camphor) as a hexagon on a corner with the one-atom bridge through its middle, the two
     groups on that bridge a short bar inside (two bonds short BY DESIGN); a morphinan on the book's
     drawing of morphine (the C15-C16 bridge drawn across C9-C10: one crossing BY DESIGN). Both are
     reported apart from the measured defects. Tropanes and trichothecenes did not need one (below);
  2. the stock engine's own layout, relaxed (keeps its look, evens the bonds);
  3. RDKit with random sampling of the rotatable bonds and of the bonds round 4-connected atoms;
  4. CoordGen at its best precision;
  5. a planar embedding of the largest ring system (a ring system is a planar graph: a drawing without
     crossings exists), each of its largest faces as the outside, laid out by Tutte's barycentric method;
  6. an ETKDG 3D conformer looked at from 60 directions, the views with the fewest crossing and
     overlapping ring bonds kept (the perspective drawing of a cage);
and each of 3-6 also RELAXED: a 2D spring model (FIRE) that pulls every bond to one length and every
angle towards its ideal and pushes apart atoms that are not bonded, and refuses any step that adds a
crossing bond or turns a stereo double bond over (the drawing's E/Z is read from its coordinates, so a
substituent may not come within 10 degrees of the double-bond line). A morphinan found any other way is
turned into the textbook orientation.

Pure RDKit + numpy (+ networkx for the planar embedding); no ChemDraw, no network.

  python cage_layout.py --selftest
  python cage_layout.py --smiles "CN1CC[C@]23..." [--budget 20] [--mol out.mol] [--proportional]

v47 (opt-in, default unchanged): `bond_length_profile` measures a drawing's bond lengths bond by bond, and with
CSS_MACROCYCLE_PROPORTIONAL=1 (or --proportional) a molecule with a ring of 12 atoms or more is judged by it.
"""
import argparse
import itertools
import math
import os
import sys
import time

BOND = 1.5          # RDKit depiction units per bond
MACRO_RING = 12     # a ring of this many atoms or more is a macrocycle (v47, bond_length_profile)


# ------------------------------------------------------------------ bond lengths in proportion (v47, opt-in)
def bond_length_profile(m, near=0.10, far=0.25):
    """How even the bonds of ONE drawn molecule are, bond by bond: {"n": bonds, "within": the fraction of them
    within +-`near` of the median length, "far": how many are more than `far` off it, "worst": the largest
    relative deviation, "macrocycle": it has a ring of MACRO_RING atoms or more, "score": (1 - within) + far}.

    v47. `spread` (longest - shortest over the median) is ONE number set by the two extreme bonds: right for a
    fused ring system, where every bond can be drawn alike, wrong for a macrocycle, which closes only when
    some bonds give. A macrocycle drawn by hand has most of its bonds alike and a few off by 10-20 %, and
    `spread` puts it past the 0.15 line together with a drawing whose bonds are all unequal (measured
    2026-12-12 on 39 hand-drawn macrocycles: 38 over the line, about 87 % of their bonds within 10 %).
    `score` reads on the same 0.15 line: at most 0.15 means at least 85 % of the bonds within 10 % of the
    median and not one more than 25 % off (each such bond adds 1)."""
    out = dict(n=0, within=1.0, far=0, worst=0.0, macrocycle=False, score=0.0)
    if not m.GetNumConformers() or not m.GetNumBonds():
        return out
    c = m.GetConformer()
    L = [math.dist((c.GetAtomPosition(b.GetBeginAtomIdx()).x, c.GetAtomPosition(b.GetBeginAtomIdx()).y),
                   (c.GetAtomPosition(b.GetEndAtomIdx()).x, c.GetAtomPosition(b.GetEndAtomIdx()).y)) for b in m.GetBonds()]
    med = sorted(L)[len(L) // 2] or 1.0
    dev = [abs(x - med) / med for x in L]
    out["n"] = len(L)
    out["within"] = sum(1 for d in dev if d <= near + 1e-9) / len(L)
    out["far"] = sum(1 for d in dev if d > far + 1e-9)
    out["worst"] = max(dev)
    out["macrocycle"] = any(len(r) >= MACRO_RING for r in m.GetRingInfo().AtomRings())
    out["score"] = (1.0 - out["within"]) + out["far"]
    return out


def proportional_macrocycles():
    """Is the opt-in of v47 on? CSS_MACROCYCLE_PROPORTIONAL=1: `mol_layout_defects` reports, for a molecule with
    a macrocycle, the `score` of bond_length_profile in the place of the max-min spread (same key, same 0.15
    line), so every reader of the measure (is_defective, rank, better, chemdraw_render's choice of engine)
    judges macrocycles in proportion. Off by default: the default measure is unchanged."""
    return os.environ.get("CSS_MACROCYCLE_PROPORTIONAL", "") not in ("", "0")


# ------------------------------------------------------------------ measuring (one copy, used by chemdraw_render)
def mol_layout_defects(m, tot=None, proportional=None):
    """Add the layout defects of ONE molecule (sanitised, no H, 2D conformer) to `tot` and return it.
    overlap: two atoms that are not bonded, closer than 0.45 bond; crossing: two bonds that cross;
    onbond: an atom within 0.25 bond (a labelled atom) or 0.10 bond (a plain carbon) of the INSIDE of a bond
    it is not an end of, and not within 0.45 bond of either end (that is an overlap);
    polygon: a ring of >= 10 atoms drawn with all its angles alike (a circle of bonds);
    spread: (longest - shortest bond) / median, the largest over the molecules.
    Same numbers as chemdraw_render.layout_defects (which calls this per molecule).
    `proportional` (v47; None = the CSS_MACROCYCLE_PROPORTIONAL opt-in, off by default): for a molecule with a
    macrocycle, spread is the `score` of bond_length_profile instead (see there). The keys do not change."""
    if tot is None:
        tot = dict(overlap=0, crossing=0, onbond=0, polygon=0, spread=0.0)
    tot.setdefault("onbond", 0)
    if not m.GetNumConformers() or not m.GetNumBonds():
        return tot
    c = m.GetConformer()
    P = [(c.GetAtomPosition(i).x, c.GetAtomPosition(i).y) for i in range(m.GetNumAtoms())]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()]
    L = sorted(math.dist(P[a], P[b]) for a, b in bonds)
    med = L[len(L) // 2] or 1.0
    bset = {frozenset(x) for x in bonds}
    tot["overlap"] += sum(1 for i, j in itertools.combinations(range(len(P)), 2)
                          if frozenset((i, j)) not in bset and math.dist(P[i], P[j]) < 0.45 * med)

    def side(a, b, q):
        return (b[0] - a[0]) * (q[1] - a[1]) - (b[1] - a[1]) * (q[0] - a[0])
    tot["crossing"] += sum(1 for (a, b), (e, f) in itertools.combinations(bonds, 2)
                           if len({a, b, e, f}) == 4
                           and side(P[a], P[b], P[e]) * side(P[a], P[b], P[f]) < -1e-9
                           and side(P[e], P[f], P[a]) * side(P[e], P[f], P[b]) < -1e-9)
    # layout-B10: an atom lying ON a bond is no crossing for the strict sign test above (one product is 0);
    # it was counted only when rounding in the file tipped it off the line. Near: 0.25 bond for an atom drawn
    # as a label (a 10 pt label's half height at 14.4 pt), 0.10 bond for a plain carbon (a line end). On the
    # 1,263 textbook drawings of v45 this counts 4 (everolimus and temsirolimus: an OH 0.015 bond off a C-C
    # bond; spiramycin I and II: a ring O 0.22 bond off a C-O bond, flagged by nothing else).
    labelled = [a.GetAtomicNum() != 6 or a.GetFormalCharge() != 0 for a in m.GetAtoms()]
    for a, b in bonds:
        dx, dy = P[b][0] - P[a][0], P[b][1] - P[a][1]
        ll = dx * dx + dy * dy
        if not ll:
            continue
        for k in range(len(P)):
            if k in (a, b) or math.dist(P[k], P[a]) < 0.45 * med or math.dist(P[k], P[b]) < 0.45 * med:
                continue
            t = ((P[k][0] - P[a][0]) * dx + (P[k][1] - P[a][1]) * dy) / ll
            near = (0.25 if labelled[k] else 0.10) * med
            if 0 < t < 1 and abs(dx * (P[k][1] - P[a][1]) - dy * (P[k][0] - P[a][0])) < near * math.sqrt(ll):
                tot["onbond"] += 1
    spread = (L[-1] - L[0]) / med
    if proportional_macrocycles() if proportional is None else proportional:
        prof = bond_length_profile(m)
        if prof["macrocycle"]:
            spread = prof["score"]
    tot["spread"] = max(tot["spread"], spread)
    for ring in m.GetRingInfo().AtomRings():
        if len(ring) < 10:
            continue
        angs = []
        for k, i in enumerate(ring):
            u, w = P[ring[k - 1]], P[ring[(k + 1) % len(ring)]]
            v1, v2 = (u[0] - P[i][0], u[1] - P[i][1]), (w[0] - P[i][0], w[1] - P[i][1])
            cs = (v1[0] * v2[0] + v1[1] * v2[1]) / ((math.hypot(*v1) * math.hypot(*v2)) or 1.0)
            angs.append(math.degrees(math.acos(max(-1.0, min(1.0, cs)))))
        if max(angs) - min(angs) < 12 and min(angs) > 135:
            tot["polygon"] += 1
    return tot


def designed_spread(m):
    """Bond-length spread of a drawing leaving out the bonds a class template draws short ON PURPOSE (bond
    property `_designed_short`), or None when it has none."""
    keep = [b for b in m.GetBonds() if not (b.HasProp("_designed_short") and b.GetIntProp("_designed_short"))]
    if len(keep) == m.GetNumBonds() or not keep or not m.GetNumConformers():
        return None
    c = m.GetConformer()
    L = sorted(math.dist((c.GetAtomPosition(b.GetBeginAtomIdx()).x, c.GetAtomPosition(b.GetBeginAtomIdx()).y),
                         (c.GetAtomPosition(b.GetEndAtomIdx()).x, c.GetAtomPosition(b.GetEndAtomIdx()).y)) for b in keep)
    med = L[len(L) // 2] or 1.0
    return (L[-1] - L[0]) / med


def designed_crossings(m):
    """Crossing bond pairs that a class template draws ON PURPOSE (both bonds carry `_designed_crossing`):
    the morphinan bridge the textbook draws across C9-C10. Counted, and reported, apart."""
    marked = [b for b in m.GetBonds() if b.HasProp("_designed_crossing")]
    if len(marked) < 2 or not m.GetNumConformers():
        return 0
    c = m.GetConformer()

    def P(i):
        return (c.GetAtomPosition(i).x, c.GetAtomPosition(i).y)
    n = 0
    for b1, b2 in itertools.combinations(marked, 2):
        a, b, e, f = b1.GetBeginAtomIdx(), b1.GetEndAtomIdx(), b2.GetBeginAtomIdx(), b2.GetEndAtomIdx()
        if len({a, b, e, f}) == 4 and _seg_cross(P(a), P(b), P(e), P(f)):
            n += 1
    return n


def near_misses(m, thr=0.3, label_thr=1.0):
    """Atoms closer than `thr` bond to a bond they are not part of (and not bonded to either end): an atom
    sitting on a line, which reads as a wrong bond or puts its label over the bond; plus pairs of heteroatoms
    (labels) closer than `label_thr` bond that are neither bonded nor share a neighbour: two labels side by
    side (measured through ChemDraw 2026-12-12: OH against HO in a hemiketal, OH against an ester C=O).
    Not part of the v45 defect count; used so that a new layout never brings more of them than the one it
    replaces."""
    import numpy as np
    if not m.GetNumConformers() or m.GetNumBonds() < 2:
        return 0
    c = m.GetConformer()
    X = np.array([[c.GetAtomPosition(i).x, c.GetAtomPosition(i).y] for i in range(m.GetNumAtoms())])
    B = np.array([(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()], dtype=int)
    med = float(np.median(np.sqrt(((X[B[:, 0]] - X[B[:, 1]]) ** 2).sum(1)))) or 1.0
    nb = [{x.GetIdx() for x in a.GetNeighbors()} for a in m.GetAtoms()]
    A, K = [], []
    for k, (u, v) in enumerate(B.tolist()):
        near = nb[u] | nb[v] | {u, v}
        for a in range(len(X)):
            if a not in near:
                A.append(a)
                K.append(k)
    if not A:
        return 0
    A, K = np.array(A), np.array(K)
    p, q = X[B[K, 0]], X[B[K, 1]]
    pq = q - p
    t = np.clip(((X[A] - p) * pq).sum(1) / ((pq ** 2).sum(1) + 1e-12), 0.0, 1.0)
    r = np.sqrt(((X[A] - p - t[:, None] * pq) ** 2).sum(1)) / med
    het = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() not in (1, 6)]
    bonded = {frozenset(x) for x in B.tolist()}
    pairs = sum(1 for i, j in itertools.combinations(het, 2) if frozenset((i, j)) not in bonded
                and not (nb[i] & nb[j]) and math.dist(X[i], X[j]) < label_thr * med)
    return int((r < thr).sum()) + pairs


def is_defective(d):
    """A measured layout defect: an overlap, a crossing, an atom on a bond (onbond, counted since v46 like a
    crossing, as chemdraw_render._layout_score does), a circle-ring or a spread above 0.15. Measured on the
    1,263 textbook compounds after the stock engines: 133 without onbond, 134 with it."""
    return bool(d) and bool(d["overlap"] or d["crossing"] or d.get("onbond", 0) or d["polygon"] or d["spread"] > 0.15)


def rank(d):
    """Order of preference between two layouts: fewer atoms on atoms and crossing bonds first, then fewer
    circle-rings, then fewer atoms sitting on a bond (near_misses), then the smaller bond-length spread -- where
    every spread within the 0.15 that counts as
    no defect is equal, so that among such layouts the cheaper proposal (a textbook template first) is kept.
    Lower is better."""
    if d is None:
        return (10 ** 6, 10 ** 6, 10 ** 6, 9.0)
    return (d["overlap"] + d["crossing"] + d.get("onbond", 0), d["polygon"], d.get("near", 0),
            0.0 if d["spread"] <= 0.15 else round(d["spread"], 3))


# ------------------------------------------------------------------ identity of a layout (in memory)
def layout_keeps_identity(m, ref_key):
    """Does the drawing (written as a MOL block, wedges chosen from the coordinates, E/Z read from the
    coordinates) read back as the molecule whose InChIKey is `ref_key`? A cheap first gate; the caller
    still reads the real drawing back."""
    from rdkit import Chem, rdBase
    try:
        with rdBase.BlockLogs():
            r = Chem.MolFromMolBlock(Chem.MolToMolBlock(m))
            return r is not None and Chem.MolToInchiKey(r) == ref_key
    except Exception:
        return False


# ------------------------------------------------------------------ the 2D spring model
class _Model:
    """Arrays for one molecule: bonds, 1-3 pairs with target distances, non-bonded pairs, crossing pairs,
    stereo double bonds."""

    def __init__(self, m, X):
        import numpy as np
        from rdkit import Chem
        self.n = n = m.GetNumAtoms()
        self.B = np.array([(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()], dtype=int).reshape(-1, 2)
        nb = [[x.GetIdx() for x in a.GetNeighbors()] for a in m.GetAtoms()]
        bond_rings = [set(r) for r in m.GetRingInfo().BondRings()]
        ring_of = {}
        for r in bond_rings:
            for bi in r:
                ring_of.setdefault(bi, []).append(r)

        def shared_ring(j, a, b):
            b1, b2 = m.GetBondBetweenAtoms(j, a).GetIdx(), m.GetBondBetweenAtoms(j, b).GetIdx()
            sizes = [len(r) for r in ring_of.get(b1, []) if b2 in r]
            return min(sizes) if sizes else None

        t13 = {}
        for j in range(n):
            k = len(nb[j])
            if k < 2:
                continue
            ang = sorted(nb[j], key=lambda a: math.atan2(X[a][1] - X[j][1], X[a][0] - X[j][0]))
            sp = m.GetAtomWithIdx(j).GetHybridization() == Chem.HybridizationType.SP
            if k == 2:
                s = shared_ring(j, ang[0], ang[1])
                th = 180.0 if sp else ((s - 2) * 180.0 / s if s and s <= 8 else 120.0)
                t13[tuple(sorted(ang))] = th
                continue
            pairs = [(ang[i], ang[(i + 1) % k]) for i in range(k)]
            th = []
            for a, b in pairs:
                s = shared_ring(j, a, b)
                th.append((s - 2) * 180.0 / s if s and s <= 8 else None)
            fixed = sum(t for t in th if t is not None)
            free = sum(1 for t in th if t is None)
            fill = (360.0 - fixed) / free if free else None
            th = [t if t is not None else max(fill, 60.0) for t in th]
            sc = 360.0 / sum(th)
            th = [t * sc for t in th]
            for (a, b), t in zip(pairs, th):
                key = tuple(sorted((a, b)))
                t13[key] = min(t13.get(key, 999.0), t)
            if k == 4:
                for i in range(2):
                    a, b = ang[i], ang[i + 2]
                    key = tuple(sorted((a, b)))
                    t13.setdefault(key, min(180.0, th[i] + th[i + 1]))
        self.T = np.array(list(t13.keys()), dtype=int).reshape(-1, 2)
        self.Td = np.array([2.0 * BOND * math.sin(math.radians(min(t, 360.0 - t)) / 2.0) for t in t13.values()])
        close = {tuple(sorted(x)) for x in self.B.tolist()} | set(t13)
        I, K = np.triu_indices(n, 1)
        keep = np.array([(i, k) not in close for i, k in zip(I.tolist(), K.tolist())], dtype=bool) if n > 1 else np.zeros(0, bool)
        self.NI, self.NK = I[keep], K[keep]
        # a heteroatom is drawn as a LABEL (O, OH, N ...), wider than a point: two labels and a label and a bond
        # are kept further apart than two carbons (measured 2026-12-12 through ChemDraw: relaxed layouts put
        # OH next to OH and HO over a bond where the plain spring model only saw points)
        het = np.array([a.GetAtomicNum() not in (1, 6) for a in m.GetAtoms()], dtype=bool)
        self.het = het
        self.NR = np.where(het[self.NI] & het[self.NK], 1.15 * BOND, 0.95 * BOND)
        # atom vs bond clearance: atom not in the bond and not bonded to either end
        AB, ZB = [], []
        for bi, (u, v) in enumerate(self.B.tolist()):
            near = set(nb[u]) | set(nb[v]) | {u, v}
            AB.extend((a, bi) for a in range(n) if a not in near)
            ZB.extend((a, bi) for a in range(n) if a not in (u, v))
        self.AB = np.array(AB, dtype=int).reshape(-1, 2)
        # every atom against every bond it is not part of: the zone it may move in without a crossing
        self.ZB = np.array(ZB, dtype=int).reshape(-1, 2)
        # bond pairs that may cross (no shared atom)
        E = len(self.B)
        P1, P2 = np.triu_indices(E, 1) if E > 1 else (np.zeros(0, int), np.zeros(0, int))
        if len(P1):
            Bb = self.B
            share = ((Bb[P1, 0] == Bb[P2, 0]) | (Bb[P1, 0] == Bb[P2, 1]) | (Bb[P1, 1] == Bb[P2, 0]) | (Bb[P1, 1] == Bb[P2, 1]))
            P1, P2 = P1[~share], P2[~share]
        self.C1, self.C2 = P1, P2
        # stereo double bonds: (a, b, c, d) with b=c the double bond, a on b, d on c
        self.EZ = []
        for b in m.GetBonds():
            if b.GetBondType() != Chem.BondType.DOUBLE or b.GetStereo() == Chem.BondStereo.STEREONONE:
                continue
            u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            if b.IsInRing() and m.GetRingInfo().MinBondRingSize(b.GetIdx()) < 8:
                continue
            for a in nb[u]:
                if a == v:
                    continue
                for d in nb[v]:
                    if d != u:
                        self.EZ.append((a, u, v, d))
        self.EZ = np.array(self.EZ, dtype=int).reshape(-1, 4)

    # -- geometry checks
    def crossing_mask(self, X):
        import numpy as np
        if not len(self.C1):
            return np.zeros(0, bool)
        A, Bp = X[self.B[self.C1, 0]], X[self.B[self.C1, 1]]
        C, D = X[self.B[self.C2, 0]], X[self.B[self.C2, 1]]

        def side(p, q, r):
            return (q[:, 0] - p[:, 0]) * (r[:, 1] - p[:, 1]) - (q[:, 1] - p[:, 1]) * (r[:, 0] - p[:, 0])
        return (side(A, Bp, C) * side(A, Bp, D) < -1e-9) & (side(C, D, A) * side(C, D, Bp) < -1e-9)

    def crossings(self, X):
        return int(self.crossing_mask(X).sum())

    def crossing_atoms(self, X):
        """Atoms at the ends of crossing bonds."""
        import numpy as np
        cm = self.crossing_mask(X)
        if not cm.any():
            return np.zeros(0, int)
        return np.unique(np.concatenate([self.B[self.C1[cm]].ravel(), self.B[self.C2[cm]].ravel()]))

    def ez_signs(self, X):
        import numpy as np
        if not len(self.EZ):
            return np.zeros(0)
        a, b, c, d = (X[self.EZ[:, i]] for i in range(4))

        def sine(p, q, r):                  # sine of the angle between p->q and p->r
            u, v = q - p, r - p
            cr = u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]
            return cr / (np.sqrt((u ** 2).sum(1) * (v ** 2).sum(1)) + 1e-12)
        sa, sd = sine(b, c, a), sine(c, b, d)
        # a substituent within ~10 degrees of the double-bond line leaves E/Z unreadable: counts as 0
        ok = (np.abs(sa) > 0.17) & (np.abs(sd) > 0.17)
        return np.where(ok, np.sign(sa * -sd), 0.0)

    def zones(self, X):
        """Per atom: how far it may move in one step (a third of its distance to the nearest bond it is
        not part of, as in PrEd), so that no move can carry a bond through another."""
        import numpy as np
        lim = np.full(len(X), 0.12 * BOND)
        if not len(self.ZB):
            return lim
        a = X[self.ZB[:, 0]]
        p, q = X[self.B[self.ZB[:, 1], 0]], X[self.B[self.ZB[:, 1], 1]]
        pq = q - p
        t = np.clip(((a - p) * pq).sum(1) / ((pq ** 2).sum(1) + 1e-9), 0.0, 1.0)
        r = np.sqrt(((a - p - t[:, None] * pq) ** 2).sum(1))
        np.minimum.at(lim, self.ZB[:, 0], r / 3.0)
        # a bond's ends must not run into an atom either: limit them by the same distance
        np.minimum.at(lim, self.B[self.ZB[:, 1], 0], r / 3.0)
        np.minimum.at(lim, self.B[self.ZB[:, 1], 1], r / 3.0)
        return lim

    # -- energy and gradient
    def energy(self, X, grad=True, w=(1.0, 0.35, 1.0, 0.6)):
        import numpy as np
        kb, ka, kr, kc = w
        G = np.zeros_like(X) if grad else None
        E = 0.0

        def springs(I, K, target, k, only_short=False):
            nonlocal E
            d = X[I] - X[K]
            r = np.sqrt((d ** 2).sum(1)) + 1e-9
            dr = r - target
            if only_short:
                dr = np.minimum(dr, 0.0)
            E += k * float((dr ** 2).sum())
            if grad:
                f = (2 * k * dr / r)[:, None] * d
                np.add.at(G, I, f)
                np.add.at(G, K, -f)
        if len(self.B):
            springs(self.B[:, 0], self.B[:, 1], BOND, kb)
        if len(self.T):
            springs(self.T[:, 0], self.T[:, 1], self.Td, ka)
        if len(self.NI):
            springs(self.NI, self.NK, self.NR, kr, only_short=True)
        if len(self.AB):
            a = X[self.AB[:, 0]]
            p, q = X[self.B[self.AB[:, 1], 0]], X[self.B[self.AB[:, 1], 1]]
            pq = q - p
            t = np.clip(((a - p) * pq).sum(1) / ((pq ** 2).sum(1) + 1e-9), 0.0, 1.0)
            h = p + t[:, None] * pq
            d = a - h
            r = np.sqrt((d ** 2).sum(1)) + 1e-9
            dr = np.minimum(r - np.where(self.het[self.AB[:, 0]], 0.7 * BOND, 0.55 * BOND), 0.0)
            E += kc * float((dr ** 2).sum())
            if grad:
                f = (2 * kc * dr / r)[:, None] * d
                np.add.at(G, self.AB[:, 0], f)
                np.add.at(G, self.B[self.AB[:, 1], 0], -f * (1 - t)[:, None])
                np.add.at(G, self.B[self.AB[:, 1], 1], -f * t[:, None])
        return E, G


def relax(m, iters=600, frozen=(), deadline=None):
    """Relax the 2D conformer of `m` in place (see the module doc). Steps that add a crossing bond or
    turn a stereo double bond over are refused, so the drawing keeps its topology and its E/Z.
    -> number of accepted steps."""
    import numpy as np
    conf = m.GetConformer()
    X = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y] for i in range(m.GetNumAtoms())])
    if len(X) < 3 or not m.GetNumBonds():
        return 0
    L = np.sqrt(((X[[b.GetBeginAtomIdx() for b in m.GetBonds()]] - X[[b.GetEndAtomIdx() for b in m.GetBonds()]]) ** 2).sum(1))
    X *= BOND / (np.median(L) or 1.0)
    M = _Model(m, X)
    mask = np.ones((len(X), 1))
    for i in frozen:
        mask[i] = 0.0
    cross0 = M.crossings(X)
    ez0 = M.ez_signs(X)
    acc = 0
    # FIRE (Bitzek et al., PRL 2006): damped dynamics, robust on stiff spring models. A move that would add a
    # crossing bond or turn a stereo double bond over is not taken: the atoms that would make the new
    # crossing are held for that step; if it still fails, velocities are zeroed and the time step halved.
    def cross_atoms(cm):
        if not cm.any():
            return set()
        return set(np.concatenate([M.B[M.C1[cm]].ravel(), M.B[M.C2[cm]].ravel()]).tolist())
    cm_x = M.crossing_mask(X)
    for w in ((1.0, 0.35, 1.0, 0.6), (4.0, 0.15, 1.0, 0.6)):   # shape first, then even bond lengths
        E, G = M.energy(X, w=w)
        V = np.zeros_like(X)
        dt, dtmax, alpha, npos = 0.05, 0.3, 0.1, 0
        e_ref, k_ref = E, 0
        for it in range(iters):
            if deadline is not None and time.time() > deadline:
                break
            F = -G * mask
            if float(np.abs(F).max()) < 1e-4:
                break
            P = float((F * V).sum())
            if P > 0:
                vn, fnorm = np.sqrt((V ** 2).sum()), np.sqrt((F ** 2).sum()) + 1e-12
                V = (1 - alpha) * V + alpha * vn * F / fnorm
                npos += 1
                if npos > 5:
                    dt, alpha = min(dt * 1.1, dtmax), alpha * 0.99
            else:
                V[:] = 0.0
                dt, alpha, npos = dt * 0.5, 0.1, 0
            V = V + F * dt
            D = V * dt
            dl = np.sqrt((D ** 2).sum(1))
            lim = np.maximum(M.zones(X), 0.01 * BOND)     # an atom ON a bond (a degenerate start) may still move
            D = D * np.minimum(1.0, lim / (dl + 1e-12))[:, None]
            before = cross_atoms(cm_x)
            for _try in range(4):                           # atoms that would make a NEW crossing stay put
                Y = X + D
                cm_y = M.crossing_mask(Y)
                if int(cm_y.sum()) <= cross0:
                    break
                new = [a for a in cross_atoms(cm_y) if a not in before]
                if not new:
                    break
                D[new] = 0.0
                V[new] = 0.0
            ok = int(cm_y.sum()) <= cross0
            if ok and len(ez0):
                ok = bool(np.all(M.ez_signs(Y) == ez0))
            if ok:
                X, cm_x = Y, cm_y
                acc += 1
                cross0 = min(cross0, int(cm_x.sum()))
                E, G = M.energy(X, w=w)
            else:
                V[:] = 0.0
                dt, alpha, npos = dt * 0.5, 0.1, 0
                if dt < 1e-5:
                    break
            if it - k_ref >= 100:                           # settled: < 0.01 % lower in 100 steps
                if e_ref - E < 1e-4 * max(e_ref, 1e-9):
                    break
                e_ref, k_ref = E, it
    for i in range(len(X)):
        conf.SetAtomPosition(i, (float(X[i, 0]), float(X[i, 1]), 0.0))
    return acc


# ------------------------------------------------------------------ proposals
def _with_coords(m, X):
    from rdkit import Chem
    from rdkit.Geometry import Point3D
    mm = Chem.Mol(m)
    mm.RemoveAllConformers()
    conf = Chem.Conformer(mm.GetNumAtoms())
    for i, (x, y) in enumerate(X):
        conf.SetAtomPosition(i, Point3D(float(x), float(y), 0.0))
    conf.Set3D(False)
    mm.AddConformer(conf, assignId=True)
    return mm


def _ring_atoms(m):
    return sorted({i for r in m.GetRingInfo().AtomRings() for i in r})


def _core_relax(m, core_xy, deadline=None):
    """Relax the ring atoms alone (a copy of the molecule with every non-ring atom removed), so that
    their shape is settled before anything hangs off them. -> {atom: (x, y)}"""
    from rdkit import Chem, rdBase
    keep = sorted(core_xy)
    rw = Chem.RWMol(m)
    for i in sorted(set(range(m.GetNumAtoms())) - set(keep), reverse=True):
        rw.RemoveAtom(i)
    core = rw.GetMol()
    try:
        with rdBase.BlockLogs():
            Chem.SanitizeMol(core)
    except Exception:
        core.UpdatePropertyCache(strict=False)
        Chem.FastFindRings(core)
    cm = _with_coords(core, [core_xy[i] for i in keep])
    relax(cm, deadline=deadline)
    c = cm.GetConformer()
    return {i: (c.GetAtomPosition(k).x, c.GetAtomPosition(k).y) for k, i in enumerate(keep)}


def _inside_any_ring(pt, rings, xy):
    for r in rings:
        poly = [xy[i] for i in r]
        inside = False
        for k in range(len(poly)):
            (x1, y1), (x2, y2) = poly[k - 1], poly[k]
            if (y1 > pt[1]) != (y2 > pt[1]) and pt[0] < x1 + (pt[1] - y1) * (x2 - x1) / ((y2 - y1) or 1e-12):
                inside = not inside
        if inside:
            return True
    return False


def _seg_cross(p, q, r, t):
    def side(a, b, c):
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    return side(p, q, r) * side(p, q, t) < -1e-9 and side(r, t, p) * side(r, t, q) < -1e-9


def _place_rest(m, core_xy):
    """RDKit lays the rest of the molecule out around fixed coordinates of the ring atoms. The first atom
    of every substituent is put first, at the angle (between its ring bonds) whose new bond crosses no bond,
    stays out of every ring and keeps furthest from the atoms already placed: a substituent laid across a
    bond or inside a ring cannot get out again while the drawing is relaxed."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Geometry import Point2D
    xy = {i: (float(x), float(y)) for i, (x, y) in core_xy.items()}
    rings = [r for r in m.GetRingInfo().AtomRings() if all(i in xy for i in r)]
    fixed = dict(xy)
    segs = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()
            if b.GetBeginAtomIdx() in xy and b.GetEndAtomIdx() in xy]
    for i in sorted(xy):
        a = m.GetAtomWithIdx(i)
        subs = [n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() not in fixed]
        rn = [n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() in xy]
        if not subs or not rn:
            continue
        x0, y0 = xy[i]
        angs = sorted(math.atan2(xy[j][1] - y0, xy[j][0] - x0) for j in rn)
        gaps = []
        for k in range(len(angs)):
            lo = angs[k]
            hi = angs[(k + 1) % len(angs)] + (2 * math.pi if k + 1 == len(angs) else 0.0)
            if len(angs) == 1:
                hi = lo + 2 * math.pi
            gaps.append((lo, hi))
        for sidx in subs:
            best = None
            for lo, hi in gaps:
                for f in (0.5, 0.35, 0.65, 0.2, 0.8):
                    t = lo + (hi - lo) * f
                    p = (x0 + BOND * math.cos(t), y0 + BOND * math.sin(t))
                    cross = sum(1 for u, v in segs if i not in (u, v) and _seg_cross((x0, y0), p, fixed[u], fixed[v]))
                    inside = _inside_any_ring((x0 + 0.5 * BOND * math.cos(t), y0 + 0.5 * BOND * math.sin(t)), rings, xy)
                    clear = min((math.dist(p, q) for j, q in fixed.items() if j != i), default=9.0)
                    score = (cross, inside, -min(clear, BOND), abs(f - 0.5))
                    if best is None or score < best[0]:
                        best = (score, p, t)
            fixed[sidx] = best[1]
            segs.append((i, sidx))
            # the next substituent of the same atom shares the gap: split it at the angle used
            t = best[2]
            for k, (lo, hi) in enumerate(gaps):
                if lo <= t <= hi:
                    gaps[k:k + 1] = [(lo, t), (t, hi)]
                    break
    mm = Chem.Mol(m)
    rdDepictor.SetPreferCoordGen(False)
    rdDepictor.Compute2DCoords(mm, coordMap={i: Point2D(x, y) for i, (x, y) in fixed.items()})
    return mm


def _finish(m, core_xy, deadline=None):
    """Ring-atom coordinates -> a whole drawing: relax the rings alone, then hang the substituents on the
    outside (the search relaxes the whole drawing as a further proposal)."""
    core_xy = _core_relax(m, core_xy, deadline=deadline)
    mm = _place_rest(m, core_xy)
    return mm


def _proj_quality(P2, ring_bonds):
    """crossings + overlaps among ring atoms of a projection; spread of the ring bonds."""
    import numpy as np
    B = ring_bonds
    d = P2[B[:, 0]] - P2[B[:, 1]]
    L = np.sqrt((d ** 2).sum(1))
    med = float(np.median(L)) or 1.0
    E = len(B)
    I, K = np.triu_indices(E, 1)
    share = ((B[I, 0] == B[K, 0]) | (B[I, 0] == B[K, 1]) | (B[I, 1] == B[K, 0]) | (B[I, 1] == B[K, 1]))
    I, K = I[~share], K[~share]
    A, Bp, C, D = P2[B[I, 0]], P2[B[I, 1]], P2[B[K, 0]], P2[B[K, 1]]

    def side(p, q, r):
        return (q[:, 0] - p[:, 0]) * (r[:, 1] - p[:, 1]) - (q[:, 1] - p[:, 1]) * (r[:, 0] - p[:, 0])
    cross = int(np.sum((side(A, Bp, C) * side(A, Bp, D) < -1e-9) & (side(C, D, A) * side(C, D, Bp) < -1e-9)))
    atoms = np.unique(B)
    Q = P2[atoms]
    dd = np.sqrt(((Q[:, None, :] - Q[None, :, :]) ** 2).sum(2))
    bonded = set(map(tuple, B.tolist())) | set(map(tuple, B[:, ::-1].tolist()))
    over = 0
    for i, j in zip(*np.where(dd < 0.5 * med)):
        if i < j and (atoms[i], atoms[j]) not in bonded:
            over += 1
    return cross + over, float((L.max() - L.min()) / med)


def _sphere(nd):
    g = math.pi * (3 - math.sqrt(5))
    out = []
    for i in range(nd):
        z = 1 - (i + 0.5) / nd          # hemisphere z in (0, 1]
        r = math.sqrt(max(0.0, 1 - z * z))
        out.append((r * math.cos(g * i), r * math.sin(g * i), z))
    return out


def proposals_from_3d(m, n_conf=4, n_dir=60, keep=2, seed=0xC0FFEE, deadline=None):
    """Ring atoms of ETKDG conformers seen from `n_dir` directions; the `keep` views with the fewest
    crossing/overlapping ring bonds (then the most even bond lengths) become coordinates for the ring atoms,
    and RDKit places the rest."""
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem import AllChem
    ring = _ring_atoms(m)
    if len(ring) < 5:
        return []
    mh = Chem.AddHs(m)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = seed
    ps.useMacrocycleTorsions = True
    ps.maxIterations = 200
    try:
        if deadline is not None:
            ps.timeout = max(1, int(deadline - time.time()))
    except Exception:
        pass
    cids = list(AllChem.EmbedMultipleConfs(mh, numConfs=n_conf, params=ps))
    if not cids:
        return []
    heavy = [a.GetIdx() for a in mh.GetAtoms() if a.GetAtomicNum() > 1]
    rb = np.array([(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds() if b.IsInRing()], dtype=int)
    views = []
    for cid in cids:
        if deadline is not None and time.time() > deadline:
            break
        c = mh.GetConformer(cid)
        P3 = np.array([[c.GetAtomPosition(i).x, c.GetAtomPosition(i).y, c.GetAtomPosition(i).z] for i in heavy])
        P3 -= P3.mean(0)
        _, _, vt = np.linalg.svd(P3, full_matrices=False)
        dirs = [tuple(vt[2])] + _sphere(n_dir)
        for v in dirs:
            v = np.array(v, float)
            v /= np.linalg.norm(v)
            u = np.cross(v, [1.0, 0, 0]) if abs(v[0]) < 0.9 else np.cross(v, [0, 1.0, 0])
            u /= np.linalg.norm(u)
            w = np.cross(v, u)
            P2 = np.stack([P3 @ u, P3 @ w], 1)
            q = _proj_quality(P2, rb)
            views.append((q, cid, P2))
    views.sort(key=lambda t: (t[0][0], t[0][1]))
    out = []
    for q, cid, P2 in views[:keep]:
        # orient: longest extent horizontal
        Q = P2[ring] - P2[ring].mean(0)
        _, _, vt = np.linalg.svd(Q, full_matrices=False)
        R = np.array([vt[0], [-vt[0][1], vt[0][0]]])
        P2r = (P2 - P2[ring].mean(0)) @ R.T
        L = np.sqrt(((P2r[rb[:, 0]] - P2r[rb[:, 1]]) ** 2).sum(1))
        P2r *= BOND / (float(np.median(L)) or 1.0)
        try:
            out.append(_finish(m, {i: P2r[i] for i in ring}, deadline=deadline))
        except Exception:
            continue
    return out


def proposal_planar(m, deadline=None, max_faces=3):
    """The largest ring system drawn from a planar embedding (a molecule's ring system is planar as a
    graph: a drawing without crossing bonds exists). Each of its largest faces is tried as the outside:
    that face on a circle, every other face given a hidden centre joined to its atoms (so that no ring atom
    sits on the straight line between two others), every inner atom at the mean of its neighbours (Tutte's
    barycentric drawing, free of crossings). Then the rings are relaxed and the rest is hung on.
    -> list of mols."""
    import numpy as np
    import networkx as nx
    G = nx.Graph()
    G.add_edges_from((b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds() if b.IsInRing())
    if G.number_of_nodes() < 6:
        return []
    comp = max(nx.connected_components(G), key=len)
    G = G.subgraph(comp).copy()
    ok, emb = nx.check_planarity(G)
    if not ok:
        return []
    faces, seen = [], set()
    for u, v in emb.edges():
        if (u, v) in seen:
            continue
        faces.append(emb.traverse_face(u, v, mark_half_edges=seen))
    order = sorted(range(len(faces)), key=lambda k: -len(faces[k]))
    out = []
    for fo in order[:max_faces]:
        if deadline is not None and time.time() > deadline:
            break
        f = faces[fo]
        if len(set(f)) != len(f):
            continue
        nodes = sorted(G.nodes())
        dummies = [k for k in range(len(faces)) if k != fo]
        names = nodes + [("face", k) for k in dummies]
        idx = {a: k for k, a in enumerate(names)}
        adj = {a: set(G.neighbors(a)) for a in nodes}
        for k in dummies:
            d = ("face", k)
            adj[d] = set(faces[k])
            for a in set(faces[k]):
                adj[a].add(d)
        X = np.zeros((len(names), 2))
        R = BOND * len(f) / (2 * math.pi)
        for k, a in enumerate(f):
            X[idx[a]] = (R * math.cos(2 * math.pi * k / len(f)), R * math.sin(2 * math.pi * k / len(f)))
        inner = [a for a in names if a not in set(f)]
        if inner:
            ii = {a: k for k, a in enumerate(inner)}
            A = np.zeros((len(inner), len(inner)))
            bx = np.zeros((len(inner), 2))
            for a in inner:
                r = ii[a]
                A[r, r] = len(adj[a])
                for b in adj[a]:
                    if b in ii:
                        A[r, ii[b]] -= 1
                    else:
                        bx[r] += X[idx[b]]
            try:
                sol = np.linalg.solve(A, bx)
            except np.linalg.LinAlgError:
                continue
            for a in inner:
                X[idx[a]] = sol[ii[a]]
        core = {a: X[idx[a]] for a in nodes}
        try:
            out.append(_finish(m, core, deadline=deadline))
        except Exception:
            continue
    return out


def proposal_rdkit_sampled(m, seed=0):
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    mm = Chem.Mol(m)
    rdDepictor.SetPreferCoordGen(False)
    rdDepictor.Compute2DCoords(mm, nFlipsPerSample=2, nSample=60, sampleSeed=seed, permuteDeg4Nodes=True)
    return mm


def proposal_coordgen_best(m):
    from rdkit import Chem
    from rdkit.Chem import rdCoordGen
    mm = Chem.Mol(m)
    p = rdCoordGen.CoordGenParams()
    p.minimizerPrecision = p.sketcherBestPrecision
    rdCoordGen.AddCoords(mm, p)
    return mm


# ------------------------------------------------------------------ class templates
# bicyclo[2.2.1]heptane, atoms in the order C1 C2 C3 C4 C5 C6 C7 (C7 the one-atom bridge)
_NORBORNANE_Q = "[R]12~[R]~[R]~[R](~[R]~[R]~1)~[R]~2"
# morphinan: N17, C16, C15, C13, C5..C8, C14, C9, C10, C11 (ring A: C11, C1..C4, C12)
_MORPHINAN_Q = ("[#7]1~[#6]~[#6]~[#6]23~[#6]~[#6]~[#6]~[#6]~[#6]~2~[#6]~1~[#6]~[#6]1~[#6]~3~[#6]~[#6]~[#6]~[#6]~1")


def _query(smarts, _cache={}):
    from rdkit import Chem
    if smarts not in _cache:
        _cache[smarts] = Chem.MolFromSmarts(smarts)
    return _cache[smarts]


def _isolated_ring_system(m, atoms):
    """True when no ring shares atoms with `atoms` and also reaches outside them (the bicycle is not fused)."""
    s = set(atoms)
    return all(not (set(r) & s) or set(r) <= s for r in m.GetRingInfo().AtomRings())


def template_norbornane(m):
    """A bicyclo[2.2.1]heptane (bornane, camphor, borneol ...) drawn in customary IUPAC/literature orientation (
    pp. 195-196): a hexagon standing on a corner, the one-atom bridge C7 as a vertical line through its
    middle, two groups on C7 as a short horizontal bar inside the hexagon. Those two bonds are drawn at
    0.55 of a bond -- there is no room for more inside the ring, and longer they cross it -- so the
    drawing keeps a bond-length spread of about 0.45 by design. The substituted side is put on the right,
    the substituted bridgehead on top. -> mol with 2D coordinates or None."""
    from rdkit import Chem
    mt = m.GetSubstructMatch(_query(_NORBORNANE_Q))
    if not mt or not _isolated_ring_system(m, mt):
        return None
    c1, c2, c3, c4, c5, c6, c7 = mt
    core = set(mt)

    def subs(i):
        return [n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() not in core]
    if len(subs(c5)) + len(subs(c6)) > len(subs(c2)) + len(subs(c3)):
        c2, c3, c5, c6 = c6, c5, c3, c2                       # substituted side to the right
    if len(subs(c4)) > len(subs(c1)):
        c1, c4, c2, c3, c6, c5 = c4, c1, c3, c2, c5, c6       # substituted bridgehead on top
    B, h = BOND, BOND * math.sqrt(3) / 2
    xy = {c1: (0.0, B), c2: (h, B / 2), c3: (h, -B / 2), c4: (0.0, -B), c5: (-h, -B / 2), c6: (-h, B / 2), c7: (0.0, 0.0)}
    s7 = subs(c7)
    if len(s7) > 2:
        return None
    for k, i in enumerate(s7):
        xy[i] = ((-0.55 if (k == 0 and len(s7) == 2) or len(s7) == 1 else 0.55) * B, 0.0)
    for top, sign in ((c1, 1.0), (c4, -1.0)):
        st = subs(top)
        if len(st) == 1:
            xy[st[0]] = (0.0, sign * 2 * B)
        elif len(st) == 2:
            xy[st[0]], xy[st[1]] = (-0.5 * B, sign * (B + h)), (0.5 * B, sign * (B + h))
    mm = _place_rest(m, xy)
    for i in s7:
        mm.GetBondBetweenAtoms(c7, i).SetIntProp("_designed_short", 1)
    relax(mm, frozen=list(xy))
    return mm


# The morphinan skeleton in customary orientation: aromatic ring A upper left, the 4,5-ether
# bridge to the lower left, ring C below, N to the right, and the C15-C16 bridge drawn across the C9-C10 bond
# (the one crossing of that drawing; a morphinan has no drawing without either a crossing or a ring drawn
# round another). Coordinates in _MORPHINAN_Q order, then the ether O; taken from the layout this module
# found for codeine (a 3D view, relaxed: bond lengths within 7 %), 1.5 units per bond.
_MORPHINAN_XY = [(3.444, -0.011), (2.351, 1.013), (0.811, 0.600), (0.003, -0.671), (-1.090, -1.687), (-0.779, -3.157),
                 (0.627, -3.683), (1.768, -2.705), (1.377, -1.268), (1.952, 0.120), (1.402, 1.613), (-0.060, 1.917),
                 (-0.779, 0.603), (-2.268, 0.441), (-3.068, 1.710), (-2.368, 3.038), (-0.872, 3.174), (-2.450, -1.046)]


def template_morphinan(m):
    """A morphinan (morphine, codeine, thebaine, naloxone, dextromethorphan, salutaridine ...) laid out on
    the textbook drawing of its skeleton (_MORPHINAN_XY); the rest hung on and relaxed around it.
    -> mol with 2D coordinates or None."""
    mt = m.GetSubstructMatch(_query(_MORPHINAN_Q))
    if not mt:
        return None
    xy = {a: _MORPHINAN_XY[k] for k, a in enumerate(mt)}
    ox = [n.GetIdx() for n in m.GetAtomWithIdx(mt[13]).GetNeighbors()
          if n.GetIdx() not in xy and m.GetBondBetweenAtoms(n.GetIdx(), mt[4]) is not None]
    if ox:
        xy[ox[0]] = _MORPHINAN_XY[17]
    mm = _place_rest(m, xy)
    for u, v in ((mt[1], mt[2]), (mt[9], mt[10])):  # C16-C15 drawn across C9-C10, as in the book
        mm.GetBondBetweenAtoms(u, v).SetIntProp("_designed_crossing", 1)
    relax(mm, frozen=list(xy))
    return mm


def orient_morphinan(mm):
    """Turn (and if needed mirror) a drawing that holds a morphinan skeleton into the textbook orientation
    (customary orientation): aromatic ring A upper left, N to the right, ring C below the line from A to N. Mirroring
    a 2D drawing keeps the molecule: wedges are chosen again from the coordinates. -> True if it applied."""
    import numpy as np
    mt = mm.GetSubstructMatch(_query(_MORPHINAN_Q))
    if not mt:
        return False
    c = mm.GetConformer()
    X = np.array([[c.GetAtomPosition(i).x, c.GetAtomPosition(i).y] for i in range(mm.GetNumAtoms())])
    ring_a, ring_c = [mt[i] for i in range(11, 17)], [mt[i] for i in range(3, 9)]

    def turn(X):                                   # the line from ring A to N at -20 degrees
        v = X[mt[0]] - X[ring_a].mean(0)
        t = math.radians(-20.0) - math.atan2(v[1], v[0])
        return X @ np.array([[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]]).T
    X = turn(X)
    a_, n_, c_ = X[ring_a].mean(0), X[mt[0]], X[ring_c].mean(0)
    if (n_[0] - a_[0]) * (c_[1] - a_[1]) - (n_[1] - a_[1]) * (c_[0] - a_[0]) > 0:   # ring C above the line
        X[:, 1] *= -1
        X = turn(X)
    for i in range(len(X)):
        c.SetAtomPosition(i, (float(X[i, 0]), float(X[i, 1]), 0.0))
    return True


# ------------------------------------------------------------------ the search
def better(d_new, d_old, margin=0.05):
    """Is layout `d_new` worth replacing `d_old`? Never when it has more atoms on top of each other; not when it
    has more atoms sitting on a bond or labels side by side (when both were counted) unless it has fewer atoms
    on atoms + crossing bonds + atoms on a bond (onbond); otherwise fewer atoms on atoms + crossing bonds +
    onbond, or as many and fewer circle-rings, or the same counts and a bond-length spread smaller by at least
    `margin`."""
    if d_new is None:
        return False
    if d_old is None:
        return True
    a, b = rank(d_new), rank(d_old)
    if d_new["overlap"] > d_old["overlap"]:
        return False                                  # never more atoms on top of each other, whatever else it gains
    if d_new.get("near", 0) > d_old.get("near", d_new.get("near", 0)) and a[0] >= b[0]:
        return False                                  # no new atom on a bond, unless it takes away a crossing
    if a[:2] != b[:2]:
        return a[:2] < b[:2]
    return d_new["spread"] <= d_old["spread"] - margin


def search(smiles, budget=20.0, start=None, steroid=False, verbose=False):
    """-> list of (name, mol with 2D coords, defects), best first (ties: the cheaper proposal first), every one
    keeping the identity of the SMILES in memory. `start`: an RDKit mol holding the current layout, relaxed
    first. `steroid`: only relax `start` (a steroid keeps its customary orientation). Stops at the first
    proposal with no measured defect and no atom sitting on a bond, or when `budget` seconds are spent
    (checked between proposals: one 3D embedding of a large molecule can run past it)."""
    from rdkit import Chem, rdBase
    t0 = time.time()
    deadline = t0 + budget
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return []
    ref = Chem.MolToInchiKey(m)
    found = []

    def consider(name, mm, do_relax=True):
        if mm is None or not mm.GetNumConformers():
            return
        cands = [(name, mm)]
        if do_relax:
            r = Chem.Mol(mm)
            try:
                relax(r, deadline=deadline + 5)
                cands.append((name + "+relax", r))
            except Exception:
                pass
        for nm, x in cands:
            if not steroid:
                orient_morphinan(x)
            if not layout_keeps_identity(x, ref):
                if verbose:
                    print(f"  {nm}: identity lost")
                continue
            d = mol_layout_defects(x)
            d["near"] = near_misses(x)
            ds = designed_spread(x)
            if ds is not None:                              # a template's short bonds are its design
                d = dict(d, spread_raw=d["spread"], spread=ds,
                         by_design=sum(1 for b in x.GetBonds() if b.HasProp("_designed_short")))
            dc = designed_crossings(x)
            if dc:                                          # ... and so is the textbook's own crossing
                d = dict(d, crossing_raw=d["crossing"], crossing=d["crossing"] - dc, crossing_by_design=dc)
            if verbose:
                print(f"  {nm}: {d}  ({time.time() - t0:.1f} s)")
            found.append((nm, x, d))

    steps = []
    if not steroid:                                     # a textbook class template first
        steps += [("bornane-template", lambda: template_norbornane(m), True),
                  ("morphinan-template", lambda: template_morphinan(m), True)]
    if start is not None:
        steps.append(("relaxed", lambda: start, False))
    if not steroid:
        steps += [("rdkit-sampled", lambda: proposal_rdkit_sampled(m), False),
                  ("coordgen-best", lambda: proposal_coordgen_best(m), False),
                  ("planar", lambda: proposal_planar(m, deadline=deadline), False),
                  ("3d-view", lambda: proposals_from_3d(m, deadline=deadline), False)]
    with rdBase.BlockLogs():
        for name, fn, final in steps:
            if time.time() > deadline:
                break
            try:
                r = fn()
            except Exception as ex:
                if verbose:
                    print(f"  {name}: {type(ex).__name__}: {ex}")
                continue
            if r is None:
                continue
            many = isinstance(r, list)
            for k, mm in enumerate(r if many else [r]):
                if name == "relaxed":
                    mm = Chem.Mol(mm)
                    relax(mm, deadline=deadline + 5)
                consider(f"{name}{k}" if many else name, mm, do_relax=not final and name != "relaxed")
            top = min(found, key=lambda t: rank(t[2]))[2] if found else None
            if top is not None and not is_defective(top) and not top.get("near"):
                break
    found.sort(key=lambda t: rank(t[2]))
    return found


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--smiles")
    ap.add_argument("--budget", type=float, default=20.0)
    ap.add_argument("--mol")
    ap.add_argument("--proportional", action="store_true",
                    help="v47, opt-in: judge a macrocycle's bond lengths in proportion (bond_length_profile), "
                         "not by longest minus shortest; same as CSS_MACROCYCLE_PROPORTIONAL=1")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if a.proportional:
        os.environ["CSS_MACROCYCLE_PROPORTIONAL"] = "1"
    if not a.smiles:
        ap.error("--smiles or --selftest")
    res = search(a.smiles, budget=a.budget, verbose=True)
    if not res:
        print("no layout kept the identity")
        return 1
    name, mm, d = res[0]
    print("best:", name, d)
    pf = bond_length_profile(mm)
    print(f"bond lengths: {pf['within'] * 100:.0f} % of {pf['n']} within 10 % of the median, {pf['far']} more than 25 % off, "
          f"worst {pf['worst'] * 100:.0f} %" + (" (a macrocycle)" if pf["macrocycle"] else ""))
    if a.mol:
        from rdkit import Chem
        open(a.mol, "w").write(Chem.MolToMolBlock(mm))
    return 0


def selftest():
    """Checks of the measures, the relaxation, the class templates and the search; each with a mutation control
    (the input is shown to carry the defect, or the guarded mistake is shown to happen without the guard)."""
    import numpy as np
    from rdkit import Chem, rdBase
    from rdkit.Chem import rdDepictor
    fails, n = [], 0
    rdBase.DisableLog("rdApp.*")

    def ok(cond, msg):
        nonlocal n
        n += 1
        if not cond:
            fails.append(msg)

    def laid(smi, how="rdkit"):
        m = Chem.MolFromSmiles(smi)
        rdDepictor.SetPreferCoordGen(False)
        rdDepictor.Compute2DCoords(m)
        return m
    # 1 measures: two bonds drawn across each other count 1, a zigzag chain counts 0; an atom on a bond is a
    #   near miss and a clean chain has none
    c4 = _with_coords(Chem.MolFromSmiles("CCCC"), [(0, 0), (1.5, 1.5), (0, 1.5), (1.5, 0)])
    zz = _with_coords(Chem.MolFromSmiles("CCCC"), [(0, 0), (1.3, 0.75), (2.6, 0), (3.9, 0.75)])
    d1, d2 = mol_layout_defects(c4), mol_layout_defects(zz)
    ok(d1["crossing"] == 1 and d2["crossing"] == 0 and d2["overlap"] == 0 and d2["spread"] < 1e-6,
       f"1: crossing measured {d1} / clean {d2}")
    tee = _with_coords(Chem.MolFromSmiles("CCCC.C"), [(0, 0), (1.5, 0), (3.0, 0), (4.5, 0), (1.5, 0.2)])
    ok(near_misses(tee) >= 1 and near_misses(zz) == 0, f"1: near misses {near_misses(tee)} (want >= 1) / {near_misses(zz)}")
    # 2 is_defective / better: the v45 definition; never more atoms on a bond unless a crossing goes
    D = lambda o=0, c=0, p=0, s=0.0, nr=0: dict(overlap=o, crossing=c, polygon=p, spread=s, near=nr)
    ok(is_defective(D(s=0.2)) and not is_defective(D(s=0.1)) and is_defective(D(c=1)), "2: is_defective")
    ok(better(D(s=0.02), D(s=0.5)) and not better(D(s=0.47), D(s=0.5)) and better(D(c=0, s=0.9), D(c=1))
       and not better(D(s=0.02, nr=1), D(s=0.5, nr=0)) and better(D(c=0, nr=1), D(c=1, nr=0))
       and not better(D(o=1, c=0), D(o=0, c=2)) and better(D(o=0, c=1), D(o=1, c=1)),
       "2: better() truth table")
    # 2b (v46): an atom ON a bond (onbond, chemdraw_render's layout-B10 measure) is counted here too, is a defect,
    #   and weighs like a crossing in better(); the same chain with the atom 0.5 bond off has none [control]
    tee0 = _with_coords(Chem.MolFromSmiles("CCC.CO"), [(0, 0), (1.5, 0), (3.0, 0), (2.25, 0.0), (2.25, 1.5)])
    tee1 = _with_coords(Chem.MolFromSmiles("CCC.CO"), [(0, 0), (1.5, 0), (3.0, 0), (2.25, 0.75), (2.25, 2.25)])
    ob0, ob1 = mol_layout_defects(tee0), mol_layout_defects(tee1)
    Do = lambda c=0, ob=0: dict(overlap=0, crossing=c, onbond=ob, polygon=0, spread=0.0)
    ok(ob0["onbond"] == 1 and ob0["crossing"] == 0 and ob1["onbond"] == 0 and is_defective(Do(ob=1))
       and better(Do(), Do(ob=1)) and not better(Do(ob=1), Do()) and not better(Do(ob=1), Do(c=1)),
       f"2b: onbond measured {ob0} / {ob1}; is_defective / better() do not count it")
    # 3 relax: morphine as RDKit lays it out has atoms on atoms and bonds 146 % apart (the mutation control:
    #   the input is wrong); relaxed, none on top of each other, within 15 %, no crossing added, same compound
    smi_m = "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O"
    m = laid(smi_m)
    ref = Chem.MolToInchiKey(Chem.MolFromSmiles(smi_m))
    d0 = mol_layout_defects(m)
    x = Chem.Mol(m)
    relax(x)
    d3 = mol_layout_defects(x)
    ok(d0["overlap"] >= 1 and d0["spread"] > 1.0, f"3: control: the RDKit morphine is not defective ({d0})")
    ok(d3["overlap"] == 0 and d3["spread"] < 0.15 and d3["crossing"] <= d0["crossing"] and layout_keeps_identity(x, ref),
       f"3: relaxed morphine {d3}")
    # 4 the E/Z guard: rifampicin laid out by RDKit and relaxed keeps every double bond's geometry. Mutation
    #   control: with a guard that only compares signs (no 10-degree margin) the relaxation turns one
    #   substituent onto the double-bond line and the drawing reads back with an undefined C=C
    smi_r = ("C[C@H]1/C=C/C=C(\\C(=O)NC2=C(C(=C3C(=C2O)C(=C(C4=C3C(=O)[C@](O4)(O/C=C/[C@@H]([C@H]([C@H]([C@@H]([C@@H]"
             "([C@@H]([C@H]1O)C)O)C)OC(=O)C)C)OC)C)C)O)O)/C=N/N5CCN(CC5)C)/C")
    mr = laid(smi_r)
    refr = Chem.MolToInchiKey(Chem.MolFromSmiles(smi_r))
    xr = Chem.Mol(mr)
    relax(xr)
    ok(layout_keeps_identity(mr, refr) and layout_keeps_identity(xr, refr), "4: relaxed rifampicin is not the same compound")
    keep = _Model.ez_signs

    def plain(self, X):
        if not len(self.EZ):
            return np.zeros(0)
        a, b, c, d = (X[self.EZ[:, i]] for i in range(4))
        sd = lambda p, q, r: (q[:, 0] - p[:, 0]) * (r[:, 1] - p[:, 1]) - (q[:, 1] - p[:, 1]) * (r[:, 0] - p[:, 0])
        return np.sign(sd(b, c, a) * sd(b, c, d))
    try:
        _Model.ez_signs = plain
        xm = Chem.Mol(mr)
        relax(xm)
        ok(not layout_keeps_identity(xm, refr), "4: control: a sign-only E/Z guard kept rifampicin too (the check proves nothing)")
    finally:
        _Model.ez_signs = keep
    # 5 the bornane template: camphor as the textbook draws it -- hexagon on a corner, C7 in its middle, the
    #   gem-dimethyl a short bar inside, no crossing and no atom on atom; the two short bonds are the design
    #   (spread without them ~0, with them ~0.45); C1 (methyl) on top, the ketone on the right
    smi_c = "CC1(C2CCC1(C(=O)C2)C)C"
    tc = template_norbornane(Chem.MolFromSmiles(smi_c))
    dc = mol_layout_defects(tc) if tc is not None else None
    ok(tc is not None and dc["crossing"] == 0 and dc["overlap"] == 0 and 0.35 < dc["spread"] < 0.55
       and (designed_spread(tc) or 9) < 0.05 and layout_keeps_identity(tc, Chem.MolToInchiKey(Chem.MolFromSmiles(smi_c))),
       f"5: bornane template on camphor: {dc}, designed spread {designed_spread(tc) if tc is not None else None}")
    if tc is not None:
        mt = tc.GetSubstructMatch(_query(_NORBORNANE_Q))
        cf = tc.GetConformer()
        o = next(a.GetIdx() for a in tc.GetAtoms() if a.GetSymbol() == "O")
        top = max(mt[0], mt[3], key=lambda i: cf.GetAtomPosition(i).y)
        ok(len([nb for nb in tc.GetAtomWithIdx(top).GetNeighbors() if nb.GetIdx() not in mt]) == 1
           and cf.GetAtomPosition(o).x > cf.GetAtomPosition(mt[6]).x, "5: camphor not in the textbook orientation")
    mcam = laid(smi_c)
    ok(mol_layout_defects(mcam)["crossing"] >= 1, "5: control: RDKit's own camphor has no crossing (the check proves nothing)")
    ok(template_norbornane(Chem.MolFromSmiles("CN1C2CCC1CC(O)C2")) is None, "5: the bornane template matched a tropane")
    # 6 the morphinan template: codeine on the book's drawing -- ring A upper left, N right, ring C below,
    #   overlap 0, the one crossing is the C15-C16 bridge over C9-C10 (by design), same compound
    smi_cod = "CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)OC)O[C@H]3[C@H](C=C4)O"
    tm = template_morphinan(Chem.MolFromSmiles(smi_cod))
    dm = mol_layout_defects(tm) if tm is not None else None
    ok(tm is not None and dm["overlap"] == 0 and dm["crossing"] == designed_crossings(tm) == 1 and dm["spread"] < 0.15
       and layout_keeps_identity(tm, Chem.MolToInchiKey(Chem.MolFromSmiles(smi_cod))), f"6: morphinan template on codeine: {dm}")
    # 7 orientation: a mirrored morphine drawing is turned back (ring C below the line from ring A to N)
    mo = laid(smi_m)
    cf = mo.GetConformer()
    for i in range(mo.GetNumAtoms()):
        p = cf.GetAtomPosition(i)
        cf.SetAtomPosition(i, (p.x, -p.y, 0.0))
    orient_morphinan(mo)
    mt = mo.GetSubstructMatch(_query(_MORPHINAN_Q))
    X = np.array([[cf.GetAtomPosition(i).x, cf.GetAtomPosition(i).y] for i in range(mo.GetNumAtoms())])
    A, N, C = X[[mt[i] for i in range(11, 17)]].mean(0), X[mt[0]], X[[mt[i] for i in range(3, 9)]].mean(0)
    ok(A[0] < N[0] and A[1] > N[1] and (N[0] - A[0]) * (C[1] - A[1]) - (N[1] - A[1]) * (C[0] - A[0]) < 0
       and layout_keeps_identity(mo, ref), f"7: morphinan orientation A={A} N={N} C={C}")
    # 8 the search: camphor -> the bornane template first; a steroid only gets its given layout relaxed
    rs = search(smi_c, budget=10)
    ok(rs and rs[0][0] == "bornane-template", f"8: camphor search chose {rs[0][0] if rs else None}")
    smi_s = "C[C@H](CCCC(C)C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"
    rss = search(smi_s, budget=10, start=laid(smi_s), steroid=True)
    ok(rss and all(r[0] == "relaxed" for r in rss), f"8: a steroid got other proposals: {[r[0] for r in rss]}")
    # 9 a planar embedding draws a trichothecene ring system without a crossing (RDKit's own has one: control)
    smi_t = "CC1=C[C@@H]2[C@](CC1)([C@]3(C[C@H]([C@H]([C@@]34CO4)O2)O)C)C"
    pl = proposal_planar(Chem.MolFromSmiles(smi_t))
    ok(mol_layout_defects(laid(smi_t))["crossing"] >= 1 and any(mol_layout_defects(p)["crossing"] == 0 for p in pl),
       f"9: planar proposals {[mol_layout_defects(p) for p in pl]}")
    # 10 two heteroatom labels side by side (O...O 0.81 bond, neither bonded nor sharing a neighbour) count as
    #    a near miss; the control: without the label part (label_thr=0) the same drawing counts nothing, and
    #    two carbons in the same places count nothing either
    oo = _with_coords(Chem.MolFromSmiles("OCCO"), [(0, 0), (1.3, 0.75), (1.3, 2.25), (0.2, 1.2)])
    cc = _with_coords(Chem.MolFromSmiles("CCCC"), [(0, 0), (1.3, 0.75), (1.3, 2.25), (0.2, 1.2)])
    ok(near_misses(oo) == 1 and near_misses(oo, label_thr=0) == 0 and near_misses(cc) == 0,
       f"10: label pair counted {near_misses(oo)} (want 1), without labels {near_misses(oo, label_thr=0)}, carbons {near_misses(cc)}")
    # 11 (v47) bonds in proportion: a 15-membered ring ketone (exaltone) with ONE bond 20 % long. The max-min
    #    spread calls it a defect (0.20); in proportion it is 1 bond of 16 outside 10 % and none past 25 %
    #    (0.06): no defect. Controls: the same bond 30 % long is a defect either way (it adds 1); the same 20 %
    #    in cyclohexanone, no macrocycle, keeps the max-min spread; and with the opt-in off nothing changes.
    #    (RDKit draws this ring as a circle of bonds, which stays a defect of its own: `polygon` is left out here.)
    def stretched(smi, by):
        mm = laid(smi)
        o = next(a.GetIdx() for a in mm.GetAtoms() if a.GetSymbol() == "O")
        cb = mm.GetAtomWithIdx(o).GetNeighbors()[0].GetIdx()
        cf_ = mm.GetConformer()
        po, pc = cf_.GetAtomPosition(o), cf_.GetAtomPosition(cb)
        cf_.SetAtomPosition(o, (pc.x + (po.x - pc.x) * (1 + by), pc.y + (po.y - pc.y) * (1 + by), 0.0))
        return mm
    ex20, ex30, cy20 = stretched("O=C1CCCCCCCCCCCCCC1", 0.20), stretched("O=C1CCCCCCCCCCCCCC1", 0.30), stretched("O=C1CCCCC1", 0.20)
    pf = bond_length_profile(ex20)
    ok(pf["macrocycle"] and pf["n"] == 16 and pf["far"] == 0 and abs(pf["within"] - 15 / 16) < 1e-6 and abs(pf["worst"] - 0.20) < 1e-3
       and not bond_length_profile(cy20)["macrocycle"] and bond_length_profile(ex30)["far"] == 1,
       f"11: profile of the stretched macrocycle {pf}")
    cl, pr = mol_layout_defects(ex20, proportional=False), mol_layout_defects(ex20, proportional=True)
    nopoly = lambda d: dict(d, polygon=0)
    ok(abs(cl["spread"] - 0.20) < 1e-3 and is_defective(nopoly(cl)) and abs(pr["spread"] - 1 / 16) < 1e-6
       and not is_defective(nopoly(pr)) and pr["polygon"] == cl["polygon"] == 1 and sorted(cl) == sorted(pr),
       f"11: one bond 20 % long in a macrocycle: max-min {cl['spread']:.3f}, in proportion {pr['spread']:.3f}")
    ok(is_defective(nopoly(mol_layout_defects(ex30, proportional=True))) and mol_layout_defects(ex30, proportional=True)["spread"] > 1.0
       and abs(mol_layout_defects(cy20, proportional=True)["spread"] - 0.20) < 1e-3,
       "11: control: a bond 30 % long stays a defect in proportion; a six-membered ring keeps the max-min spread")
    env0 = os.environ.pop("CSS_MACROCYCLE_PROPORTIONAL", None)
    try:
        off = mol_layout_defects(ex20)["spread"]
        os.environ["CSS_MACROCYCLE_PROPORTIONAL"] = "1"
        on = mol_layout_defects(ex20)["spread"]
    finally:
        os.environ.pop("CSS_MACROCYCLE_PROPORTIONAL", None)
        if env0 is not None:
            os.environ["CSS_MACROCYCLE_PROPORTIONAL"] = env0
    ok(abs(off - 0.20) < 1e-3 and abs(on - 1 / 16) < 1e-6,
       f"11: control: the default is the max-min spread ({off:.3f}); CSS_MACROCYCLE_PROPORTIONAL=1 turns the other on ({on:.3f})")
    for f in fails:
        print("  [FAIL]", f)
    if fails:
        print(f"SELFTEST FAILED -- {len(fails)} of {n}")
        return 1
    print(f"SELFTEST OK -- {n}/{n} (incl. 10 mutation controls)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
