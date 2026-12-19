#!/usr/bin/env python3
"""org_mech_antipatterns.py - clean-room, stdlib-only validator for
organic / organometallic mechanism-diagram anti-patterns.

A "spec" is a plain dict describing a diagram. Every key is optional, and a
missing or malformed key never produces an issue (zero false positives).

Recognized keys (all optional):
  arrows               [{kind, connects, source, sink}]
  resonance_sets       [[{net_charge, electron_count, skeleton,
                          orthogonal_overlap, tetravalent_participant}]]
  atoms                [{element, bonds, lone_pairs, radical, charge,
                         major_contributor, reactive, h_count, h_shown}]
  nucleophilic_attacks [{target_element, target_charge, target_electrons,
                         concurrent_bond_break}]
  abbreviations        [{label, intended, oxygen_count}]
  bonds                [{style, meaning, in_ts}]
  rings                [{aromatic_label, sp3_count, antiaromatic_label, planar,
                         bridgehead_double_bond, ring_size}]
  conditions           "acidic" | "basic" | "neutral"
  species              [str]
  proton_transfers     [{acid_pka, base_conjugate_pka, intramolecular,
                         ring_size, shuttle}]
  carbocations         [{type, stabilized}]
  substitutions        [{mechanism, center, leaving_group, intramolecular}]
  departures           [str]
  radical_arrows       [{arrow_type, mechanism}]
  radical_chain        [{radicals_in, uses_initiator, delta_h, carrier}]
  pericyclic           [{components: [[electrons, "s"|"a"], ...], activation,
                         concerted, marked_forbidden, class, used_for,
                         stereospecific, zwitterion_intermediate}]
  metal                {group, L, X, charge, oxidation_state, d_count,
                        electron_count}
  metal_steps          [{type, d_count, geometry}]
  energetics           {kinetic_equals_thermodynamic,
                        barrier_from_product_energy, hammond_reference,
                        rate_from_delta_g}
  electrophile_sites   [str]
  additions            [{cation_degree, alternative_degree, stabilized,
                         nucleophile_site}]
"""
import json
import sys

VALENCE = {"H": 1, "B": 3, "C": 4, "N": 5, "O": 6, "F": 7, "Si": 4, "P": 5,
           "S": 6, "Cl": 7, "Br": 7, "I": 7}
ROW2 = {"B", "C", "N", "O", "F"}
ELECTRONEG = {"N", "O", "F"}
ONIUM = {"N", "O", "S", "P"}

RULES = {}
_CHECKS = []


def rule(rid, title):
    def deco(fn):
        RULES[rid] = title
        _CHECKS.append((rid, fn))
        return fn
    return deco


def _L(spec, key):
    v = spec.get(key) if isinstance(spec, dict) else None
    return [x for x in v if isinstance(x, dict)] if isinstance(v, list) else []


def _D(spec, key):
    v = spec.get(key) if isinstance(spec, dict) else None
    return v if isinstance(v, dict) else {}


def _num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def _electrons(a):
    """Electrons around an atom: 2*bond order + 2*lone pairs + radical e-."""
    if not (_num(a.get("bonds")) and _num(a.get("lone_pairs"))):
        return None
    rad = a.get("radical", 0) if _num(a.get("radical", 0)) else 0
    return 2 * a["bonds"] + 2 * a["lone_pairs"] + rad


@rule("MECH-AP-001", "Equilibrium arrow used for resonance, or resonance arrow used for equilibrium")
def r001(s):
    out = []
    for a in _L(s, "arrows"):
        k, c = a.get("kind"), a.get("connects")
        if k == "equilibrium" and c == "resonance":
            out.append(("error", "equilibrium arrow between resonance forms; use a double-headed resonance arrow"))
        if k == "resonance" and c in ("acid_base", "equilibrium", "species"):
            out.append(("error", "resonance arrow between interconverting species; use equilibrium arrows"))
    return out


@rule("MECH-AP-002", "Resonance forms differ in net charge, electron count or atom positions")
def r002(s):
    out = []
    v = s.get("resonance_sets") if isinstance(s, dict) else None
    for grp in v if isinstance(v, list) else []:
        if not isinstance(grp, list):
            continue
        forms = [f for f in grp if isinstance(f, dict)]
        for key in ("net_charge", "electron_count", "skeleton"):
            vals = {repr(f[key]) for f in forms if key in f}
            if len(vals) > 1:
                out.append(("error", "resonance forms differ in %s (not resonance: different species)" % key))
    return out


@rule("MECH-AP-003", "Resonance through orthogonal orbitals or a tetravalent sp3 C/N")
def r003(s):
    out = []
    v = s.get("resonance_sets") if isinstance(s, dict) else None
    for grp in v if isinstance(v, list) else []:
        for f in grp if isinstance(grp, list) else []:
            if not isinstance(f, dict):
                continue
            if f.get("orthogonal_overlap") is True:
                out.append(("error", "delocalization drawn between orthogonal orbitals (e.g. bridgehead lone pair)"))
            if f.get("tetravalent_participant") is True:
                out.append(("error", "saturated tetravalent C/N cannot take part in resonance"))
    return out


@rule("MECH-AP-004", "Octet expansion on second-row atom (or S=O/P=O drawn as true pi bond)")
def r004(s):
    out = []
    for a in _L(s, "atoms"):
        e = _electrons(a)
        if e is None:
            continue
        el = a.get("element")
        if el in ROW2 and e > 8:
            out.append(("error", "%s drawn with %d valence electrons (>8)" % (el, e)))
        elif el in ("S", "P") and e > 8:
            out.append(("warn", "%s drawn with expanded octet; prefer charge-separated ylidic form" % el))
    return out


@rule("MECH-AP-005", "Electronegative atom lacking an octet in a major contributor")
def r005(s):
    out = []
    for a in _L(s, "atoms"):
        e = _electrons(a)
        if e is not None and a.get("element") in ELECTRONEG and a.get("major_contributor") is True and e < 8:
            out.append(("error", "electron-deficient %s in major contributor" % a.get("element")))
    return out


@rule("MECH-AP-006", "Nucleophile attacks a formally positive but octet-complete heteroatom")
def r006(s):
    out = []
    for t in _L(s, "nucleophilic_attacks"):
        q, e = t.get("target_charge"), t.get("target_electrons")
        if (_num(q) and q > 0 and _num(e) and e >= 8 and t.get("target_element") in ONIUM
                and t.get("concurrent_bond_break") is not True):
            out.append(("error", "formal + charge is not electron deficiency; attack the adjacent carbon or break a bond"))
    return out


@rule("MECH-AP-007", "Formal charge / lone-pair bookkeeping inconsistent")
def r007(s):
    out = []
    for a in _L(s, "atoms"):
        el = a.get("element")
        if el not in VALENCE or not all(_num(a.get(k)) for k in ("bonds", "lone_pairs", "charge")):
            continue
        rad = a.get("radical", 0) if _num(a.get("radical", 0)) else 0
        fc = VALENCE[el] - 2 * a["lone_pairs"] - rad - a["bonds"]
        if fc != a["charge"]:
            out.append(("error", "%s formal charge drawn %s, computed %s" % (el, a["charge"], fc)))
    return out


ABBR = {"Ac": ("acetyl", 1), "AcO": ("acetoxy", 2), "OAc": ("acetoxy", 2),
        "Ts": ("tosyl", 2), "TsO": ("tosylate", 3), "OTs": ("tosylate", 3),
        "Ms": ("mesyl", 2), "MsO": ("mesylate", 3), "OMs": ("mesylate", 3),
        "Bz": ("benzoyl", 1), "Bn": ("benzyl", 0)}


@rule("MECH-AP-008", "Abbreviation confusion (Ac/AcO, Ts/TsO, Bz/Bn) or oxygen miscount")
def r008(s):
    out = []
    for a in _L(s, "abbreviations"):
        lab = a.get("label")
        if lab not in ABBR:
            continue
        mean, ox = ABBR[lab]
        if "intended" in a and a["intended"] != mean:
            out.append(("error", "%s means %s, not %s" % (lab, mean, a["intended"])))
        if _num(a.get("oxygen_count")) and a["oxygen_count"] != ox:
            out.append(("error", "%s contains %d O, drawn/assumed %s" % (lab, ox, a["oxygen_count"])))
    return out


@rule("MECH-AP-009", "Dashed line ambiguous between partial bond and stereo bond")
def r009(s):
    out = []
    for b in _L(s, "bonds"):
        if b.get("style") != "dashed":
            continue
        if b.get("meaning") == "stereo":
            out.append(("error", "plain dashed line used for stereo; use hashed wedge (dashes = partial bonds)"))
        elif b.get("in_ts") is True and "meaning" not in b:
            out.append(("warn", "dashed TS bond without declared meaning"))
    return out


@rule("MECH-AP-010", "Implicit H at reactive center hides species identity")
def r010(s):
    out = []
    for a in _L(s, "atoms"):
        if a.get("reactive") is True and _num(a.get("h_count")) and a["h_count"] > 0 and a.get("h_shown") is False:
            out.append(("error", "draw H explicitly at reactive center (alkane vs radical vs cation ambiguous)"))
    return out


@rule("MECH-AP-011", "Aromaticity mislabel or Bredt-violating bridgehead alkene")
def r011(s):
    out = []
    for r in _L(s, "rings"):
        if r.get("aromatic_label") is True and _num(r.get("sp3_count")) and r["sp3_count"] > 0:
            out.append(("error", "ring with sp3 CH2 labeled aromatic"))
        if r.get("antiaromatic_label") is True and r.get("planar") is False:
            out.append(("error", "nonplanar ring labeled antiaromatic"))
        if r.get("bridgehead_double_bond") is True and _num(r.get("ring_size")) and r["ring_size"] < 8:
            out.append(("error", "bridgehead pi bond in small bicycle (Bredt)"))
    return out


BASIC_BAD = {"H+", "H3O+", "carbocation", "strong_acid", "oxocarbenium_free"}
ACID_BAD = {"enolate", "alkoxide", "hydroxide", "amide_anion", "carbanion", "strong_base"}


@rule("MECH-AP-012", "Species incompatible with stated acidic/basic conditions")
def r012(s):
    out = []
    cond = s.get("conditions") if isinstance(s, dict) else None
    sp = s.get("species") if isinstance(s, dict) else None
    sp = [x for x in sp if isinstance(x, str)] if isinstance(sp, list) else []
    for x in sp:
        if cond == "basic" and x in BASIC_BAD:
            out.append(("error", "%s drawn under basic conditions" % x))
        if cond == "acidic" and x in ACID_BAD:
            out.append(("error", "%s drawn under acidic conditions" % x))
        if x == "ammonium_nucleophile":
            out.append(("error", "protonated amine has no lone pair to act as nucleophile"))
    return out


@rule("MECH-AP-013", "Proton transfer with implausible pKa gap (>8 units uphill)")
def r013(s):
    out = []
    for p in _L(s, "proton_transfers"):
        a, b = p.get("acid_pka"), p.get("base_conjugate_pka")
        if _num(a) and _num(b) and a - b > 8:
            out.append(("error", "deprotonation uphill by %.1f pKa units" % (a - b)))
    return out


@rule("MECH-AP-014", "Intramolecular proton transfer via strained <=4-membered TS")
def r014(s):
    out = []
    for p in _L(s, "proton_transfers"):
        n = p.get("ring_size")
        if p.get("intramolecular") is True and _num(n) and n <= 4 and p.get("shuttle") is not True:
            out.append(("error", "%d-membered proton-transfer TS; use solvent/base shuttle" % n))
    return out


@rule("MECH-AP-015", "Curved arrow starts at an atom without electrons or ends in empty space")
def r015(s):
    out = []
    for a in _L(s, "arrows"):
        if a.get("source") in ("H_atom", "H+", "cation", "empty_orbital"):
            out.append(("error", "arrow must start at electrons (lone pair or bond), not at %s" % a.get("source")))
        if a.get("sink") in ("empty_space", "away_from_cation"):
            out.append(("error", "arrow head must end at an atom or bond"))
    return out


BAD_CATIONS = {"methyl", "primary", "aryl", "vinyl", "alkynyl", "nitrenium", "oxenium", "silylium"}


@rule("MECH-AP-016", "Unreasonably high-energy cation proposed as intermediate")
def r016(s):
    out = []
    for c in _L(s, "carbocations"):
        if c.get("type") in BAD_CATIONS and c.get("stabilized") is not True:
            out.append(("error", "unstabilized %s cation as intermediate" % c.get("type")))
    return out


@rule("MECH-AP-017", "SN2 at forbidden center (3 deg, sp2, aryl, carbonyl)")
def r017(s):
    out = []
    for x in _L(s, "substitutions"):
        if x.get("mechanism") != "SN2":
            continue
        c = x.get("center")
        if c in ("sp2", "aryl", "vinyl", "carbonyl") or (c == "3deg" and x.get("intramolecular") is not True):
            out.append(("error", "SN2 at %s center is not reasonable" % c))
    return out


HOPELESS_LG = {"H-", "O2-", "CH3-", "R-", "carbanion_unstabilized"}
POOR_SN2_LG = {"HO-", "RO-", "F-", "NH2-"}


@rule("MECH-AP-018", "Implausible leaving group (hydride, oxide dianion, carbanion, HO-/RO- in SN2)")
def r018(s):
    out = []
    dep = s.get("departures") if isinstance(s, dict) else None
    for d in dep if isinstance(dep, list) else []:
        if d in HOPELESS_LG:
            out.append(("error", "%s is not a viable leaving group" % d))
    for x in _L(s, "substitutions"):
        lg = x.get("leaving_group")
        if lg in HOPELESS_LG or (x.get("mechanism") == "SN2" and lg in POOR_SN2_LG):
            out.append(("error", "%s as SN2 leaving group" % lg))
    return out


@rule("MECH-AP-019", "Arrow type mismatches mechanism (fishhook vs full-headed)")
def r019(s):
    out = []
    for a in _L(s, "radical_arrows"):
        t, m = a.get("arrow_type"), a.get("mechanism")
        if m == "radical" and t == "full":
            out.append(("error", "one-electron radical step drawn with two-electron arrow"))
        if m == "polar" and t == "fishhook":
            out.append(("error", "two-electron polar step drawn with fishhooks"))
    return out


@rule("MECH-AP-020", "Radical chain propagation inconsistency")
def r020(s):
    out = []
    for p in _L(s, "radical_chain"):
        if _num(p.get("radicals_in")) and p["radicals_in"] >= 2:
            out.append(("error", "propagation step combines two radicals (that is termination)"))
        if p.get("uses_initiator") is True:
            out.append(("error", "initiator (or fragment) reused in propagation cycle"))
        if _num(p.get("delta_h")) and p["delta_h"] > 0:
            out.append(("warn", "endothermic propagation step"))
        if p.get("carrier") in ("H*", "HO*", "H radical", "HO radical"):
            out.append(("error", "free H/HO radical as chain carrier is implausible"))
    return out


def _wh_allowed(comps, act):
    n = 0
    for c in comps:
        if not (isinstance(c, (list, tuple)) and len(c) == 2 and _num(c[0])):
            return None
        e, f = c
        if (f == "s" and e % 4 == 2) or (f == "a" and e % 4 == 0):
            n += 1
    return (n % 2 == 1) if act == "thermal" else (n % 2 == 0)


@rule("MECH-AP-021", "Concerted pericyclic step forbidden by orbital-symmetry parity")
def r021(s):
    out = []
    for p in _L(s, "pericyclic"):
        comps, act = p.get("components"), p.get("activation")
        if not isinstance(comps, list) or not comps or act not in ("thermal", "photo"):
            continue
        ok = _wh_allowed(comps, act)
        if ok is False and p.get("concerted") is True and p.get("marked_forbidden") is not True:
            out.append(("error", "%s concerted step is symmetry-forbidden" % act))
    return out


@rule("MECH-AP-022", "Pericyclic arrows for unclassifiable step or for proton transfer/tautomerization")
def r022(s):
    out = []
    for p in _L(s, "pericyclic"):
        if "class" in p and p["class"] in ("unknown", "fictional", "", None):
            out.append(("error", "concerted step fits no recognized pericyclic class"))
        if p.get("used_for") in ("proton_transfer", "tautomerization"):
            out.append(("error", "acid/base proton transfer drawn as concerted pericyclic shift"))
    return out


@rule("MECH-AP-023", "Stereospecific pericyclic outcome explained by stepwise/zwitterion path")
def r023(s):
    out = []
    for p in _L(s, "pericyclic"):
        if p.get("stereospecific") is True and (p.get("concerted") is False or p.get("zwitterion_intermediate") is True):
            out.append(("warn", "stepwise intermediate allows bond rotation; stereospecificity unexplained"))
    return out


@rule("MECH-AP-024", "Transition-metal oxidation state / d-count / electron count inconsistent")
def r024(s):
    out = []
    m = _D(s, "metal")
    if not all(_num(m.get(k)) for k in ("group", "L", "X")):
        return out
    q = m.get("charge", 0) if _num(m.get("charge", 0)) else 0
    ox = m["X"] + q
    d = m["group"] - ox
    ve = m["group"] + 2 * m["L"] + m["X"] - q
    for k, v in (("oxidation_state", ox), ("d_count", d), ("electron_count", ve)):
        if _num(m.get(k)) and m[k] != v:
            out.append(("error", "%s drawn %s, computed %s" % (k, m[k], v)))
    if d < 0:
        out.append(("error", "negative d-count; oxidation state impossible"))
    return out


@rule("MECH-AP-025", "Organometallic step impossible for d-count or geometry")
def r025(s):
    out = []
    for st in _L(s, "metal_steps"):
        t, d = st.get("type"), st.get("d_count")
        if t == "oxidative_addition" and _num(d) and d < 2:
            out.append(("error", "oxidative addition at d%d metal" % d))
        if t == "reductive_elimination" and st.get("geometry") == "trans":
            out.append(("error", "reductive elimination requires cis ligands"))
        if t == "metallacyclopropane" and _num(d) and d == 0:
            out.append(("error", "metallacyclopropane form needs back-donating d electrons"))
    return out


@rule("MECH-AP-026", "Kinetic vs thermodynamic reasoning conflated")
def r026(s):
    out = []
    e = _D(s, "energetics")
    if e.get("kinetic_equals_thermodynamic") is True:
        out.append(("error", "kinetic product assumed equal to thermodynamic product"))
    if e.get("barrier_from_product_energy") is True or e.get("rate_from_delta_g") is True:
        out.append(("error", "rate inferred from overall free energy change"))
    if e.get("hammond_reference") == "lower":
        out.append(("error", "Hammond: compare TS to the higher-energy neighbor"))
    return out


@rule("MECH-AP-027", "Electrophile/Lewis acid binds wrong site of carbonyl compound")
def r027(s):
    out = []
    v = s.get("electrophile_sites") if isinstance(s, dict) else None
    for x in v if isinstance(v, list) else []:
        if x in ("acyl_heteroatom", "hydroxyl_O", "acyl_halide_halogen", "neutral_OH_adjacent_cation"):
            out.append(("error", "electrophile at %s; carbonyl O is the basic site" % x))
    return out


@rule("MECH-AP-028", "Regiochemistry error: less-stable cation or attack at wrong alkene carbon")
def r028(s):
    out = []
    for a in _L(s, "additions"):
        c, alt = a.get("cation_degree"), a.get("alternative_degree")
        if _num(c) and _num(alt) and c < alt and a.get("stabilized") is not True:
            out.append(("error", "cation placed on less substituted carbon (anti-Markovnikov cation)"))
        if a.get("nucleophile_site") == "alpha":
            out.append(("error", "nucleophile adds at alpha carbon of acceptor alkene; beta is electrophilic"))
    return out


def check_spec(spec):
    issues, counts = [], {}
    if not isinstance(spec, dict):
        spec = {}
    for rid, fn in _CHECKS:
        try:
            res = fn(spec)
        except Exception:  # never let malformed input crash or false-flag
            res = []
        for sev, msg in res:
            issues.append({"rule": rid, "severity": sev, "message": msg})
            counts[rid] = counts.get(rid, 0) + 1
    ec = sum(1 for i in issues if i["severity"] == "error")
    wc = sum(1 for i in issues if i["severity"] == "warn")
    return {"ok": ec == 0, "error_count": ec, "warn_count": wc,
            "issues": issues, "rule_counts": counts}


A = lambda **k: k  # noqa: E731
FIXTURES = {
    "MECH-AP-001": ({"arrows": [A(kind="resonance", connects="resonance")]},
                    {"arrows": [A(kind="equilibrium", connects="resonance")]}),
    "MECH-AP-002": ({"resonance_sets": [[A(net_charge=-1, electron_count=8), A(net_charge=-1, electron_count=8)]]},
                    {"resonance_sets": [[A(net_charge=-1), A(net_charge=0)]]}),
    "MECH-AP-003": ({"resonance_sets": [[A(orthogonal_overlap=False)]]},
                    {"resonance_sets": [[A(tetravalent_participant=True)]]}),
    "MECH-AP-004": ({"atoms": [A(element="C", bonds=4, lone_pairs=0)]},
                    {"atoms": [A(element="N", bonds=5, lone_pairs=0)]}),
    "MECH-AP-005": ({"atoms": [A(element="O", bonds=2, lone_pairs=2, major_contributor=True)]},
                    {"atoms": [A(element="O", bonds=1, lone_pairs=2, major_contributor=True)]}),
    "MECH-AP-006": ({"nucleophilic_attacks": [A(target_element="C", target_charge=1, target_electrons=6)]},
                    {"nucleophilic_attacks": [A(target_element="O", target_charge=1, target_electrons=8)]}),
    "MECH-AP-007": ({"atoms": [A(element="S", bonds=3, lone_pairs=1, charge=1)]},
                    {"atoms": [A(element="S", bonds=4, lone_pairs=0, charge=0)]}),
    "MECH-AP-008": ({"abbreviations": [A(label="OTs", intended="tosylate", oxygen_count=3)]},
                    {"abbreviations": [A(label="Bz", intended="benzyl")]}),
    "MECH-AP-009": ({"bonds": [A(style="dashed", meaning="partial", in_ts=True)]},
                    {"bonds": [A(style="dashed", meaning="stereo")]}),
    "MECH-AP-010": ({"atoms": [A(reactive=True, h_count=1, h_shown=True)]},
                    {"atoms": [A(reactive=True, h_count=1, h_shown=False)]}),
    "MECH-AP-011": ({"rings": [A(aromatic_label=True, sp3_count=0)]},
                    {"rings": [A(antiaromatic_label=True, planar=False)]}),
    "MECH-AP-012": ({"conditions": "basic", "species": ["enolate"]},
                    {"conditions": "basic", "species": ["H+"]}),
    "MECH-AP-013": ({"proton_transfers": [A(acid_pka=16, base_conjugate_pka=15.7)]},
                    {"proton_transfers": [A(acid_pka=40, base_conjugate_pka=16)]}),
    "MECH-AP-014": ({"proton_transfers": [A(intramolecular=True, ring_size=6)]},
                    {"proton_transfers": [A(intramolecular=True, ring_size=4)]}),
    "MECH-AP-015": ({"arrows": [A(source="CH_bond", sink="atom")]},
                    {"arrows": [A(source="H_atom", sink="empty_space")]}),
    "MECH-AP-016": ({"carbocations": [A(type="tertiary")]},
                    {"carbocations": [A(type="vinyl")]}),
    "MECH-AP-017": ({"substitutions": [A(mechanism="SN2", center="1deg")]},
                    {"substitutions": [A(mechanism="SN2", center="aryl")]}),
    "MECH-AP-018": ({"departures": ["Br-"], "substitutions": [A(mechanism="SN2", leaving_group="I-")]},
                    {"substitutions": [A(mechanism="SN2", leaving_group="HO-")]}),
    "MECH-AP-019": ({"radical_arrows": [A(arrow_type="fishhook", mechanism="radical")]},
                    {"radical_arrows": [A(arrow_type="full", mechanism="radical")]}),
    "MECH-AP-020": ({"radical_chain": [A(radicals_in=1, uses_initiator=False, delta_h=-10)]},
                    {"radical_chain": [A(radicals_in=2)]}),
    "MECH-AP-021": ({"pericyclic": [A(components=[[4, "s"], [2, "s"]], activation="thermal", concerted=True)]},
                    {"pericyclic": [A(components=[[2, "s"], [2, "s"]], activation="thermal", concerted=True)]}),
    "MECH-AP-022": ({"pericyclic": [A(**{"class": "cycloaddition"})]},
                    {"pericyclic": [A(used_for="tautomerization")]}),
    "MECH-AP-023": ({"pericyclic": [A(stereospecific=True, concerted=True)]},
                    {"pericyclic": [A(stereospecific=True, zwitterion_intermediate=True)]}),
    "MECH-AP-024": ({"metal": A(group=10, L=2, X=2, charge=0, oxidation_state=2, d_count=8, electron_count=16)},
                    {"metal": A(group=10, L=2, X=2, charge=0, electron_count=18)}),
    "MECH-AP-025": ({"metal_steps": [A(type="reductive_elimination", geometry="cis")]},
                    {"metal_steps": [A(type="oxidative_addition", d_count=0)]}),
    "MECH-AP-026": ({"energetics": A(hammond_reference="higher")},
                    {"energetics": A(kinetic_equals_thermodynamic=True)}),
    "MECH-AP-027": ({"electrophile_sites": ["carbonyl_O"]},
                    {"electrophile_sites": ["hydroxyl_O"]}),
    "MECH-AP-028": ({"additions": [A(cation_degree=3, alternative_degree=1, nucleophile_site="beta")]},
                    {"additions": [A(cation_degree=1, alternative_degree=2)]}),
}


def selftest():
    total = passed = 0
    total += 1
    r = check_spec({})
    if r["ok"] and not r["issues"]:
        passed += 1
    else:
        print("FAIL empty-dict false positives:", r["issues"])
    for junk in (None, [], {"atoms": "x", "metal": 3, "pericyclic": [{"components": "bad"}]}):
        total += 1
        if not check_spec(junk)["issues"]:
            passed += 1
        else:
            print("FAIL junk input produced issues:", junk)
    for rid in RULES:
        good, bad = FIXTURES[rid]
        total += 2
        if rid not in check_spec(good)["rule_counts"]:
            passed += 1
        else:
            print("FAIL pass-fixture flagged", rid)
        if rid in check_spec(bad)["rule_counts"]:
            passed += 1
        else:
            print("FAIL fail-fixture missed", rid)
    print("ORG_MECH_ANTIPATTERNS SELFTEST: %d/%d PASS" % (passed, total))
    return passed == total


def main(argv):
    if "--selftest" in argv:
        return 0 if selftest() else 1
    if "--rules" in argv:
        print(json.dumps(RULES, indent=2))
        return 0
    paths = [a for a in argv[1:] if not a.startswith("--")]
    data = json.load(open(paths[0])) if paths else json.load(sys.stdin)
    res = check_spec(data)
    print(json.dumps(res, indent=2))
    return 0 if res["ok"] else 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
