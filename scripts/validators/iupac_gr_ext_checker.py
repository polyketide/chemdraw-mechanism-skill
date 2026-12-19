#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""iupac_gr_ext_checker.py - clean-room IUPAC graphical-representation checker.

Rules: GR-HCOUNT-007, GR-CLABEL-008, GR-COLLINEAR-012, GR-FISCHER-AXIS-013,
GR-OVERLAP-016, GR-LAYOUT-STEREO-017, GR-ELECTRON-019, GR-6-DELOC-KEKULE,
GR-8-HYPERVALENT-MIX.

Uses only the standard library plus optional RDKit. Without RDKit, the
layout-transform check degrades gracefully.
"""
import argparse, json, math, os, sys, tempfile
import xml.etree.ElementTree as ET

try:
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    HAVE_RDKIT = True
except Exception:  # pragma: no cover
    Chem = None
    HAVE_RDKIT = False

VALIDATOR = "iupac_gr_ext"
RULES = ["GR-HCOUNT-007", "GR-CLABEL-008", "GR-COLLINEAR-012", "GR-FISCHER-AXIS-013",
         "GR-OVERLAP-016", "GR-LAYOUT-STEREO-017", "GR-ELECTRON-019",
         "GR-6-DELOC-KEKULE", "GR-8-HYPERVALENT-MIX"]
ELEM = {1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 14: "Si", 15: "P", 16: "S",
        17: "Cl", 35: "Br", 53: "I"}
VALENCE = {"C": 4, "N": 3, "O": 2, "S": 2, "F": 1, "Cl": 1, "Br": 1, "I": 1, "B": 3}
VAL_E = {"H": 1, "B": 3, "C": 4, "N": 5, "O": 6, "F": 7, "P": 5, "S": 6, "Cl": 7, "Br": 7, "I": 7}
HETERO_CHECK = {"N", "O", "S", "F", "Cl", "Br", "I"}
EXEMPT_EL = {"P", "Si"}  # hypervalent / GR-8 exempt
ORDER = {"1": 1.0, "2": 2.0, "3": 3.0, "1.5": 1.5, "4": 1.5, "0.5": 0.5, "dative": 1.0}
BOND_LEN = 14.4  # ChemDraw default bond length (pt)


def _issue(rule, sev, msg):
    return {"rule": rule, "severity": sev, "message": msg}


def _result(issues, checked=None):
    return {"validator": VALIDATOR,
            "ok": not any(i["severity"] == "ERROR" for i in issues),
            "checked_rules": checked or list(RULES), "issues": issues}


def _ang(p, q):
    return math.degrees(math.atan2(q[1] - p[1], q[0] - p[0])) % 360.0


def _between(a1, a2):
    d = abs(a1 - a2) % 360.0
    return 360.0 - d if d > 180 else d


def _dist(p, q):
    return math.hypot(p[0] - q[0], p[1] - q[1])


def _seg_cross(p1, p2, p3, p4):
    def o(a, b, c):
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    d1, d2, d3, d4 = o(p3, p4, p1), o(p3, p4, p2), o(p1, p2, p3), o(p1, p2, p4)
    return (d1 * d2 < 0) and (d3 * d4 < 0)


# ---------------------------------------------------------------- parsing
def parse_cdxml(text):
    root = ET.fromstring(text)
    atoms, bonds, symbols, graphics, labels = {}, [], [], [], []
    persp = fischer = False
    for el in root.iter():
        for k in ("projection", "Projection", "perspective", "Perspective"):
            v = (el.get(k) or "").lower()
            if v in ("fischer",):
                fischer = True
            if v in ("1", "true", "yes", "perspective") or "perspective" in k.lower() and v:
                if v not in ("0", "false", "no", "fischer"):
                    persp = True
    for n in root.iter("n"):
        nid = n.get("id")
        try:
            x, y = (float(v) for v in (n.get("p") or "0 0").split()[:2])
        except ValueError:
            x, y = 0.0, 0.0
        txt = "".join("".join(s.itertext()) for s in n.findall("t")).strip()
        el_no = int(n.get("Element", "6") or 6)
        nh = n.get("NumHydrogens")
        atoms[nid] = {"id": nid, "p": (x, y), "el": ELEM.get(el_no, "X%d" % el_no),
                      "charge": int(float(n.get("Charge", "0") or 0)),
                      "radical": n.get("Radical"),
                      "nh": int(nh) if nh not in (None, "") else None,
                      "label": txt, "type": n.get("NodeType", ""),
                      "geom": n.get("Geometry", ""),
                      "has_t": n.find("t") is not None}
        if txt:
            labels.append(txt)
        for s in n.iter("objecttag"):
            pass
    for b in root.iter("b"):
        bonds.append({"id": b.get("id"), "a": b.get("B"), "b": b.get("E"),
                      "order": b.get("Order", "1"), "disp": b.get("Display", ""),
                      "disp2": b.get("Display2", "")})
    for s in root.iter("symbol"):
        try:
            p = tuple(float(v) for v in (s.get("p") or "0 0").split()[:2])
        except ValueError:
            p = (0.0, 0.0)
        symbols.append({"type": s.get("SymbolType", ""), "p": p, "parent": s.get("parent")})
    for g in root.iter("graphic"):
        graphics.append({"gtype": g.get("GraphicType", ""), "ovtype": g.get("OvalType", ""),
                         "bb": g.get("BoundingBox", "")})
    return {"atoms": atoms, "bonds": [b for b in bonds if b["a"] in atoms and b["b"] in atoms],
            "symbols": symbols, "graphics": graphics, "labels": labels,
            "perspective": persp, "fischer": fischer,
            "mechanism": root.find(".//arrow") is not None or any(
                (g["gtype"] or "").lower() == "line" and "arrow" in g["bb"].lower() for g in graphics)}


def _adj(mol):
    adj = {k: [] for k in mol["atoms"]}
    for b in mol["bonds"]:
        adj[b["a"]].append((b["b"], b))
        adj[b["b"]].append((b["a"], b))
    return adj


def _disp_h(label, el):
    """Parse displayed H count from a label such as 'OH', 'NH2', 'H3C'."""
    if not label or "H" not in label.replace("Hg", "").replace("Hf", ""):
        return 0 if label else None
    i, n = label.find("H"), ""
    j = i + 1
    while j < len(label) and label[j].isdigit():
        n += label[j]; j += 1
    return int(n) if n else 1


# ---------------------------------------------------------------- rules
def check_hcount(mol, adj):
    out = []
    for a in mol["atoms"].values():
        el, lab = a["el"], a["label"]
        if a["type"] in ("Fragment", "ExternalConnectionPoint", "Metal", "Nickname") or \
           el in EXEMPT_EL or el not in VALENCE or not lab or el == "H":
            continue
        if len(lab) > 4 or sum(c.isupper() for c in lab) > 2:
            continue  # condensed label
        hd = _disp_h(lab, el)
        bo = sum(ORDER.get(b["order"], 1.0) for _, b in adj[a["id"]])
        if a["nh"] is not None and hd is not None and hd != a["nh"]:
            out.append(_issue("GR-HCOUNT-007", "ERROR",
                       f"atom {a['id']} label '{lab}' shows H{hd} but model NumHydrogens={a['nh']}"))
        used = bo + (hd or 0)
        std = VALENCE[el]
        if el in HETERO_CHECK and used < std and a["charge"] == 0 and not a["radical"]:
            out.append(_issue("GR-HCOUNT-007", "ERROR",
                       f"atom {a['id']} {el} valence {used:g}<{std} without charge/radical"))
        if el in ("C", "N", "O") and used > std + max(a["charge"], 0) and el != "C" or \
           (el == "C" and used > 4):
            out.append(_issue("GR-HCOUNT-007", "ERROR",
                       f"atom {a['id']} {el} hypervalent (valence {used:g})"))
    return out


def check_clabel(mol, adj):
    out, has_me, has_ch3 = [], False, False
    for a in mol["atoms"].values():
        lab = a["label"]
        has_me |= lab == "Me"
        has_ch3 |= lab in ("CH3", "H3C")
        if a["el"] != "C":
            continue
        nb = adj[a["id"]]
        if len(nb) == 0 and not lab:
            out.append(_issue("GR-CLABEL-008", "ERROR", f"isolated carbon {a['id']} unlabeled"))
        if len(nb) == 1 and not lab:
            o = mol["atoms"][nb[0][0]]
            if o["el"] == "C" and len(adj[o["id"]]) == 1 and not o["label"]:
                out.append(_issue("GR-CLABEL-008", "ERROR", f"C2 molecule {a['id']} unlabeled"))
        if len(nb) == 2 and not lab:
            (n1, b1), (n2, b2) = nb
            t = _between(_ang(a["p"], mol["atoms"][n1]["p"]), _ang(a["p"], mol["atoms"][n2]["p"]))
            if t >= 170:
                hetero_ends = all(mol["atoms"][x]["el"] not in ("C", "H") for x in (n1, n2))
                ords = {b1["order"], b2["order"]}
                if not (ords == {"1", "3"} and hetero_ends):
                    out.append(_issue("GR-CLABEL-008", "ERROR",
                               f"collinear carbon {a['id']} ({t:.0f} deg) needs visible label"))
        if len(nb) == 1 and lab == "C" and (a["nh"] in (None, 3)):
            out.append(_issue("GR-CLABEL-008", "ERROR",
                       f"terminal carbon {a['id']} shows 'C' but is CH3"))
    if has_me and has_ch3:
        out.append(_issue("GR-CLABEL-008", "WARN", "mixed 'Me' and 'CH3' labels"))
    return out


def check_collinear(mol, adj):
    out = []
    for a in mol["atoms"].values():
        nb = adj[a["id"]]
        if len(nb) != 2 or a["el"] in ("H",):
            continue
        (n1, b1), (n2, b2) = nb
        t = _between(_ang(a["p"], mol["atoms"][n1]["p"]), _ang(a["p"], mol["atoms"][n2]["p"]))
        ords = sorted([b1["order"], b2["order"]])
        sp = ords == ["2", "2"] or "3" in ords or a["geom"].lower() == "linear"
        if sp:
            if t < 170:
                out.append(_issue("GR-COLLINEAR-012", "ERROR",
                           f"sp-center {a['id']} drawn bent ({t:.0f} deg)"))
            continue
        if t >= 170:
            ok = False
            if ords == ["1", "2"]:  # E/Z-unknown allowance
                dbl = b1 if b1["order"] == "2" else b2
                o = dbl["b"] if dbl["a"] == a["id"] else dbl["a"]
                subs = [x for x, _ in adj[o] if x != a["id"]]
                if len(subs) == 1:
                    q = mol["atoms"][o]
                    t2 = _between(_ang(q["p"], a["p"]), _ang(q["p"], mol["atoms"][subs[0]]["p"]))
                    ok = len(nb) == 2 and t2 >= 170
            if not ok:
                out.append(_issue("GR-COLLINEAR-012", "ERROR",
                           f"non-sp atom {a['id']} drawn linear ({t:.0f} deg)"))
        elif abs(t - 120) > 10 and not (ords == ["1", "2"] and 140 <= t <= 160):
            if a["el"] == "C":
                out.append(_issue("GR-COLLINEAR-012", "WARN",
                           f"atom {a['id']} angle {t:.0f} deg deviates from 120"))
    return out


def check_fischer(mol, adj):
    out = []
    stereo = ("WedgeBegin", "WedgedHashBegin", "WedgeEnd", "WedgedHashEnd", "Bold", "Hash")
    for a in mol["atoms"].values():
        nb = adj[a["id"]]
        if len(nb) != 4 or a["el"] not in ("C", "Si", "N"):
            continue
        has_st = any(b["disp"] in stereo and b["a"] == a["id"] for _, b in nb) or \
            any(b["disp"] in stereo for _, b in nb)
        if not has_st:
            continue
        angs = [_ang(a["p"], mol["atoms"][x]["p"]) for x, _ in nb]
        axis = all(min(abs(((t - k) + 180) % 360 - 180) for k in (0, 90, 180, 270)) <= 5 for t in angs)
        diag = all(min(abs(((t - k) + 180) % 360 - 180) for k in (45, 135, 225, 315)) <= 5 for t in angs)
        if axis and not mol["fischer"]:
            out.append(_issue("GR-FISCHER-AXIS-013", "ERROR",
                       f"stereocenter {a['id']} has four axis-aligned bonds (Fischer ambiguity)"))
        elif diag:
            out.append(_issue("GR-FISCHER-AXIS-013", "WARN",
                       f"stereocenter {a['id']} drawn as 45-deg rotated cross"))
    return out


def check_overlap(mol, adj):
    out, at = [], list(mol["atoms"].values())
    bonded = {frozenset((b["a"], b["b"])) for b in mol["bonds"]}
    L = BOND_LEN
    if mol["bonds"]:
        ls = [_dist(mol["atoms"][b["a"]]["p"], mol["atoms"][b["b"]]["p"]) for b in mol["bonds"]]
        ls = sorted(x for x in ls if x > 0)
        if ls:
            L = ls[len(ls) // 2]
    for i in range(len(at)):
        for j in range(i + 1, len(at)):
            d = _dist(at[i]["p"], at[j]["p"])
            if frozenset((at[i]["id"], at[j]["id"])) in bonded:
                continue
            if d < 1.5 or d < 0.3 * L:
                out.append(_issue("GR-OVERLAP-016", "ERROR",
                           f"atoms {at[i]['id']}/{at[j]['id']} overlap (d={d:.2f})"))
    bs = mol["bonds"]
    for i in range(len(bs)):
        for j in range(i + 1, len(bs)):
            A, B = bs[i], bs[j]
            if {A["a"], A["b"]} & {B["a"], B["b"]}:
                continue
            P = [mol["atoms"][x]["p"] for x in (A["a"], A["b"], B["a"], B["b"])]
            if _seg_cross(*P) and not mol["perspective"]:
                out.append(_issue("GR-OVERLAP-016", "ERROR", f"bonds {A['id']}/{B['id']} cross"))
            if {A["a"], A["b"]} == {B["a"], B["b"]}:
                out.append(_issue("GR-OVERLAP-016", "ERROR", f"bonds {A['id']}/{B['id']} coincide"))
    for g in mol["graphics"]:
        if g["gtype"] == "Oval" and g["ovtype"] == "Filled":
            out.append(_issue("GR-OVERLAP-016", "ERROR",
                       "filled Oval graphic imitates native LonePair/Radical symbol"))
    return out


def check_electron(mol, adj):
    out = []
    lp_cnt, rad_cnt = {}, {}
    for s in mol["symbols"]:
        st = s["type"]
        par = mol["atoms"].get(s["parent"])
        if par is None and mol["atoms"]:
            par = min(mol["atoms"].values(), key=lambda a: _dist(a["p"], s["p"]))
        if par is None:
            continue
        d = _dist(par["p"], s["p"])
        if st in ("LonePair", "Radical", "RadicalCation", "RadicalAnion"):
            if d > 12.0:
                out.append(_issue("GR-ELECTRON-019", "WARN",
                           f"{st} symbol {d:.1f}pt from atom {par['id']}"))
            if st == "LonePair":
                lp_cnt[par["id"]] = lp_cnt.get(par["id"], 0) + 1
                ang = _ang(par["p"], s["p"])
                if min(abs(((ang - k) + 180) % 360 - 180) for k in (0, 90, 180, 270)) > 15:
                    out.append(_issue("GR-ELECTRON-019", "WARN",
                               f"lone pair on {par['id']} not at N/E/S/W (+-15 deg)"))
            elif st.startswith("Radical"):
                rad_cnt[par["id"]] = rad_cnt.get(par["id"], 0) + 1
    for g in mol["graphics"]:
        if g["gtype"] == "Oval" and g["ovtype"] == "Filled":
            out.append(_issue("GR-ELECTRON-019", "ERROR",
                       "electron dot drawn as filled Oval; use SymbolType LonePair/Radical"))
        if g["gtype"] == "Line" and "lonepair" in g["bb"].lower():
            out.append(_issue("GR-ELECTRON-019", "ERROR", "lone pair drawn as short line"))
    for aid, lp in lp_cnt.items():  # bookkeeping only where pairs drawn explicitly
        a = mol["atoms"][aid]
        if a["el"] not in VAL_E:
            continue
        bo = sum(ORDER.get(b["order"], 1.0) for _, b in adj[aid])
        h = a["nh"] if a["nh"] is not None else (_disp_h(a["label"], a["el"]) or 0)
        rad = rad_cnt.get(aid, 0) or (1 if a["radical"] in ("Doublet",) else 0)
        fc = VAL_E[a["el"]] - (bo + h) - 2 * lp - rad
        if abs(fc - a["charge"]) > 1e-6:
            out.append(_issue("GR-ELECTRON-019", "ERROR",
                       f"atom {aid}: computed formal charge {fc:g} != drawn {a['charge']}"))
    return out


def check_deloc(mol, adj):
    out = []
    if any(b["order"] in ("1.5", "4") or b["disp"] == "Dash" for b in mol["bonds"]):
        out.append(_issue("GR-6-DELOC-KEKULE", "WARN",
                   "delocalized/dashed bonds found; use explicit Kekule bonds for electron pushing"))
    return out


def check_hypervalent_mix(mol, adj):
    neutral = sep = False
    for a in mol["atoms"].values():
        if a["el"] not in ("N", "P", "S"):
            continue
        doubO = sum(1 for x, b in adj[a["id"]] if mol["atoms"][x]["el"] == "O" and b["order"] == "2")
        negO = sum(1 for x, b in adj[a["id"]] if mol["atoms"][x]["el"] == "O"
                   and b["order"] == "1" and mol["atoms"][x]["charge"] < 0)
        if (a["el"] == "N" and doubO >= 2) or (a["el"] in ("P", "S") and doubO >= 1 and a["charge"] == 0):
            neutral = True
        if a["charge"] > 0 and negO >= 1:
            sep = True
    if neutral and sep:
        return [_issue("GR-8-HYPERVALENT-MIX", "WARN",
                "mixes hypervalent (N(=O)=O / P=O) and charge-separated (N+-O-) notations")]
    return []


def check_cdxml(path, *, measure_only=False):
    try:
        with open(path, encoding="utf-8", errors="replace") as f:
            mol = parse_cdxml(f.read())
    except Exception as e:
        return _result([_issue("GR-OVERLAP-016", "ERROR", f"cannot parse CDXML: {e}")])
    adj = _adj(mol)
    issues = []
    for fn in (check_hcount, check_clabel, check_collinear, check_fischer, check_overlap,
               check_electron, check_deloc, check_hypervalent_mix):
        try:
            issues += fn(mol, adj)
        except Exception as e:
            issues.append(_issue("GR-OVERLAP-016", "WARN", f"{fn.__name__} failed: {e}"))
    if measure_only:
        issues = [dict(i, severity="INFO") for i in issues]
    checked_list = [r for r in RULES if r != "GR-LAYOUT-STEREO-017"]
    try:
        import importlib.util as _ilu2
        _sp2 = _ilu2.spec_from_file_location(
            "iupac_gr212_conflict_checker",
            str(Path(__file__).resolve().parent),
        )
        _m2 = _ilu2.module_from_spec(_sp2)
        _sp2.loader.exec_module(_m2)
        _g2 = _m2.check_cdxml(path, measure_only=measure_only)
        issues.extend(_g2.get("issues", []))
        checked_list.extend(_g2.get("checked_rules", []))
    except Exception:
        pass
    return _result(issues, checked_list)


# ---------------------------------------------------------------- layout transform
def _ik(smi):
    if not HAVE_RDKIT or not smi:
        return None
    try:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            return None
        for at in m.GetAtoms():
            at.SetAtomMapNum(0)
        return Chem.MolToInchiKey(m) or None
    except Exception:
        return None


def check_layout_transform(spec):
    R, out = "GR-LAYOUT-STEREO-017", []
    op = (spec.get("operation") or "").lower()
    if spec.get("projection", "").lower() == "fischer" and "rotate" in op and \
            int(spec.get("angle", 0)) % 180 == 90:
        out.append(_issue(R, "ERROR", "Fischer projection rotated by 90 deg in plane"))
    if spec.get("stereo_double_bond_rotation"):
        out.append(_issue(R, "ERROR", "rotation operation about a stereo double bond"))
    if "flip" in op and spec.get("wedges_swapped") is False:
        out.append(_issue(R, "ERROR", "fragment flipped but wedge/hash not swapped"))
    if spec.get("perspective_aryl_with_substituents"):
        out.append(_issue(R, "WARN", "perspective flattening of substituted arene implies atropisomer"))
    b, a = spec.get("before_smiles"), spec.get("after_smiles")
    if b and a:
        if not HAVE_RDKIT:
            out.append(_issue(R, "INFO", "RDKit unavailable; stereo signature comparison skipped"))
        else:
            k1, k2 = _ik(b), _ik(a)
            if not k1 or not k2:
                out.append(_issue(R, "ERROR", "unparseable SMILES before/after transform"))
            else:
                p1, p2 = k1.split("-"), k2.split("-")
                if p1[0] != p2[0]:
                    out.append(_issue(R, "ERROR", "connectivity (IK14) changed by layout op"))
                elif p1[1][:8] != p2[1][:8]:  # parts[2] protonation letter ignored
                    out.append(_issue(R, "ERROR", "stereo layer changed by layout op"))
    return _result(out, [R])


# ---------------------------------------------------------------- selftest
def _cd(nodes, bonds="", extra=""):
    return "<CDXML><page><fragment>" + nodes + bonds + "</fragment>" + extra + "</page></CDXML>"


def _n(i, x, y, el=6, t=None, **kw):
    attrs = "".join(f' {k}="{v}"' for k, v in kw.items())
    body = f"<t><s>{t}</s></t>" if t else ""
    return f'<n id="{i}" p="{x} {y}" Element="{el}"{attrs}>{body}</n>'


def _b(i, a, b, o="1", d=""):
    return f'<b id="{i}" B="{a}" E="{b}" Order="{o}"' + (f' Display="{d}"' if d else "") + "/>"


def _run(xml):
    fd, p = tempfile.mkstemp(suffix=".cdxml")
    with os.fdopen(fd, "w") as f:
        f.write(xml)
    try:
        return check_cdxml(p)
    finally:
        os.unlink(p)


def _has(res, rule, sev="ERROR"):
    return any(i["rule"] == rule and i["severity"] == sev for i in res["issues"])


def selftest():
    bent = _n(1, 0, 0) + _n(2, 12.5, 7.2) + _n(3, 25, 0)
    cases = [
        ("HCOUNT ok OH", lambda: not _has(_run(_cd(_n(1, 0, 0) + _n(2, 12.5, 7.2, 8, "OH", NumHydrogens=1),
                                                  _b(9, 1, 2))), "GR-HCOUNT-007")),
        ("HCOUNT bad O no H", lambda: _has(_run(_cd(_n(1, 0, 0) + _n(2, 12.5, 7.2, 8, "O"),
                                                   _b(9, 1, 2))), "GR-HCOUNT-007")),
        ("CLABEL isolated C", lambda: _has(_run(_cd(_n(1, 0, 0))), "GR-CLABEL-008")),
        ("CLABEL labelled CH4", lambda: not _has(_run(_cd(_n(1, 0, 0, 6, "CH4"))), "GR-CLABEL-008")),
        ("COLLINEAR bent propane ok", lambda: not _has(_run(_cd(bent, _b(8, 1, 2) + _b(9, 2, 3))),
                                                         "GR-COLLINEAR-012")),
        ("COLLINEAR linear sp3 bad", lambda: _has(_run(_cd(_n(1, 0, 0) + _n(2, 14, 0) + _n(3, 28, 0),
                                                           _b(8, 1, 2) + _b(9, 2, 3))), "GR-COLLINEAR-012")),
        ("COLLINEAR bent alkyne bad", lambda: _has(_run(_cd(bent, _b(8, 1, 2, "3") + _b(9, 2, 3))),
                                                   "GR-COLLINEAR-012")),
        ("FISCHER axis bad", lambda: _has(_run(_cd(
            _n(1, 0, 0) + _n(2, 14, 0) + _n(3, -14, 0) + _n(4, 0, 14) + _n(5, 0, -14),
            _b(6, 1, 2, "1", "WedgeBegin") + _b(7, 1, 3) + _b(8, 1, 4) + _b(9, 1, 5))),
            "GR-FISCHER-AXIS-013")),
        ("FISCHER declared ok", lambda: not _has(_run(
            "<CDXML projection=\"Fischer\"><page><fragment>" +
            _n(1, 0, 0) + _n(2, 14, 0) + _n(3, -14, 0) + _n(4, 0, 14) + _n(5, 0, -14) +
            _b(6, 1, 2, "1", "WedgeBegin") + _b(7, 1, 3) + _b(8, 1, 4) + _b(9, 1, 5) +
            "</fragment></page></CDXML>"), "GR-FISCHER-AXIS-013")),
        ("OVERLAP coincident atoms", lambda: _has(_run(_cd(_n(1, 0, 0, 6, "CH4") + _n(2, 0.5, 0, 6, "CH4"))),
                                                  "GR-OVERLAP-016")),
        ("OVERLAP clean", lambda: not _has(_run(_cd(bent, _b(8, 1, 2) + _b(9, 2, 3))), "GR-OVERLAP-016")),
        ("ELECTRON filled oval bad", lambda: _has(_run(_cd(_n(1, 0, 0, 6, "CH4"), "",
                                                           '<graphic GraphicType="Oval" OvalType="Filled"/>')),
                                                  "GR-ELECTRON-019")),
        ("ELECTRON water 2LP ok", lambda: not _has(_run(_cd(
            _n(1, 0, 0, 8, "OH2", NumHydrogens=2) +
            '<symbol SymbolType="LonePair" p="0 -6" parent="1"/><symbol SymbolType="LonePair" p="6 0" parent="1"/>')),
            "GR-ELECTRON-019")),
        ("ELECTRON water 3LP bad", lambda: _has(_run(_cd(
            _n(1, 0, 0, 8, "OH2", NumHydrogens=2) +
            ''.join(f'<symbol SymbolType="LonePair" p="{x} {y}" parent="1"/>' for x, y in ((0, -6), (6, 0), (0, 6))))),
            "GR-ELECTRON-019")),
        ("DELOC aromatic warn", lambda: _has(_run(_cd(bent, _b(8, 1, 2, "1.5") + _b(9, 2, 3))),
                                             "GR-6-DELOC-KEKULE", "WARN")),
        ("HYPERVALENT mix warn", lambda: _has(_run(_cd(
            _n(1, 0, 0, 7, "N") + _n(2, 14, 0, 8, "O") + _n(3, 0, 14, 8, "O") +
            _n(4, 50, 0, 7, "N", Charge=1) + _n(5, 64, 0, 8, "O") + _n(6, 50, 14, 8, "O", Charge=-1),
            _b(7, 1, 2, "2") + _b(8, 1, 3, "2") + _b(9, 4, 5, "2") + _b(10, 4, 6))),
            "GR-8-HYPERVALENT-MIX", "WARN")),
        ("LAYOUT fischer rot90 bad", lambda: _has(check_layout_transform(
            {"operation": "rotate", "angle": 90, "projection": "Fischer"}), "GR-LAYOUT-STEREO-017")),
        ("LAYOUT identity ok", lambda: not _has(check_layout_transform(
            {"operation": "rotate", "angle": 30, "before_smiles": "C[C@H](N)O",
             "after_smiles": "O[C@H](C)N" if HAVE_RDKIT else "C"}), "GR-LAYOUT-STEREO-017")),
        ("LAYOUT mirror bad", lambda: (not HAVE_RDKIT) or _has(check_layout_transform(
            {"operation": "flip", "before_smiles": "C[C@H](N)O", "after_smiles": "C[C@@H](N)O"}),
            "GR-LAYOUT-STEREO-017")),
    ]
    passed = 0
    for name, fn in cases:
        try:
            ok = bool(fn())
        except Exception as e:
            ok = False
            print(f"  exception in {name}: {e}")
        passed += ok
        print(("PASS " if ok else "FAIL ") + name)
    print(f"{passed}/{len(cases)} PASS")
    return 0 if passed == len(cases) else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description="IUPAC GR extended checker")
    ap.add_argument("--input", help="JSON layout spec or CDXML file")
    ap.add_argument("--cdxml", help="CDXML file")
    ap.add_argument("--measure-only", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        return selftest()
    path = a.cdxml or a.input
    if not path:
        ap.print_help()
        return 2
    if path.lower().endswith(".cdxml"):
        res = check_cdxml(path, measure_only=a.measure_only)
    else:
        try:
            with open(path, encoding="utf-8") as f:
                res = check_layout_transform(json.load(f))
        except Exception as e:
            res = _result([_issue("GR-LAYOUT-STEREO-017", "ERROR", f"bad input: {e}")],
                          ["GR-LAYOUT-STEREO-017"])
    print(json.dumps(res, ensure_ascii=False, indent=2))
    return 0 if res["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
