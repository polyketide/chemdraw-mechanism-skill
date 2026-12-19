#!/usr/bin/env python3
"""asr_checker.py - Active-site residue (ASR) CDXML gate checker. MIT License, clean-room."""
import json, math, os, re, sys, xml.etree.ElementTree as ET

RES_RE = re.compile(r"^(?:Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val)\d+$|^(?:ACP|PCP)$")
DIST_RE = re.compile(r"\d+\.\d+\s*[ÅA]")
PKA = {"Asp": 3.9, "Glu": 4.2, "His": 6.0, "Cys": 8.3, "Tyr": 10.1, "Lys": 10.5, "Arg": 12.5, "Ser": 13.0, "Thr": 13.0}
ACIDIC = {"Asp", "Glu", "Cys", "Tyr", "Ser", "Thr"}
SOURCES = {"pdb", "xray", "cryoem", "md", "af", "schematic"}
ELEM = {1: "H", 6: "C", 7: "N", 8: "O", 9: "F", 15: "P", 16: "S", 17: "Cl", 35: "Br", 53: "I"}


def _load(x):
    if x is None: return None
    if isinstance(x, ET.Element): return x
    s = str(x)
    if not s.lstrip().startswith("<") and os.path.exists(s):
        s = open(s, encoding="utf-8").read()
    return ET.fromstring(s)


def _tags(el):
    d = {}
    for ot in el.findall("objecttag"):
        d[ot.get("Name", "")] = ot.get("Value", "")
    for k in ("residue_id", "role"):
        if el.get(k) is not None: d.setdefault(k, el.get(k))
    return d


def _xy(s):
    try:
        v = [float(t) for t in (s or "").split()]
        return (v[0], v[1]) if len(v) >= 2 else None
    except ValueError:
        return None


_SYM_TO_Z = {"H": 1, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "P": 15, "S": 16, "Cl": 17, "Mn": 25, "Fe": 26, "Co": 27, "Ni": 28, "Cu": 29, "Zn": 30, "Se": 34, "Br": 35, "Mo": 42, "Ru": 44, "Pd": 46, "I": 53}


def _parse_elem(val):
    s = str(val or "6").strip()
    if s.lstrip("-").isdigit():
        return int(s)
    return _SYM_TO_Z.get(s, 6)


def _parse(root):
    nodes, bonds = {}, []
    for n in root.iter("n"):
        nodes[n.get("id")] = dict(el=n, id=n.get("id"), xy=_xy(n.get("p")), elem=_parse_elem(n.get("Element", "6")),
                                  charge=int(n.get("Charge", "0")), nh=n.get("NumHydrogens", ""),
                                  type=n.get("NodeType", ""), tags=_tags(n))
    for b in root.iter("b"):
        bonds.append(dict(el=b, a=b.get("B"), e=b.get("E"), order=b.get("Order", "1"),
                          display=b.get("Display", ""), tags=_tags(b)))
    texts = []
    for t in root.iter("t"):
        txt = "".join(s.text or "" for s in t.iter("s")) or (t.text or "")
        size = None
        for s in t.iter("s"):
            if s.get("size"): size = float(s.get("size")); break
        texts.append(dict(el=t, text=txt.strip(), xy=_xy(t.get("p")), size=size, tags=_tags(t)))
    curves = [dict(el=c, tags=_tags(c), pts=_curve_pts(c)) for c in root.iter("curve")]
    return nodes, bonds, texts, curves


def _curve_pts(c):
    v = [float(t) for t in (c.get("CurvePoints") or "").split() if re.match(r"^-?[\d.]+$", t)]
    return [(v[i], v[i + 1]) for i in range(0, len(v) - 1, 2)]


def _segd(p, a, b):
    (px, py), (ax, ay), (bx, by) = p, a, b
    dx, dy = bx - ax, by - ay
    L = dx * dx + dy * dy
    t = 0 if L == 0 else max(0, min(1, ((px - ax) * dx + (py - ay) * dy) / L))
    return math.hypot(px - ax - t * dx, py - ay - t * dy)


def _bseg(nodes, b):
    a, e = nodes.get(b["a"]), nodes.get(b["e"])
    if a and e and a["xy"] and e["xy"]: return a["xy"], e["xy"]
    return None


def _sig(root):
    nodes, bonds, _, _ = _parse(root)
    drop = {k for k, n in nodes.items() if n["tags"].get("residue_id") or n["type"] == "ExternalConnectionPoint"}
    at = sorted((ELEM.get(n["elem"], str(n["elem"])), n["charge"], n["nh"]) for k, n in nodes.items() if k not in drop)
    bo = sorted(b["order"] for b in bonds if not b["tags"].get("residue_id") and b["a"] not in drop and b["e"] not in drop)
    return at, bo


def _rdkit_sig(root):
    try:
        from rdkit import Chem  # optional
    except Exception:
        return None
    return None  # RDKit path reserved; fallback signature used


def check_cdxml(cdxml_or_path, spec=None, before_cdxml=None, structure_map=None, tol_A=0.15):
    root = _load(cdxml_or_path)
    if isinstance(spec, str):
        spec = json.load(open(spec)) if os.path.exists(spec) else json.loads(spec)
    spec = spec or {}
    issues = []

    def add(rule, sev, msg):
        issues.append({"rule": rule, "severity": sev, "message": msg})

    nodes, bonds, texts, curves = _parse(root)
    cov = [s for s in (_bseg(nodes, b) for b in bonds) if s]

    # 1 TRUNC
    for b in bonds:
        if b["display"] == "Wavy" and b["tags"].get("residue_id"):
            add("ASR-TRUNC-01", "ERROR", "wavy bond tagged residue_id %s" % b["tags"]["residue_id"])
    if before_cdxml is not None:
        broot = _load(before_cdxml)
        nb = sum(1 for b in broot.iter("b") if b.get("Display") == "Wavy")
        na = sum(1 for b in bonds if b["display"] == "Wavy")
        if nb < na: add("ASR-TRUNC-01", "ERROR", "wavy bonds increased %d->%d" % (nb, na))
    waves = [c for c in curves if c["tags"].get("role") == "truncation_wave"]
    for n in nodes.values():
        if n["type"] == "ExternalConnectionPoint" and n["xy"]:
            if not any(any(math.dist(n["xy"], p) <= 18 for p in c["pts"]) for c in waves):
                add("ASR-TRUNC-01", "WARN", "ECP %s lacks truncation_wave" % n["id"])

    # 2 ID
    if before_cdxml is not None:
        if _sig(_load(before_cdxml)) != _sig(root):
            add("ASR-ID-01", "ERROR", "substrate identity changed")

    # 3 LABEL
    res_nodes = [n["xy"] for n in nodes.values() if n["tags"].get("residue_id") and n["xy"]]
    other = [n["xy"] for n in nodes.values() if not n["tags"].get("residue_id") and n["xy"]]
    for t in texts:
        if not RES_RE.match(t["text"]) or not t["xy"]: continue
        if t["size"] is not None and t["size"] < 9.0:
            add("ASR-LABEL-01", "WARN", "%s font %.1f<9" % (t["text"], t["size"]))
        d = min((_segd(t["xy"], a, b) for a, b in cov), default=1e9)
        if d < 1.0: add("ASR-LABEL-01", "ERROR", "%s overlaps bond (%.2f pt)" % (t["text"], d))
        elif d < 2.5: add("ASR-LABEL-01", "WARN", "%s near bond (%.2f pt)" % (t["text"], d))
        if res_nodes and other:
            if min(math.dist(t["xy"], p) for p in res_nodes) > min(math.dist(t["xy"], p) for p in other):
                add("ASR-LABEL-01", "WARN", "%s closer to non-residue atom" % t["text"])

    # 4 PROT
    pH = float(spec.get("assay_pH", 7.4))
    for r in spec.get("residues", []):
        if not isinstance(r, dict):
            continue  # bare string residue name (no protonation state declared)
        name = re.match(r"[A-Za-z]+", str(r.get("name", r.get("id", ""))))
        name = name.group(0)[:3].capitalize() if name else ""
        st = str(r.get("state", "")).lower()
        if name not in PKA or not st: continue
        if r.get("pKa_override") is not None and r.get("override_reason"): continue
        pka = PKA[name]
        if abs(pH - pka) <= 0.8:
            add("ASR-PROT-01", "WARN", "%s pKa %.1f within buffer of pH %.1f" % (name, pka, pH)); continue
        prot = pH < pka
        if name in ACIDIC: exp = "neutral" if prot else "anionic"
        else: exp = "cationic" if prot else "neutral"
        alias = {"protonated": "neutral" if name in ACIDIC else "cationic",
                 "deprotonated": "anionic" if name in ACIDIC else "neutral"}
        if alias.get(st, st) != exp:
            add("ASR-PROT-01", "ERROR", "%s state %s but expected %s at pH %.1f" % (name, st, exp, pH))

    # 5 RELAY
    bare = re.compile(r"\[H\+\]|^H\+$")
    for t in texts:
        if bare.search(t["text"]): add("ASR-RELAY-01", "ERROR", "bare H+ label")
    if bare.search(json.dumps(spec).replace('\\"', '"')) or "[H+]" in json.dumps(spec):
        add("ASR-RELAY-01", "ERROR", "bare [H+] in spec")
    for it in spec.get("interactions", []):
        steps = it.get("relay_steps") or (it.get("steps") if it.get("type") == "proton_relay" else None)
        if it.get("type") == "proton_relay" or "relay_steps" in it:
            for i, s in enumerate(steps or [None]):
                if not s or not s.get("donor") or not s.get("acceptor"):
                    add("ASR-RELAY-01", "ERROR", "relay step %d missing donor/acceptor" % i)

    # 6 COV
    for c in spec.get("covalent_intermediates", []):
        k = c.get("type")
        if k == "acyl_enzyme":
            res = str(c.get("residue", ""))[:3].capitalize()
            ok = {"Ser": "O", "Cys": "S"}.get(res)
            if ok is None or c.get("atom") != ok:
                add("ASR-COV-01", "ERROR", "acyl_enzyme invalid %s/%s" % (res, c.get("atom")))
        elif k == "schiff_base":
            form, ch, nb = c.get("form", "neutral"), int(c.get("N_charge", 0)), int(c.get("N_bond_order_sum", 3))
            if (form, ch, nb) not in {("neutral", 0, 3), ("iminium", 1, 4)}:
                add("ASR-COV-01", "ERROR", "schiff_base N inconsistent %s q=%d bo=%d" % (form, ch, nb))

    # 7 HB
    hsegs = []
    for b in bonds:
        if b["tags"].get("role") == "hbond" or b["display"] in ("Dash", "Dashed"):
            s = _bseg(nodes, b)
            if s: hsegs.append(s)
    for g in root.iter("graphic"):
        if _tags(g).get("role") == "hbond":
            v = [float(x) for x in (g.get("BoundingBox") or "").split()]
            if len(v) == 4: hsegs.append(((v[0], v[1]), (v[2], v[3])))
    for it in spec.get("interactions", []):
        if it.get("type") == "hbond" and it.get("p1") and it.get("p2"):
            hsegs.append((tuple(it["p1"]), tuple(it["p2"])))
    covs = [_bseg(nodes, b) for b in bonds if b["tags"].get("role") != "hbond" and b["display"] not in ("Dash", "Dashed")]
    for p, q in hsegs:
        if any(s and _segd(p, *s) < 2.0 and _segd(q, *s) < 2.0 for s in covs):
            add("ASR-HB-01", "WARN", "hbond overlays covalent bond")

    # 9 DATIVE-DIR (donor B -> metal acceptor E; catches reversed metal -> ligand arrows!)
    _METALS = {12, 20, 25, 26, 27, 28, 29, 30, 42, 44, 46, 47, 78}
    _DONORS = {6, 7, 8, 15, 16}
    for b in bonds:
        if str(b.get("order", "")).lower() == "dative":
            na, ne = nodes.get(b["a"]), nodes.get(b["e"])
            if na and ne and na["elem"] in _METALS and ne["elem"] in _DONORS:
                add("ASR-DATIVE-DIR", "ERROR", "reversed dative bond %s->%s (metal must be acceptor E, donor must be B)" % (b["a"], b["e"]))

    # 8 DIST
    top_src_raw = spec.get("source")
    top_src = (top_src_raw.get("kind", "") if isinstance(top_src_raw, dict) else str(top_src_raw or "")).lower()
    for t in texts:
        tsrc = (t["tags"].get("source") or t["tags"].get("distance_source") or "").lower()
        ok_tag = (tsrc in SOURCES) or any(k in tsrc for k in SOURCES)
        if DIST_RE.search(t["text"]) and not ok_tag and top_src not in SOURCES:
            add("ASR-DIST-01", "ERROR", "distance text '%s' lacks source" % t["text"])
    for d in spec.get("distance_A", []):
        src = str(d.get("source", "")).lower()
        if src not in SOURCES:
            add("ASR-DIST-01", "ERROR", "distance %s lacks source" % d.get("key")); continue
        if structure_map and d.get("key") in structure_map and d.get("kind", src) != "schematic":
            if abs(float(d["value"]) - float(structure_map[d["key"]])) > tol_A:
                add("ASR-DIST-01", "ERROR", "distance %s deviates from ref" % d["key"])

    # pocket arc
    for c in curves:
        if c["tags"].get("role") == "pocket_arc" and (c["el"].get("ArrowheadHead") or c["el"].get("ArrowheadTail")):
            add("GR12.3-POCKET-ARROW", "ERROR", "pocket_arc carries arrowhead")

    rc = {}
    for i in issues: rc[i["rule"]] = rc.get(i["rule"], 0) + 1
    ec = sum(i["severity"] == "ERROR" for i in issues)
    wc = sum(i["severity"] == "WARN" for i in issues)
    return {"ok": ec == 0, "error_count": ec, "warn_count": wc, "issues": issues, "rule_counts": rc}


def _doc(body):
    return "<CDXML><page>%s</page></CDXML>" % body


BASE = ('<fragment><n id="1" p="0 0" Element="6"/><n id="2" p="20 0" Element="8"/>'
        '<n id="3" p="60 0" Element="8"><objecttag Name="residue_id" Value="Ser195"/></n>'
        '<b id="10" B="1" E="2" Order="2"/></fragment>')


def _selftest():
    res = []

    def chk(name, cond):
        res.append(cond); print(("PASS " if cond else "FAIL ") + name)

    def has(r, rule, sev=None):
        return any(i["rule"] == rule and (sev is None or i["severity"] == sev) for i in r["issues"])

    good = _doc(BASE + '<t p="58 12"><s size="10">Ser195</s></t>')
    r = check_cdxml(good, before_cdxml=good)
    chk("clean baseline ok", r["ok"] and not r["issues"])
    # TRUNC
    wavy = _doc(BASE.replace('</fragment>', '<b B="2" E="3" Display="Wavy"><objecttag Name="residue_id" Value="Ser195"/></b></fragment>'))
    chk("TRUNC pass", not has(check_cdxml(good), "ASR-TRUNC-01"))
    chk("TRUNC fail wavy residue", has(check_cdxml(wavy, before_cdxml=good), "ASR-TRUNC-01", "ERROR"))
    ecp = _doc(BASE.replace('</fragment>', '<n id="9" p="100 100" NodeType="ExternalConnectionPoint"/></fragment>'))
    chk("TRUNC warn ECP no wave", has(check_cdxml(ecp), "ASR-TRUNC-01", "WARN"))
    ecpw = ecp.replace('</page>', '<curve CurvePoints="100 105 110 110"><objecttag Name="role" Value="truncation_wave"/></curve></page>')
    chk("TRUNC ECP with wave pass", not has(check_cdxml(ecpw), "ASR-TRUNC-01"))
    # ID
    chk("ID pass", not has(check_cdxml(good, before_cdxml=good), "ASR-ID-01"))
    mut = good.replace('id="2" p="20 0" Element="8"', 'id="2" p="20 0" Element="7"')
    chk("ID fail mutation", has(check_cdxml(mut, before_cdxml=good), "ASR-ID-01", "ERROR"))
    # LABEL
    chk("LABEL pass", not has(check_cdxml(good), "ASR-LABEL-01"))
    chk("LABEL fail overlap", has(check_cdxml(_doc(BASE + '<t p="10 0.3"><s size="10">Ser195</s></t>')), "ASR-LABEL-01", "ERROR"))
    chk("LABEL warn small font", has(check_cdxml(_doc(BASE + '<t p="58 12"><s size="7">Ser195</s></t>')), "ASR-LABEL-01", "WARN"))
    # PROT
    chk("PROT pass", not has(check_cdxml(good, spec={"residues": [{"name": "Lys", "state": "cationic"}]}), "ASR-PROT-01"))
    chk("PROT fail", has(check_cdxml(good, spec={"residues": [{"name": "Asp", "state": "neutral"}]}), "ASR-PROT-01", "ERROR"))
    chk("PROT override pass", not has(check_cdxml(good, spec={"residues": [{"name": "Asp", "state": "neutral", "pKa_override": 8, "override_reason": "buried"}]}), "ASR-PROT-01"))
    # RELAY
    okrel = {"interactions": [{"type": "proton_relay", "relay_steps": [{"donor": "His57", "acceptor": "Ser195"}]}]}
    chk("RELAY pass", not has(check_cdxml(good, spec=okrel), "ASR-RELAY-01"))
    chk("RELAY fail missing acceptor", has(check_cdxml(good, spec={"interactions": [{"type": "proton_relay", "relay_steps": [{"donor": "His57"}]}]}), "ASR-RELAY-01"))
    chk("RELAY fail bare H+", has(check_cdxml(_doc(BASE + '<t p="200 200"><s>[H+]</s></t>')), "ASR-RELAY-01"))
    # COV
    chk("COV pass", not has(check_cdxml(good, spec={"covalent_intermediates": [{"type": "acyl_enzyme", "residue": "Ser195", "atom": "O"}, {"type": "schiff_base", "form": "iminium", "N_charge": 1, "N_bond_order_sum": 4}]}), "ASR-COV-01"))
    chk("COV fail acyl Lys", has(check_cdxml(good, spec={"covalent_intermediates": [{"type": "acyl_enzyme", "residue": "Lys", "atom": "N"}]}), "ASR-COV-01"))
    chk("COV fail schiff", has(check_cdxml(good, spec={"covalent_intermediates": [{"type": "schiff_base", "form": "iminium", "N_charge": 0, "N_bond_order_sum": 4}]}), "ASR-COV-01"))
    # HB
    chk("HB pass", not has(check_cdxml(good, spec={"interactions": [{"type": "hbond", "p1": [0, 30], "p2": [20, 30]}]}), "ASR-HB-01"))
    chk("HB fail overlay", has(check_cdxml(good, spec={"interactions": [{"type": "hbond", "p1": [1, 0.5], "p2": [19, 0.5]}]}), "ASR-HB-01", "WARN"))
    # DIST
    chk("DIST pass", not has(check_cdxml(good, spec={"distance_A": [{"key": "OG-C", "value": 2.8, "source": "xray"}]}, structure_map={"OG-C": 2.85}), "ASR-DIST-01"))
    chk("DIST fail no source", has(check_cdxml(_doc(BASE + '<t p="200 200"><s>2.8 Å</s></t>')), "ASR-DIST-01"))
    chk("DIST fail deviation", has(check_cdxml(good, spec={"distance_A": [{"key": "OG-C", "value": 3.5, "source": "pdb"}]}, structure_map={"OG-C": 2.8}), "ASR-DIST-01"))
    chk("DIST schematic exempt", not has(check_cdxml(good, spec={"distance_A": [{"key": "OG-C", "value": 3.5, "source": "schematic"}]}, structure_map={"OG-C": 2.8}), "ASR-DIST-01"))
    # pocket
    arc = '<curve CurvePoints="0 50 50 50"%s><objecttag Name="role" Value="pocket_arc"/></curve>'
    chk("POCKET pass", not has(check_cdxml(_doc(BASE + arc % "")), "GR12.3-POCKET-ARROW"))
    chk("POCKET fail arrow", has(check_cdxml(_doc(BASE + arc % ' ArrowheadHead="Full"')), "GR12.3-POCKET-ARROW", "ERROR"))
    # DATIVE-DIR (donor B -> metal E passes; reversed metal B -> donor E fails)
    dat_ok = _doc('<fragment><n id="1" p="20 0" Element="7"/><n id="2" p="0 0" Element="26"/><b id="10" B="1" E="2" Order="dative"/></fragment>')
    dat_bad = _doc('<fragment><n id="1" p="20 0" Element="7"/><n id="2" p="0 0" Element="26"/><b id="10" B="2" E="1" Order="dative"/></fragment>')
    chk("DATIVE-DIR pass donor->metal", not has(check_cdxml(dat_ok), "ASR-DATIVE-DIR"))
    chk("DATIVE-DIR fail metal->donor", has(check_cdxml(dat_bad), "ASR-DATIVE-DIR", "ERROR"))
    n, p = len(res), sum(res)
    print("ASR_CHECKER SELFTEST: %d/%d PASS" % (p, n))
    return 0 if p == n else 1


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="ASR CDXML gate checker")
    ap.add_argument("--cdxml"); ap.add_argument("--spec"); ap.add_argument("--before")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest: return _selftest()
    if not a.cdxml: ap.error("--cdxml required")
    r = check_cdxml(a.cdxml, spec=a.spec, before_cdxml=a.before)
    print(json.dumps(r, indent=2, ensure_ascii=False))
    return 0 if r["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
