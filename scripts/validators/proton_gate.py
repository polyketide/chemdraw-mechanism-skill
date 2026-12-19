#!/usr/bin/env python3
"""proton_gate.py - P0-5 pre-render hard gate: forbid bare [H+] without an
explicit Bronsted acid/base carrier.

Pedagogical rule (after organic electron-pushing conventions, IUPAC Gold Book usage, biosynthesis diagram conventions):
a free proton never exists in condensed phase; every proton transfer must
name its donor/acceptor (B:/BH+, H2O/H3O+, ROH/ROH2+, Enz-B/Enz-BH+ ...).

Stdlib-only.  RDKit is OPTIONAL and only used (if importable) to sanity-check
reaction SMILES splitting; the gate never depends on it.

Public API
    check_smiles(smi, mode="organic") -> list[dict]
    check_spec(spec, mode="organic") -> dict
    check_cdxml(path_or_xml, mode="organic") -> dict
    suggest_rewrites(hit, mode="organic", solvent=None) -> list[dict]

CLI
    --smiles S  --spec FILE.json  --cdxml FILE.cdxml  --mode organic|enzyme
    --selftest
Exit codes: 0 clean / selftest pass, 1 violations found / selftest fail,
2 usage or input error.

MIT License - clean-room original implementation.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
import xml.etree.ElementTree as ET

MODULE = "PROTON_GATE"
GATE_ID = "P0-5"

try:  # optional
    from rdkit import Chem  # type: ignore
    _HAVE_RDKIT = True
except Exception:  # pragma: no cover
    Chem = None
    _HAVE_RDKIT = False

try:  # optional sibling module
    import cdxml_common  # type: ignore
except Exception:  # pragma: no cover
    cdxml_common = None

# ---------------------------------------------------------------- patterns
# Naked proton bracket atoms: [H+], [1H+], [2H+], [3H+], [D+], [T+], also [H+1]
_NAKED_BRACKET = re.compile(r"^\[(?:[123]?H|D|T)\+1?\]$")
_BRACKET_ATOM = re.compile(r"\[[^\[\]]*\]")

# Free-text proton tokens (spec / labels / CDXML)
_SUP_PLUS = "\u207a"  # superscript plus
_TEXT_PROTON = re.compile(
    r"(?<![A-Za-z0-9\]\)])"            # not part of NH4+, H3O+, BH+ ...
    r"(?:(?P<sign>[+\-\u2212])\s*)?"
    r"(?:\[(?:[123]?H|D|T)\+\]|(?:[123]?H|D|T)(?:\+|" + _SUP_PLUS + r"))"
    r"(?![A-Za-z0-9])"
)
_WORD_PROTON = re.compile(r"\bprotons?\b", re.I)

# Carriers: explicit acid/base partners that legitimise a proton transfer.
_CARRIER_TOKENS = [
    r"H2O", r"H3O\+?", r"H3O" + _SUP_PLUS, r"OH-", r"HO-", r"HA", r"A-", r"A:-?",
    r"B:", r"BH\+", r"BH" + _SUP_PLUS, r"Enz[-\u2013\u2014]?BH?\+?",
    r"His\d*", r"Asp\d*", r"Glu\d*", r"Lys\d*", r"Tyr\d*", r"Cys\d*",
    r"Ser\d*", r"Arg\d*", r"[DERKHSCYT]\d{1,4}-(?:COO-|CO2-|SH|S-|NH2|NH3\+|OH|O-)",
    r"NH3", r"NH4\+?", r"AcOH", r"TFA", r"TsOH",
    r"HCl", r"HBr", r"H2SO4", r"H3PO4", r"BF3", r"MeOH", r"EtOH", r"ROH2?\+?",
    r"HCO3-?", r"HPO4(?:2-)?", r"H2PO4-?", r"pyridine", r"Et3N", r"DBU",
    r"base", r"acid", r"solvent",
]
_CARRIER_RE = re.compile(
    r"(?<![A-Za-z0-9])(?:" + "|".join(_CARRIER_TOKENS) + r")(?![a-z])"
)
_SMILES_CARRIERS = {
    "O", "[OH3+]", "[OH-]", "[OH2+]", "N", "[NH4+]", "CC(=O)O", "OC(C)=O",
    "CO", "CCO", "Cl", "[Cl-]", "OS(=O)(=O)O", "FB(F)F",
    "OC(=O)C(F)(F)F", "Cc1ccc(S(=O)(=O)O)cc1", "OC([O-])=O", "c1ccncc1",
}
_ENZ_RE = re.compile(r"(?<![A-Za-z])(?:Enz|His|Asp|Glu|Lys|Tyr|Cys|Ser|Arg)",
                     re.I)

_SPEC_KEYS = ("steps", "species", "reagents", "labels", "arrows", "conditions", "rows", "links")


# ---------------------------------------------------------------- helpers
def _isotope(tok: str) -> str:
    t = tok.strip("[]+-\u2212" + _SUP_PLUS + " ").rstrip("1")
    return {"1H": "H", "2H": "D", "3H": "T"}.get(t, t or "H")


def has_carrier(text: str) -> bool:
    return bool(_CARRIER_RE.search(text or ""))


def _split_reaction(smi: str):
    """Return list of (role, fragment) for SMILES or reaction SMILES."""
    smi = smi.strip()
    if ">" in smi:
        parts = smi.split(">")
        if len(parts) != 3:
            raise ValueError("malformed reaction SMILES: %r" % smi)
        roles = ("reactant", "agent", "product")
    else:
        parts, roles = [smi], ("species",)
    out = []
    for role, part in zip(roles, parts):
        # strip cxsmiles extension
        part = part.split(" |")[0].strip()
        for frag in part.split("."):
            if frag:
                out.append((role, frag))
    if _HAVE_RDKIT and ">" in smi:  # optional cross-check, never fatal
        try:
            from rdkit.Chem import AllChem  # type: ignore
            AllChem.ReactionFromSmarts(smi, useSmiles=True)
        except Exception:
            pass
    return out


def _mk_hit(code, where, token, context, mode, solvent=None, extra=None):
    hit = {"gate": GATE_ID, "code": code, "where": where, "token": token,
           "isotope": _isotope(token), "context": context,
           "severity": "error"}
    if extra:
        hit.update(extra)
    hit["suggestions"] = suggest_rewrites(hit, mode=mode, solvent=solvent)
    return hit


# ---------------------------------------------------------------- suggestions
_SOLVENT_MAP = {
    "water": ("H2O", "H3O+"), "h2o": ("H2O", "H3O+"), "aq": ("H2O", "H3O+"),
    "buffer": ("H2O", "H3O+"), "meoh": ("MeOH", "MeOH2+"),
    "methanol": ("MeOH", "MeOH2+"), "etoh": ("EtOH", "EtOH2+"),
    "ethanol": ("EtOH", "EtOH2+"), "roh": ("ROH", "ROH2+"),
}


def suggest_rewrites(hit, mode="organic", solvent=None):
    """Three compliant rewrite options for a naked-proton hit."""
    hit = hit or {}
    iso = hit.get("isotope", "H")
    sign = hit.get("sign") or ""
    losing = sign in ("-", "\u2212")
    base, conj = ("B:", "BH+") if iso == "H" else ("B:", "B%s+" % iso)
    sol, solh = _SOLVENT_MAP.get(str(solvent or "water").strip().lower(),
                                 ("ROH", "ROH2+"))
    residue = "His57" if mode == "enzyme" else "His"
    ctx = str(hit.get("context", ""))
    m = re.search(r"(?<![A-Za-z])(?:Enz|His|Asp|Glu|Lys|Tyr|Cys|Ser|Arg)\d*", ctx)
    if m:
        residue = m.group(0)
    if losing:
        gb = "%s abstracts %s -> %s" % (base, iso, conj)
        sv = "%s accepts %s -> %s" % (sol, iso, solh)
        ez = "Enz\u2013B: (%s) abstracts %s -> Enz\u2013BH+" % (residue, iso)
    else:
        gb = "%s donates %s -> %s" % (conj, iso, base)
        sv = "%s donates %s -> %s" % (solh, iso, sol)
        ez = "Enz\u2013BH+ (%s) donates %s -> Enz\u2013B:" % (residue, iso)
    opts = [
        {"option": "general_base_acid", "carrier": [base, conj], "text": gb},
        {"option": "solvent_hydronium", "carrier": [sol, solh], "text": sv},
        {"option": "enzyme_residue", "carrier": ["Enz\u2013B", "Enz\u2013BH+"],
         "residue": residue, "text": ez},
    ]
    if mode == "enzyme":  # enzyme option preferred first
        opts = [opts[2], opts[0], opts[1]]
    for i, o in enumerate(opts, 1):
        o["rank"] = i
    return opts


# ---------------------------------------------------------------- SMILES
def check_smiles(smi, mode="organic", solvent=None):
    """Return list of hits for bare protons in (reaction) SMILES."""
    if not isinstance(smi, str):
        raise TypeError("smiles must be str")
    hits = []
    frags = _split_reaction(smi)
    has_partner = any(f in _SMILES_CARRIERS for _, f in frags)
    for idx, (role, frag) in enumerate(frags):
        if _NAKED_BRACKET.match(frag):
            hits.append(_mk_hit(
                "NAKED_PROTON", "smiles:%s[%d]" % (role, idx), frag, smi, mode,
                solvent, {"role": role, "carrier_in_scheme": has_partner}))
        else:
            # a [H+] embedded inside a multi-atom fragment is malformed
            for atom in _BRACKET_ATOM.findall(frag):
                if _NAKED_BRACKET.match(atom) and frag != atom:
                    hits.append(_mk_hit(
                        "EMBEDDED_PROTON_ATOM", "smiles:%s[%d]" % (role, idx),
                        atom, smi, mode, solvent, {"role": role}))
    return hits


# ---------------------------------------------------------------- text
def _scan_text(text, where, mode, solvent, arrow=False, carrier_ctx=False):
    hits = []
    if not isinstance(text, str) or not text.strip():
        return hits
    s = text.strip()
    # SMILES-looking strings
    if re.fullmatch(r"[A-Za-z0-9@+\-\[\]\(\)=#$/\\.%:>*]+", s) and "[" in s:
        try:
            for h in check_smiles(s, mode, solvent):
                if not (carrier_ctx or h.get("carrier_in_scheme")):
                    h["where"] = where + "/" + h["where"]
                    hits.append(h)
            return hits
        except ValueError:
            pass
    if carrier_ctx or has_carrier(s):
        return hits
    for m in _TEXT_PROTON.finditer(s):
        sign = m.group("sign")
        code = "ARROW_NAKED_PROTON" if (arrow or sign) else "BARE_PROTON"
        hits.append(_mk_hit(code, where, m.group(0).strip(), s, mode, solvent,
                            {"sign": sign or ""}))
    if not hits and _WORD_PROTON.search(s):
        hits.append(_mk_hit("BARE_PROTON_WORD", where, "proton", s, mode,
                            solvent))
    return hits


def _walk(obj, path, mode, solvent, arrow, out, carrier_ctx):
    if isinstance(obj, str):
        out.extend(_scan_text(obj, path, mode, solvent, arrow, carrier_ctx))
    elif isinstance(obj, dict):
        local = carrier_ctx or any(
            isinstance(v, str) and has_carrier(v) and not _TEXT_PROTON.search(v)
            for k, v in obj.items() if k in ("carrier", "base", "acid",
                                             "donor", "acceptor"))
        for k, v in obj.items():
            _walk(v, "%s.%s" % (path, k), mode, solvent,
                  arrow or "arrow" in str(k).lower() or k == "label",
                  out, local)
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            _walk(v, "%s[%d]" % (path, i), mode, solvent, arrow, out,
                  carrier_ctx)


def _summary(hits, source, mode):
    codes = {}
    for h in hits:
        codes[h["code"]] = codes.get(h["code"], 0) + 1
    return {"gate": GATE_ID, "module": "proton_gate", "source": source,
            "mode": mode, "passed": not hits, "n_hits": len(hits),
            "by_code": codes, "hits": hits}


def check_spec(spec, mode="organic"):
    """Check a render spec dict (or JSON string)."""
    if isinstance(spec, str):
        spec = json.loads(spec)
    if not isinstance(spec, dict):
        raise TypeError("spec must be a dict")
    solvent = spec.get("solvent") or (spec.get("assay_conditions") or {}).get(
        "solvent") if isinstance(spec.get("assay_conditions", {}), dict) \
        else spec.get("solvent")
    mode = spec.get("mode", mode)
    hits = []
    for key in _SPEC_KEYS:
        if key in spec:
            _walk(spec[key], key, mode, solvent, key == "arrows", hits, False)
    return _summary(hits, "spec", mode)


# ---------------------------------------------------------------- CDXML
def _strip_ns(tag):
    return tag.rsplit("}", 1)[-1] if isinstance(tag, str) else ""


def _load_xml(path_or_xml):
    if isinstance(path_or_xml, bytes):
        data = path_or_xml
    elif isinstance(path_or_xml, str) and path_or_xml.lstrip().startswith("<"):
        data = path_or_xml.encode("utf-8")
    else:
        if cdxml_common is not None and hasattr(cdxml_common, "parse_cdxml"):
            try:
                return cdxml_common.parse_cdxml(path_or_xml)
            except Exception:
                pass
        with open(path_or_xml, "rb") as fh:
            data = fh.read()
    # drop DOCTYPE (external DTD) for safety
    data = re.sub(rb"<!DOCTYPE[^>]*>", b"", data, count=1)
    if b"<!ENTITY" in data:
        raise ValueError("entity declarations refused")
    root = ET.fromstring(data)
    return root


def _node_text(el):
    return "".join(t for t in el.itertext()).strip()


def check_cdxml(path_or_xml, mode="organic"):
    try:
        root = _load_xml(path_or_xml)
        if hasattr(root, "getroot"):
            root = root.getroot()
    except (ET.ParseError, ValueError, OSError, UnicodeError) as e:
        r = _summary([], "cdxml", mode)
        r.update(passed=False, error="%s: %s" % (type(e).__name__, e))
        return r
    hits = []
    all_text = " ".join(_node_text(e) for e in root.iter()
                        if _strip_ns(e.tag) == "t")
    scheme_carrier = has_carrier(all_text)
    for el in root.iter():
        tag = _strip_ns(el.tag)
        if tag == "n":
            # standalone node: element H, charge +1, or label text H+
            elem = el.get("Element", "6")
            charge = el.get("Charge", "0")
            label = _node_text(el)
            nid = el.get("id", "?")
            fr_bonds = el.get("NumHydrogens")
            is_h = elem == "1" or label in ("H+", "[H+]", "H" + _SUP_PLUS,
                                            "D+", "T+")
            is_naked = is_h and (charge in ("1", "+1") or "+" in label
                                 or _SUP_PLUS in label)
            if is_naked and fr_bonds in (None, "0"):
                # standalone only if parent fragment has a single node
                hits.append(_mk_hit("CDXML_NAKED_PROTON_NODE",
                                    "cdxml:n#%s" % nid, label or "[H+]",
                                    all_text, mode))
        elif tag == "t":
            txt = _node_text(el)
            if txt and not scheme_carrier:
                for h in _scan_text(txt, "cdxml:t#%s" % el.get("id", "?"),
                                    mode, None, arrow=True):
                    h["code"] = "ARROW_NAKED_PROTON"
                    hits.append(h)
    return _summary(hits, "cdxml", mode)


# ---------------------------------------------------------------- selftest
_CDXML_NODE = """<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd">
<CDXML xmlns="http://www.cambridgesoft.com/xml/cdxml"><page id="1">
<fragment id="10"><n id="11" p="100 100" Element="1" Charge="1">
<t><s font="3">H+</s></t></n></fragment>
<fragment id="20"><n id="21" p="50 50"/><n id="22" p="60 50" Element="8"/>
<b id="23" B="21" E="22"/></fragment>
<t id="30"><s>+H\u207a</s></t></page></CDXML>"""

_CDXML_OK = """<?xml version="1.0" encoding="UTF-8"?>
<CDXML><page id="1"><fragment id="1"><n id="2" Element="7" Charge="1"
NumHydrogens="4"/></fragment><t id="3"><s>H3O+ / H2O</s></t></page></CDXML>"""


def _selftest():
    results = []

    def ok(name, cond):
        results.append((name, bool(cond)))
        print("%s %s" % ("PASS" if cond else "FAIL", name))

    ok("[H+] flagged", len(check_smiles("[H+]")) == 1
       and check_smiles("[H+]")[0]["code"] == "NAKED_PROTON")
    h = check_smiles("[2H+]")
    ok("[2H+] flagged as D", len(h) == 1 and h[0]["isotope"] == "D")
    ok("[D+]/[T+]/[3H+] flagged",
       all(len(check_smiles(s)) == 1 for s in ("[D+]", "[T+]", "[3H+]")))
    ok("[NH4+] allowed", check_smiles("[NH4+]") == [])
    ok("[OH3+] allowed", check_smiles("[OH3+]") == [] and
       check_smiles("[OH2+]C") == [] and check_smiles("[CH3+]") == [])
    h = check_smiles("CC(=O)O.[H+]")
    ok("CC(=O)O.[H+] flagged", len(h) == 1 and h[0]["where"].endswith("[1]"))
    h = check_smiles("CC(=O)[O-].[H+]>>CC(=O)O")
    ok("reaction SMILES reactant proton", len(h) == 1 and
       h[0]["role"] == "reactant")
    ok("spec H3O+ allowed",
       check_spec({"species": ["H3O+", "H2O"], "labels": ["H3O+"]})["passed"])
    r = check_spec({"arrows": [{"from": "a", "to": "b", "label": "+H+"}]})
    ok("arrow +H+ flagged", r["n_hits"] == 1 and
       r["hits"][0]["code"] == "ARROW_NAKED_PROTON")
    r = check_spec({"arrows": [{"label": "- H\u207a"}], "steps": ["proton lost"]})
    ok("arrow -H(sup+) and word proton flagged", r["n_hits"] == 2)
    ok("His57/BH+ allowed",
       check_spec({"steps": ["His57 abstracts H+ -> His57-H+"],
                   "labels": ["BH+ donates H+"]}, mode="enzyme")["passed"])
    s = suggest_rewrites({"isotope": "H", "sign": "-", "context": "Glu35"},
                         mode="enzyme")
    ok("enzyme suggestions first+residue",
       len(s) == 3 and s[0]["option"] == "enzyme_residue"
       and s[0]["residue"] == "Glu35")
    s = suggest_rewrites({"isotope": "H"}, solvent="MeOH")
    ok("solvent-aware suggestions", [o["option"] for o in s] ==
       ["general_base_acid", "solvent_hydronium", "enzyme_residue"]
       and s[1]["carrier"] == ["MeOH", "MeOH2+"])
    r = check_cdxml(_CDXML_NODE)
    codes = r["by_code"]
    ok("CDXML standalone H+ node", codes.get("CDXML_NAKED_PROTON_NODE") == 1)
    ok("CDXML arrow label +H+", codes.get("ARROW_NAKED_PROTON", 0) >= 1)
    ok("CDXML carrier ok", check_cdxml(_CDXML_OK)["passed"])
    bad = check_cdxml("<CDXML><page>")
    ok("malformed CDXML safe", bad["passed"] is False and "error" in bad)
    try:
        js = json.loads(json.dumps(check_spec({"labels": ["H+"]}),
                                   ensure_ascii=False))
        ok("JSON summary output", js["gate"] == GATE_ID and js["n_hits"] == 1
           and len(js["hits"][0]["suggestions"]) == 3)
    except Exception:
        ok("JSON summary output", False)
    n = sum(1 for _, c in results if c)
    print("%s SELFTEST: %d/%d PASS" % (MODULE, n, len(results)))
    return 0 if n == len(results) else 1


# ---------------------------------------------------------------- CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description="P0-5 naked proton gate")
    ap.add_argument("--smiles")
    ap.add_argument("--spec")
    ap.add_argument("--cdxml")
    ap.add_argument("--mode", choices=("organic", "enzyme"), default="organic")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        return _selftest()
    reports = []
    try:
        if a.smiles:
            reports.append(_summary(check_smiles(a.smiles, a.mode),
                                    "smiles", a.mode))
        if a.spec:
            with open(a.spec, "r", encoding="utf-8") as fh:
                reports.append(check_spec(json.load(fh), a.mode))
        if a.cdxml:
            reports.append(check_cdxml(a.cdxml, a.mode))
    except (OSError, ValueError, TypeError) as e:
        print(json.dumps({"gate": GATE_ID, "error": str(e)}))
        return 2
    if not reports:
        ap.print_help()
        return 2
    out = {"gate": GATE_ID, "passed": all(r["passed"] for r in reports),
           "reports": reports}
    print(json.dumps(out, indent=2, ensure_ascii=False))
    return 0 if out["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
