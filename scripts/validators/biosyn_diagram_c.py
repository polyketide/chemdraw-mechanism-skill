#!/usr/bin/env python3
"""biosyn_diagram_c.py - BIOSYN diagram-quality / mechanism-annotation validator (rules 037-047). MIT License, clean-room."""
import sys, re, json

SEV = {"P1": "error", "P2": "warn"}
RULES = {
 "BIOSYN-037": ("Multistep_double_arrow", "P1", "Arrow_Style"),
 "BIOSYN-038": ("No_black_box_H_O", "P1", "Arrow_Style"),
 "BIOSYN-040": ("Leaving_group_explicit", "P1", "Chemistry"),
 "BIOSYN-041": ("Atom_tracking_isotope", "P2", "Visual"),
 "BIOSYN-042": ("Alkaloid_Pictet_Spengler", "P1", "Alkaloid"),
 "BIOSYN-043": ("Shikimate_chorismate", "P2", "Shikimate"),
 "BIOSYN-044": ("Stereo_wedge_hash_new", "P1", "Stereo"),
 "BIOSYN-045": ("Non_chem_figure_exempt", "P1", "Boundary"),
 "BIOSYN-046": ("Arrow_halo_crossing", "P1", "Layout"),
 "BIOSYN-047": ("Energy_scale_units", "P2", "Boundary"),
}
NONCHEM = {"protein_ribbon", "ribbon", "map", "chart", "cartoon", "conceptual"}
BLACKBOX = re.compile(r"^\s*(\[h\]|\[o\]|hydrolysis)\s*$", re.I)
VAGUE_LG = re.compile(r"^\s*(o-?r|or|x|lg)\s*$", re.I)

def _l(v): return v if isinstance(v, list) else []
def _d(v): return v if isinstance(v, dict) else {}
def _s(v): return v.lower() if isinstance(v, str) else ""

def _steps(spec):
    st = _l(spec.get("steps"))
    return [s for s in st if isinstance(s, dict)] + ([spec] if "arrow" in spec or "type" in spec else [])

def _seg_cross(a, b, c, d):
    def o(p, q, r): return (q[0]-p[0])*(r[1]-p[1]) - (q[1]-p[1])*(r[0]-p[0])
    return o(a,b,c)*o(a,b,d) < 0 and o(c,d,a)*o(c,d,b) < 0

def _seg_box(a, b, box):
    x0, y0, x1, y1 = box
    inside = lambda p: x0 <= p[0] <= x1 and y0 <= p[1] <= y1
    if inside(a) or inside(b): return True
    c = [(x0,y0),(x1,y0),(x1,y1),(x0,y1)]
    return any(_seg_cross(a, b, c[i], c[(i+1)%4]) for i in range(4))

def _box_overlap(p, q):
    return p[0] < q[2] and q[0] < p[2] and p[1] < q[3] and q[1] < p[3]

def _r037(spec, steps, out):
    for i, s in enumerate(steps):
        n = s.get("n_steps")
        if isinstance(n, int) and n > 1 and _s(s.get("arrow")) in ("single", "concerted"):
            out(f"step {i}: {n}-step sequence drawn as single concerted arrow; use double/dashed arrow")

def _r038(spec, steps, out):
    for i, s in enumerate(steps):
        if BLACKBOX.match(s.get("arrow_label", "") or ""):
            out(f"step {i}: black-box label {s['arrow_label']!r}; name reagents/cofactors")

def _r040(spec, steps, out):
    for i, s in enumerate(steps):
        lg = s.get("leaving_group")
        if isinstance(lg, str) and VAGUE_LG.match(lg):
            out(f"step {i}: undefined leaving group {lg!r}")

def _r041(spec, steps, out):
    m = [x for x in _l(spec.get("isotope_markers")) if isinstance(x, dict)]
    by = {}
    for x in m: by.setdefault(x.get("atom"), set()).add((x.get("glyph"), x.get("color")))
    for a, g in by.items():
        if len(g) > 1: out(f"isotope atom {a!r} uses inconsistent markers {sorted(map(str, g))}")

def _r042(spec, steps, out):
    for i, s in enumerate(steps):
        if _s(s.get("type")) in ("pictet_spengler", "mannich"):
            if not s.get("iminium_drawn") or not s.get("ring_attack_arrows"):
                out(f"step {i}: Mannich/Pictet-Spengler lacks explicit iminium and/or ring-attack arrows")

def _r043(spec, steps, out):
    for i, s in enumerate(steps):
        if _s(s.get("enzyme")) == "chorismate mutase" or _s(s.get("type")) == "chorismate_mutase":
            if _s(s.get("classification")) not in ("claisen", "pericyclic_claisen", "pericyclic") or not s.get("chair_ts_note"):
                out(f"step {i}: chorismate mutase must be classified pericyclic Claisen with chair TS note")

def _r044(spec, steps, out):
    for i, s in enumerate(steps):
        if (s.get("creates_stereocenter") or s.get("alters_double_bond")) and not s.get("stereo_descriptors"):
            out(f"step {i}: new stereocenter/double bond lacks wedge/hash or E/Z descriptors")

def _r045(spec, steps, out):
    ft = _s(spec.get("figure_type"))
    if ft in ("protein_ribbon", "ribbon") and not spec.get("pdb_id"):
        out("ribbon render lacks PDB ID")

def _r046(spec, steps, out):
    labels = [b for b in _l(spec.get("labels")) if isinstance(b, (list, tuple)) and len(b) == 4]
    segs = [s for s in _l(spec.get("segments")) if isinstance(s, dict) and len(_l(s.get("p", []) if isinstance(s.get("p"), list) else [])) == 2]
    for i, s in enumerate(segs):
        a, b = s["p"]
        for j, L in enumerate(labels):
            if _seg_box(a, b, L): out(f"segment {i} crosses label {j}")
    for i in range(len(segs)):
        for j in range(i+1, len(segs)):
            if _seg_cross(*segs[i]["p"], *segs[j]["p"]) and not (segs[i].get("halo") or segs[j].get("halo")):
                out(f"segments {i},{j} cross without white halo")
    for i in range(len(labels)):
        for j in range(i+1, len(labels)):
            if _box_overlap(labels[i], labels[j]): out(f"labels {i},{j} collide")

def _r047(spec, steps, out):
    if _s(spec.get("figure_type")) in ("energy_diagram", "thermodynamic"):
        t = " ".join(str(spec.get(k, "")) for k in ("energy_axis_label", "energy_units"))
        if not re.search(r"ΔG'°|ΔG'0|dG'0", t) or not re.search(r"kcal/mol|kj/mol", t, re.I):
            out("energy diagram lacks ΔG'° notation and/or kcal/mol|kJ/mol units")

CHECKS = {"BIOSYN-037": _r037, "BIOSYN-038": _r038, "BIOSYN-040": _r040, "BIOSYN-041": _r041,
          "BIOSYN-042": _r042, "BIOSYN-043": _r043, "BIOSYN-044": _r044, "BIOSYN-045": _r045,
          "BIOSYN-046": _r046, "BIOSYN-047": _r047}
ARROW_GATES = {"BIOSYN-037", "BIOSYN-038", "BIOSYN-040", "BIOSYN-042", "BIOSYN-043", "BIOSYN-044"}

def check_spec(spec):
    spec = _d(spec); issues = []
    nonchem = _s(spec.get("figure_type")) in NONCHEM
    steps = _steps(spec)
    for rid, fn in CHECKS.items():
        if nonchem and rid in ARROW_GATES: continue
        name, pri, cat = RULES[rid]
        fn(spec, steps, lambda m, rid=rid, name=name, pri=pri, cat=cat: issues.append(
            {"rule": rid, "name": name, "priority": pri, "category": cat, "severity": SEV[pri], "message": m}))
    rc = {}
    for i in issues: rc[i["rule"]] = rc.get(i["rule"], 0) + 1
    e = sum(i["severity"] == "error" for i in issues)
    return {"ok": e == 0, "error_count": e, "warn_count": len(issues) - e, "issues": issues, "rule_counts": rc}

FIX = {
 "BIOSYN-037": ({"steps": [{"n_steps": 3, "arrow": "double"}]}, {"steps": [{"n_steps": 3, "arrow": "single"}]}),
 "BIOSYN-038": ({"steps": [{"arrow_label": "NADPH"}]}, {"steps": [{"arrow_label": "[H]"}]}),
 "BIOSYN-040": ({"steps": [{"leaving_group": "O-PPi"}]}, {"steps": [{"leaving_group": "O-R"}]}),
 "BIOSYN-041": ({"isotope_markers": [{"atom": "C1", "glyph": "star"}, {"atom": "C1", "glyph": "star"}]},
              {"isotope_markers": [{"atom": "C1", "glyph": "star"}, {"atom": "C1", "glyph": "dot"}]}),
 "BIOSYN-042": ({"steps": [{"type": "pictet_spengler", "iminium_drawn": True, "ring_attack_arrows": True}]},
              {"steps": [{"type": "pictet_spengler", "iminium_drawn": True}]}),
 "BIOSYN-043": ({"steps": [{"enzyme": "chorismate mutase", "classification": "pericyclic_claisen", "chair_ts_note": "chair"}]},
              {"steps": [{"enzyme": "chorismate mutase", "classification": "SN2"}]}),
 "BIOSYN-044": ({"steps": [{"creates_stereocenter": True, "stereo_descriptors": ["S"]}]},
              {"steps": [{"creates_stereocenter": True}]}),
 "BIOSYN-045": ({"figure_type": "protein_ribbon", "pdb_id": "1ECM", "steps": [{"arrow_label": "[O]"}]},
              {"figure_type": "protein_ribbon"}),
 "BIOSYN-046": ({"labels": [[10, 10, 12, 12]], "segments": [{"p": [[0, 0], [5, 0]]}, {"p": [[0, 1], [5, 1]]}]},
              {"labels": [[1, -1, 2, 1]], "segments": [{"p": [[0, 0], [5, 0]]}]}),
 "BIOSYN-047": ({"figure_type": "energy_diagram", "energy_axis_label": "ΔG'°", "energy_units": "kJ/mol"},
              {"figure_type": "energy_diagram", "energy_axis_label": "Energy"}),
}

def _selftest():
    res = []
    r = check_spec({}); res.append(("empty", not r["issues"] and r["ok"]))
    for rid, (good, bad) in FIX.items():
        res.append((rid + " pass", rid not in check_spec(good)["rule_counts"]))
        res.append((rid + " fail", rid in check_spec(bad)["rule_counts"]))
    n = sum(ok for _, ok in res)
    for name, ok in res: print(("PASS " if ok else "FAIL ") + name)
    print(f"BIOSYN_DIAGRAM_C SELFTEST: {n}/{len(res)} PASS")
    return 0 if n == len(res) else 1

if __name__ == "__main__":
    if "--selftest" in sys.argv: sys.exit(_selftest())
    if len(sys.argv) > 1:
        with open(sys.argv[1]) as f: print(json.dumps(check_spec(json.load(f)), indent=2, ensure_ascii=False))
    else: print(__doc__)
