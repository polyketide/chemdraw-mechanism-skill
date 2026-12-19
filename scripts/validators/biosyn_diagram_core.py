#!/usr/bin/env python3
"""Standalone MIT clean-room validator implementing the 13 biosynthesis diagram conventions
clustered supplemental biosynthesis checks (BIOSYN-001..BIOSYN-048 subset).
Complements biosyn_cofactor_checker.py (kept untouched at 37/37 PASS).

Zero external dependencies (Python stdlib only). Skips optional checks cleanly
when their triggering field/enzyme_class is absent (zero false positives).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any


def _issue(rule: str, severity: str, message: str) -> dict[str, str]:
    return {"rule": rule, "severity": severity, "message": message}


def _norm_set(vals: Any) -> set[str]:
    if not vals:
        return set()
    return {str(v).strip().lower() for v in vals if str(v).strip()}


def check_biosyn_diagram_step(step: dict[str, Any]) -> dict[str, Any]:
    """Validate optional biosynthesis diagram conventions supplemental fields on a reaction step dict."""
    issues: list[dict[str, str]] = []
    ec = str(step.get("enzyme_class") or "").strip().lower()
    cof = _norm_set(step.get("cofactors"))
    byprod = _norm_set(step.get("byproducts"))
    domains = [str(d).strip() for d in (step.get("domains") or []) if str(d).strip()]
    label_text = " ".join(
        str(step.get(k) or "") for k in ("arrow_label", "conditions", "description", "carrier_label")
    )

    # BIOSYN-001: P450 monooxygenase oxidant/reductant/heme declaration
    if "p450" in ec:
        if not (step.get("heme_fe_state") or "fe(iv)=o" in label_text.lower() or "compound i" in label_text.lower()):
            issues.append(_issue("BIOSYN-001", "ERROR", "P450 step missing explicit Fe(IV)=O / Compound I / heme_fe_state declaration."))
        if not ({"o2"} <= cof and (cof & {"nadph", "nadh", "cpr", "reductant", "2e-"} or step.get("reductant"))):
            issues.append(_issue("BIOSYN-001", "ERROR", "P450 step requires O2 plus explicit reductant (NADPH/NADH/CPR/2e-)."))

    # BIOSYN-003: Non-heme Fe/2OG oxygenase cosubstrate & byproducts
    if "2og" in ec or "alpha-kg" in ec or "non-heme fe/2og" in ec:
        if not ({"o2"} <= cof and (cof & {"2og", "alpha-kg", "α-kg"})):
            issues.append(_issue("BIOSYN-003", "ERROR", "Non-heme Fe/2OG step requires both O2 and 2OG cosubstrate."))
        if step.get("byproducts") is not None and not ({"succinate", "co2"} <= byprod):
            issues.append(_issue("BIOSYN-003", "WARN", "Non-heme Fe/2OG step byproducts should include succinate and CO2."))

    # BIOSYN-004: Non-heme Fe halogenase halide declaration
    if "halogenase" in ec and "non-heme" in ec:
        if not (cof & {"cl-", "br-", "x-", "halide"} or step.get("halide")):
            issues.append(_issue("BIOSYN-004", "ERROR", "Non-heme Fe halogenase step missing explicit halide (Cl-/Br-) source."))

    # BIOSYN-005: Flavin C4a-OOH / N5 reactive center expansion
    if step.get("flavin_oxidation") is True or ({"fad", "fmn"} & cof and step.get("flavin_expanded") is False):
        if step.get("flavin_expanded") is not True:
            issues.append(_issue("BIOSYN-005", "ERROR", "Flavin-mediated oxidation/hydroxylation requires expanded N5 or C4a-OOH center (not black-box 'FAD')."))

    # BIOSYN-007: PKS/NRPS thioester expansion
    if step.get("thioester_carrier") and step.get("thioester_expanded") is False:
        issues.append(_issue("BIOSYN-007", "ERROR", "Acyl carrier thioester (ACP/PCP/CoA) must be drawn explicitly as C(=O)-S-, not opaque text."))

    # BIOSYN-009: PKS KR/DH/ER stereochemical declaration
    pks_dom = str(step.get("pks_domain") or "").upper()
    if pks_dom == "KR" and step.get("product_stereo_declared") is False:
        issues.append(_issue("BIOSYN-009", "ERROR", "PKS KR reduction step creates a chiral alcohol and must declare wedge/hash stereo."))
    if pks_dom == "DH" and step.get("ez_declared") is False:
        issues.append(_issue("BIOSYN-009", "ERROR", "PKS DH dehydration step must declare E/Z alkene geometry."))

    # BIOSYN-011: NRPS domain bead order N->C (C before A before T within an elongation module)
    if domains and step.get("module_kind") == "nrps_elongation":
        upper = [d.upper() for d in domains]
        if all(x in upper for x in ("C", "A", "T")):
            if not (upper.index("C") < upper.index("A") < upper.index("T")):
                issues.append(_issue("BIOSYN-011", "ERROR", f"NRPS elongation module beads should follow N->C C-A-T order, got {domains}."))

    # BIOSYN-017: Glycosyltransferase donor & anomeric stereo
    if "glycosyltransferase" in ec or step.get("reaction_kind") == "glycosylation":
        donor = str(step.get("sugar_donor") or "")
        if not donor or not any(tag in donor.upper() for tag in ("UDP", "TDP", "GDP", "CMP", "ADP")):
            issues.append(_issue("BIOSYN-017", "ERROR", "Glycosylation requires explicit nucleotide-sugar donor (UDP/TDP/GDP-sugar)."))
        if step.get("anomeric_stereo_declared") is not True:
            issues.append(_issue("BIOSYN-017", "ERROR", "Glycosylation step must declare alpha/beta anomeric wedge/hash configuration."))

    # BIOSYN-019: Terpene diphosphate OPP expansion with Mg2+/PPi leaving group
    if step.get("cleaves_opp") is True:
        if step.get("opp_expanded") is not True:
            issues.append(_issue("BIOSYN-019", "ERROR", "Diphosphate cleavage must expand OPP explicitly (not opaque 'OPP' string)."))
        if not ({"mg2+", "mn2+"} & cof or step.get("leaving_group") == "PPi"):
            issues.append(_issue("BIOSYN-019", "WARN", "Terpene OPP ionization should annotate Mg2+/Mn2+ cluster and/or PPi leaving group."))

    # BIOSYN-027: Biotin carboxylation ATP + HCO3- + N1' carboxybiotin
    if "biotin" in cof and step.get("carboxylation") is True:
        if not ({"atp"} <= cof and (cof & {"hco3-", "bicarbonate", "co2"})):
            issues.append(_issue("BIOSYN-027", "ERROR", "Biotin carboxylation requires ATP and HCO3-/CO2 declaration."))
        if step.get("carboxybiotin_n1_expanded") is False:
            issues.append(_issue("BIOSYN-027", "ERROR", "Expand N1'-carboxybiotin bond rather than black-box 'biotin-CO2'."))

    # BIOSYN-028: THF / H4F reactive N5/N10 expansion
    if ({"thf", "h4f", "tetrahydrofolate"} & cof) and step.get("c1_transfer") is True:
        if step.get("thf_n5n10_expanded") is not True:
            issues.append(_issue("BIOSYN-028", "ERROR", "THF/H4F C1-transfer must expand reactive N5/N10 bridge."))

    # BIOSYN-034: Oxygenase arrow must pair O2 with reductant/cosubstrate
    if ("oxygenase" in ec or "o2" in cof) and step.get("is_oxygenase") is True:
        if not (cof & {"nadph", "nadh", "2og", "alpha-kg", "bh4", "ascorbate", "fadh2", "fmnh2", "reductant"}):
            issues.append(_issue("BIOSYN-034", "ERROR", "Oxygenase step with O2 requires explicit reductant/cosubstrate (NAD(P)H, 2OG, BH4, etc.)."))

    # BIOSYN-039: Explicit enzyme acid/base proton carrier (no floating H+)
    if step.get("proton_transfer") is True:
        if step.get("naked_proton") is True or not step.get("proton_carrier"):
            issues.append(_issue("BIOSYN-039", "ERROR", "Proton transfer requires explicit residue/solvent carrier (His/Asp/Glu/Lys/Tyr/B:/BH+/H2O/PPi)."))

    checked = [
        "BIOSYN-001", "BIOSYN-003", "BIOSYN-004", "BIOSYN-005", "BIOSYN-007", "BIOSYN-009",
        "BIOSYN-011", "BIOSYN-017", "BIOSYN-019", "BIOSYN-027", "BIOSYN-028", "BIOSYN-034", "BIOSYN-039",
    ]
    return {
        "validator": "biosyn_diagram_core",
        "ok": not any(i["severity"] == "ERROR" for i in issues),
        "checked_rules": checked,
        "issues": issues,
    }


def _has(res: dict[str, Any], rule: str) -> bool:
    return any(i["rule"] == rule and i["severity"] == "ERROR" for i in res["issues"])


def run_selftest() -> int:
    cases = [
        ("BIOSYN-001_pos", {"enzyme_class": "P450", "heme_fe_state": "Fe(IV)=O", "cofactors": ["O2", "NADPH"]}, None),
        ("BIOSYN-001_neg", {"enzyme_class": "P450", "cofactors": ["O2"]}, "BIOSYN-001"),
        ("BIOSYN-003_pos", {"enzyme_class": "Non-heme Fe/2OG", "cofactors": ["O2", "2OG"], "byproducts": ["succinate", "CO2"]}, None),
        ("BIOSYN-003_neg", {"enzyme_class": "Non-heme Fe/2OG", "cofactors": ["O2"]}, "BIOSYN-003"),
        ("BIOSYN-004_pos", {"enzyme_class": "non-heme Fe halogenase", "cofactors": ["Cl-"]}, None),
        ("BIOSYN-004_neg", {"enzyme_class": "non-heme Fe halogenase", "cofactors": ["O2"]}, "BIOSYN-004"),
        ("BIOSYN-005_pos", {"flavin_oxidation": True, "flavin_expanded": True}, None),
        ("BIOSYN-005_neg", {"flavin_oxidation": True, "flavin_expanded": False}, "BIOSYN-005"),
        ("BIOSYN-007_pos", {"thioester_carrier": "ACP", "thioester_expanded": True}, None),
        ("BIOSYN-007_neg", {"thioester_carrier": "ACP", "thioester_expanded": False}, "BIOSYN-007"),
        ("BIOSYN-009_KR_pos", {"pks_domain": "KR", "product_stereo_declared": True}, None),
        ("BIOSYN-009_KR_neg", {"pks_domain": "KR", "product_stereo_declared": False}, "BIOSYN-009"),
        ("BIOSYN-009_DH_neg", {"pks_domain": "DH", "ez_declared": False}, "BIOSYN-009"),
        ("BIOSYN-011_pos", {"module_kind": "nrps_elongation", "domains": ["C", "A", "T"]}, None),
        ("BIOSYN-011_neg", {"module_kind": "nrps_elongation", "domains": ["A", "C", "T"]}, "BIOSYN-011"),
        ("BIOSYN-017_pos", {"reaction_kind": "glycosylation", "sugar_donor": "UDP-Glc", "anomeric_stereo_declared": True}, None),
        ("BIOSYN-017_neg", {"reaction_kind": "glycosylation", "sugar_donor": "Glc", "anomeric_stereo_declared": False}, "BIOSYN-017"),
        ("BIOSYN-019_pos", {"cleaves_opp": True, "opp_expanded": True, "cofactors": ["Mg2+"]}, None),
        ("BIOSYN-019_neg", {"cleaves_opp": True, "opp_expanded": False}, "BIOSYN-019"),
        ("BIOSYN-027_pos", {"cofactors": ["biotin", "ATP", "HCO3-"], "carboxylation": True, "carboxybiotin_n1_expanded": True}, None),
        ("BIOSYN-027_neg", {"cofactors": ["biotin"], "carboxylation": True, "carboxybiotin_n1_expanded": False}, "BIOSYN-027"),
        ("BIOSYN-028_pos", {"cofactors": ["THF"], "c1_transfer": True, "thf_n5n10_expanded": True}, None),
        ("BIOSYN-028_neg", {"cofactors": ["THF"], "c1_transfer": True, "thf_n5n10_expanded": False}, "BIOSYN-028"),
        ("BIOSYN-034_pos", {"is_oxygenase": True, "cofactors": ["O2", "NADPH"]}, None),
        ("BIOSYN-034_neg", {"is_oxygenase": True, "cofactors": ["O2"]}, "BIOSYN-034"),
        ("BIOSYN-039_pos", {"proton_transfer": True, "proton_carrier": "His"}, None),
        ("BIOSYN-039_neg", {"proton_transfer": True, "naked_proton": True}, "BIOSYN-039"),
        ("empty_skip_ok", {}, None),
    ]
    failed = 0
    for name, spec, expect_err in cases:
        res = check_biosyn_diagram_step(spec)
        ok = res["ok"] if expect_err is None else _has(res, expect_err)
        if not ok:
            print(f"FAIL {name}: expect={expect_err} got={res['issues']}")
            failed += 1
        else:
            print(f"PASS {name}")
    print(f"{len(cases) - failed}/{len(cases)} PASS")
    return 0 if failed == 0 else 1


def main() -> int:
    ap = argparse.ArgumentParser(description="biosynthesis diagram conventions supplemental clean-room validator")
    ap.add_argument("--input", type=Path)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return run_selftest()
    if args.input:
        data = json.loads(args.input.read_text(encoding="utf-8"))
        print(json.dumps(check_biosyn_diagram_step(data), indent=2, ensure_ascii=False))
        return 0
    ap.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
