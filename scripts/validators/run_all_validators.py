#!/usr/bin/env python3
"""Run all 23 clean-room MIT validators' self-tests (zero external dependencies required)."""
from __future__ import annotations
import os, subprocess, sys
from pathlib import Path

BASE = Path(__file__).resolve().parent
VALIDATORS = [
    "cdxml_common.py",
    "cdxml_roundtrip.py",
    "proton_gate.py",
    "iupac_gr16_checker.py",
    "iupac_gr_ext_checker.py",
    "iupac_gr212_conflict_checker.py",
    "radical_sam_epf_checker.py",
    "pericyclase_checker.py",
    "biosyn_cofactor_checker.py",
    "biosyn_diagram_core.py",
    "biosyn_diagram_a.py",
    "biosyn_diagram_b.py",
    "biosyn_diagram_c.py",
    "cofactor_twotier.py",
    "metallocluster_templates.py",
    "cascade_consistency_checker.py",
    "cage_perspective_halo.py",
    "residue_layer.py",
    "golden_active_site_builder.py",
    "asr_checker.py",
    "org_mech_antipatterns.py",
    "sugar_peptide_np_checker.py",
    "cdxml_layout_gate.py",
]

def main() -> int:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    failed = 0
    for name in VALIDATORS:
        p = BASE / name
        r = subprocess.run([sys.executable, "-I", "-B", str(p), "--selftest"],
                           capture_output=True, text=True, timeout=60, env=env)
        lines = (r.stdout + r.stderr).strip().splitlines()
        last = lines[-1] if lines else ""
        print(f"{'PASS' if r.returncode == 0 else 'FAIL'} {name}: rc={r.returncode} | {last}")
        if r.returncode != 0:
            failed += 1
            print(r.stdout[-400:], r.stderr[-400:])
    print(f"VALIDATORS SUITE: {len(VALIDATORS) - failed}/{len(VALIDATORS)} PASS")
    return 0 if failed == 0 else 1

if __name__ == "__main__":
    raise SystemExit(main())
