#!/usr/bin/env python3
"""Environment resolver for optional quarantined toolchains (RDKit, Indigo, DECIMER).

Resolution priority for each helper executable/asset:
  1. Explicit per-tool env var: $CHEM_PY, $CHEM_INDIGO_PY, $CHEM_OSR_PY, $CHEM_OSR_WORKER
  2. $CHEM_SKILL_HOME/<relative...>
  3. Walk-up auto-detect for an ancestor directory carrying optional venv markers
  4. Active Python interpreter (sys.executable) for RDKit scripts
"""
from __future__ import annotations
import os
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_MARKERS = (".indigovenv", ".venv", "osr")


def skill_home() -> Path:
    env = os.environ.get("CHEM_SKILL_HOME")
    if env:
        return Path(os.path.expanduser(env)).resolve()
    for p in (_HERE, *_HERE.parents):
        if any((p / m).exists() for m in _MARKERS):
            return p
    return _HERE.parent


def resolve(env_var: str, *rel: str) -> str:
    v = os.environ.get(env_var)
    if v:
        return os.path.expanduser(v)
    primary = skill_home().joinpath(*rel)
    if primary.exists() or os.environ.get("CHEM_SKILL_HOME"):
        return str(primary)
    for p in (_HERE, *_HERE.parents):
        cand = p.joinpath(*rel)
        if cand.exists():
            return str(cand)
    if env_var == "CHEM_PY":
        return sys.executable
    return str(primary)


def main() -> int:
    home = skill_home()
    src = "$CHEM_SKILL_HOME" if os.environ.get("CHEM_SKILL_HOME") else "auto-detected"
    print(f"CHEM_SKILL_HOME = {home}   [{src}]")
    items = [
        ("RDKit Python (CHEM_PY)", resolve("CHEM_PY", ".venv", "bin", "python")),
        ("Indigo Python (CHEM_INDIGO_PY)", resolve("CHEM_INDIGO_PY", ".indigovenv", "bin", "python")),
        ("DECIMER Python (CHEM_OSR_PY)", resolve("CHEM_OSR_PY", "osr", ".venv", "bin", "python")),
        ("DECIMER worker (CHEM_OSR_WORKER)", resolve("CHEM_OSR_WORKER", "osr", "run_decimer.py")),
    ]
    missing = 0
    for label, path in items:
        ok = os.path.exists(path)
        print(f"  {'OK     ' if ok else 'OPTIONAL'}  {label:34s} -> {path}")
        if not ok and "RDKit" in label:
            missing += 1
    if missing:
        print("\nRDKit Python missing — set $CHEM_PY (see references/offline-toolchain.md).")
        return 1
    print("\nCore RDKit runtime present.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
