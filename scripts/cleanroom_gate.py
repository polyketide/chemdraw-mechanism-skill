#!/usr/bin/env python3
"""Zero-tolerance clean-room IP & privacy gate for chemdraw-mechanism-skill.

Scans every text file in the repository (code, docs, references, examples, workflows)
and exits non-zero if any forbidden textbook citation, verbatim extraction marker,
book problem identifier, local filesystem path, or private research identifier appears.
"""
from __future__ import annotations

import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent

FORBIDDEN_PATTERNS = {
    "textbook_or_publisher": re.compile(
        r"\bfukuyama\b|演習で学ぶ|化学同人|kagaku-dojin|\bdewick\b|\bmcmurry\b|\bbegley\b|\bwalsh\b|\btang\b|\bgrossman\b|\bclayden\b|\bkurti\b|\banslyn\b|\bdougherty\b|\bsilverman\b|\bfrey\b|\bhegeman\b|wt2e|\bspringer\b|\bbook_problem_id\b",
        re.I,
    ),
    "verbatim_extraction_marker": re.compile(
        r"Sheet states verbatim|given verbatim in the book|book_problem_id",
        re.I,
    ),
    "local_machine_path": re.compile(
        r"/Users/|Ai4Science|\.chemvenv|enzyme-research-agent|_gemini-workspace",
        re.I,
    ),
    "private_lab_identifier": re.compile(
        r"\bjerrysmith\b|\borf30\b|\borf5\b|\bsbz[a-z]\b|\babe\b|\bmori\b|\bawakawa\b|\butokyo\b|\btokyou\b|thesis-2026|\b28B[JKLM]\b|\bMeAZE\b|4″-Me-SAM|4''-methyl SAM|4-methylazetidine|HJNCIIYYAHQDGZ|thesis Figures? [123]-|Chapter 1 ChemDraw",
        re.I,
    ),
}

SCAN_EXTS = {".py", ".sh", ".md", ".json", ".jsonl", ".yaml", ".yml", ".toml", ".txt", ".csv", ".cdxml", ".html", ".svg", ".css"}

def main() -> int:
    violations = []
    scanned = 0
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file():
            continue
        if any(part in (".git", "__pycache__", "demo_out", ".pytest_cache") for part in p.parts):
            continue
        if p.name == "cleanroom_gate.py":
            continue
        if p.suffix.lower() not in SCAN_EXTS and p.name not in ("LICENSE",):
            continue
        scanned += 1
        txt = p.read_text(encoding="utf-8", errors="ignore")
        for lineno, line in enumerate(txt.splitlines(), 1):
            for rule, rx in FORBIDDEN_PATTERNS.items():
                m = rx.search(line)
                if m:
                    violations.append(f"{p.relative_to(ROOT)}:{lineno} [{rule}] matched={m.group(0)!r} :: {line.strip()[:100]}")
    if violations:
        print(f"CLEANROOM GATE FAILED — {len(violations)} violation(s) across {scanned} files:")
        for v in violations[:40]:
            print("  FAIL ", v)
        if len(violations) > 40:
            print(f"  ... ({len(violations) - 40} more)")
        return 1
    print(f"CLEANROOM GATE PASS — 0 violations across {scanned} files")
    return 0

if __name__ == "__main__":
    sys.exit(main())
