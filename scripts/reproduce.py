#!/usr/bin/env python3
"""Run the published SOX17FNV reanalysis and its tests in order."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STEPS = (
    ("scripts/01_fetch_raw.py",),
    ("scripts/02_extract_tables.py",),
    ("scripts/03_analyze_colony_yield.py",),
    ("scripts/04_analyze_tail_length.py",),
    ("-m", "pytest", "-q"),
)


def main() -> None:
    for step in STEPS:
        subprocess.run([sys.executable, *step], cwd=ROOT, check=True)


if __name__ == "__main__":
    main()
