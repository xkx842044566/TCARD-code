#!/usr/bin/env python3
"""
Phase 3: the main screening experiment (Section 6.1).

For every design, evaluate each of its n = 21 prompt configurations on the
SAME fixed sample of M = 300 GSM8K training problems, and record percent
correct as the response y_t in [0, 100]. Because the problem set is shared
across all runs and all designs, differences in y reflect only the prompt
configuration.

Cost: (number of designs) x 21 x 300 LLM calls. Resumable at (design, run).

Input:  output/designs/design_*.csv
Output: output/screening/y_<design>.csv, problems.json

Usage:  python scripts/03_run_experiment.py [--designs CE_phi_tuned_4 random]
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from casestudy import LABELS, OUTPUT_DIR, check_server, load_problems, out_dir, section
from casestudy.designs import design_name, is_design_file, load_design_matrix
from casestudy.llm import CrashGuard
from casestudy.runner import ResumeLog, run_configuration

SCREEN = section("screening")
DESIGN = section("design")
DESIGN_DIR = OUTPUT_DIR / "designs"
OUT = out_dir("screening")


def load_design(path: Path) -> list[list[int]]:
    """Read a design CSV, tolerating R row-name columns, and verify k."""
    return load_design_matrix(path).tolist()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--designs", nargs="*", default=None,
                    help="Design names to run (default: every design CSV found)")
    args = ap.parse_args()

    check_server()

    design_files = sorted(f for f in DESIGN_DIR.glob("design_*.csv") if is_design_file(f))
    if not design_files:
        raise SystemExit(f"No designs in {DESIGN_DIR}. Run scripts/02_build_designs.R first.")
    if args.designs:
        design_files = [f for f in design_files if design_name(f) in args.designs]

    problems = load_problems(SCREEN["problems"], SCREEN["seed"], SCREEN["split"])
    (OUT / "problems.json").write_text(json.dumps(problems, indent=2))

    n_calls = len(design_files) * DESIGN["n"] * len(problems)
    print(f"\n{len(design_files)} designs x {DESIGN['n']} runs x {len(problems)} problems "
          f"= {n_calls:,} LLM calls\n")

    guard = CrashGuard()

    for f in design_files:
        name = design_name(f)
        X = load_design(f)
        log = ResumeLog(OUT / f"raw_{name}.json")

        print(f"===== {name} =====")
        for t, row in enumerate(X):
            key = f"run{t:02d}"
            if key in log:
                continue
            active = [LABELS[j] for j, on in enumerate(row) if on]
            print(f"  run {t + 1}/{DESIGN['n']}: {', '.join(active)}")
            log.record(key, run_configuration(key, active, problems,
                                              variant="screening", guard=guard))

        with open(OUT / f"y_{name}.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["run", "accuracy"] + LABELS)
            for t, row in enumerate(X):
                w.writerow([t, f"{log.accuracy(f'run{t:02d}'):.4f}"] + row)
        print(f"  wrote y_{name}.csv\n")

    print("Next: python scripts/04_analyze.py")


if __name__ == "__main__":
    main()
