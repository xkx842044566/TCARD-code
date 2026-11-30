#!/usr/bin/env python3
"""
Phase 5: test-split validation (Section 6.4).

For each design, build three prompt configurations from its FULL no-intercept
OLS coefficients:

  baseline  no components active (shared across designs)
  positive  the 3 components with the largest beta_full_ols
  negative  the 3 components with the smallest beta_full_ols

beta_full_ols is used rather than the Lasso support because it is defined for
all 15 components with no selection step, so every design yields a complete
ranking and can always supply three components on each side.

NOTE: these prompts activate 3 components. That is a property of the
validation protocol and is NOT the design cardinality, which is k = 5.

All three are evaluated on M_val = 100 problems from the GSM8K TEST split,
disjoint from the training-split problems used in Phase 3.

Input:  output/analysis/effects_<design>.csv
Output: output/validation/seed_<seed>/validation_summary.csv

Usage:  python scripts/05_validate.py --seed 41
        python scripts/05_validate.py --all-seeds
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from casestudy import OUTPUT_DIR, check_server, load_problems, out_dir, section
from casestudy.llm import CrashGuard
from casestudy.runner import ResumeLog, run_configuration

VAL = section("validation")
ANALYSIS_DIR = OUTPUT_DIR / "analysis"


def top_components(design: str, cardinality: int) -> tuple[list[str], list[str]]:
    """Return (positive, negative) component lists ranked by beta_full_ols."""
    path = ANALYSIS_DIR / f"effects_{design}.csv"
    with open(path) as f:
        rows = [(r["component"], float(r["beta_full_ols"])) for r in csv.DictReader(f)]
    ranked = sorted(rows, key=lambda kv: kv[1], reverse=True)
    return (
        [c for c, _ in ranked[:cardinality]],
        [c for c, _ in ranked[-cardinality:]],
    )


def validate_one_seed(seed: int, designs: list[str] | None = None) -> Path:
    out = out_dir("validation", f"seed_{seed}")
    problems = load_problems(VAL["problems"], seed, VAL["split"])
    cardinality = VAL["prompt_cardinality"]

    available = sorted(f.stem.replace("effects_", "")
                       for f in ANALYSIS_DIR.glob("effects_*.csv"))
    if designs:
        available = [d for d in available if d in designs]
    if not available:
        raise SystemExit(f"No effects_*.csv in {ANALYSIS_DIR}. Run 04_analyze.py first.")

    log = ResumeLog(out / "raw_validation.json")
    guard = CrashGuard()

    # Baseline is shared across designs, so it is evaluated once per seed.
    if "baseline" not in log:
        print(f"--- baseline (seed {seed}) ---")
        log.record("baseline", run_configuration("baseline", [], problems, variant="validation", guard=guard))
    baseline_acc = log.accuracy("baseline")
    print(f"Baseline accuracy: {baseline_acc:.2f}%\n")

    rows = []
    for design in available:
        pos, neg = top_components(design, cardinality)

        for tag, active in (("positive", pos), ("negative", neg)):
            key = f"{design}__{tag}"
            if key not in log:
                print(f"--- {key}: {', '.join(active)} ---")
                log.record(key, run_configuration(key, active, problems, variant="validation", guard=guard))

        pos_acc = log.accuracy(f"{design}__positive")
        neg_acc = log.accuracy(f"{design}__negative")

        rows.append({
            "design": design,
            "seed": seed,
            "baseline_accuracy": f"{baseline_acc:.4f}",
            "positive_accuracy": f"{pos_acc:.4f}",
            "negative_accuracy": f"{neg_acc:.4f}",
            "delta_pos": f"{pos_acc - baseline_acc:.4f}",
            "delta_neg": f"{baseline_acc - neg_acc:.4f}",
            "gap_pos_minus_neg": f"{pos_acc - neg_acc:.4f}",
            "positive_components": "|".join(pos),
            "negative_components": "|".join(neg),
        })

    summary = out / "validation_summary.csv"
    with open(summary, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print(f"Wrote {summary}")
    return summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, help="Single validation seed")
    ap.add_argument("--all-seeds", action="store_true",
                    help="Run every seed in config validation.seeds")
    ap.add_argument("--designs", nargs="*", default=None)
    args = ap.parse_args()

    check_server()

    if args.all_seeds:
        seeds = VAL["seeds"]
    elif args.seed is not None:
        seeds = [args.seed]
    else:
        raise SystemExit("Pass --seed N or --all-seeds")

    for seed in seeds:
        print(f"\n{'=' * 60}\nVALIDATION SEED {seed}\n{'=' * 60}")
        validate_one_seed(seed, args.designs)

    print("\nNext: python scripts/05b_aggregate_seeds.py")


if __name__ == "__main__":
    main()
