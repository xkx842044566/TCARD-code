#!/usr/bin/env python3
"""
Phase 5b: aggregate validation across seeds.

This step existed only as an untracked notebook cell (LLM_TCARD.ipynb, cell 7).
The committed phase5_multiseed.py aggregated only gap_pos_minus_neg and never
wrote pos_mean, neg_mean, or their standard errors, which are exactly the
columns the validation figure reads. As a result the published figure could
not be regenerated from the scripts alone. That is fixed here.

Delta_+ = positive prompt accuracy - baseline accuracy   (design's positive
          picks genuinely help when this is > 0)
Delta_- = baseline accuracy - negative prompt accuracy   (design's negative
          picks genuinely hurt when this is > 0)

Both computed per seed, then averaged across seeds with the standard error
over seeds.

Input:  output/validation/seed_*/validation_summary.csv
Output: output/validation/validation_multiseed_summary.csv
        output/validation/validation_per_seed.csv

Usage:  python scripts/05b_aggregate_seeds.py
"""

from __future__ import annotations

import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from casestudy import OUTPUT_DIR, section

VAL_DIR = OUTPUT_DIR / "validation"
EXPECTED_SEEDS = section("validation")["seeds"]


def stats(values: list[float]) -> dict:
    arr = np.asarray(values, dtype=float)
    n = arr.size
    sd = float(arr.std(ddof=1)) if n > 1 else 0.0
    return {
        "mean": float(arr.mean()),
        "sd": sd,
        "se": sd / np.sqrt(n) if n > 1 else 0.0,
        "min": float(arr.min()),
        "max": float(arr.max()),
    }


def main() -> None:
    seed_dirs = sorted(VAL_DIR.glob("seed_*"))
    if not seed_dirs:
        raise SystemExit(f"No seed directories in {VAL_DIR}. Run 05_validate.py first.")

    per_seed: list[dict] = []
    seeds_found: list[int] = []

    for d in seed_dirs:
        summary = d / "validation_summary.csv"
        if not summary.exists():
            print(f"  skipping {d.name} (no summary)")
            continue
        seed = int(d.name.split("_", 1)[1])
        seeds_found.append(seed)
        with open(summary) as f:
            per_seed.extend(dict(row) for row in csv.DictReader(f))
        print(f"  loaded {d.name}")

    missing = sorted(set(EXPECTED_SEEDS) - set(seeds_found))
    if missing:
        print(f"\nWARNING: config lists {len(EXPECTED_SEEDS)} seeds; missing {missing}")
    print(f"\nAggregating {len(seeds_found)} seeds across "
          f"{len(set(r['design'] for r in per_seed))} designs\n")

    by_design: dict[str, dict[str, list[float]]] = defaultdict(
        lambda: {"baseline": [], "pos": [], "neg": [], "d_pos": [], "d_neg": [], "gap": []}
    )
    for row in per_seed:
        d = by_design[row["design"]]
        d["baseline"].append(float(row["baseline_accuracy"]))
        d["pos"].append(float(row["positive_accuracy"]))
        d["neg"].append(float(row["negative_accuracy"]))
        d["d_pos"].append(float(row["delta_pos"]))
        d["d_neg"].append(float(row["delta_neg"]))
        d["gap"].append(float(row["gap_pos_minus_neg"]))

    agg = []
    for design, v in by_design.items():
        row = {"design": design, "n_seeds": len(v["gap"])}
        for prefix, key in (("baseline", "baseline"), ("pos", "pos"), ("neg", "neg"),
                            ("delta_pos", "d_pos"), ("delta_neg", "d_neg"), ("gap", "gap")):
            s = stats(v[key])
            row[f"{prefix}_mean"] = round(s["mean"], 4)
            row[f"{prefix}_sd"] = round(s["sd"], 4)
            row[f"{prefix}_se"] = round(s["se"], 4)
            row[f"{prefix}_min"] = round(s["min"], 4)
            row[f"{prefix}_max"] = round(s["max"], 4)
        agg.append(row)

    agg.sort(key=lambda r: r["delta_pos_mean"], reverse=True)

    out = VAL_DIR / "validation_multiseed_summary.csv"
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(agg[0].keys()))
        w.writeheader()
        w.writerows(agg)

    per_seed_out = VAL_DIR / "validation_per_seed.csv"
    with open(per_seed_out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(per_seed[0].keys()))
        w.writeheader()
        w.writerows(per_seed)

    print(f"{'design':<22}{'Delta_+':>16}{'Delta_-':>16}")
    for r in agg:
        print(f"{r['design']:<22}"
              f"{r['delta_pos_mean']:>+9.2f}+/-{r['delta_pos_se']:<5.2f}"
              f"{r['delta_neg_mean']:>+9.2f}+/-{r['delta_neg_se']:<5.2f}")

    print(f"\nWrote {out}")
    print("Next: python scripts/06_make_figures.py")


if __name__ == "__main__":
    main()
