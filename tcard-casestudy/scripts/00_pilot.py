#!/usr/bin/env python3
"""
Phase 0: one-at-a-time pilot (Section 6.2).

One baseline run plus 15 singleton runs on M_0 problems from the GSM8K
training split. Supplies D_hat and sigma_hat to the w1 tuning in Phase 1.
Uses no data from the main screening experiment.

Output: output/pilot/
  pilot_results.json      per-problem correctness for every configuration
  pilot_summary.csv       per-component effect estimates
  pilot_calibration.json  q_hat, D_hat, sigma_hat, SNR  -> read by 01_tune_w1.R
  problems.json           the exact problem set used

Usage:  python scripts/00_pilot.py
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from casestudy import LABELS, check_server, load_problems, out_dir, section
from casestudy.runner import ResumeLog, run_configuration

PILOT = section("pilot")
OUT = out_dir("pilot")


def main() -> dict:
    print("=" * 70)
    print("PHASE 0: PILOT STUDY")
    print("=" * 70)

    check_server()

    problems = load_problems(PILOT["problems"], PILOT["seed"], PILOT["split"])
    (OUT / "problems.json").write_text(json.dumps(problems, indent=2))

    log = ResumeLog(OUT / "pilot_results.json")

    # --- Baseline ---
    baseline_accs = []
    for rep in range(PILOT["baseline_repeats"]):
        key = f"baseline_rep{rep + 1}"
        if key not in log:
            log.record(key, run_configuration(key, [], problems, variant="pilot"))
        baseline_accs.append(log.accuracy(key))

    baseline_mean = sum(baseline_accs) / len(baseline_accs)
    baseline_std = (
        (sum((a - baseline_mean) ** 2 for a in baseline_accs) / (len(baseline_accs) - 1)) ** 0.5
        if len(baseline_accs) > 1 else 0.0
    )
    print(f"\nBaseline: {baseline_mean:.2f}% +/- {baseline_std:.2f}%\n")

    # --- Singletons ---
    for idx, label in enumerate(LABELS, start=1):
        key = f"singleton_{label}"
        if key in log:
            continue
        print(f"--- {key}  [{idx}/{len(LABELS)}] ---")
        log.record(key, run_configuration(key, [label], problems, variant="pilot"))

    # --- Effects ---
    effects = {}
    for label in LABELS:
        acc = log.accuracy(f"singleton_{label}")
        delta = acc - baseline_mean
        effects[label] = {
            "label": label,
            "singleton_accuracy": acc,
            "delta": delta,
            "abs_delta": abs(delta),
        }

    threshold = PILOT["effect_threshold"]
    active = [e for e in effects.values() if e["abs_delta"] > threshold]
    abs_deltas = [e["abs_delta"] for e in active]

    q_hat = len(active)
    D_hat = sum(abs_deltas) / len(abs_deltas) if abs_deltas else 0.0
    sigma_hat = baseline_std if baseline_std > 0 else max(
        (sum(e["abs_delta"] for e in effects.values() if e["abs_delta"] <= threshold)
         / max(1, len(effects) - q_hat)),
        0.1,
    )
    snr_hat = D_hat / sigma_hat if sigma_hat > 0 else float("inf")

    print("=" * 55)
    print("CALIBRATION FOR PHASE 1")
    print("=" * 55)
    print(f"  q_hat     = {q_hat}")
    print(f"  D_hat     = {D_hat:.2f}%")
    print(f"  sigma_hat = {sigma_hat:.2f}%")
    print(f"  SNR       = {snr_hat:.2f}")

    with open(OUT / "pilot_summary.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["component", "singleton_accuracy", "delta", "abs_delta", "active"])
        for label in LABELS:
            e = effects[label]
            w.writerow([label, f"{e['singleton_accuracy']:.2f}", f"{e['delta']:.2f}",
                        f"{e['abs_delta']:.2f}", int(e["abs_delta"] > threshold)])

    calibration = {
        "baseline_mean": baseline_mean,
        "baseline_std": baseline_std,
        "q_hat": q_hat,
        "D_hat": D_hat,
        "sigma_hat": sigma_hat,
        "snr_hat": snr_hat,
        "effect_threshold": threshold,
        "effects": effects,
        "active_components": [e["label"] for e in active],
        "n_problems": len(problems),
        "seed": PILOT["seed"],
        "split": PILOT["split"],
    }
    (OUT / "pilot_calibration.json").write_text(json.dumps(calibration, indent=2))

    print(f"\nWrote {OUT}/")
    print("Next: Rscript scripts/01_tune_w1.R")
    return calibration


if __name__ == "__main__":
    main()
