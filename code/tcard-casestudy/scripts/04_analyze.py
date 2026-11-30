#!/usr/bin/env python3
"""
Phase 4: design diagnostics and screening analysis (Section 6.3).

Per design: V1, V2, the Lasso + OLS refit (Model A), the full no-intercept
OLS on all p components (Model B), and the SE ratios reported in Table 2.

Input:  output/designs/design_*.csv, output/screening/y_*.csv
Output: output/analysis/
  effects_<design>.csv     per-component coefficients, SEs, t, p, selection
  design_comparison.csv    one row per design, the Table 2 source
  analysis_report.txt

Usage:  python scripts/04_analyze.py
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from casestudy import LABELS, OUTPUT_DIR, out_dir
from casestudy.designs import design_name, is_design_file, load_design_matrix
from casestudy.analysis import design_diagnostics, fit_screening, se_ratio

DESIGN_DIR = OUTPUT_DIR / "designs"
SCREEN_DIR = OUTPUT_DIR / "screening"
OUT = out_dir("analysis")


def available_designs() -> list[str]:
    """Designs that have both a design matrix and a response vector."""
    names = []
    for f in sorted(DESIGN_DIR.glob("design_*.csv")):
        if not is_design_file(f):
            continue
        name = design_name(f)
        if (SCREEN_DIR / f"y_{name}.csv").exists():
            names.append(name)
    return names


def load_design(name: str) -> np.ndarray:
    return load_design_matrix(DESIGN_DIR / f"design_{name}.csv")


def load_response(name: str) -> np.ndarray:
    with open(SCREEN_DIR / f"y_{name}.csv") as f:
        return np.array([float(row["accuracy"]) for row in csv.DictReader(f)])


def main() -> None:
    names = available_designs()
    if not names:
        raise SystemExit(f"No matched design/response pairs in {DESIGN_DIR} and {SCREEN_DIR}.")

    lines: list[str] = []
    comparison: list[dict] = []

    def rpt(s: str = "") -> None:
        print(s)
        lines.append(s)

    for name in names:
        X = load_design(name)
        y = load_response(name)

        diag = design_diagnostics(X)
        fit = fit_screening(X, y)

        se_refit = se_ratio(fit["se_ols"], mask=fit["selected"])
        se_full = se_ratio(fit["se_full_ols"])
        n_sig = sum(1 for pv in fit["p_full_ols"] if pv < 0.05)
        overlap = sum(1 for j in fit["selected"] if fit["p_full_ols"][j] < 0.05)

        rpt(f"===== {name} =====")
        rpt(f"  V1 = {diag['V1_rep_imbalance']:.2f}   V2 = {diag['V2_conc_dispersion']:.2f}"
            f"   (r_bar = {diag['r_bar']:.3g}, lambda_bar = {diag['lam_bar']:.3g})")
        rpt(f"  Model A: R2 = {fit['r_squared']:.2f}, #Sel = {len(fit['selected'])}, "
            f"SE ratio = {se_refit:.2f}")
        rpt(f"  Model B: R2 = {fit['r_squared_full']:.2f}, #p<0.05 = {n_sig}, "
            f"SE ratio = {se_full:.2f}, #Overlap = {overlap}")
        rpt(f"  Selected: {', '.join(fit['selected_labels']) or '(none)'}")
        rpt()

        with open(OUT / f"effects_{name}.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["component", "beta_lasso", "beta_ols", "se_ols", "t_ols", "p_ols",
                        "selected", "beta_full_ols", "se_full_ols", "t_full_ols", "p_full_ols"])
            for j, label in enumerate(LABELS):
                w.writerow([
                    label,
                    f"{fit['beta_lasso'][j]:.6f}", f"{fit['beta_ols'][j]:.6f}",
                    f"{fit['se_ols'][j]:.6f}", f"{fit['t_ols'][j]:.4f}",
                    f"{fit['p_ols'][j]:.6f}", int(j in fit["selected"]),
                    f"{fit['beta_full_ols'][j]:.6f}", f"{fit['se_full_ols'][j]:.6f}",
                    f"{fit['t_full_ols'][j]:.4f}", f"{fit['p_full_ols'][j]:.6f}",
                ])

        comparison.append({
            "design": name,
            "V1": diag["V1_rep_imbalance"],
            "V2": diag["V2_conc_dispersion"],
            "r_min": diag["r_min"], "r_max": diag["r_max"],
            "R2_refit": fit["r_squared"], "se_ratio_refit": se_refit,
            "n_selected": len(fit["selected"]),
            "R2_full": fit["r_squared_full"], "se_ratio_full": se_full,
            "n_sig_full": n_sig, "n_overlap": overlap,
            "lambda_best": fit["lambda_best"],
            "lasso_threshold": fit["lasso_threshold"],
        })

        (OUT / f"fit_{name}.json").write_text(json.dumps(fit, indent=2))

    with open(OUT / "design_comparison.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(comparison[0].keys()))
        w.writeheader()
        w.writerows(comparison)

    (OUT / "analysis_report.txt").write_text("\n".join(lines))
    print(f"Wrote {OUT}/")
    print("Next: python scripts/05_validate.py")


if __name__ == "__main__":
    main()
