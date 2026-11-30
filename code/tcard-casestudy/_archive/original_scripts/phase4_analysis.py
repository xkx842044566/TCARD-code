"""
Phase 4: Analysis — Screening, Effect Estimation, and Interaction Detection
=============================================================================
Parameterization note: Under the TCARD constraint X 1 = k 1, the all-ones
vector lies in the column space of X, so a standard with-intercept OLS
[1 | X] is rank-deficient. We therefore use the following clean
parameterization throughout:

  * Center y:  y_c = y - mean(y)
  * Standardize X columns for LASSO (scale-free penalty)
  * Fit LassoCV with fit_intercept=False on (X_std, y_c)
  * OLS refit (on selected support):  y_c ~ X_selected, no intercept
  * Full OLS (no selection):          y_c ~ X, no intercept

Under balanced TCARD (r_j = nk/p), the no-intercept OLS on centered y
yields coefficients that sum approximately to zero and are interpretable
as "effect relative to the overall mean response". Two screening passes
are fit per design:

  1. Main effects only
  2. Main + two-way interactions (filtered to lambda_ij >= MIN_CONCURRENCE)

Output files (in analysis_output/):
  effects_<design>.csv          — main-effect + beta_full_ols per design
  interactions_<design>.csv     — interaction estimates per design
  all_effects.json              — aggregate main effects across all designs
  all_interactions.json         — aggregate interactions across all designs
  design_comparison.csv         — diagnostics + main + interaction summary
  screening_comparison.csv      — main-effect selection across designs
  interaction_comparison.csv    — interaction selection across designs (if any)
  analysis_report.txt           — full text report

Usage: python phase4_analysis.py
"""

import json
import csv
import numpy as np
from pathlib import Path

try:
    from sklearn.linear_model import LassoCV
    from scipy.stats import t as t_dist
    HAS_SKLEARN = True
except ImportError:
    HAS_SKLEARN = False
    print("WARNING: sklearn/scipy not installed. "
          "Install with: pip install scikit-learn scipy")

# ---------------------------------------------------------------------------
# Paths & constants
# ---------------------------------------------------------------------------

DESIGN_DIR = Path("casestudy_output")
EXPERIMENT_DIR = Path("experiment_output")
OUT_DIR = Path("analysis_output")
OUT_DIR.mkdir(exist_ok=True)

COMP_LABELS = [
    "StepByStep", "ExpertRole", "OneExample", "ReadCarefully", "Verify",
    "Restate", "Units", "Estimate", "DrawTable", "ShowArith",
    "Algebra", "SubProblems", "Concise", "DoubleCheck", "Summary"
]

# Lasso settings
LASSO_THRESHOLD = 0.5      # absolute coefficient threshold for "selected"
LASSO_CV_FOLDS  = 5
LASSO_RANDOM_STATE = 42

# Interaction filtering: drop interaction columns with concurrence < this value.
# Under TCARD with bar lambda ~ 0.71, most pairs have lambda in {0,1,2}.
# A column with only 0 or 1 ones is degenerate or near-degenerate.
MIN_CONCURRENCE = 2


# ---------------------------------------------------------------------------
# Data loaders
# ---------------------------------------------------------------------------

def load_design_matrix(design_name: str) -> np.ndarray:
    fpath = DESIGN_DIR / f"design_{design_name}.csv"
    if not fpath.exists():
        raise FileNotFoundError(f"Design file not found: {fpath}")
    rows = []
    with open(fpath) as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append([int(row[label]) for label in COMP_LABELS])
    return np.array(rows, dtype=float)


def load_response(design_name: str) -> np.ndarray:
    fpath = EXPERIMENT_DIR / f"y_{design_name}.csv"
    if not fpath.exists():
        raise FileNotFoundError(f"Response file not found: {fpath}")
    y = []
    with open(fpath) as f:
        reader = csv.DictReader(f)
        for row in reader:
            y.append(float(row["accuracy"]))
    return np.array(y)


def get_available_designs() -> list[str]:
    """Find designs with both a design CSV and a response vector."""
    design_files = list(DESIGN_DIR.glob("design_*.csv"))
    names = []
    for f in design_files:
        name = f.stem.replace("design_", "")
        if name in ("diagnostics",):
            continue
        if (EXPERIMENT_DIR / f"y_{name}.csv").exists():
            names.append(name)
    return sorted(names)


# ---------------------------------------------------------------------------
# Design diagnostics
# ---------------------------------------------------------------------------

def design_diagnostics(X: np.ndarray) -> dict:
    n, p = X.shape
    k = int(X[0].sum())

    r = X.sum(axis=0)
    r_bar = n * k / p
    Lambda = X.T @ X
    np.fill_diagonal(Lambda, 0)
    upper = Lambda[np.triu_indices(p, k=1)]
    lam_bar = n * k * (k - 1) / (p * (p - 1))

    V1 = float(np.sum((r - r_bar) ** 2))
    V2 = float(np.sum((upper - lam_bar) ** 2))

    return {
        "n": n, "p": p, "k": k,
        "r_bar": r_bar,
        "r_min": int(r.min()),
        "r_max": int(r.max()),
        "V1_rep_imbalance": V1,
        "V2_conc_dispersion": V2,
        "lam_bar": lam_bar,
    }


# ---------------------------------------------------------------------------
# No-intercept LASSO + no-intercept OLS refit (main effects only)
# ---------------------------------------------------------------------------

def _standardize(X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return (X_std, scales). X_std has zero mean and unit sd per column."""
    X_means = X.mean(axis=0)
    X_scales = X.std(axis=0, ddof=0)
    X_scales = np.where(X_scales == 0, 1.0, X_scales)
    X_std = (X - X_means) / X_scales
    return X_std, X_scales


def _r2_centered(y: np.ndarray, y_hat_centered: np.ndarray,
                 y_mean: float) -> float:
    """
    R^2 measured against total variation of y around its mean.
    y_hat_centered is the model's prediction on the CENTERED-y scale
    (i.e., deviation from the mean). Total SS uses the original y.
    """
    ss_res = float(np.sum(((y - y_mean) - y_hat_centered) ** 2))
    ss_tot = float(np.sum((y - y_mean) ** 2))
    return 1 - ss_res / ss_tot if ss_tot > 0 else 0.0


def no_intercept_ols_with_inference(
    X_mat: np.ndarray,
    y_c: np.ndarray,
) -> dict | None:
    """
    Fit y_c = X_mat beta with NO intercept and return classical inference.

    Intended use under TCARD: X_mat is uncentered 0/1 (so rank(X_mat) = p,
    and X' X is invertible even though X 1_p = k 1_n) and y_c is the
    centered response y - mean(y). Under balanced TCARD, beta then sums
    approximately to zero and is interpretable as "effect relative to the
    overall mean run".

    Returns a dict with beta, se, t_stat, p_value, df, sigma. Returns
    None if degrees of freedom is non-positive or X' X is singular.
    """
    n, p = X_mat.shape
    df = n - p
    if df <= 0:
        return None

    try:
        XtX_inv = np.linalg.inv(X_mat.T @ X_mat)
    except np.linalg.LinAlgError:
        return None

    beta = XtX_inv @ (X_mat.T @ y_c)

    residuals = y_c - X_mat @ beta
    rss = float(np.sum(residuals ** 2))
    sigma2 = rss / df
    sigma = float(np.sqrt(max(sigma2, 0.0)))

    cov = sigma2 * XtX_inv
    se = np.sqrt(np.clip(np.diag(cov), 0.0, None))

    t_stat = np.where(se > 0, beta / se, 0.0)
    p_value = 2 * (1 - t_dist.cdf(np.abs(t_stat), df))

    return {
        "beta": beta,
        "se": se,
        "t_stat": t_stat,
        "p_value": p_value,
        "rss": rss,
        "df": int(df),
        "sigma": sigma,
    }


def fit_lasso_screen_main(X: np.ndarray, y: np.ndarray) -> dict:
    """
    Main-effects screening under the no-intercept parameterization.

    Pipeline:
      1. Center y,  standardize X
      2. LassoCV with fit_intercept=False on (X_std, y_centered)
      3. Convert beta back to original-X scale (still on centered y)
      4. OLS refit on selected support (no intercept, raw X, centered y)
         WITH classical inference (SE, t, p)
      5. Full no-intercept OLS on all 15 components WITH inference
         (for Phase 5 ranking and for a full-model significance table)
    """
    n, p = X.shape
    y_mean = float(y.mean())
    y_c = y - y_mean

    X_std, X_scales = _standardize(X)

    # --- LASSO ---
    lasso_cv = LassoCV(
        cv=LASSO_CV_FOLDS,
        random_state=LASSO_RANDOM_STATE,
        max_iter=10000,
        fit_intercept=False,  # centering absorbs the intercept
    )
    lasso_cv.fit(X_std, y_c)

    beta_lasso = lasso_cv.coef_ / X_scales  # effect on centered y
    selected = [j for j in range(p) if abs(beta_lasso[j]) > LASSO_THRESHOLD]

    # --- OLS refit on selected support, no intercept, centered y ---
    beta_ols = np.zeros(p)
    se_ols = np.zeros(p)
    t_ols = np.zeros(p)
    p_ols = np.ones(p)  # non-selected default p=1
    refit_df = 0
    refit_sigma = float("nan")

    if 0 < len(selected) < n:
        X_sel = X[:, selected]
        refit = no_intercept_ols_with_inference(X_sel, y_c)
        if refit is not None:
            beta_ols[selected] = refit["beta"]
            se_ols[selected] = refit["se"]
            t_ols[selected] = refit["t_stat"]
            p_ols[selected] = refit["p_value"]
            refit_df = refit["df"]
            refit_sigma = refit["sigma"]

    y_hat_ols_c = X @ beta_ols
    r_squared = _r2_centered(y, y_hat_ols_c, y_mean)

    # --- Full no-intercept OLS on all 15 components, WITH inference ---
    full = no_intercept_ols_with_inference(X, y_c)
    if full is not None:
        beta_full_ols = full["beta"]
        se_full       = full["se"]
        t_full        = full["t_stat"]
        p_full        = full["p_value"]
        full_df       = full["df"]
        full_sigma    = full["sigma"]
    else:
        beta_full_ols = np.zeros(p)
        se_full = np.zeros(p)
        t_full = np.zeros(p)
        p_full = np.ones(p)
        full_df = 0
        full_sigma = float("nan")

    y_hat_full_c = X @ beta_full_ols
    r_squared_full = _r2_centered(y, y_hat_full_c, y_mean)

    return {
        "selected": selected,
        "selected_labels": [COMP_LABELS[j] for j in selected],
        "beta_lasso":    beta_lasso.tolist(),

        # Lasso support + OLS refit with inference
        "beta_ols":      beta_ols.tolist(),
        "se_ols":        se_ols.tolist(),
        "t_ols":         t_ols.tolist(),
        "p_ols":         p_ols.tolist(),
        "refit_df":      int(refit_df),
        "refit_sigma":   float(refit_sigma),

        # Full no-intercept OLS with inference
        "beta_full_ols": (beta_full_ols.tolist() if isinstance(beta_full_ols, np.ndarray)
                          else beta_full_ols),
        "se_full_ols":   se_full.tolist() if isinstance(se_full, np.ndarray) else se_full,
        "t_full_ols":    t_full.tolist() if isinstance(t_full, np.ndarray) else t_full,
        "p_full_ols":    p_full.tolist() if isinstance(p_full, np.ndarray) else p_full,
        "full_df":       int(full_df),
        "full_sigma":    float(full_sigma),

        "r_squared":      float(r_squared),
        "r_squared_full": float(r_squared_full),
        "lambda_best":    float(lasso_cv.alpha_),
        "y_mean":         y_mean,
    }


# ---------------------------------------------------------------------------
# No-intercept LASSO + refit for main + two-way interactions
# ---------------------------------------------------------------------------

def fit_lasso_screen_interactions(
    X: np.ndarray,
    y: np.ndarray,
    min_concurrence: int = MIN_CONCURRENCE,
) -> dict:
    """
    Fit LASSO with main effects + filtered two-way interactions, using
    the same no-intercept / centered-y parameterization as main screening.
    """
    n, p = X.shape
    y_mean = float(y.mean())
    y_c = y - y_mean

    # Build interaction columns (and track which pairs are kept)
    int_pairs = []
    int_concurrence = []
    int_cols = []
    for i in range(p):
        for j in range(i + 1, p):
            col = X[:, i] * X[:, j]
            lam_ij = int(col.sum())
            if lam_ij >= min_concurrence:
                int_pairs.append((i, j))
                int_concurrence.append(lam_ij)
                int_cols.append(col)

    n_int_estimable = len(int_pairs)
    n_int_total = p * (p - 1) // 2

    if n_int_estimable > 0:
        X_int = np.column_stack(int_cols)
        X_full = np.column_stack([X, X_int])
    else:
        X_full = X.copy()

    n_terms = X_full.shape[1]
    X_full_std, X_full_scales = _standardize(X_full)

    # --- LASSO, no intercept ---
    lasso_cv = LassoCV(
        cv=LASSO_CV_FOLDS,
        random_state=LASSO_RANDOM_STATE,
        max_iter=20000,
        fit_intercept=False,
    )
    lasso_cv.fit(X_full_std, y_c)

    beta_lasso = lasso_cv.coef_ / X_full_scales

    selected_all = [j for j in range(n_terms)
                    if abs(beta_lasso[j]) > LASSO_THRESHOLD]

    # --- OLS refit, no intercept ---
    beta_ols = np.zeros(n_terms)
    if 0 < len(selected_all) < n:
        X_sel = X_full[:, selected_all]
        coef, _, _, _ = np.linalg.lstsq(X_sel, y_c, rcond=None)
        beta_ols[selected_all] = coef

    y_hat_c = X_full @ beta_ols
    r_squared = _r2_centered(y, y_hat_c, y_mean)

    # Split selected into main and interaction
    selected_main_idx = [j for j in selected_all if j < p]
    selected_main_labels = [COMP_LABELS[j] for j in selected_main_idx]

    selected_interactions = []
    for full_idx in selected_all:
        if full_idx < p:
            continue
        int_idx = full_idx - p
        i, j = int_pairs[int_idx]
        selected_interactions.append({
            "i": i, "j": j,
            "label_i": COMP_LABELS[i],
            "label_j": COMP_LABELS[j],
            "label": f"{COMP_LABELS[i]}:{COMP_LABELS[j]}",
            "concurrence": int_concurrence[int_idx],
            "beta_lasso": float(beta_lasso[full_idx]),
            "beta_ols":   float(beta_ols[full_idx]),
        })

    all_interactions = []
    for k_idx, (i, j) in enumerate(int_pairs):
        full_idx = p + k_idx
        all_interactions.append({
            "i": i, "j": j,
            "label_i": COMP_LABELS[i],
            "label_j": COMP_LABELS[j],
            "label": f"{COMP_LABELS[i]}:{COMP_LABELS[j]}",
            "concurrence": int_concurrence[k_idx],
            "beta_lasso": float(beta_lasso[full_idx]),
            "beta_ols":   float(beta_ols[full_idx]),
            "selected":   full_idx in selected_all,
        })

    return {
        "n_int_total":     n_int_total,
        "n_int_estimable": n_int_estimable,
        "n_main_selected": len(selected_main_idx),
        "n_int_selected":  len(selected_interactions),
        "selected_main_idx":     selected_main_idx,
        "selected_main_labels":  selected_main_labels,
        "selected_interactions": selected_interactions,
        "all_interactions":      all_interactions,
        "r_squared": float(r_squared),
        "lambda_best": float(lasso_cv.alpha_),
        "y_mean": y_mean,
    }


# ---------------------------------------------------------------------------
# Per-design save helpers
# ---------------------------------------------------------------------------

def save_main_effects_csv(design_name: str, main_res: dict):
    """
    Write per-component CSV with all coefficients, standard errors,
    t-statistics, and p-values.

    Columns:
      beta_lasso          Lasso coef (on centered y, original-X scale)
      beta_ols            OLS refit on Lasso-selected support (0 if not selected)
      se_ols              Standard error of beta_ols (0 if not selected)
      t_ols               t-statistic of beta_ols (0 if not selected)
      p_ols               p-value of beta_ols (1 if not selected)
      beta_full_ols       Full no-intercept OLS on all 15 components
      se_full_ols         SE of beta_full_ols
      t_full_ols          t-statistic
      p_full_ols          p-value
      selected            1 if in Lasso support, 0 otherwise
    """
    fpath = OUT_DIR / f"effects_{design_name}.csv"
    with open(fpath, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "component",
            "beta_lasso",
            "beta_ols", "se_ols", "t_ols", "p_ols",
            "beta_full_ols", "se_full_ols", "t_full_ols", "p_full_ols",
            "selected",
        ])
        for j in range(len(COMP_LABELS)):
            writer.writerow([
                COMP_LABELS[j],
                f"{main_res['beta_lasso'][j]:.4f}",
                f"{main_res['beta_ols'][j]:.4f}",
                f"{main_res['se_ols'][j]:.4f}",
                f"{main_res['t_ols'][j]:.4f}",
                f"{main_res['p_ols'][j]:.6f}",
                f"{main_res['beta_full_ols'][j]:.4f}",
                f"{main_res['se_full_ols'][j]:.4f}",
                f"{main_res['t_full_ols'][j]:.4f}",
                f"{main_res['p_full_ols'][j]:.6f}",
                1 if j in main_res["selected"] else 0,
            ])


def save_interactions_csv(design_name: str, int_res: dict):
    fpath = OUT_DIR / f"interactions_{design_name}.csv"
    with open(fpath, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["pair", "label_i", "label_j", "concurrence",
                         "beta_lasso", "beta_ols", "selected"])
        for rec in int_res["all_interactions"]:
            writer.writerow([
                rec["label"],
                rec["label_i"],
                rec["label_j"],
                rec["concurrence"],
                f"{rec['beta_lasso']:.4f}",
                f"{rec['beta_ols']:.4f}",
                1 if rec["selected"] else 0,
            ])


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    print("=" * 70)
    print("PHASE 4: NO-INTERCEPT SCREENING + INTERACTION ANALYSIS")
    print("=" * 70)

    if not HAS_SKLEARN:
        print("\nERROR: scikit-learn is required. pip install scikit-learn")
        return

    design_names = get_available_designs()
    if not design_names:
        print(f"\nNo designs found. Need design_*.csv in {DESIGN_DIR}/ "
              f"and y_*.csv in {EXPERIMENT_DIR}/")
        return

    print(f"\nFound {len(design_names)} completed designs: {design_names}")
    print(f"Parameterization: y centered, X standardized (LASSO), "
          f"no intercept, OLS refit on uncentered X.")

    all_main = {}
    all_int  = {}
    all_diag = {}
    report_lines = []

    def rpt(line="", end="\n"):
        report_lines.append(line)
        print(line, end=end)

    rpt(f"\n{'='*70}")
    rpt("PER-DESIGN RESULTS")
    rpt(f"{'='*70}")

    for design_name in design_names:
        rpt(f"\n{'-'*60}")
        rpt(f"DESIGN: {design_name}")
        rpt(f"{'-'*60}")

        X = load_design_matrix(design_name)
        y = load_response(design_name)
        n, p = X.shape

        diag = design_diagnostics(X)
        all_diag[design_name] = diag
        rpt(f"\n  Design: n={diag['n']}, p={diag['p']}, k={diag['k']}")
        rpt(f"  Replications: min={diag['r_min']}, max={diag['r_max']}, "
            f"target={diag['r_bar']:.1f}")
        rpt(f"  V1 (rep imbalance):    {diag['V1_rep_imbalance']:.4f}")
        rpt(f"  V2 (conc dispersion):  {diag['V2_conc_dispersion']:.4f}")
        rpt(f"\n  Response y (accuracy %):")
        rpt(f"    mean={np.mean(y):.2f}, sd={np.std(y):.2f}, "
            f"min={np.min(y):.1f}, max={np.max(y):.1f}")

        # ----- Main effects screening -----
        rpt(f"\n  Lasso screening (main effects, no intercept, centered y):")
        main_res = fit_lasso_screen_main(X, y)
        rpt(f"    Lambda (CV):        {main_res['lambda_best']:.4f}")
        rpt(f"    R^2 (Lasso+refit):  {main_res['r_squared']:.4f}   "
            f"(refit df = {main_res['refit_df']})")
        rpt(f"    R^2 (full OLS):     {main_res['r_squared_full']:.4f}   "
            f"(full df = {main_res['full_df']})")
        rpt(f"    Selected:           {main_res['selected_labels']}")

        # Significance stars helper (used in report only)
        def _stars(pv: float) -> str:
            if pv < 0.001: return "***"
            if pv < 0.01:  return "** "
            if pv < 0.05:  return "*  "
            if pv < 0.10:  return ".  "
            return "   "

        rpt(f"\n  {'Component':<15} "
            f"{'b_Lasso':>9} "
            f"{'b_refit':>9} {'SE':>7} {'p_ref':>7} "
            f"{'b_full':>9} {'SE':>7} {'p_full':>7}")
        rpt(f"  {'-'*78}")
        for j in range(p):
            sel_mark = "*" if j in main_res["selected"] else " "
            rpt(f"  {COMP_LABELS[j]:<15}{sel_mark}"
                f"{main_res['beta_lasso'][j]:>8.3f} "
                f"{main_res['beta_ols'][j]:>9.3f} "
                f"{main_res['se_ols'][j]:>7.3f} "
                f"{main_res['p_ols'][j]:>7.4f} "
                f"{main_res['beta_full_ols'][j]:>9.3f} "
                f"{main_res['se_full_ols'][j]:>7.3f} "
                f"{main_res['p_full_ols'][j]:>7.4f} "
                f"{_stars(main_res['p_full_ols'][j])}")

        # Sanity check: betas should approximately sum to 0 under balanced TCARD
        beta_full_sum = sum(main_res["beta_full_ols"])
        rpt(f"\n  sum(beta_full_ols) = {beta_full_sum:+.4f}  "
            f"(should be near 0 for balanced designs)")

        # Count significant components at alpha = 0.05
        n_sig_refit = sum(1 for j in main_res["selected"]
                          if main_res["p_ols"][j] < 0.05)
        n_sig_full = sum(1 for p_val in main_res["p_full_ols"] if p_val < 0.05)
        rpt(f"  Significant at alpha=0.05:  refit={n_sig_refit}/{len(main_res['selected'])}, "
            f"full OLS={n_sig_full}/{p}")

        all_main[design_name] = {
            "labels":         COMP_LABELS,
            "beta_lasso":     main_res["beta_lasso"],
            "beta_ols":       main_res["beta_ols"],
            "se_ols":         main_res["se_ols"],
            "t_ols":          main_res["t_ols"],
            "p_ols":          main_res["p_ols"],
            "beta_full_ols":  main_res["beta_full_ols"],
            "se_full_ols":    main_res["se_full_ols"],
            "t_full_ols":     main_res["t_full_ols"],
            "p_full_ols":     main_res["p_full_ols"],
            "selected":       main_res["selected"],
            "r_squared":      main_res["r_squared"],
            "r_squared_full": main_res["r_squared_full"],
            "refit_df":       main_res["refit_df"],
            "full_df":        main_res["full_df"],
            "y_mean":         main_res["y_mean"],
        }
        save_main_effects_csv(design_name, main_res)

        # ----- Interaction screening -----
        rpt(f"\n  Lasso screening with two-way interactions:")
        int_res = fit_lasso_screen_interactions(X, y,
                                                 min_concurrence=MIN_CONCURRENCE)
        rpt(f"    Estimable interactions: "
            f"{int_res['n_int_estimable']}/{int_res['n_int_total']} "
            f"(lambda_ij >= {MIN_CONCURRENCE})")
        rpt(f"    Lambda (CV):            {int_res['lambda_best']:.4f}")
        rpt(f"    R^2:                    {int_res['r_squared']:.4f}")
        rpt(f"    Main effects selected:  {int_res['n_main_selected']}  "
            f"{int_res['selected_main_labels']}")
        rpt(f"    Interactions selected:  {int_res['n_int_selected']}")

        if int_res["selected_interactions"]:
            rpt(f"\n    {'Interaction':<35} {'Conc':>6} "
                f"{'b_Lasso':>10} {'b_OLS':>10}")
            rpt(f"    {'-'*65}")
            for rec in int_res["selected_interactions"]:
                rpt(f"    {rec['label']:<35} {rec['concurrence']:>6} "
                    f"{rec['beta_lasso']:>10.3f} {rec['beta_ols']:>10.3f}")

        all_int[design_name] = {
            "n_int_total":      int_res["n_int_total"],
            "n_int_estimable":  int_res["n_int_estimable"],
            "n_int_selected":   int_res["n_int_selected"],
            "r_squared":        int_res["r_squared"],
            "selected_interactions": int_res["selected_interactions"],
            "all_interactions":      int_res["all_interactions"],
        }
        save_interactions_csv(design_name, int_res)

    # =====================================================================
    # Cross-design comparison
    # =====================================================================

    rpt(f"\n\n{'='*70}")
    rpt("CROSS-DESIGN COMPARISON")
    rpt(f"{'='*70}")

    rpt(f"\n{'Design':<20} {'V1':>8} {'V2':>8} {'#Main':>6} {'R2(M)':>7} "
        f"{'R2(full)':>9} {'#Int.est':>9} {'#Int.sel':>9} {'R2(M+I)':>9}")
    rpt("-" * 94)
    for name in design_names:
        d = all_diag[name]
        m = all_main[name]
        i = all_int[name]
        rpt(f"{name:<20} {d['V1_rep_imbalance']:>8.2f} "
            f"{d['V2_conc_dispersion']:>8.2f} {len(m['selected']):>6} "
            f"{m['r_squared']:>7.3f} {m['r_squared_full']:>9.3f} "
            f"{i['n_int_estimable']:>9} "
            f"{i['n_int_selected']:>9} {i['r_squared']:>9.3f}")

    # Interaction selection consistency
    int_selection_count = {}
    for name in design_names:
        for rec in all_int[name]["selected_interactions"]:
            key = rec["label"]
            int_selection_count[key] = int_selection_count.get(key, 0) + 1

    if int_selection_count:
        rpt(f"\nInteraction selection consistency:")
        for label, count in sorted(int_selection_count.items(),
                                    key=lambda x: -x[1]):
            rpt(f"  {label:<35} selected by {count}/{len(design_names)} designs")
    else:
        rpt(f"\nNo two-way interactions selected by any design.")

    # =====================================================================
    # Save aggregate outputs
    # =====================================================================

    with open(OUT_DIR / "all_effects.json", "w") as f:
        json.dump(all_main, f, indent=2)

    with open(OUT_DIR / "all_interactions.json", "w") as f:
        json.dump(all_int, f, indent=2)

    # design_comparison.csv  — adds R_squared_full column
    with open(OUT_DIR / "design_comparison.csv", "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([
            "design", "V1", "V2", "r_min", "r_max",
            "mean_accuracy",
            "R_squared", "R_squared_full", "n_selected",
            "n_int_estimable", "n_int_selected", "R_squared_with_int",
        ])
        for name in design_names:
            d = all_diag[name]
            m = all_main[name]
            i = all_int[name]
            y = load_response(name)
            writer.writerow([
                name,
                f"{d['V1_rep_imbalance']:.4f}",
                f"{d['V2_conc_dispersion']:.4f}",
                d["r_min"], d["r_max"],
                f"{np.mean(y):.2f}",
                f"{m['r_squared']:.4f}",
                f"{m['r_squared_full']:.4f}",
                len(m["selected"]),
                i["n_int_estimable"],
                i["n_int_selected"],
                f"{i['r_squared']:.4f}",
            ])

    # screening_comparison.csv (main effects)
    with open(OUT_DIR / "screening_comparison.csv", "w", newline="") as f:
        writer = csv.writer(f)
        header = (["component"]
                  + [f"{name}_selected" for name in design_names]
                  + [f"{name}_beta_ols" for name in design_names]
                  + [f"{name}_beta_full_ols" for name in design_names])
        writer.writerow(header)
        for j in range(len(COMP_LABELS)):
            row = [COMP_LABELS[j]]
            row += [1 if j in all_main[name]["selected"] else 0
                    for name in design_names]
            row += [f"{all_main[name]['beta_ols'][j]:.4f}"
                    for name in design_names]
            row += [f"{all_main[name]['beta_full_ols'][j]:.4f}"
                    for name in design_names]
            writer.writerow(row)

    if int_selection_count:
        all_int_labels = sorted(int_selection_count.keys())
        with open(OUT_DIR / "interaction_comparison.csv", "w", newline="") as f:
            writer = csv.writer(f)
            header = (["interaction"]
                      + [f"{name}_selected" for name in design_names]
                      + [f"{name}_beta" for name in design_names])
            writer.writerow(header)
            for lab in all_int_labels:
                row = [lab]
                for name in design_names:
                    sel = any(rec["label"] == lab
                              for rec in all_int[name]["selected_interactions"])
                    row.append(1 if sel else 0)
                for name in design_names:
                    beta = 0.0
                    for rec in all_int[name]["selected_interactions"]:
                        if rec["label"] == lab:
                            beta = rec["beta_ols"]
                            break
                    row.append(f"{beta:.4f}")
                writer.writerow(row)

    with open(OUT_DIR / "analysis_report.txt", "w") as f:
        f.write("\n".join(report_lines))

    rpt(f"\n\nAll outputs saved to {OUT_DIR}/")
    rpt(f"  effects_<design>.csv         — main-effect estimates (+ full OLS)")
    rpt(f"  interactions_<design>.csv    — interaction estimates")
    rpt(f"  all_effects.json             — aggregate main effects")
    rpt(f"  all_interactions.json        — aggregate interactions")
    rpt(f"  design_comparison.csv        — diagnostics + screening summary")
    rpt(f"  screening_comparison.csv     — main-effect selection")
    if int_selection_count:
        rpt(f"  interaction_comparison.csv   — interaction selection")
    rpt(f"  analysis_report.txt          — full text report")


if __name__ == "__main__":
    main()