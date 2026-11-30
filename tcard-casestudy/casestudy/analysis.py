"""
Design diagnostics and screening models (Phase 4).

Two parallel analyses are fit to every design, both on the centered response
y_c = y - mean(y) with the uncentered 0/1 design matrix X and no intercept
column. Under the TCARD constraint X 1_p = k 1_n the all-ones vector lies in
the column space of X, so y_c = X beta + eps is identified and beta sums to
approximately zero under balanced replication.

  Model A  cross-validated Lasso, then OLS refit on the selected support
  Model B  full no-intercept OLS on all p components (n - p residual df)

Model A gives parsimony and supplies the coefficient ranking used to build the
validation prompts. Model B gives selection-bias-free t-tests.

The interaction-screening path from the original phase4_analysis.py has been
removed: it fed only Table 4, which is not used in the submitted paper.
"""

from __future__ import annotations

import numpy as np
from scipy.stats import t as t_dist
from sklearn.linear_model import LassoCV

from .components import LABELS
from .config import section

_A = section("analysis")


def design_diagnostics(X: np.ndarray) -> dict:
    """
    Replication imbalance V1 and pairwise concurrence dispersion V2.

    V1 = sum_j (r_j - r_bar)^2       with r_bar     = n k / p
    V2 = sum_{i<j} (lam_ij - lam_bar)^2  with lam_bar = n k (k-1) / [p (p-1)]

    k is read off the design matrix rather than the config, then cross-checked,
    so a mismatched CSV fails loudly instead of producing plausible-looking
    diagnostics against the wrong reference values.
    """
    n, p = X.shape
    row_sums = X.sum(axis=1)
    if len(set(row_sums.tolist())) != 1:
        raise ValueError(f"Design violates the cardinality constraint: row sums {sorted(set(row_sums.tolist()))}")
    k = int(row_sums[0])

    cfg = section("design")
    if (n, p, k) != (cfg["n"], cfg["p"], cfg["k"]):
        raise ValueError(
            f"Design is (n,p,k)=({n},{p},{k}) but config says "
            f"({cfg['n']},{cfg['p']},{cfg['k']}). Fix one of them before proceeding."
        )

    r = X.sum(axis=0)
    r_bar = n * k / p

    Lambda = X.T @ X
    np.fill_diagonal(Lambda, 0)
    upper = Lambda[np.triu_indices(p, k=1)]
    lam_bar = n * k * (k - 1) / (p * (p - 1))

    return {
        "n": n, "p": p, "k": k,
        "r_bar": r_bar,
        "r_min": int(r.min()),
        "r_max": int(r.max()),
        "V1_rep_imbalance": float(np.sum((r - r_bar) ** 2)),
        "V2_conc_dispersion": float(np.sum((upper - lam_bar) ** 2)),
        "lam_bar": lam_bar,
    }


def _standardize(X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    X_means = X.mean(axis=0)
    X_scales = X.std(axis=0)
    X_scales[X_scales == 0] = 1.0
    return (X - X_means) / X_scales, X_scales


def _r2_centered(y: np.ndarray, y_hat_centered: np.ndarray, y_mean: float) -> float:
    ss_res = float(np.sum(((y - y_mean) - y_hat_centered) ** 2))
    ss_tot = float(np.sum((y - y_mean) ** 2))
    return 1 - ss_res / ss_tot if ss_tot > 0 else 0.0


def no_intercept_ols(X_mat: np.ndarray, y_c: np.ndarray) -> dict | None:
    """
    Fit y_c = X_mat beta with no intercept, returning classical inference.
    Returns None when df <= 0 or X'X is singular.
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

    se = np.sqrt(np.clip(np.diag(sigma2 * XtX_inv), 0.0, None))
    t_stat = np.where(se > 0, beta / se, 0.0)

    return {
        "beta": beta,
        "se": se,
        "t_stat": t_stat,
        "p_value": 2 * (1 - t_dist.cdf(np.abs(t_stat), df)),
        "rss": rss,
        "df": int(df),
        "sigma": float(np.sqrt(max(sigma2, 0.0))),
    }


def fit_screening(X: np.ndarray, y: np.ndarray) -> dict:
    """
    Run both screening models on one design's response vector.

    A component counts as Lasso-selected when |beta_hat| exceeds
    analysis.lasso_selection_threshold (0.5), which is a hard cutoff rather
    than a nonzero test. This drives the #Sel column of Table 2 and must be
    stated in the caption.
    """
    n, p = X.shape
    y_mean = float(y.mean())
    y_c = y - y_mean

    X_std, X_scales = _standardize(X)

    lasso_cv = LassoCV(
        cv=_A["lasso_cv_folds"],
        random_state=_A["lasso_random_state"],
        max_iter=_A["lasso_max_iter"],
        fit_intercept=False,  # centering y absorbs the intercept
    )
    lasso_cv.fit(X_std, y_c)

    beta_lasso = lasso_cv.coef_ / X_scales
    threshold = _A["lasso_selection_threshold"]
    selected = [j for j in range(p) if abs(beta_lasso[j]) > threshold]

    # --- Model A: OLS refit on the Lasso support ---
    beta_ols = np.zeros(p)
    se_ols = np.zeros(p)
    t_ols = np.zeros(p)
    p_ols = np.ones(p)
    refit_df, refit_sigma = 0, float("nan")

    if 0 < len(selected) < n:
        refit = no_intercept_ols(X[:, selected], y_c)
        if refit is not None:
            beta_ols[selected] = refit["beta"]
            se_ols[selected] = refit["se"]
            t_ols[selected] = refit["t_stat"]
            p_ols[selected] = refit["p_value"]
            refit_df, refit_sigma = refit["df"], refit["sigma"]

    # --- Model B: full no-intercept OLS ---
    full = no_intercept_ols(X, y_c)
    if full is None:
        full = {
            "beta": np.zeros(p), "se": np.zeros(p), "t_stat": np.zeros(p),
            "p_value": np.ones(p), "df": 0, "sigma": float("nan"),
        }

    return {
        "selected": selected,
        "selected_labels": [LABELS[j] for j in selected],
        "lasso_threshold": threshold,
        "beta_lasso": beta_lasso.tolist(),

        "beta_ols": beta_ols.tolist(),
        "se_ols": se_ols.tolist(),
        "t_ols": t_ols.tolist(),
        "p_ols": p_ols.tolist(),
        "refit_df": int(refit_df),
        "refit_sigma": float(refit_sigma),

        "beta_full_ols": full["beta"].tolist(),
        "se_full_ols": full["se"].tolist(),
        "t_full_ols": full["t_stat"].tolist(),
        "p_full_ols": full["p_value"].tolist(),
        "full_df": int(full["df"]),
        "full_sigma": float(full["sigma"]),

        "r_squared": float(_r2_centered(y, X @ beta_ols, y_mean)),
        "r_squared_full": float(_r2_centered(y, X @ full["beta"], y_mean)),
        "lambda_best": float(lasso_cv.alpha_),
        "y_mean": y_mean,
    }


def se_ratio(se: np.ndarray | list, mask: list[int] | None = None) -> float:
    """
    Largest-to-smallest standard error ratio (ideal 1). Returns NaN when fewer
    than two components have positive SE, shown as an em dash in Table 2.
    """
    se = np.asarray(se, dtype=float)
    if mask is not None:
        se = se[mask]
    positive = se[se > 0]
    if positive.size < 2:
        return float("nan")
    return float(positive.max() / positive.min())
