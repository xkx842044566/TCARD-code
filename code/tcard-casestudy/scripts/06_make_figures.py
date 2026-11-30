#!/usr/bin/env python3
"""
Phase 6: generate the paper artifacts.

The original generate_tables_plots.py was 3,355 lines producing six tables and
eleven figures. Only three of those appear in the submitted paper, so the rest
has been removed. What remains:

  table_design_and_screening.tex   -> Table 2 in the paper
  fig_validation_bargap.pdf        -> the Delta_+ / Delta_- figure
  fig_selection_significance_heatmap.pdf -> the coefficient heatmap

The table caption is now built from config/experiment.yaml. It used to be a
hardcoded string reading "$n=25$, $p=15$, $k=3$", which matched neither the
designs (n=21, k=5) nor the paper text.

Input:  output/analysis/, output/validation/validation_multiseed_summary.csv
Output: output/paper/

Usage:  python scripts/06_make_figures.py
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from casestudy import LABELS, OUTPUT_DIR, out_dir, section

DESIGN = section("design")
ANALYSIS_DIR = OUTPUT_DIR / "analysis"
VAL_DIR = OUTPUT_DIR / "validation"
OUT = out_dir("paper")

# ---------------------------------------------------------------------------
# Display configuration
# ---------------------------------------------------------------------------

DISPLAY_NAMES = {
    "CE_phi_tuned_3":  r"CE-$\Phi_{\mathrm{BCD}}(w_{q=3})$",
    "CE_phi_tuned_4":  r"CE-$\Phi_{\mathrm{BCD}}(w_{q=4})$",
    "CE_phi_tuned_5":  r"CE-$\Phi_{\mathrm{BCD}}(w_{q=5})$",
    "CE_phi_default":  r"CE-$\Phi_{\mathrm{BCD}}$(default)",
    "CE_Essq":         r"CE-UE($s^2$)",
    "CE_V1":           r"CE-$V_1$",
    "CE_V2":           r"CE-$V_2$",
    "CE_phip":         r"CE-$\Phi_p$",
    "greedy_rep_pair": "greedy-rep-pair",
    "random":          "random",
    "BIBD":            "BIBD",
}

DESIGN_ORDER = [
    "CE_phi_tuned_3", "CE_phi_tuned_4", "CE_phi_tuned_5", "CE_phi_default",
    "CE_Essq", "CE_V1", "CE_V2", "CE_phip",
    "greedy_rep_pair", "random", "BIBD",
]

# CE_V1 gave degenerate screening output (R^2 = 0, nothing selected along the
# cross-validated path) and is excluded per Section 6.2.
# BIBD is excluded only because the paper does not currently report it; see
# README, "The BIBD reference design". Remove it from this set to include it.
EXCLUDED_DESIGNS = {"CE_V1", "BIBD"}

mpl.rcParams.update({
    "font.family": "serif",
    "font.size": 11,
    "axes.labelsize": 11,
    "axes.titlesize": 12,
    "legend.fontsize": 9,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "figure.dpi": 100,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})


def tex_esc(s: str) -> str:
    return s.replace("_", r"\_").replace("&", r"\&")


def disp(name: str) -> str:
    return DISPLAY_NAMES.get(name, tex_esc(name))


def plot_label(name: str) -> str:
    return DISPLAY_NAMES.get(name, name.replace("_", " "))


def ordered(available: list[str]) -> list[str]:
    available = [d for d in available if d not in EXCLUDED_DESIGNS]
    out = [d for d in DESIGN_ORDER if d in available]
    out += [d for d in available if d not in out]
    return out


def se_ratio(ses, subset=None) -> float | None:
    vals = [ses[j] for j in (subset if subset is not None else range(len(ses)))
            if j < len(ses) and ses[j] > 1e-9]
    return max(vals) / min(vals) if len(vals) >= 2 else None


# ---------------------------------------------------------------------------
# Loaders
# ---------------------------------------------------------------------------

def load_fits() -> dict:
    return {f.stem.replace("fit_", ""): json.loads(f.read_text())
            for f in sorted(ANALYSIS_DIR.glob("fit_*.json"))}


def load_comparison() -> dict:
    path = ANALYSIS_DIR / "design_comparison.csv"
    with open(path) as f:
        return {r["design"]: r for r in csv.DictReader(f)}


def load_validation() -> dict:
    path = VAL_DIR / "validation_multiseed_summary.csv"
    if not path.exists():
        print(f"  WARNING: {path} not found. Run 05b_aggregate_seeds.py first.")
        return {}
    with open(path) as f:
        return {r["design"]: {k: (v if k == "design" else float(v))
                              for k, v in r.items()}
                for r in csv.DictReader(f)}


# ---------------------------------------------------------------------------
# Table: design diagnostics + screening quality
# ---------------------------------------------------------------------------

def make_design_table(comparison: dict, fits: dict, alpha: float = 0.05) -> str:
    designs = ordered(list(comparison.keys()))
    n, p, k = DESIGN["n"], DESIGN["p"], DESIGN["k"]
    threshold = section("analysis")["lasso_selection_threshold"]

    caption = (
        rf"Design diagnostics and screening-quality summaries for the "
        rf"prompt-component case study ($n={n}$, $p={p}$, $k={k}$). "
        r"$V_1$ and $V_2$ are replication imbalance and pairwise concurrence "
        r"dispersion (lower is better). $R^2_{\mathrm{refit}}$ is the $R^2$ of "
        r"OLS refit on the Lasso-selected support; $R^2_{\mathrm{full}}$ is the "
        rf"$R^2$ of the full no-intercept OLS on all $p={p}$ main effects. "
        r"`SE ratio' is the largest-to-smallest standard-error ratio across "
        r"components, computed over Lasso-selected components for the refit and "
        rf"over all $p={p}$ components for the full OLS; the ideal value is 1. "
        r"`---' indicates fewer than two components with positive SE. "
        rf"A component counts as Lasso-selected when $|\hat\beta| > {threshold}$. "
        r"`\#Lasso' is the number of Lasso-selected components, `\#OLS sig' the "
        rf"number significant in the full OLS at $p<{alpha:g}$, and `\#Overlap' "
        r"the number flagged by both."
    )

    lines = [
        r"\begin{table*}[t]", r"\centering",
        rf"\caption{{{caption}}}",
        r"\label{tab:design_and_screening}",
        r"\begin{tabular}{lrr rr rr rrr}", r"\toprule",
        r" & & & \multicolumn{2}{c}{Lasso + OLS refit} "
        r"& \multicolumn{2}{c}{Full OLS} & \multicolumn{3}{c}{Counts} \\",
        r"\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-10}",
        r"Design & $V_1$ & $V_2$ & $R^2_{\mathrm{refit}}$ & SE ratio "
        r"& $R^2_{\mathrm{full}}$ & SE ratio & \#Lasso & \#OLS sig & \#Overlap \\",
        r"\midrule",
    ]

    for name in designs:
        c, fit = comparison[name], fits.get(name, {})
        sel = fit.get("selected", [])
        p_full = fit.get("p_full_ols", [])
        ols_set = {j for j in range(len(p_full)) if p_full[j] < alpha}

        rr = se_ratio(fit.get("se_ols", []), subset=sel)
        rf_ = se_ratio(fit.get("se_full_ols", []))

        lines.append(
            f"{disp(name)} & {float(c['V1']):.2f} & {float(c['V2']):.2f} & "
            f"{float(c['R2_refit']):.3f} & {f'{rr:.2f}' if rr else '---'} & "
            f"{float(c['R2_full']):.3f} & {f'{rf_:.2f}' if rf_ else '---'} & "
            f"{len(sel)} & {len(ols_set)} & {len(set(sel) & ols_set)} \\\\"
        )

    lines += [r"\bottomrule", r"\end{tabular}", r"\end{table*}"]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Figure: validation Delta_+ / Delta_-
# ---------------------------------------------------------------------------

def plot_validation_bargap(val: dict, out_path: Path) -> None:
    if not val:
        print("  Skipping validation figure (no multi-seed data).")
        return
    designs = ordered(list(val.keys()))
    if not designs:
        return

    pd_m = [val[d]["delta_pos_mean"] for d in designs]
    pd_se = [val[d]["delta_pos_se"] for d in designs]
    nd_m = [val[d]["delta_neg_mean"] for d in designs]
    nd_se = [val[d]["delta_neg_se"] for d in designs]

    fig, ax = plt.subplots(figsize=(10, max(4.0, 0.55 * len(designs) + 2.0)))
    y = np.arange(len(designs))
    h = 0.38
    err = dict(ecolor="black", capsize=2.5, elinewidth=0.9)

    ax.barh(y - h / 2, pd_m, height=h, xerr=pd_se, color="steelblue",
            edgecolor="black", zorder=2, error_kw=err,
            label=r"$\Delta_{+}$: positive prompt $-$ baseline")
    ax.barh(y + h / 2, nd_m, height=h, xerr=nd_se, color="lightcoral",
            edgecolor="black", zorder=2, error_kw=err,
            label=r"$\Delta_{-}$: baseline $-$ negative prompt")
    ax.axvline(0, color="black", lw=0.8, zorder=1)

    x_max = max(max(m + s for m, s in zip(pd_m, pd_se)),
                max(m + s for m, s in zip(nd_m, nd_se)))
    x_min = min(min(m - s for m, s in zip(pd_m, pd_se)),
                min(m - s for m, s in zip(nd_m, nd_se)), 0)
    span = max(x_max - x_min, 1.0)
    pad = 0.02 * span

    for i, (pm, ps, nm, ns) in enumerate(zip(pd_m, pd_se, nd_m, nd_se)):
        for val_, se_, offset in ((pm, ps, -h / 2), (nm, ns, h / 2)):
            x = val_ + se_ + pad if val_ >= 0 else val_ - se_ - pad
            ax.text(x, i + offset, f"{val_:+.2f}\u00b1{se_:.2f}",
                    va="center", ha="left" if val_ >= 0 else "right", fontsize=9)

    ax.set_xlim(x_min - (0.18 if x_min < 0 else 0.05) * span, x_max + 0.22 * span)
    ax.set_yticks(y)
    ax.set_yticklabels([plot_label(d) for d in designs], fontsize=11)
    ax.invert_yaxis()
    ax.set_xlabel(r"Accuracy change from baseline (\%)", fontsize=11)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=2,
              fontsize=10, frameon=True, columnspacing=2.5)
    ax.grid(True, alpha=0.3, axis="x")

    plt.tight_layout()
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved {out_path.name}")


# ---------------------------------------------------------------------------
# Figure: coefficient heatmap with selection and significance marks
# ---------------------------------------------------------------------------

def _stars(pv: float) -> str:
    if pv < 0.001: return "***"
    if pv < 0.01:  return "**"
    if pv < 0.05:  return "*"
    if pv < 0.10:  return "."
    return ""


def plot_selection_heatmap(fits: dict, out_path: Path, alpha: float = 0.05) -> None:
    designs = ordered(list(fits.keys()))
    if not designs:
        return

    beta_full = np.array([[fits[d]["beta_full_ols"][j] for d in designs]
                          for j in range(len(LABELS))])
    p_full = np.array([[fits[d]["p_full_ols"][j] for d in designs]
                       for j in range(len(LABELS))])
    beta_refit = np.array([[fits[d]["beta_ols"][j] for d in designs]
                           for j in range(len(LABELS))])
    selected = np.array([[j in fits[d]["selected"] for d in designs]
                         for j in range(len(LABELS))])

    vmax = float(np.nanmax(np.abs(beta_full)))
    fig, ax = plt.subplots(figsize=(1.05 * len(designs) + 3.5, 0.52 * len(LABELS) + 2.2))
    im = ax.imshow(beta_full, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")

    for j in range(len(LABELS)):
        for i in range(len(designs)):
            txt = f"{beta_full[j, i]:+.2f}{_stars(p_full[j, i])}"
            if selected[j, i]:
                txt += f"\n({beta_refit[j, i]:+.2f})"
                ax.add_patch(plt.Rectangle((i - 0.5, j - 0.5), 1, 1, fill=False,
                                           hatch="///", edgecolor="dimgray", lw=0))
            if selected[j, i] and p_full[j, i] < alpha:
                ax.add_patch(plt.Rectangle((i - 0.5, j - 0.5), 1, 1, fill=False,
                                           edgecolor="black", lw=2.0))
            ax.text(i, j, txt, ha="center", va="center", fontsize=6.5,
                    color="black" if abs(beta_full[j, i]) < 0.6 * vmax else "white")

    ax.set_xticks(range(len(designs)))
    ax.set_xticklabels([plot_label(d) for d in designs], rotation=35, ha="right", fontsize=9)
    ax.set_yticks(range(len(LABELS)))
    ax.set_yticklabels(LABELS, fontsize=9)
    ax.set_xticks(np.arange(-0.5, len(designs), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(LABELS), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.2)
    ax.tick_params(which="minor", length=0)

    fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02,
                 label=r"$\hat\beta_{\mathrm{full}}$ (accuracy \%)")

    handles = [
        plt.Rectangle((0, 0), 1, 1, fc="white", ec="dimgray", hatch="///", label="Lasso-selected"),
        plt.Rectangle((0, 0), 1, 1, fc="white", ec="black", lw=2.0,
                      label=rf"Overlap: Lasso selected AND OLS significant ($p<{alpha:g}$)"),
    ]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.04),
              ncol=2, fontsize=8, frameon=True)

    plt.tight_layout()
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved {out_path.name}")


# ---------------------------------------------------------------------------

def main() -> None:
    fits = load_fits()
    comparison = load_comparison()
    val = load_validation()

    if not fits:
        raise SystemExit(f"No fit_*.json in {ANALYSIS_DIR}. Run 04_analyze.py first.")

    (OUT / "table_design_and_screening.tex").write_text(
        make_design_table(comparison, fits))
    print("  Saved table_design_and_screening.tex")

    plot_validation_bargap(val, OUT / "fig_validation_bargap.pdf")
    plot_selection_heatmap(fits, OUT / "fig_selection_significance_heatmap.pdf")

    print(f"\nAll outputs in {OUT}/")
    print(r"  \input{output/paper/table_design_and_screening.tex}")


if __name__ == "__main__":
    main()
