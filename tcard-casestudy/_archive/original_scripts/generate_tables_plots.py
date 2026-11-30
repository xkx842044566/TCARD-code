"""
Generate LaTeX Tables and Plots for the TCARD Case Study
==========================================================
Reads results from Phase 4 (screening analysis) and Phase 5 (validation)
and generates publication-ready LaTeX tables and matplotlib figures.

Inputs:
  analysis_output/effects_<design>.csv      — Phase 4 per-design effects
  analysis_output/all_effects.json          — Phase 4 aggregate effects
  analysis_output/design_comparison.csv     — Phase 4 design diagnostics
  validation_output/validation_summary.csv  — Phase 5 validation results

Outputs (in paper_output/):
  table1_design_and_screening.tex   — combined design structure + main + interaction screening
  table2_effect_estimates.tex       — full main-effect matrix (components x designs)
  table3_validation.tex             — validation table
  table4_interactions.tex           — selected two-way interactions (only if any)
  fig1_v2_vs_selection.pdf
  fig2_selection_heatmap.pdf
  fig3_validation_gap.pdf
  fig4_interaction_heatmap.pdf      — only generated if any interactions selected

Note: CE_V1 and CE_phi_p produced degenerate screening (R^2 = 0, no selections)
      and are excluded from all tables and figures.
"""

import json
import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

ANALYSIS_DIR = Path("analysis_output")
VALIDATION_DIR = Path("validation_output")
DESIGN_DIR = Path("casestudy_output")        # design CSVs (Phase 2)
EXPERIMENT_DIR = Path("experiment_output")   # response y CSVs (Phase 3)
OUT_DIR = Path("paper_output")
OUT_DIR.mkdir(exist_ok=True)

# Display names for designs (for tables AND figures). These strings
# are valid LaTeX (for tables via \input) AND valid matplotlib mathtext
# (for figures via ax.set_title / ax.set_xticklabels). Matplotlib
# mathtext supports \Phi, \mathrm{}, _{}, and ^{} inside $...$ pairs
# natively, so no cleanup is needed for plot labels.
DISPLAY_NAMES = {
    "CE_phi_tuned_3":    r"CE-$\Phi_{\mathrm{BCD}}$($w_{q=3}$)",
    "CE_phi_tuned_4":    r"CE-$\Phi_{\mathrm{BCD}}$($w_{q=4}$)",
    "CE_phi_tuned_5":    r"CE-$\Phi_{\mathrm{BCD}}$($w_{q=5}$)",
    "CE_phi_default":  r"CE-$\Phi_{\mathrm{BCD}}$(default)",
    "CE_Essq":         r"CE-UE($s^2$)",
    "CE_V1":           r"CE-$V_1$",
    "CE_V2":           r"CE-$V_2$",
    "CE_phip":         r"CE-$\Phi_p$",
    "greedy_rep_pair": "greedy-rep-pair",
    "random":          "random",
    "BIBD":            "BIBD",
}

# Designs that are excluded from ALL tables and figures.
# CE_V1 and CE_phi_p produced degenerate screening (R^2 = 0, no Lasso selections)
# in the Phase 4 analysis and are dropped from the paper output.
EXCLUDED_DESIGNS = {"CE_V1", "BIBD"}
#EXCLUDED_DESIGNS: set[str] = set()

# Display order (CE_phi_tuned first as "our method")
DESIGN_ORDER = [
    "CE_phi_tuned_3", "CE_phi_tuned_4", "CE_phi_tuned_5", "CE_phi_default", "CE_Essq", "CE_V1", "CE_V2","CE_phip",
    "greedy_rep_pair", "random", "BIBD",
]

# Component labels (must match effects CSVs)
COMP_LABELS = [
    "StepByStep", "ExpertRole", "OneExample", "ReadCarefully", "Verify",
    "Restate", "Units", "Estimate", "DrawTable", "ShowArith",
    "Algebra", "SubProblems", "Concise", "DoubleCheck", "Summary",
]

# Matplotlib style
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


# ---------------------------------------------------------------------------
# Data loaders
# ---------------------------------------------------------------------------

def load_design_comparison() -> dict:
    """Load design diagnostics + screening summary from Phase 4."""
    fpath = ANALYSIS_DIR / "design_comparison.csv"
    if not fpath.exists():
        print(f"WARNING: {fpath} not found")
        return {}
    out = {}
    with open(fpath) as f:
        reader = csv.DictReader(f)
        for row in reader:
            name = row["design"]
            out[name] = {
                "V1": float(row["V1"]),
                "V2": float(row["V2"]),
                "r_min": int(row["r_min"]),
                "r_max": int(row["r_max"]),
                "mean_accuracy": float(row["mean_accuracy"]),
                "R_squared": float(row["R_squared"]),
                "n_selected": int(row["n_selected"]),
                # New interaction columns (may not exist in old files)
                "n_int_estimable": int(row.get("n_int_estimable", 0) or 0),
                "n_int_selected":  int(row.get("n_int_selected", 0) or 0),
                "R_squared_with_int": float(row.get("R_squared_with_int", 0) or 0),
            }
    return out


def load_all_effects() -> dict:
    """Load main effect estimates for all designs."""
    fpath = ANALYSIS_DIR / "all_effects.json"
    if not fpath.exists():
        print(f"WARNING: {fpath} not found")
        return {}
    with open(fpath) as f:
        return json.load(f)


def load_all_interactions() -> dict:
    """Load interaction estimates for all designs."""
    fpath = ANALYSIS_DIR / "all_interactions.json"
    if not fpath.exists():
        return {}
    with open(fpath) as f:
        return json.load(f)


def load_validation_summary() -> list[dict]:
    """Load Phase 5 validation summary."""
    fpath = VALIDATION_DIR / "validation_summary.csv"
    if not fpath.exists():
        print(f"WARNING: {fpath} not found. Phase 5 may not be complete.")
        return []
    rows = []
    with open(fpath) as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append(row)
    return rows


def get_ordered_designs(available: list[str]) -> list[str]:
    """Return designs in preferred display order, excluding EXCLUDED_DESIGNS."""
    available = [d for d in available if d not in EXCLUDED_DESIGNS]
    out = [d for d in DESIGN_ORDER if d in available]
    # Append any unknown designs at the end
    for d in available:
        if d not in out:
            out.append(d)
    return out


# ---------------------------------------------------------------------------
# LaTeX escape helper
# ---------------------------------------------------------------------------

def tex_esc(s: str) -> str:
    """Minimal LaTeX escape for display names (underscores, ampersands)."""
    return s.replace("_", r"\_").replace("&", r"\&")


def disp(name: str) -> str:
    """Get display name for a design (for LaTeX tables)."""
    return DISPLAY_NAMES.get(name, tex_esc(name))


def plot_label(name: str) -> str:
    """
    Get display name for a design for use in matplotlib figures.
    Matplotlib's mathtext parser handles $...$ inline math, \\Phi,
    \\mathrm{}, _{}, and ^{} natively, so the raw DISPLAY_NAMES entry
    is returned without any cleanup. This means titles, legends, and
    tick labels render the same LaTeX that the paper's tables use.
    """
    return DISPLAY_NAMES.get(name, name.replace("_", " "))


# ---------------------------------------------------------------------------
# Table 1: Combined Design Structure + Screening Behavior
# ---------------------------------------------------------------------------

def make_table1_design_and_screening(diag: dict, effects: dict,
                                     alpha: float = 0.05) -> str:
    """
    Design diagnostics ($V_1$, $V_2$) alongside screening-quality summaries
    from both analysis pipelines: Lasso + OLS refit (Model A) and full
    no-intercept OLS (Model B), plus agreement counts between the two.

    Counts are reported at significance level `alpha`:
        |L|     = number of components selected by Lasso
        |F|     = number of components significant in full OLS at p<alpha
        |L ∩ F| = number of components flagged by BOTH analyses
    """
    designs = get_ordered_designs(list(diag.keys()))

    def _se_ratio(ses, subset_idx=None):
        """max/min of positive SEs, optionally restricted to subset_idx."""
        if subset_idx is not None:
            vals = [ses[j] for j in subset_idx
                    if j < len(ses) and ses[j] > 1e-9]
        else:
            vals = [s for s in ses if s > 1e-9]
        if len(vals) < 2:
            return None
        return max(vals) / min(vals)

    alpha_str = f"{alpha:g}"

    lines = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\caption{Design diagnostics and screening-quality summaries for "
        r"the prompt-component case study ($n=25$, $p=15$, $k=3$). $V_1$ "
        r"and $V_2$ are replication imbalance and pairwise concurrence "
        r"dispersion (lower is better). $R^2_{\mathrm{refit}}$ is the "
        r"$R^2$ of OLS refit on the Lasso-selected support; "
        r"$R^2_{\mathrm{full}}$ is the $R^2$ of the full no-intercept "
        r"OLS on all $p=15$ main effects. `SE ratio' is the "
        r"largest-to-smallest standard-error ratio across components, "
        r"computed over Lasso-selected components for the refit and over "
        r"all $p=15$ components for the full OLS; the ideal value is 1. "
        r"`---' indicates fewer than two components with positive SE "
        r"(ratio undefined). The rightmost block counts components "
        r"flagged by each analysis: `\#Lasso' is the number of "
        r"Lasso-selected components, `\#OLS sig' is the number of "
        rf"components significant in the full OLS at $p<{alpha_str}$, "
        r"and `\#Overlap' is the number of components flagged by both. "
        r"Higher overlap indicates that the two analyses agree---a "
        r"design-quality property.}",
        r"\label{tab:design_and_screening}",
        r"\begin{tabular}{lrr rr rr rrr}",
        r"\toprule",
        r" & & "
        r"& \multicolumn{2}{c}{Lasso + OLS refit} "
        r"& \multicolumn{2}{c}{Full OLS} "
        r"& \multicolumn{3}{c}{Counts} \\",
        r"\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-10}",
        r"Design & $V_1$ & $V_2$ "
        r"& $R^2_{\mathrm{refit}}$ & SE ratio "
        r"& $R^2_{\mathrm{full}}$ & SE ratio "
        r"& \#Lasso & \#OLS sig & \#Overlap \\",
        r"\midrule",
    ]

    for name in designs:
        d = diag[name]
        eff = effects.get(name, {})

        # Refit SE ratio: over Lasso-selected components only
        sel = eff.get("selected", [])
        se_refit = eff.get("se_ols", [])
        ratio_refit = _se_ratio(se_refit, subset_idx=sel)

        # Full OLS SE ratio: over all 15 components
        se_full = eff.get("se_full_ols", [])
        ratio_full = _se_ratio(se_full)

        # Full OLS R^2
        r2_full = eff.get("r_squared_full", None)

        # Counts: |L|, |F|, |L ∩ F|
        p_full = eff.get("p_full_ols", [])
        lasso_set = set(sel)
        ols_set   = {j for j in range(len(p_full)) if p_full[j] < alpha}
        n_lasso   = len(lasso_set)
        n_ols     = len(ols_set)
        n_overlap = len(lasso_set & ols_set)

        fmt_ratio_refit = f"{ratio_refit:.2f}" if ratio_refit is not None else "---"
        fmt_ratio_full  = f"{ratio_full:.2f}"  if ratio_full  is not None else "---"
        fmt_r2_full     = f"{r2_full:.3f}"     if r2_full     is not None else "---"

        lines.append(
            f"{disp(name)} & "
            f"{d['V1']:.2f} & {d['V2']:.2f} & "
            f"{d['R_squared']:.3f} & {fmt_ratio_refit} & "
            f"{fmt_r2_full} & {fmt_ratio_full} & "
            f"{n_lasso} & {n_ols} & {n_overlap} \\\\"
        )

    lines += [
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table*}",
    ]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Table 2: Effect Estimates Matrix
# ---------------------------------------------------------------------------

def make_table2_effect_estimates(effects: dict, diag: dict) -> str:
    designs = get_ordered_designs(list(effects.keys()))

    lines = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\small",
        r"\caption{OLS-refit effect estimates (in accuracy \%) for all 15 prompt "
        r"components across designs. Bold = component selected by the design's "
        r"Lasso screening. Dashes indicate zero-valued estimates.}",
        r"\label{tab:effect_estimates}",
    ]

    # Column spec: component name + one per design
    col_spec = "l" + "r" * len(designs)
    lines.append(r"\begin{tabular}{" + col_spec + r"}")
    lines.append(r"\toprule")

    # Header row
    header = "Component"
    for name in designs:
        header += f" & {disp(name)}"
    lines.append(header + r" \\")
    lines.append(r"\midrule")

    # One row per component
    for comp in COMP_LABELS:
        row = comp
        for name in designs:
            eff = effects.get(name, {})
            labels = eff.get("labels", COMP_LABELS)
            if comp not in labels:
                row += " & ---"
                continue
            j = labels.index(comp)
            beta_ols = eff.get("beta_ols", [])
            selected = eff.get("selected", [])
            if j >= len(beta_ols):
                row += " & ---"
                continue

            val = beta_ols[j]
            if abs(val) < 1e-6:
                row += " & ---"
            else:
                cell = f"${val:+.2f}$"
                if j in selected:
                    cell = r"$\mathbf{" + f"{val:+.2f}" + r"}$"
                row += f" & {cell}"
        lines.append(row + r" \\")

    lines += [
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table*}",
    ]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Table 3: Validation
# ---------------------------------------------------------------------------

# def make_table3_validation(val_rows: list[dict]) -> str:
#     if not val_rows:
#         return "% Validation table: Phase 5 results not found."

#     # Drop excluded designs (CE_V1, CE_phi_p produced degenerate screening)
#     val_rows = [r for r in val_rows if r["design"] not in EXCLUDED_DESIGNS]
#     if not val_rows:
#         return "% Validation table: no non-excluded designs to report."

#     # Get baseline (same for all designs)
#     baseline = float(val_rows[0]["baseline_accuracy"])

#     # Sort by gap
#     val_sorted = sorted(val_rows, key=lambda x: -float(x["gap_pos_minus_neg"]))

#     def fmt_components(s: str) -> str:
#         """Format a comma-separated component list as a LaTeX-safe set."""
#         if not s:
#             return r"\{\,\}"
#         parts = [p.strip() for p in s.split(",") if p.strip()]
#         # Escape any LaTeX-special characters in component names (none expected,
#         # but be safe). Use small-caps-free plain text.
#         parts_safe = [p.replace("_", r"\_") for p in parts]
#         return r"\{" + ", ".join(parts_safe) + r"\}"

#     lines = [
#         r"\begin{table}[t]",
#         r"\centering",
#         r"\small",
#         r"\caption{Train-split validation of screening predictions. For each "
#         r"design, the \emph{positive} prompt activates the three components "
#         r"with the largest $\hat{\beta}_{\mathrm{full}}$ under Model~B (full "
#         r"no-intercept OLS), and the \emph{negative} prompt activates the "
#         r"three with the most negative $\hat{\beta}_{\mathrm{full}}$. Both "
#         r"prompts and a shared baseline (no components active) were evaluated "
#         rf"on $M_{{\mathrm{{val}}}}=400$ fresh problems from the GSM8K "
#         r"\emph{training} split---disjoint from the test split used in the "
#         r"screening experiment. The shared baseline accuracy was "
#         rf"${baseline:.2f}\%$. Designs are ranked by the positive$-$negative "
#         r"gap; a larger gap indicates more predictively correct screening.}",
#         r"\label{tab:validation}",
#         r"\begin{tabular}{l l l r r r}",
#         r"\toprule",
#         r"Design & Positive prompt & Negative prompt "
#         r"& Pos (\%) & Neg (\%) & Gap \\",
#         r"\midrule",
#     ]

#     for row in val_sorted:
#         name = row["design"]
#         pos_comp = fmt_components(row.get("positive_components", ""))
#         neg_comp = fmt_components(row.get("negative_components", ""))
#         pos = float(row["positive_accuracy"])
#         neg = float(row["negative_accuracy"])
#         gap = float(row["gap_pos_minus_neg"])
#         lines.append(
#             f"{disp(name)} & {pos_comp} & {neg_comp} "
#             f"& {pos:.2f} & {neg:.2f} & ${gap:+.2f}$ \\\\"
#         )

#     lines += [
#         r"\bottomrule",
#         r"\end{tabular}",
#         r"\end{table}",
#     ]
#     return "\n".join(lines)


# ---------------------------------------------------------------------------
# Table 4: Selected Two-Way Interactions (only if any exist)
# ---------------------------------------------------------------------------

def make_table4_interactions(interactions: dict) -> str:
    """
    Tall list of all selected two-way interactions, grouped by design.
    Returns a placeholder comment if no interactions were selected by any design.
    """
    if not interactions:
        return "% Table 4 (interactions): no interaction data found."

    # Filter to designs with at least one selected interaction
    designs = get_ordered_designs(list(interactions.keys()))
    designs_with_int = [d for d in designs
                        if len(interactions[d].get("selected_interactions", [])) > 0]

    if not designs_with_int:
        return ("% Table 4 (interactions): no design selected any two-way "
                "interactions; table omitted.\n"
                "% No two-way interactions were selected by any design when fitting "
                "Lasso with all estimable interaction columns "
                "($\\lambda_{ij} \\geq 2$).")

    lines = [
        r"\begin{table}[t]",
        r"\centering",
        r"\caption{Two-way interactions selected by Lasso (CV) when both main "
        r"effects and pairwise interactions are included as candidate terms. "
        r"Only interactions with pairwise concurrence $\lambda_{ij} \geq 2$ "
        r"are estimable under the TCARD constraint and are included in the "
        r"candidate set. $\hat\beta_{OLS}$ is the OLS-refit coefficient on "
        r"the joint main + interaction model. Designs that selected no "
        r"interactions are omitted.}",
        r"\label{tab:interactions}",
        r"\begin{tabular}{llrr}",
        r"\toprule",
        r"Design & Interaction & $\lambda_{ij}$ & $\hat\beta_{OLS}$ \\",
        r"\midrule",
    ]

    for design_name in designs_with_int:
        sel = interactions[design_name]["selected_interactions"]
        # Sort by absolute beta_ols within design
        sel_sorted = sorted(sel, key=lambda r: -abs(r["beta_ols"]))
        for k, rec in enumerate(sel_sorted):
            # Use \multirow-style: print design name only on first row
            label = disp(design_name) if k == 0 else ""
            int_label = (rec["label"]
                         .replace("_", r"\_")
                         .replace(":", r"$\times$"))
            lines.append(
                f"{label} & {int_label} & "
                f"{rec['concurrence']} & ${rec['beta_ols']:+.3f}$ \\\\"
            )
        # Light separator between designs
        if design_name != designs_with_int[-1]:
            lines.append(r"\addlinespace")

    lines += [
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table}",
    ]
    return "\n".join(lines)

# ---------------------------------------------------------------------------
# Phase 5 multi-seed paths
# ---------------------------------------------------------------------------

VALIDATION_MS_DIR = Path("validation_multiseed_output")
MS_SEEDS = [43, 272, 578, 8889, 270, 576, 1000, 1728, 2717, 3140]
#MS_SEEDS = [41, 136, 270, 313, 576, 1000, 1728, 2717, 3140, 8886]


# ---------------------------------------------------------------------------
# Data loader: multi-seed validation
# ---------------------------------------------------------------------------

def load_validation_multiseed() -> dict:
    """
    Load Phase 5 multi-seed validation.

    For each design, returns:
        positive_components, negative_components
        baseline_mean, baseline_sd, baseline_se
        pos_mean, pos_sd, pos_se          — raw positive accuracy
        neg_mean, neg_sd, neg_se          — raw negative accuracy
        pos_delta_mean, pos_delta_sd, pos_delta_se  — (pos − baseline), per seed
        neg_delta_mean, neg_delta_sd, neg_delta_se  — (baseline − neg), per seed
        gap_mean, gap_sd, gap_se, gap_min, gap_max   — (pos − neg), per seed
        n_seeds
        gaps, pos_deltas, neg_deltas       — raw per-seed lists for plotting

    Sign convention: both pos_delta and neg_delta are positive when the
    design is predictively correct (positive prompt raises accuracy above
    baseline; negative prompt lowers it below baseline).
    """
    agg_path = VALIDATION_MS_DIR / "validation_multiseed_summary.csv"
    if not agg_path.exists():
        print(f"WARNING: {agg_path} not found. Run phase5_multiseed.py first.")
        return {}

    # 1. Aggregate CSV (gap stats per design)
    agg = {}
    with open(agg_path) as f:
        for row in csv.DictReader(f):
            agg[row["design"]] = {
                "n_seeds":  int(row["n_seeds"]),
                "gap_mean": float(row["gap_mean"]),
                "gap_sd":   float(row["gap_sd"]),
                "gap_se":   float(row["gap_se"]),
                "gap_min":  float(row["gap_min"]),
                "gap_max":  float(row["gap_max"]),
            }

    # 2. Walk per-seed files to collect pos/neg/baseline/gap and per-seed deltas
    per_seed = {d: {"pos": [], "neg": [], "base": [], "gaps": [],
                    "pos_delta": [], "neg_delta": []}
                for d in agg}
    components = {}  # design -> (pos_comp_str, neg_comp_str), from seed 0

    for i, seed in enumerate(MS_SEEDS):
        seed_path = VALIDATION_MS_DIR / f"seed_{seed}" / "validation_summary.csv"
        if not seed_path.exists():
            print(f"  WARN: missing per-seed file {seed_path}")
            continue
        with open(seed_path) as f:
            for row in csv.DictReader(f):
                d = row["design"]
                if d not in per_seed:
                    continue
                pos  = float(row["positive_accuracy"])
                neg  = float(row["negative_accuracy"])
                base = float(row["baseline_accuracy"])
                gap  = float(row["gap_pos_minus_neg"])
                per_seed[d]["pos"].append(pos)
                per_seed[d]["neg"].append(neg)
                per_seed[d]["base"].append(base)
                per_seed[d]["gaps"].append(gap)
                # Compute deltas against the *same-seed* baseline so that
                # between-seed variation in LLM stochasticity cancels out.
                per_seed[d]["pos_delta"].append(pos  - base)   # >0 if helpful
                per_seed[d]["neg_delta"].append(base - neg)    # >0 if harmful
                if i == 0:
                    components[d] = (row.get("positive_components", ""),
                                     row.get("negative_components", ""))

    def _mss(a):
        """(mean, sd, se) of a numeric list; handles edge cases."""
        if len(a) == 0:
            return float("nan"), float("nan"), float("nan")
        if len(a) == 1:
            return float(a[0]), 0.0, 0.0
        a = np.asarray(a, dtype=float)
        sd = float(a.std(ddof=1))
        return float(a.mean()), sd, sd / np.sqrt(len(a))

    out = {}
    for d, stats in agg.items():
        pos       = per_seed[d]["pos"]
        neg       = per_seed[d]["neg"]
        base      = per_seed[d]["base"]
        pos_delta = per_seed[d]["pos_delta"]
        neg_delta = per_seed[d]["neg_delta"]
        gaps      = per_seed[d]["gaps"]
        pos_comp, neg_comp = components.get(d, ("", ""))

        pm, ps, pse       = _mss(pos)
        nm, ns, nse       = _mss(neg)
        bm, bs, bse       = _mss(base)
        pdm, pds, pdse    = _mss(pos_delta)
        ndm, nds, ndse    = _mss(neg_delta)

        out[d] = {
            "positive_components": pos_comp,
            "negative_components": neg_comp,
            "baseline_mean": bm, "baseline_sd": bs, "baseline_se": bse,
            "pos_mean": pm, "pos_sd": ps, "pos_se": pse,
            "neg_mean": nm, "neg_sd": ns, "neg_se": nse,
            "pos_delta_mean": pdm, "pos_delta_sd": pds, "pos_delta_se": pdse,
            "neg_delta_mean": ndm, "neg_delta_sd": nds, "neg_delta_se": ndse,
            "gap_mean": stats["gap_mean"], "gap_sd": stats["gap_sd"],
            "gap_se":   stats["gap_se"],
            "gap_min":  stats["gap_min"], "gap_max": stats["gap_max"],
            "n_seeds":  stats["n_seeds"],
            "gaps":       gaps,
            "pos_deltas": pos_delta,
            "neg_deltas": neg_delta,
        }
    return out


# ---------------------------------------------------------------------------
# Table 3: Validation (multi-seed, delta-based)
# ---------------------------------------------------------------------------

def make_table3_validation(val_ms: dict) -> str:
    if not val_ms:
        return "% Validation table: multi-seed Phase 5 results not found."

    designs = [d for d in val_ms if d not in EXCLUDED_DESIGNS]
    if not designs:
        return "% Validation table: no non-excluded designs to report."

    # Sort by mean gap (descending)
    designs = sorted(designs, key=lambda d: -val_ms[d]["gap_mean"])

    base_means = [val_ms[d]["baseline_mean"] for d in designs]
    base_mean_overall = float(np.mean(base_means))
    n_seeds = val_ms[designs[0]]["n_seeds"]

    def fmt_components(s: str) -> str:
        if not s:
            return r"\{\,\}"
        parts = [p.strip().replace("_", r"\_") for p in s.split(",") if p.strip()]
        return r"\{" + ", ".join(parts) + r"\}"

    lines = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\small",
        r"\caption{Validation of screening predictions, aggregated "
        rf"across $S={n_seeds}$ independent validation seeds. For each design, "
        r"the \emph{positive} prompt activates the three components with the "
        r"largest $\hat\beta_{\mathrm{full}}$ and the \emph{negative} prompt "
        r"activates the three most negative (both chosen once from the "
        r"screening fit and therefore constant across seeds). Each seed "
        r"samples a fresh $M_{\mathrm{val}}=400$ problems from the GSM8K "
        r"test split (disjoint from the training split used in screening). "
        r"$\Delta_{+}$ is the per-seed difference (positive prompt accuracy "
        r"$-$ baseline accuracy), averaged across seeds; it measures how "
        r"much the design's positive picks actually help. $\Delta_{-}$ is "
        r"(baseline $-$ negative prompt accuracy), averaged across seeds; "
        r"it measures how much the design's negative picks actually hurt. "
        r"Both are reported so that a positive value indicates predictively "
        r"correct screening. The gap ($\Delta_{+} + \Delta_{-}$, modulo "
        r"seed pairing) is retained for reference. "
        rf"Mean baseline accuracy across seeds: ${base_mean_overall:.2f}\%$. "
        r"Designs are ranked by mean gap.}",
        r"\label{tab:validation}",
        r"\begin{tabular}{l l l r r r}",
        r"\toprule",
        r"Design & Positive & Negative "
        r"& $\Delta_{+}$ (\%) & $\Delta_{-}$ (\%) & Gap (\%) \\",
        r"\midrule",
    ]

    for d in designs:
        v = val_ms[d]
        lines.append(
            f"{disp(d)} & "
            f"{fmt_components(v['positive_components'])} & "
            f"{fmt_components(v['negative_components'])} & "
            f"${v['pos_delta_mean']:+.2f}\\pm{v['pos_delta_se']:.2f}$ & "
            f"${v['neg_delta_mean']:+.2f}\\pm{v['neg_delta_se']:.2f}$ & "
            f"${v['gap_mean']:+.2f}\\pm{v['gap_se']:.2f}$ \\\\"
        )

    lines += [
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table*}",
    ]
    return "\n".join(lines)

# ---------------------------------------------------------------------------
# Figure 3: Validation gap across seeds
# ---------------------------------------------------------------------------

def plot_validation_gap(val_ms: dict, out_path: Path):
    if not val_ms:
        print("  Skipping validation plot — no multi-seed data.")
        return

    designs = [d for d in val_ms if d not in EXCLUDED_DESIGNS]
    if not designs:
        print("  Skipping validation plot — no non-excluded designs.")
        return

    # Sort by mean gap (descending = best on top)
    designs = sorted(designs, key=lambda d: -val_ms[d]["gap_mean"])

    means = [val_ms[d]["gap_mean"] for d in designs]
    ses   = [val_ms[d]["gap_se"]   for d in designs]
    all_gaps = [val_ms[d]["gaps"]  for d in designs]
    pos_comps = [val_ms[d]["positive_components"] for d in designs]
    neg_comps = [val_ms[d]["negative_components"] for d in designs]

    fig, ax = plt.subplots(figsize=(11, max(4.5, 0.55 * len(designs) + 2)))

    y = np.arange(len(designs))

    # Per-seed strip (jittered)
    rng = np.random.default_rng(0)
    for i, gaps in enumerate(all_gaps):
        jitter = rng.uniform(-0.15, 0.15, size=len(gaps))
        ax.scatter(gaps, np.full(len(gaps), i) + jitter,
                   s=22, color="gray", alpha=0.55, edgecolor="none",
                   zorder=2)

    # Mean ± SE (2*SE ≈ 95% CI)
    colors = ["red" if d == "CE_phi_tuned" else "steelblue" for d in designs]
    for i, (m, se, c) in enumerate(zip(means, ses, colors)):
        ax.errorbar(m, i, xerr=2 * se, fmt="o",
                    color=c, ecolor=c, elinewidth=2.0,
                    markersize=9, capsize=4, markeredgecolor="black",
                    markeredgewidth=0.7, zorder=3)

    ax.axvline(0, color="black", lw=0.8, zorder=1)

    display_names = [plot_label(d) for d in designs]
    ax.set_yticks(y)
    ax.set_yticklabels(display_names, fontsize=10)
    ax.invert_yaxis()
    ax.set_xlabel(r"Accuracy gap: Positive $-$ Negative (\%)")
    ax.set_title(
        f"Validation gap across S={val_ms[designs[0]]['n_seeds']} seeds  "
        f"(points = individual seeds; markers = mean ± 2·SE)"
    )
    ax.grid(True, alpha=0.3, axis="x")

    # Annotate mean ± SE at the right of each row, then components
    gap_lo = min(min(g) for g in all_gaps)
    gap_hi = max(max(g) for g in all_gaps)
    span = max(gap_hi - gap_lo, 1.0)
    text_x = gap_hi + 0.18 * span
    ax.set_xlim(gap_lo - 0.1 * span, text_x + 1.1 * span)

    for i, (m, se, pc, nc) in enumerate(zip(means, ses, pos_comps, neg_comps)):
        ax.text(gap_hi + 0.04 * span, i,
                f"{m:+.2f} ± {se:.2f}",
                va="center", ha="left", fontsize=9, fontweight="bold")
        ax.text(text_x, i - 0.18,
                f"+: {{{pc}}}" if pc else "+: $\\emptyset$",
                color="steelblue", fontsize=7,
                va="center", ha="left", family="monospace")
        ax.text(text_x, i + 0.18,
                f"−: {{{nc}}}" if nc else "−: $\\emptyset$",
                color="firebrick", fontsize=7,
                va="center", ha="left", family="monospace")

    ax.axvline(text_x - 0.02 * span, color="gray", lw=0.4, alpha=0.4)

    plt.tight_layout()
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out_path}")

# ---------------------------------------------------------------------------
# Significance-star helper (used by Tables 5-6 and their plots)
# ---------------------------------------------------------------------------

def _stars(p_value: float) -> str:
    """
    LaTeX-safe significance stars (bare superscript, no math-mode
    delimiters — caller is responsible for wrapping in $...$ together
    with the number).
    """
    if p_value < 0.001: return "^{***}"
    if p_value < 0.01:  return "^{**}"
    if p_value < 0.05:  return "^{*}"
    if p_value < 0.10:  return "^{.}"
    return ""


def _stars_plain(p_value: float) -> str:
    """Plain-text stars (used inside matplotlib titles / labels)."""
    if p_value < 0.001: return "***"
    if p_value < 0.01:  return "**"
    if p_value < 0.05:  return "*"
    if p_value < 0.10:  return "."
    return ""


# ---------------------------------------------------------------------------
# Table 5: OLS Refit Significance (for Lasso-selected components)
# ---------------------------------------------------------------------------

def make_table5_refit_significance(effects: dict) -> str:
    """
    Tall list grouped by design: for every Lasso-selected component in
    every (non-excluded) design, show beta_ols, SE, t, p, and stars.

    Uses the se_ols / t_ols / p_ols fields saved by Phase 4 (no-intercept
    OLS refit on the Lasso-selected support, centered y).
    """
    designs = get_ordered_designs(list(effects.keys()))

    # Check that SE/t/p are present (Phase 4 was re-run)
    sample = effects.get(designs[0], {}) if designs else {}
    if "se_ols" not in sample:
        return ("% Table 5: se_ols / p_ols not present in all_effects.json. "
                "Re-run Phase 4 to include refit inference.")

    lines = [
        r"\begin{table}[t]",
        r"\centering",
        r"\caption{OLS-refit significance for Lasso-selected main effects. "
        r"For each design and each component selected by the cross-validated "
        r"Lasso, the table reports the refit coefficient "
        r"$\hat\beta_{\mathrm{refit}}$ (no-intercept OLS on the selected "
        r"support with centered response), its classical standard error, "
        r"$t$-statistic, and two-sided $p$-value. "
        r"Significance codes: $^{***}\,p<0.001$, $^{**}\,p<0.01$, "
        r"$^{*}\,p<0.05$, $^{.}\,p<0.10$. "
        r"Post-selection inference at this sample size is not formally "
        r"valid (the refit does not account for the Lasso selection "
        r"event); the $p$-values are reported as descriptive summaries.}",
        r"\label{tab:refit_significance}",
        r"\begin{tabular}{llrrrr}",
        r"\toprule",
        r"Design & Component & $\hat\beta_{\mathrm{refit}}$ & SE & $t$ "
        r"& $p$ \\",
        r"\midrule",
    ]

    designs_with_refit = []
    for d in designs:
        eff = effects[d]
        sel = eff.get("selected", [])
        if len(sel) > 0:
            designs_with_refit.append(d)

    if not designs_with_refit:
        return ("% Table 5: no design had any Lasso-selected components; "
                "refit significance table omitted.")

    for idx_d, design_name in enumerate(designs_with_refit):
        eff = effects[design_name]
        labels = eff.get("labels", COMP_LABELS)
        sel_idx = eff["selected"]
        # Sort within design by |beta_ols| descending
        sel_sorted = sorted(sel_idx,
                            key=lambda j: -abs(eff["beta_ols"][j]))

        for k, j in enumerate(sel_sorted):
            design_label = disp(design_name) if k == 0 else ""
            beta = eff["beta_ols"][j]
            se   = eff["se_ols"][j]
            tst  = eff["t_ols"][j]
            pv   = eff["p_ols"][j]
            stars = _stars(pv)
            lines.append(
                f"{design_label} & {labels[j]} & "
                f"${beta:+.3f}{stars}$ & {se:.3f} & "
                f"${tst:+.2f}$ & {pv:.4f} \\\\"
            )
        if design_name != designs_with_refit[-1]:
            lines.append(r"\addlinespace")

    lines += [
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table}",
    ]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Table 6: Full OLS Coefficients with Significance (all 15 components)
# ---------------------------------------------------------------------------

def make_table6_full_ols_significance(effects: dict) -> str:
    """
    Wide matrix (components x designs) of no-intercept full OLS
    coefficients with significance stars. Each component occupies two
    rows: the first row contains beta_full_ols^{stars}, the second
    row contains (SE) in parentheses.

    A summary block at the bottom reports, per design:
      * R^2 of the full no-intercept OLS on all 15 components
      * SE ratio = max(SE_full) / min(SE_full) across the 15 components
        (a structural diagnostic of precision uniformity; 1.0 indicates
        that every component is measured with the same precision, which
        is the ideal under balanced TCARD)
    """
    designs = get_ordered_designs(list(effects.keys()))

    sample = effects.get(designs[0], {}) if designs else {}
    if ("beta_full_ols" not in sample
            or "p_full_ols" not in sample
            or "se_full_ols" not in sample):
        return ("% Table 6: beta_full_ols / se_full_ols / p_full_ols not "
                "present in all_effects.json. Re-run Phase 4.")

    lines = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\small",
        r"\caption{Full no-intercept OLS coefficients with classical "
        r"significance. The response is centered to $y - \bar y$; "
        r"the model $y_c = X\beta + \varepsilon$ is fit without an "
        r"intercept on all $p=15$ main effects, giving $n-p=10$ "
        r"residual degrees of freedom. Each component occupies two "
        r"rows: the first gives $\hat\beta_{\mathrm{full}}$ with "
        r"significance stars ($^{***}\,p<0.001$, $^{**}\,p<0.01$, "
        r"$^{*}\,p<0.05$, $^{.}\,p<0.10$), the second gives the "
        r"standard error in parentheses. The $R^2$ of the full OLS "
        r"and the ratio of the largest to the smallest standard error "
        r"across the 15 components (a structural measure of precision "
        r"uniformity; the ideal value is 1) are reported at the bottom. "
        r"Unlike Table~\ref{tab:effect_estimates}, no variable selection "
        r"is performed before the inference.}",
        r"\label{tab:full_ols_significance}",
    ]

    col_spec = "l" + "r" * len(designs)
    lines.append(r"\begin{tabular}{" + col_spec + r"}")
    lines.append(r"\toprule")

    # Header row
    header = "Component"
    for name in designs:
        header += f" & {disp(name)}"
    lines.append(header + r" \\")
    lines.append(r"\midrule")

    # Helper: fetch beta, SE, p for (design, comp) -- returns None if missing
    def _lookup(name, comp):
        eff = effects.get(name, {})
        labels = eff.get("labels", COMP_LABELS)
        if comp not in labels:
            return None
        j = labels.index(comp)
        return (eff["beta_full_ols"][j],
                eff["se_full_ols"][j],
                eff["p_full_ols"][j])

    # One component = two rows: beta + stars on row 1, (SE) on row 2
    for ci, comp in enumerate(COMP_LABELS):
        beta_row = comp
        se_row   = ""    # empty left cell for the SE row
        for name in designs:
            rec = _lookup(name, comp)
            if rec is None:
                beta_row += " & ---"
                se_row   += " & "
                continue
            beta, se, pv = rec
            if abs(beta) < 5e-3 and abs(se) < 1e-6:
                beta_row += " & ---"
                se_row   += " & "
            else:
                stars = _stars(pv)
                beta_row += f" & ${beta:+.2f}{stars}$"
                se_row   += f" & ({se:.2f})"
        lines.append(beta_row + r" \\")
        lines.append(se_row + r" \\")
        # Small vertical gap between components (except after the last one)
        if ci < len(COMP_LABELS) - 1:
            lines.append(r"\addlinespace[2pt]")

    # Summary rows at the bottom: R^2 and SE ratio
    lines.append(r"\midrule")

    r2_row = r"$R^2$"
    ratio_row = r"SE ratio ($\max/\min$)"
    for name in designs:
        eff = effects.get(name, {})
        r2 = eff.get("r_squared_full", float("nan"))
        ses = eff.get("se_full_ols", [])
        # Compute SE ratio (ignore exact zeros, which indicate df=0 / undefined)
        positive_ses = [s for s in ses if s > 1e-9]
        if len(positive_ses) >= 2:
            ratio = max(positive_ses) / min(positive_ses)
            ratio_str = f"{ratio:.2f}"
        else:
            ratio_str = "---"

        r2_row += f" & {r2:.3f}"
        ratio_row += f" & {ratio_str}"

    lines.append(r2_row + r" \\")
    lines.append(ratio_row + r" \\")

    lines += [
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table*}",
    ]
    return "\n".join(lines)


plot_v2_vs_selection_placeholder = None  # keep black line below unchanged
def plot_v2_vs_selection(diag: dict, out_path: Path):
    designs = get_ordered_designs(list(diag.keys()))
    v2 = [diag[d]["V2"] for d in designs]
    n_sel = [diag[d]["n_selected"] for d in designs]

    fig, ax = plt.subplots(figsize=(6, 4.5))

    for i, name in enumerate(designs):
        marker = "o"
        color = "C0"
        if name == "CE_phi_tuned":
            marker = "*"; color = "red"
        elif name == "random":
            marker = "s"; color = "gray"
        elif name == "greedy_rep_pair":
            marker = "^"; color = "orange"

        ax.scatter(v2[i], n_sel[i], s=150 if name == "CE_phi_tuned" else 80,
                   marker=marker, color=color, edgecolor="black", zorder=3,
                   label=plot_label(name))

        # Annotate
        label = plot_label(name)
        ax.annotate(label, (v2[i], n_sel[i]),
                    textcoords="offset points", xytext=(8, 4), fontsize=9)

    ax.set_xlabel(r"Concurrence dispersion $V_2$ (lower is better)")
    ax.set_ylabel("Number of components selected by Lasso")
    ax.set_title("Screening parsimony vs. design balance")
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(out_path)
    plt.close(fig)
    print(f"  Saved: {out_path}")


# ---------------------------------------------------------------------------
# Figure 2: Algebra effect estimate across designs
# ---------------------------------------------------------------------------

def plot_algebra_effect(effects: dict, out_path: Path):
    designs = get_ordered_designs(list(effects.keys()))

    betas = []
    names = []
    for name in designs:
        eff = effects[name]
        labels = eff.get("labels", COMP_LABELS)
        if "Algebra" not in labels:
            continue
        j = labels.index("Algebra")
        beta_ols = eff.get("beta_ols", [])
        if j < len(beta_ols):
            betas.append(beta_ols[j])
            names.append(name)

    fig, ax = plt.subplots(figsize=(7, 4.5))

    colors = []
    for n in names:
        if n == "CE_phi_tuned":
            colors.append("red")
        elif n == "random":
            colors.append("gray")
        elif n == "greedy_rep_pair":
            colors.append("orange")
        else:
            colors.append("steelblue")

    display_names = [plot_label(n) for n in names]

    bars = ax.barh(display_names, betas, color=colors, edgecolor="black")

    # Annotate values
    for bar, val in zip(bars, betas):
        if abs(val) < 1e-6:
            ax.text(0.1, bar.get_y() + bar.get_height() / 2,
                    "not selected", va="center", fontsize=9, color="gray")
        else:
            offset = -0.3 if val < 0 else 0.1
            ax.text(val + offset, bar.get_y() + bar.get_height() / 2,
                    f"{val:+.2f}", va="center", fontsize=9,
                    ha="right" if val < 0 else "left")

    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel(r"$\hat{\beta}_{OLS}$ for Algebra component (accuracy %)")
    ax.set_title("Estimated effect of Algebra component across designs")
    ax.invert_yaxis()  # Top to bottom
    ax.grid(True, alpha=0.3, axis="x")

    plt.tight_layout()
    plt.savefig(out_path)
    plt.close(fig)
    print(f"  Saved: {out_path}")


# ---------------------------------------------------------------------------
# Figure 3: Selection heatmap
# ---------------------------------------------------------------------------

# def plot_selection_heatmap(effects: dict, out_path: Path):
#     designs = get_ordered_designs(list(effects.keys()))

#     # Build matrix: rows = components, cols = designs
#     mat = np.zeros((len(COMP_LABELS), len(designs)))
#     for di, name in enumerate(designs):
#         eff = effects[name]
#         labels = eff.get("labels", COMP_LABELS)
#         beta_ols = eff.get("beta_ols", [])
#         selected = set(eff.get("selected", []))
#         for ci, comp in enumerate(COMP_LABELS):
#             if comp in labels:
#                 j = labels.index(comp)
#                 if j in selected and j < len(beta_ols):
#                     mat[ci, di] = beta_ols[j]

#     fig, ax = plt.subplots(figsize=(8, 6))

#     vmax = max(abs(mat.min()), abs(mat.max()))
#     im = ax.imshow(mat, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")

#     # Ticks
#     ax.set_xticks(range(len(designs)))
#     ax.set_xticklabels([plot_label(d) for d in designs],
#                        rotation=45, ha="right")
#     ax.set_yticks(range(len(COMP_LABELS)))
#     ax.set_yticklabels(COMP_LABELS)

#     # Annotate nonzero cells
#     for i in range(len(COMP_LABELS)):
#         for j in range(len(designs)):
#             if abs(mat[i, j]) > 1e-6:
#                 text_color = "white" if abs(mat[i, j]) > 0.6 * vmax else "black"
#                 ax.text(j, i, f"{mat[i, j]:+.1f}",
#                         ha="center", va="center",
#                         color=text_color, fontsize=8)

#     cbar = plt.colorbar(im, ax=ax)
#     cbar.set_label(r"$\hat{\beta}_{OLS}$ (accuracy %)")

#     ax.set_title("Component selection and effect estimates across designs\n"
#                  "(empty cells = not selected by Lasso)")

#     plt.tight_layout()
#     plt.savefig(out_path)
#     plt.close(fig)
#     print(f"  Saved: {out_path}")

def plot_selection_heatmap(effects: dict, out_path: Path):
    """
    Heatmap of Lasso-selected main-effect coefficients with significance,
    SE, and a summary strip at the bottom (R^2 from Lasso+refit and
    SE ratio = max/min SE across selected components).

    Non-selected cells appear white and show no text. Selected cells
    show beta_ols with significance stars on line 1 and (SE) on line 2,
    with cell background color encoding beta_ols.
    """
    designs = get_ordered_designs(list(effects.keys()))

    sample = effects.get(designs[0], {}) if designs else {}
    if ("beta_ols" not in sample or "se_ols" not in sample
            or "p_ols" not in sample):
        print("  Skipping selection heatmap — se_ols / p_ols missing.")
        return

    n_comp = len(COMP_LABELS)
    n_des = len(designs)

    # Build matrices: selected cells carry beta/SE/p, non-selected are NaN
    beta_mat = np.full((n_comp, n_des), np.nan)
    se_mat   = np.full((n_comp, n_des), np.nan)
    p_mat    = np.full((n_comp, n_des), np.nan)
    selected_mask = np.zeros((n_comp, n_des), dtype=bool)

    for di, name in enumerate(designs):
        eff = effects[name]
        labels = eff.get("labels", COMP_LABELS)
        selected = set(eff.get("selected", []))
        beta_ols = eff.get("beta_ols", [])
        se_ols   = eff.get("se_ols", [])
        p_ols    = eff.get("p_ols", [])
        for ci, comp in enumerate(COMP_LABELS):
            if comp not in labels:
                continue
            j = labels.index(comp)
            if j in selected and j < len(beta_ols):
                beta_mat[ci, di] = beta_ols[j]
                se_mat[ci, di]   = se_ols[j] if j < len(se_ols) else np.nan
                p_mat[ci, di]    = p_ols[j]  if j < len(p_ols)  else np.nan
                selected_mask[ci, di] = True

    from mpl_toolkits.axes_grid1 import make_axes_locatable

    fig = plt.figure(figsize=(1.2 * n_des + 2.5, 0.55 * n_comp + 2.5))
    gs = fig.add_gridspec(
        2, 1,
        height_ratios=[n_comp, 2.2],
        hspace=0.06,
    )
    ax = fig.add_subplot(gs[0])
    ax_summary = fig.add_subplot(gs[1])

    # Color scale from selected cells only
    if np.any(selected_mask):
        vmax = float(np.nanmax(np.abs(beta_mat)))
    else:
        vmax = 1.0
    if vmax < 1e-9:
        vmax = 1.0

    # Display matrix: NaN rendered as white via a masked array
    display_mat = np.ma.masked_invalid(beta_mat)
    cmap = mpl.cm.RdBu_r.copy()
    cmap.set_bad(color="white")

    im = ax.imshow(display_mat, cmap=cmap, vmin=-vmax, vmax=vmax,
                    aspect="auto")

    ax.set_xticks([])
    ax.tick_params(axis="x", which="both", bottom=False, top=False,
                    labelbottom=False, labeltop=False)
    ax.set_yticks(range(n_comp))
    ax.set_yticklabels(COMP_LABELS, fontsize=10)

    # Annotate selected cells with beta + stars / (SE)
    for ci in range(n_comp):
        for di in range(n_des):
            if not selected_mask[ci, di]:
                continue
            b  = beta_mat[ci, di]
            se = se_mat[ci, di]
            pv = p_mat[ci, di]
            stars = _stars_plain(pv) if not np.isnan(pv) else ""
            text_color = "white" if abs(b) > 0.6 * vmax else "black"
            if not np.isnan(se):
                label = f"{b:+.2f}{stars}\n({se:.2f})"
            else:
                label = f"{b:+.2f}{stars}"
            ax.text(di, ci, label,
                    ha="center", va="center",
                    color=text_color, fontsize=10.5, linespacing=1.1)

    # Light gridlines
    for ci in range(1, n_comp):
        ax.axhline(ci - 0.5, color="gray", lw=0.4, alpha=0.4)
    for di in range(1, n_des):
        ax.axvline(di - 0.5, color="gray", lw=0.4, alpha=0.4)

    # Colorbar
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size="3%", pad=0.12)
    cbar = plt.colorbar(im, cax=cax)
    cbar.set_label(r"$\hat\beta_{\mathrm{refit}}$  (accuracy %)",
                    fontsize=10)

    ax.set_title(
        "Lasso-selected main effects with OLS-refit significance and SE\n"
        "(empty cells = not selected by Lasso; "
        "stars: $^{***}\\,p<0.001$, $^{**}\\,p<0.01$, "
        "$^{*}\\,p<0.05$, $^{.}\\,p<0.10$)",
        fontsize=11, pad=12,
    )

    # --- Summary strip: R^2 (Lasso+refit) and SE ratio over selected ---
    r2_vals    = []
    ratio_vals = []
    for name in designs:
        eff = effects[name]
        r2 = eff.get("r_squared", float("nan"))   # Lasso+refit R^2
        sel = eff.get("selected", [])
        ses = eff.get("se_ols", [])
        # SE ratio over SELECTED components only (since unselected are 0)
        positive_ses = [ses[j] for j in sel
                         if j < len(ses) and ses[j] > 1e-9]
        if len(positive_ses) >= 2:
            ratio = max(positive_ses) / min(positive_ses)
        else:
            ratio = float("nan")
        r2_vals.append(r2)
        ratio_vals.append(ratio)

    summary_mat = np.zeros((2, n_des))
    ax_summary.imshow(summary_mat, cmap="Greys", vmin=0, vmax=1, aspect="auto")

    design_labels = [plot_label(d) for d in designs]
    ax_summary.set_xticks(range(n_des))
    ax_summary.set_xticklabels(design_labels, rotation=0, ha="center",
                                fontsize=10)
    ax_summary.set_yticks([0, 1])
    ax_summary.set_yticklabels([r"$R^2$ (refit)", r"SE ratio"], fontsize=10)

    for di in range(n_des):
        r2_val = r2_vals[di]
        if np.isnan(r2_val):
            ax_summary.text(di, 0, "---", ha="center", va="center",
                             fontsize=9.5)
        else:
            ax_summary.text(di, 0, f"{r2_val:.3f}", ha="center", va="center",
                             fontsize=9.5)
        ratio_val = ratio_vals[di]
        if np.isnan(ratio_val):
            txt = "---"
        else:
            txt = f"{ratio_val:.2f}"
        ax_summary.text(di, 1, txt, ha="center", va="center",
                         fontsize=9.5, fontweight="bold")

    for spine in ax_summary.spines.values():
        spine.set_edgecolor("black")
        spine.set_linewidth(1.0)
    ax_summary.tick_params(axis="both", which="both", length=0)
    for di in range(1, n_des):
        ax_summary.axvline(di - 0.5, color="gray", lw=0.5)
    ax_summary.axhline(0.5, color="gray", lw=0.5)

    plt.tight_layout()
    plt.savefig(out_path)
    plt.close(fig)
    print(f"  Saved: {out_path}")
# ---------------------------------------------------------------------------
# Figure 4: Validation gap bar chart
# ---------------------------------------------------------------------------

# def plot_validation_gap(val_rows: list[dict], out_path: Path):
#     if not val_rows:
#         print("  Skipping validation plot — no Phase 5 data.")
#         return

#     # Drop excluded designs
#     val_rows = [r for r in val_rows if r["design"] not in EXCLUDED_DESIGNS]
#     if not val_rows:
#         print("  Skipping validation plot — no non-excluded designs.")
#         return

#     baseline = float(val_rows[0]["baseline_accuracy"])

#     # Sort by gap (descending)
#     val_sorted = sorted(val_rows, key=lambda x: -float(x["gap_pos_minus_neg"]))

#     names = [row["design"] for row in val_sorted]
#     pos = [float(row["positive_accuracy"]) for row in val_sorted]
#     neg = [float(row["negative_accuracy"]) for row in val_sorted]
#     gaps = [float(row["gap_pos_minus_neg"]) for row in val_sorted]
#     pos_comps = [row.get("positive_components", "") for row in val_sorted]
#     neg_comps = [row.get("negative_components", "") for row in val_sorted]

#     # Wider figure to accommodate component annotations on the right panel
#     fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6),
#                                     gridspec_kw={"width_ratios": [1.0, 1.4]})

#     # -----------------------------------------------------------------
#     # Left panel: grouped bars for Pos / Neg vs. baseline
#     # -----------------------------------------------------------------
#     x = np.arange(len(names))
#     width = 0.35

#     display_names = [plot_label(n) for n in names]

#     ax1.bar(x - width/2, pos, width, label="Positive prompt",
#             color="steelblue", edgecolor="black")
#     ax1.bar(x + width/2, neg, width, label="Negative prompt",
#             color="lightcoral", edgecolor="black")
#     ax1.axhline(baseline, color="black", linestyle="--", lw=1,
#                 label=f"Baseline ({baseline:.1f}%)")

#     ax1.set_xticks(x)
#     ax1.set_xticklabels(display_names, rotation=30, ha="right", fontsize=9)
#     ax1.set_ylabel("Accuracy on train split (%)")
#     ax1.set_title("Validation: predicted best vs. worst prompts")
#     ax1.legend(loc="lower left", fontsize=9)
#     ax1.grid(True, alpha=0.3, axis="y")

#     # -----------------------------------------------------------------
#     # Right panel: gap bar chart with per-design component annotations
#     # -----------------------------------------------------------------
#     colors = ["red" if n == "CE_phi_tuned" else "steelblue" for n in names]
#     bar_positions = np.arange(len(names))
#     ax2.barh(bar_positions, gaps, color=colors, edgecolor="black")
#     ax2.axvline(0, color="black", lw=0.8)
#     ax2.set_xlabel(r"Accuracy gap: Positive $-$ Negative (%)")
#     ax2.set_title("Predictive correctness and component composition")
#     ax2.set_yticks(bar_positions)
#     ax2.set_yticklabels(display_names, fontsize=9)
#     ax2.invert_yaxis()
#     ax2.grid(True, alpha=0.3, axis="x")

#     # Extend the right xlim so the annotation column has room
#     gap_lo = min(0, min(gaps))
#     gap_hi = max(0, max(gaps))
#     span = max(gap_hi - gap_lo, 1.0)
#     text_x = gap_hi + 0.15 * span  # anchor for annotation column
#     ax2.set_xlim(gap_lo - 0.1 * span, text_x + 1.0 * span)

#     # Gap values and component annotations
#     for i, (g, pc, nc) in enumerate(zip(gaps, pos_comps, neg_comps)):
#         # Gap value, placed just past the bar end
#         offset = 0.02 * span if g >= 0 else -0.02 * span
#         ha_gap = "left" if g >= 0 else "right"
#         ax2.text(g + offset, i, f"{g:+.1f}",
#                  va="center", ha=ha_gap, fontsize=9,
#                  fontweight="bold")

#         # Component sets in a fixed right-side column, color-coded
#         ax2.text(text_x, i - 0.18,
#                  f"+: {{{pc}}}" if pc else "+: $\\emptyset$",
#                  color="steelblue", fontsize=7,
#                  va="center", ha="left", family="monospace")
#         ax2.text(text_x, i + 0.18,
#                  f"−: {{{nc}}}" if nc else "−: $\\emptyset$",
#                  color="firebrick", fontsize=7,
#                  va="center", ha="left", family="monospace")

#     # Draw a light vertical guide at the annotation anchor
#     ax2.axvline(text_x - 0.02 * span, color="gray", lw=0.4, alpha=0.4)

#     plt.tight_layout()
#     plt.savefig(out_path, bbox_inches="tight")
#     plt.close(fig)
#     print(f"  Saved: {out_path}")

# ---------------------------------------------------------------------------
# Figure: Validation — Δ+ / Δ− / Gap bars (multi-seed)
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Figure: Validation Δ+ / Δ− bars (multi-seed, single panel)
# ---------------------------------------------------------------------------

def plot_validation_bargap(val_ms: dict, out_path: Path):
    if not val_ms:
        print("  Skipping validation plot — no multi-seed data.")
        return

    # Use canonical DESIGN_ORDER (same ordering as all other figures/tables)
    designs = get_ordered_designs(list(val_ms.keys()))
    if not designs:
        print("  Skipping validation plot — no non-excluded designs.")
        return

    pd_m   = [val_ms[d]["pos_delta_mean"] for d in designs]
    pd_se  = [val_ms[d]["pos_delta_se"]   for d in designs]
    nd_m   = [val_ms[d]["neg_delta_mean"] for d in designs]
    nd_se  = [val_ms[d]["neg_delta_se"]   for d in designs]
    display_names = [plot_label(d) for d in designs]
    base_mean = float(np.mean([val_ms[d]["baseline_mean"] for d in designs]))
    n_seeds = val_ms[designs[0]]["n_seeds"]

    fig, ax = plt.subplots(
        figsize=(10, max(4.0, 0.55 * len(designs) + 2.0))
    )

    y = np.arange(len(designs))
    h = 0.38

    ax.barh(y - h/2, pd_m, height=h, xerr=pd_se,
            color="steelblue", edgecolor="black",
            label=r"$\Delta_{+}$: positive prompt $-$ baseline",
            error_kw=dict(ecolor="black", capsize=2.5, elinewidth=0.9),
            zorder=2)
    ax.barh(y + h/2, nd_m, height=h, xerr=nd_se,
            color="lightcoral", edgecolor="black",
            label=r"$\Delta_{-}$: baseline $-$ negative prompt",
            error_kw=dict(ecolor="black", capsize=2.5, elinewidth=0.9),
            zorder=2)
    ax.axvline(0, color="black", lw=0.8, zorder=1)

    x_max = max(max(p + s for p, s in zip(pd_m, pd_se)),
                max(n + s for n, s in zip(nd_m, nd_se)))
    x_min = min(min(p - s for p, s in zip(pd_m, pd_se)),
                min(n - s for n, s in zip(nd_m, nd_se)), 0)
    span = max(x_max - x_min, 1.0)
    pad  = 0.02 * span
    for i, (pm, ps, nm, ns) in enumerate(zip(pd_m, pd_se, nd_m, nd_se)):
        # Label on the right end of each bar (handles negative bars correctly)
        pm_x = pm + ps + pad if pm >= 0 else pm - ps - pad
        pm_ha = "left" if pm >= 0 else "right"
        ax.text(pm_x, i - h/2, f"{pm:+.2f}±{ps:.2f}",
                va="center", ha=pm_ha, fontsize=9)

        nm_x = nm + ns + pad if nm >= 0 else nm - ns - pad
        nm_ha = "left" if nm >= 0 else "right"
        ax.text(nm_x, i + h/2, f"{nm:+.2f}±{ns:.2f}",
                va="center", ha=nm_ha, fontsize=9)

    has_negative = x_min < 0
    left_margin  = 0.18 * span if has_negative else 0.05 * span
    right_margin = 0.22 * span

    ax.set_xlim(x_min - left_margin, x_max + right_margin)
    ax.set_yticks(y)
    ax.set_yticklabels(display_names, fontsize=11)
    ax.invert_yaxis()
    ax.set_xlabel(r"Accuracy change from baseline (\%)", fontsize=11)
    # ax.set_title(
    #     rf"Validation across $S={n_seeds}$ seeds (mean $\pm$ SE). "
    #     rf"Baseline $\approx {base_mean:.1f}\%$; "
    #     r"both $\Delta_{+}, \Delta_{-} > 0 \Rightarrow$ correct screening",
    #     fontsize=11, pad=10,
    # )
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02),
              ncol=2, fontsize=10, frameon=True, columnspacing=2.5)
    ax.grid(True, alpha=0.3, axis="x")

    plt.tight_layout()
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out_path}")

# ---------------------------------------------------------------------------
# Figure 4: Selected two-way interactions by design (horizontal bar chart)
# ---------------------------------------------------------------------------

def plot_interaction_bars(interactions: dict, out_path: Path):
    """
    Horizontal bar chart of all selected two-way interactions, grouped by
    design. Each design appears as a labeled header followed by its selected
    interactions; bars are colored red (negative/harmful) or blue
    (positive/helpful).
    """
    if not interactions:
        print("  Skipping interaction bar plot — no interaction data.")
        return

    designs = get_ordered_designs(list(interactions.keys()))

    # Collect (design, label, beta, concurrence) for all selected interactions
    rows = []
    for d in designs:
        sel = interactions[d].get("selected_interactions", [])
        if not sel:
            continue
        sel_sorted = sorted(sel, key=lambda r: -abs(r["beta_ols"]))
        for rec in sel_sorted:
            rows.append((d, rec["label"], rec["beta_ols"], rec["concurrence"]))

    if not rows:
        print("  Skipping interaction bar plot — no design selected any interactions.")
        return

    # Build y-positions. We reserve a row of height ~0.6 above each design's
    # first bar for the design name header.
    #
    # Layout (top to bottom):
    #   [design 1 header]    y = 0
    #   [bar]                y = 1
    #   [bar]                y = 2
    #   [design 2 header]    y = 3.4
    #   [bar]                y = 4.4
    #   ...
    HEADER_GAP = 1.4   # vertical space allocated for a header line
    BAR_GAP    = 1.0   # vertical space per bar

    bar_y       = []   # y-positions of bars
    bar_betas   = []
    bar_labels  = []
    header_y    = {}   # design -> y of its header line

    cur_y = 0.4   # small top padding so the first header isn't clipped
    prev_design = None

    for design, label, beta, lam in rows:
        if design != prev_design:
            # New design group: place a header at cur_y, then bars below
            header_y[design] = cur_y
            cur_y += HEADER_GAP
            prev_design = design

        bar_y.append(cur_y)
        bar_betas.append(beta)
        bar_labels.append(f"{label.replace(':', ' × ')}  (λ={lam})")
        cur_y += BAR_GAP

    n_bars = len(bar_y)
    n_groups = len(header_y)

    # Color bars by sign
    colors = ["#c0392b" if b < 0 else "#2980b9" for b in bar_betas]

    # Figure height: scale with content
    fig_h = max(3.5, 0.45 * n_bars + 0.45 * n_groups + 1.0)
    fig, ax = plt.subplots(figsize=(9, fig_h))

    ax.barh(bar_y, bar_betas, height=0.7,
            color=colors, edgecolor="black", linewidth=0.6)

    # Annotate beta values at the end of each bar
    max_abs = max(abs(b) for b in bar_betas)
    for y, beta in zip(bar_y, bar_betas):
        offset = 0.04 * max_abs
        if beta >= 0:
            ax.text(beta + offset, y, f"{beta:+.2f}",
                    va="center", ha="left", fontsize=9)
        else:
            ax.text(beta - offset, y, f"{beta:+.2f}",
                    va="center", ha="right", fontsize=9)

    # Draw a faint horizontal separator line between groups, and place each
    # design name as a header above its first bar
    for d, y in header_y.items():
        # Header label: place at the left edge of the plot area, above the bar row
        ax.text(0, y, plot_label(d), va="center", ha="center",
                fontsize=11, fontweight="bold",
                bbox=dict(facecolor="#f2f2f2", edgecolor="#888888",
                          boxstyle="round,pad=0.3"))
        # Faint horizontal rule under the header
        ax.axhline(y + 0.55, color="#cccccc", linewidth=0.6, linestyle=":")

    # Vertical zero line
    ax.axvline(0, color="black", linewidth=0.8)

    # Y-axis: only the bars get tick labels (not the header rows)
    ax.set_yticks(bar_y)
    ax.set_yticklabels(bar_labels, fontsize=9)
    ax.invert_yaxis()  # First group at the top

    # Hide y-axis spine to keep the focus on the bars
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.set_xlabel(r"$\hat{\beta}_{OLS}$ for interaction term (accuracy %)")
    ax.set_title("Selected two-way interactions by design", pad=18)

    ax.grid(True, axis="x", alpha=0.3)
    ax.set_axisbelow(True)

    # Symmetric x-limits with a bit of padding for value labels
    xlim = max_abs * 1.35
    ax.set_xlim(-xlim, xlim)

    plt.tight_layout()
    plt.savefig(out_path)
    plt.close(fig)
    print(f"  Saved: {out_path}")

# ---------------------------------------------------------------------------
# Figure 4: Two-Way Interaction Plots (only if any interactions selected)
# ---------------------------------------------------------------------------

def _load_design_matrix_csv(design_name: str) -> np.ndarray:
    """Load design matrix from casestudy_output/design_<name>.csv."""
    fpath = DESIGN_DIR / f"design_{design_name}.csv"
    if not fpath.exists():
        raise FileNotFoundError(f"Design CSV not found: {fpath}")
    rows = []
    with open(fpath) as f:
        reader = csv.DictReader(f)
        for row in reader:
            rows.append([int(row[label]) for label in COMP_LABELS])
    return np.array(rows, dtype=float)


def _load_response_csv(design_name: str) -> np.ndarray:
    """Load response y vector from experiment_output/y_<name>.csv."""
    fpath = EXPERIMENT_DIR / f"y_{design_name}.csv"
    if not fpath.exists():
        raise FileNotFoundError(f"Response CSV not found: {fpath}")
    y = []
    with open(fpath) as f:
        reader = csv.DictReader(f)
        for row in reader:
            y.append(float(row["accuracy"]))
    return np.array(y)


# Matplotlib tab palette — distinct colors for up to ~10 designs
_DESIGN_COLORS = {
    # --- CE-Phi_BCD family (reds/oranges-red) ---
    "CE_phi_tuned_3":  "#8B0000",  # dark red
    "CE_phi_tuned_4":  "#d62728",  # red
    "CE_phi_tuned_5":  "#ff6b6b",  # light red / salmon
    "CE_phi_default":  "#fdae61",  # warm orange (default variant, same family)

    # --- CE other criteria (blues/teals) ---
    "CE_Essq":         "#1f77b4",  # blue            (UE(s^2))
    "CE_phip":         "#17becf",  # cyan            (Phi_p)

    # --- CE V-family (purples) ---
    "CE_V1":           "#9467bd",  # purple
    "CE_V2":           "#c994c7",  # light purple / lavender

    # --- Classical / reference design (green) ---
    "BIBD":            "#2ca02c",  # green

    # --- Baselines (neutral) ---
    "greedy_rep_pair": "#7f7f7f",  # gray
    "random":          "#000000",  # black
}

def _color_for(design_name: str, fallback_idx: int = 0) -> str:
    if design_name in _DESIGN_COLORS:
        return _DESIGN_COLORS[design_name]
    # fallback: matplotlib tab10 cycle
    return f"C{fallback_idx % 10}"

def plot_interaction_panels_alone(interactions: dict, out_path: Path):
    """
    Classic DOE interaction plots for every selected two-way interaction.

    For each (design, interaction) pair we fit a small marginal OLS
        y ~ 1 + x_i + x_j + x_i * x_j
    and plot two lines: one for x_j=0 and one for x_j=1, both as functions
    of x_i in {0,1}. Parallel lines indicate no marginal interaction;
    crossing or diverging lines indicate the interaction direction.

    NOTE: The plotted lines come from the small marginal model (only the
    two factors of interest), but the beta_ij value annotated in each
    title is the JOINT-MODEL coefficient from all_interactions.json
    (i.e.\\ the same coefficient reported in Table 4). The two estimates
    can differ because the joint model controls for the other 13 main
    effects while the marginal model does not. The marginal projection
    is used purely for visualization; the joint estimate is the one used
    in the screening decision.

    All selected interactions across all (non-excluded) designs are laid
    out in a single grid figure (2 columns).
    """
    designs = get_ordered_designs(list(interactions.keys()))

    panels = []
    for design_name in designs:
        sel = interactions[design_name].get("selected_interactions", [])
        for rec in sel:
            panels.append((design_name, rec))

    if not panels:
        print("  No selected interactions to plot — skipping fig4.")
        return

    n_panels = len(panels)
    n_cols = 2 if n_panels > 1 else 1
    n_rows = (n_panels + n_cols - 1) // n_cols

    fig, axes = plt.subplots(n_rows, n_cols,
                              figsize=(5.5 * n_cols, 4.2 * n_rows),
                              squeeze=False)

    for k, (design_name, rec) in enumerate(panels):
        row, col = k // n_cols, k % n_cols
        ax = axes[row, col]

        try:
            X = _load_design_matrix_csv(design_name)
            y = _load_response_csv(design_name)
        except FileNotFoundError as e:
            ax.text(0.5, 0.5, f"Data not found:\n{e}",
                    ha="center", va="center", transform=ax.transAxes)
            ax.set_axis_off()
            continue

        i, j = rec["i"], rec["j"]
        x_i = X[:, i]
        x_j = X[:, j]

        # Marginal OLS: intercept + main_i + main_j + interaction
        X_small = np.column_stack([np.ones(len(y)), x_i, x_j, x_i * x_j])
        coef, _, _, _ = np.linalg.lstsq(X_small, y, rcond=None)
        b0, bi, bj, bij = coef

        # Predicted means at the four corners of the (x_i, x_j) square
        y00 = b0
        y10 = b0 + bi
        y01 = b0 + bj
        y11 = b0 + bi + bj + bij

        x_axis = [0, 1]
        ax.plot(x_axis, [y00, y10],
                "o-", color="steelblue", linewidth=2.2, markersize=11,
                label=f"{rec['label_j']} = 0")
        ax.plot(x_axis, [y01, y11],
                "s--", color="darkorange", linewidth=2.2, markersize=11,
                label=f"{rec['label_j']} = 1")

        # Annotate the four predicted means next to their markers
        for xx, yy in zip([0, 1], [y00, y10]):
            ax.annotate(f"{yy:.1f}", (xx, yy),
                        textcoords="offset points", xytext=(8, -4),
                        fontsize=9, color="steelblue")
        for xx, yy in zip([0, 1], [y01, y11]):
            ax.annotate(f"{yy:.1f}", (xx, yy),
                        textcoords="offset points", xytext=(8, 6),
                        fontsize=9, color="darkorange")

        ax.set_xticks([0, 1])
        ax.set_xticklabels([f"{rec['label_i']}\n= 0", f"{rec['label_i']}\n= 1"])
        ax.set_xlim(-0.25, 1.25)
        ax.set_ylabel("Predicted accuracy (%)")

        # Title carries the design, the pair, the concurrence, and the
        # JOINT-MODEL beta_ols (from the all_interactions.json), NOT the
        # marginal beta from the small refit. This keeps the value shown
        # consistent with Table 4 / the interaction comparison CSV.
        design_label = plot_label(design_name)
        ax.set_title(
            f"{design_label}\n"
            f"{rec['label_i']} × {rec['label_j']}  "
            f"($\\lambda_{{ij}}$={rec['concurrence']}, "
            f"$\\hat\\beta_{{ij}}$={rec['beta_ols']:+.2f})",
            fontsize=11,
        )
        ax.legend(loc="best", fontsize=9, framealpha=0.9)
        ax.grid(True, alpha=0.3)

    # Hide any unused subplot panels
    for k in range(n_panels, n_rows * n_cols):
        row, col = k // n_cols, k % n_cols
        axes[row, col].set_axis_off()

    plt.tight_layout()
    plt.savefig(out_path)
    plt.close(fig)
    print(f"  Saved: {out_path}  ({n_panels} panel(s))")
    
# def plot_interaction_panels(interactions: dict, out_path: Path, top_k: int = 5):
#     """
#     Top-K most frequently selected two-way interactions across ALL designs.
#     Each panel overlays every design that selected the interaction,
#     color-coded by design.

#     For each (design, interaction) pair we fit a small marginal OLS
#         y ~ 1 + x_i + x_j + x_i * x_j
#     and plot two lines: one for x_j=0 (solid) and one for x_j=1 (dashed),
#     both as functions of x_i in {0,1}. Parallel lines indicate no marginal
#     interaction; crossing or diverging lines indicate interaction direction.

#     NOTE: Plotted lines come from the marginal 4-parameter fit. The
#     \\hat\\beta_{ij} shown in each legend entry is the JOINT-MODEL
#     coefficient from all_interactions.json (matches Table 4), which
#     controls for the other 13 main effects. The marginal projection is
#     used purely for visualization; the joint estimate is what drives the
#     screening decision. The two can differ in magnitude but usually agree
#     in sign.
#     """
#     if not interactions:
#         print("  Skipping interaction panels — no interaction data.")
#         return

#     # Use ALL designs (do NOT apply EXCLUDED_DESIGNS) so denominators
#     # match the selection-consistency console output.
#     all_designs = list(interactions.keys())
#     n_total = len(all_designs)

#     # Collect (i, j) -> { design_name: record }
#     by_pair = {}
#     for d in all_designs:
#         sel = interactions[d].get("selected_interactions", [])
#         for rec in sel:
#             key = (rec["i"], rec["j"])
#             by_pair.setdefault(key, {})[d] = rec

#     if not by_pair:
#         print("  Skipping interaction panels — no design selected any.")
#         return

#     # Rank by (# designs selecting, then alphabetical by label)
#     def _rank_key(kv):
#         key, recs = kv
#         rep = next(iter(recs.values()))
#         label = f"{rep['label_i']}:{rep['label_j']}"
#         return (-len(recs), label)

#     ranked = sorted(by_pair.items(), key=_rank_key)
#     top = ranked[:top_k]

#     n_panels = len(top)
#     n_cols = 2 if n_panels > 1 else 1
#     n_rows = (n_panels + n_cols - 1) // n_cols

#     fig, axes = plt.subplots(n_rows, n_cols,
#                               figsize=(6.5 * n_cols, 4.6 * n_rows),
#                               squeeze=False)

#     # Order designs within each panel by DESIGN_ORDER position,
#     # falling back to alphabetical.
#     def _design_sort_key(name):
#         if name in DESIGN_ORDER:
#             return (0, DESIGN_ORDER.index(name))
#         return (1, name)

#     for panel_idx, (pair_key, recs) in enumerate(top):
#         row, col = panel_idx // n_cols, panel_idx % n_cols
#         ax = axes[row, col]

#         ordered_contrib = sorted(recs.keys(), key=_design_sort_key)
#         any_rec = next(iter(recs.values()))
#         i_idx, j_idx = pair_key
#         label_i, label_j = any_rec["label_i"], any_rec["label_j"]

#         for color_idx, d in enumerate(ordered_contrib):
#             try:
#                 X = _load_design_matrix_csv(d)
#                 y = _load_response_csv(d)
#             except FileNotFoundError:
#                 continue

#             x_i = X[:, i_idx]
#             x_j = X[:, j_idx]

#             # Marginal OLS: intercept + main_i + main_j + interaction
#             X_small = np.column_stack([np.ones(len(y)), x_i, x_j, x_i * x_j])
#             coef, _, _, _ = np.linalg.lstsq(X_small, y, rcond=None)
#             b0, bi, bj, bij = coef

#             # Predicted means at the four corners of the (x_i, x_j) square
#             y00 = b0
#             y10 = b0 + bi
#             y01 = b0 + bj
#             y11 = b0 + bi + bj + bij

#             color = _color_for(d, fallback_idx=color_idx)
#             rec = recs[d]
#             design_label = plot_label(d)

#             # Solid: x_j = 0
#             ax.plot([0, 1], [y00, y10],
#                     "-o", color=color, linewidth=2.0, markersize=8,
#                     label=f"{design_label}  "
#                           f"($\\hat\\beta_{{ij}}$={rec['beta_ols']:+.2f}, "
#                           f"$\\lambda$={rec['concurrence']})")
#             # Dashed: x_j = 1 (same color, no extra legend entry)
#             ax.plot([0, 1], [y01, y11],
#                     "--s", color=color, linewidth=2.0, markersize=8,
#                     label="_nolegend_")

#         ax.set_xticks([0, 1])
#         ax.set_xticklabels([f"{label_i} = 0", f"{label_i} = 1"])
#         ax.set_xlim(-0.25, 1.25)
#         ax.set_ylabel("Predicted accuracy (\\%)")
#         ax.set_title(
#             f"{label_i} $\\times$ {label_j}  "
#             f"(selected by {len(recs)} / {n_total} designs)",
#             fontsize=11,
#         )
#         ax.grid(True, alpha=0.3)
#         ax.legend(loc="best", fontsize=8, framealpha=0.9)

#     for k in range(n_panels, n_rows * n_cols):
#         row, col = k // n_cols, k % n_cols
#         axes[row, col].set_axis_off()

#     fig.suptitle(
#         f"Top {n_panels} most-frequently-selected two-way interactions  "
#         f"(solid: {{$x_j=0$}},  dashed: $x_j=1$;  color = design)",
#         fontsize=11, y=1.00,
#     )
#     plt.tight_layout()
#     plt.savefig(out_path)
#     plt.close(fig)
#     print(f"  Saved: {out_path}  ({n_panels} panel(s))")

def plot_interaction_panels(interactions: dict, effects: dict,
                             out_path: Path, top_k: int = 5):
    """
    Top-K most frequently selected two-way interactions across ALL designs.
    Each panel overlays every design that selected the interaction.

    The four corner heights for each design use the Phase 4 stored
    coefficients (no refitting):
        y00 = y_mean
        y10 = y_mean + beta_i              (from beta_full_ols)
        y01 = y_mean + beta_j              (from beta_full_ols)
        y11 = y_mean + beta_i + beta_j + beta_ij
                                            (beta_ij from selected_interactions)

    The slope difference between the two lines equals beta_ij by construction,
    so the visual non-parallelism matches the legend value exactly. Note that
    beta_i, beta_j come from the mains-only no-intercept OLS fit, while
    beta_ij comes from the joint mains+interactions fit; for plotting
    purposes this is a visualization choice, not a refit.
    """
    if not interactions:
        print("  Skipping interaction panels — no interaction data.")
        return

    all_designs = list(interactions.keys())
    n_total = len(all_designs)

    # Collect (i, j) -> { design_name: record }
    by_pair = {}
    for d in all_designs:
        sel = interactions[d].get("selected_interactions", [])
        for rec in sel:
            key = (rec["i"], rec["j"])
            by_pair.setdefault(key, {})[d] = rec

    if not by_pair:
        print("  Skipping interaction panels — no design selected any.")
        return

    # Rank by (# designs selecting, then alphabetical by label)
    def _rank_key(kv):
        key, recs = kv
        rep = next(iter(recs.values()))
        label = f"{rep['label_i']}:{rep['label_j']}"
        return (-len(recs), label)

    ranked = sorted(by_pair.items(), key=_rank_key)
    top = ranked[:top_k]

    n_panels = len(top)
    n_cols = 2 if n_panels > 1 else 1
    n_rows = (n_panels + n_cols - 1) // n_cols

    fig, axes = plt.subplots(n_rows, n_cols,
                              figsize=(6.5 * n_cols, 4.6 * n_rows),
                              squeeze=False)

    def _design_sort_key(name):
        if name in DESIGN_ORDER:
            return (0, DESIGN_ORDER.index(name))
        return (1, name)

    for panel_idx, (pair_key, recs) in enumerate(top):
        row, col = panel_idx // n_cols, panel_idx % n_cols
        ax = axes[row, col]

        ordered_contrib = sorted(recs.keys(), key=_design_sort_key)
        any_rec = next(iter(recs.values()))
        i_idx, j_idx = pair_key
        label_i, label_j = any_rec["label_i"], any_rec["label_j"]

        for color_idx, d in enumerate(ordered_contrib):
            eff = effects.get(d)
            if eff is None:
                continue
            beta_main = eff["beta_full_ols"]
            y_mean = eff["y_mean"]

            rec = recs[d]
            beta_i = beta_main[i_idx]
            beta_j = beta_main[j_idx]
            beta_ij = rec["beta_ols"]

            # Four corner heights
            y00 = y_mean
            y10 = y_mean + beta_i
            y01 = y_mean + beta_j
            y11 = y_mean + beta_i + beta_j + beta_ij

            color = _color_for(d, fallback_idx=color_idx)
            design_label = plot_label(d)

            ax.plot([0, 1], [y00, y10],
                    "-o", color=color, linewidth=2.0, markersize=8,
                    label=f"{design_label}  "
                          f"($\\hat\\beta_{{ij}}$={beta_ij:+.2f}, "
                          f"$\\lambda$={rec['concurrence']})")
            ax.plot([0, 1], [y01, y11],
                    "--s", color=color, linewidth=2.0, markersize=8,
                    label="_nolegend_")

        ax.set_xticks([0, 1])
        ax.set_xticklabels([f"{label_i} = 0", f"{label_i} = 1"])
        ax.set_xlim(-0.25, 1.25)
        ax.set_ylabel("Predicted accuracy (\\%)")
        ax.set_title(
            f"{label_i} $\\times$ {label_j}  "
            f"(selected by {len(recs)} / {n_total} designs)",
            fontsize=11,
        )
        ax.grid(True, alpha=0.3)
        ax.legend(loc="best", fontsize=8, framealpha=0.9)

    for k in range(n_panels, n_rows * n_cols):
        row, col = k // n_cols, k % n_cols
        axes[row, col].set_axis_off()

    fig.suptitle(
        f"Top {n_panels} most-frequently-selected two-way interactions  "
        f"(solid: $x_j=0$,  dashed: $x_j=1$;  color = design)",
        fontsize=11, y=1.00,
    )
    plt.tight_layout()
    plt.savefig(out_path)
    plt.close(fig)
    print(f"  Saved: {out_path}  ({n_panels} panel(s))")

# ---------------------------------------------------------------------------
# Figure 5: Forest plot of OLS refit significance (Lasso-selected only)
# ---------------------------------------------------------------------------

def plot_refit_forest(effects: dict, out_path: Path):
    """
    Multi-panel forest plot. One panel per (non-excluded) design that has
    at least one Lasso-selected component. Each panel shows the
    Lasso-selected components as points with horizontal +/- 2*SE error
    bars (approximate 95% CI), sorted by point estimate. Significant
    effects (p < 0.05) are drawn in red (negative) or blue (positive);
    non-significant ones in gray.
    """
    designs = get_ordered_designs(list(effects.keys()))
    sample = effects.get(designs[0], {}) if designs else {}
    if "se_ols" not in sample:
        print("  Skipping refit forest plot — se_ols not present in data.")
        return

    # Keep only designs with at least one selected component
    designs = [d for d in designs if len(effects[d].get("selected", [])) > 0]
    if not designs:
        print("  Skipping refit forest plot — no design selected any components.")
        return

    n_panels = len(designs)
    n_cols = 2 if n_panels > 1 else 1
    n_rows = (n_panels + n_cols - 1) // n_cols

    fig, axes = plt.subplots(n_rows, n_cols,
                              figsize=(6.2 * n_cols, 0.45 * 15 + 2.5),
                              squeeze=False)

    for k, design_name in enumerate(designs):
        row, col = k // n_cols, k % n_cols
        ax = axes[row, col]
        eff = effects[design_name]
        sel = eff["selected"]
        labels = eff.get("labels", COMP_LABELS)

        # Sort by beta (most negative at top, positive at bottom)
        sel_sorted = sorted(sel, key=lambda j: eff["beta_ols"][j])
        ys = list(range(len(sel_sorted)))
        betas = [eff["beta_ols"][j] for j in sel_sorted]
        ses   = [eff["se_ols"][j]   for j in sel_sorted]
        pvals = [eff["p_ols"][j]    for j in sel_sorted]
        names = [labels[j]          for j in sel_sorted]

        # Color by sign + significance
        colors = []
        for b, pv in zip(betas, pvals):
            if pv >= 0.05:
                colors.append("gray")
            elif b < 0:
                colors.append("tab:red")
            else:
                colors.append("tab:blue")

        # Draw error bars then points
        for y, b, se, c in zip(ys, betas, ses, colors):
            ax.errorbar(b, y, xerr=2 * se, fmt="none", ecolor=c,
                        elinewidth=1.6, capsize=3, zorder=2)
        ax.scatter(betas, ys, c=colors, s=55, edgecolor="black",
                   linewidth=0.6, zorder=3)

        # Annotate with beta value and stars
        for y, b, pv in zip(ys, betas, pvals):
            stars = _stars_plain(pv)
            txt = f"{b:+.2f}{stars}"
            ax.text(b + (0.3 if b >= 0 else -0.3), y, txt,
                    va="center",
                    ha="left" if b >= 0 else "right",
                    fontsize=8)

        ax.set_yticks(ys)
        ax.set_yticklabels(names, fontsize=9)
        ax.invert_yaxis()
        ax.axvline(0, color="black", lw=0.8, zorder=1)
        ax.set_xlabel(r"$\hat\beta_{\mathrm{refit}}$  (acc. %)")

        design_label = plot_label(design_name)
        ax.set_title(
            f"{design_label}   "
            f"(df = {eff.get('refit_df', '?')})",
            fontsize=11,
        )
        ax.grid(True, axis="x", alpha=0.3)

    # Hide unused panels
    for k in range(n_panels, n_rows * n_cols):
        row, col = k // n_cols, k % n_cols
        axes[row, col].set_axis_off()

    fig.suptitle(
        "OLS refit coefficients with $\\pm 2$ SE error bars  "
        "(Lasso-selected support, significance at $\\alpha = 0.05$: "
        "red = negative, blue = positive, gray = n.s.)",
        fontsize=11, y=1.00,
    )
    plt.tight_layout()
    plt.savefig(out_path)
    plt.close(fig)
    print(f"  Saved: {out_path}")


# ---------------------------------------------------------------------------
# Figure 6: Forest plot of full OLS coefficients (all 15 components)
# ---------------------------------------------------------------------------

def plot_full_ols_forest(effects: dict, out_path: Path):
    """
    Multi-panel forest plot. One panel per (non-excluded) design. Each
    panel shows all 15 components with point estimate and +/- 2*SE
    error bars from the full no-intercept OLS (no selection). Component
    order is fixed across panels (by COMP_LABELS) so the reader can
    compare effects vertically across designs.
    """
    designs = get_ordered_designs(list(effects.keys()))
    sample = effects.get(designs[0], {}) if designs else {}
    if "beta_full_ols" not in sample or "se_full_ols" not in sample:
        print("  Skipping full OLS forest — beta_full_ols / se_full_ols missing.")
        return

    n_panels = len(designs)
    n_cols = 2 if n_panels > 1 else 1
    n_rows = (n_panels + n_cols - 1) // n_cols

    fig, axes = plt.subplots(n_rows, n_cols,
                              figsize=(6.2 * n_cols, 0.38 * 15 + 2.0 + 1.2 * n_rows),
                              squeeze=False)

    # Shared y-axis: fixed component order
    ys = list(range(len(COMP_LABELS)))

    for k, design_name in enumerate(designs):
        row, col = k // n_cols, k % n_cols
        ax = axes[row, col]
        eff = effects[design_name]
        labels = eff.get("labels", COMP_LABELS)

        betas = [eff["beta_full_ols"][labels.index(c)] for c in COMP_LABELS]
        ses   = [eff["se_full_ols"][labels.index(c)]   for c in COMP_LABELS]
        pvals = [eff["p_full_ols"][labels.index(c)]    for c in COMP_LABELS]

        colors = []
        for b, pv in zip(betas, pvals):
            if pv >= 0.05:
                colors.append("lightgray")
            elif b < 0:
                colors.append("tab:red")
            else:
                colors.append("tab:blue")

        for y, b, se, c in zip(ys, betas, ses, colors):
            ax.errorbar(b, y, xerr=2 * se, fmt="none", ecolor=c,
                        elinewidth=1.4, capsize=3, zorder=2)
        ax.scatter(betas, ys, c=colors, s=45, edgecolor="black",
                   linewidth=0.5, zorder=3)

        # Significance stars inside panel
        for y, b, pv in zip(ys, betas, pvals):
            stars = _stars_plain(pv)
            if stars:
                offset = (max(abs(bb) + 2 * ss for bb, ss in zip(betas, ses))
                          * 0.08)
                ax.text(b + (offset if b >= 0 else -offset), y, stars,
                        va="center",
                        ha="left" if b >= 0 else "right",
                        fontsize=8, color="black")

        ax.set_yticks(ys)
        ax.set_yticklabels(COMP_LABELS, fontsize=8)
        ax.invert_yaxis()
        ax.axvline(0, color="black", lw=0.8, zorder=1)
        ax.set_xlabel(r"$\hat\beta_{\mathrm{full}}$  (acc. %)")

        design_label = plot_label(design_name)
        ax.set_title(
            f"{design_label}   "
            f"(df = {eff.get('full_df', '?')}, "
            f"$R^2$ = {eff.get('r_squared_full', 0):.3f})",
            fontsize=11,
        )
        ax.grid(True, axis="x", alpha=0.3)

    # Hide unused panels
    for k in range(n_panels, n_rows * n_cols):
        row, col = k // n_cols, k % n_cols
        axes[row, col].set_axis_off()

    fig.suptitle(
        "Full no-intercept OLS coefficients with $\\pm 2$ SE error bars  "
        "(all 15 components, no selection; "
        "red = negative significant, blue = positive significant, "
        "gray = n.s.)",
        fontsize=11, y=1.00,
    )
    plt.tight_layout()
    plt.savefig(out_path)
    plt.close(fig)
    print(f"  Saved: {out_path}")


# ---------------------------------------------------------------------------
# Figure 7: Full OLS Heatmap (coefficients + SE + significance)
# ---------------------------------------------------------------------------

def plot_full_ols_heatmap(effects: dict, out_path: Path):
    """
    Heatmap of full no-intercept OLS coefficients across designs.
    Rows are components, columns are designs. Cell background color
    encodes beta_full_ols (red = negative, blue = positive, white = zero).

    Each cell is annotated with two lines of text:
        beta** (or beta with lower significance marker)
        (SE)

    The bottom of the figure reports, per design:
        R^2       — R^2 of the full OLS
        SE ratio  — max(SE) / min(SE) across the 15 components

    These are the same two summary quantities that appear at the bottom
    of Table 6.
    """
    designs = get_ordered_designs(list(effects.keys()))

    sample = effects.get(designs[0], {}) if designs else {}
    if ("beta_full_ols" not in sample
            or "se_full_ols" not in sample
            or "p_full_ols" not in sample):
        print("  Skipping full OLS heatmap — se_full_ols / p_full_ols missing.")
        return

    n_comp = len(COMP_LABELS)
    n_des = len(designs)

    # Build matrices: beta, SE, p
    beta_mat = np.zeros((n_comp, n_des))
    se_mat   = np.zeros((n_comp, n_des))
    p_mat    = np.ones((n_comp, n_des))

    for di, name in enumerate(designs):
        eff = effects[name]
        labels = eff.get("labels", COMP_LABELS)
        b = eff.get("beta_full_ols", [])
        s = eff.get("se_full_ols", [])
        pv = eff.get("p_full_ols", [])
        for ci, comp in enumerate(COMP_LABELS):
            if comp not in labels:
                continue
            j = labels.index(comp)
            if j < len(b):
                beta_mat[ci, di] = b[j]
            if j < len(s):
                se_mat[ci, di] = s[j]
            if j < len(pv):
                p_mat[ci, di] = pv[j]

    # Figure layout: main heatmap + small summary strip below.
    # We put the colorbar at the right of the heatmap only (via
    # make_axes_locatable) so that the heatmap's plot box is shrunk
    # while the summary strip below retains the full width; then we
    # lock the summary strip's xlim to the heatmap's xlim so the
    # columns line up.
    from mpl_toolkits.axes_grid1 import make_axes_locatable

    fig = plt.figure(figsize=(1.3 * n_des + 3.5, 0.55 * n_comp + 2.5))
    gs = fig.add_gridspec(
        2, 1,
        height_ratios=[n_comp, 2.2],
        hspace=0.06,
    )
    ax = fig.add_subplot(gs[0])
    ax_summary = fig.add_subplot(gs[1])

    # Shared color scale (symmetric around zero)
    vmax = max(abs(beta_mat.min()), abs(beta_mat.max()))
    if vmax < 1e-9:
        vmax = 1.0
    im = ax.imshow(beta_mat, cmap="RdBu_r", vmin=-vmax, vmax=vmax,
                    aspect="auto")

    # Remove x-ticks entirely from the heatmap panel; design column
    # labels appear on the summary strip below.
    ax.set_xticks([])
    ax.tick_params(axis="x", which="both", bottom=False, top=False,
                    labelbottom=False, labeltop=False)

    ax.set_yticks(range(n_comp))
    ax.set_yticklabels(COMP_LABELS, fontsize=10)

    # Annotate each cell with two-line text: beta + stars / (SE)
    for ci in range(n_comp):
        for di in range(n_des):
            b = beta_mat[ci, di]
            se = se_mat[ci, di]
            pv = p_mat[ci, di]
            stars = _stars_plain(pv)

            # Pick text color based on cell darkness
            if abs(b) > 0.6 * vmax:
                text_color = "white"
            else:
                text_color = "black"

            label = f"{b:+.2f}{stars}\n({se:.2f})"
            ax.text(di, ci, label,
                    ha="center", va="center",
                    color=text_color, fontsize=8.3, linespacing=1.1)

    # Bold horizontal separators between components for readability
    for ci in range(1, n_comp):
        ax.axhline(ci - 0.5, color="white", lw=0.5, alpha=0.6)
    for di in range(1, n_des):
        ax.axvline(di - 0.5, color="white", lw=0.5, alpha=0.6)

    # Colorbar (uses make_axes_locatable so the main heatmap ax keeps
    # its footprint; the summary strip below will match ax's plot box
    # because we set ax_summary's xlim to ax's xlim explicitly after
    # both imshow calls.)
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size="3%", pad=0.12)
    cbar = plt.colorbar(im, cax=cax)
    cbar.set_label(r"$\hat\beta_{\mathrm{full}}$  (accuracy %)",
                    fontsize=10)

    ax.set_title(
        "Full no-intercept OLS: coefficients, standard errors, and "
        "significance\n"
        "(stars: $^{***}\\,p<0.001$, $^{**}\\,p<0.01$, "
        "$^{*}\\,p<0.05$, $^{.}\\,p<0.10$)",
        fontsize=11, pad=12,
    )

    # --- Summary strip at the bottom: R^2 and SE ratio ---
    r2_vals    = []
    ratio_vals = []
    for name in designs:
        eff = effects[name]
        r2 = eff.get("r_squared_full", float("nan"))
        ses = eff.get("se_full_ols", [])
        positive_ses = [s for s in ses if s > 1e-9]
        if len(positive_ses) >= 2:
            ratio = max(positive_ses) / min(positive_ses)
        else:
            ratio = float("nan")
        r2_vals.append(r2)
        ratio_vals.append(ratio)

    # Build a 2-row x n_des matrix for display (just use white background)
    summary_mat = np.zeros((2, n_des))  # all zeros -> all white under Greys
    ax_summary.imshow(summary_mat, cmap="Greys", vmin=0, vmax=1, aspect="auto")

    # Design labels at the BOTTOM of the summary strip (rotated)
    design_labels = [plot_label(d) for d in designs]
    ax_summary.set_xticks(range(n_des))
    ax_summary.set_xticklabels(design_labels, rotation=0, ha="center",
                                fontsize=10)
    ax_summary.set_yticks([0, 1])
    ax_summary.set_yticklabels([r"$R^2$", r"SE ratio"], fontsize=10)

    for di in range(n_des):
        ax_summary.text(di, 0, f"{r2_vals[di]:.3f}",
                         ha="center", va="center", fontsize=9.5)
        if np.isnan(ratio_vals[di]):
            txt = "---"
        else:
            txt = f"{ratio_vals[di]:.2f}"
        ax_summary.text(di, 1, txt,
                         ha="center", va="center", fontsize=9.5,
                         fontweight="bold")

    # Box around the summary strip
    for spine in ax_summary.spines.values():
        spine.set_edgecolor("black")
        spine.set_linewidth(1.0)

    # Hide summary tick marks
    ax_summary.tick_params(axis="both", which="both",
                            length=0)

    # Fine tune: thin separators inside summary
    for di in range(1, n_des):
        ax_summary.axvline(di - 0.5, color="gray", lw=0.5)
    ax_summary.axhline(0.5, color="gray", lw=0.5)

    plt.tight_layout()
    plt.savefig(out_path)
    plt.close(fig)
    print(f"  Saved: {out_path}")


def compute_top_components(eff: dict, source: str, k: int = 3):
    """
    Return (top_positive, top_negative) as lists of component names.

    source = "lasso":    rank Lasso-selected components by their refit coef
                          (only components in `selected`; others excluded)
    source = "full_ols": rank ALL 15 components by their full-OLS coef
    """
    labels = eff.get("labels", COMP_LABELS)

    if source == "lasso":
        sel = eff.get("selected", [])
        betas = eff.get("beta_ols", [])
        candidates = [(labels[j], betas[j]) for j in sel if j < len(betas)]
    elif source == "full_ols":
        betas = eff.get("beta_full_ols", [])
        candidates = [(labels[j], betas[j]) for j in range(len(betas))]
    else:
        raise ValueError(f"Unknown source: {source}")

    pos_sorted = sorted(candidates, key=lambda x: -x[1])
    neg_sorted = sorted(candidates, key=lambda x:  x[1])
    top_pos = [name for name, _ in pos_sorted[:k] if _ > 0]
    top_neg = [name for name, _ in neg_sorted[:k] if _ < 0]
    return top_pos, top_neg


def compute_overlap_diagnostic(effects: dict, val_ms: dict = None,
                                k: int = 3) -> list[dict]:
    """
    For each design, compute how much the Lasso-selected top-k and full-OLS
    top-k agree on positive and negative components.

    overlap_pos = |lasso_top_pos ∩ full_top_pos|   (0, 1, 2, or 3)
    overlap_neg = |lasso_top_neg ∩ full_top_neg|
    overlap_total = overlap_pos + overlap_neg      (0 to 6)

    If val_ms is provided, each row also carries the validation gap_mean
    and gap_se for that design.
    """
    designs = get_ordered_designs(list(effects.keys()))
    rows = []
    for d in designs:
        eff = effects[d]
        lasso_pos, lasso_neg = compute_top_components(eff, "lasso", k)
        full_pos,  full_neg  = compute_top_components(eff, "full_ols", k)

        ov_pos = len(set(lasso_pos) & set(full_pos))
        ov_neg = len(set(lasso_neg) & set(full_neg))

        row = {
            "design": d,
            "n_lasso_selected": len(eff.get("selected", [])),
            "lasso_pos": lasso_pos,
            "lasso_neg": lasso_neg,
            "full_pos":  full_pos,
            "full_neg":  full_neg,
            "overlap_pos": ov_pos,
            "overlap_neg": ov_neg,
            "overlap_total": ov_pos + ov_neg,
            "max_overlap": 2 * k,  # theoretical ceiling (2k)
        }
        if val_ms is not None and d in val_ms:
            row["gap_mean"] = val_ms[d]["gap_mean"]
            row["gap_se"]   = val_ms[d]["gap_se"]
        else:
            row["gap_mean"] = None
            row["gap_se"]   = None
        rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# Table: Overlap diagnostic
# ---------------------------------------------------------------------------

def make_table_overlap_diagnostic(rows: list[dict], k: int = 3) -> str:
    """
    LaTeX table showing, for each design:
      #Lasso  top-3 pos (Lasso / Full)  top-3 neg (Lasso / Full)
      overlap_pos  overlap_neg  gap_mean ± SE

    The "overlap" columns are the key diagnostic: higher overlap means
    the Lasso selection and the full OLS agree about which components
    are most impactful, which should correlate with validation success.
    """
    # Sort by total overlap descending (then gap_mean descending)
    rows_sorted = sorted(
        rows,
        key=lambda r: (-r["overlap_total"],
                        -(r["gap_mean"] if r["gap_mean"] is not None else 0))
    )

    has_gap = any(r["gap_mean"] is not None for r in rows_sorted)

    lines = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\small",
        r"\caption{Agreement between Lasso-selected top-" + str(k) +
        r" and full-OLS top-" + str(k) + r" components, per design. "
        r"`\#L' is the number of components the cross-validated Lasso "
        r"selected. The `Overlap' columns count how many of the top-"
        + str(k) + r" positive (respectively negative) components appear "
        r"in both rankings; values closer to " + str(k) + r" indicate that "
        r"the Lasso selection and the unregularised full OLS agree on "
        r"which components matter most. "
        + (r"`Gap' is the mean validation gap (positive prompt "
           r"$-$ negative prompt accuracy) across seeds, "
           r"reported as mean $\pm$ SE. "
           if has_gap else "")
        + r"Designs with higher overlap tend to produce more reliable "
        r"coefficient estimates and more trustworthy top-" + str(k) +
        r" predictions, which is reflected in validation performance. "
        r"Designs are sorted by total overlap (descending).}",
        r"\label{tab:overlap_diagnostic}",
    ]

    if has_gap:
        lines += [
            r"\begin{tabular}{lcccc c}",
            r"\toprule",
            r"Design & \#L & Overlap (pos) & Overlap (neg) "
            r"& Total overlap & Validation gap (\%) \\",
            r"\midrule",
        ]
    else:
        lines += [
            r"\begin{tabular}{lcccc}",
            r"\toprule",
            r"Design & \#L & Overlap (pos) & Overlap (neg) "
            r"& Total overlap \\",
            r"\midrule",
        ]

    for r in rows_sorted:
        row_str = (
            f"{disp(r['design'])} & "
            f"{r['n_lasso_selected']} & "
            f"{r['overlap_pos']}/{k} & "
            f"{r['overlap_neg']}/{k} & "
            f"{r['overlap_total']}/{2*k}"
        )
        if has_gap:
            if r["gap_mean"] is not None:
                row_str += f" & ${r['gap_mean']:+.2f}\\pm{r['gap_se']:.2f}$"
            else:
                row_str += " & ---"
        lines.append(row_str + r" \\")

    lines += [
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table*}",
    ]
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Scatter plot: overlap vs. validation gap
# ---------------------------------------------------------------------------

def plot_overlap_vs_gap(rows: list[dict], out_path: Path, k: int = 3):
    """
    Scatter plot: x = total overlap (0..2k), y = validation gap_mean.
    Each point is one design, labeled. Error bars = ±SE on gap.

    If overlap genuinely tracks design quality, we expect a positive
    trend: designs with higher agreement between Lasso and full-OLS
    rankings should predict better on the validation set.
    """
    rows_with_gap = [r for r in rows if r["gap_mean"] is not None]
    if not rows_with_gap:
        print("  Skipping overlap-vs-gap plot — no validation data.")
        return

    xs = np.array([r["overlap_total"] for r in rows_with_gap], dtype=float)
    ys = np.array([r["gap_mean"] for r in rows_with_gap])
    es = np.array([r["gap_se"]   for r in rows_with_gap])
    names = [r["design"] for r in rows_with_gap]

    fig, ax = plt.subplots(figsize=(8, 5.5))

    # Jitter x slightly for designs with the same overlap score
    rng = np.random.default_rng(0)
    x_jitter = xs + rng.uniform(-0.08, 0.08, size=len(xs))

    for i, name in enumerate(names):
        color = _color_for(name, fallback_idx=i)
        ax.errorbar(x_jitter[i], ys[i], yerr=es[i],
                    fmt="o", color=color, ecolor=color,
                    markersize=10, markeredgecolor="black",
                    markeredgewidth=0.8, elinewidth=1.2, capsize=3,
                    zorder=3)
        # Label design at a small offset
        ax.annotate(plot_label(name),
                    (x_jitter[i], ys[i]),
                    textcoords="offset points", xytext=(8, 4),
                    fontsize=9, zorder=4)

    # Correlation (Pearson + Spearman) on the unjittered x
    if len(xs) >= 3:
        # Pearson
        xs_c = xs - xs.mean()
        ys_c = ys - ys.mean()
        denom = (np.sqrt((xs_c**2).sum()) * np.sqrt((ys_c**2).sum()))
        pearson = (xs_c * ys_c).sum() / denom if denom > 0 else float("nan")

        # Spearman (via rank correlation)
        def _rank(a):
            order = np.argsort(a)
            ranks = np.empty_like(order, dtype=float)
            ranks[order] = np.arange(len(a))
            return ranks
        xr, yr = _rank(xs), _rank(ys)
        xr_c = xr - xr.mean()
        yr_c = yr - yr.mean()
        denom_s = (np.sqrt((xr_c**2).sum()) * np.sqrt((yr_c**2).sum()))
        spearman = (xr_c * yr_c).sum() / denom_s if denom_s > 0 else float("nan")

        corr_txt = (f"Pearson $r = {pearson:+.2f}$\n"
                    f"Spearman $\\rho = {spearman:+.2f}$")
        ax.text(0.02, 0.98, corr_txt,
                transform=ax.transAxes, ha="left", va="top",
                fontsize=10,
                bbox=dict(facecolor="white", edgecolor="gray",
                          boxstyle="round,pad=0.4"))

    ax.axhline(0, color="black", lw=0.6, linestyle="--", alpha=0.6)
    ax.set_xlabel(f"Total overlap between Lasso top-{k} and full-OLS top-{k} "
                   f"(max = {2*k})")
    ax.set_ylabel("Validation gap (positive $-$ negative, \\%)")
    ax.set_title(
        "Design quality diagnostic: overlap between rankings "
        "predicts validation performance"
    )
    ax.set_xticks(range(0, 2*k + 1))
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out_path}")

# ---------------------------------------------------------------------------
# Design-quality diagnostic: overlap between Lasso selection and
# full-OLS significance (set-level, not top-k)
# ---------------------------------------------------------------------------

def compute_selection_significance_overlap(effects: dict,
                                           alpha: float = 0.05) -> list[dict]:
    """
    For each (non-excluded) design, compare two sets of active components:
      L = set of components selected by the cross-validated Lasso
          (from `effects[d]['selected']`)
      F = set of components whose full no-intercept OLS coefficient is
          significant at level `alpha` (from `effects[d]['p_full_ols']`)

    Both sets are computed on the same response vector. A well-conditioned
    projection design should produce high |L ∩ F|: two independent
    analyses --- regularized selection and unregularised significance
    testing --- converging on the same active set.

    Returns one row per design with set sizes, overlap count, Jaccard,
    and the actual component name lists (for tables and plots).
    """
    designs = get_ordered_designs(list(effects.keys()))
    rows = []
    for d in designs:
        eff = effects[d]
        labels = eff.get("labels", COMP_LABELS)

        # Lasso-selected set (by component name)
        sel_idx = eff.get("selected", [])
        lasso_set = {labels[j] for j in sel_idx if j < len(labels)}

        # Full-OLS significant set at level alpha
        p_full = eff.get("p_full_ols", [])
        if not p_full:
            ols_set: set[str] = set()
        else:
            ols_set = {labels[j] for j in range(min(len(p_full), len(labels)))
                       if p_full[j] < alpha}

        inter      = lasso_set & ols_set
        lasso_only = lasso_set - ols_set
        ols_only   = ols_set - lasso_set
        union      = lasso_set | ols_set
        jaccard    = len(inter) / len(union) if union else float("nan")

        rows.append({
            "design":                  d,
            "n_lasso":                 len(lasso_set),
            "n_ols_sig":               len(ols_set),
            "n_overlap":               len(inter),
            "n_lasso_only":            len(lasso_only),
            "n_ols_only":              len(ols_only),
            "jaccard":                 jaccard,
            "lasso_set":               sorted(lasso_set),
            "ols_set":                 sorted(ols_set),
            "overlap_components":      sorted(inter),
            "lasso_only_components":   sorted(lasso_only),
            "ols_only_components":     sorted(ols_only),
        })
    return rows


def make_table_selection_significance_overlap(rows: list[dict],
                                              alpha: float = 0.05) -> str:
    """
    LaTeX table: design, |L|, |F|, |L∩F|, Jaccard, overlap components.
    Sorted by |L∩F| descending, then Jaccard descending.
    """
    def _jkey(r):
        j = r["jaccard"]
        return -(j if not np.isnan(j) else -1.0)
    rows_sorted = sorted(rows, key=lambda r: (-r["n_overlap"], _jkey(r)))

    def fmt_components(comps):
        if not comps:
            return r"$\emptyset$"
        return ", ".join(comps)

    def fmt_jaccard(j):
        if np.isnan(j):
            return "---"
        return f"{j:.2f}"

    alpha_str = f"{alpha:g}"

    lines = [
        r"\begin{table*}[t]",
        r"\centering",
        r"\small",
        r"\caption{Design-quality diagnostic: agreement between "
        r"Lasso-selected components (set $L$) and full no-intercept "
        rf"OLS significant components at $p < {alpha_str}$ (set $F$), "
        r"computed on the same response vector. $|L \cap F|$ counts "
        r"the components flagged by both analyses---the primary "
        r"diagnostic. Jaccard $= |L \cap F| / |L \cup F|$ is the "
        r"agreement rate. Higher values indicate the design supports "
        r"conclusions that are robust to the choice of estimator. "
        r"Designs are sorted by $|L \cap F|$ (descending).}",
        r"\label{tab:selection_significance_overlap}",
        r"\begin{tabular}{lccccl}",
        r"\toprule",
        r"Design & $|L|$ & $|F|$ & $|L \cap F|$ & Jaccard "
        r"& Overlap components \\",
        r"\midrule",
    ]

    for r in rows_sorted:
        lines.append(
            f"{disp(r['design'])} & "
            f"{r['n_lasso']} & "
            f"{r['n_ols_sig']} & "
            f"{r['n_overlap']} & "
            f"{fmt_jaccard(r['jaccard'])} & "
            f"{fmt_components(r['overlap_components'])} \\\\"
        )

    lines += [
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table*}",
    ]
    return "\n".join(lines)


def plot_selection_significance_overlap(rows: list[dict], out_path: Path,
                                        alpha: float = 0.05):
    """
    Horizontal stacked bar chart. For each design, three segments:
      * Overlap  (L ∩ F)       — robust findings, highlighted
      * Lasso-only (L \\ F)    — selected but not OLS-significant
      * OLS-only (F \\ L)      — OLS-significant but not Lasso-selected
    
    Designs are sorted by overlap count (descending).
    """
    if not rows:
        print("  Skipping selection-significance overlap plot — no data.")
        return

    def _jkey(r):
        j = r["jaccard"]
        return -(j if not np.isnan(j) else -1.0)
    rows_sorted = sorted(rows, key=lambda r: (-r["n_overlap"], _jkey(r)))
    # Reverse so best design sits at top of the plot
    rows_plot = rows_sorted[::-1]

    design_names    = [r["design"]       for r in rows_plot]
    overlap_vals    = [r["n_overlap"]    for r in rows_plot]
    lasso_only_vals = [r["n_lasso_only"] for r in rows_plot]
    ols_only_vals   = [r["n_ols_only"]   for r in rows_plot]
    display_labels  = [plot_label(d)     for d in design_names]

    y = np.arange(len(design_names))

    fig, ax = plt.subplots(
        figsize=(10, max(4.0, 0.55 * len(design_names) + 1.5))
    )

    c_overlap = "steelblue"
    c_lasso_o = "#f4c55a"      # warm yellow
    c_ols_o   = "lightcoral"

    bar_h = 0.62
    ax.barh(y, overlap_vals, height=bar_h,
            color=c_overlap, edgecolor="white", linewidth=0.8,
            label=r"Overlap ($L \cap F$)")
    ax.barh(y, lasso_only_vals, left=overlap_vals, height=bar_h,
            color=c_lasso_o, edgecolor="white", linewidth=0.8,
            label="Lasso-only")
    left_ols = [a + b for a, b in zip(overlap_vals, lasso_only_vals)]
    ax.barh(y, ols_only_vals, left=left_ols, height=bar_h,
            color=c_ols_o, edgecolor="white", linewidth=0.8,
            label="OLS-sig only")

    # In-bar value labels
    for i, (o, lo, fo) in enumerate(zip(overlap_vals, lasso_only_vals,
                                         ols_only_vals)):
        x0 = 0
        if o > 0:
            ax.text(x0 + o / 2, i, str(o),
                    ha="center", va="center",
                    color="white", fontsize=10, fontweight="bold")
        x0 += o
        if lo > 0:
            ax.text(x0 + lo / 2, i, str(lo),
                    ha="center", va="center",
                    color="black", fontsize=9)
        x0 += lo
        if fo > 0:
            ax.text(x0 + fo / 2, i, str(fo),
                    ha="center", va="center",
                    color="white", fontsize=9)

        total = o + lo + fo
        if total > 0:
            ax.text(total + 0.15, i, f"({o}/{total})",
                    va="center", ha="left", fontsize=9, color="#333")

    ax.set_yticks(y)
    ax.set_yticklabels(display_labels, fontsize=10)

    alpha_str = f"{alpha:g}"
    ax.set_xlabel("Number of components")
    ax.set_title(
        "Design-quality diagnostic: agreement between Lasso selection "
        "and\n"
        f"full no-intercept OLS significance ($p < {alpha_str}$) on the "
        "same data",
        fontsize=11,
    )

    totals = [o + lo + fo
              for o, lo, fo in zip(overlap_vals, lasso_only_vals, ols_only_vals)]
    ax.set_xlim(0, max(totals) + 1.8 if totals else 2)

    ax.legend(loc="lower right", frameon=True, fontsize=9)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", alpha=0.3, linestyle="--")
    ax.set_axisbelow(True)

    plt.tight_layout()
    plt.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out_path}")


# ---------------------------------------------------------------------------
# Heatmap: β_full and β_refit per cell, overlap highlighted with border
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Heatmap: stripes = Lasso-selected, circle = overlap
# ---------------------------------------------------------------------------

def plot_selection_significance_heatmap(effects: dict, out_path: Path,
                                        alpha: float = 0.05,
                                        vmax_percentile: float = 90.0,
                                        vmax_floor: float = 5.0):
    """
    (Component x Design) heatmap for the two-model design-quality diagnostic.

    Background color encodes β_full on a diverging RdBu_r scale (blue =
    negative, red = positive), capped at `vmax_percentile` of |β_full|
    (floored at `vmax_floor`) so outlier designs do not wash out the rest.

    Each cell carries two-line annotation: β_full with full-OLS stars
    on top, (β_refit) with refit-OLS stars below if Lasso-selected.

    Visual encoding of set membership is decoupled from color:
      * Lasso-selected cells (set L) are overlaid with diagonal stripes.
      * Overlap cells (L ∩ F, both Lasso-selected AND full-OLS
        significant at `alpha`) additionally carry a black hollow circle.

    Design column order follows DESIGN_ORDER via get_ordered_designs().
    """
    import matplotlib as mpl
    import matplotlib.patches as mpatches

    designs = get_ordered_designs(list(effects.keys()))

    sample = effects.get(designs[0], {}) if designs else {}
    required = ("beta_full_ols", "se_full_ols", "p_full_ols",
                "beta_ols", "p_ols")
    if any(k not in sample for k in required):
        print("  Skipping selection-vs-significance heatmap — "
              "required fields missing from effects.")
        return

    n_comp = len(COMP_LABELS)
    n_des = len(designs)

    beta_full_mat  = np.zeros((n_comp, n_des))
    beta_refit_mat = np.zeros((n_comp, n_des))
    p_full_mat     = np.ones((n_comp, n_des))
    p_refit_mat    = np.ones((n_comp, n_des))
    is_selected    = np.zeros((n_comp, n_des), dtype=bool)

    for di, d in enumerate(designs):
        eff = effects[d]
        labels = eff.get("labels", COMP_LABELS)
        sel_idx = set(eff.get("selected", []))
        bf = eff.get("beta_full_ols", [])
        pf = eff.get("p_full_ols", [])
        br = eff.get("beta_ols", [])
        pr = eff.get("p_ols", [])

        for ci, comp in enumerate(COMP_LABELS):
            if comp not in labels:
                continue
            j = labels.index(comp)
            if j < len(bf): beta_full_mat[ci, di] = bf[j]
            if j < len(pf): p_full_mat[ci, di]    = pf[j]
            if j in sel_idx:
                is_selected[ci, di] = True
                if j < len(br): beta_refit_mat[ci, di] = br[j]
                if j < len(pr): p_refit_mat[ci, di]    = pr[j]

    is_sig_full = p_full_mat < alpha
    is_overlap  = is_selected & is_sig_full
    # overlap_counts = is_overlap.sum(axis=0)
    # lasso_counts   = is_selected.sum(axis=0)

    # Hatch rendering (applied locally via rc_context below)
    hatch_rc = {
        "hatch.color":     "#7a7a7a",
        "hatch.linewidth": 0.5,
    }

    vmax = max(vmax_floor,
               float(np.percentile(np.abs(beta_full_mat), vmax_percentile)))

    with mpl.rc_context(hatch_rc):
        fig, ax = plt.subplots(
            figsize=(1.35 * n_des + 3.5, 0.62 * n_comp + 3.0)
        )
        im = ax.imshow(beta_full_mat, cmap="RdBu_r",
                        vmin=-vmax, vmax=+vmax, aspect="auto")

        # --- Cell text: β_full and (β_refit) where selected ---
        for ci in range(n_comp):
            for di in range(n_des):
                b_full = beta_full_mat[ci, di]
                st_full = _stars_plain(p_full_mat[ci, di])
                text_color = "white" if abs(b_full) > 0.55 * vmax else "black"
                if is_selected[ci, di]:
                    b_refit  = beta_refit_mat[ci, di]
                    st_refit = _stars_plain(p_refit_mat[ci, di])
                    label = (f"{b_full:+.2f}{st_full}\n"
                             f"({b_refit:+.2f}{st_refit})")
                else:
                    label = f"{b_full:+.2f}{st_full}"
                ax.text(di, ci, label, ha="center", va="center",
                        color=text_color, fontsize=11, linespacing=1.15,
                        zorder=6)

        # --- Lasso-selected: stripe pattern ---
        for ci, di in zip(*np.where(is_selected)):
            rect = mpatches.Rectangle(
                (di - 0.5, ci - 0.5), 1, 1,
                fill=False, hatch="////",
                edgecolor="#7a7a7a", linewidth=0,
                zorder=3,
            )
            ax.add_patch(rect)

        # --- Overlap: hollow circles (always circular in display coords) ---
        for ci in range(n_comp):
            for di in range(n_des):
                if is_overlap[ci, di]:
                    rect = plt.Rectangle((di - 0.5, ci - 0.5), 1, 1,
                                      fill=False, edgecolor="black",
                                      linewidth=2.6, zorder=10)
                    ax.add_patch(rect)

        # --- Ticks and labels ---
        ax.set_xticks(range(n_des))
        ax.set_xticklabels([plot_label(d) for d in designs],
                            rotation=25, ha="right", fontsize=13)
        ax.set_yticks(range(n_comp))
        ax.set_yticklabels(COMP_LABELS, fontsize=13)

        # White grid between cells
        for ci in range(n_comp + 1):
            ax.axhline(ci - 0.5, color="white", lw=1.2, alpha=0.9, zorder=2)
        for di in range(n_des + 1):
            ax.axvline(di - 0.5, color="white", lw=1.2, alpha=0.9, zorder=2)

        # # Summary row below: |L∩F| and |L| per design
        # for di in range(n_des):
        #     n_ov = int(overlap_counts[di])
        #     n_L  = int(lasso_counts[di])
        #     ax.text(di, n_comp + 0.35,
        #             f"$|L \\cap F|={n_ov}$\n$|L|={n_L}$",
        #             ha="center", va="top", fontsize=9,
        #             fontweight="bold" if n_ov >= 3 else "normal")

        # Colorbar
        cbar = plt.colorbar(im, ax=ax, pad=0.015, fraction=0.042, shrink=0.85)
        cbar.set_label(r"$\hat\beta_{\mathrm{full}}$  (accuracy %)",
                        fontsize=13)
        cbar.ax.tick_params(labelsize=13)

        # Legend: stripe + circle
        stripe_handle = mpatches.Patch(
            facecolor="white", edgecolor="#7a7a7a", linewidth=0.5,
            hatch="////",
            label="Lasso-selected",
        )
        # circle_handle = plt.Line2D(
        #     [0], [0], marker="o", color="w",
        #     markerfacecolor="none", markeredgecolor="black",
        #     markersize=16, markeredgewidth=2.3,
        #     label=r"Overlap ($L \cap F$)",
        # )
        circle_handle = mpatches.Patch(
            facecolor="white", edgecolor="black", linewidth=3.0,
            label=f"Overlap: Lasso-selected AND OLS-significant ($p<{alpha:g}$)",
        )
        ax.legend(handles=[stripe_handle, circle_handle],
                  loc="lower center", bbox_to_anchor=(0.5, 1.01),
                  fontsize=12, frameon=True, handlelength=3.0,
                  handleheight=2.0, borderpad=1.0, ncol=2,
                  columnspacing=2.5)

        alpha_str = f"{alpha:g}"
        # ax.set_title(
        #     "Design-quality diagnostic: full-OLS and OLS-refit coefficients\n"
        #     r"(top: $\hat\beta_{\mathrm{full}}$; bottom in parens: "
        #     r"$\hat\beta_{\mathrm{refit}}$ where Lasso-selected;"
        #     "\n"
        #     r" stars: $^{***}\,p<0.001$, $^{**}\,p<0.01$, $^{*}\,p<0.05$, "
        #     r"$^{.}\,p<0.10$)",
        #     fontsize=11, pad=14,
        # )
        # ax.set_ylim(n_comp + 1.3, -0.5)

        plt.tight_layout()
        plt.savefig(out_path, bbox_inches="tight")
        plt.close(fig)
    print(f"  Saved: {out_path}")
# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    print("=" * 70)
    print("GENERATING LATEX TABLES AND PLOTS")
    print("=" * 70)
    print(f"Excluded designs (degenerate screening): {sorted(EXCLUDED_DESIGNS)}")

    # Load data
    print("\nLoading Phase 4 outputs...")
    diag = load_design_comparison()
    effects = load_all_effects()
    interactions = load_all_interactions()
    print(f"  Designs with diagnostics:  {len(diag)}")
    print(f"  Designs with effects:      {len(effects)}")
    print(f"  Designs with interactions: {len(interactions)}")

    print("\nLoading Phase 5 multi-seed outputs...")
    val_ms = load_validation_multiseed()
    print(f"  Validated designs (multi-seed): {len(val_ms)}")

    # Count total selected interactions
    total_int_selected = sum(
        len(interactions.get(d, {}).get("selected_interactions", []))
        for d in interactions
        if d not in EXCLUDED_DESIGNS
    )

    # Generate tables
    print("\nGenerating LaTeX tables...")
    if diag and effects:
        t1 = make_table1_design_and_screening(diag, effects)
        (OUT_DIR / "table1_design_and_screening.tex").write_text(t1)
        print(f"  table1_design_and_screening.tex")

    if effects:
        t2 = make_table2_effect_estimates(effects, diag)
        (OUT_DIR / "table2_effect_estimates.tex").write_text(t2)
        print(f"  table2_effect_estimates.tex")

    # if val_rows:
    #     t3 = make_table3_validation(val_rows)
    #     (OUT_DIR / "table3_validation.tex").write_text(t3)
    #     print(f"  table3_validation.tex")
    if val_ms:
        t3 = make_table3_validation(val_ms)
        (OUT_DIR / "table3_validation.tex").write_text(t3)
        print(f"  table3_validation.tex  (multi-seed)")

    if interactions:
        t4 = make_table4_interactions(interactions)
        (OUT_DIR / "table4_interactions.tex").write_text(t4)
        if total_int_selected > 0:
            print(f"  table4_interactions.tex  "
                  f"({total_int_selected} selected interaction(s) total)")
        else:
            print(f"  table4_interactions.tex  (no interactions selected; "
                  f"placeholder comment written)")

    # Tables 5 and 6: refit and full OLS significance (require SE/p fields)
    if effects:
        t5 = make_table5_refit_significance(effects)
        (OUT_DIR / "table5_refit_significance.tex").write_text(t5)
        print(f"  table5_refit_significance.tex")

        t6 = make_table6_full_ols_significance(effects)
        (OUT_DIR / "table6_full_ols_significance.tex").write_text(t6)
        print(f"  table6_full_ols_significance.tex")
        
    # --- Overlap diagnostic: Lasso vs. full-OLS top-k agreement ---
    if effects:
        print("\nGenerating overlap diagnostic...")
        overlap_rows = compute_overlap_diagnostic(effects, val_ms, k=3)

        t_overlap = make_table_overlap_diagnostic(overlap_rows, k=3)
        (OUT_DIR / "table_overlap_diagnostic.tex").write_text(t_overlap)
        print(f"  table_overlap_diagnostic.tex")

        # Per-design CSV (handy for writing the paper / debugging)
        with open(OUT_DIR / "overlap_diagnostic.csv", "w", newline="") as f:
            fieldnames = ["design", "n_lasso_selected",
                           "lasso_pos", "lasso_neg",
                           "full_pos", "full_neg",
                           "overlap_pos", "overlap_neg", "overlap_total",
                           "gap_mean", "gap_se"]
            w = csv.DictWriter(f, fieldnames=fieldnames)
            w.writeheader()
            for r in overlap_rows:
                row_out = {k: (",".join(v) if isinstance(v, list) else v)
                           for k, v in r.items()
                           if k in fieldnames}
                w.writerow(row_out)
        print(f"  overlap_diagnostic.csv")

        if val_ms:
            plot_overlap_vs_gap(overlap_rows,
                                 OUT_DIR / "fig_overlap_vs_gap.pdf", k=3)

    # Generate plots
    print("\nGenerating plots...")
    if diag:
        plot_v2_vs_selection(diag, OUT_DIR / "fig1_v2_vs_selection.pdf")
    if effects:
        plot_selection_heatmap(effects, OUT_DIR / "fig2_selection_heatmap.pdf")
    # if val_rows:
    #     plot_validation_gap(val_rows, OUT_DIR / "fig3_validation_gap.pdf")
    if val_ms:
        plot_validation_gap(val_ms, OUT_DIR / "fig3_validation_gap.pdf")
        plot_validation_bargap(val_ms, OUT_DIR / "fig8_validation_bargap.pdf")
    if interactions and total_int_selected > 0:
        plot_interaction_panels_alone(interactions,
                                 OUT_DIR / "fig4.1_interaction_panels_alone.pdf")
        plot_interaction_panels(interactions,effects,
                                 OUT_DIR / "fig4_interaction_panels.pdf",
                                 top_k=4)
        plot_interaction_bars(interactions, OUT_DIR / "fig4_interaction_bars.pdf")

    # Figures 5 and 6: refit and full OLS forest plots
    if effects:
        plot_refit_forest(effects, OUT_DIR / "fig5_refit_forest.pdf")
        plot_full_ols_forest(effects, OUT_DIR / "fig6_full_ols_forest.pdf")
        plot_full_ols_heatmap(effects, OUT_DIR / "fig7_full_ols_heatmap.pdf")
        
    # --- Selection-vs-significance overlap: set-level, not top-k ---
    if effects:
        print("\nGenerating selection-vs-significance overlap diagnostic...")
        sigoverlap_rows = compute_selection_significance_overlap(
            effects, alpha=0.05,
        )

        t_sigoverlap = make_table_selection_significance_overlap(
            sigoverlap_rows, alpha=0.05,
        )
        (OUT_DIR / "table9_selection_significance_overlap.tex").write_text(t_sigoverlap)
        print(f"  table_selection_significance_overlap.tex")

        # Per-design CSV
        with open(OUT_DIR / "selection_significance_overlap.csv",
                  "w", newline="") as f:
            fieldnames = ["design", "n_lasso", "n_ols_sig", "n_overlap",
                          "n_lasso_only", "n_ols_only", "jaccard",
                          "overlap_components",
                          "lasso_only_components",
                          "ols_only_components"]
            w = csv.DictWriter(f, fieldnames=fieldnames)
            w.writeheader()
            for r in sigoverlap_rows:
                row_out = {}
                for key in fieldnames:
                    v = r.get(key)
                    if isinstance(v, list):
                        row_out[key] = ", ".join(v)
                    else:
                        row_out[key] = v
                w.writerow(row_out)
        print(f"  selection_significance_overlap.csv")

        plot_selection_significance_overlap(
            sigoverlap_rows,
            OUT_DIR / "fig9_selection_significance_overlap.pdf",
            alpha=0.05,
        )
        plot_selection_significance_heatmap(
            effects,
            OUT_DIR / "fig10_selection_significance_heatmap.pdf",
            alpha=0.05,
        )

    print(f"\nAll outputs saved to {OUT_DIR}/")
    print("\nTo include in your paper:")
    print(r"  \input{paper_output/table1_design_and_screening.tex}")
    print(r"  \input{paper_output/table2_effect_estimates.tex}")
    print(r"  \input{paper_output/table3_validation.tex}")
    if total_int_selected > 0:
        print(r"  \input{paper_output/table4_interactions.tex}")
    print(r"  \input{paper_output/table5_refit_significance.tex}")
    print(r"  \input{paper_output/table6_full_ols_significance.tex}")
    print(r"  \includegraphics[width=\linewidth]{paper_output/fig1_v2_vs_selection.pdf}")
    print(r"  \includegraphics[width=\linewidth]{paper_output/fig2_selection_heatmap.pdf}")
    print(r"  \includegraphics[width=\linewidth]{paper_output/fig3_validation_gap.pdf}")
    if total_int_selected > 0:
        print(r"  \includegraphics[width=\linewidth]{paper_output/fig4_interaction_panels.pdf}")
    print(r"  \includegraphics[width=\linewidth]{paper_output/fig5_refit_forest.pdf}")
    print(r"  \includegraphics[width=\linewidth]{paper_output/fig6_full_ols_forest.pdf}")
    print(r"  \includegraphics[width=\linewidth]{paper_output/fig7_full_ols_heatmap.pdf}")
    print(r"  \input{paper_output/table_selection_significance_overlap.tex}")
    print(r"  \includegraphics[width=\linewidth]{paper_output/fig_selection_significance_overlap.pdf}")


if __name__ == "__main__":
    main()