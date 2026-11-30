# TCARD simulation study — reproduction code

Code for the numerical study (Section 5) of *Treatment Cardinality Constrained
Design*. 

---

## Quick start

```bash
Rscript tests/test_core.R                                    # ~1 min, run first

Rscript scripts/run_simulation.R \
    --config=config/exp1_main_comparison.R \
    --outdir=results/exp1 --workers=32

Rscript scripts/run_simulation.R \
    --config=config/exp2_weight_tuning.R \
    --outdir=results/exp2 --workers=32 --resume
```


Requires R ≥ 4.1 and `glmnet`, `future`, `future.apply`, `parallelly`, `dplyr`,
`tidyr`. Only `exp2` needs `glmnet`.

---

## Layout

```
R/                          library, sourced in file-name order (base R only)
  00_utils.R                seeding, safe summaries, validation
  01_structure.R            r, Lambda, C, V1, V2, B1, B2, spectra
  02_criteria.R             all criteria + one dispatcher
  03_construction.R         random / greedy_rep / greedy_rep_pair
  04_coordinate_exchange.R  Algorithm 1, O(k) incremental updates
  05_diagnostics.R          projection and dropout diagnostics
  06_screening.R            Monte Carlo screening (exp2 only)
  07_weight_tuning.R        Algorithm 2
  08_scenario.R             run_scenario(), the single entry point

config/                     one file per experiment, declarative
  smoke_test.R              tiny end-to-end check
  exp1_main_comparison.R    Section 5.4.1
  exp2_weight_tuning.R      Section 5.4.2

scripts/
  load_library.R            the one way to load R/
  run_simulation.R          the driver
  run1_check.sh             self-checks
  run2_smoke.sh             tiny end-to-end run
  run3_one.sh               one scenario
  run4_exp1.sh              full exp1 grid
  run5_exp2.sh              full exp2 grid
  run6_figures.sh           all paper figures
  status.sh                 what is running, how far along
  check_packages.R          which dependencies are missing
  plot_main_figure.R        Figures 2 and 3
  plot_tuning_figure.R      Section 5.4.2 figure

tests/
  test_core.R               self-checks, exits non-zero on failure
```

---

## Remark

In the paper, Equation (14) defines

```
Phi_BCD(X) = (w1/p) V1(X) + (w2/C(p,2)) V2(X)
```

with `V1`, `V2` the raw sums of Eq. (13). In the code, all with `w2 = 1`:

```
w1_legacy = w1_paper * (p - 1) / 2
```

- The `w1 = w2 = 1` default of Section 5.4.1 corresponds, on the paper's scale,
  to `w1/w2 = 2/(p-1)`. That varies with `p`, so it was not one fixed default
  across `p ∈ {20,40,60,80}`.
- Tuned `w1*` values from Section 5.4.2, and the case-study weight, are on the
  legacy scale. Multiply by `2/(p-1)` before quoting against Eq. (14).

Both configs ship with `phi_scaling = "legacy"` so the published figures
reproduce. Switch to `"paper"` to run on the definition in the text. 

---

