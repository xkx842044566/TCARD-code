# TCARD: reproduction code

Code to reproduce all numerical results in

> Xie, K., Lekivetz, R. and Deng, X. *TCARD: Optimal Two-Level Designs with
> Treatment Cardinality Constraints with an Application to LLM Prompt
> Engineering.* 

The code is organised into two self-contained studies. Each folder has its
own README with full instructions.

| Folder | Paper section | What it reproduces | Language | Compute |
|---|---|---|---|---|
| [`tcard-simulation/`](tcard-simulation/) | Section 5 | Simulation study: comparison of design-construction methods (Section 5.4.1) and weight tuning by Algorithm 2 (Section 5.4.2); Figures 2 and 3 and the tuning figure | R | CPU only; parallel (e.g. 32 workers recommended for the full grids) |
| [`tcard-casestudy/`](tcard-casestudy/) | Section 6 | LLM prompt-component screening on GSM8K (`p = 15`, `k = 5`, `n = 21`); the case-study table and figures | Python + R | Requires a local LLM (`llama3.1:8b` via Ollama); about 77,000 LLM calls in total |

---

## Quick start

**Simulation study (Section 5)**

```bash
cd tcard-simulation
Rscript scripts/check_packages.R   # list any missing R packages
Rscript tests/test_core.R          # self-checks, about 1 minute
bash scripts/run4_exp1.sh          # Section 5.4.1
bash scripts/run5_exp2.sh          # Section 5.4.2
bash scripts/run6_figures.sh       # paper figures
```

**Case study (Section 6)**

```bash
cd tcard-casestudy
ollama serve &
ollama pull llama3.1:8b
bash run_all.sh                    # runs Phases 0-6 in order; resumable
```

To reproduce the case-study results without rerunning the stochastic
coordinate-exchange search, use the committed `output/designs/designs.json`
and start at Phase 3 (see `tcard-casestudy/README.md`).

---

## Requirements (summary)

- **R** >= 4.1, with `glmnet`, `future`, `future.apply`, `parallelly`, `dplyr`,
  `tidyr`, `jsonlite`, `ibd` (`yaml` optional).
- **Python** >= 3.10, with `numpy`, `scipy`, `scikit-learn`, `matplotlib`,
  `requests` (`pyyaml` optional). Case study only.
- **Ollama** serving `llama3.1:8b` at `localhost:11434`. Case study only.

See each subfolder's README for the exact requirements of each step.

---

## Note on the weight scale in Φ_BCD

The paper defines the criterion as (Equation 14)

```
Phi_BCD(X) = (w1/p) V1(X) + (w2/C(p,2)) V2(X).
```

The code uses an equivalent legacy scaling with `w2 = 1`:

```
w1_legacy = w1_paper * (p - 1) / 2.
```

The published figures, the tuned weights in Section 5.4.2 and the case-study
weight were all produced on the legacy scale. Multiply a legacy weight by
`2/(p - 1)` to express it on the paper's scale. To run the simulation on the
paper's scale instead, set `phi_scaling = "paper"` in the config files. Full
details are in `tcard-simulation/README.md`.

---

## Data

The case study uses the GSM8K benchmark (Cobbe et al., 2021, *Training
verifiers to solve math word problems*, arXiv:2110.14168), released under the
MIT licence. The train and test splits are included in
`tcard-casestudy/data/`. The simulation study generates all of its data.

---

## Citation and archive

If you use this code, please cite the paper above. 
## Licence

[MIT](LICENSE) (to be added).

## Contact

Kexin Xie (kexinx@vt.edu) — questions about the code
Xinwei Deng (xdeng@vt.edu) — corresponding author
