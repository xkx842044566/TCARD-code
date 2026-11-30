# TCARD case study: prompt-component screening for a large language model

Replication code for Section 6 of *Optimal Two-Level Treatment Cardinality
Constrained Designs*.

The study screens `p = 15` prompt components on GSM8K using `n = 21` runs per
design, where every run activates exactly `k = 5` components. Nine competing
design-construction methods are compared, and each design's screening output is
checked against held-out test-split accuracy.

---

## Layout

```
config/experiment.yaml       every constant that appears in the paper
casestudy/                   shared library (no side effects on import)
  components.py                the 15 components, ordering, worked examples
  prompts.py                   prompt assembly, three phase variants
  llm.py                       Ollama backend, retry and crash guard
  gsm8k.py                     problem loading, answer parsing and grading
  runner.py                    evaluate one configuration, resumable
  analysis.py                  V1/V2 diagnostics, Lasso + OLS, full OLS
  config.py                    config loader
R/
  simulation_functions_0320.R  TCARD criteria and coordinate exchange
scripts/
  _setup.R                     shared R paths and CE controls
  00_pilot.py                  Phase 0: one-at-a-time pilot
  01_tune_w1.R                 Phase 1: Algorithm 2, tune w1 by q
  02_build_designs.R           Phase 2: construct all designs
  03_run_experiment.py         Phase 3: the main screening experiment
  04_analyze.py                Phase 4: diagnostics and screening models
  05_validate.py               Phase 5: test-split validation, one seed
  05b_aggregate_seeds.py       Phase 5b: aggregate across seeds
  06_make_figures.py           Phase 6: the paper table and figures
tests/test_equivalence.py    verifies the refactor changed no behaviour
data/                        gsm8k_train.jsonl, gsm8k_test.jsonl
output/                      all generated artifacts
```

## Requirements

Python 3.10+ with `numpy`, `scipy`, `scikit-learn`, `matplotlib`, `requests`
(`pyyaml` optional). R with `jsonlite`, `glmnet`, `ibd` (`yaml` optional).
Ollama serving `llama3.1:8b` at `localhost:11434`.

```bash
ollama serve &
ollama pull llama3.1:8b
```

## Running

From the repository root, in order:

```bash
python scripts/00_pilot.py              #    800 LLM calls
Rscript scripts/01_tune_w1.R            #    no LLM calls
Rscript scripts/02_build_designs.R      #    no LLM calls
python scripts/03_run_experiment.py     # 56,700 LLM calls
python scripts/04_analyze.py
python scripts/05_validate.py --all-seeds  # ~19,000 LLM calls
python scripts/05b_aggregate_seeds.py
python scripts/06_make_figures.py
```

Or `bash run_all.sh`. Every LLM-facing phase is resumable: results are written
after each configuration, so an interrupted run picks up where it stopped.

To skip the stochastic CE search entirely, use the committed
`output/designs/designs.json` and start at Phase 3.

---

