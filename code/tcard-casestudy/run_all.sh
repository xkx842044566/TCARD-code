#!/usr/bin/env bash
# Full pipeline. Every phase is resumable, so this is safe to re-run.
set -euo pipefail
cd "$(dirname "$0")"

echo "=== Phase 0: pilot ==="            && python scripts/00_pilot.py
echo "=== Phase 1: tune w1 ==="          && Rscript scripts/01_tune_w1.R
echo "=== Phase 2: build designs ==="    && Rscript scripts/02_build_designs.R
echo "=== Phase 3: screening ==="        && python scripts/03_run_experiment.py
echo "=== Phase 4: analysis ==="         && python scripts/04_analyze.py
echo "=== Phase 5: validation ==="       && python scripts/05_validate.py --all-seeds
echo "=== Phase 5b: aggregate ==="       && python scripts/05b_aggregate_seeds.py
echo "=== Phase 6: figures ==="          && python scripts/06_make_figures.py

echo
echo "Done. Paper artifacts in output/paper/"
