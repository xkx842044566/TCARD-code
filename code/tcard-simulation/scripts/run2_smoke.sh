#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Stage 2: tiny end-to-end run. 3 jobs, 2 replications. About a minute.
# The numbers mean nothing; this only checks that jobs complete and write files.
#
#   ./scripts/run2_smoke.sh
#   tail -f logs/stage2.log
#   cat results/smoke/smoke_test_progress.log
# ---------------------------------------------------------------------------
set -e
cd "$(dirname "$0")/.."
mkdir -p logs results/smoke

# One BLAS thread per worker, otherwise each worker starts its own thread pool.
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

nohup Rscript --vanilla scripts/run_simulation.R \
    --config=config/smoke_test.R \
    --outdir=results/smoke \
    --workers=3 \
    > logs/stage2.log 2>&1 &
echo "started  PID $!"
echo "log      logs/stage2.log"
echo "progress results/smoke/smoke_test_progress.log"
