#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Stage 3: one real scenario from the exp1 grid.
#
#   ./scripts/run3_one.sh              # prints the grid, exits
#   ./scripts/run3_one.sh 17           # runs job 17
#   ./scripts/run3_one.sh 17 8         # ... with 8 workers
#   tail -f logs/stage3.log
# ---------------------------------------------------------------------------
set -e
cd "$(dirname "$0")/.."
mkdir -p logs results/one

if [ -z "$1" ]; then
  echo "Pick a job_id whose n, p, k matches a cell you already have:"
  echo
  Rscript --vanilla scripts/run_simulation.R \
      --config=config/exp1_main_comparison.R \
      --outdir=/tmp/tcard_dryrun --dry-run
  echo
  echo "then:  ./scripts/run3_one.sh <job_id> [workers]"
  exit 0
fi

JOB="$1"
WORKERS="${2:-4}"

export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

nohup Rscript --vanilla scripts/run_simulation.R \
    --config=config/exp1_main_comparison.R \
    --outdir=results/one \
    --jobs="$JOB" \
    --workers="$WORKERS" \
    > logs/stage3.log 2>&1 &
echo "started  PID $!  (job $JOB, $WORKERS workers)"
echo "log      logs/stage3.log"
