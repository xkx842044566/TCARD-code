#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Stage 5: the full production grid. Hours.
#
#   ./scripts/run5_full.sh                                  # exp1, 8 workers
#   ./scripts/run5_full.sh 32                               # 32 workers
#   ./scripts/run5_full.sh 32 config/exp2_weight_tuning.R results/exp2
#   tail -f logs/stage5.log
#
# Safe to re-run: --resume skips jobs whose output file already exists, and
# seeding is addressed by (seed_base, job, rep, stream), so a job finished on
# the second attempt is identical to the same job finished on the first.
#
# To stop it:  kill <PID>
# ---------------------------------------------------------------------------
set -e
cd "$(dirname "$0")/.."
mkdir -p logs

WORKERS="${1:-8}"
CONFIG="${2:-config/exp1_main_comparison.R}"
OUTDIR="${3:-results/exp1}"
mkdir -p "$OUTDIR"

export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

nohup Rscript --vanilla scripts/run_simulation.R \
    --config="$CONFIG" \
    --outdir="$OUTDIR" \
    --workers="$WORKERS" \
    --resume \
    > logs/stage5.log 2>&1 &
echo "started  PID $!  ($CONFIG, $WORKERS workers)"
echo "log      logs/stage5.log"
echo "progress $OUTDIR/*_progress.log"
