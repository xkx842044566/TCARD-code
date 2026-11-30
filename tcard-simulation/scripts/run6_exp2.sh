#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Stage 6: the weight-tuning experiment (paper Section 5.4.2).
#
#   ./scripts/run6_exp2.sh                # grid + cost estimate, then exits
#   ./scripts/run6_exp2.sh 7 8            # one cell: job 7, 8 workers
#   ./scripts/run6_exp2.sh all 32         # the whole grid, 32 workers
#   tail -f logs/stage6.log
#   cat results/exp2/exp2_weight_tuning_progress.log
#
# This is not exp1 with a different config. Per replication it builds one CE
# design for every w1 on the grid and runs the whole screening plan on each, so
# the cost is roughly
#
#     (length(w1_grid) + n_methods) x |q| x |signal| x B   cv.glmnet fits
#
# which with the shipped settings is about 43,000 fits per replication and
# 1.3 million per cell. Time ONE cell before launching the grid.
#
# Safe to re-run: --resume skips completed jobs.
# ---------------------------------------------------------------------------
set -e
cd "$(dirname "$0")/.."
mkdir -p logs results/exp2

CONFIG=config/exp2_weight_tuning.R

# ---- glmnet is required here, unlike exp1 --------------------------------
if ! Rscript --vanilla -e 'quit(status = !requireNamespace("glmnet", quietly=TRUE))' 2>/dev/null; then
  echo "glmnet is not installed, and exp2 cannot run without it:"
  echo "  Rscript -e 'install.packages(\"glmnet\", repos=\"https://cloud.r-project.org\")'"
  exit 1
fi

# ---- no arguments: show the grid and the cost, then stop -----------------
if [ -z "$1" ]; then
  echo "exp2 grid:"
  echo
  Rscript --vanilla scripts/run_simulation.R \
      --config="$CONFIG" --outdir=/tmp/tcard_dryrun2 --dry-run
  echo
  Rscript --vanilla -e '
    source("scripts/load_library.R"); load_tcard_library(".", quiet=TRUE)
    CONFIG <- NULL; source("config/exp2_weight_tuning.R")
    w  <- length(eval(CONFIG$tuning$w1_grid))
    nq <- length(CONFIG$screening$q_levels)
    ns <- length(CONFIG$screening$signal_levels)
    B  <- CONFIG$screening$B
    nm <- length(eval(CONFIG$methods))
    per_design <- nq * ns * B
    cat(sprintf("w1 grid points        : %d\n", w))
    cat(sprintf("screening fits/design : %d  (q %d x signal %d x B %d)\n", per_design, nq, ns, B))
    cat(sprintf("designs per replication: %d  (%d tuning + %d methods)\n", w + nm, w, nm))
    cat(sprintf("cv.glmnet per replication: %s\n", format((w+nm)*per_design, big.mark=",")))
    cat(sprintf("cv.glmnet per cell (R=%d): %s\n", CONFIG$R,
                format(CONFIG$R*(w+nm)*per_design, big.mark=",")))
    cat("\nAt roughly 20 ms per fit that is about",
        sprintf("%.1f hours per cell on one core.\n",
                CONFIG$R*(w+nm)*per_design*0.02/3600))
    cat("\nTo shrink it: lower screening$B, thin tuning$w1_grid,\n")
    cat("or drop q_levels to the {3,4,5} the paper reports.\n")'
  echo
  echo "time one cell first:   ./scripts/run6_exp2.sh <job_id> <workers>"
  echo "then the whole grid:   ./scripts/run6_exp2.sh all <workers>"
  exit 0
fi

JOB="$1"
WORKERS="${2:-8}"

export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

if [ "$JOB" = "all" ]; then
  JOBARG=""
  echo "running the FULL exp2 grid with $WORKERS workers"
else
  JOBARG="--jobs=$JOB"
  echo "running exp2 job $JOB with $WORKERS workers"
fi

nohup Rscript --vanilla scripts/run_simulation.R \
    --config="$CONFIG" \
    --outdir=results/exp2 \
    $JOBARG \
    --workers="$WORKERS" \
    --resume \
    > logs/stage6.log 2>&1 &
echo "started  PID $!"
echo "log      logs/stage6.log"
echo "progress results/exp2/exp2_weight_tuning_progress.log"
