#!/usr/bin/env bash
## =============================================================================
##  scripts/submit_slurm.sh -- run one experiment on a cluster or a shared node
##
##  Usage
##    sbatch scripts/submit_slurm.sh config/exp1_main_comparison.R results/exp1
##    ./scripts/submit_slurm.sh       config/exp1_main_comparison.R results/exp1
##
##  Works either way: under SLURM the worker count comes from
##  SLURM_CPUS_PER_TASK, otherwise from the visible core count. Nothing is
##  hard-coded to one machine or one user's home directory.
## =============================================================================

#SBATCH --job-name=tcard-sim
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --output=logs/tcard_%j.log

set -euo pipefail

CONFIG="${1:?usage: submit_slurm.sh <config.R> <outdir> [max_workers]}"
OUTDIR="${2:?usage: submit_slurm.sh <config.R> <outdir> [max_workers]}"
MAX_WORKERS="${3:-32}"

## Resolve the package root from this script, so the job is location-independent.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PKG_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
LOG_DIR="${PKG_ROOT}/logs"

mkdir -p "${LOG_DIR}" "${OUTDIR}"
cd "${PKG_ROOT}"

JOB_ID="${SLURM_JOB_ID:-manual_$(date +%Y%m%d_%H%M%S)}"
LOG="${LOG_DIR}/run_${JOB_ID}.log"
exec > >(tee -a "${LOG}") 2>&1

## ---- worker count -----------------------------------------------------------
if [ -n "${SLURM_CPUS_PER_TASK:-}" ]; then
  WORKERS="${SLURM_CPUS_PER_TASK}"
else
  WORKERS="$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)"
fi
[ "${WORKERS}" -lt 1 ] && WORKERS=1
[ "${WORKERS}" -gt "${MAX_WORKERS}" ] && WORKERS="${MAX_WORKERS}"

## ---- one BLAS thread per worker ---------------------------------------------
## R's linear algebra will otherwise start its own thread pool inside every
## worker, oversubscribing the node and making the timing column meaningless.
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

echo "[INFO] host      : $(hostname)"
echo "[INFO] pkg root  : ${PKG_ROOT}"
echo "[INFO] config    : ${CONFIG}"
echo "[INFO] outdir    : ${OUTDIR}"
echo "[INFO] workers   : ${WORKERS}"
echo "[INFO] Rscript   : $(command -v Rscript)"
echo "[INFO] R version : $(Rscript --version 2>&1)"
echo "[INFO] started   : $(date)"

## ---- self-checks before spending cluster time -------------------------------
echo "[INFO] running self-checks"
Rscript --vanilla "${PKG_ROOT}/tests/test_core.R"

## ---- run --------------------------------------------------------------------
## stdbuf keeps the log line-buffered so progress is visible while the job runs.
RUNNER=(Rscript --vanilla "${PKG_ROOT}/scripts/run_simulation.R"
        "--config=${CONFIG}" "--outdir=${OUTDIR}" "--workers=${WORKERS}" "--resume")

if command -v stdbuf >/dev/null 2>&1; then
  stdbuf -oL -eL "${RUNNER[@]}"
else
  "${RUNNER[@]}"
fi

echo "[INFO] finished  : $(date)"
