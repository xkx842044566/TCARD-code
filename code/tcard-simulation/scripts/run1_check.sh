#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Stage 1: self-checks. No simulation. Seconds.
#
#   ./scripts/run1_check.sh
#   tail -f logs/stage1.log
# ---------------------------------------------------------------------------
set -e
cd "$(dirname "$0")/.."
mkdir -p logs

nohup Rscript --vanilla tests/test_core.R > logs/stage1.log 2>&1 &
echo "started  PID $!"
echo "log      logs/stage1.log"
