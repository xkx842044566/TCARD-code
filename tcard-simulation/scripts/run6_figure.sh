#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Stage 6: draw every figure in the paper from results/.
#
#   ./scripts/run4_figures.sh              # all four
#   ./scripts/run4_figures.sh main         # exp1 only  (Figures 2 and 3)
#   ./scripts/run4_figures.sh tuning       # exp2 only  (Section 5.4.2)
#   tail -f logs/figures.log
#
# Inputs   results/exp1  and  results/exp2
#          (produced by run4/run5, or by scripts/import_legacy_results.R)
#
# Outputs in figures/
#   relimp_paper_np1p5.pdf     main comparison, n/p = 1.5
#   relimp_paper_np3.pdf       main comparison, n/p = 3
#   tuning_k{0p1,0p25,0p5}_np1p5.pdf    weight tuning, n/p = 1.5
#   tuning_k{0p1,0p25,0p5}_np3.pdf      weight tuning, n/p = 3
#   plus the .csv behind each figure
#
# The four calls are independent: one failing does not stop the others, and
# each writes its own status line to the log.
# ---------------------------------------------------------------------------
set -u
cd "$(dirname "$0")/.."
mkdir -p logs figures

WHAT="${1:-all}"
case "$WHAT" in
  all|main|tuning) ;;
  *) echo "usage: ./scripts/run6_figures.sh [all|main|tuning]"; exit 1 ;;
esac

# ---- inputs must exist before we launch anything -------------------------
missing=0
check_dir() {                       # $1 = directory, $2 = which script needs it
  if ! ls "$1"/*.rds >/dev/null 2>&1; then
    echo "no .rds files in $1  (needed for the $2 figures)"
    echo "  import them with:  Rscript scripts/import_legacy_results.R --help"
    missing=1
  fi
}
[ "$WHAT" = "all" ] || [ "$WHAT" = "main" ]   && check_dir results/exp1 "main comparison"
[ "$WHAT" = "all" ] || [ "$WHAT" = "tuning" ] && check_dir results/exp2 "weight tuning"
[ "$missing" -eq 1 ] && exit 1

# ---- build the command list ----------------------------------------------
CMDS=()
if [ "$WHAT" = "all" ] || [ "$WHAT" = "main" ]; then
  for np in 1.5 3; do
    CMDS+=("Rscript --vanilla scripts/plot_main_figure.R --dir=results/exp1 --out=figures --np=$np --tag=paper")
  done
fi
if [ "$WHAT" = "all" ] || [ "$WHAT" = "tuning" ]; then
  for np in 1.5 3; do
    CMDS+=("Rscript --vanilla scripts/plot_tuning_figure.R --dir=results/exp2 --out=figures --np=$np")
  done
fi

# ---- run them, detached, one after another -------------------------------
# Each command runs even if an earlier one failed; the log records which.
SCRIPT=""
for c in "${CMDS[@]}"; do
  SCRIPT+="echo '--- $c'; $c && echo '    OK' || echo '    FAILED'; "
done
SCRIPT+="echo; echo 'figures written:'; ls -1 figures/*.pdf 2>/dev/null || echo '  none'"

nohup bash -c "$SCRIPT" > logs/figures.log 2>&1 &
echo "started  PID $!  (${#CMDS[@]} figures)"
echo "log      logs/figures.log"
echo "output   figures/"
