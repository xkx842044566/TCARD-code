#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Stage 4: draw the figure twice, from the archive and from results/one.
# Same script both times, so any visual difference is a difference in the data.
#
#   ./scripts/run4_figure.sh /path/to/archive
#   ./scripts/run4_figure.sh /path/to/archive 3      # n/p = 3 instead of 1.5
#   tail -f logs/stage4.log
#
# Output: figures/relimp_archive_np1p5.pdf
#         figures/relimp_newrun_np1p5.pdf
# ---------------------------------------------------------------------------
set -e
cd "$(dirname "$0")/.."
mkdir -p logs figures

if [ -z "$1" ]; then
  echo "usage: ./scripts/run4_figure.sh <archive_dir> [n/p, default 1.5]"
  exit 1
fi

ARCHIVE="$1"
NP="${2:-1.5}"

if [ ! -d "$ARCHIVE" ]; then
  echo "archive directory not found: $ARCHIVE"
  exit 1
fi

# The two calls are independent: a partial results/one must not stop the
# archive figure, and vice versa.
nohup bash -c "
  Rscript --vanilla scripts/plot_main_figure.R \
      --dir='$ARCHIVE' --out=figures --np=$NP --tag=archive \
      || echo '[warn] archive figure failed'
  if [ -d results/one ] && ls results/one/*.rds >/dev/null 2>&1; then
    Rscript --vanilla scripts/plot_main_figure.R \
        --dir=results/one --out=figures --np=$NP --tag=newrun \
        || echo '[warn] newrun figure failed'
  else
    echo '[info] results/one is empty; skipping the newrun figure'
  fi
" > logs/stage4.log 2>&1 &
echo "started  PID $!"
echo "log      logs/stage4.log"
echo "output   figures/"
