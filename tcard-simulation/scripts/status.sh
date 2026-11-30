#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Is anything running, and how far has it got?
#
#   bash scripts/status.sh
# ---------------------------------------------------------------------------
cd "$(dirname "$0")/.."

echo "=== processes ==="
if pgrep -u "$USER" -af run_simulation.R > /dev/null 2>&1; then
  pgrep -u "$USER" -af run_simulation.R | sed 's/^/  /'
else
  echo "  nothing running"
fi

echo
echo "=== progress ==="
found=0
for f in results/*/*_progress.log; do
  [ -e "$f" ] || continue
  found=1
  echo "  $f"
  echo "    $(grep -c 'DONE ' "$f") done, $(grep -c 'FAIL ' "$f") failed"
  tail -3 "$f" | sed 's/^/    /'
done
[ "$found" = 0 ] && echo "  no progress files yet"

echo
echo "=== log tails ==="
for f in logs/stage*.log; do
  [ -e "$f" ] || continue
  echo "  $f"
  tail -2 "$f" | sed 's/^/    /'
done
