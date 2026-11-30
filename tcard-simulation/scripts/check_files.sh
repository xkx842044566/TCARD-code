#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# Are all 26 files present and current?
#
#   bash scripts/check_files.sh
#
# Compares every file against MANIFEST.md5. Anything reported as FAILED is a
# stale copy; anything reported as missing was never transferred. Mixed-vintage
# files are the single most common cause of confusing behaviour here, because
# each file works on its own and only the combination is wrong.
# ---------------------------------------------------------------------------
cd "$(dirname "$0")/.."

if [ ! -f MANIFEST.md5 ]; then
  echo "MANIFEST.md5 is missing -- copy the whole package again."
  exit 1
fi

echo "expected files: $(wc -l < MANIFEST.md5)"
echo "files present : $(find . -type f ! -name 'MANIFEST.md5' ! -path './results/*' ! -path './logs/*' ! -path './figures/*' | wc -l)"
echo

if md5sum -c MANIFEST.md5 2>&1 | grep -v ': OK$'; then
  echo
  echo "^ the lines above are stale or missing. Re-copy those files."
  exit 1
else
  echo "all files match the manifest"
fi
