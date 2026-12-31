#!/bin/bash
# Run all checks; stop at the first failure.  About 3 minutes on one core.
# FULL=1 adds the random-member sample of verify/random_members.py (about 15 minutes more).
# SPENCE64 may point to E. Spence's file 64-18-2-6 (all srg(64,18,2,6)); verify/local.py then also runs Proposition 6.2(iii).
# PY selects the interpreter (needs numpy and python-igraph; the original package checkers also use networkx).
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-python3}
FULL=${FULL:-0}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
export MPLCONFIGDIR=${MPLCONFIGDIR:-$(mktemp -d)}

echo "== checksums"
sha256sum -c --quiet SHA256SUMS
(cd construct/srg598_20261230 && sha256sum -c --quiet SHA256SUMS)
echo "ok"

echo "== original package: its checkers reproduce their recorded output"
(cd construct/srg598_20261230 && $PY -B verify.py | diff - verify.out && $PY -B stats.py | diff - stats.out \
   && $PY -B autom.py | diff - autom.out)
echo "ok"

echo "== flag package: match.py reproduces the last eight lines of results.txt"
(cd construct/from598_20261230/flag598 && $PY -B match.py 2>/dev/null | diff - <(tail -n 8 results.txt))
echo "ok"

for s in rebuild spectral count holonomy cliques geometric local; do
  echo "== verify/$s.py"
  (cd verify && $PY -B "$s.py" > "$s.out" && cat "$s.out")
done
if [ "$FULL" = 1 ]; then
  echo "== verify/random_members.py"
  (cd verify && $PY -B random_members.py 12 | tee random_members.out)
fi
echo "ALL CHECKS PASS"
