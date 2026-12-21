#!/bin/bash
# Run all checks; stop at the first failure.  About 10 minutes by default.
#   FULL=1 adds: 5 random members per family member up to order 255, one member each on 3705 and
#   5986 vertices, a comparison of 4 random members of order 700 up to isomorphism, and 8 instead of 3
#   random members of the rematched family (about 35 minutes more).
# PY selects the interpreter (needs numpy, networkx and python-igraph; the original package
# verifiers in construct/site700 and construct/fano700 need only the standard library).
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-python3}
FULL=${FULL:-0}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

echo "== checksums"
sha256sum -c --quiet SHA256SUMS
(cd construct/site700 && sha256sum -c --quiet SHA256SUMS)
(cd construct/fano700 && sha256sum -c --quiet SHA256SUMS)

echo "== original verifier reproduces its recorded output"
(cd construct/site700 && $PY -I -S -B verify.py | diff - checks.txt)
(cd construct/fano700 && $PY -I -S -B -O verify.py | diff - verification.txt)
echo "ok"

echo "== Figure 2 is reproduced from the witness graph"
tmp=$(mktemp -d)
(cd note/figures && $PY -B make_fig_rematch.py "$tmp" > /dev/null)
diff "$tmp/fig_rematch.tikz" note/figures/fig_rematch.tikz
rm -r -- "${tmp:?}"
echo "ok"

run() {  # run a verify/ script, record its output in verify/<name>.out
  local name=$1; shift
  echo "== $name $*"
  $PY -B "verify/$name.py" "$@" | tee "verify/$name.out"
}
run bounds
run family_table
run prior
run histograms
run files
run reach
if [ "$FULL" = 1 ]; then
  run rematch 8
else
  run rematch 3
fi
if [ "$FULL" = 1 ]; then
  run family 5 big iso 4
else
  run family 2
fi
echo "ALL CHECKS PASS"
