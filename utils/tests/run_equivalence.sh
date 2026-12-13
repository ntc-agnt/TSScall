#!/usr/bin/env bash
# Canonical byte-identity check: TSSclassify_optimized.pl vs TSSclassify.pl.
# "Canonical" == identical after sorting each ";"-joined multi-value column.
# The ORIGINAL emits those columns in randomized Perl hash order (keys(%...)),
# so it is NOT byte-reproducible with itself; the optimized emits them sorted
# (deterministic). canon.pl sorts the ";"-values in every field so the two are
# compared on content, not the original's run-to-run ordering.
#   usage: run_equivalence.sh [workdir] [sizes...]   (default sizes: 2000 10000)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
UTILS="$(dirname "$HERE")"
WORK="${1:-$(mktemp -d)}"; [ $# -gt 0 ] && shift || true
SIZES="${*:-2000 10000}"
orig="$UTILS/TSSclassify.pl"; opt="$UTILS/TSSclassify_optimized.pl"
fail=0
for gen in gen_synth gen_dense; do
  for G in $SIZES; do
    d="$WORK/${gen}_$G"; python3 "$HERE/$gen.py" "$G" "$d" >/dev/null
    mO=$(perl "$orig" "$d/synth.detail.txt" "$d/synth.gtf" 2>/dev/null | perl "$HERE/canon.pl" | md5sum | cut -d' ' -f1)
    mo=$(perl "$opt"  "$d/synth.detail.txt" "$d/synth.gtf" 2>/dev/null | perl "$HERE/canon.pl" | md5sum | cut -d' ' -f1)
    if [ "$mO" = "$mo" ]; then echo "PASS  $gen G=$G  $mo"; else echo "FAIL  $gen G=$G  orig=$mO opt=$mo"; fail=1; fi
  done
done
[ $fail -eq 0 ] && echo "ALL PASS (canonical byte-identical)" || echo "FAILURES"; exit $fail
