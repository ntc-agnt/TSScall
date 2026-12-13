#!/usr/bin/env bash
# Equivalence gate for the optimized downstream utils vs their originals.
#
# TSSclassify: CANONICAL byte-identity -- identical after sorting each ";"-joined
#   multi-value column. The original emits those in randomized Perl hash order
#   (not byte-reproducible with itself); the optimized emits them sorted. canon.pl
#   sorts the ";"-values in every field so the two are compared on content.
# CLUSTERclassify: EXACT byte-identity -- its lists come out in GTF order, so no
#   canonicalization is needed. Uses gen_clustered (realistic tight clusters);
#   gen_synth/gen_dense assign cluster ids to random-position TSS (multi-Mb spans),
#   fine for correctness but wrong for CLUSTERclassify timing.
#
#   usage: run_equivalence.sh [workdir] [sizes...]   (default sizes: 2000 10000)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
UTILS="$(dirname "$HERE")"; REPO="$(dirname "$UTILS")"
WORK="${1:-$(mktemp -d)}"; [ $# -gt 0 ] && shift || true
SIZES="${*:-2000 10000}"
fail=0

echo "== TSSclassify.pl  (canonical byte-identity) =="
for gen in gen_synth gen_dense; do
  for G in $SIZES; do
    d="$WORK/${gen}_$G"; python3 "$HERE/$gen.py" "$G" "$d" >/dev/null
    mO=$(perl "$UTILS/TSSclassify.pl"           "$d/synth.detail.txt" "$d/synth.gtf" 2>/dev/null | perl "$HERE/canon.pl" | md5sum | cut -d' ' -f1)
    mo=$(perl "$UTILS/TSSclassify_optimized.pl" "$d/synth.detail.txt" "$d/synth.gtf" 2>/dev/null | perl "$HERE/canon.pl" | md5sum | cut -d' ' -f1)
    if [ "$mO" = "$mo" ]; then echo "  PASS  $gen G=$G  $mo"; else echo "  FAIL  $gen G=$G  orig=$mO opt=$mo"; fail=1; fi
  done
done

echo "== CLUSTERclassify.py  (exact byte-identity, realistic tight clusters) =="
export PYTHONPATH="$REPO${PYTHONPATH:+:$PYTHONPATH}"
for G in $SIZES; do
  d="$WORK/gen_clustered_$G"; python3 "$HERE/gen_clustered.py" "$G" "$d" >/dev/null
  python3 "$UTILS/CLUSTERclassify.py"           "$d/synth.detail.txt" "$d/synth.gtf" "$d/c_o.txt" 2>/dev/null
  python3 "$UTILS/CLUSTERclassify_optimized.py" "$d/synth.detail.txt" "$d/synth.gtf" "$d/c_p.txt" 2>/dev/null
  mO=$(md5sum < "$d/c_o.txt" | cut -d' ' -f1); mo=$(md5sum < "$d/c_p.txt" | cut -d' ' -f1)
  if [ "$mO" = "$mo" ]; then echo "  PASS  gen_clustered G=$G  $mo"; else echo "  FAIL  gen_clustered G=$G  orig=$mO opt=$mo"; fail=1; fi
done
[ $fail -eq 0 ] && echo "ALL PASS" || echo "FAILURES"; exit $fail
