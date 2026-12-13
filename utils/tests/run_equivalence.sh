#!/usr/bin/env bash
# Regression gate for the optimized downstream utils against the PRE-OPTIMIZATION
# originals. The originals are NOT duplicated in this repo -- the pristine Lavender
# source is archived upstream (the lavenderac fork we never push back to) and in
# this repo's own history. This gate extracts the reference from a git revision
# (default: the v1.0-refactor tag, which predates the util optimization and carries
# the pristine utils) and compares the current (optimized, in-place) tools to it.
#
# TSSclassify: CANONICAL byte-identity -- identical after sorting each ";"-joined
#   multi-value column (the original emits those in randomized Perl hash order;
#   canon.pl sorts the ";"-values in every field so the two compare on content).
# CLUSTERclassify: EXACT byte-identity (GTF-order output). Uses gen_clustered
#   (realistic tight clusters); gen_synth/gen_dense give multi-Mb cluster spans,
#   fine for correctness but wrong for CLUSTERclassify timing.
#
#   usage: run_equivalence.sh [workdir] [sizes...]      (default sizes: 2000 10000)
#   env:   REF_REV=<git rev with the pre-opt utils>     (default: v1.0-refactor)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
UTILS="$(dirname "$HERE")"; REPO="$(dirname "$UTILS")"
REF_REV="${REF_REV:-v1.0-refactor}"
WORK="${1:-$(mktemp -d)}"; [ $# -gt 0 ] && shift || true
mkdir -p "$WORK"
SIZES="${*:-2000 10000}"

# Extract the pre-optimization originals from the archive (git).
for f in TSSclassify.pl CLUSTERclassify.py; do
  if ! git -C "$REPO" cat-file -e "$REF_REV:utils/$f" 2>/dev/null; then
    echo "ERROR: cannot find utils/$f at git revision '$REF_REV'." >&2
    echo "       Set REF_REV to a revision that has the pre-optimization utils" >&2
    echo "       (e.g. the 'original' tag, or a checkout of upstream lavenderac)." >&2
    exit 2
  fi
done
REF_TC="$WORK/ref_TSSclassify.pl"; REF_CC="$WORK/ref_CLUSTERclassify.py"
git -C "$REPO" show "$REF_REV:utils/TSSclassify.pl"     > "$REF_TC"
git -C "$REPO" show "$REF_REV:utils/CLUSTERclassify.py" > "$REF_CC"
echo "reference: utils/{TSSclassify.pl,CLUSTERclassify.py} @ $REF_REV"
fail=0

echo "== TSSclassify.pl  (optimized vs $REF_REV; canonical byte-identity) =="
for gen in gen_synth gen_dense; do
  for G in $SIZES; do
    d="$WORK/${gen}_$G"; python3 "$HERE/$gen.py" "$G" "$d" >/dev/null
    mR=$(perl "$REF_TC"             "$d/synth.detail.txt" "$d/synth.gtf" 2>/dev/null | perl "$HERE/canon.pl" | md5sum | cut -d' ' -f1)
    mo=$(perl "$UTILS/TSSclassify.pl" "$d/synth.detail.txt" "$d/synth.gtf" 2>/dev/null | perl "$HERE/canon.pl" | md5sum | cut -d' ' -f1)
    if [ "$mR" = "$mo" ]; then echo "  PASS  $gen G=$G  $mo"; else echo "  FAIL  $gen G=$G  ref=$mR opt=$mo"; fail=1; fi
  done
done

echo "== CLUSTERclassify.py  (optimized vs $REF_REV; exact byte-identity, tight clusters) =="
export PYTHONPATH="$REPO${PYTHONPATH:+:$PYTHONPATH}"
for G in $SIZES; do
  d="$WORK/gen_clustered_$G"; python3 "$HERE/gen_clustered.py" "$G" "$d" >/dev/null
  python3 "$REF_CC"                   "$d/synth.detail.txt" "$d/synth.gtf" "$d/c_r.txt" 2>/dev/null
  python3 "$UTILS/CLUSTERclassify.py" "$d/synth.detail.txt" "$d/synth.gtf" "$d/c_o.txt" 2>/dev/null
  mR=$(md5sum < "$d/c_r.txt" | cut -d' ' -f1); mo=$(md5sum < "$d/c_o.txt" | cut -d' ' -f1)
  if [ "$mR" = "$mo" ]; then echo "  PASS  gen_clustered G=$G  $mo"; else echo "  FAIL  gen_clustered G=$G  ref=$mR opt=$mo"; fail=1; fi
done
[ $fail -eq 0 ] && echo "ALL PASS" || echo "FAILURES"; exit $fail
