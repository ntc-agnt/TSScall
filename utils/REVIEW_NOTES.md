# utils/ review notes (deferred items)

Findings from a 2026-12 review of the TSScall downstream utilities. The two
crash bugs (B1, B2) were fixed in place; the items below are deferred TODOs.
**Any change to these scripts must keep output byte-identical** on inputs that
already worked (the same benchmark used for TSScall itself).

## A. Compatibility with the refactored (Py3 + numpy/pandas) TSScall

- **A1 — transitive numpy+pandas requirement.** `CLUSTERclassify.py`,
  `TSScompare.py`, and `TSSfilterToClusterRepresentatives.py` do
  `from TSScall import …`. Because `TSScall.py` now imports numpy and pandas at
  module top, these utils now need both importable at runtime (the pure-Python
  TSScall did not). Run them under an env that has numpy+pandas (`gga` does as of
  ntc_env PR #3). `requirements.txt` already declares both. TODO: note this in
  each util's `--help`/docstring, or decouple by importing the shared helpers
  from a dependency-free module.
- **A2 — de-facto library API contract.** The utils import five TSScall symbols:
  `readInReferenceAnnotation`, `writeBedHeader`, `sortList`, `isLessThan`,
  `isWithin`. These are currently preserved. TODO: treat them as a public API —
  any future TSScall cleanup/rename must keep their names and behavior, or add a
  thin shim, to avoid silently breaking the utils.

## C. Minor correctness / style (per REVIEW.md)

- `CLUSTERclassify.py:257-258`, `TSScompare.py:77-78` — `assert os.path.exists(...)`
  for input validation; use `raise`/`sys.exit` (asserts vanish under `python -O`).
- `bedgraph_oneBasedToZeroBased.py:23` — writes a double newline after `track`
  lines (unstripped `line` + `"\n"`); the usage string names the wrong script.
- `TSScheckForORIO.py:75` — bare `KeyError` if a BED chromosome is absent from
  chrom.sizes (chr-naming mismatch); its header check only catches `track`, not
  `browser`/blank lines.

## Optimization — profiled (2026-12), both super-linear and genuinely slow

Profiled on synthetic whole-genome input (100k transcripts / 200k detail rows):
the O(N²) nested scans are real pain, not theoretical.

- **`TSSclassify.pl`** — original 748 s (12.5 min); classifies each TSS by looping
  over *all* transcripts on its chromosome. **OPTIMIZED (replaced in place):**
  `TSSclassify.pl` is now the per-chromosome sorted-interval binary-search build —
  **10.8 s (~69×)** at whole-genome, near-linear, **canonically byte-identical**
  (see below). Pre-optimization original in git history (`v1.0-refactor` tag) +
  upstream lavenderac. ✅ done.
- **`CLUSTERclassify.py`** — `findOverlaps` was 81% of runtime (cluster×annotation
  scan). **OPTIMIZED (replaced in place):** `CLUSTERclassify.py` is now the
  per-chromosome interval-index build (sorted-by-start for overlap/proximal,
  sorted-by-tss for the closest gene) + binary search. On realistic tight clusters,
  whole-genome **78 s → 8.3 s (~9.4×)**, near-linear scaling, **exact** byte-identical
  (its lists come out in GTF order, not hash order, so no canonicalization needed).
  Pre-optimization original in git history (`v1.0-refactor` tag) + upstream
  lavenderac. ✅ done. (Smaller multiple than TSSclassify's ~69× because CLUSTERclassify has a
  larger irreducible floor — GTF parse + findClosestActiveTSS + I/O ≈ the residual
  8 s — but the O(N²) scan is eliminated and the gap widens with scale.)

Both tools — now the optimized builds, replaced in place — are gated by
`utils/tests/run_equivalence.sh`, which extracts the pre-optimization references
from git (default `REF_REV=v1.0-refactor`) rather than keeping duplicate copies
in-tree (TSSclassify canonical, CLUSTERclassify exact). Note: CLUSTERclassify timing needs
**tight** clusters (`gen_clustered.py`) — `gen_synth`/`gen_dense` assign cluster ids
to random-position TSS (multi-Mb spans), which is fine for correctness but defeats
the span-keyed interval index.

### Canonical byte-identity note (TSSclassify)

`TSSclassify.pl` is **not byte-reproducible with itself**: its `;`-joined
multi-value columns come out in randomized Perl hash order (`keys(%{$genes}})` /
`keys(%unique)`), so exact byte-identity to the original is impossible. The
accepted bar is **canonical byte-identity**: identical after sorting each
`;`-joined field (which the original scrambles) with every single-value/computed
field exact. The current `TSSclassify.pl` (the optimized build) emits those fields
**sorted (deterministic)** — a strict improvement. Validate with
`utils/tests/run_equivalence.sh` (sparse + dense multi-overlap inputs, any size).
