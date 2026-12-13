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

## Potential optimization (measure before investing)

Only two utils scale super-linearly; the rest are already O(N)/O(N log N):

- **`TSSclassify.pl`** — classifies each TSS by looping over *all* transcripts on
  its chromosome (O(TSS × transcripts)).
- **`CLUSTERclassify.py`** — `findOverlaps` loops each cluster over all
  annotations (O(clusters × annotations)); `findClosestActiveTSS` scans for the
  nearest active TSS (O(N²) when obsTSS are sparse).

Both are the interval-indexing pattern (sort once per chr, binary-search the
window) analogous to TSScall's searchsorted work. **But** they run on the
post-TSScall called-TSS set + GTF (far smaller than raw coverage), so profile a
real whole-genome run first — the O(N²) may be harmless in practice. Refactor
only if measured slow, and prove it byte-identical with an equivalence harness
(as for proTSScall).
