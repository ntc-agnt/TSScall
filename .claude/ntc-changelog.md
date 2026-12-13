# TSScall — revision changelog (for the NTC ecosystem manager)

<!-- THIS FILE IS OWNED BY THIS REPO. The ecosystem manager (ntc-ecosystem-context) READS it to
track pipeline revisions and keep its overseer context current; it does NOT overwrite it.
Append a new entry at the TOP whenever you make a notable change (a revision / version bump /
results-affecting fix), so the manager has visibility. Keep entries to one or two lines. -->

Entry format (newest first):
```
## <YYYY-MM-DD> · <version/tag or claude/branch> · <NTC-### if any>
- <one-line summary>; affects results: <yes|no>
```

<!-- entries below, newest first -->

## 2026-12-13 · claude/vibrant-clarke-6uqmti
- adopt optimized downstream utils IN PLACE (TSScall repo convention, like main TSScall.py): TSSclassify.pl and CLUSTERclassify.py ARE now the optimized builds; the _optimized files are gone. Pre-optimization originals preserved in git history and frozen at utils/tests/reference/ as the byte-identity regression gate (run_equivalence.sh repointed). affects results: no (canonical/exact byte-identical as validated)

## 2026-12-13 · claude/vibrant-clarke-6uqmti
- add CLUSTERclassify_optimized.py (original untouched): per-chromosome interval index (sorted-by-start overlap/proximal + sorted-by-tss closest-gene) + binary search replaces the O(N^2) findOverlaps scan. Realistic tight clusters, whole-genome 78s -> 8.3s (~9.4x), near-linear; EXACT byte-identical (deterministic GTF-order output, no canonicalization). Harness extended (utils/tests/gen_clustered.py + run_equivalence.sh). affects results: no (byte-identical)

## 2026-12-13 · claude/vibrant-clarke-6uqmti
- add TSSclassify_optimized.pl (original untouched): per-chromosome sorted-interval binary search replaces the O(N^2) transcript scan; whole-genome 748s -> 10.8s (~69x), near-linear. Canonically byte-identical (identical after sorting the hash-ordered multi-value columns; optimized emits them sorted = deterministic). Harness: utils/tests/run_equivalence.sh. affects results: no (canonical byte-identical)

## 2026-12-13 · claude/vibrant-clarke-6uqmti
- utils review: fix two latent crashes (TSSfilterToClusterRepresentatives 0-read-first-entry None deref; CLUSTERclassify invocation outside __main__ guard); byte-identical output on previously-working inputs. Deferred items (transitive numpy/pandas dep, API contract, minor style, optimization candidates) in utils/REVIEW_NOTES.md. affects results: no

## 2026-11-26 · claude/vibrant-clarke-6uqmti
- docs/thresholding_and_prefiltering.md: folded in genome-wide pre-filter reshuffle numbers (min4 vs raw: 4.2% dropped / 5.3% added at call-min 8) as whole-dataset confirmation of §1 non-monotonicity; anonymized the dataset name in the public docs. affects results: no (doc)
- PERFORMANCE.md: added real-data 3-way benchmark (hg38) — orig==refac byte-identical (8/8 completed cells), 10–184× speedup, raw-original time-bound (~46 GB, >24 h DNF); terminal-uTSS delta localized to chrY minus strand (additions only). affects results: no (doc)
- utils gate: dropped the in-repo frozen reference copies (utils/tests/reference/); run_equivalence.sh now extracts the pre-optimization originals from git (REF_REV, default v1.0-refactor tag) — the pristine source is already archived upstream (lavenderac) and in history. Gate ALL PASS. affects results: no (test infra)
