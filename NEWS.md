# OHG 2.0.0

`NLES` changes meaning, so this is a major release: results from 1.0.0 and 2.0.0
are not directly comparable on the `NLES` column. Tie handling also changed, so
p-values, cutoffs and leading edges can differ from 1.0.0 for some pathways.

## Breaking changes

* `NLES` is now a ratio, `E_obs / E_null`: the leading-edge magnitude in multiples
  of a typical random leading edge (`1` = typical). It was a robust z-score,
  `(E_obs - median(E_b)) / mad(E_b)`, which is negative for a leading edge smaller
  than a typical random one. `NLES_signed = dir_sign * NLES` then pointed against
  the tested direction for such pathways (a below-typical down pathway came out
  positive). The ratio is never negative, so the sign of `NLES_signed` is always
  the tested direction, as with GSEA's NES. `NLES < 1` exactly when the old score
  was negative.
* New columns: `E_null` (median of the null leading-edge magnitudes), `NLES_z` (the
  former `NLES`) and `NLES_status` (`"ok"`, `"no_weight"`, `"insufficient_perm"`,
  `"zero_null_median"`, `"nonfinite"`).
* The `direction` column is now always present, also for single-direction runs.
* With `method = "adaptive"`, the null behind `E_null`, `NLES` and `NLES_z` now uses
  the baseline draws only (`B0 = max(n_perm, min_perm_nles)`), so it no longer
  depends on the stopping rule or on how many other pathways share the set size.
  For adaptive runs, `NLES_z` therefore differs slightly from the 1.0.0 `NLES`; with
  `method = "permutation"` it is identical.
* `min_nles_support` now gates `NLES_z` only. A null with zero spread (for example,
  constant weights) gives `NLES = 1` and `NLES_z = NA`; the ratio is gated only by
  `min_perm_nles` and a non-positive `E_null`.

### Migrating from 1.0.0

* Code that used `NLES` as a z-score: use `NLES_z`.
* Code that read the direction from the sign of `NLES_signed`: it now works as
  intended, but prefer the `direction` column, which is present even when `NLES`
  is `NA` or `0`.
* Code that dropped or expected a missing `direction` column on single-direction
  runs: the column is now always there.
* `NLES` thresholds: the neutral value is `1`, not `0`.

## Bug fixes

* Mathematically equal tail probabilities computed from different cutoffs differ by
  a few units in the last place, with a platform-dependent sign. Exact comparisons
  on them decided which cutoff won and whether a permutation counted as an
  exceedance, which could change a p-value across the 0.05 line (0.044 against an
  exact 0.050 in a 48-gene example). Log-probability comparisons now use a small
  relative tolerance; ties go to the deepest tied cutoff and count as exceedances.
* Missing, empty and whitespace-only gene ids in `ranked_genes` are now an error.
  They used to match the same values in a gene set, so a set of blank ids could be
  called significant. A gene-set list with a missing name is rejected too.
* A duplicated gene now keeps the copy with the largest `|rank_stat|`. It kept the
  top-most copy, which on a down run was the weakest one.
* A named `rank_stat` no longer disables the tie-free fast path (about ten times
  slower, same result).
* `collapse_both = TRUE` now picks the tail with the smaller raw p-value before the
  factor-two penalty. Clipping first made both tails 1 whenever both had
  `p >= 0.5`, and the up row won regardless.
* `seed = NULL` now draws a fresh base seed from the session RNG on every call.
  Restoring the RNG state on exit made consecutive `seed = NULL` calls repeat the
  same permutations. The session RNG advances by one draw, and `set.seed()` before
  the call reproduces it.
* The default `n_perm_max` no longer overflows to `NA` for a small `alpha` or many
  tests, and never sits below the baseline `B0`.
* `build_nulls()` gives the same draws for any `n_cores`.
* `plot_ohg_leading_edge()` gains a `direction` argument, prepares the list like
  `ohg_enrichment()` (de-duplication, id checks), and defaults to
  `max_cutoff_frac = 0.25`, so its marked cutoff matches `cutoff_rank`. It used to
  plot the up end only, with an unrestricted scan.
* `seed`, `robust_nles` and `collapse_both` are validated up front.

## Documentation

* A capped (`resolution_limited`) p-value is described as valid but imprecise. It
  was described as a conservative lower bound, which it is not.
* The README states the competitive null hypothesis and its exchangeability
  assumption, describes `NLES` as a descriptive relative magnitude, and notes its
  association with cutoff depth.

# OHG 1.0.0

First stable release. The public API and the result schema are now stable.

## Bug fixes

* `NLES` is now reported under the default `max_cutoff_frac = 0.25`. The leading-edge
  magnitude null was being poisoned by permutation draws whose hits all fell below the
  cutoff cap `L`: those draws have no leading edge, but they were folded into the null
  as `NA`, which silently gated `NLES` to `NA` for every pathway — even with a clean,
  well-spread `weight` — and emitted a warning that wrongly blamed the weight vector.
  The null now conditions on a non-empty leading edge, the same event the observed
  score conditions on, so `NLES` is reported whenever the null is genuinely
  informative. The stability gate still returns `NA` only when there are truly too few
  usable permutations or the null spread is near zero.
* The caller's global random-number state is now restored on exit even when
  `seed = NULL` (a `seed = NULL` run could previously leave `.Random.seed` altered).

## Breaking changes

* Removed three result columns that were exact duplicates of others:
  `leading_edge_size` (identical to `cutoff_rank`), `n_leading_edge` (identical to
  `overlap`), and `NES_OHG` (identical to `NLES`). Use the canonical columns.

## Documentation

* `ohg_enrichment()` now documents every column of the returned tibble.

# OHG 0.1.1

Documentation and packaging only — no change to the analysis or results. Adds a
Zenodo DOI badge and `CITATION.cff`, clarifies the adaptive permutation budget,
sizes the comparison figures, and refines the OHG-vs-GSEA framing.

# OHG 0.1.0

First release.

Ordered / minimum-hypergeometric (mHG) pathway enrichment for ranked gene lists:
scan every cutoff, keep the most enriched, calibrate it against permutations, and
return an honest p-value, the exact leading-edge genes, and a separate effect size.

## Features

* `ohg_enrichment()` — one ranked gene list against a gene-set collection; one row
  per pathway, most enriched first.
* **Permutation-calibrated significance**, not the raw mHG statistic, so it is
  honest and BH/FDR-correctable.
* **Adaptive Besag–Clifford resampling** (default `method = "adaptive"`) removes the
  `1/(n_perm + 1)` p-value floor by spending extra permutations only where the
  significance decision is in doubt; `n_perm_used` / `resolution_limited` report what
  each pathway received. A fixed-`n_perm` `method = "permutation"` is also available.
* **Three separate axes, never pre-mixed:** significance (`p_value`, `p_adjust`),
  localization (`cutoff_rank`, `leading_edge_fraction`, `hits`), and magnitude
  (`NLES` / `NLES_signed`, a robust median/MAD Normalized Leading-Edge Score, gated
  to `NA` when the null is too thin to size reliably).
* **XL-mHG `L`/`X` restriction** (`max_cutoff_frac`, `min_hits`) keeps the optimal
  cutoff near the top, so a leading edge stays a short, interpretable gene list; the
  same restriction is applied to the null, so calibration stays valid.
* **Direction-aware:** `"up"`, `"down"`, or `"both"` (corrected together), with
  `collapse_both` for one row per pathway. Direction comes from the run and the sign
  of `rank_stat`, never from the effect weight.
* **Flexible gene-set inputs:** a named list, a `.gmt` file (MSigDB / Enrichr /
  g:Profiler), or a `GSEABase::GeneSetCollection`.
* **Helpers:** `read_gmt()`, `ohg_shrink_lfc()` (adaptive shrinkage via `ashr`),
  `ohg_winsorize()` (no-SE tail capping), and `plot_ohg_leading_edge()`.
* **Parallel and reproducible:** pass `n_cores > 1` (with `future` / `furrr`); OHG
  owns and restores the backend itself, and results are identical across core counts
  for a fixed `seed`.

## Recommended inputs

* Rank by signed significance, `rank_stat = sign(log2FC) * -log10(p)` — ordering by
  evidence, with magnitude left to `NLES`.
* `weight = abs(log2FC)`, cleaned first with `ohg_shrink_lfc()` (with a standard
  error) or `ohg_winsorize()`.

## Performance

A continuous metric has no ties, so the mHG kernel takes an O(*m*) fast path. A full
run on 19,484 genes against 3,759 GO:BP gene sets completes in about 1.5 minutes on 8
cores, with an adaptive permutation budget — a baseline of `n_perm = 2000`, escalating
to roughly 150,000 for near-significant pathways so their p-values resolve precisely.
