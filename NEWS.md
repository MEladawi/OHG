# OHG 2.0.0

The p-values are exact now, and `NLES` changes meaning, so this is a major release:
p-values from 1.0.0 carry shuffling error that is gone, and the `NLES` columns of the
two versions are not directly comparable. Tie handling also changed, so cutoffs and
leading edges can differ from 1.0.0 for some pathways.

## Breaking changes

* A duplicated gene id in `ranked_genes` is an error. 1.0.0 kept the top-most copy with a
  warning, and development versions kept the copy with the largest `|rank_stat|`. Both
  choices favour genes measured by several features: with no signal and two or three
  features per pathway gene, the test rejected 42.5% and 80.8% of the time at the 5% level
  (`inst/validation/duplicate_stress.R`). Collapse the table to one result per gene before
  ranking, by a gene-level test or a rule that does not look at the statistic, such as the
  feature with the highest average expression.
* `p_value` is the exact p-value of the cutoff search. It was estimated by shuffling, by
  default with an adaptive number of shuffles (Besag and Clifford 1991). The null
  hypothesis is the same: a random gene set of the same size, scanned in the same way,
  with tied genes as blocks, `max_cutoff_frac` and `min_hits`. The result does not depend
  on `seed` or `n_perm`, and nothing limits its resolution short of the smallest
  normal double (about 2.2e-308), which is the lowest value reported. On a contrast with
  3,428 GO:BP sets the run takes 8 seconds instead of 110 on 8 cores. The README has a
  study of the two calculations; the previous engine is kept under the git tag
  `adaptive-engine`.
* Removed with the shuffling engine: the arguments `method`, `target_hits`, `n_perm_max`
  and `alpha`, and the columns `n_perm_used`, `n_exceed` and `resolution_limited`.
* `n_perm` and `seed` now concern `NLES` only. Without `weight` nothing is drawn and the
  session's random-number state is left alone.
* `NLES` is now a ratio, `E_obs / E_null`: the leading-edge magnitude in multiples
  of a typical random leading edge (`1` = typical). It was a robust z-score,
  `(E_obs - median(E_b)) / mad(E_b)`, which is negative for a leading edge smaller
  than a typical random one. `NLES_signed = dir_sign * NLES` then pointed against
  the tested direction for such pathways (a below-typical down pathway came out
  positive). The ratio is never negative, so the sign of `NLES_signed` is always
  the tested direction, as with GSEA's NES. `NLES < 1` where the old score was
  negative. The z-score is no longer reported, and `min_nles_support`, which gated it,
  is removed. A null with zero spread (for example, constant weights) used to blank
  `NLES`; the ratio needs only `min_perm_nles` usable draws and a positive `E_null`.
* The column `mHG_stat` is removed; it is `10^-neg_log10_mHG`.
* Only `ohg_enrichment()`, `plot_ohg_leading_edge()`, `read_gmt()`, `ohg_shrink_lfc()`
  and `ohg_winsorize()` are exported. `ohg_statistic()`, `ohg_permutation_null()`,
  `compute_effect()`, `infer_direction()`, `tie_boundaries()`, `validate_inputs()` and
  `coerce_gene_sets()` are internal now; `build_nulls()` and `prune_gene_sets()` are
  gone.
* `ohg_shrink_lfc()` loses its `method` argument, which had one possible value.
* New columns: `E_null` (median of the null leading-edge magnitudes) and `NLES_status`
  (`"ok"`, `"no_weight"`, `"insufficient_perm"`, `"zero_null"`, `"nonfinite"`).
* The `direction` column is now always present, also for single-direction runs.
* The null behind `E_null` and `NLES` is exactly `n_perm` draws per set size, so it does not
  depend on how many other pathways share the set size. Each set size reads an independent
  random stream (`parallel::nextRNGStream()`), and only the genes of a random set that fall
  within the cutoff limit are drawn, which gives the same distribution. For a given `seed`
  the values of `E_null` and `NLES` differ from every earlier version.
* `hits` is a list column (one character vector of leading-edge ids per row, in
  rank order from the tested end), so ids containing spaces survive. For a flat
  file, join it first: `res$hits <- vapply(res$hits, paste, "", collapse = ";")`.
* `plot_ohg_leading_edge()` defaults to `max_cutoff_frac = 0.25`, the default of
  `ohg_enrichment()`; it used to scan the whole list. The arguments of 1.0.0
  that remain keep their order in every function; new ones come last.
* Inputs that used to be accepted silently are now errors: logical values for numeric
  arguments (`max_cutoff_frac = TRUE`) or as gene ids, a blank name of a gene set in any
  kind of collection, a matrix with more than one column where a vector
  is expected, `rank_stat` or `weight` whose names do not match `ranked_genes`, a
  `.gmt` file that is not UTF-8 or that holds a NUL byte, numbers with a class such as
  `integer64` (as ids or values, in every function), `NaN` as a gene id, and a factor
  with dimensions.
* New columns `tied_tails` (after `direction`) and `hits_pos`, `hits_neg`,
  `hits_zero` (after `leading_edge_fraction`); see *New features*.
* Pathways with fewer genes than `min_hits` are no longer counted in the
  multiple-testing family: they can never reach an eligible cutoff, whatever the
  ranking. With `min_hits > 1`, `p_adjust` can be smaller than before.
* Genes tied on `rank_stat` are put in a fixed order (by id, independent of locale)
  before testing, so the order in which tied genes were listed no longer moves
  `E_null` or `NLES`. Results for tied rankings can differ slightly
  from earlier versions.
* When no pathway has an eligible leading edge the result is a zero-row tibble
  with every column, and a warning; it used to be an error.
* Rows tied on `p_value` are ordered by decreasing `neg_log10_mHG`, then `pathway`
  and `direction`. `p_value` and `p_adjust` carry no names.

## New features

* The new column `n_perm_nles` (after `E_null`) reports the null draws that have a
  leading edge, which `min_perm_nles` is compared with. Where a small set, a high
  `min_hits` or a low `max_cutoff_frac` leaves too few, raise `n_perm`.
* `hits_pos`, `hits_neg` and `hits_zero` count the leading-edge genes by the sign of
  their `rank_stat`. `direction` names the tested end of the list, not the sign of
  its genes; on a mostly negative ranking a set can sit at the top while its genes
  are negative, and these counts show it.
* `tied_tails`: with `collapse_both`, `TRUE` when the two ends were equally enriched
  (equal p-value and an equal statistic up to rounding), so the kept direction
  (`"up"`) is arbitrary.
* Gene ids can be whole numbers, such as Entrez ids, in the ranked list and in the gene
  sets. They are written out in full: `100000` is `"100000"`, not `"1e+05"`.
* `min_hits` larger than the deepest allowed cutoff gives an explicit warning: no
  pathway can have a leading edge.
* The NLES warnings come once per run, naming how many pathways each gate affected,
  instead of once per set size and direction.

### Migrating from 1.0.0

* Drop `method`, `target_hits`, `n_perm_max` and `alpha` from calls; there is nothing to set
  for the p-value any more. Code that read `n_perm_used`, `n_exceed` or
  `resolution_limited` can drop them too: no p-value is limited in resolution.
* Code that used `NLES` as a z-score: use the ratio, whose neutral value is 1 instead of
  0. The z-score is not available any more; drop `min_nles_support` from calls.
* Code that used `mHG_stat`: use `10^-neg_log10_mHG`.
* Code that called one of the functions that are no longer exported: `ohg_enrichment()`
  does the same work.
* Code that read the direction from the sign of `NLES_signed`: it now works as
  intended, but prefer the `direction` column, which is present even when `NLES`
  is `NA` or `0`.
* Code that dropped or expected a missing `direction` column on single-direction
  runs: the column is now always there.
* Code that split `hits` on spaces: it is now a list column; use it directly, or
  join it with `vapply(hits, paste, "", collapse = ";")` for export.
* Code that caught the "No pathway had overlap >= 1." error: check `nrow(res) == 0`.

## Bug fixes

* A character matrix as `ranked_genes` passed the duplicate check, which compares rows,
  while every cell counted as a gene: a one-gene set could be reported with an overlap
  of 3 and a small p-value.
* `read_gmt()` reads UTF-8 in every locale. Under a C locale non-ASCII gene ids were
  altered silently.
* A large, dense gene set (45,000 of 50,000 genes) no longer fails with an integer
  overflow, and its draws are made in small chunks, which bounds the memory.
* A tiny positive `max_cutoff_frac` allows at least one rank; it could round to none.
* `read_gmt()` trims Unicode white space, as `ohg_enrichment()` does.
* Mathematically equal tail probabilities computed from different cutoffs differ by
  a few units in the last place, with a platform-dependent sign. Exact comparisons
  on them decided which cutoff won and whether a permutation counted as an
  exceedance, which could change a p-value across the 0.05 line (0.044 against an
  exact 0.050 in a 48-gene example). Log-probability comparisons now use a small
  relative tolerance (1e-12); ties go to the deepest tied cutoff and count as equally
  extreme.
* Missing, empty and whitespace-only gene ids in `ranked_genes` are now an error.
  They used to match the same values in a gene set, so a set of blank ids could be
  called significant. A gene-set list with a missing name is rejected too.
* A named `rank_stat` no longer disables the tie-free fast path (about ten times
  slower, same result).
* `collapse_both = TRUE` now picks the tail with the smaller raw p-value before the
  factor-two penalty. Clipping first made both tails 1 whenever both had
  `p >= 0.5`, and the up row won regardless.
* `seed = NULL` now draws a fresh base seed from the session RNG on every call.
  Restoring the RNG state on exit made consecutive `seed = NULL` calls repeat the
  same permutations. The session RNG advances by one draw, and `set.seed()` before
  the call reproduces it.
* `plot_ohg_leading_edge()` gains a `direction` argument (last position) and prepares
  the list like `ohg_enrichment()` (sort, id checks), so its marked cutoff
  matches `cutoff_rank`. It used to plot the up end only.
* `seed`, `robust_nles` and `collapse_both` are validated up front. `seed` must be
  a whole number within the integer range: `1.1` and `1.9` gave the same
  permutations, and beyond the range every set size shared one stream.
* `max_cutoff_frac * N` is snapped to the nearest integer when it is within a few
  units in the last place of one before rounding up: `0.07 * 100` gave `L = 8`
  instead of 7. `plot_ohg_leading_edge()` uses the same rule.
* `collapse_both` compares the p-values and the statistics of the two tails with the
  package's rounding tolerance, so mathematically equal tails are a tie (kept as `"up"`,
  flagged by `tied_tails`) instead of being decided by floating-point noise.
* Ids made only of Unicode white space (no-break, figure or thin space) are blank:
  an error in `ranked_genes`, dropped from gene sets, rejected as set names.
* `p_adjust_method` must be a single method name; `min_hits` is bounded by the
  integer range (`3e9` crashed).
* `gene_sets` given as a directory, a missing file or a data frame is an error that says
  so; `read_gmt()` reports malformed lines by line number. A line whose gene fields are
  only blank is dropped with the same warning as one without gene fields, and a file in
  which no line has a gene is an error.
* An integer64 vector (bit64) was read as the bits of a double: ranks, ids and magnitudes
  changed without an error, and two significant pathways became one with an adjusted
  p of 0.93. Numbers with a class are now rejected.
* The NLES warning counts the rows that are returned: with `collapse_both` it could name a
  discarded tail. The constant-weight warning says `NLES` is 1 where it is estimable.
* `neg_log10_mHG`, `NLES_signed` and whole-number ids never show a negative zero.
* `ranked_genes` accepts a factor and reads its labels, never its codes, as gene sets and
  `plot_ohg_leading_edge()` already did.
* The tie message counts every gene of a tie block: for `c(1, 1, 2, 2)` it said 50%.
* `E_obs` is always a double; with integer weights an odd-sized leading edge gave an
  integer. The overflow guard of the median and mean divides by the largest magnitude, so
  three copies of the largest double no longer give `Inf`.
* `plot_ohg_leading_edge()` validates `gene_set`, `max_cutoff_frac` and `min_hits`.
* `NLES_status` is `"nonfinite"` when the ratio overflows (it reported `Inf` as
  `"ok"`); `E_null` is `NA`, not `NaN`, when no shuffle had a leading edge.
* Warning texts are accurate: "mean" under `robust_nles = FALSE`, and all-zero weights get one warning saying `NLES` will be
  `NA`.
* `ohg_winsorize()` warns when `x` has no finite value or when the cap erases every
  nonzero value; `ohg_shrink_lfc()` rejects `se <= 0`.
* Parallel runs no longer warn on every call, and they leave the `future` plan of the
  session alone.
* A score at the reporting floor, or one much stronger than the others of its set size, no
  longer slows the exact pass for the whole size; the values are unchanged.

## Performance

* Rankings with ties are scored in time proportional to the set size, not the list
  length. A 20,000-gene run with ties is about 7 times faster, close to an untied one.
* The up and down ends of one set size share one exact pass and the same draws whenever
  their tie blocks match (always on a continuous ranking).
* Parallel runs send workers only what they need and spread the work evenly; large and
  small set sizes used to go to different workers.
* Null draws are scored in bulk, and a tail probability that several of them need is
  computed once. All gene sets are matched to the ranking in one call, and `read_gmt()`
  cleans each distinct gene id once (about ten times faster); a `.gmt` path given to
  `ohg_enrichment()` is no longer cleaned a second time.
* All of these leave the results identical.

## Dependencies

* `dplyr` and `purrr` are no longer imported; the package imports only `methods`,
  `parallel`, `stats` and `tibble`. Parallel runs use `parallel`, which comes with R;
  `future` and `furrr` are no longer needed.

## Documentation

* The README states the competitive null hypothesis and its exchangeability
  assumption at the top, with the size of the error under within-pathway correlation, describes `NLES` as a descriptive relative magnitude, and notes its
  association with cutoff depth.
* The README and `?ohg_enrichment` describe OHG as a tool for exploration under a
  gene-label null and point to sample-level methods (CAMERA, ROAST) or an independent
  cohort for confirmatory inference. The correlation example uses the deployed rule, both
  ends collapsed (5.0%, 10.1% and 15.0% at correlations 0, 0.05 and 0.10), and adds a
  null family of 20 pathways, where BH made at least one discovery in 5.2%, 27.9% and
  57.5% of the families and BY in 1.4%, 12.9% and 36.1%.
* The shortlist in the quick start is ordered by `p_value`, with `NLES` shown beside
  `overlap` and `cutoff_rank`; sorting by `NLES` put shallow calls on a few genes first.
  The two-pass recipe for big jobs reads the pathways once, settles their names first and
  skips the second run when nothing is significant.
* The README introduction describes OHG as a competitive test that samples genes,
  not subjects, and notes that agreement with GSEA on the same ranking is
  supporting evidence, not independent replication.
* `E_null` is documented as the mean under `robust_nles = FALSE`.
* The comparison with GOrilla, `xlmhg` and ActivePathways in the README is corrected.
* The README comparison with GSEA was rerun with this version and rewritten. The earlier
  text said that OHG calls have more compact leading edges and that OHG reports a broad
  program with fewer redundant terms; the rerun does not support either statement. It now
  shows raw p-values next to the adjusted ones, the range of GSEA calls over five seeds
  and the number of OHG calls at three cutoff limits.
* `inst/validation/` in the repository holds the scripts and results behind the
  statistical claims: the exact p-value against an independent calculation, its level at
  every threshold, the comparison with the shuffling engine, and
  false-discovery rates for both tails, tied and overlapping sets. It is not part
  of the package build.
* The repository runs `R CMD check` on Linux, macOS and Windows through GitHub
  Actions.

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
