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
* New columns: `E_null` (median of the null leading-edge magnitudes) and `NLES_status`
  (`"ok"`, `"no_weight"`, `"insufficient_perm"`, `"zero_null_median"`,
  `"nonfinite"`).
* The `direction` column is now always present, also for single-direction runs.
* With `method = "adaptive"`, the null behind `E_null` and `NLES` uses the first round
  of draws only (`B0 = max(n_perm, min_perm_nles)`), so it no longer depends on the
  stopping rule or on how many other pathways share the set size.
* `hits` is a list column (one character vector of leading-edge ids per row, in
  rank order from the tested end), so ids containing spaces survive. For a flat
  file, join it first: `res$hits <- vapply(res$hits, paste, "", collapse = ";")`.
* `plot_ohg_leading_edge()` defaults to `max_cutoff_frac = 0.25`, the default of
  `ohg_enrichment()`; it used to scan the whole list. Arguments of 1.0.0 keep their
  order in every function; new ones come last.
* Inputs that used to be accepted silently are now errors: logical values for numeric
  arguments (`max_cutoff_frac = TRUE`), a matrix with more than one column where a vector
  is expected, `rank_stat` or `weight` whose names do not match `ranked_genes`, and a
  `.gmt` file that is not UTF-8.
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
* With `method = "permutation"`, a pathway whose `n_perm` shuffles hold fewer than
  `target_hits` exceedances is now `resolution_limited`, with one warning when such
  a pathway is near significance. At the new default of `target_hits` that means
  fewer than 50 exceedances.
* `target_hits` defaults to 50 (it was 10), so adaptive p-values differ from 1.0.0. The
  relative Monte-Carlo error of a resolved p-value falls from about 32% to 14%. On a
  contrast with 3,428 GO:BP sets the run took 1.4 times as long, and the calls that
  changed between five seeds fell from 18 to 4. `target_hits = 10L` gives the old
  behavior; `target_hits = 100L` with `n_perm_max = 5e5` gives higher precision.
* `method = "exact"` is removed; it only stopped with "not implemented".
* Rows tied on `p_value` are ordered by decreasing `neg_log10_mHG`, then `pathway`
  and `direction`. `p_value`, `p_adjust` and `n_exceed` carry no names, and
  `n_perm_used` and `n_exceed` are always integers.

## New features

* New columns after `resolution_limited`: `L_hit` (a resolved `p_value` is
  `target_hits / L_hit`), `p_ci_low` and `p_ci_high` (pointwise 95% Monte-Carlo
  interval for `p_value`: exact negative-binomial, or exact binomial for a capped
  pathway) and `decision_stable`. They are `NA` under `method = "permutation"`.
* `decision_stable` is `TRUE` when the call `p_adjust <= alpha` is the same with every
  p-value of the family at its lower limit and every p-value at its upper limit. The
  correction couples the pathways, so moving one p-value at a time is not enough. It
  measures how sensitive a call is to Monte-Carlo error, not whether it is right, and
  never changes a p-value.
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
* The warning about capped pathways names the cap and is given only when the call of a
  capped pathway could change (`decision_stable = FALSE`).
* `min_hits` larger than the deepest allowed cutoff gives an explicit warning: no
  pathway can have a leading edge.
* The NLES warnings come once per run, naming how many pathways each gate affected,
  instead of once per set size and direction.

### Migrating from 1.0.0

* Code that used `NLES` as a z-score: use the ratio, whose neutral value is 1 instead of
  0. The z-score is not available any more; drop `min_nles_support` from calls.
* Code that used `mHG_stat`: use `10^-neg_log10_mHG`.
* Code that called one of the functions that are no longer exported: `ohg_enrichment()`
  does the same work. `OHG:::` still reaches them, without any promise to keep them.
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
* A non-finite `weight` on the weaker copy of a duplicated gene is an error; it was
  dropped before the check.
* A tiny positive `max_cutoff_frac` allows at least one rank; it could round to none.
* `read_gmt()` trims Unicode white space, as `ohg_enrichment()` does.
* Mathematically equal tail probabilities computed from different cutoffs differ by
  a few units in the last place, with a platform-dependent sign. Exact comparisons
  on them decided which cutoff won and whether a permutation counted as an
  exceedance, which could change a p-value across the 0.05 line (0.044 against an
  exact 0.050 in a 48-gene example). Log-probability comparisons now use a small
  relative tolerance (1e-12); ties go to the deepest tied cutoff and count as exceedances.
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
* `plot_ohg_leading_edge()` gains a `direction` argument (last position) and prepares
  the list like `ohg_enrichment()` (de-duplication, id checks), so its marked cutoff
  matches `cutoff_rank`. It used to plot the up end only.
* `seed`, `robust_nles` and `collapse_both` are validated up front. `seed` must be
  a whole number within the integer range: `1.1` and `1.9` gave the same
  permutations, and beyond the range every set size shared one stream.
* `max_cutoff_frac * N` is snapped to the nearest integer when it is within a few
  units in the last place of one before rounding up: `0.07 * 100` gave `L = 8`
  instead of 7. `plot_ohg_leading_edge()` uses the same rule.
* A tie in `|rank_stat|` between two copies of a duplicated gene (for example -5
  and +5) keeps the copy given first; it used to prefer the positive one. The
  duplicate warning says "the first copy" when `rank_stat` is `NULL`.
* `collapse_both` compares the two tails with the package's rounding tolerance, so
  mathematically equal tails are a tie (kept as `"up"`, flagged by `tied_tails`)
  instead of being decided by floating-point noise.
* Ids made only of Unicode white space (no-break, figure or thin space) are blank:
  an error in `ranked_genes`, dropped from gene sets, rejected as set names.
* `p_adjust_method` must be a single method name; `min_hits` is bounded by the
  integer range (`3e9` crashed).
* `gene_sets` given as a directory, a missing file or a data frame is an error that says
  so; `read_gmt()` reports malformed lines by line number.
* `plot_ohg_leading_edge()` validates `gene_set`, `max_cutoff_frac` and `min_hits`.
* `NLES_status` is `"nonfinite"` when the ratio overflows (it reported `Inf` as
  `"ok"`); `E_null` is `NA`, not `NaN`, when no shuffle had a leading edge.
* Warning texts are accurate: "mean" under `robust_nles = FALSE`, and all-zero weights get one warning saying `NLES` will be
  `NA`. The permutation-cap warning suggests raising `n_perm_max` 2 to 5
  times, and `target_hits` with it when the pathways are close to resolving, instead
  of a formula that could overflow to `NA`, name a cap below the one already used, or
  ask for far more permutations than needed.
* `ohg_winsorize()` warns when `x` has no finite value or when the cap erases every
  nonzero value; `ohg_shrink_lfc()` rejects `se <= 0`.
* Parallel runs no longer warn on every call: the fork check uses
  `parallelly::supportsMulticore()` (future 1.83.0 deprecated its own).

## Performance

* Rankings with ties are scored in time proportional to the set size, not the list
  length. A 20,000-gene run with ties is about 7 times faster, close to an untied one.
* The up and down ends of one set size draw the same permutations whenever their tie
  blocks match (always on a continuous ranking), so each block is drawn once and scored
  for both.
* Parallel runs send workers only what they need and spread the work evenly; large and
  small set sizes used to go to different workers.
* Null draws are scored in bulk, and after the first round only those that can count as
  an exceedance are scored. All gene sets are matched to the ranking in one call.
* All of these leave the results identical.

## Dependencies

* `dplyr` and `purrr` are no longer imported; the package imports only `methods`,
  `stats` and `tibble`. `parallelly` is suggested.

## Documentation

* A capped (`resolution_limited`) p-value is described as valid but imprecise. It
  was described as a conservative lower bound, which it is not.
* The help page and the README have a table of settings (exploratory, default, higher
  precision, sensitivity check), and explain what `resolution_limited` and
  `decision_stable` do and do not say.
* The help page gives the formula of `p_value` for resolved, capped and collapsed rows.
* The README states the competitive null hypothesis and its exchangeability
  assumption at the top, with the size of the error under within-pathway correlation, describes `NLES` as a descriptive relative magnitude, and notes its
  association with cutoff depth.
* The README introduction describes OHG as a competitive test that permutes gene
  labels, not samples, and notes that agreement with GSEA on the same ranking is
  supporting evidence, not independent replication. The shortlist recipe sorts by
  `NLES` (sorting by `NLES_signed` put every up pathway before every down one).
* The `n_perm_max` default is documented with the baseline
  `B0 = max(n_perm, min_perm_nles)`, and `E_null` as the mean under
  `robust_nles = FALSE`.
* The comparison with GOrilla, `xlmhg` and ActivePathways in the README is corrected.
* The README comparison with GSEA was rerun with this version and rewritten. The earlier
  text said that OHG calls have more compact leading edges and that OHG reports a broad
  program with fewer redundant terms; the rerun does not support either statement.
* `inst/validation/` in the repository holds the scripts and results behind the
  statistical claims: exact level and interval coverage on a dense grid of thresholds,
  and false-discovery rates for both tails, tied and overlapping sets. It is not part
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
