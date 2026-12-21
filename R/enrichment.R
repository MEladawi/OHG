# Assemble one result-tibble row from a scored (pathway, direction). `rs` is the run's rank_stat in
# the run's order (NULL without one): the signs of the hits' rank_stat are counted,
# because `direction` names the tested end of the list, not the sign of its genes.
# Internal helper.
.result_row <- function(pathway, direction, set_m, st, rg, rs, eff,
                        p_value, n_perm_used, n_exceed, resolution_limited,
                        L_hit = NA_integer_,
                        p_ci_low = NA_real_, p_ci_high = NA_real_) {
  list(
    pathway = pathway, direction = direction, set_size = set_m,
    cutoff_rank = st$cutoff,
    overlap = st$overlap, leading_edge_fraction = st$overlap / set_m,
    hits_pos = if (is.null(rs)) NA_integer_ else sum(rs[st$le_idx] > 0),
    hits_neg = if (is.null(rs)) NA_integer_ else sum(rs[st$le_idx] < 0),
    hits_zero = if (is.null(rs)) NA_integer_ else sum(rs[st$le_idx] == 0),
    neg_log10_mHG = -st$log_stat / log(10), mHG_stat = exp(st$log_stat),
    p_value = unname(p_value), n_perm_used = as.integer(n_perm_used),
    n_exceed = as.integer(unname(n_exceed)),
    resolution_limited = unname(resolution_limited),
    L_hit = L_hit, p_ci_low = p_ci_low, p_ci_high = p_ci_high,
    decision_stable = NA,
    E_obs = eff$E_obs, E_null = eff$E_null, n_perm_nles = eff$n_perm_nles,
    NLES = eff$NLES,
    NLES_signed = eff$NLES_signed, NLES_z = eff$NLES_z, NLES_status = eff$NLES_status,
    tied_tails = NA,
    hits = rg[st$le_idx]
  )
}

# Bind rows from .result_row() into the result tibble, column by column: every
# field is a length-1 atomic except `hits`, which becomes a list column. Internal.
.bind_result_rows <- function(rows) {
  if (length(rows) == 0L) {
    return(tibble::tibble())
  }
  cols <- names(rows[[1L]])
  out <- lapply(cols, function(cn) {
    v <- lapply(unname(rows), `[[`, cn)
    if (cn == "hits") v else unlist(v, use.names = FALSE)
  })
  tibble::as_tibble(stats::setNames(out, cols))
}

# The result schema with zero rows: every column of ohg_enrichment()'s output, in
# order and with its type. Returned when no pathway has an eligible leading edge.
# Internal helper.
.empty_result <- function() {
  tibble::tibble(
    pathway = character(0), direction = character(0), tied_tails = logical(0),
    set_size = integer(0), cutoff_rank = integer(0), overlap = integer(0),
    leading_edge_fraction = numeric(0), hits_pos = integer(0),
    hits_neg = integer(0), hits_zero = integer(0), neg_log10_mHG = numeric(0),
    mHG_stat = numeric(0), p_value = numeric(0), p_adjust = numeric(0),
    p_adjust_method = character(0), n_perm_used = integer(0),
    n_exceed = integer(0), resolution_limited = logical(0),
    L_hit = integer(0), p_ci_low = numeric(0), p_ci_high = numeric(0),
    decision_stable = logical(0), E_obs = numeric(0), E_null = numeric(0),
    n_perm_nles = integer(0),
    NLES = numeric(0), NLES_signed = numeric(0), NLES_z = numeric(0),
    NLES_status = character(0), hits = list()
  )
}

#' Ordered hypergeometric (mHG) enrichment
#'
#' Runs the ordered / minimum-hypergeometric enrichment test for one ranked gene
#' list against a collection of gene sets. The reported `p_value` is a
#' permutation-calibrated p-value (significance); localization is reported by
#' `cutoff_rank` and `leading_edge_fraction`; magnitude by `NLES`. These three
#' axes are kept separate and never pre-mixed -- the package emits no composite
#' ranking column.
#'
#' @param ranked_genes Character vector of unique gene ids; the universe is this
#'   list (no separate universe-size argument). When `rank_stat` is supplied OHG
#'   sorts the genes by it, so the order you pass does not matter; with
#'   `rank_stat = NULL` the given order is taken as the ranking (best first).
#' @param gene_sets A named list of character vectors, a `.gmt` file path, or a
#'   `GSEABase::GeneSetCollection`.
#' @param rank_stat Numeric ordering statistic (ordering only -- never multiplied
#'   into the test); `NULL` assumes a fully-resolved order. Signed significance
#'   `sign(log2FC) * -log10(p)` is recommended (continuous, so few ties).
#'   Matched to `ranked_genes` by position, like `weight`; a named vector whose
#'   gene names contradict that order is an error.
#' @param weight Numeric effect magnitude (`abs()` is used; sign ignored); `NULL`
#'   yields `NLES = NA` with overlap-based outputs still reported. `abs(log2FC)` is
#'   recommended, ideally on a shrunken fold change (see [ohg_shrink_lfc()]).
#' @param direction `NULL` (inferred from the `rank_stat` sign), or one of
#'   `"up"`, `"down"`, `"both"`.
#' @param p_adjust_method Any `stats::p.adjust.methods`; default `"BH"` (FDR).
#' @param n_perm Baseline permutations per distinct set size (`B0`), raised where the
#'   `NLES` null needs more (see `min_perm_nles`). Also the fixed permutation count
#'   when `method = "permutation"`.
#' @param target_hits Exceedances (`h`) a pathway must accumulate before its
#'   sequential p-value is resolved as `h / L` (`method = "adaptive"`), `L` being
#'   the draw at which the `h`-th exceedance occurred. `h` is fixed before the run,
#'   which is what makes the p-value valid. The relative standard error of `h / L`
#'   is about `1 / sqrt(h)`: 32% at `10`, 14% at `50` (default), 10% at `100`. A
#'   pathway with p-value `p` needs about `h / p` draws; one that reaches
#'   `n_perm_max` first is capped. See *Choosing `target_hits` and `n_perm_max`*.
#'   Under `method = "permutation"` it only sets `resolution_limited`: a row with
#'   fewer exceedances among its `n_perm` draws is flagged.
#' @param n_perm_max Permutation cap (`B_max`). `NULL` (default) uses
#'   `max(1e5, ceil(n_tests / alpha), B0)` with `B0 = max(n_perm, min_perm_nles)`
#'   the baseline draws and `n_tests` the tested pathways times directions, so a
#'   rank-1 pathway can still clear `alpha` after correction. Only used when
#'   `method = "adaptive"`.
#' @param max_cutoff_frac Largest cutoff the scan may reach, as a fraction of the
#'   list: `L = ceil(max_cutoff_frac * N)`. Keeps the optimal cutoff (and the
#'   leading edge) near the top instead of placing it deep in the list on a
#'   diffuse whole-list shift. Default `0.25` (top quarter); lower it (e.g. `0.10`)
#'   to demand sharper signals, set `1` for the unrestricted scan. The same `L` is
#'   applied to the permutation null, so the p-value stays calibrated. The resolved
#'   `L` is attached to the result as `attr(x, "L_used")`.
#' @param min_hits Minimum leading-edge genes before a cutoff is eligible (XL-mHG
#'   `X`). Default `1` (off); `3`-`5` ignores "enrichment" resting on one or two top
#'   genes. Attached as `attr(x, "X_used")`. A set with fewer than `min_hits`
#'   genes in the list can never reach an eligible cutoff, so it is not tested and
#'   is left out of the multiple-testing family, like a set below `min_set_size`.
#' @param alpha Significance level used to set the default `n_perm_max` and as the
#'   threshold that `decision_stable` and the warning about cap-limited pathways
#'   refer to. Apart from that default cap it never changes a p-value.
#' @param min_set_size Significance-inclusion floor; does not gate `NLES`.
#' @param min_perm_nles Minimum permutations with a non-empty leading edge before
#'   `NLES` and `NLES_z` are reported (a stability gate). A small set, a high
#'   `min_hits` or a low `max_cutoff_frac` leaves many null draws without one. Under
#'   `method = "adaptive"` a run with `weight` therefore sizes the baseline of each
#'   set size so that enough draws are usable, as long as that fits under
#'   `n_perm_max`; if it does not, `NLES_status` is `"insufficient_perm"` and raising
#'   `n_perm_max` is the remedy. Under `method = "permutation"` the draws are fixed,
#'   so raise `n_perm`.
#' @param min_nles_support Minimum distinct null magnitudes before `NLES_z` is
#'   reported. Does not gate `NLES`.
#' @param robust_nles Median/MAD (default) versus mean/SD for `E_obs`, `E_null`
#'   and `NLES_z`.
#' @param collapse_both If `TRUE` with `direction = "both"`, keep the more
#'   significant direction per pathway (smaller raw `p_value`; on equal `p_value`
#'   the larger `neg_log10_mHG`, equal within a relative tolerance of `1e-12`
#'   counting as a tie, and a remaining tie keeps `"up"`), then apply a x2
#'   Bonferroni penalty before adjustment.
#' @param method One of `"adaptive"` (default; Besag-Clifford sequential
#'   Monte-Carlo, removing the `1/(n_perm + 1)` floor by spending extra
#'   permutations only on near-floor pathways) or `"permutation"` (fixed-`n_perm`
#'   empirical p-value).
#' @param seed Integer RNG seed (a whole number within `+/- .Machine$integer.max`),
#'   or `NULL` to draw one from the session's RNG.
#'   With `NULL` each call advances the session RNG by one draw, so repeated calls
#'   differ, and `set.seed()` before the call makes it reproducible. The session's
#'   RNG kind and state are restored on exit; the one thing R does not let a
#'   function restore is the spare normal deviate cached by
#'   `RNGkind(normal.kind = "Box-Muller")`, so with that non-default generator the
#'   `rnorm()` value after the call can differ.
#' @param n_cores Worker count. With `> 1` (and `future`/`furrr` installed) the
#'   per-size work -- null draws and pathway scoring -- runs in parallel. The
#'   package sets up the `future` plan itself (multicore where supported, else
#'   multisession) and restores the caller's plan on exit; just pass `n_cores`.
#'
#' @return A tibble, one row per `(pathway[, direction])` with an eligible leading
#'   edge (a tested pathway without one has `p_value = 1`, counts in the
#'   multiple-testing family and is not listed; when no pathway has one, a 0-row
#'   tibble with the same columns is returned with a warning), sorted by `p_value`
#'   (ties by decreasing `neg_log10_mHG`, then `pathway` and `direction`).
#'   The three reported axes are kept separate and never pre-mixed: significance
#'   (`p_value`/`p_adjust`), localization (`cutoff_rank`/`leading_edge_fraction`),
#'   and magnitude (`NLES`); the package emits no composite ranking column. The
#'   resolved cutoff restriction is recorded as `attr(x, "L_used")` (largest
#'   cutoff rank reached) and `attr(x, "X_used")` (minimum leading-edge hits).
#'   Columns:
#'   \describe{
#'     \item{`pathway`}{Gene-set name.}
#'     \item{`direction`}{The tested end of the list, `"up"` (the top) or `"down"`
#'       (the bottom). Always present. It names the end that was scanned, not the
#'       sign of the genes: a set can be enriched at the top while its genes have
#'       negative `rank_stat` (see `hits_pos`/`hits_neg`).}
#'     \item{`tied_tails`}{With `collapse_both`: `TRUE` when the two tails had equal
#'       `p_value` and an equal statistic (within the tolerance), so the kept
#'       direction (`"up"`) is arbitrary; `FALSE` otherwise. `NA` without
#'       `collapse_both`.}
#'     \item{`set_size`}{Pathway genes present in the ranked list (`m = |T intersect U|`).}
#'     \item{`cutoff_rank`}{Rank of the mHG-optimal cutoff (the leading-edge depth);
#'       never exceeds `L`.}
#'     \item{`overlap`}{Pathway genes at or above `cutoff_rank` (leading-edge size).}
#'     \item{`leading_edge_fraction`}{`overlap / set_size` -- the fraction of the
#'       set captured in the leading edge (localization).}
#'     \item{`hits_pos`, `hits_neg`, `hits_zero`}{Leading-edge genes with positive,
#'       negative and zero `rank_stat` (they sum to `overlap`). `NA` when
#'       `rank_stat` is `NULL`.}
#'     \item{`neg_log10_mHG`}{`-log10` of the mHG statistic (larger = sharper).}
#'     \item{`mHG_stat`}{The raw mHG statistic (a minimum tail probability, not a
#'       p-value).}
#'     \item{`p_value`}{Permutation-calibrated p-value (significance):
#'       `target_hits / L_hit` when resolved, `(n_exceed + 1) / (n_perm_used + 1)`
#'       when `resolution_limited` or under `method = "permutation"`. With
#'       `collapse_both` it is twice that value, capped at 1, while `L_hit`,
#'       `n_exceed` and `n_perm_used` keep describing the reported tail alone (14
#'       exceedances of 200 draws at `method = "permutation"` give 15 / 201 for the
#'       tail and 30 / 201 here).}
#'     \item{`p_adjust`}{Multiplicity-adjusted p-value.}
#'     \item{`p_adjust_method`}{The `stats::p.adjust` method used.}
#'     \item{`n_perm_used`}{Permutation draws spent on this set size and
#'       direction. For a resolved pathway it keeps counting after the pathway
#'       resolved, while its group draws on for a sibling that is still ramping;
#'       for a capped pathway it is `n_perm_max`.}
#'     \item{`n_exceed`}{Null draws at least as enriched as the observed statistic,
#'       over `n_perm_used` draws. A resolved pathway's reported `h / L` is fixed at
#'       its `target_hits`-th exceedance; exceedances its group draws later for a
#'       sibling add to `n_exceed` but do not change its `p_value`.}
#'     \item{`resolution_limited`}{`TRUE` when the p-value rests on fewer than
#'       `target_hits` exceedances: under `method = "adaptive"` the permutation cap
#'       was hit first; under `method = "permutation"` the `n_perm` draws held fewer.
#'       `p_value` is then `(n_exceed + 1) / (n_perm_used + 1)`: a valid Monte-Carlo
#'       p-value, slightly conservative on average, but imprecise. It is not a bound
#'       on the exact p-value and can sit on either side of it. It does not question
#'       the call: with `decision_stable = TRUE` the call is settled and only the
#'       p-value is limited by the cap. At the default cap this is the usual state of
#'       a significant pathway.}
#'     \item{`L_hit`}{The draw at which the `target_hits`-th exceedance occurred,
#'       so a resolved `p_value` is `target_hits / L_hit`. `NA` for capped pathways
#'       and under `method = "permutation"`.}
#'     \item{`p_ci_low`, `p_ci_high`}{Pointwise 95% Monte-Carlo interval for
#'       `p_value`: exact negative-binomial interval from `(target_hits, L_hit)` for
#'       resolved pathways, Clopper-Pearson from `(n_exceed, n_perm_used)` for capped
#'       ones. It measures simulation precision only (where the p-value would settle
#'       with unlimited permutations), not biological or sampling uncertainty, and
#'       the intervals do not cover the whole family simultaneously. Under
#'       `collapse_both` it is twice the smaller tail bound at each end, capped at
#'       1. `NA` under `method = "permutation"`.}
#'     \item{`decision_stable`}{`TRUE` when the call `p_adjust <= alpha` is the
#'       same with the p-values of all pathways at their lower interval ends and with
#'       all of them at their upper ends; `FALSE` marks a borderline call that more
#'       permutations could change. It never changes a p-value. `NA` under
#'       `method = "permutation"`.}
#'     \item{`E_obs`}{Observed leading-edge magnitude: median of `abs(weight)` over
#'       the leading-edge genes (mean when `robust_nles = FALSE`); `NA` when
#'       `weight` is `NULL`.}
#'     \item{`E_null`}{Median (mean when `robust_nles = FALSE`) of the permutation
#'       null of leading-edge magnitudes for the same set size and direction. Under
#'       `method = "adaptive"` the null is the baseline draws only, so it does not
#'       depend on the stopping rule or on other pathways of the same size.}
#'     \item{`n_perm_nles`}{Null draws with a non-empty leading edge, the number
#'       `E_null` rests on. `NA` when `weight` is `NULL`.}
#'     \item{`NLES`}{Normalized leading-edge score, `E_obs / E_null`: the leading
#'       edge's magnitude in multiples of a typical random leading edge (`1` =
#'       typical, `2` = twice). A descriptive relative magnitude, not a significance
#'       statistic, a pathway-wide fold change or a correction for cutoff depth;
#'       never negative. A very small positive `E_null` can make it very large, so
#'       read it next to `E_obs` and `E_null`. Reported separately from significance, but not
#'       independent of localization: deep, broad leading edges tend to have
#'       `NLES < 1`.}
#'     \item{`NLES_signed`}{`NLES` times the direction sign (`+` up, `-` down), as
#'       with GSEA's NES. A value of 0 has no direction.}
#'     \item{`NLES_z`}{Robust z-score `(E_obs - E_null) / mad(E_b)`, with `mad()`'s
#'       default consistency constant 1.4826 (`sd(E_b)` when `robust_nles = FALSE`;
#'       the meaning of `NLES` before version 2.0.0). `NLES < 1` exactly when `NLES_z < 0`. Also `NA`
#'       when the null spread is ~0 relative to the null magnitudes or the null has
#'       fewer than `min_nles_support` distinct values.}
#'     \item{`NLES_status`}{Why `NLES` is or is not reported: `"ok"`, `"no_weight"`,
#'       `"insufficient_perm"`, `"zero_null_median"` or `"nonfinite"`.}
#'     \item{`hits`}{List column: the leading-edge gene ids of each row, in rank
#'       order from the tested end. For a flat file, join them, e.g.
#'       `vapply(x$hits, paste, "", collapse = ";")`.}
#'   }
#'
#' @section Choosing `target_hits` and `n_perm_max`:
#' Set both before the run; every choice gives valid p-values.
#'
#' | Use | `target_hits` | `n_perm_max` |
#' |---|---|---|
#' | Exploratory | `10` | `NULL` (automatic) |
#' | Default | `50` | `NULL` (automatic) |
#' | Publication | `100` | `5e5` |
#' | Sensitivity check | `100` | `1e6` |
#'
#' The automatic cap is about `n_tests / alpha`. At that cap a pathway sitting on the
#' Benjamini-Hochberg threshold at rank `R` expects about `R` exceedances, and one
#' further inside the threshold expects fewer. A significant pathway is therefore capped
#' unless more than `target_hits` pathways are significant, and its precision is
#' set by `n_perm_max`. `target_hits` sets the precision of pathways that resolve before
#' the cap: those with larger p-values, and with a higher cap also those near the
#' significance boundary. To settle more calls, raise both.
#'
#' @examples
#' # Minimal: a fully-ordered list, no rank_stat/weight.
#' ranked <- paste0("g", 1:200)
#' sets <- list(HIT = ranked[1:12], MEH = sample(ranked, 15))
#' ohg_enrichment(ranked, sets, n_perm = 500L, seed = 1)
#'
#' # Recommended recipe from a DE table: rank by signed significance
#' # sign(log2FC) * -log10(p); clean the log-fold-change for the weight abs(clean_lfc).
#' # OHG sorts by rank_stat for you -- pass the genes in any order.
#' set.seed(1)
#' lfc <- rnorm(200, sd = 2) # toy log-fold-changes
#' p <- runif(200) # toy p-values
#' clean_lfc <- ohg_winsorize(lfc) # no SE here -> winsorize; else ohg_shrink_lfc()
#' ohg_enrichment(
#'   ranked, sets,
#'   rank_stat = sign(lfc) * -log10(p),
#'   weight = abs(clean_lfc),
#'   n_perm = 500L, seed = 1
#' )
#'
#' @export
ohg_enrichment <- function(ranked_genes, gene_sets, rank_stat = NULL, weight = NULL,
                           direction = NULL, p_adjust_method = "BH", n_perm = 2000L,
                           target_hits = 50L, n_perm_max = NULL,
                           max_cutoff_frac = 0.25, min_hits = 1L,
                           alpha = 0.05,
                           min_set_size = 3L, min_perm_nles = 1000L,
                           min_nles_support = 10L, robust_nles = TRUE,
                           collapse_both = FALSE, method = "adaptive",
                           seed = NULL, n_cores = 1L) {
  method <- match.arg(method, c("adaptive", "permutation"))
  adaptive <- method == "adaptive"

  # Fail loudly on out-of-range control knobs rather than letting them produce a
  # silent wrong p-value (e.g. target_hits = 0 -> p = 0) or an NA budget (e.g.
  # alpha = 0 -> b_max = NA) deep inside the engine. Each count is a single integer
  # >= 1; alpha is a probability in (0, 1).
  counts <- list(
    n_perm = n_perm, target_hits = target_hits, min_set_size = min_set_size,
    min_perm_nles = min_perm_nles, min_nles_support = min_nles_support,
    n_cores = n_cores
  )
  for (nm in names(counts)) {
    x <- counts[[nm]]
    if (length(x) != 1L || !is.numeric(x) || !is.finite(x) || x < 1 ||
      x != round(x) || x > .Machine$integer.max) {
      stop(sprintf("`%s` must be a single integer >= 1.", nm), call. = FALSE)
    }
  }
  # Counts are carried as integers from here on, so integer-valued doubles
  # (n_perm = 2000) give the same integer output columns as 2000L.
  n_perm <- as.integer(n_perm)
  target_hits <- as.integer(target_hits)
  min_set_size <- as.integer(min_set_size)
  min_perm_nles <- as.integer(min_perm_nles)
  min_nles_support <- as.integer(min_nles_support)
  n_cores <- as.integer(n_cores)
  if (!is.null(n_perm_max) && (length(n_perm_max) != 1L || !is.numeric(n_perm_max) ||
    !is.finite(n_perm_max) || n_perm_max < 1 || n_perm_max != round(n_perm_max) ||
    n_perm_max > .Machine$integer.max)) {
    stop("`n_perm_max` must be NULL or a single integer >= 1.", call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("`alpha` must be a single number in (0, 1).", call. = FALSE)
  }
  .check_seed(seed)
  for (nm in c("robust_nles", "collapse_both")) {
    x <- get(nm)
    if (!is.logical(x) || length(x) != 1L || is.na(x)) {
      stop(sprintf("`%s` must be TRUE or FALSE.", nm), call. = FALSE)
    }
  }

  if (length(min_hits) != 1L || !is.numeric(min_hits) || !is.finite(min_hits) ||
    min_hits < 1 || min_hits != round(min_hits) || min_hits > .Machine$integer.max) {
    stop("`min_hits` must be a single integer >= 1.", call. = FALSE)
  }
  min_hits <- as.integer(min_hits)

  v <- validate_inputs(ranked_genes, rank_stat, weight, p_adjust_method)
  sets <- coerce_gene_sets(gene_sets)
  dir <- infer_direction(v$rank_stat, supplied = direction)
  dirs <- if (dir == "both") c("up", "down") else dir

  # A set with fewer genes than min_hits can never reach an eligible cutoff, so it
  # is screened out with the size filter and stays out of the family (§7).
  pruned <- prune_gene_sets(sets, v$ranked_genes, min_set_size, v$N, min_hits = min_hits)
  if (length(pruned$kept) == 0L) {
    stop(
      "No gene set passed min_set_size = ", min_set_size, " and min_hits = ",
      min_hits, ".",
      call. = FALSE
    )
  }

  # XL-mHG restriction: the optimal cutoff may not sit deeper than L = the top
  # `max_cutoff_frac` of the list (so a "leading edge" stays near the top, not a
  # diffuse whole-list shift), and needs at least X = min_hits genes. Applied
  # identically to the observed statistic and the permutation null (statistic.R).
  if (!is.numeric(max_cutoff_frac) || length(max_cutoff_frac) != 1L ||
    !is.finite(max_cutoff_frac) || max_cutoff_frac <= 0 || max_cutoff_frac > 1) {
    stop("`max_cutoff_frac` must be a single number in (0, 1].", call. = FALSE)
  }
  L <- .cutoff_limit(max_cutoff_frac, v$N)
  X <- min_hits

  # Adaptive (Besag-Clifford) resampling removes the fixed-B floor 1/(n_perm+1).
  # Baseline draws B0 = max(n_perm, min_perm_nles) feed both the p-value and NLES;
  # the cap B_max defaults so a rank-1 pathway can still clear alpha after BH
  # (floor 1/(B_max+1) <= alpha / n_tests). n_perm0 == n_perm when adaptive = FALSE.
  n_tests <- length(pruned$kept) * length(dirs)
  n_perm0 <- if (adaptive) max(n_perm, min_perm_nles) else n_perm

  # Multiple-testing family size = every hypothesis that was TESTED, not just the
  # rows that survived the overlap >= 1 drop. A kept pathway whose hits all fall
  # below the cutoff cap was still tested; its permutation p-value is exactly 1 (a
  # null result), and it is dropped from the output only for tidiness. Adjusting
  # over the surviving subset alone would shrink the BH/BY denominator and make
  # every survivor's adjusted p-value anti-conservative (a pathway count of
  # n_kept reported as n_emitted inflates significance by n_kept / n_emitted).
  # Pass the full family size via `n` instead -- for BH this is identical to
  # carrying the omitted p = 1 hypotheses through adjustment, since their terms
  # (>= 1) never bind the cumulative minimum. Pathways removed by min_set_size are
  # NOT in the family, nor are sets smaller than min_hits (they can never reach an
  # eligible cutoff): both screens depend only on set size (independent of the
  # ranking), so they are legitimate pre-test filters. With collapse_both each
  # pathway's two tails become one reported hypothesis, so the family is the
  # pathway count there, not the per-tail count.
  collapse <- isTRUE(collapse_both) && dir == "both"
  n_family <- if (collapse) length(pruned$kept) else n_tests

  # Computed in double precision and capped at the integer range: n_tests / alpha
  # overflows as.integer() (-> NA) for small alpha or many tests. The default cap
  # also never sits below the baseline B0.
  b_max <- if (is.null(n_perm_max)) {
    as.integer(min(
      max(1e5, ceiling(n_tests / alpha), n_perm0),
      .Machine$integer.max
    ))
  } else {
    as.integer(n_perm_max)
  }
  # The cap must not sit below the baseline B0: the adaptive ramp draws B0 on its
  # first round, so b_max < B0 would draw past the cap and then finalize capped
  # pathways as (c + 1)/(b_max + 1) with c counted over the larger B0 -- yielding
  # p-values above 1. A cap below its own baseline is contradictory; fail loudly.
  if (adaptive && b_max < n_perm0) {
    stop(sprintf(
      "`n_perm_max` (%d) must be >= the adaptive baseline B0 = max(n_perm, min_perm_nles) = %d.",
      b_max, n_perm0
    ), call. = FALSE)
  }
  # seed = NULL: draw the base seed from the caller's RNG ONCE, before its state is
  # saved below. The restore then leaves the caller's stream advanced by exactly
  # that one draw, so consecutive calls get different draws while an outer
  # set.seed() still makes them reproducible. (Restoring the pre-call state instead
  # made every seed = NULL call repeat the same draws.) From here on the run is
  # seeded like any other: L'Ecuyer streams keyed to m, identical across n_cores.
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)

  # Always restore the caller's global RNG state, even when seed = NULL: the
  # adaptive path draws a base seed and the per-size workers call set.seed(),
  # which clobbers .GlobalEnv$.Random.seed regardless of whether the user set a
  # seed. Save it on entry and restore (or remove, if we created it) on exit. The
  # RNGkind switch to L'Ecuyer-CMRG (reproducible per-size streams; seed is always
  # set by now) is restored first.
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit(
    {
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    },
    add = TRUE
  )
  old_kind <- RNGkind("L'Ecuyer-CMRG")
  # Restore the kind AFTER the seed restore above. on.exit runs in reverse of
  # registration when after = FALSE; registering this last (add = TRUE keeps the
  # seed handler) and with after = FALSE makes the kind reset run first, then the
  # seed assignment, so the caller sees both as they were.
  on.exit(do.call(RNGkind, as.list(old_kind)), add = TRUE, after = FALSE)

  # Parallel backend: the package owns plan setup so callers only pass n_cores.
  # Prefer multicore (fork) where supported -- it shares memory copy-on-write, so
  # the ranked-list/gene-set globals are never serialized to workers and forked
  # workers inherit the loaded namespace; otherwise fall back to multisession
  # (portable). The caller's own plan is restored on exit.
  use_par <- n_cores > 1L &&
    requireNamespace("furrr", quietly = TRUE) &&
    requireNamespace("future", quietly = TRUE)
  if (n_cores > 1L && !use_par) {
    warning(
      "n_cores > 1 needs the 'future' and 'furrr' packages; running sequentially.",
      call. = FALSE
    )
  }
  if (use_par) {
    # parallelly (a dependency of future) answers the fork question; the
    # future::supportsMulticore() wrapper is deprecated and warned on every call.
    backend <- if (requireNamespace("parallelly", quietly = TRUE) &&
      parallelly::supportsMulticore()) {
      future::multicore
    } else {
      future::multisession
    }
    oplan <- future::plan(backend, workers = n_cores)
    on.exit(future::plan(oplan), add = TRUE)
  }

  # Per-direction context: the (possibly reversed) ranked list, weights, tie-block
  # boundaries and direction sign. Small relative to the permutation nulls.
  dir_ctx <- lapply(dirs, function(run_dir) {
    if (run_dir == "up") {
      rg <- v$ranked_genes
      rs <- v$rank_stat
      w <- v$weight
    } else {
      rg <- rev(v$ranked_genes)
      rs <- if (is.null(v$rank_stat)) NULL else rev(v$rank_stat)
      w <- if (is.null(v$weight)) NULL else rev(v$weight)
    }
    list(
      label = run_dir, dir_sign = if (run_dir == "up") 1 else -1,
      rg = rg, rs = rs, w = w, boundaries = tie_boundaries(rs, n = v$N)
    )
  })

  # `map` runs its function on the workers, or here. The per-size streams are keyed
  # to m inside the function, so the results do not depend on which one it is.
  map <- if (use_par) {
    function(...) {
      furrr::future_map(..., .options = furrr::furrr_options(seed = TRUE))
    }
  } else {
    lapply
  }
  by_size <- split(pruned$kept, vapply(pruned$kept, `[[`, integer(1), "m"))
  lists <- lapply(dir_ctx, `[`, c("rg", "boundaries"))
  groups <- unlist(unname(if (use_par) {
    furrr::future_map2(
      by_size, as.integer(names(by_size)), .prep_size,
      lists = lists, N = v$N, L = L, X = X,
      .options = furrr::furrr_options(seed = TRUE)
    )
  } else {
    Map(.prep_size, by_size, as.integer(names(by_size)),
      MoreArgs = list(lists = lists, N = v$N, L = L, X = X)
    )
  }), recursive = FALSE)

  # Tie blocks as the kernels read them (first L ranks; NULL without ties), weights,
  # and the baseline draws of the first round. With a weight an adaptive baseline
  # also has to give the NLES null enough non-empty leading edges, if the cap leaves
  # room for that. method = "permutation" is one round of exactly n_perm draws.
  block_ends <- lapply(dir_ctx, function(ctx) {
    b <- .block_ends(ctx$boundaries, v$N)
    if (is.null(b)) NULL else b[seq_len(L)]
  })
  groups <- lapply(groups, function(g) {
    ctx <- dir_ctx[[g$d]]
    b0 <- n_perm0
    if (adaptive && !is.null(ctx$w)) {
      need <- .nles_draws_needed(min_perm_nles, g$m, v$N, L, X, ctx$boundaries)
      if (need <= b_max) b0 <- max(b0, as.integer(need))
    }
    c(g, list(block_end = block_ends[[g$d]], b0 = b0))
  })
  groups <- .run_groups(
    groups, if (is.null(v$weight)) NULL else lapply(dir_ctx, `[[`, "w"),
    v$N, L, X, seed, target_hits,
    b_max = if (adaptive) b_max else n_perm, robust = robust_nles, map = map,
    workers = if (use_par) n_cores else 1L
  )
  results <- lapply(groups, function(g) {
    ctx <- dir_ctx[[g$d]]
    summ <- if (is.null(ctx$w)) {
      NULL
    } else {
      .nles_summary_from_Eb(
        g$E_b, robust_nles, min_perm_nles, min_nles_support,
        warn = FALSE
      )
    }
    list(
      rows = .group_rows(g, ctx, adaptive, target_hits, summ),
      gates = if (is.null(summ)) list() else list(list(gate = summ$gate, n = length(g$pathway)))
    )
  })

  rows <- unlist(lapply(results, `[[`, "rows"), recursive = FALSE)
  out <- .bind_result_rows(rows)
  gates <- unlist(lapply(results, `[[`, "gates"), recursive = FALSE)
  # One warning per run for the NLES gates of every set size and direction.
  if (length(gates) > 0L) {
    msg <- .nles_gate_message(
      lapply(gates, `[[`, "gate"), vapply(gates, `[[`, integer(1), "n"),
      robust_nles, min_perm_nles, min_nles_support,
      raise = if (adaptive) "`n_perm_max`" else "`n_perm`"
    )
    if (!is.null(msg)) warning(msg, call. = FALSE)
  }
  # No tested pathway had an eligible leading edge (no hit within the top L, fewer
  # than X there, or every cutoff blocked by a tie block crossing L): return the
  # empty result with the full schema rather than an error, so pipelines that bind
  # results across contrasts keep working.
  if (nrow(out) == 0L) {
    warning(sprintf(
      if (X > L) {
        paste0(
          "No cutoff is possible: min_hits = %d is larger than the deepest cutoff ",
          "L = %d (ceil(max_cutoff_frac * N)); returning an empty result."
        )
      } else {
        paste0(
          "No pathway had an eligible leading edge (at least min_hits = %d hit(s) ",
          "within the top L = %d ranks); returning an empty result."
        )
      },
      X, L
    ), call. = FALSE)
    out <- .empty_result()
    attr(out, "L_used") <- L
    attr(out, "X_used") <- X
    return(out)
  }

  # Pick the stronger tail on the RAW p-value first, then apply the x2 penalty:
  # clipping first turns every p >= 0.5 into 1 and the first row would win. A
  # p-value tie goes to the sharper statistic (larger neg_log10_mHG).
  fam <- .family_p(
    out$pathway, out$p_value, out$p_ci_low, out$p_ci_high, out$neg_log10_mHG,
    collapse, out$direction
  )
  if (collapse) {
    out <- out[fam$keep, ]
    out$p_value <- fam$p
    out$p_ci_low <- fam$lo
    out$p_ci_high <- fam$hi
    out$tied_tails <- fam$tied
  }
  out$p_adjust <- stats::p.adjust(out$p_value, method = p_adjust_method, n = n_family)
  # Whether the call p_adjust <= alpha survives the family moving to either end of
  # its Monte-Carlo intervals; NA where there is no interval (method = "permutation").
  out$decision_stable <- .decision_stable(
    out$p_ci_low, out$p_ci_high, p_adjust_method, n_family, alpha
  )
  out$p_adjust_method <- p_adjust_method

  # A pathway whose p-value rests on fewer than target_hits exceedances has a valid
  # but imprecise p-value, not a bound. Warn once, and only where the imprecision
  # matters: an adaptive row stopped by the cap when its call is not stable (a
  # pathway with no exceedance at all is capped too, and its call is clear); a
  # fixed-B row, which has no interval, when it sits at or near significance.
  if (adaptive) {
    unclear <- out$resolution_limited & !out$decision_stable
    if (any(unclear)) {
      # A longer run alone does not help a row that is about to resolve: it would stop
      # at target_hits with the same precision. Then target_hits must rise too.
      raise_hits <- any(2 * out$n_exceed[unclear] >= target_hits)
      warning(sprintf(
        paste0(
          "%d pathway(s) hit the permutation cap (n_perm_max = %d) with fewer than ",
          "target_hits = %d exceedances, and more permutations could change their ",
          "significance call (decision_stable = FALSE). To settle more of them, raise ",
          "n_perm_max 2 to 5 times%s; a call very close to alpha can stay open."
        ),
        sum(unclear), b_max, target_hits,
        if (raise_hits) " and double target_hits" else ""
      ), call. = FALSE)
    }
  } else {
    near_sig <- out$resolution_limited & out$p_adjust <= alpha * 1.5
    if (any(near_sig)) {
      warning(sprintf(
        paste0(
          "%d pathway(s) rest on fewer than target_hits = %d exceedances among ",
          "n_perm = %d draws and carry Monte-Carlo uncertainty. Raise n_perm, or use ",
          "method = \"adaptive\"."
        ),
        sum(near_sig), target_hits, n_perm
      ), call. = FALSE)
    }
  }

  col_order <- c(
    "pathway", "direction", "tied_tails", "set_size", "cutoff_rank",
    "overlap", "leading_edge_fraction", "hits_pos", "hits_neg", "hits_zero",
    "neg_log10_mHG", "mHG_stat",
    "p_value", "p_adjust", "p_adjust_method", "n_perm_used", "n_exceed",
    "resolution_limited", "L_hit", "p_ci_low", "p_ci_high",
    "decision_stable", "E_obs", "E_null", "n_perm_nles", "NLES", "NLES_signed",
    "NLES_z", "NLES_status", "hits"
  )
  # Ties in p_value are ordered by the sharper statistic, then by name and
  # direction, so the row order is fully determined (radix: locale-independent).
  out <- out[order(
    out$p_value, -out$neg_log10_mHG, out$pathway, out$direction,
    method = "radix"
  ), col_order]
  # Resolved cutoff restriction, recorded as metadata (cutoff_rank never exceeds L).
  attr(out, "L_used") <- L
  attr(out, "X_used") <- X
  out
}
