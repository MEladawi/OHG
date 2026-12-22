# One result row, as a list: the i-th pathway of a scored group `g`, read in the direction
# `ctx`. The signs of the hits' rank_stat are counted (NA without one), because `direction`
# names the tested end of the list, not the sign of its genes. Internal.
.result_row <- function(g, i, ctx) {
  le <- g$le_idx[[i]]
  sgn <- if (is.null(ctx$rs)) NA else sign(ctx$rs[le])
  c(
    list(
      pathway = g$pathway[i], direction = ctx$label, set_size = g$m,
      cutoff_rank = g$cutoff[i], overlap = g$overlap[i],
      leading_edge_fraction = g$overlap[i] / g$m,
      hits_pos = sum(sgn == 1), hits_neg = sum(sgn == -1), hits_zero = sum(sgn == 0),
      neg_log10_mHG = -g$log_stat[i] / log(10), p_value = g$p[i]
    ),
    .nles_from_summary(le, ctx$w, ctx$dir_sign, g$nles),
    list(tied_tails = NA, hits = ctx$rg[le])
  )
}

# Bind rows from .result_row() into the result tibble, column by column: every
# field is a length-1 atomic except `hits`, which becomes a list column. Adding 0 turns
# -0 (from a negated 0) into 0 in every number column and changes nothing else. Internal.
.bind_result_rows <- function(rows) {
  cols <- names(rows[[1L]])
  out <- lapply(cols, function(cn) {
    v <- lapply(unname(rows), `[[`, cn)
    if (cn == "hits") {
      return(v)
    }
    v <- unlist(v, use.names = FALSE)
    if (is.double(v)) v + 0 else v
  })
  tibble::as_tibble(stats::setNames(out, cols))
}

# The result schema with zero rows: every column of ohg_enrichment()'s output, in
# order and with its type; the one definition of the column order. Returned as it is
# when no pathway has an eligible leading edge.
# Internal helper.
.empty_result <- function() {
  tibble::tibble(
    pathway = character(0), direction = character(0), tied_tails = logical(0),
    set_size = integer(0), cutoff_rank = integer(0), overlap = integer(0),
    leading_edge_fraction = numeric(0), hits_pos = integer(0),
    hits_neg = integer(0), hits_zero = integer(0), neg_log10_mHG = numeric(0),
    p_value = numeric(0), p_adjust = numeric(0),
    p_adjust_method = character(0), E_obs = numeric(0), E_null = numeric(0),
    n_perm_nles = integer(0),
    NLES = numeric(0), NLES_signed = numeric(0),
    NLES_status = character(0), hits = list()
  )
}

# The columns of the result, in order. Internal.
.RESULT_COLS <- names(.empty_result())

#' Ordered hypergeometric (mHG) enrichment
#'
#' Runs the ordered / minimum-hypergeometric enrichment test for one ranked gene
#' list against a collection of gene sets. The reported `p_value` is the exact
#' p-value of the cutoff search (significance); localization is reported by
#' `cutoff_rank` and `leading_edge_fraction`; magnitude by `NLES`. These three
#' axes are kept separate and never pre-mixed -- the package emits no composite
#' ranking column.
#'
#' @section What the p-value means:
#' The p-value is the probability that a random gene set of the same size, scanned in the
#' same way (tie blocks, `max_cutoff_frac`, `min_hits`), scores at least as well as the
#' observed one. It is computed exactly, so it has no simulation error and does not depend
#' on `seed`.
#'
#' Exact refers to this null hypothesis, in which genes are exchangeable. The test is
#' *competitive*: it compares a pathway with random sets of genes, not samples with
#' samples. Genes of one pathway are usually co-regulated, and then the p-values are too
#' small. In a simulation with one 20-gene pathway, no real effect and both ends collapsed,
#' 5.0% of the p-values fell at or below 0.05 without correlation, 10.1% at a
#' within-pathway correlation of 0.05 and 15.0% at 0.10. In a family of 20 such pathways,
#' Benjamini-Hochberg at 0.05 made at least one (false) discovery in 5.2%, 27.9% and 57.5%
#' of the families, Benjamini-Yekutieli in 1.4%, 12.9% and 36.1%. An exact calculation
#' does not repair this, and neither does `p_adjust_method = "BY"`. These are stress
#' scenarios, not estimates of the error rate of a real study.
#'
#' Use OHG for exploration: to order pathways and generate hypotheses. For confirmatory
#' inference, fix the hypotheses and settings in advance and use a method that works from
#' the samples and models the correlation, such as CAMERA (Wu and Smyth 2012,
#' \doi{10.1093/nar/gks461}) or ROAST (Wu et al. 2010,
#' \doi{10.1093/bioinformatics/btq401}), or an independent cohort.
#'
#' Genes measured by several features break the same assumption when each keeps its
#' strongest feature: such a gene gets more chances at an extreme rank. With no signal,
#' and 1, 2 or 3 features per pathway gene, 5.0%, 42.5% and 80.8% of the p-values fell at
#' or below 0.05. Keeping the first row of a table sorted by p-value is the same rule, so
#' a duplicated id is an error. Collapse to one prespecified result per gene before
#' ranking: a gene-level test, or a rule that does not look at the statistic, such as the
#' feature with the highest average expression.
#'
#' @param ranked_genes Character vector of unique gene ids (whole-number ids and a
#'   factor's labels become text); the universe is this list (no separate universe-size argument). When `rank_stat` is supplied OHG
#'   sorts the genes by it, so the order you pass does not matter; with
#'   `rank_stat = NULL` the given order is taken as the ranking (best first).
#' @param gene_sets A named list of gene-id vectors (text, whole numbers or factors), a `.gmt`
#'   file path, or a `GSEABase::GeneSetCollection`. A blank set name is an error.
#' @param rank_stat Numeric ordering statistic (ordering only -- never multiplied
#'   into the test); `NULL` assumes a fully-resolved order. Signed significance
#'   `sign(log2FC) * -log10(p)` is recommended (continuous, so few ties).
#'   Matched to `ranked_genes` by position, like `weight`, never by name: a name that
#'   is one of the ranked genes must be the gene at that position, or it is an error;
#'   other names (probe ids, row numbers) are ignored, so they are not checked.
#' @param weight Numeric effect magnitude (`abs()` is used; sign ignored); `NULL`
#'   yields `NLES = NA` with overlap-based outputs still reported. `abs(log2FC)` is
#'   recommended, winsorized with [ohg_winsorize()]; shrinkage ([ohg_shrink_lfc()]) is
#'   optional, and under heavy shrinkage a small set's `E_null` can be tiny.
#' @param direction `NULL` (inferred from the `rank_stat` sign), or one of
#'   `"up"`, `"down"`, `"both"`.
#' @param p_adjust_method Any `stats::p.adjust.methods`; default `"BH"` (FDR).
#' @param n_perm Null draws per distinct set size for `NLES`, used only when `weight` is
#'   given. The p-values are exact and never depend on it.
#' @param max_cutoff_frac Largest cutoff the scan may reach, as a fraction of the
#'   list: `L = ceil(max_cutoff_frac * N)`. Keeps the optimal cutoff (and the
#'   leading edge) near the top instead of placing it deep in the list on a
#'   diffuse whole-list shift. Default `0.25` (top quarter); lower it (e.g. `0.10`)
#'   to demand sharper signals, set `1` for the unrestricted scan. The p-value accounts
#'   for one value, not for a choice among several: fix it before looking at results. The resolved `L` is attached to the result as `attr(x, "L_used")`.
#' @param min_hits Minimum leading-edge genes before a cutoff is eligible (XL-mHG
#'   `X`). Default `1` (off). `4` or `5` leaves out calls that rest on three or fewer top
#'   genes; it too is to be fixed before looking at results. Attached as `attr(x, "X_used")`. A set with fewer than `min_hits`
#'   genes in the list can never reach an eligible cutoff, so it is not tested and
#'   is left out of the multiple-testing family, like a set below `min_set_size`.
#' @param min_set_size Significance-inclusion floor; does not gate `NLES`.
#' @param min_perm_nles Minimum null draws with a non-empty leading edge before
#'   `NLES` is reported (a stability gate). A small set, a high
#'   `min_hits` or a low `max_cutoff_frac` leaves many null draws without one
#'   (`n_perm_nles` counts the usable ones). `NLES_status` is then
#'   `"insufficient_perm"`; raise `n_perm`.
#' @param robust_nles Median (default) versus mean for `E_obs` and `E_null`.
#' @param collapse_both If `TRUE` with `direction = "both"`, keep the more
#'   significant direction per pathway (smaller raw `p_value`; on equal `p_value`
#'   the larger `neg_log10_mHG`, equal within a relative tolerance of `1e-12`
#'   counting as a tie, and a remaining tie keeps `"up"`), then apply a x2
#'   Bonferroni penalty before adjustment. The p-value is then exact per direction and
#'   Bonferroni-combined, which is valid and slightly conservative. Only one tail is
#'   kept, so a pathway with a significant up part and a significant down part is
#'   reported once; use `FALSE` to see both.
#' @param seed Integer RNG seed (a whole number within `+/- .Machine$integer.max`) for the
#'   null draws of `NLES`, or `NULL` to draw one from the session's RNG. Without `weight`
#'   nothing is drawn and the session's RNG is not touched. With `NULL` each call advances
#'   the session RNG by one draw, so repeated calls differ in `NLES`, and `set.seed()`
#'   before the call makes it reproducible. Each set size has its own random stream, so the
#'   draws of a pathway do not depend on which others are tested. The session's
#'   RNG kind and state are restored on exit; the one thing R does not let a
#'   function restore is the spare normal deviate cached by
#'   `RNGkind(normal.kind = "Box-Muller")`, so with that non-default generator the
#'   `rnorm()` value after a call with `weight` can differ.
#' @param n_cores Number of processes. With `> 1` the per-size work -- exact p-values and
#'   null draws -- runs on up to that many R processes, no more than there are jobs (one
#'   per set size, two when the ends of a tied list have different tie blocks), which are
#'   started for the call and stopped after it. The results are identical.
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
#'     \item{`neg_log10_mHG`}{`-log10` of the mHG statistic, a minimum tail
#'       probability and not a p-value (larger = sharper).}
#'     \item{`p_value`}{Exact p-value (significance): the probability of a statistic at
#'       least as extreme for a random gene set of the same size. With `collapse_both` it
#'       is twice that of the reported tail, capped at 1: exact per direction,
#'       Bonferroni-combined. A value below
#'       `.Machine$double.xmin` (about 2.2e-308) is reported as that number; the order of
#'       such pathways follows `neg_log10_mHG`.}
#'     \item{`p_adjust`}{Multiplicity-adjusted p-value.}
#'     \item{`p_adjust_method`}{The `stats::p.adjust` method used.}
#'     \item{`E_obs`}{Observed leading-edge magnitude: median of `abs(weight)` over
#'       the leading-edge genes (mean when `robust_nles = FALSE`); `NA` when
#'       `weight` is `NULL`.}
#'     \item{`E_null`}{Median (mean when `robust_nles = FALSE`) of the leading-edge
#'       magnitudes of `n_perm` random gene sets of the same size, scanned from the same
#'       end. It does not depend on the other pathways.}
#'     \item{`n_perm_nles`}{Null draws with a non-empty leading edge, the number
#'       `E_null` rests on. `NA` when `weight` is `NULL`.}
#'     \item{`NLES`}{Normalized leading-edge score, `E_obs / E_null`: the leading
#'       edge's magnitude in multiples of a typical random leading edge (`1` =
#'       typical, `2` = twice). Below 1, a significant pathway is carried by genes with
#'       modest changes each; above 1, by genes with large changes. A descriptive relative
#'       magnitude built from a quantity that never enters the p-value, never negative; like any
#'       leading-edge magnitude it is lower for deeper leading edges, so read it next to
#'       `cutoff_rank` and `overlap`. A very small positive `E_null` can make it very
#'       large, so read it next to `E_obs` and `E_null` too.}
#'     \item{`NLES_signed`}{`NLES` times the direction sign (`+` up, `-` down), as
#'       with GSEA's NES. A value of 0 has no direction.}
#'     \item{`NLES_status`}{Why `NLES` is or is not reported: `"ok"`, `"no_weight"`,
#'       `"insufficient_perm"`, `"zero_null"` or `"nonfinite"`.}
#'     \item{`hits`}{List column: the leading-edge gene ids of each row, in rank
#'       order from the tested end. For a flat file, join them, e.g.
#'       `vapply(x$hits, paste, "", collapse = ";")`.}
#'   }
#'
#' @examples
#' # Minimal: a fully-ordered list, no rank_stat/weight.
#' ranked <- paste0("g", 1:200)
#' sets <- list(HIT = ranked[1:12], MEH = sample(ranked, 15))
#' ohg_enrichment(ranked, sets)
#'
#' # Recommended recipe from a DE table: rank by signed significance
#' # sign(log2FC) * -log10(p); clean the log-fold-change for the weight abs(clean_lfc).
#' # OHG sorts by rank_stat for you -- pass the genes in any order.
#' set.seed(1)
#' lfc <- rnorm(200, sd = 2) # toy log-fold-changes
#' p <- runif(200) # toy p-values
#' clean_lfc <- ohg_winsorize(lfc) # the recommended weight; ohg_shrink_lfc() is optional
#' ohg_enrichment(
#'   ranked, sets,
#'   rank_stat = sign(lfc) * -log10(p),
#'   weight = abs(clean_lfc),
#'   seed = 1
#' )
#'
#' @export
ohg_enrichment <- function(ranked_genes, gene_sets, rank_stat = NULL, weight = NULL,
                           direction = NULL, p_adjust_method = "BH", n_perm = 2000L,
                           max_cutoff_frac = 0.25, min_hits = 1L,
                           min_set_size = 3L, min_perm_nles = 1000L,
                           robust_nles = TRUE, collapse_both = FALSE,
                           seed = NULL, n_cores = 1L) {
  # Fail loudly on out-of-range control knobs rather than deep inside the engine.
  n_perm <- .check_count(n_perm, "n_perm")
  min_hits <- .check_count(min_hits, "min_hits")
  min_set_size <- .check_count(min_set_size, "min_set_size")
  min_perm_nles <- .check_count(min_perm_nles, "min_perm_nles")
  n_cores <- .check_count(n_cores, "n_cores")
  .check_fraction(max_cutoff_frac, "max_cutoff_frac")
  .check_seed(seed)
  .check_flag(robust_nles, "robust_nles")
  .check_flag(collapse_both, "collapse_both")
  .check_method(p_adjust_method)

  v <- validate_inputs(ranked_genes, rank_stat, weight)
  has_weight <- !is.null(v$weight)
  N <- v$N
  sets <- .match_sets(
    coerce_gene_sets(gene_sets), v$ranked_genes, max(min_set_size, min_hits)
  )
  if (length(sets) == 0L) {
    stop(
      "No gene set passed min_set_size = ", min_set_size, " and min_hits = ",
      min_hits, ".",
      call. = FALSE
    )
  }
  dir <- infer_direction(v$rank_stat, supplied = direction)
  dirs <- if (dir == "both") c("up", "down") else dir

  # XL-mHG restriction: the optimal cutoff may not sit deeper than L = the top
  # `max_cutoff_frac` of the list (so a "leading edge" stays near the top, not a
  # diffuse whole-list shift), and needs at least X = min_hits genes. The observed
  # statistic, its exact p-value and the null draws of NLES all use the same L and X.
  L <- .cutoff_limit(max_cutoff_frac, N)
  X <- min_hits
  # The resolved cutoff restriction, recorded as metadata (cutoff_rank never exceeds L).
  finish <- function(out) structure(out, L_used = L, X_used = X)
  # No tested pathway can have an eligible leading edge: return the empty result with the
  # full schema rather than an error, so pipelines that bind results across contrasts keep
  # working.
  if (X > L) {
    warning(sprintf(
      paste0(
        "No cutoff is possible: min_hits = %d is larger than the deepest cutoff ",
        "L = %d (ceil(max_cutoff_frac * N)); returning an empty result."
      ),
      X, L
    ), call. = FALSE)
    return(finish(.empty_result()))
  }

  # Multiple-testing family size = every hypothesis that was TESTED, not just the
  # rows that survived the overlap >= 1 drop. A pathway whose hits all fall
  # below the cutoff cap was still tested; its p-value is exactly 1 (a
  # null result), and it is dropped from the output only for tidiness. Adjusting
  # over the surviving subset alone would shrink the BH/BY denominator and make
  # every survivor's adjusted p-value anti-conservative. Pass the full family size
  # via `n` instead -- for BH this is identical to carrying the omitted p = 1
  # hypotheses through adjustment, since their terms (>= 1) never bind the cumulative
  # minimum. With collapse_both each pathway's two tails become one reported
  # hypothesis, so the family is the pathway count there, not the per-tail count.
  collapse <- collapse_both && dir == "both"
  n_family <- length(sets) * if (collapse) 1L else length(dirs)

  ctxs <- lapply(dirs, function(d) .run_context(v, d, L))
  groups <- .observed_groups(sets, ctxs, N, L, X)

  # No hit within the top L, fewer than X there, or every cutoff blocked by a tie block
  # crossing L.
  if (length(groups) == 0L) {
    warning(sprintf(
      paste0(
        "No pathway had an eligible leading edge (at least min_hits = %d hit(s) ",
        "within the top L = %d ranks); returning an empty result."
      ),
      X, L
    ), call. = FALSE)
    return(finish(.empty_result()))
  }

  run <- list(
    N = N, L = L, X = X, n_perm = n_perm, robust = robust_nles,
    min_perm_nles = min_perm_nles, block_ends = lapply(ctxs, `[[`, "block_end"),
    # the null draws read only the top L, and only the magnitude
    weights = if (has_weight) lapply(ctxs, function(x) as.double(abs(x$w[seq_len(L)])))
  )
  # The null draws of NLES, the only use of random numbers. seed = NULL: draw the seed from
  # the caller's RNG ONCE, before its state is saved. The restore then leaves the caller's
  # stream advanced by exactly that one draw, so consecutive calls get different draws while
  # an outer set.seed() still makes them reproducible. Without weights the generator is not
  # touched at all.
  streams <- NULL
  if (has_weight) {
    if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
    restore_rng <- .save_rng()
    on.exit(restore_rng(), add = TRUE)
    streams <- .size_streams(seed, unique(vapply(groups, `[[`, integer(1), "m")))
  }
  jobs <- .make_jobs(groups, run$block_ends, streams)
  # a worker without a job only costs its start
  groups <- .score_groups(groups, jobs, run, workers = min(n_cores, length(jobs)))

  out <- .bind_result_rows(unlist(lapply(groups, function(g) {
    lapply(seq_along(g$p), function(i) .result_row(g, i, ctxs[[g$d]]))
  }), recursive = FALSE))

  if (collapse) {
    fam <- .family_p(out$pathway, out$p_value, out$neg_log10_mHG, out$direction)
    out <- out[fam$keep, ]
    out$p_value <- fam$p
    out$tied_tails <- fam$tied
  }
  if (has_weight) { # one warning per run, for the rows reported
    msg <- .nles_gate_message(
      out$NLES_status, out$n_perm_nles, out$set_size, out$direction, robust_nles,
      min_perm_nles
    )
    if (!is.null(msg)) warning(msg, call. = FALSE)
  }
  out$p_adjust <- stats::p.adjust(out$p_value, method = p_adjust_method, n = n_family)
  out$p_adjust_method <- p_adjust_method

  # Ties in p_value are ordered by the sharper statistic, then by name and
  # direction, so the row order is fully determined (radix: locale-independent).
  out <- out[order(
    out$p_value, -out$neg_log10_mHG, out$pathway, out$direction,
    method = "radix"
  ), .RESULT_COLS]
  finish(out)
}
