# Assemble one result-tibble row from a scored (pathway, direction). `rs` is the run's rank_stat in
# the run's order (NULL without one): the signs of the hits' rank_stat are counted,
# because `direction` names the tested end of the list, not the sign of its genes.
# Internal helper.
.result_row <- function(pathway, direction, set_m, st, rg, rs, eff, p_value) {
  list(
    pathway = pathway, direction = direction, set_size = set_m,
    cutoff_rank = st$cutoff,
    overlap = st$overlap, leading_edge_fraction = st$overlap / set_m,
    hits_pos = if (is.null(rs)) NA_integer_ else sum(rs[st$le_idx] > 0),
    hits_neg = if (is.null(rs)) NA_integer_ else sum(rs[st$le_idx] < 0),
    hits_zero = if (is.null(rs)) NA_integer_ else sum(rs[st$le_idx] == 0),
    neg_log10_mHG = -st$log_stat / log(10),
    p_value = p_value,
    E_obs = eff$E_obs, E_null = eff$E_null, n_perm_nles = eff$n_perm_nles,
    NLES = eff$NLES,
    NLES_signed = eff$NLES_signed, NLES_status = eff$NLES_status,
    tied_tails = NA,
    hits = rg[st$le_idx]
  )
}

# Bind rows from .result_row() into the result tibble, column by column: every
# field is a length-1 atomic except `hits`, which becomes a list column. Internal.
.bind_result_rows <- function(rows) {
  cols <- names(rows[[1L]])
  out <- lapply(cols, function(cn) {
    v <- lapply(unname(rows), `[[`, cn)
    if (cn == "hits") v else unlist(v, use.names = FALSE)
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
#' small. In a simulation with 20-gene pathways and no real effect, 8.2% of the p-values
#' fell at or below 0.05 at a within-pathway correlation of 0.05, and 10.8% at 0.10. An
#' exact calculation does not repair this, and neither does `p_adjust_method = "BY"`. Treat
#' the result as a ranking of candidates, and confirm those that matter with a method that
#' models the correlation, such as CAMERA (Wu and Smyth 2012,
#' <https://doi.org/10.1093/nar/gks461>), or with sample permutation.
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
#' @param n_perm Null draws per distinct set size for `NLES`, used only when `weight` is
#'   given. The p-values are exact and never depend on it.
#' @param max_cutoff_frac Largest cutoff the scan may reach, as a fraction of the
#'   list: `L = ceil(max_cutoff_frac * N)`. Keeps the optimal cutoff (and the
#'   leading edge) near the top instead of placing it deep in the list on a
#'   diffuse whole-list shift. Default `0.25` (top quarter); lower it (e.g. `0.10`)
#'   to demand sharper signals, set `1` for the unrestricted scan. The p-value accounts
#'   for it. The resolved `L` is attached to the result as `attr(x, "L_used")`.
#' @param min_hits Minimum leading-edge genes before a cutoff is eligible (XL-mHG
#'   `X`). Default `1` (off). `4` or `5` leaves out calls that rest on three or fewer top
#'   genes; choose it before the run. Attached as `attr(x, "X_used")`. A set with fewer than `min_hits`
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
#'   Bonferroni penalty before adjustment.
#' @param seed Integer RNG seed (a whole number within `+/- .Machine$integer.max`) for the
#'   null draws of `NLES`, or `NULL` to draw one from the session's RNG. Without `weight`
#'   nothing is drawn. With `NULL` each call advances the session RNG by one draw, so
#'   repeated calls differ in `NLES`, and `set.seed()` before the call makes it
#'   reproducible. The streams of set sizes a few genes apart, and of seeds a few units
#'   apart, are not fully independent; to see how much `NLES` moves between seeds, take
#'   seeds far apart (e.g. 1, 1e6, 2e6). The session's
#'   RNG kind and state are restored on exit; the one thing R does not let a
#'   function restore is the spare normal deviate cached by
#'   `RNGkind(normal.kind = "Box-Muller")`, so with that non-default generator the
#'   `rnorm()` value after the call can differ.
#' @param n_cores Worker count. With `> 1` (and `future`/`furrr` installed) the
#'   per-size work -- exact p-values and null draws -- runs in parallel, on at most one
#'   worker per set size. The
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
#'     \item{`neg_log10_mHG`}{`-log10` of the mHG statistic, a minimum tail
#'       probability and not a p-value (larger = sharper).}
#'     \item{`p_value`}{Exact p-value (significance): the probability of a statistic at
#'       least as extreme for a random gene set of the same size. With `collapse_both` it
#'       is twice that of the reported tail, capped at 1. A value below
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
#'       typical, `2` = twice). A descriptive relative magnitude, not a significance
#'       statistic, a pathway-wide fold change or a correction for cutoff depth;
#'       never negative. A very small positive `E_null` can make it very large, so
#'       read it next to `E_obs` and `E_null`. Reported separately from significance, but
#'       not independent of localization: it falls with `cutoff_rank` (rank correlation
#'       -0.61 among the 45 significant pathways of the README example).}
#'     \item{`NLES_signed`}{`NLES` times the direction sign (`+` up, `-` down), as
#'       with GSEA's NES. A value of 0 has no direction.}
#'     \item{`NLES_status`}{Why `NLES` is or is not reported: `"ok"`, `"no_weight"`,
#'       `"insufficient_perm"`, `"zero_null_median"` or `"nonfinite"`.}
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
#' clean_lfc <- ohg_winsorize(lfc) # no SE here -> winsorize; else ohg_shrink_lfc()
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
  for (nm in c("robust_nles", "collapse_both")) {
    x <- get(nm)
    if (!is.logical(x) || length(x) != 1L || is.na(x)) {
      stop(sprintf("`%s` must be TRUE or FALSE.", nm), call. = FALSE)
    }
  }

  v <- validate_inputs(ranked_genes, rank_stat, weight, p_adjust_method)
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
  n_tests <- length(sets) * length(dirs)
  collapse <- collapse_both && dir == "both"
  n_family <- if (collapse) length(sets) else n_tests

  # Each direction reads the list from its own end. Tie blocks are kept as the kernels
  # read them: first L ranks, NULL without ties.
  ctxs <- lapply(dirs, function(d) {
    ctx <- .run_context(v, d)
    ctx$block_end <- .block_ends(ctx$boundaries, N)[seq_len(L)]
    ctx
  })
  groups <- .observed_groups(sets, ctxs, N, L, X)

  # No tested pathway had an eligible leading edge (no hit within the top L, fewer
  # than X there, or every cutoff blocked by a tie block crossing L): return the
  # empty result with the full schema rather than an error, so pipelines that bind
  # results across contrasts keep working.
  if (length(groups) == 0L) {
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

  # The null draws of NLES, the only use of random numbers. seed = NULL: draw the base
  # seed from the caller's RNG ONCE, before its state is saved below. The restore then
  # leaves the caller's stream advanced by exactly that one draw, so consecutive calls get
  # different draws while an outer set.seed() still makes them reproducible. From here on
  # the run is seeded like any other: L'Ecuyer streams keyed to m, identical across
  # n_cores. The jobs call set.seed(), here or in forked workers, and the parallel map
  # advances the generator, so the caller's generator and state are restored on exit.
  if (is.null(v$weight)) {
    seed <- NULL
  } else {
    if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
    restore_rng <- .use_lecuyer()
    on.exit(restore_rng(), add = TRUE)
  }
  block_ends <- lapply(ctxs, `[[`, "block_end")
  bundles <- .bundle_groups(groups, block_ends)
  jobs <- .make_jobs(groups, bundles, N, L, X, seed, n_perm, robust_nles)

  # Parallel backend: the package owns plan setup so callers only pass n_cores.
  # Prefer multicore (fork) where supported -- it shares memory copy-on-write and
  # forked workers inherit the loaded namespace; otherwise fall back to multisession
  # (portable). The caller's own plan is restored on exit.
  workers <- min(n_cores, length(jobs)) # a worker without a job only costs its start
  use_par <- workers > 1L &&
    requireNamespace("furrr", quietly = TRUE) &&
    requireNamespace("future", quietly = TRUE)
  if (workers > 1L && !use_par) {
    warning(
      "n_cores > 1 needs the 'future' and 'furrr' packages; running sequentially.",
      call. = FALSE
    )
  }
  map <- lapply
  if (use_par) {
    # parallelly (a dependency of future) answers the fork question; the
    # future::supportsMulticore() wrapper is deprecated and warned on every call.
    backend <- if (requireNamespace("parallelly", quietly = TRUE) &&
      parallelly::supportsMulticore()) {
      future::multicore
    } else {
      future::multisession
    }
    oplan <- future::plan(backend, workers = workers)
    on.exit(future::plan(oplan), add = TRUE)
    # The per-size streams are keyed to m inside the mapped function, so the results do
    # not depend on where it runs.
    map <- function(...) {
      furrr::future_map(..., .options = furrr::furrr_options(seed = TRUE))
    }
  }

  groups <- .score_groups(
    groups, bundles, jobs, block_ends,
    weights = if (!is.null(v$weight)) lapply(ctxs, `[[`, "w"), map = map,
    workers = if (use_par) workers else 1L
  )
  # One null summary per set size and direction, shared by its pathways, and one
  # warning per run for the NLES gates of all of them.
  summaries <- lapply(groups, function(g) {
    if (!is.null(v$weight)) .nles_null_summary(g$E_b, robust_nles, min_perm_nles)
  })
  if (!is.null(v$weight)) {
    n_rows <- vapply(groups, function(g) length(g$pathway), integer(1))
    msg <- .nles_gate_message(summaries, n_rows, robust_nles, min_perm_nles)
    if (!is.null(msg)) warning(msg, call. = FALSE)
  }
  out <- .bind_result_rows(unlist(Map(function(g, summ) {
    .group_rows(g, ctxs[[g$d]], summ)
  }, groups, summaries), recursive = FALSE))

  if (collapse) {
    fam <- .family_p(out$pathway, out$p_value, out$neg_log10_mHG, out$direction)
    out <- out[fam$keep, ]
    out$p_value <- fam$p
    out$tied_tails <- fam$tied
  }
  out$p_adjust <- stats::p.adjust(out$p_value, method = p_adjust_method, n = n_family)
  out$p_adjust_method <- p_adjust_method

  # Ties in p_value are ordered by the sharper statistic, then by name and
  # direction, so the row order is fully determined (radix: locale-independent).
  out <- out[order(
    out$p_value, -out$neg_log10_mHG, out$pathway, out$direction,
    method = "radix"
  ), names(.empty_result())]
  # Resolved cutoff restriction, recorded as metadata (cutoff_rank never exceeds L).
  attr(out, "L_used") <- L
  attr(out, "X_used") <- X
  out
}
