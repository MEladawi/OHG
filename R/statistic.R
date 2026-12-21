#' Minimum-hypergeometric (mHG) statistic in log space
#'
#' Computes the most-enriched prefix of `ranked_genes` against `T_eff`, working
#' entirely in natural-log space. The minimum upper-tail hypergeometric
#' probability is attained immediately after a hit, so evaluation is restricted
#' to hit-carrying tie-block boundaries (see [tie_boundaries()]); with distinct
#' ranks this is one evaluation per hit. Raw probabilities are never formed, so
#' the path is underflow-safe.
#'
#' @param ranked_genes Vector of unique gene ids, most important first (length `N`).
#' @param T_eff Character vector of pathway genes. `m` is the number of list genes
#'   in it, so duplicated or absent members do not count.
#' @param N Universe size (equal to `length(ranked_genes)`).
#' @param boundaries Optional integer tie-block boundaries from [tie_boundaries()].
#'   When `NULL`, distinct ranks are assumed (every position is a boundary).
#'   Otherwise strictly increasing positions ending at `N`.
#' @param L Largest cutoff considered (XL-mHG `L`): boundaries deeper than `L` are
#'   not eligible for the optimum, so `cutoff` never exceeds `L`. Default `N` (no
#'   restriction). A set with no hits at or above rank `L` returns `log_stat = 0`.
#' @param X Minimum prefix hits before a cutoff is eligible (XL-mHG `X`): only
#'   boundaries with cumulative hits `>= X` compete. Default `1` (off).
#'
#' @return A list with components `log_stat` (natural log of the mHG statistic),
#'   `cutoff` (optimal prefix size, or `NA`), `overlap` (hits inside the leading
#'   edge), and `le_idx` (integer positions of the leading-edge hits).
#'
#' @noRd
ohg_statistic <- function(ranked_genes, T_eff, N, boundaries = NULL, L = N, X = 1L) {
  ranked_genes <- .as_vector(ranked_genes, "ranked_genes")
  if (!is.numeric(N) || length(N) != 1L || !identical(as.numeric(N), as.numeric(length(ranked_genes)))) {
    stop("`N` must equal length(ranked_genes).", call. = FALSE)
  }
  if (anyDuplicated(ranked_genes)) {
    stop("`ranked_genes` must be unique (a repeated gene would count as two hits).",
      call. = FALSE
    )
  }
  .check_kernel_args(N, boundaries, L, X)
  is_hit <- ranked_genes %in% T_eff
  # m counts the set's genes in the list: a duplicated or absent member of T_eff
  # must not inflate it.
  m <- sum(is_hit)
  if (is.null(boundaries)) boundaries <- seq_len(N) # distinct ranks
  .mhg_core(is_hit, m, N, boundaries, L = L, X = X)
}

# TRUE for one whole number from `min` up to the integer range. Internal.
.is_count <- function(x, min = 1) {
  is.numeric(x) && length(x) == 1L && is.finite(x) && x >= min && x == round(x) &&
    x <= .Machine$integer.max
}

# A count argument as an integer, so that n_perm = 2000 and 2000L give the same
# result, or an error naming the argument. Internal.
.check_count <- function(x, arg) {
  if (!.is_count(x)) {
    stop(sprintf("`%s` must be a single integer >= 1.", arg), call. = FALSE)
  }
  as.integer(x)
}

# Stop unless `x` is one number in (0, 1]. Internal.
.check_fraction <- function(x, arg) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0 || x > 1) {
    stop(sprintf("`%s` must be a single number in (0, 1].", arg), call. = FALSE)
  }
  invisible(x)
}

# Contract of ohg_statistic() and ohg_permutation_null(). Out-of-range values did not fail:
# L = 0 or empty boundaries hid every hit and returned "no enrichment". Internal.
.check_kernel_args <- function(N, boundaries, L, X) {
  for (nm in c("L", "X")) {
    if (!.is_count(get(nm))) {
      stop(sprintf("`%s` must be a single whole number >= 1.", nm), call. = FALSE)
    }
  }
  if (!is.null(boundaries)) {
    n_b <- length(boundaries)
    if (!is.numeric(boundaries) || n_b == 0L || anyNA(boundaries) ||
      boundaries[1L] < 1 || boundaries[n_b] != N || any(boundaries != round(boundaries)) ||
      is.unsorted(boundaries, strictly = TRUE)) {
      stop("`boundaries` must be strictly increasing positions ending at N; see ",
        "tie_boundaries().",
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

# Relative tolerance for comparing natural-log tail probabilities. Hypergeometric
# tails that are mathematically EQUAL but computed from different (q, k) -- e.g.
# P(3 of the first 3) and P(>= 4 of the first 5) -- come out of phyper() a few ulps
# apart (~1e-15), and the exact sign of that error is platform-dependent. Exact `==`
# / `<=` on them made the chosen cutoff and the permutation exceedance count hinge on
# floating-point noise. Every log-probability comparison in the package goes through
# .log_le(): values within the tolerance are a tie. The tolerance sits two orders
# above the error of phyper() (at most 7e-15 against exact integer arithmetic for
# lists of up to 20000 genes) and is negligible on the p-value scale; treating a
# near-tie as an exceedance can only ADD null mass (the inclusive count never
# shrinks), so the Monte-Carlo p-value stays valid. Internal kernel helper.
.LOG_TOL <- 1e-12

# Tolerance-aware `x <= ref` for log probabilities. Internal.
.log_le <- function(x, ref) {
  x <= .log_cut(ref)
}
.log_cut <- function(ref) ref + .LOG_TOL * pmax(1, abs(ref))

# Largest eligible cutoff L = ceiling(max_cutoff_frac * N). The product is
# snapped to the nearest integer first when it sits within a few ulps of one:
# 0.07 * 100 is 7.000000000000001 in double precision, and a bare ceiling() made
# that L = 8. A positive fraction always allows at least the first rank (1e-18 * 20
# would snap to L = 0, which hides every hit). One helper for ohg_enrichment() and plot_ohg_leading_edge() so the
# plotted cutoff always matches the result. Internal.
.cutoff_limit <- function(max_cutoff_frac, N) {
  x <- max_cutoff_frac * N
  r <- round(x)
  if (abs(x - r) <= 8 * .Machine$double.eps * max(1, abs(x))) x <- r
  max(1L, as.integer(ceiling(x)))
}

# Internal mHG kernel, the definition of the statistic.
# Given a length-N hit indicator and the candidate cutoff `boundaries`, evaluates
# the upper-tail hypergeometric only at boundaries that add a new hit (constant q
# with larger k can only worsen the tail) and returns the most-enriched prefix in
# natural-log space. The single source of truth for the statistic. ohg_enrichment()
# scores the observed sets and the null draws with the two O(m) twins below, which
# work on hit positions and are tested to be identical to this function on tied and
# untied lists. The XL-mHG restriction (k <= L, q >= X) must be the same in all three
# -- the calibration depends on that.
.mhg_core <- function(is_hit, m, N, boundaries, L = N, X = 1L) {
  pos <- which(is_hit)
  if (length(pos) == 0L) {
    return(list(log_stat = 0, cutoff = NA_integer_, overlap = 0L, le_idx = integer(0)))
  }
  q_all <- cumsum(is_hit)[boundaries]
  # Eligible: adds a new hit, has at least X hits, and sits no deeper than L.
  keep <- q_all >= X & c(TRUE, diff(q_all) > 0L) & boundaries <= L
  if (!any(keep)) {
    # Nothing enriched within the top L (or never X hits) -> not a top hit.
    return(list(log_stat = 0, cutoff = NA_integer_, overlap = 0L, le_idx = integer(0)))
  }
  k <- boundaries[keep]
  q <- q_all[keep]

  log_pv <- stats::phyper(
    q = q - 1L, m = m, n = N - m, k = k,
    lower.tail = FALSE, log.p = TRUE
  )
  log_stat <- min(log_pv)
  j <- max(which(.log_le(log_pv, log_stat))) # deepest (tolerance-)tied minimum
  cutoff <- k[j]

  list(
    log_stat = log_stat,
    cutoff = as.integer(cutoff),
    overlap = as.integer(q[j]),
    le_idx = pos[pos <= cutoff]
  )
}

# Last position of the tie block of every rank, or NULL when all ranks are distinct
# (each position is its own block; also what boundaries = NULL means). Internal.
.block_ends <- function(boundaries, N) {
  if (is.null(boundaries) || length(boundaries) == N) {
    return(NULL)
  }
  rep(as.integer(boundaries), diff(c(0L, boundaries)))
}

# O(m) twin of .mhg_core on hit positions, for one observed set. A cutoff that
# adds a hit is the end of a tie block holding one, so with `block_end` (from
# .block_ends(); only its first L entries are read) the candidates are the distinct
# block ends of the hits, and the overlap at each is the number of hits up to it.
# With distinct ranks (block_end = NULL) they are the hit positions themselves. The
# length-N hit indicator is never built. Identical to .mhg_core. `pos` must hold the
# ascending hit positions; `m` is the set size (hits below rank L may be left out of
# `pos`). Internal kernel.
.mhg_core_pos <- function(pos, m, N, block_end = NULL, L = N, X = 1L) {
  none <- list(
    log_stat = 0, cutoff = NA_integer_, overlap = 0L, le_idx = integer(0)
  )
  jL <- sum(pos <= L) # hits within the top L (pos is sorted ascending)
  if (jL == 0L || jL < X) {
    return(none) # fewer than X hits in the top L -> not a top hit
  }
  if (is.null(block_end)) {
    q <- X:jL # candidate overlaps; the cutoffs are the hit positions at those ranks
    k <- pos[q]
  } else {
    k <- block_end[pos[seq_len(jL)]]
    q <- which(c(k[-1L] != k[-jL], TRUE)) # last hit of each block
    q <- q[q >= X & k[q] <= L] # a block that crosses L is not eligible
    if (length(q) == 0L) {
      return(none)
    }
    k <- k[q]
  }
  log_pv <- stats::phyper(
    q = q - 1L, m = m, n = N - m, k = k,
    lower.tail = FALSE, log.p = TRUE
  )
  log_stat <- min(log_pv)
  j <- max(which(.log_le(log_pv, log_stat))) # deepest (tolerance-)tied minimum
  list(
    log_stat = log_stat,
    cutoff = as.integer(k[j]),
    overlap = as.integer(q[j]),
    le_idx = pos[seq_len(q[j])]
  )
}

# Statistics of many hit sets at once: `hits` is a list of (unsorted) hit positions,
# already cut to the top L. One vectorized phyper() call replaces one call per set.
# Identical to .mhg_core_pos() on each set. Returns `log_stat`; with `edges = TRUE` also
# the leading edges, as `overlap` (their sizes) and the vectors `pos` (positions) and
# `draw` (the set each one belongs to, ascending).
#
# With a finite `cut` only sets with log_stat <= cut are scored and the others return 0,
# which saves most phyper() calls when only small values matter (see .null_cutoffs()).
# Internal kernel.
.mhg_draws <- function(hits, m, N, block_end = NULL, L = N, X = 1L, cut = Inf,
                       edges = FALSE) {
  log_stat <- numeric(length(hits))
  overlap <- integer(length(hits))
  n <- lengths(hits)
  draw <- rep.int(seq_along(hits), n)
  pos <- unlist(hits, use.names = FALSE)
  pos <- pos[order(draw, pos, method = "radix")]
  q <- sequence(n)
  k <- if (is.null(block_end)) pos else block_end[pos]
  keep <- q >= X & k <= L
  if (!is.null(block_end)) { # only the last hit of each block is a candidate
    last <- length(k)
    keep <- keep & c(k[-1L] != k[-last] | draw[-1L] != draw[-last], rep(TRUE, last > 0L))
  }
  if (cut < 0) keep <- keep & k <= .null_cutoffs(cut, m, N, L)[q]
  i <- which(keep)
  log_pv <- stats::phyper(
    q = q[i] - 1L, m = m, n = N - m, k = k[i],
    lower.tail = FALSE, log.p = TRUE
  )
  o <- order(draw[i], log_pv, method = "radix")
  first <- o[!duplicated(draw[i][o])]
  log_stat[draw[i][first]] <- log_pv[first]
  if (!edges) {
    return(list(log_stat = log_stat))
  }
  # The candidates run from the shallowest to the deepest within a draw, so the last
  # assignment is the deepest (tolerance-)tied minimum.
  tied <- which(.log_le(log_pv, log_stat[draw[i]]))
  overlap[draw[i][tied]] <- q[i][tied]
  edge <- q <= overlap[draw]
  list(log_stat = log_stat, overlap = overlap, pos = pos[edge], draw = draw[edge])
}

# Deepest cutoff k <= L at which an overlap of q = 1, 2, ... has a log tail of at most
# `cut` (0 where there is none): the tail grows with k, so a bisection finds it. A set
# has log_stat <= cut exactly when one of its candidates (q, k) sits at or above that
# cutoff, which decides the comparison without computing the tail. The margin keeps
# candidates within rounding of `cut`; those are still compared by their tail.
# Internal.
.null_cutoffs <- function(cut, m, N, L) {
  cut <- cut + 1e-9 * max(1, abs(cut))
  q <- seq_len(min(m, L))
  lo <- integer(length(q))
  hi <- rep.int(as.integer(L), length(q))
  while (any(lo < hi)) {
    mid <- lo + (hi - lo + 1L) %/% 2L
    ok <- stats::phyper(q - 1L, m, N - m, mid, lower.tail = FALSE, log.p = TRUE) <= cut
    lo <- ifelse(ok, mid, lo)
    hi <- ifelse(ok, hi, mid - 1L)
  }
  lo
}
