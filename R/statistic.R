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
#' @examples
#' ohg_statistic(paste0("g", 1:10), c("g1", "g2", "g5"), N = 10L)
#'
#' @export
ohg_statistic <- function(ranked_genes, T_eff, N, boundaries = NULL, L = N, X = 1L) {
  if (!is.numeric(N) || length(N) != 1L || !identical(as.numeric(N), as.numeric(length(ranked_genes)))) {
    stop("`N` must equal length(ranked_genes).", call. = FALSE)
  }
  if (anyDuplicated(ranked_genes)) {
    stop("`ranked_genes` must be unique (a repeated gene would count as two hits).",
      call. = FALSE
    )
  }
  .check_kernel_args(N, boundaries, L, X)
  .observed_stat(ranked_genes, T_eff, N, boundaries, L, X)
}

# ohg_statistic() without the argument checks, for callers that scan many sets
# against one list they have already validated. Internal.
.observed_stat <- function(ranked_genes, T_eff, N, boundaries = NULL, L = N, X = 1L) {
  is_hit <- ranked_genes %in% T_eff
  # m counts the set's genes in the list: a duplicated or absent member of T_eff
  # must not inflate it.
  m <- sum(is_hit)
  if (is.null(boundaries)) boundaries <- seq_len(N) # distinct ranks
  .mhg_core(is_hit, m, N, boundaries, L = L, X = X)
}

# TRUE for one finite whole number >= `min`. Internal.
.is_count <- function(x, min = 1) {
  is.numeric(x) && length(x) == 1L && is.finite(x) && x >= min && x == round(x)
}

# Contract of the exported kernel entry points. Out-of-range values did not fail:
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

# Tolerance-aware `x <= ref` for log probabilities; `ref` is a scalar. Internal.
.log_le <- function(x, ref) {
  x <= ref + .LOG_TOL * max(1, abs(ref))
}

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

# Internal mHG kernel shared by ohg_statistic() and ohg_permutation_null().
# Given a length-N hit indicator and the candidate cutoff `boundaries`, evaluates
# the upper-tail hypergeometric only at boundaries that add a new hit (constant q
# with larger k can only worsen the tail; statistic plan section 2.3) and returns
# the most-enriched prefix in natural-log space. The single source of truth for
# the statistic; both the observed and permutation paths call it. The XL-mHG
# restriction (k <= L, q >= X) is applied HERE so observed and null pass through
# the identical code path -- the calibration depends on that (amendment A.4).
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

# O(m) tie-free twin of .mhg_core. When every rank is its own tie-block
# (boundaries == seq_len(N)), the eligible cutoffs are exactly the hit positions in
# the top L, so the length-N keep/q_all/is_hit machinery collapses to the sorted hit
# positions `pos`. Byte-identical to .mhg_core on tie-free input; the permutation
# null passes its already-sorted sample here directly, never materializing is_hit.
# `pos` must be the ascending hit positions; `m == length(pos)`. Internal kernel.
.mhg_core_pos <- function(pos, m, N, L = N, X = 1L) {
  none <- list(
    log_stat = 0, cutoff = NA_integer_, overlap = 0L, le_idx = integer(0)
  )
  if (length(pos) == 0L) {
    return(none)
  }
  jL <- sum(pos <= L) # hits within the top L (pos is sorted ascending)
  if (jL < X) {
    return(none) # fewer than X hits in the top L -> not a top hit
  }
  q <- X:jL # candidate overlaps; the cutoffs are the hit positions at those ranks
  k <- pos[q]
  log_pv <- stats::phyper(
    q = q - 1L, m = m, n = N - m, k = k,
    lower.tail = FALSE, log.p = TRUE
  )
  log_stat <- min(log_pv)
  overlap <- q[max(which(.log_le(log_pv, log_stat)))] # deepest (tolerance-)tied minimum
  list(
    log_stat = log_stat,
    cutoff = as.integer(pos[overlap]),
    overlap = as.integer(overlap),
    le_idx = pos[seq_len(overlap)]
  )
}
