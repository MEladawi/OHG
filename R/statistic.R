# The mHG statistic: the smallest upper-tail hypergeometric probability over the cutoffs of
# a ranked list, in natural-log space, so it cannot underflow. Internal.

# Relative tolerance for comparing natural-log tail probabilities. Hypergeometric
# tails that are mathematically EQUAL but computed from different (q, k) -- e.g.
# P(3 of the first 3) and P(>= 4 of the first 5) -- come out of phyper() a few ulps
# apart (~1e-15), and the exact sign of that error is platform-dependent. Exact `==`
# / `<=` on them made the chosen cutoff and the p-value hinge on floating-point noise. Every log-probability comparison in the package goes through
# .log_le(): values within the tolerance are a tie. The tolerance sits two orders
# above the error of phyper() (at most 7e-15 against exact integer arithmetic for
# lists of up to 20000 genes) and is negligible on the p-value scale; treating a
# near-tie as at least as extreme can only ADD null mass, so the p-value stays valid.
# Internal kernel helper.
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

# The definition of the statistic.
# Given a length-N hit indicator and the candidate cutoffs `boundaries` (the ends of the tie
# blocks), evaluates the upper tail at the boundaries that add a new hit (at a constant
# number of hits a deeper cutoff can only worsen the tail) and returns the most enriched
# prefix: `log_stat`, its `cutoff`, `overlap` and hit positions `le_idx`. Without an eligible
# cutoff `log_stat` is 0 and `cutoff` is NA. A cutoff is eligible at k <= L (XL-mHG `L`)
# with at least X hits (XL-mHG `X`).
#
# The plot uses this function. ohg_enrichment() scores the observed sets and the null draws
# with .mhg_draws(), which is tested to be identical. The restriction and the tie blocks
# must be the same in both and in .exact_p(): the p-value depends on that. Internal.
.mhg_core <- function(is_hit, m, N, boundaries, L = N, X = 1L) {
  q_all <- cumsum(is_hit)[boundaries]
  keep <- q_all >= X & c(TRUE, diff(q_all) > 0L) & boundaries <= L
  if (!any(keep)) {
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
  pos <- which(is_hit)
  list(
    log_stat = log_stat,
    cutoff = as.integer(k[j]),
    overlap = as.integer(q[j]),
    le_idx = pos[pos <= k[j]]
  )
}

# The log upper tails log P(at least q of the m hits within the top k), for vectors q and
# k with k <= L. Many sets and draws share a pair (q, k), and phyper() is the expensive
# step: once per pair. Internal.
.log_tail <- function(q, k, m, N, L) {
  pair <- (as.double(q) - 1) * L + k # q * L can exceed the integer range
  u <- which(!duplicated(pair))
  stats::phyper(
    q = q[u] - 1, m = m, n = N - m, k = k[u],
    lower.tail = FALSE, log.p = TRUE
  )[match(pair, pair[u])]
}

# Last position of the tie block of every rank, or NULL when all ranks are distinct
# (each position is its own block; also what boundaries = NULL means). Internal.
.block_ends <- function(boundaries, N) {
  if (is.null(boundaries) || length(boundaries) == N) {
    return(NULL)
  }
  rep(as.integer(boundaries), diff(c(0L, boundaries)))
}

# The statistics of many sets of one size m at once. `hits` is a list with the hit
# positions of each set within the top L, in any order. A cutoff that adds a hit is the end
# of a tie block that holds one, so with `block_end` (from .block_ends(); only its first L
# entries are read) the candidates are the distinct block ends of the hits; with distinct
# ranks they are the hit positions. Identical to .mhg_core() on each set. Returns
# `log_stat`, `cutoff` and `overlap` per set, and the leading edges as the vectors `pos`
# (positions) and `draw` (the set each one belongs to, ascending). Internal.
.mhg_draws <- function(hits, m, N, block_end = NULL, L = N, X = 1L) {
  log_stat <- numeric(length(hits))
  overlap <- integer(length(hits))
  cutoff <- rep(NA_integer_, length(hits))
  n <- lengths(hits)
  if (sum(n) == 0L) { # no hit in any set: nothing to score
    return(list(
      log_stat = log_stat, cutoff = cutoff, overlap = overlap, pos = integer(0),
      draw = integer(0)
    ))
  }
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
  draw_k <- draw[keep]
  q <- q[keep]
  k <- k[keep]
  log_pv <- .log_tail(q, k, m, N, L)
  o <- order(draw_k, log_pv, method = "radix")
  first <- o[!duplicated(draw_k[o])]
  log_stat[draw_k[first]] <- log_pv[first]
  # The candidates run from the shallowest to the deepest within a set, so the last
  # assignment is the deepest (tolerance-)tied minimum.
  tied <- which(.log_le(log_pv, log_stat[draw_k]))
  overlap[draw_k[tied]] <- q[tied]
  cutoff[draw_k[tied]] <- k[tied]
  edge <- sequence(n) <= overlap[draw]
  list(
    log_stat = log_stat, cutoff = cutoff, overlap = overlap,
    pos = pos[edge], draw = draw[edge]
  )
}
