# Helpers for the decision-aware refinement of adaptive p-values. Internal.

# Exact interval for a resolved Besag-Clifford p-value h / L. The h-th exceedance
# at draw L is an inverse-sampling (negative-binomial) observation, whose exact
# interval follows from the beta relation. Returns a two-column matrix (lo, hi).
.nb_interval <- function(h, L_hit, level = 0.95) {
  a <- (1 - level) / 2
  cbind(stats::qbeta(a, h, L_hit - h + 1), stats::qbeta(1 - a, h, L_hit - h))
}

# Clopper-Pearson interval for c exceedances in b fixed draws (the capped
# estimator). Returns a two-column matrix (lo, hi).
.cp_interval <- function(c, b, level = 0.95) {
  a <- (1 - level) / 2
  lo <- ifelse(c <= 0, 0, stats::qbeta(a, pmax(c, 1), b - c + 1))
  hi <- ifelse(c >= b, 1, stats::qbeta(1 - a, c + 1, pmax(b - c, 1)))
  cbind(lo, hi, deparse.level = 0)
}

# The reported family. Without collapsing every row is a hypothesis. With
# collapse_both each pathway keeps its stronger tail and that p is doubled, capped
# at 1; the interval of a collapsed pathway is twice the smaller tail bound at each
# end, capped at 1. The stronger tail has the smaller raw p; on equal p, the
# smaller log statistic, compared through .log_le() so that mathematically equal
# tails (which differ by ulps) count as tied. Tails still tied keep "up" and are
# reported as tied. Shared by the refinement decisions and the final output so the
# two agree. Returns the kept row indices, the family p-values and interval bounds,
# and `tied` (NA without collapsing).
.family_p <- function(pathway, p, lo, hi, nl10, collapse, direction) {
  if (!collapse) {
    return(list(keep = seq_along(p), p = p, lo = lo, hi = hi, tied = rep(NA, length(p))))
  }
  ls <- -nl10 * log(10) # natural-log statistic, the scale .log_le() works on
  dir_rank <- match(direction, c("up", "down"))
  rows <- split(seq_along(p), factor(pathway, levels = unique(pathway)))
  pick <- vapply(rows, function(j) {
    if (length(j) == 1L) {
      return(c(j, 0L))
    }
    cand <- j[p[j] == min(p[j])]
    if (length(cand) > 1L) cand <- cand[.log_le(ls[cand], min(ls[cand]))]
    c(cand[which.min(dir_rank[cand])], as.integer(length(cand) > 1L))
  }, integer(2))
  keep <- unname(pick[1L, ])
  lo_min <- vapply(rows, function(j) min(lo[j]), numeric(1))
  hi_min <- vapply(rows, function(j) min(hi[j]), numeric(1))
  list(
    keep = keep, p = pmin(1, p[keep] * 2),
    lo = unname(pmin(1, 2 * lo_min)), hi = unname(pmin(1, 2 * hi_min)),
    tied = unname(pick[2L, ] == 1L)
  )
}

# Whether each hypothesis's significance call (adjusted p <= alpha) could flip
# inside its Monte-Carlo interval: its adjusted p is recomputed with its own p at
# the lower and at the upper end of the interval, every other p at its point
# value, and the call straddles when the two land on opposite sides of alpha.
# For every p.adjust method the adjusted p is at least the raw p and at most n
# times it (times the harmonic sum for BY), so most hypotheses are settled without
# recomputing. NA where the interval is NA.
.straddles <- function(p, lo, hi, method, n, alpha) {
  out <- rep(NA, length(p))
  ok <- !is.na(lo) & !is.na(hi)
  out[ok] <- FALSE
  k <- if (method == "BY") sum(1 / seq_len(n)) else 1
  todo <- which(ok & lo <= alpha & hi * n * k > alpha)
  for (j in todo) {
    pp <- p
    pp[j] <- lo[j]
    sig_lo <- stats::p.adjust(pp, method = method, n = n)[j] <= alpha
    pp[j] <- hi[j]
    sig_hi <- stats::p.adjust(pp, method = method, n = n)[j] <= alpha
    out[j] <- sig_lo != sig_hi
  }
  out
}
