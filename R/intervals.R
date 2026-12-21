# Monte-Carlo intervals of the adaptive p-values, the reported test family and the
# stability of its significance calls. Internal.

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
# reported as tied. Returns the kept row indices, the family p-values and interval
# bounds, and `tied` (NA without collapsing).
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

# Whether each hypothesis's significance call (adjusted p <= alpha) is the same
# wherever the family's p-values sit inside their Monte-Carlo intervals. The
# adjustments are step procedures: a call can depend on the other p-values, and
# rows of one set size share their null draws, so their estimates move together.
# Every p.adjust method is monotone (lowering any p never raises an adjusted p),
# so the two extremes are the whole family at its lower and at its upper bounds. A
# call that agrees at both agrees everywhere between them. NA where the interval is
# NA (method = "permutation" has none).
.decision_stable <- function(lo, hi, method, n, alpha) {
  if (anyNA(lo) || anyNA(hi)) {
    return(rep(NA, length(lo)))
  }
  sig_lo <- stats::p.adjust(lo, method = method, n = n) <= alpha
  sig_hi <- stats::p.adjust(hi, method = method, n = n) <= alpha
  sig_lo == sig_hi
}
