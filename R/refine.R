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
# collapse_both each pathway keeps its stronger tail (smaller raw p; a tie goes to
# the larger neg_log10_mHG) and that p is doubled, capped at 1; the interval of a
# collapsed pathway is twice the smaller tail bound at each end, capped at 1.
# Shared by the refinement decisions and the final output so the two agree.
# Returns the kept row indices and the family p-values and interval bounds.
.family_p <- function(pathway, p, lo, hi, nl10, collapse) {
  if (!collapse) {
    return(list(keep = seq_along(p), p = p, lo = lo, hi = hi))
  }
  o <- order(pathway, p, -nl10)
  keep <- o[!duplicated(pathway[o])]
  lo_min <- tapply(lo, pathway, min)
  hi_min <- tapply(hi, pathway, min)
  list(
    keep = keep, p = pmin(1, p[keep] * 2),
    lo = pmin(1, 2 * unname(lo_min[pathway[keep]])),
    hi = pmin(1, 2 * unname(hi_min[pathway[keep]]))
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
