# The reported family under collapse_both: each pathway keeps its stronger tail, and the
# smaller raw p is doubled, capped at 1 (picking first: clipping first turns every
# p >= 0.5 into 1 and the first row would win). The stronger tail has the smaller raw p; on
# equal p, the smaller log statistic. Both comparisons use the relative tolerance .LOG_TOL:
# mathematically equal tails that come from different tie blocks differ by a few ulps, and
# a bare `==` let that noise decide the direction. Tails still tied keep "up" and are
# reported as tied. Returns the kept row indices, the family p-values and `tied`. Internal.
.family_p <- function(pathway, p, nl10, direction) {
  ls <- -nl10 * log(10) # natural-log statistic, the scale .log_le() works on
  dir_rank <- match(direction, c("up", "down"))
  rows <- unname(split(seq_along(p), factor(pathway, levels = unique(pathway))))
  tied <- lapply(rows, function(j) {
    j <- j[p[j] <= min(p[j]) * (1 + .LOG_TOL)]
    j[.log_le(ls[j], min(ls[j]))]
  })
  list(
    keep = vapply(tied, function(j) j[which.min(dir_rank[j])], integer(1)),
    p = pmin(1, 2 * vapply(rows, function(j) min(p[j]), numeric(1))),
    tied = lengths(tied) > 1L
  )
}
