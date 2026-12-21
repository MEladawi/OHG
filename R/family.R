# The reported family under collapse_both: each pathway keeps its stronger tail and
# that p is doubled, capped at 1 (picking first: clipping first turns every p >= 0.5
# into 1 and the first row would win). The stronger tail has the smaller raw p; on
# equal p, the smaller log statistic, compared through .log_le() so that
# mathematically equal tails (which differ by ulps) count as tied. Tails still tied
# keep "up" and are reported as tied. Returns the kept row indices, the family
# p-values and `tied`.
# Internal.
.family_p <- function(pathway, p, nl10, direction) {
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
  list(keep = keep, p = pmin(1, p[keep] * 2), tied = unname(pick[2L, ] == 1L))
}
