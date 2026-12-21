# The exact p-value of the mHG statistic. Internal.
#
# Under the null the m hits are a uniform random subset of the N ranks. The p-value of an
# observed log statistic s is the probability that such a placement scores at most s, i.e.
# that at some eligible cutoff it has a hypergeometric tail of at most s. For each overlap
# q the tail grows with the cutoff, so there is a deepest cutoff e(q) that still reaches s,
# and
#
#   p = P(hits up to rank e(q) >= q for some q >= X).
#
# Ties and the restriction to the top L enter only through e(q): it is the deepest END OF
# A TIE BLOCK, at most L, that reaches s. A placement that has q hits anywhere up to e(q)
# has at least q at e(q), so it can be stopped as soon as it gets there. The hit count down
# the list is a Markov chain with known steps, which gives p by one forward pass.

# Smallest positive normal double: the lowest p-value reported.
.P_FLOOR <- .Machine$double.xmin

# Exact p-values of the log statistics `s` of sets with m of the N genes. `L`, `X` and
# `block_end` (from .block_ends(), its first L entries, or NULL without ties) must be the
# ones the statistics were computed with. Scores within the tolerance of .log_le() count as
# equal. A p-value below .P_FLOOR is reported as .P_FLOOR. Internal.
.exact_p <- function(s, m, N, L, X = 1L, block_end = NULL) {
  p <- rep(1, length(s))
  u <- unique(s[s < 0]) # a statistic of 0 is "no eligible cutoff", p = 1
  ends <- if (!is.null(block_end)) unique(block_end[block_end <= L])
  # no eligible cutoff at all: X out of reach, or a first tie block that crosses L
  if (length(u) == 0L || X > min(m, L) || (!is.null(ends) && length(ends) == 0L)) {
    return(p)
  }
  # The tables below have up to L rows and one column per score: about 2 million cells
  # per chunk bounds the memory whatever the number of sets. The columns do not interact.
  chunk <- max(1, floor(2e6 / L))
  pu <- lapply(split(u, ceiling(seq_along(u) / chunk)), function(v) {
    .crossing_p(.critical_cutoffs(v, m, N, L, X, ends), m, N, L, X)
  })
  hit <- match(s, u)
  p[!is.na(hit)] <- unlist(pu, use.names = FALSE)[hit[!is.na(hit)]]
  p
}

# The critical cutoffs: a matrix with one column per score and one row per overlap
# q = X, X + 1, ..., holding the deepest eligible cutoff at which q hits reach the score (0
# where none does). Non-decreasing down a column. The rows stop at the first overlap that
# reaches every score at the deepest cutoff; larger ones add nothing.
# `ends` are the ends of the tie blocks within the top L, NULL without ties. Internal.
.critical_cutoffs <- function(s, m, N, L, X, ends = NULL) {
  cut <- .log_cut(s)
  reaches <- function(q, k, cut) {
    stats::phyper(q - 1, m, N - m, k, lower.tail = FALSE, log.p = TRUE) <= cut
  }
  q <- X:min(m, L)
  q <- q[seq_len(match(TRUE, reaches(q, L, min(cut)), nomatch = length(q)))]
  # Bisection for every overlap and score. q hits need at least q ranks, so the search is
  # over q..L, and q - 1 stands for "none".
  Q <- rep.int(q, length(s))
  cut <- rep(cut, each = length(q))
  lo <- Q - 1L
  hi <- rep.int(as.integer(L), length(Q))
  open <- which(lo < hi)
  while (length(open) > 0L) {
    mid <- lo[open] + (hi[open] - lo[open] + 1L) %/% 2L
    ok <- reaches(Q[open], mid, cut[open])
    lo[open[ok]] <- mid[ok]
    hi[open[!ok]] <- mid[!ok] - 1L
    open <- open[lo[open] < hi[open]]
  }
  lo[lo < Q] <- 0L
  # An end can lie above rank q, where no placement has q hits yet. It stays: the pass
  # needs non-decreasing columns.
  if (!is.null(ends)) lo <- c(0L, ends)[findInterval(lo, ends) + 1L]
  matrix(lo, length(q), length(s))
}

# P(hits up to rank e[q, j] >= q for some q) for every column j of the critical cutoffs
# `e` (rows q = X, X + 1, ...), by a forward pass over the ranks. `alive` holds, per
# column, the probability of each hit count without having crossed yet. The count rises by
# at most one per rank and the crossing count need[k, j] never falls, so a path crosses
# exactly when it reaches it.
#
# Every step adds and multiplies non-negative numbers, so small p-values keep their
# relative precision. The pass starts from 2^1000 instead of 1, which keeps the
# probabilities behind any p-value above .P_FLOOR clear of the subnormal range. Internal.
.crossing_p <- function(e, m, N, L, X) {
  J <- ncol(e)
  last <- e[nrow(e), ] # the deepest cutoff that matters for the column
  # need[k, j]: the smallest overlap whose critical cutoff reaches rank k
  need <- vapply(seq_len(J), function(j) {
    X + cumsum(c(sum(e[, j] == 0L), tabulate(e[, j], L)))[seq_len(L)]
  }, numeric(L))
  dim(need) <- c(L, J)
  most <- X + nrow(e) - 1L # no path needs more hits than this
  need[need > most] <- most + 1L # past the last cutoff: nothing left to cross
  rows <- most + 2L # hit counts 0..most and a spare row, which passes nothing on
  h <- c(seq_len(most + 1L) - 1, 0)
  can_hit <- c(rep(1, most + 1L), 0)
  alive <- matrix(0, rows, J)
  alive[1L, ] <- 2^1000
  crossed <- numeric(J)
  offset <- (seq_len(J) - 1L) * rows + 1L
  n <- length(alive)
  for (k in seq_len(max(last))) {
    left <- N - k + 1
    move <- alive * (can_hit * (m - h) / left)
    # (N - m - k + 1 + h) misses are left to a path with h hits
    alive <- alive * ((left - m + h) / left) + c(0, move[-n])
    at <- offset + need[k, ]
    crossed <- crossed + alive[at] * (k <= last)
    alive[at] <- 0
  }
  pmin(1, pmax(crossed * 2^-1000, .P_FLOOR))
}
