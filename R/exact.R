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
  # A statistic of 0 is "no eligible cutoff", p = 1. So is one within the tolerance of 0:
  # every placement with an eligible cutoff reaches it.
  u <- unique(s[.log_cut(s) < 0])
  ends <- if (!is.null(block_end)) unique(block_end[block_end <= L])
  deepest <- if (is.null(ends)) L else max(0L, ends) # no cutoff lies deeper
  # no eligible cutoff at all: X out of reach, or a first tie block that crosses L
  if (length(u) == 0L || X > min(m, deepest)) {
    return(p)
  }
  # Union bound: each of at most L cutoffs is reached with probability at most exp(cut),
  # so a score whose L * exp(cut) lies below .P_FLOOR has its p-value at the floor. The
  # margin covers the rounding of phyper().
  pu <- rep(.P_FLOOR, length(u))
  todo <- which(.log_cut(u) + log(L) > log(.P_FLOOR) - 1e-9)
  # The tables below have up to L rows and one column per score: about 2 million cells
  # per chunk bounds the memory whatever the number of sets.
  chunk <- max(1, floor(2e6 / L))
  for (i in .split_by_rows(todo, .overlap_rows(u[todo], m, N, deepest, X))) {
    for (j in split(i, ceiling(seq_along(i) / chunk))) {
      pu[j] <- .crossing_p(.critical_cutoffs(u[j], m, N, L, X, ends), m, N, L, X)
    }
  }
  hit <- match(s, u)
  p[!is.na(hit)] <- pu[hit[!is.na(hit)]]
  p
}

# The number of overlap rows q = X, X + 1, ... that .critical_cutoffs() keeps for each
# score alone: up to the first overlap that reaches the score at the deepest cutoff
# `deepest`. Internal.
.overlap_rows <- function(s, m, N, deepest, X) {
  q <- X:min(m, deepest)
  tail <- stats::phyper(q - 1, m, N - m, deepest, lower.tail = FALSE, log.p = TRUE)
  vapply(.log_cut(s), function(cut) match(TRUE, tail <= cut, nomatch = length(q)), 1L)
}

# The pass tracks, for every column, as many hit counts as its strongest score needs, so
# one strong score beside many weak ones makes it slow for all. The columns do not
# interact, so the scores `i` can be passed in two groups, split by the overlap rows each
# needs (`rows`), with the same values. The split is made only where it saves more than
# `pass` cells (rows times columns): a smaller saving did not pay for the second pass on
# the 352 set sizes of a 19,484-gene case study. Internal.
.split_by_rows <- function(i, rows, pass = 500) {
  o <- order(rows)
  r <- rows[o]
  n <- length(r)
  if (n < 2L) {
    return(list(i))
  }
  low <- seq_len(n - 1L) # size of the low group
  saving <- r[n] * low - r[low] * low - pass
  if (max(saving) <= 0) {
    return(list(i))
  }
  k <- which.max(saving)
  list(i[o[seq_len(k)]], i[o[-seq_len(k)]])
}

# The critical cutoffs: a matrix with one column per score and one row per overlap
# q = X, X + 1, ..., holding the deepest eligible cutoff at which q hits reach the score (0
# where none does). Non-decreasing down a column. The rows stop at the first overlap that
# reaches every score at the deepest cutoff; larger ones add nothing.
# `ends` are the ends of the tie blocks within the top L, NULL without ties. Internal.
.critical_cutoffs <- function(s, m, N, L, X, ends = NULL) {
  cut <- .log_cut(s)
  # Every score starts the search at the same (q, k) pairs: phyper() once per pair.
  reaches <- function(q, k, cut) {
    pair <- (as.double(q) - 1) * L + k # q * L can exceed the integer range
    u <- which(!duplicated(pair))
    tail <- stats::phyper(q[u] - 1, m, N - m, k[u], lower.tail = FALSE, log.p = TRUE)
    tail[match(pair, pair[u])] <= cut
  }
  deepest <- if (is.null(ends)) L else max(ends) # no cutoff lies deeper
  q <- X:min(m, deepest)
  q <- q[seq_len(match(TRUE, reaches(q, rep(deepest, length(q)), min(cut)), nomatch = length(q)))]
  # Bisection for every overlap and score. q hits need at least q ranks, so the search is
  # over q..deepest, and q - 1 stands for "none".
  Q <- rep.int(q, length(s))
  cut <- rep(cut, each = length(q))
  lo <- Q - 1L
  hi <- rep.int(as.integer(deepest), length(Q))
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
  end <- max(last)
  if (end == 0L) { # scores that no placement reaches
    return(rep(.P_FLOOR, J))
  }
  # need[k, j]: the smallest overlap whose critical cutoff reaches rank k
  need <- vapply(seq_len(J), function(j) {
    X + cumsum(c(sum(e[, j] == 0L), tabulate(e[, j], L)))[seq_len(end)]
  }, numeric(end))
  dim(need) <- c(end, J)
  most <- X + nrow(e) - 1L # no path needs more hits than this
  need[need > most] <- most + 1L # past the last cutoff: nothing left to cross
  crossed <- numeric(J)
  # `alive` has a row per hit count 0..top[k] and grows with top: up to rank k no path has
  # more hits. What reaches the last row is always absorbed or lies past the last cutoff of
  # its column, so nothing is passed on from there.
  top <- need[cbind(seq_len(end), max.col(need, "first"))]
  first <- which(c(TRUE, diff(top) > 0))
  final <- c(first[-1L] - 1L, end)
  alive <- matrix(2^1000, 1L, J)
  for (i in seq_along(first)) {
    rows <- top[first[i]] + 1L
    grown <- matrix(0, rows, J)
    grown[seq_len(nrow(alive)), ] <- alive
    alive <- grown
    h <- seq_len(rows) - 1
    to_place <- c(m - h[-rows], 0) # hits still to place
    misses <- N - m + 1 + h # misses still to place, plus the rank
    from <- c(length(alive), seq_len(length(alive) - 1L)) # one hit fewer
    offset <- (seq_len(J) - 1L) * rows + 1L
    for (k in first[i]:final[i]) {
      left <- N - k + 1
      move <- alive * (to_place / left)
      alive <- alive * ((misses - k) / left) + move[from]
      at <- offset + need[k, ]
      crossed <- crossed + alive[at] * (k <= last)
      alive[at] <- 0
    }
  }
  pmin(1, pmax(crossed * 2^-1000, .P_FLOOR))
}
