# Independent oracles for .exact_p(), and the fixed runs behind fixtures/exact_golden.rds.

# The definition: every placement of m hits among N ranks is scored by the kernel, and the
# p-value of a score is the share of placements at least as extreme.
enumerated_scores <- function(N, m, b, L, X) {
  utils::combn(N, m, function(p) {
    .mhg_core(seq_len(N) %in% p, m, N, b, L = L, X = X)$log_stat
  })
}

# The p-value of one score by a forward recursion in log space that applies the definition
# at every tie-block end within the top L: a path stops there if it has at least X hits and
# a tail of at most the score. No critical cutoffs, no scaling, no chunks: slow, but it
# shares nothing with .exact_p() except the tolerance. Returns log(p).
log_exact_p <- function(s, N, m, L, X = 1L, b = seq_len(N)) {
  log_add <- function(x, y) {
    hi <- pmax(x, y)
    ifelse(hi == -Inf, -Inf, hi + log1p(exp(pmin(x, y) - hi)))
  }
  j <- 0:m
  alive <- c(0, rep(-Inf, m))
  crossed <- -Inf
  for (k in seq_len(L)) {
    left <- N - k + 1
    hit <- alive + log(m - j) - log(left)
    miss <- alive + log(pmax(left - (m - j), 0)) - log(left)
    alive <- log_add(miss, c(-Inf, hit[-(m + 1L)]))
    if (k %in% b) {
      tail <- stats::phyper(j - 1, m, N - m, k, lower.tail = FALSE, log.p = TRUE)
      stop_here <- j >= X & .log_le(tail, s)
      for (x in alive[stop_here]) crossed <- log_add(crossed, x)
      alive[stop_here] <- -Inf
    }
  }
  crossed
}

# A ranking with a graded mix of planted signals. `ties = TRUE` rounds the ranking
# statistic into tie blocks.
exact_inputs <- function(ties = FALSE) {
  set.seed(20261220L)
  N <- 300L
  genes <- paste0("g", seq_len(N))
  rank_stat <- rnorm(N)
  if (ties) rank_stat <- round(rank_stat, 1)
  weight <- abs(rnorm(N))
  top <- genes[order(rank_stat, decreasing = TRUE)]
  planted <- function(m, k, depth) {
    lead <- top[sample.int(depth, k)]
    c(lead, sample(setdiff(genes, lead), m - k))
  }
  sets <- list(
    STRONG = top[1:10],
    MOD_A = planted(12L, 4L, 40L),
    MOD_B = planted(12L, 3L, 40L),
    MOD_C = planted(15L, 4L, 60L),
    MOD_D = planted(15L, 5L, 75L),
    WEAK_A = planted(20L, 4L, 75L),
    WEAK_B = planted(20L, 3L, 60L),
    BOTTOM = top[(N - 11):N],
    RAND_A = sample(genes, 12L),
    RAND_B = sample(genes, 15L),
    RAND_C = sample(genes, 20L)
  )
  list(genes = genes, sets = sets, rank_stat = rank_stat, weight = weight)
}

# Named scenarios: the arguments of ohg_enrichment() besides the data, plus `ties` and
# whether the weight is given.
exact_scenarios <- function() {
  list(
    distinct_up = list(ties = FALSE, weight = TRUE, direction = "up"),
    tied_both = list(ties = TRUE, weight = TRUE, direction = "both"),
    collapse = list(ties = FALSE, weight = TRUE, direction = "both", collapse_both = TRUE),
    tied_collapse_x3 = list(
      ties = TRUE, weight = TRUE, direction = "both", collapse_both = TRUE, min_hits = 3L
    ),
    noweight_up = list(ties = FALSE, weight = FALSE, direction = "up")
  )
}

run_exact_scenario <- function(name, ...) {
  sc <- exact_scenarios()[[name]]
  fx <- exact_inputs(ties = sc$ties)
  if (!sc$weight) fx$weight <- NULL
  do.call(ohg_enrichment_quiet, c(
    list(fx$genes, fx$sets, rank_stat = fx$rank_stat, weight = fx$weight),
    sc[setdiff(names(sc), c("ties", "weight"))],
    list(n_perm = 200L, min_perm_nles = 100L, seed = 7L), list(...)
  ))
}
