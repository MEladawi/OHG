# The draws behind NLES.

test_that("the null draws are uniform sets of m genes, cut to the top L", {
  N <- 12L
  m <- 4L
  L <- 5L
  set.seed(1)
  B <- 20000L
  counts <- .null_counts(N, m, B, L)
  hits <- .null_hits(counts, L)
  expect_identical(lengths(hits), counts)
  expect_true(all(vapply(hits, function(h) !anyDuplicated(h) && all(h %in% 1:L), logical(1))))
  # every subset of the top L has the probability of a size-m set that cuts to it
  code <- vapply(hits, function(h) sum(2^(h - 1L)), numeric(1))
  k <- vapply(0:31, function(i) sum(bitwAnd(i, 2^(0:4)) > 0), numeric(1))
  prob <- choose(N - L, m - k) / choose(N, m)
  chisq <- stats::chisq.test(table(factor(code, 0:31))[prob > 0], p = prob[prob > 0])
  expect_gt(chisq$p.value, 0.001)
})

test_that("no draw loses its hits without a cutoff limit", {
  set.seed(42)
  null <- ohg_permutation_null(N = 200L, m = 10L, B = 500L)
  expect_length(null$log_stat_b, 500L)
  expect_true(all(null$overlap_b >= 1L))
})

test_that("draws are chunked by their hits, at most 50000 to a chunk", {
  expect_identical(unique(.null_chunks(rep(0L, 60000L))), c(0, 1))
  sizes <- lengths(split(rep(45000L, 100), .null_chunks(rep(45000L, 100))))
  expect_true(all(sizes <= 45L) && sum(sizes) == 100L)
})

test_that("each set size has its own stream, whatever the other sizes and the session", {
  kinds <- RNGkind()
  on.exit(suppressWarnings(do.call(RNGkind, as.list(kinds))))
  a <- .size_streams(5L, c(3L, 10L))
  suppressWarnings(RNGkind("Wichmann-Hill", "Box-Muller", "Rounding"))
  b <- .size_streams(5L, 10L)
  expect_identical(a[["10"]][-1L], b[["10"]][-1L])
  expect_identical(a[["10"]][1L] %/% 10000L, 1L) # "Rejection" sampling
  # sizes and seeds next to each other share nothing: seed + m used to be the key
  s <- c(.size_streams(5L, 1:40), .size_streams(6L, 1:40))
  expect_length(unique(s), 80L)
})

# A regression check only: the statistic is discrete and all p-values share one set of
# null draws. The level itself is computed exactly in inst/validation/level_exact.R.
test_that("CALIBRATION: random ranking => p_emp ~ Uniform (the correction works)", {
  set.seed(7)
  N <- 300L
  m <- 15L
  B <- 999L
  null <- ohg_permutation_null(N = N, m = m, B = B, boundaries = seq_len(N))

  # Under H0 a random placement of m hits is exchangeable with the null draws,
  # so the empirical p-values must be ~ Uniform(0, 1).
  p_vals <- vapply(seq_len(400L), function(i) {
    obs <- .mhg_draws(list(sample.int(N, m)), m, N)$log_stat
    (1 + sum(.log_le(null$log_stat_b, obs))) / (1 + B)
  }, numeric(1))

  ks <- suppressWarnings(stats::ks.test(p_vals, "punif"))
  expect_gt(ks$p.value, 0.01) # do NOT reject uniformity at alpha = 0.01
  expect_lt(abs(mean(p_vals) - 0.5), 0.06)
})
