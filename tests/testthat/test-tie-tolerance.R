# Mathematically equal hypergeometric tails computed from different (q, k) differ
# by a few ulps in log space. The kernel and the critical cutoffs must treat them
# as ties (.log_le), or the cutoff and the p-value hinge on floating-point noise.

test_that("equal tails from different cutoffs are a tie under .log_le", {
  N <- 48L; m <- 14L
  # P(3 of the first 3) and P(>= 4 of the first 5) are exactly equal; check the
  # equality in integer arithmetic: t5_num / choose(N, 5) == choose(m, 3) / choose(N, 3).
  t5_num <- sum(choose(m, 4:5) * choose(N - m, 5 - 4:5))
  expect_identical(t5_num * choose(N, 3), choose(m, 3) * choose(N, 5))
  a <- stats::phyper(2, m, N - m, 3, lower.tail = FALSE, log.p = TRUE)
  b <- stats::phyper(3, m, N - m, 5, lower.tail = FALSE, log.p = TRUE)
  expect_true(.log_le(a, b) && .log_le(b, a))
  expect_equal(exp(a), choose(m, 3) / choose(N, 3))
})

test_that("inclusive exact tail is recovered by exhaustive enumeration (48 genes)", {
  # Hits at ranks 1-3 and 38-48, L = 12. With L = 12 the statistic depends only on
  # the first 12 positions, so every placement is one of 2^12 prefix patterns,
  # weighted by its number of completions in the remaining 36 positions.
  N <- 48L; m <- 14L; L <- 12L
  is_obs <- logical(N); is_obs[c(1:3, 38:48)] <- TRUE
  obs <- .mhg_core(is_obs, m, N, seq_len(N), L = L)
  expect_identical(obs$cutoff, 3L)

  pats <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), L)))
  q12 <- rowSums(pats)
  ok <- q12 <= m
  exceed <- vapply(which(ok), function(i) {
    is_hit <- logical(N)
    is_hit[seq_len(L)] <- pats[i, ]
    rest <- m - q12[i]
    if (rest > 0L) is_hit[(L + 1L):(L + rest)] <- TRUE # beyond L: irrelevant
    .log_le(.mhg_core(is_hit, m, N, seq_len(N), L = L)$log_stat, obs$log_stat)
  }, logical(1))
  w <- choose(N - L, m - q12[ok])
  p_exact <- sum(w[exceed]) / choose(N, m)
  # Exact count over all placements (independent rational enumeration): 0.05014136.
  # The pre-tolerance kernel dropped the equal-tail placements and gave 0.04394.
  expect_equal(p_exact, 0.05014136, tolerance = 1e-7)
  expect_equal(.exact_p(obs$log_stat, m, N, L), p_exact, tolerance = 1e-13)
})

test_that("tied minimum selects the deepest cutoff", {
  # Hits at 1-3 and at 5 in N = 48 with m = 14: P(3 of 3) == P(>= 4 of 5), so the
  # minimum is tied between cutoffs 3 and 5; the deepest tied cutoff wins.
  N <- 48L; m <- 14L
  is_hit <- logical(N); is_hit[c(1:3, 5L, 39:48)] <- TRUE
  a <- .mhg_core(is_hit, m, N, seq_len(N), L = 12L)
  b <- .mhg_draws(list(c(1:3, 5L)), m, N, L = 12L)
  expect_identical(a$cutoff, 5L)
  expect_identical(a$overlap, 4L)
  expect_identical(b[names(a)[1:3]], a[1:3])
})
