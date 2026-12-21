test_that("log path stays finite where exp(log_stat) underflows to 0", {
  N <- 20000L
  ranked <- paste0("g", seq_len(N))
  T_eff <- ranked[1:200] # perfect top-200 enrichment: an extreme signal
  res <- ohg_statistic(ranked, T_eff, N)

  expect_true(is.finite(res$log_stat))
  expect_lt(res$log_stat, -745) # below log of the smallest positive double
  # all 200 set genes in the top 200: P(X >= 200) = 1 / choose(N, 200)
  expect_equal(res$log_stat, -lchoose(N, 200), tolerance = 1e-12)
  expect_identical(exp(res$log_stat), 0) # the raw probability underflows

  nl10 <- -res$log_stat / log(10)
  expect_true(is.finite(nl10) && nl10 > 40)
})
