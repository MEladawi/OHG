test_that("identical result for n_cores = 1 vs > 1 with the same seed", {
  skip_if_not_installed("furrr")
  skip_if_not_installed("future")
  ranked <- paste0("g", 1:250)
  sets <- list(
    A = ranked[1:12],
    B = ranked[c(2:9, 100, 150)],
    C = ranked[c(1:6, 200:215)]
  )

  r1 <- ohg_enrichment_quiet(ranked, sets, n_perm = 600L, seed = 99, n_cores = 1L)
  r2 <- ohg_enrichment_quiet(ranked, sets, n_perm = 600L, seed = 99, n_cores = 2L)

  expect_equal(r1$pathway, r2$pathway)
  expect_equal(r1$p_value, r2$p_value)
  expect_equal(r1$neg_log10_mHG, r2$neg_log10_mHG)
})

test_that("NLES columns are identical for n_cores = 1 vs 2 (both methods)", {
  skip_if_not_installed("furrr")
  skip_if_not_installed("future")
  set.seed(8)
  ranked <- paste0("g", 1:300)
  rs <- rnorm(300)
  w <- abs(rnorm(300))
  top <- ranked[order(rs, decreasing = TRUE)]
  sets <- list(A = top[1:12], B = top[c(2:9, 150:160)], C = sample(ranked, 20))
  for (meth in c("permutation", "adaptive")) {
    args <- list(ranked, sets,
      rank_stat = rs, weight = w, direction = "both", method = meth,
      n_perm = 1200L, min_perm_nles = 500L, n_perm_max = 5000L, seed = 5
    )
    r1 <- do.call(ohg_enrichment_quiet, c(args, n_cores = 1L))
    r2 <- do.call(ohg_enrichment_quiet, c(args, n_cores = 2L))
    for (col in c("p_value", "E_null", "NLES", "NLES_signed", "NLES_z", "NLES_status")) {
      expect_identical(r2[[col]], r1[[col]], label = paste(meth, col))
    }
  }
})

test_that("build_nulls is reproducible and keyed by m, not order", {
  b1 <- build_nulls(c(5L, 8L), N = 100L, B = 200L, boundaries = seq_len(100L), seed = 7)
  b2 <- build_nulls(c(8L, 5L), N = 100L, B = 200L, boundaries = seq_len(100L), seed = 7)
  expect_equal(b1[["5"]]$log_stat_b, b2[["5"]]$log_stat_b)
  expect_equal(b1[["8"]]$log_stat_b, b2[["8"]]$log_stat_b)
})

test_that("ohg_enrichment sets up and restores the caller's future plan", {
  skip_if_not_installed("furrr")
  skip_if_not_installed("future")
  before <- future::plan() # default sequential in a clean session
  ranked <- paste0("g", 1:150)
  sets <- list(A = ranked[1:10], B = ranked[c(3:8, 90:95)])

  res <- ohg_enrichment_quiet(ranked, sets, n_perm = 300L, seed = 5, n_cores = 2L)
  after <- future::plan()

  # the package owns plan setup internally and leaves the caller's plan untouched
  expect_identical(class(before), class(after))
  expect_true(all(res$p_value > 0))
})

test_that("build_nulls gives the same draws for n_cores = 1 and 2", {
  skip_if_not_installed("furrr")
  skip_if_not_installed("future")
  kind <- RNGkind()
  b1 <- build_nulls(c(5L, 8L), N = 100L, B = 200L, boundaries = seq_len(100L),
                    seed = 7, n_cores = 1L)
  # build_nulls() uses the caller's plan; set a real one so the draws do run on
  # workers (without a plan furrr runs sequentially).
  oplan <- future::plan(future::multisession, workers = 2L)
  on.exit(future::plan(oplan), add = TRUE)
  b2 <- build_nulls(c(5L, 8L), N = 100L, B = 200L, boundaries = seq_len(100L),
                    seed = 7, n_cores = 2L)
  expect_identical(b2, b1)
  expect_identical(RNGkind(), kind) # caller's RNG kind restored
})

test_that("a parallel run emits no warning of its own", {
  # future::supportsMulticore() is deprecated and warned on every n_cores > 1
  # call; the backend check goes through parallelly instead.
  skip_if_not_installed("furrr")
  skip_if_not_installed("future")
  skip_if_not_installed("parallelly")
  set.seed(3)
  ranked <- paste0("g", 1:200)
  sets <- list(R1 = sample(ranked, 10), R2 = sample(ranked, 14))
  expect_no_warning(
    ohg_enrichment(ranked, sets, n_perm = 300L, min_perm_nles = 100L, seed = 1, n_cores = 2L)
  )
})

test_that("jobs are dealt into equal chunks of similar cost", {
  cost <- c(1:40, 500) # sorted by size, as the engine produces them
  o <- .balance_jobs(cost, 4L)
  expect_setequal(o, seq_along(cost))
  load <- tapply(cost[o], rep(1:4, c(11, 10, 10, 10)), sum)
  expect_lt(max(load[-1]) - min(load[-1]), 15)
  expect_identical(.balance_jobs(c(3, 1, 2), 8L), 1:3)
  expect_identical(.balance_jobs(c(3, 1, 2), 1L), 1:3)
})

test_that("a dense gene set in a long list does not overflow and keeps chunks small", {
  # set size times cutoff limit is 2.25e9 here, beyond the integer range
  N <- 50000L
  g <- as.character(seq_len(N))
  r <- ohg_enrichment_quiet(g, list(S = g[seq_len(45000L)]),
    max_cutoff_frac = 1, method = "permutation", n_perm = 2L, seed = 1
  )
  expect_identical(r$overlap, 45000L)
  expect_equal(r$p_value, 1 / 3)
  expect_identical(.null_chunk(N, 45000L, N), 44L) # about 2 million positions
  expect_identical(.null_chunk(N, 20L, N), 50000L)
  expect_identical(.null_chunk(4e6, 3e6, 4e6), 1L)
  expect_false(.is_count(.Machine$integer.max + 1))
  expect_true(.is_count(.Machine$integer.max))
})
