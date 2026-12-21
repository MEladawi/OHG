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

test_that("the whole result is identical for n_cores = 1 and 2", {
  skip_if_not_installed("furrr")
  skip_if_not_installed("future")
  for (nm in names(exact_scenarios())) {
    expect_identical(run_exact_scenario(nm, n_cores = 2L), run_exact_scenario(nm), label = nm)
  }
})

test_that("no more workers than jobs are started", {
  skip_if_not_installed("furrr")
  skip_if_not_installed("future")
  g <- paste0("g", 1:100)
  one_size <- list(A = g[1:10], B = g[21:30])
  # one set size and one ranking without ties make one job, which needs no plan at all
  seen <- NULL
  testthat::local_mocked_bindings(
    .score_groups = function(groups, bundles, jobs, ..., map = lapply, workers = 1L) {
      seen <<- c(workers, length(jobs))
      stop("stop here")
    }
  )
  expect_error(ohg_enrichment(g, one_size, direction = "both", n_cores = 8L), "stop here")
  expect_identical(seen, c(1L, 1L))
  expect_error(
    ohg_enrichment(g, c(one_size, list(C = g[1:12])), direction = "both", n_cores = 8L), "stop here"
  )
  expect_identical(seen, c(2L, 2L))
})

test_that("a job needs no state beyond its arguments and stays small", {
  g <- list(m = 30L, d = 1L, pathway = c("a", "b"), stats = list(list(log_stat = -2), list(log_stat = -9)))
  job <- .make_jobs(list(g), list(1L), 20000L, 5000L, 1L, 1L, 50L, TRUE)[[1L]]
  expect_lt(length(serialize(job, NULL)), 2000)
  out <- .score_job(job, list(NULL))
  expect_length(out, 1L)
  expect_length(out[[1L]]$p, 2L)
  expect_null(out[[1L]]$E_b)
  # the function sent to workers belongs to the namespace, not to a call frame
  expect_identical(environment(.score_job), asNamespace("OHG"))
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
    weight = rep(1, N), max_cutoff_frac = 0.02, n_perm = 2L, min_perm_nles = 1L, seed = 1
  )
  # the top L = 1000 genes are all in the set, as in 0.9^1000 of the random sets
  expect_identical(r$overlap, 1000L)
  ref <- sum(log(45000 - 0:999) - log(50000 - 0:999))
  expect_equal(log(r$p_value), ref, tolerance = 1e-12)
  expect_identical(r$NLES, 1)
  expect_identical(.null_chunk(N, 45000L, N), 44L) # about 2 million positions
  expect_identical(.null_chunk(N, 20L, N), 50000L)
  expect_identical(.null_chunk(4e6, 3e6, 4e6), 1L)
  expect_false(.is_count(.Machine$integer.max + 1))
  expect_true(.is_count(.Machine$integer.max))
})
