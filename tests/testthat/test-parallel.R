# Workers load the installed package: run these against a fresh install after a change of
# the engine.

test_that("the whole result is identical for n_cores = 1 and 2", {
  for (nm in names(exact_scenarios())) {
    expect_identical(run_exact_scenario(nm, n_cores = 2L), run_exact_scenario(nm), label = nm)
  }
})

test_that("no more workers than jobs are started", {
  g <- paste0("g", 1:100)
  one_size <- list(A = g[1:10], B = g[21:30])
  # one set size and one ranking without ties make one job, which needs no second process
  seen <- NULL
  testthat::local_mocked_bindings(.on_workers = function(work, run) {
    seen <<- lengths(work)
    lapply(work, .score_jobs, run = run)
  })
  run <- function(sets, n_cores) ohg_enrichment(g, sets, direction = "both", n_cores = n_cores)
  expect_identical(run(one_size, 8L), run(one_size, 1L))
  expect_null(seen)
  three <- c(one_size, list(C = g[1:12], D = g[1:14]))
  expect_identical(run(three, 8L), run(three, 1L))
  expect_identical(seen, c(1L, 1L, 1L))
  expect_identical(run(three, 2L), run(three, 1L))
  expect_identical(sort(seen), 1:2)
})

test_that("a job needs no state beyond its arguments, and jobs and results stay small", {
  g <- list(m = 30L, d = 1L, pathway = c("a", "b"), log_stat = c(-2, -9), le_idx = list(1:9, 1:20))
  run <- list(
    N = 20000L, L = 5000L, X = 1L, n_perm = 5000L, robust = TRUE, min_perm_nles = 100L,
    block_ends = list(NULL), weights = NULL
  )
  job <- .make_jobs(list(g), run$block_ends)[[1L]]
  out <- .score_job(job, run)
  expect_length(out, 1L)
  expect_length(out[[1L]]$p, 2L)
  expect_null(out[[1L]]$nles)
  # with weights the draws are summarized where they are made, and no function comes back
  restore_rng <- .save_rng()
  on.exit(restore_rng())
  run$weights <- list(as.numeric(20000:1))
  job <- .make_jobs(list(g), run$block_ends, .size_streams(1L, 30L))[[1L]]
  expect_lt(length(serialize(job, NULL)), 2000)
  out <- .score_job(job, run)
  expect_identical(out[[1L]]$nles$status, "ok")
  expect_false(any(vapply(out[[1L]]$nles, is.function, logical(1))))
  expect_lt(length(serialize(out, NULL)), 2000)
  # the function sent to workers belongs to the namespace, not to a call frame
  expect_identical(environment(.score_jobs), asNamespace("OHG"))
})

test_that("a parallel run is silent and leaves the session as it was", {
  set.seed(3)
  ranked <- paste0("g", 1:200)
  sets <- list(R1 = sample(ranked, 10), R2 = sample(ranked, 14))
  open <- nrow(showConnections())
  state <- .Random.seed
  expect_silent(ohg_enrichment(ranked, sets, n_cores = 2L))
  expect_silent(ohg_enrichment(ranked, sets,
    weight = 200:1, n_perm = 300L, min_perm_nles = 100L, seed = 1, n_cores = 2L
  ))
  expect_identical(.Random.seed, state)
  expect_identical(nrow(showConnections()), open) # the workers are gone
})

test_that("jobs are dealt into bins of similar cost, one per worker", {
  cost <- c(1:40, 500) # sorted by size, as the engine produces them
  bins <- .balance_jobs(cost, 4L)
  expect_setequal(unlist(bins), seq_along(cost))
  load <- vapply(bins, function(b) sum(cost[b]), numeric(1))
  expect_lt(diff(range(load[-1])), 25) # the largest job is in the first bin
  # the most expensive jobs of a short list go to different workers
  few <- .balance_jobs(c(1:7, 500), 4L)
  expect_identical(anyDuplicated(rep(1:4, lengths(few))[match(5:8, unlist(few))]), 0L)
  expect_identical(lengths(.balance_jobs(c(3, 1, 2), 3L)), c(1L, 1L, 1L))
  expect_identical(.balance_jobs(c(3, 1, 2), 1L), list(c(1L, 3L, 2L)))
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
  expect_false(.is_count(.Machine$integer.max + 1))
  expect_true(.is_count(.Machine$integer.max))
})
