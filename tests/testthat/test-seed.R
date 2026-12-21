run_seed <- function(weight = 200:1, ...) {
  ranked <- paste0("g", 1:200)
  sets <- list(A = ranked[c(1:5, 120:126)], B = ranked[c(3, 40, 90, 150, 190)])
  ohg_enrichment(ranked, sets, weight = weight, n_perm = 200L, min_perm_nles = 100L, ...)
}

test_that("the largest seeds work and are reproducible", {
  for (big in c(-1, 1) * .Machine$integer.max) {
    expect_no_error(r <- run_seed(seed = big))
    expect_identical(run_seed(seed = big), r)
  }
})

test_that("p-values do not depend on the seed, NLES does", {
  a <- run_seed(seed = 1)
  b <- run_seed(seed = 1e6)
  expect_identical(a$p_value, b$p_value)
  expect_false(identical(a$E_null, b$E_null))
})

test_that("seed = NULL: calls differ, set.seed() reproduces, caller RNG advances once", {
  set.seed(10)
  a <- run_seed()
  b <- run_seed()
  expect_false(identical(a$E_null, b$E_null)) # consecutive calls differ
  set.seed(10)
  expect_identical(run_seed(), a) # outer set.seed reproduces

  # the caller's stream moved by exactly one sample.int() draw, RNG kind unchanged
  set.seed(11)
  kind <- RNGkind()
  invisible(run_seed())
  after <- .Random.seed
  set.seed(11)
  invisible(sample.int(.Machine$integer.max, 1L))
  expect_identical(after, .Random.seed)
  expect_identical(RNGkind(), kind)
})

test_that("without weight nothing is drawn and the session RNG is untouched", {
  testthat::local_mocked_bindings(.null_hits = function(...) stop("drew"))
  set.seed(12)
  before <- .Random.seed
  expect_no_error(run_seed(weight = NULL))
  expect_identical(.Random.seed, before)
  expect_error(run_seed(), "drew")
})

test_that("without weight not even the cached Box-Muller deviate is lost", {
  restore <- .save_rng()
  on.exit(restore())
  RNGkind(normal.kind = "Box-Muller")
  pair <- function(between = NULL) {
    set.seed(12)
    x <- rnorm(1)
    force(between)
    c(x, rnorm(1))
  }
  expect_identical(pair(run_seed(weight = NULL)), pair())
  expect_identical(pair(run_seed(weight = NULL, n_cores = 2L)), pair())
})

test_that("the draws do not depend on the session's generator, which is put back", {
  ref <- run_seed(seed = 4)
  restore <- .save_rng()
  on.exit(restore())
  suppressWarnings(RNGkind("Knuth-TAOCP-2002", "Ahrens-Dieter", "Rounding"))
  set.seed(1)
  state <- .Random.seed
  odd <- RNGkind()
  expect_no_warning(r <- run_seed(seed = 4))
  expect_identical(r, ref)
  expect_identical(RNGkind(), odd)
  expect_identical(.Random.seed, state)
  # a session without a state gets none, and its kind back
  rm(".Random.seed", envir = .GlobalEnv)
  run_seed(seed = 4)
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  set.seed(1)
  expect_identical(.Random.seed[1L], state[1L])
})

test_that("a pathway's NLES does not depend on the other pathways", {
  g <- paste0("g", 1:200)
  s <- list(A = g[c(1:5, 120:126)], B = g[c(3, 40, 90, 150, 190)], C = g[2:30])
  run <- function(s) {
    r <- ohg_enrichment(g, s, weight = 200:1, n_perm = 200L, min_perm_nles = 100L, seed = 3)
    r[r$pathway == "A", c("E_null", "NLES", "n_perm_nles")]
  }
  expect_equal(run(s), run(s["A"]), ignore_attr = TRUE)
})

test_that("restoring a session without a generator state does not warn", {
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (had) assign(".Random.seed", old, envir = .GlobalEnv))
  if (had) rm(".Random.seed", envir = .GlobalEnv)
  restore <- .save_rng()
  expect_silent(restore()) # nothing was drawn in between
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
})
