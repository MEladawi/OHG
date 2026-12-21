test_that("large integer seeds do not overflow set.seed", {
  ranked <- paste0("g", 1:200)
  sets <- list(A = ranked[1:12], B = ranked[5:25])
  big <- .Machine$integer.max - 3L # seed + m would overflow integer for m >= 4

  expect_no_error(
    ohg_enrichment_quiet(
      ranked, sets,
      n_perm = 200L, method = "permutation", seed = big
    )
  )
  # suppressWarnings: a tiny null can hit the permutation cap and emit the
  # legitimate "permutation cap" warning; this test only asserts the
  # large seed does not abort the run.
  expect_no_error(
    suppressWarnings(
      ohg_enrichment(
        ranked, sets,
        n_perm = 200L, method = "adaptive", n_perm_max = 2000L, seed = big
      )
    )
  )
})

test_that("a keyed seed near the integer ceiling is still reproducible", {
  ranked <- paste0("g", 1:200)
  sets <- list(A = ranked[1:12], B = ranked[5:25])
  big <- .Machine$integer.max - 3L

  r1 <- ohg_enrichment_quiet(ranked, sets, n_perm = 300L, method = "permutation", seed = big)
  r2 <- ohg_enrichment_quiet(ranked, sets, n_perm = 300L, method = "permutation", seed = big)
  expect_equal(r1$p_value, r2$p_value)
})

test_that("seed = NULL: calls differ, set.seed() reproduces, caller RNG advances once", {
  ranked <- paste0("g", 1:200)
  sets <- list(A = ranked[c(1:5, 120:126)], B = ranked[c(3, 40, 90, 150, 190)])
  run <- function(meth) {
    suppressWarnings(ohg_enrichment(ranked, sets,
      n_perm = 200L, method = meth, n_perm_max = 2000L, min_perm_nles = 100L
    ))
  }
  for (meth in c("permutation", "adaptive")) {
    set.seed(10)
    a <- run(meth)
    b <- run(meth)
    expect_false(identical(a$n_exceed, b$n_exceed), label = meth) # consecutive calls differ
    set.seed(10)
    a2 <- run(meth)
    expect_identical(a2$p_value, a$p_value, label = meth) # outer set.seed reproduces

    # the caller's stream moved by exactly one sample.int() draw, RNG kind unchanged
    set.seed(11)
    kind <- RNGkind()
    invisible(run(meth))
    after <- .Random.seed
    set.seed(11)
    invisible(sample.int(.Machine$integer.max, 1L))
    expect_identical(after, .Random.seed, label = meth)
    expect_identical(RNGkind(), kind, label = meth)
  }
})
