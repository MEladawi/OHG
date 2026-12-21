test_that("ohg_shrink_lfc shrinks from (LFC, SE) only", {
  skip_if_not_installed("ashr")
  set.seed(1)
  lfc <- c(3, 0.1, -2, 0.05, 5)
  se <- c(0.2, 2.0, 0.3, 3.0, 0.1)
  out <- ohg_shrink_lfc(lfc, se)
  expect_length(out, length(lfc))
  expect_true(all(is.finite(out)))
  # The high-SE estimate shrinks proportionally more than the low-SE estimate.
  expect_lt(abs(out[2]) / abs(lfc[2]), abs(out[1]) / abs(lfc[1]))
})

test_that("clean error when ashr is absent", {
  if (requireNamespace("ashr", quietly = TRUE)) {
    skip("ashr installed")
  }
  expect_error(ohg_shrink_lfc(c(1, 2), c(1, 1)), "ashr")
})

test_that("length-mismatch errors", {
  expect_error(ohg_shrink_lfc(c(1, 2, 3), c(1, 1)), "same length")
})

test_that("non-finite and negative se are rejected", {
  expect_error(ohg_shrink_lfc(c(1, NA), c(1, 1)), "finite")
  expect_error(ohg_shrink_lfc(c(1, 2), c(1, Inf)), "finite")
  expect_error(ohg_shrink_lfc(c(1, 2), c(1, -0.5)), "positive")
  expect_error(ohg_shrink_lfc(c(1, 2), c(1, 0)), "positive")
})

test_that("contradictory names are an error, never a silent misalignment", {
  y <- c(A = 3, B = 0.1, C = -2)
  se <- c(A = 0.2, B = 2, C = 0.3)
  # checked before ashr is needed
  expect_error(ohg_shrink_lfc(y, se[c(2, 1, 3)]), "`se` is named, and 2 name")
  one_col <- function(x) matrix(x, dimnames = list(names(x), NULL))
  expect_error(ohg_shrink_lfc(one_col(y), one_col(rev(se))), "`se` is named")
})

test_that("an empty input is an error", {
  expect_error(ohg_shrink_lfc(numeric(0), numeric(0)), "empty")
})

test_that("the names of lfc are kept", {
  skip_if_not_installed("ashr")
  y <- c(A = 3, B = 0.1, C = -2)
  se <- c(A = 0.2, B = 2, C = 0.3)
  ref <- ohg_shrink_lfc(unname(y), unname(se))
  expect_null(names(ref))
  expect_identical(ohg_shrink_lfc(y, se), stats::setNames(ref, names(y)))
  expect_identical(ohg_shrink_lfc(y, unname(se)), stats::setNames(ref, names(y)))
  # names of se that are not names of lfc carry no information
  expect_identical(
    ohg_shrink_lfc(y, stats::setNames(se, paste0("p", 1:3))), stats::setNames(ref, names(y))
  )
})
