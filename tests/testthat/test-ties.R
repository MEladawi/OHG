test_that("tie_boundaries gives every position for distinct ranks", {
  expect_identical(tie_boundaries(c(5, 4, 3, 2, 1)), 1:5)
  expect_identical(tie_boundaries(NULL, n = 4L), 1:4)
})

test_that("tie_boundaries collapses tie blocks to their last position", {
  # ranks: 5,5 | 4 | 3,3,3 | 1  -> boundaries at 2, 3, 6, 7
  expect_identical(tie_boundaries(c(5, 5, 4, 3, 3, 3, 1)), c(2L, 3L, 6L, 7L))
})

test_that("within-tie-block shuffles leave stat/cutoff/overlap unchanged", {
  set.seed(1)
  base_rank <- c(5, 5, 5, 4, 4, 3, 2, 2, 1, 1)
  ranked <- paste0("g", 1:10)
  T_eff <- c("g2", "g7", "g9")
  b0 <- tie_boundaries(base_rank)
  r0 <- ohg_statistic(ranked, T_eff, boundaries = b0)

  perm <- ranked
  for (block in list(1:3, 4:5, 6, 7:8, 9:10)) {
    perm[block] <- sample(ranked[block])
  }
  r1 <- ohg_statistic(perm, T_eff, boundaries = tie_boundaries(base_rank))

  expect_identical(r1$log_stat, r0$log_stat)
  expect_identical(r1$cutoff, r0$cutoff)
  expect_identical(r1$overlap, r0$overlap)
})

test_that("two hits in one tie block enter together", {
  ranked <- paste0("g", 1:6)
  # g1 and g2 share the first block, so no cutoff holds one of them alone
  r <- ohg_statistic(ranked, c("g1", "g2", "g5"), tie_boundaries(c(5, 5, 4, 3, 2, 1)))
  expect_identical(r$cutoff, 2L)
  expect_identical(r$overlap, 2L)
  r <- ohg_statistic(ranked, c("g1", "g5"), tie_boundaries(c(5, 5, 4, 3, 2, 1)))
  expect_identical(r$cutoff, 2L)
  expect_identical(r$overlap, 1L)
})
