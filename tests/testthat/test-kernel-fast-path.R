# Regression guard for the mHG kernel (no-ties fast path and tie-aware fallback).
# log-statistics are compared within a numeric tolerance: phyper() can differ by a
# few ulps across platforms and R versions. The discrete outputs -- overlaps and
# leading-edge indices -- must match exactly. The golden was regenerated when the
# kernel adopted the .log_le tie rule (deepest tolerance-tied minimum wins): before
# that, an exact `==` on mathematically equal tails let floating-point noise pick
# the cutoff, which changed 3 draws of the 250_5 group between platforms.
test_that("ohg_permutation_null matches the kernel golden", {
  golden <- readRDS(test_path("fixtures", "kernel_golden.rds"))
  got <- kernel_fixture()
  for (grp in c("tie_free", "tied")) { # fast path, tie-aware fallback
    expect_named(got[[grp]], names(golden[[grp]]))
    for (nm in names(golden[[grp]])) {
      a <- got[[grp]][[nm]]
      b <- golden[[grp]][[nm]]
      expect_equal(a$log_stat_b, b$log_stat_b, tolerance = 1e-12, label = paste(grp, nm))
      expect_identical(a$overlap_b, b$overlap_b, label = paste(grp, nm))
      expect_identical(a$le_idx_b, b$le_idx_b, label = paste(grp, nm))
    }
  }
})

test_that(".mhg_core_pos matches .mhg_core on random tie-free inputs (incl. X, edges)", {
  set.seed(11L)
  N <- 400L
  for (rep in seq_len(40L)) {
    m <- sample.int(150L, 1L)
    L <- sample(c(40L, 100L, N), 1L)
    X <- sample(1:4, 1L)
    pos <- sort(sample.int(N, m))
    is_hit <- logical(N)
    is_hit[pos] <- TRUE
    a <- .mhg_core(is_hit, m, N, seq_len(N), L = L, X = X)
    b <- .mhg_core_pos(pos, m, N, L = L, X = X)
    expect_identical(b, a)
  }
  # explicit edge: no hits in the top L -> log_stat 0, empty leading edge
  pos <- c(300L, 350L, 399L)
  is_hit <- logical(N); is_hit[pos] <- TRUE
  expect_identical(
    .mhg_core_pos(pos, 3L, N, L = 50L, X = 1L),
    .mhg_core(is_hit, 3L, N, seq_len(N), L = 50L, X = 1L)
  )
  # explicit edge: empty hit set
  expect_identical(
    .mhg_core_pos(integer(0), 0L, N, L = 100L, X = 1L),
    .mhg_core(logical(N), 0L, N, seq_len(N), L = 100L, X = 1L)
  )
})
