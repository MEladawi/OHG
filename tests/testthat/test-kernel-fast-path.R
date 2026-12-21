# Regression guard for the mHG kernels on hit positions, with and without ties.
# log-statistics are compared within a numeric tolerance: phyper() can differ by a
# few ulps across platforms and R versions. The discrete outputs -- overlaps and
# leading-edge indices -- must match exactly. The golden was regenerated when the
# kernel adopted the .log_le tie rule (deepest tolerance-tied minimum wins): before
# that, an exact `==` on mathematically equal tails let floating-point noise pick
# the cutoff, which changed 3 draws of the 250_5 group between platforms.
test_that("ohg_permutation_null matches the kernel golden", {
  golden <- readRDS(test_path("fixtures", "kernel_golden.rds"))
  got <- kernel_fixture()
  for (grp in c("tie_free", "tied")) {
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

test_that("the position kernels are identical to .mhg_core, tied and untied", {
  set.seed(11L)
  for (rep in seq_len(150L)) {
    N <- sample(c(12L, 60L, 400L), 1L)
    m <- sample.int(min(N, 150L), 1L)
    L <- sample(c(1L, N %/% 10L, N %/% 4L, N), 1L)
    X <- sample(1:4, 1L)
    # distinct ranks, a few ties, heavy ties, one single block
    n_val <- sample(c(Inf, N, 6, 1), 1L)
    b <- if (is.infinite(n_val)) {
      seq_len(N)
    } else {
      tie_boundaries(sort(sample.int(n_val, N, replace = TRUE), decreasing = TRUE))
    }
    be <- .block_ends(b, N)
    draws <- lapply(1:4, function(i) sample.int(N, m))
    ref <- lapply(draws, function(pos) .mhg_core(seq_len(N) %in% pos, m, N, b, L = L, X = X))
    got <- lapply(draws, function(pos) .mhg_core_pos(sort(pos), m, N, be, L = L, X = X))
    expect_identical(got, ref)
    hits <- lapply(draws, function(p) p[p <= L])
    all_at_once <- .mhg_draws(hits, m, N, be, L = L, X = X)
    log_stat <- vapply(ref, `[[`, numeric(1), "log_stat")
    le_idx <- lapply(ref, `[[`, "le_idx")
    expect_identical(all_at_once, list(
      log_stat = log_stat, overlap = vapply(ref, `[[`, integer(1), "overlap"),
      pos = as.integer(unlist(le_idx)), draw = rep(1:4, lengths(le_idx))
    ))
    # the magnitudes of all draws at once equal the definition, one draw at a time
    w <- rnorm(N) * sample(0:1, N, replace = TRUE)
    for (robust in c(TRUE, FALSE)) {
      expect_identical(
        .eb_from_draws(all_at_once, w, robust), .eb_from_leidx(le_idx, w, robust)
      )
    }
  }
  # no hits at all
  expect_identical(
    .mhg_core_pos(integer(0), 0L, 50L, L = 10L),
    .mhg_core(logical(50L), 0L, 50L, seq_len(50L), L = 10L)
  )
})

test_that(".critical_cutoffs finds the deepest eligible cutoff of each overlap", {
  s <- c(-1e-6, -0.7, -3, -30, -200)
  tail <- outer(1:12, 1:80, function(q, k) {
    stats::phyper(q - 1L, 12L, 288L, k, lower.tail = FALSE, log.p = TRUE)
  })
  ends <- c(3L, 4L, 20L, 77L) # the block after 77 crosses L = 80
  tail[outer(1:12, 1:80, ">")] <- Inf # q hits need at least q ranks
  deepest <- function(x) apply(tail <= .log_cut(x), 1L, function(ok) max(0L, which(ok)))
  for (X in c(1L, 4L)) {
    ref <- sapply(s, deepest)[X:12, ]
    got <- .critical_cutoffs(s, 12L, 300L, 80L, X)
    expect_equal(got, ref[seq_len(nrow(got)), ])
    # the rows left out reach every score at L already, or there are none
    if (nrow(got) < nrow(ref)) expect_true(all(got[nrow(got), ] == 80))
    tied <- .critical_cutoffs(s, 12L, 300L, 80L, X, ends)
    expect_equal(tied, apply(got, 2L, function(e) vapply(e, function(x) max(0L, ends[ends <= x]), 1L)))
  }
})

test_that("chunking leaves the stream unchanged", {
  tb <- tie_boundaries(rep(40:1, each = 5))
  for (b in list(seq_len(200L), tb)) {
    set.seed(5)
    ref <- ohg_permutation_null(200L, 12L, 90L, b, L = 50L)$log_stat_b
    end <- .Random.seed
    set.seed(5)
    got <- unlist(lapply(c(40L, 1L, 49L), function(n) {
      .mhg_draws(
        .null_hits(200L, 12L, n, 50L), 12L, 200L, .block_ends(b, 200L), L = 50L
      )$log_stat
    }))
    expect_identical(got, ref)
    expect_identical(.Random.seed, end)
  }
})
