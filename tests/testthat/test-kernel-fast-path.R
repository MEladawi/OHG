# .mhg_draws(), which scores many sets at once, against .mhg_core(), the definition.

test_that(".mhg_draws is identical to .mhg_core, tied and untied", {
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
    hits <- lapply(draws, function(p) p[p <= L])
    all_at_once <- .mhg_draws(hits, m, N, be, L = L, X = X)
    log_stat <- vapply(ref, `[[`, numeric(1), "log_stat")
    le_idx <- lapply(ref, `[[`, "le_idx")
    expect_identical(all_at_once, list(
      log_stat = log_stat, cutoff = vapply(ref, `[[`, integer(1), "cutoff"),
      overlap = vapply(ref, `[[`, integer(1), "overlap"),
      pos = as.integer(unlist(le_idx)), draw = rep(1:4, lengths(le_idx))
    ))
    # the magnitudes of all draws at once equal the definition, one draw at a time
    w <- rnorm(N) * sample(0:1, N, replace = TRUE)
    for (robust in c(TRUE, FALSE)) {
      expect_identical(
        .eb_from_draws(all_at_once, w, robust), eb_from_leidx(le_idx, w, robust)
      )
    }
  }
  # no hits at all
  expect_identical(.mhg_draws(list(integer(0)), 3L, 50L, L = 10L), list(
    log_stat = 0, cutoff = NA_integer_, overlap = 0L, pos = integer(0), draw = integer(0)
  ))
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

test_that("chunking leaves the draws and their magnitudes unchanged", {
  be <- .block_ends(tie_boundaries(rep(40:1, each = 5)), 200L)
  w <- stats::rexp(200)
  draw <- function(chunks) {
    set.seed(5)
    counts <- .null_counts(200L, 12L, 90L, 50L)
    unlist(lapply(split(counts, chunks), function(k) {
      .eb_from_draws(.mhg_draws(.null_hits(k, 50L), 12L, 200L, be, L = 50L), w, TRUE)
    }), use.names = FALSE)
  }
  expect_identical(draw(rep(1:3, c(40, 1, 49))), draw(rep(1L, 90)))
})

test_that(".mhg_draws accepts no sets, or sets without a hit", {
  empty <- list(log_stat = numeric(0), cutoff = integer(0), overlap = integer(0),
    pos = integer(0), draw = integer(0))
  expect_identical(.mhg_draws(list(), 3L, 50L, L = 10L), empty)
  expect_identical(.mhg_draws(list(integer(0), integer(0)), 3L, 50L, L = 10L)$overlap, c(0L, 0L))
})
