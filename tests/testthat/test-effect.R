make_null_le <- function(N, m, B, seed = 1) {
  set.seed(seed)
  ohg_permutation_null(N, m, B, boundaries = seq_len(N))$le_idx_b
}

test_that("NLES uses abs(weight) and one code path for any magnitude", {
  N <- 100L
  m <- 8L
  B <- 1500L
  le_idx_b <- make_null_le(N, m, B)
  w <- runif(N, 0.1, 5)
  le_obs <- 1:6

  res_pos <- compute_effect(le_obs, w, le_idx_b, 1, TRUE, 1000L, 10L)
  res_neg <- compute_effect(le_obs, -w, le_idx_b, 1, TRUE, 1000L, 10L) # sign ignored

  expect_equal(res_pos$E_obs, stats::median(w[le_obs]))
  expect_equal(res_pos$NLES, res_neg$NLES)
  expect_true(is.finite(res_pos$NLES))
})

test_that("NLES_signed = dir_sign * NLES", {
  N <- 100L
  m <- 8L
  le_idx_b <- make_null_le(N, m, 1500L)
  w <- runif(N, 0.1, 5)
  up <- compute_effect(1:6, w, le_idx_b, 1, TRUE, 1000L, 10L)
  dn <- compute_effect(1:6, w, le_idx_b, -1, TRUE, 1000L, 10L)
  expect_equal(up$NLES_signed, up$NLES)
  expect_equal(dn$NLES_signed, -dn$NLES)
})

test_that("NLES = NA with status no_weight when weight missing", {
  res <- compute_effect(1:6, NULL, list(), 1, TRUE, 1000L, 10L)
  expect_true(is.na(res$NLES))
  expect_true(is.na(res$NLES_z))
  expect_true(is.na(res$E_obs))
  expect_identical(res$NLES_status, "no_weight")
})

test_that("constant weights: NLES = 1, NLES_z NA with a NLES_z-only warning", {
  N <- 100L
  m <- 8L
  le_idx_b <- make_null_le(N, m, 1500L)
  w <- rep(2, N) # E_null > 0 but MAD = 0
  expect_warning(
    res <- compute_effect(1:6, w, le_idx_b, -1, TRUE, 1000L, 10L),
    "NLES_z skipped for this null: the permutation null has near-zero spread"
  )
  expect_identical(res$NLES, 1)
  expect_identical(res$NLES_signed, -1)
  expect_true(is.na(res$NLES_z))
  expect_identical(res$NLES_status, "ok")
})

test_that("NLES = E_obs / E_null; NLES_z keeps the former robust z-score", {
  N <- 100L
  m <- 8L
  le_idx_b <- make_null_le(N, m, 1500L)
  set.seed(3)
  w <- runif(N, 0.1, 5)
  E_b <- .eb_from_leidx(le_idx_b, w, TRUE)
  for (le in list(1:6, c(2L, 9L, 40L), which(w < 0.5)[1:3])) {
    res <- compute_effect(le, w, le_idx_b, -1, TRUE, 1000L, 10L)
    E_obs <- stats::median(w[le])
    expect_identical(res$E_null, stats::median(E_b))
    expect_identical(res$NLES, E_obs / stats::median(E_b))
    expect_identical(res$NLES_z, (E_obs - stats::median(E_b)) / stats::mad(E_b))
    expect_gte(res$NLES, 0)
    expect_identical(res$NLES < 1, res$NLES_z < 0)
    expect_lt(res$NLES_signed, 0) # down run: sign matches direction
  }
})

test_that("NLES is invariant to rescaling the weights", {
  le_idx_b <- make_null_le(100L, 8L, 1500L)
  set.seed(4)
  w <- runif(100, 0.1, 5)
  for (c0 in c(1e-6, 0.37, 1e6)) {
    a <- compute_effect(1:6, w, le_idx_b, 1, TRUE, 1000L, 10L)
    b <- compute_effect(1:6, c0 * w, le_idx_b, 1, TRUE, 1000L, 10L)
    expect_equal(b$NLES, a$NLES, tolerance = 1e-12)
    expect_equal(b$NLES_z, a$NLES_z, tolerance = 1e-12)
  }
})

test_that("NLES = 1 when E_obs equals E_null", {
  summ <- .nles_summary_from_Eb(c(1, 2, 3, 4, 5), TRUE, 1L, 1L)
  res <- .nles_from_summary(1:3, c(3, 3, 3), 1, summ) # E_obs = 3 = median(E_b)
  expect_identical(res$NLES, 1)
  expect_identical(res$NLES_z, 0)
})

test_that("E_obs = 0 with a valid null gives NLES = 0", {
  summ <- .nles_summary_from_Eb(c(1, 2, 3, 4, 5), TRUE, 1L, 1L)
  res <- .nles_from_summary(1:2, c(0, 0, 9), -1, summ)
  expect_identical(res$NLES, 0)
  expect_identical(res$NLES_status, "ok")
})

test_that("E_null = 0 gives NLES = NA with status zero_null_median", {
  N <- 100L
  le_idx_b <- make_null_le(N, 8L, 1500L)
  w <- c(rep(5, 10), rep(0, N - 10)) # random leading edges have median 0
  warns <- capture_warnings(res <- compute_effect(1:6, w, le_idx_b, 1, TRUE, 1000L, 10L))
  expect_true(any(grepl("median leading-edge magnitude is not positive", warns)))
  expect_true(is.na(res$NLES))
  expect_identical(res$NLES_status, "zero_null_median")
  expect_equal(res$E_obs, 5)
})

test_that("non-finite weights: error at input, nonfinite status in compute_effect", {
  expect_error(
    ohg_enrichment(paste0("g", 1:20), list(S = paste0("g", 1:4)),
      weight = c(Inf, rep(1, 19)), min_set_size = 1L, n_perm = 50L, seed = 1
    ),
    "finite"
  )
  summ <- .nles_summary_from_Eb(c(1, 2, 3, 4, 5), TRUE, 1L, 1L)
  res <- .nles_from_summary(1:3, c(Inf, Inf, 1), 1, summ)
  expect_true(is.na(res$NLES))
  expect_true(is.na(res$NLES_z))
  expect_identical(res$NLES_status, "nonfinite")
})

test_that("NLES = NA when B < min_perm_nles", {
  N <- 100L
  m <- 8L
  le_small <- make_null_le(N, m, 200L) # B too small
  w <- runif(N, 0.1, 5)
  expect_warning(
    r1 <- compute_effect(1:6, w, le_small, 1, TRUE, 1000L, 10L),
    "NLES and NLES_z skipped"
  )
  expect_true(is.na(r1$NLES))
  expect_true(is.na(r1$NLES_z))
  expect_identical(r1$NLES_status, "insufficient_perm")
})

test_that("mean/SD path available behind robust = FALSE", {
  N <- 100L
  m <- 8L
  le_idx_b <- make_null_le(N, m, 1500L)
  w <- runif(N, 0.1, 5)
  le_obs <- 1:6
  res <- compute_effect(le_obs, w, le_idx_b, 1, FALSE, 1000L, 10L)
  expect_equal(res$E_obs, mean(w[le_obs]))
})

test_that("split null-summary + per-pathway helpers reproduce compute_effect", {
  # The hot path hoists the null-side summary (computed once per set size) out of
  # the per-pathway loop. The split must be numerically identical to the
  # single-shot compute_effect for every gating outcome.
  N <- 100L
  m <- 8L
  B <- 1500L
  le_idx_b <- make_null_le(N, m, B)
  le_obs <- 1:6

  # (a) ordinary case: finite NLES
  w <- runif(N, 0.1, 5)
  ce <- compute_effect(le_obs, w, le_idx_b, -1, TRUE, 1000L, 10L)
  summ <- .nles_null_summary(le_idx_b, w, TRUE, 1000L, 10L)
  sp <- .nles_from_summary(le_obs, w, -1, summ)
  expect_equal(sp$E_obs, ce$E_obs)
  expect_equal(sp$NLES, ce$NLES)
  expect_equal(sp$NLES_signed, ce$NLES_signed)
  expect_equal(sp$NLES_z, ce$NLES_z)

  # (b) gated case: null median 0 => NA NLES but real E_obs
  wc <- c(rep(5, 10), rep(0, N - 10))
  ce2 <- suppressWarnings(compute_effect(le_obs, wc, le_idx_b, 1, TRUE, 1000L, 10L))
  summ2 <- suppressWarnings(.nles_null_summary(le_idx_b, wc, TRUE, 1000L, 10L))
  sp2 <- .nles_from_summary(le_obs, wc, 1, summ2)
  expect_equal(sp2$E_obs, ce2$E_obs)
  expect_true(is.na(sp2$NLES))

  # (c) the null summary warns once per gate (not per pathway)
  warns <- capture_warnings(.nles_null_summary(le_idx_b, wc, TRUE, 1000L, 10L))
  expect_identical(sum(grepl("median leading-edge magnitude is not positive", warns)), 1L)
})

test_that(".eb_from_leidx is the single E_b definition and abs's signed weights", {
  set.seed(7)
  null <- ohg_permutation_null(N = 120L, m = 8L, B = 200L)
  w_signed <- rnorm(120)
  # E_b computed via the helper ...
  eb_helper <- .eb_from_leidx(null$le_idx_b, w_signed, robust = TRUE)
  # ... must equal the explicit abs+median formula it replaces.
  center <- stats::median
  eb_manual <- vapply(null$le_idx_b, function(idx) center(abs(w_signed)[idx]), numeric(1))
  expect_identical(eb_helper, eb_manual)
})

test_that("NLES and NLES_z do not depend on the scale of weight", {
  N <- 100L
  m <- 8L
  le_idx_b <- make_null_le(N, m, 1500L)
  set.seed(11)
  w <- rexp(N)
  ref <- compute_effect(1:6, w, le_idx_b, 1, TRUE, 1000L, 10L)
  for (k in c(1e-9, 1e-300 * 1e290, 1e12)) {
    res <- compute_effect(1:6, w * k, le_idx_b, 1, TRUE, 1000L, 10L)
    expect_equal(res$NLES, ref$NLES, tolerance = 1e-12)
    expect_equal(res$NLES_z, ref$NLES_z, tolerance = 1e-12)
    expect_false(is.na(res$NLES_z))
  }
})

test_that("a run warns about the NLES gates once, naming groups and rows", {
  genes <- paste0("g", 1:120)
  sets <- list(
    A = genes[1:5], B = genes[c(2, 9, 40, 70, 90)], C = genes[c(1, 3, 50:57)],
    D = genes[c(4, 60:68)], E = genes[c(5, 20, 30, 40, 80, 100, 110, 115)]
  )
  w <- rep(c(3, 0, 0, 0), 30) # random leading edges mostly zero: E_null = 0
  for (meth in c("permutation", "adaptive")) {
    warns <- capture_warnings(ohg_enrichment(genes, sets,
      weight = w, method = meth, n_perm = 300L, min_perm_nles = 100L,
      n_perm_max = 3000L, seed = 1
    ))
    nles <- grep("skipped", warns, value = TRUE)
    expect_length(nles, 1L)
    expect_match(nles, "NLES skipped for [0-9]+ pathway row\\(s\\) in [0-9]+ set-size")
    expect_match(nles, "median leading-edge magnitude is not positive")
  }
})

test_that("all-zero weights get one accurate input warning and one NLES warning", {
  genes <- paste0("g", 1:80)
  sets <- list(A = genes[1:6], B = genes[c(3, 30:36)])
  warns <- capture_warnings(r <- ohg_enrichment(genes, sets,
    weight = rep(0, 80), method = "permutation", n_perm = 300L,
    min_perm_nles = 100L, seed = 1, robust_nles = FALSE
  ))
  expect_true(any(grepl("`weight` is all zero; NLES and NLES_z will be NA", warns)))
  expect_false(any(grepl("NLES will be 1|>50%|unaffected", warns)))
  expect_length(grep("NLES skipped", warns), 1L)
  expect_true(any(grepl("null's mean leading-edge magnitude", warns))) # not "median"
  expect_true(all(r$NLES_status == "zero_null_median"))
})

test_that("E_null is NA, not NaN, when no draw has a leading edge", {
  for (rob in c(TRUE, FALSE)) {
    summ <- suppressWarnings(.nles_summary_from_Eb(numeric(0), rob, 1L, 1L))
    expect_identical(summ$E_null, NA_real_)
    expect_identical(summ$status, "insufficient_perm")
  }
})

test_that("an overflowing ratio is nonfinite, not ok", {
  summ <- .nles_summary_from_Eb(c(1e-200, 2e-200, 3e-200, 4e-200), TRUE, 1L, 1L)
  res <- .nles_from_summary(1:3, rep(1e200, 3), 1, summ)
  expect_identical(res$NLES_status, "nonfinite")
  expect_true(is.na(res$NLES) && is.na(res$NLES_signed) && is.na(res$NLES_z))
})

test_that("the baseline is sized so that enough null draws have a leading edge", {
  N <- 400L
  genes <- paste0("g", seq_len(N))
  set.seed(31)
  w <- abs(rnorm(N))
  sets <- list(S = genes[c(2, 5, 9, 20, 60, 150, 200, 250, 300, 390)])
  run <- function(...) {
    suppressWarnings(ohg_enrichment(genes, sets,
      weight = w, n_perm = 500L, min_perm_nles = 500L, min_hits = 5L, seed = 2, ...
    ))
  }
  rate <- stats::phyper(4, 10, N - 10, 100, lower.tail = FALSE) # P(>= 5 of 10 in top 100)
  expect_lt(500 * rate, 60) # the plain baseline would leave NLES unreported
  r <- run()
  expect_identical(r$NLES_status, "ok")
  expect_gte(r$n_perm_nles, 500L)
  # every draw of the first round, and nothing later, is in the null
  need <- .nles_draws_needed(500L, 10L, N, 100L, 5L, seq_len(N))
  set.seed(.keyed_seed(2, 10), kind = "L'Ecuyer-CMRG")
  nb <- ohg_permutation_null(N, 10L, need, L = 100L, X = 5L)
  RNGkind("default")
  expect_identical(r$n_perm_nles, sum(lengths(nb$le_idx_b) > 0L))
  expect_identical(r$E_null, stats::median(.eb_from_leidx(nb$le_idx_b, w, TRUE)))
  # sizing changes the number of draws, never the p-value
  nw <- suppressWarnings(ohg_enrichment(genes, sets,
    n_perm = 500L, min_perm_nles = 500L, min_hits = 5L, seed = 2
  ))
  expect_identical(nw$p_value, r$p_value)
  expect_identical(nw$L_hit, r$L_hit)
  expect_identical(nw$n_perm_nles, NA_integer_)
  # no room under the cap: gated, and the warning names the argument that helps
  expect_warning(
    g <- ohg_enrichment(genes, sets,
      weight = w, n_perm = 500L, min_perm_nles = 500L, min_hits = 5L, seed = 2,
      n_perm_max = 2000L
    ), "Increase `n_perm_max`"
  )
  expect_identical(g$NLES_status, "insufficient_perm")
  expect_lt(g$n_perm_nles, 500L)
})

test_that(".nles_draws_needed counts from the deepest reachable boundary", {
  # distinct ranks: k = L; a tie block crossing L moves k up to the last boundary
  need <- function(b, L) .nles_draws_needed(100L, 5L, 50L, L, 1L, b)
  expect_identical(need(seq_len(50), 10), need(c(1:10, 50), 12))
  expect_gt(need(c(4L, 50L), 10), need(seq_len(50), 10))
  expect_identical(need(50L, 10), Inf) # one block: no eligible cutoff at all
  expect_identical(need(50L, 50), 100) # every draw is usable
})
