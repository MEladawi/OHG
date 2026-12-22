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

  res_pos <- compute_effect(le_obs, w, le_idx_b, 1, TRUE, 1000L)
  res_neg <- compute_effect(le_obs, -w, le_idx_b, 1, TRUE, 1000L) # sign ignored

  expect_equal(res_pos$E_obs, stats::median(w[le_obs]))
  expect_equal(res_pos$NLES, res_neg$NLES)
  expect_true(is.finite(res_pos$NLES))
})

test_that("NLES_signed = dir_sign * NLES", {
  N <- 100L
  m <- 8L
  le_idx_b <- make_null_le(N, m, 1500L)
  w <- runif(N, 0.1, 5)
  up <- compute_effect(1:6, w, le_idx_b, 1, TRUE, 1000L)
  dn <- compute_effect(1:6, w, le_idx_b, -1, TRUE, 1000L)
  expect_equal(up$NLES_signed, up$NLES)
  expect_equal(dn$NLES_signed, -dn$NLES)
})

test_that("NLES = NA with status no_weight when weight missing", {
  res <- compute_effect(1:6, NULL, list(), 1, TRUE, 1000L)
  expect_true(is.na(res$NLES))
  expect_true(is.na(res$E_obs))
  expect_identical(res$NLES_status, "no_weight")
})

test_that("constant weights give NLES = 1", {
  le_idx_b <- make_null_le(100L, 8L, 1500L)
  expect_no_warning(res <- compute_effect(1:6, rep(2, 100), le_idx_b, -1, TRUE, 1000L))
  expect_identical(res$NLES, 1)
  expect_identical(res$NLES_signed, -1)
  expect_identical(res$NLES_status, "ok")
})

test_that("NLES = E_obs / E_null", {
  N <- 100L
  m <- 8L
  le_idx_b <- make_null_le(N, m, 1500L)
  set.seed(3)
  w <- runif(N, 0.1, 5)
  E_b <- eb_from_leidx(le_idx_b, w, TRUE)
  for (le in list(1:6, c(2L, 9L, 40L), which(w < 0.5)[1:3])) {
    res <- compute_effect(le, w, le_idx_b, -1, TRUE, 1000L)
    E_obs <- stats::median(w[le])
    expect_identical(res$E_null, stats::median(E_b))
    expect_identical(res$NLES, E_obs / stats::median(E_b))
    expect_gte(res$NLES, 0)
    expect_lt(res$NLES_signed, 0) # down run: sign matches direction
  }
})

test_that("NLES is invariant to rescaling the weights", {
  le_idx_b <- make_null_le(100L, 8L, 1500L)
  set.seed(4)
  w <- runif(100, 0.1, 5)
  for (c0 in c(1e-10, 1e-6, 0.37, 1e12)) {
    a <- compute_effect(1:6, w, le_idx_b, 1, TRUE, 1000L)
    b <- compute_effect(1:6, c0 * w, le_idx_b, 1, TRUE, 1000L)
    expect_equal(b$NLES, a$NLES, tolerance = 1e-12)
  }
})

test_that("NLES = 1 when E_obs equals E_null", {
  summ <- .nles_null_summary(c(1, 2, 3, 4, 5), TRUE, 1L)
  res <- .nles_from_summary(1:3, c(3, 3, 3), 1, summ) # E_obs = 3 = median(E_b)
  expect_identical(res$NLES, 1)
})

test_that("E_obs = 0 with a valid null gives NLES = 0", {
  summ <- .nles_null_summary(c(1, 2, 3, 4, 5), TRUE, 1L)
  res <- .nles_from_summary(1:2, c(0, 0, 9), -1, summ)
  expect_identical(res$NLES, 0)
  expect_identical(res$NLES_status, "ok")
})

test_that("E_null = 0 gives NLES = NA with status zero_null", {
  N <- 100L
  le_idx_b <- make_null_le(N, 8L, 1500L)
  w <- c(rep(5, 10), rep(0, N - 10)) # random leading edges have median 0
  res <- compute_effect(1:6, w, le_idx_b, 1, TRUE, 1000L)
  expect_true(is.na(res$NLES))
  expect_identical(res$NLES_status, "zero_null")
  expect_equal(res$E_obs, 5)
})

test_that("non-finite weights: error at input, nonfinite status in compute_effect", {
  expect_error(
    ohg_enrichment(paste0("g", 1:20), list(S = paste0("g", 1:4)),
      weight = c(Inf, rep(1, 19)), min_set_size = 1L, n_perm = 50L, seed = 1
    ),
    "finite"
  )
  summ <- .nles_null_summary(c(1, 2, 3, 4, 5), TRUE, 1L)
  res <- .nles_from_summary(1:3, c(Inf, Inf, 1), 1, summ)
  expect_true(is.na(res$NLES))
  expect_identical(res$NLES_status, "nonfinite")
})

test_that("NLES = NA when B < min_perm_nles", {
  N <- 100L
  m <- 8L
  le_small <- make_null_le(N, m, 200L) # B too small
  w <- runif(N, 0.1, 5)
  r1 <- compute_effect(1:6, w, le_small, 1, TRUE, 1000L)
  expect_true(is.na(r1$NLES))
  expect_identical(r1$NLES_status, "insufficient_perm")
})

test_that("robust = FALSE gives the mean", {
  N <- 100L
  m <- 8L
  le_idx_b <- make_null_le(N, m, 1500L)
  w <- runif(N, 0.1, 5)
  le_obs <- 1:6
  res <- compute_effect(le_obs, w, le_idx_b, 1, FALSE, 1000L)
  expect_equal(res$E_obs, mean(w[le_obs]))
})

test_that("a run warns about the NLES gates once, naming groups and rows", {
  genes <- paste0("g", 1:120)
  sets <- list(
    A = genes[1:5], B = genes[c(2, 9, 40, 70, 90)], C = genes[c(1, 3, 50:57)],
    D = genes[c(4, 60:68)], E = genes[c(5, 20, 30, 40, 80, 100, 110, 115)]
  )
  w <- rep(c(3, 0, 0, 0), 30) # random leading edges mostly zero: E_null = 0
  warns <- capture_warnings(ohg_enrichment(genes, sets,
    weight = w, n_perm = 300L, min_perm_nles = 100L, seed = 1
  ))
  nles <- grep("skipped", warns, value = TRUE)
  expect_length(nles, 1L)
  expect_match(nles, "NLES skipped for [0-9]+ pathway row\\(s\\) in [0-9]+ set-size")
  expect_match(nles, "median leading-edge magnitude of the null draws is not positive")
})

test_that("all-zero weights get one accurate input warning and one NLES warning", {
  genes <- paste0("g", 1:80)
  sets <- list(A = genes[1:6], B = genes[c(3, 30:36)])
  warns <- capture_warnings(r <- ohg_enrichment(genes, sets,
    weight = rep(0, 80), n_perm = 300L,
    min_perm_nles = 100L, seed = 1, robust_nles = FALSE
  ))
  expect_true(any(grepl("`weight` is all zero; NLES will be NA", warns)))
  expect_false(any(grepl("NLES will be 1|>50%|unaffected", warns)))
  expect_length(grep("NLES skipped", warns), 1L)
  expect_true(any(grepl("the mean leading-edge magnitude", warns))) # not "median"
  expect_true(all(r$NLES_status == "zero_null"))
})

test_that("E_null is NA, not NaN, when no draw has a leading edge", {
  for (rob in c(TRUE, FALSE)) {
    summ <- .nles_null_summary(numeric(0), rob, 1L)
    expect_identical(summ$E_null, NA_real_)
    expect_identical(summ$status, "insufficient_perm")
  }
})

test_that("an overflowing ratio is nonfinite, not ok", {
  summ <- .nles_null_summary(c(1e-200, 2e-200, 3e-200, 4e-200), TRUE, 1L)
  res <- .nles_from_summary(1:3, rep(1e200, 3), 1, summ)
  expect_identical(res$NLES_status, "nonfinite")
  expect_true(is.na(res$NLES) && is.na(res$NLES_signed))
})

test_that("too few usable null draws gate NLES, never the p-value", {
  # Only draws with at least min_hits = 5 of the 10 genes in the top 100 of 400 have a
  # leading edge: 8% of them, so 500 draws leave about 38.
  N <- 400L
  genes <- paste0("g", seq_len(N))
  set.seed(31)
  w <- abs(rnorm(N))
  sets <- list(S = genes[c(2, 5, 9, 20, 60, 150, 200, 250, 300, 390)])
  run <- function(...) {
    ohg_enrichment(genes, sets, min_perm_nles = 100L, min_hits = 5L, seed = 2, ...)
  }
  expect_warning(g <- run(weight = w, n_perm = 500L), "as few as [0-9]+.*Raise `n_perm`")
  expect_identical(g$NLES_status, "insufficient_perm")
  # the null holds the usable draws among the n_perm made
  usable <- function(B) {
    restore_rng <- .save_rng()
    on.exit(restore_rng())
    assign(".Random.seed", .size_streams(2, 10L)[[1L]], envir = .GlobalEnv)
    ohg_permutation_null(N, 10L, B, L = 100L, X = 5L)$le_idx_b
  }
  expect_identical(g$n_perm_nles, sum(lengths(usable(500L)) > 0L))
  # raising n_perm is the remedy
  r <- run(weight = w, n_perm = 3000L)
  expect_identical(r$NLES_status, "ok")
  expect_identical(r$n_perm_nles, sum(lengths(usable(3000L)) > 0L))
  expect_identical(r$E_null, stats::median(eb_from_leidx(usable(3000L), w, TRUE)))
  # neither the weight nor the number of draws moves the p-value
  nw <- run(n_perm = 500L)
  for (x in list(g, r)) expect_identical(x$p_value, nw$p_value)
  expect_identical(nw$n_perm_nles, NA_integer_)
})

test_that("large finite weights do not overflow the magnitudes", {
  # two hits per leading edge: the midpoint of 1.5e9 and 1.5e9 as integers, and of
  # 1e308 and 1e308, is beyond the range of their sum
  edges <- list(overlap = c(2L, 2L), pos = c(1L, 2L, 1L, 3L), draw = c(1L, 1L, 2L, 2L))
  for (robust in c(TRUE, FALSE)) {
    for (big in list(1500000000L, 1.5e9, 1e308)) {
      w <- rep(big, 4)
      e <- expect_no_warning(.eb_from_draws(edges, w, robust))
      expect_equal(e, rep(as.double(big), 2))
      expect_identical(expect_no_warning(eb_from_leidx(list(1:2, c(1L, 3L)), w, robust)), e)
      res <- .nles_from_summary(1:2, w, 1, .nles_null_summary(e, robust, 1L))
      expect_equal(res$NLES, 1)
      expect_identical(res$NLES_status, "ok")
    }
  }
})

test_that("a non-finite null center is nonfinite, not zero", {
  summ <- .nles_null_summary(c(1, Inf, Inf), TRUE, 1L)
  expect_identical(summ$status, "nonfinite")
  expect_identical(.nles_from_summary(1:2, c(1, 2), 1, summ)$NLES_status, "nonfinite")
  expect_identical(.nles_null_summary(c(0, 0, 1), TRUE, 1L)$status, "zero_null")
})

test_that("the NLES warning counts the rows reported after collapse_both", {
  # Untied at the top, blocks of 30 at the bottom: from the bottom only the first block
  # end lies within L = 50, so fewer null draws there have a leading edge.
  g <- paste0("g", 1:200)
  rs <- c(seq(10, 1, length.out = 140), rep(-(1:2), each = 30))
  sets <- list(S = g[c(1:6, 171)])
  run <- function(collapse) {
    w <- character(0)
    r <- withCallingHandlers(
      ohg_enrichment(g, sets, rank_stat = rs, weight = abs(rs), direction = "both",
        collapse_both = collapse, n_perm = 1000L, min_perm_nles = 850L, seed = 1),
      warning = function(cnd) {
        w <<- c(w, conditionMessage(cnd))
        invokeRestart("muffleWarning")
      }
    )
    list(r = r, w = grep("NLES skipped", w, value = TRUE))
  }
  both <- run(FALSE)
  expect_identical(both$r$NLES_status[both$r$direction == "down"], "insufficient_perm")
  expect_identical(both$r$NLES_status[both$r$direction == "up"], "ok")
  expect_match(both$w, "NLES skipped for 1 pathway row\\(s\\) in 1 set-size")
  one <- run(TRUE)
  expect_identical(one$r$direction, "up")
  expect_length(one$w, 0L)
})

test_that("E_obs is a double for integer weights, as the empty schema says", {
  summ <- .nles_null_summary(c(1, 2, 3), TRUE, 1L)
  for (robust in c(TRUE, FALSE)) {
    summ$robust <- robust
    res <- .nles_from_summary(1:3, c(4L, 7L, 9L), 1, summ) # odd count: median 7L
    expect_identical(res$E_obs, if (robust) 7 else 20 / 3)
  }
  g <- paste0("g", 1:60)
  r <- ohg_enrichment_quiet(g, list(A = g[c(1:3, 30)], B = g[1:7]),
    rank_stat = 60:1, weight = 60:1, n_perm = 300L, min_perm_nles = 50L, seed = 1
  )
  expect_type(r$E_obs, "double")
  expect_identical(vapply(r, typeof, ""), vapply(.empty_result(), typeof, ""))
})

test_that("the center of the largest finite doubles is finite", {
  big <- rep(.Machine$double.xmax, 3)
  for (robust in c(TRUE, FALSE)) {
    expect_identical(.center(big, robust), .Machine$double.xmax)
    expect_identical(.center(c(big, 1e308), robust), if (robust) .Machine$double.xmax else
      mean(c(big, 1e308) / .Machine$double.xmax) * .Machine$double.xmax)
  }
  expect_true(is.finite(.center(c(big, 1e308), FALSE)))
})

test_that("the median averages the middle pair by halving their sum, on every platform", {
  set.seed(5)
  for (n in c(1:6, 51L, 52L)) {
    x <- abs(rnorm(n))
    s <- sort(x)
    expect_identical(.median(x), if (n %% 2L) s[(n + 1L) / 2L] else (s[n / 2L] + s[n / 2L + 1L]) / 2)
  }
  # stats::median() uses mean() for the pair, whose last bit depends on long double
  expect_identical(.center(c(3, 1, 2, 4), TRUE), 2.5)
  expect_identical(.median(numeric(0)), NA_real_)
  expect_identical(.median(rep(.Machine$double.xmax, 2)), .Machine$double.xmax)
})
