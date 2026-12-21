# Adaptive (Besag-Clifford 1991 sequential Monte-Carlo) p-values.

test_that("Besag-Clifford estimator: h/L when resolved, (c+1)/(B_max+1) when capped", {
  # exceedance = log_stat_b <= obs (smaller log = more enriched); obs = 0 here.
  stream <- c(1, -1, 1, -1, -1, 1, 1, 1) # <= 0 at draws 2, 4, 5 -> cumsum hits 2 at draw 4
  r <- .bc_finalize(stream, obs = 0, h = 2L, b_max = 100L)
  expect_false(r$resolution_limited)
  expect_equal(r$p_hat, 2 / 4) # 2nd exceedance lands at draw 4
  expect_equal(r$n_exceed, 3L)

  # only 3 exceedances but h = 5 -> capped at (c + 1)/(B_max + 1)
  r2 <- .bc_finalize(stream, obs = 0, h = 5L, b_max = 100L)
  expect_true(r2$resolution_limited)
  expect_equal(r2$n_exceed, 3L)
  expect_equal(r2$p_hat, (3 + 1) / (100 + 1))
})

test_that("the engine inlines the same Besag-Clifford finalize as .bc_finalize", {
  # finalize_group() computes resolved p = target_hits / L_hit and capped
  # p = (c + 1)/(b_max + 1) inline rather than calling .bc_finalize. Lock that the
  # two agree on the same stream so the estimator cannot silently fork in two.
  obs <- 0
  set.seed(7)
  stream <- rnorm(500) # exceedance = stream <= obs; ~50% here, so h is reached
  h <- 10L
  b_max <- 1000L
  ref <- .bc_finalize(stream, obs, h, b_max)
  L_hit <- which(cumsum(stream <= obs) >= h)[1L]
  inline_p <- if (!is.na(L_hit)) h / L_hit else (sum(stream <= obs) + 1) / (b_max + 1)
  expect_false(ref$resolution_limited)
  expect_equal(inline_p, ref$p_hat) # resolved: h / L

  # Capped: no draw <= obs, so h is never reached -> (c + 1)/(b_max + 1).
  capped <- rep(1, 50)
  ref2 <- .bc_finalize(capped, obs, h = 5L, b_max = length(capped))
  inline_p2 <- (sum(capped <= obs) + 1) / (length(capped) + 1)
  expect_true(ref2$resolution_limited)
  expect_equal(inline_p2, ref2$p_hat)
})

test_that("adaptive removes the 1/(B0+1) floor for a strong pathway", {
  ranked <- paste0("g", 1:400)
  fillers <- setNames(
    lapply(seq_len(50), function(i) ranked[sample.int(400, 15)]),
    paste0("F", seq_len(50))
  )
  sets <- c(list(STRONG = ranked[1:15]), fillers) # STRONG = exact top block

  fixed <- ohg_enrichment_quiet(ranked, sets, n_perm = 2000L, method = "permutation", seed = 1)
  adap <- suppressWarnings(ohg_enrichment(ranked, sets,
    n_perm = 2000L, method = "adaptive",
    target_hits = 10L, n_perm_max = 20000L, seed = 1
  ))
  pf <- fixed$p_value[fixed$pathway == "STRONG"]
  pa <- adap$p_value[adap$pathway == "STRONG"]
  expect_lt(pa, pf) # adaptive resolves below the fixed-B value
  expect_lt(pa, 1 / (2000 + 1)) # ... and below the fixed-B floor itself
})

test_that("adaptive spends draws only where needed (per m-group)", {
  ranked <- paste0("g", 1:400)
  # different sizes => different m-groups: STRONG (m=15, top block) expands;
  # NULLBIG (m=40, spread across the whole list => not enriched) does not.
  sets <- list(
    STRONG = ranked[1:15],
    NULLBIG = ranked[round(seq(2, 399, length.out = 40))]
  )
  res <- suppressWarnings(ohg_enrichment(ranked, sets,
    n_perm = 1000L, method = "adaptive",
    target_hits = 10L, n_perm_max = 20000L, seed = 1
  ))
  expect_equal(res$n_perm_used[res$pathway == "NULLBIG"], 1000L) # finalized at B0
  expect_gt(res$n_perm_used[res$pathway == "STRONG"], 1000L) # expanded
})

test_that("same-m pathways share one draw sequence (one n_perm_used)", {
  ranked <- paste0("g", 1:400)
  sets <- list(STRONG = ranked[1:15], MILD = ranked[c(1:5, 200:209)]) # both m = 15
  res <- suppressWarnings(ohg_enrichment(ranked, sets,
    n_perm = 1000L, method = "adaptive",
    target_hits = 10L, n_perm_max = 50000L, seed = 1
  ))
  expect_equal(
    res$n_perm_used[res$pathway == "STRONG"],
    res$n_perm_used[res$pathway == "MILD"]
  )
})

test_that("capped pathway is flagged resolution_limited and warns near significance", {
  ranked <- paste0("g", 1:400)
  fillers <- setNames(
    lapply(seq_len(30), function(i) ranked[sample.int(400, 15)]),
    paste0("F", seq_len(30))
  )
  sets <- c(list(STRONG = ranked[1:15]), fillers)
  expect_warning(
    res <- ohg_enrichment(ranked, sets,
      n_perm = 500L, method = "adaptive", target_hits = 10L,
      n_perm_max = 2000L, seed = 1
    ),
    "permutation cap"
  )
  expect_true(res$resolution_limited[res$pathway == "STRONG"])
})

test_that("CALIBRATION: adaptive p_hat ~ uniform under a random ranking", {
  set.seed(11)
  ranked <- paste0("g", 1:200)
  rs <- sort(rnorm(200), decreasing = TRUE) # random sets vs any ranking => H0
  sets <- setNames(
    lapply(seq_len(80), function(i) ranked[sample.int(200, 15)]),
    paste0("S", seq_len(80))
  )
  res <- ohg_enrichment(ranked, sets,
    rank_stat = rs, method = "adaptive", n_perm = 500L,
    target_hits = 10L, n_perm_max = 3000L, seed = 1
  )
  # The correct H0 invariant for a sequential Monte-Carlo p-value is VALIDITY
  # (level control), not exact uniformity: the mHG statistic is discrete on a
  # small list and Besag-Clifford is mildly conservative, so the right check is
  # that the p-values are not anti-conservative and are roughly centred.
  expect_lte(mean(res$p_value <= 0.05), 0.10) # ~alpha (with Monte-Carlo slack)
  expect_lte(mean(res$p_value <= 0.10), 0.17)
  expect_lte(mean(res$p_value <= 0.20), 0.28)
  expect_gt(mean(res$p_value), 0.45)
  expect_lt(mean(res$p_value), 0.62)
})

test_that("adaptive is reproducible across worker counts", {
  skip_if_not_installed("furrr")
  skip_if_not_installed("future")
  ranked <- paste0("g", 1:300)
  sets <- list(A = ranked[1:15], B = ranked[c(1:8, 200:206)], C = ranked[50:69])
  r1 <- suppressWarnings(ohg_enrichment(ranked, sets,
    method = "adaptive", n_perm = 800L,
    n_perm_max = 8000L, seed = 3, n_cores = 1L
  ))
  r2 <- suppressWarnings(ohg_enrichment(ranked, sets,
    method = "adaptive", n_perm = 800L,
    n_perm_max = 8000L, seed = 3, n_cores = 2L
  ))
  expect_equal(r1$p_value[order(r1$pathway)], r2$p_value[order(r2$pathway)])
  expect_equal(r1$n_perm_used[order(r1$pathway)], r2$n_perm_used[order(r2$pathway)])
})

test_that("adaptive rejects a cap below the baseline B0 (no p-value > 1)", {
  ranked <- paste0("g", 1:200)
  sets <- list(A = ranked[1:12], B = ranked[c(2:9, 100, 150)])
  # n_perm_max below B0 = max(n_perm, min_perm_nles) would otherwise draw past the
  # cap and finalize (c + 1)/(b_max + 1) with c counted over more than b_max draws,
  # producing p-values above 1. The contradiction must fail loudly instead.
  expect_error(
    ohg_enrichment(ranked, sets,
      method = "adaptive", n_perm = 2000L, n_perm_max = 200L, seed = 1
    ),
    "n_perm_max"
  )
  # min_perm_nles alone can push B0 above the cap even when n_perm <= cap.
  expect_error(
    ohg_enrichment(ranked, sets,
      method = "adaptive", n_perm = 200L, min_perm_nles = 1000L,
      n_perm_max = 500L, seed = 1
    ),
    "n_perm_max"
  )
  # A cap equal to B0 is the boundary case and must be allowed, p-values in [0, 1].
  res <- suppressWarnings(ohg_enrichment(ranked, sets,
    method = "adaptive", n_perm = 500L, min_perm_nles = 500L,
    n_perm_max = 500L, seed = 1
  ))
  expect_true(all(res$p_value >= 0 & res$p_value <= 1))
  expect_true(all(res$n_perm_used <= 500L))
})

test_that("method 'permutation' reproduces the fixed-B p-value exactly", {
  ranked <- paste0("g", 1:250)
  sets <- list(A = ranked[1:12], B = ranked[c(2:9, 100, 150)])
  off <- suppressWarnings(
    ohg_enrichment(ranked, sets, method = "permutation", n_perm = 600L, seed = 99)
  )
  expect_true(all(off$n_perm_used == 600L))
  expect_equal(off$p_value, (1 + off$n_exceed) / (1 + 600L))
})

test_that("method 'permutation' flags rows with fewer than target_hits exceedances", {
  ranked <- paste0("g", 1:250)
  set.seed(2)
  sets <- list(A = ranked[1:12], R = sample(ranked, 12))
  expect_warning(
    off <- ohg_enrichment(ranked, sets,
      method = "permutation", n_perm = 100L, seed = 99, direction = "up"
    ),
    "fewer than target_hits = 10 exceedances among n_perm = 100"
  )
  expect_identical(off$resolution_limited, off$n_exceed < 10L)
  a <- off[off$pathway == "A", ]
  expect_true(a$resolution_limited)
  expect_identical(a$p_value, 1 / 101)
  expect_false(off$resolution_limited[off$pathway == "R"])
  off5 <- suppressWarnings(ohg_enrichment(ranked, sets,
    method = "permutation", n_perm = 100L, seed = 99, direction = "up",
    target_hits = 1L
  ))
  expect_identical(off5$resolution_limited, off5$n_exceed < 1L)
})

test_that("a tiny alpha does not overflow the default permutation cap", {
  set.seed(4)
  ranked <- paste0("g", 1:200)
  sets <- list(R = sample(ranked, 10)) # random: resolves at the baseline
  res <- ohg_enrichment_quiet(ranked, sets,
    alpha = 1e-10, n_perm = 500L, min_perm_nles = 100L, seed = 1
  )
  expect_true(is.finite(res$p_value))
  expect_error(
    ohg_enrichment(ranked, sets, n_perm = 3e9, seed = 1),
    "single integer"
  )
})

test_that("the default cap never sits below a large baseline", {
  set.seed(5)
  ranked <- paste0("g", 1:60)
  sets <- list(R = sample(ranked, 5))
  res <- ohg_enrichment_quiet(ranked, sets,
    n_perm = 100001L, min_perm_nles = 100L, max_cutoff_frac = 1, seed = 1
  )
  expect_true(all(res$n_perm_used >= 100001L))
})

test_that("orientations sharing their null draws give byte-identical rows", {
  # On an untied ranking the up and down groups of one set size open the same
  # keyed stream and draw the same blocks, so a "both" run draws each block once
  # and scores it for both. Separate up and down runs draw per orientation; every
  # column but the family-dependent ones must match them exactly.
  set.seed(8)
  N <- 300L
  genes <- paste0("g", seq_len(N))
  rs <- rnorm(N)
  w <- abs(rnorm(N))
  top <- genes[order(rs, decreasing = TRUE)]
  sets <- list(
    UP = top[c(1:4, 30:37)], DN = top[c(N - 0:5, 100:105)],
    MIX = c(top[1:3], top[N - 0:2], sample(genes, 6)), R = sample(genes, 12),
    R15 = sample(genes, 15)
  )
  run <- function(direction, n_cores = 1L) {
    ohg_enrichment_quiet(genes, sets,
      rank_stat = rs, weight = w, direction = direction,
      n_perm = 200L, min_perm_nles = 100L, n_perm_max = 20000L,
      seed = 5, n_cores = n_cores
    )
  }
  both <- run("both")
  sep <- rbind(run("up"), run("down"))
  key <- function(x) order(x$pathway, x$direction)
  cols <- setdiff(names(both), c("p_adjust", "decision_stable"))
  expect_identical(both[key(both), cols], sep[key(sep), cols])
  expect_true(any(both$n_perm_used > 200L)) # later rounds were shared too
  skip_if_not_installed("furrr")
  skip_if_not_installed("future")
  expect_identical(run("both", n_cores = 2L), both)
})

test_that("the cap warning is limited to unstable calls and its advice is sane", {
  g <- paste0("g", 1:100)
  s <- list(one = g[c(4, 9, 60)])
  run <- function(...) {
    ohg_enrichment(g, s, n_perm_max = 1000L, n_perm = 1000L, min_perm_nles = 100L,
      seed = 1, ...
    )
  }
  cap_msg <- function(...) {
    grep("hit the permutation cap", capture_warnings(run(...)), value = TRUE)
  }
  # target_hits out of reach: capped, with the count of exceedances in 1000 draws
  r <- suppressWarnings(run(target_hits = .Machine$integer.max))
  expect_true(r$resolution_limited)
  n_exc <- r$n_exceed
  expect_gt(n_exc, 20L)
  # alpha at the estimate: the call is open, and the advice does not overflow
  msg <- cap_msg(target_hits = .Machine$integer.max, alpha = r$p_value)
  expect_length(msg, 1L)
  expect_false(grepl("NA", msg))
  expect_match(msg, "n_perm_max = 1000", fixed = TRUE)
  expect_match(msg, "toward ceil", fixed = TRUE)
  # one exceedance short of resolving, advice below the cap already used: no target
  msg <- cap_msg(target_hits = n_exc + 1L, alpha = 1.05 * (n_exc + 1) / 1000)
  expect_length(msg, 1L)
  expect_false(grepl("toward", msg))
  # capped but far from alpha on either side: nothing to warn about
  expect_length(cap_msg(target_hits = .Machine$integer.max, alpha = 1e-6), 0L)
  expect_no_warning(
    x <- ohg_enrichment(g, list(top = g[1:10]), n_perm_max = 2000L, seed = 1)
  )
  expect_true(x$resolution_limited && x$n_exceed == 0L && x$decision_stable)
})

test_that("the adaptive NLES null does not depend on same-size siblings", {
  # E_b is frozen at the baseline B0 draws, so adding a strongly enriched pathway
  # of the same size (which makes the group draw far longer) must leave E_null,
  # NLES and NLES_z of every other pathway unchanged.
  set.seed(12)
  N <- 300L
  genes <- paste0("g", seq_len(N))
  rs <- rnorm(N)
  w <- abs(rnorm(N))
  top <- genes[order(rs, decreasing = TRUE)]
  base <- list(R = sample(genes, 12), M = c(top[c(2, 5, 9)], sample(genes, 9)))
  run <- function(sets) {
    ohg_enrichment_quiet(genes, sets,
      rank_stat = rs, weight = w, direction = "up",
      n_perm = 200L, min_perm_nles = 100L, n_perm_max = 50000L, seed = 2
    )
  }
  a <- run(base)
  b <- run(c(base, list(STRONG = top[1:12])))
  expect_gt(max(b$n_perm_used), max(a$n_perm_used)) # the group drew longer
  for (pw in names(base)) {
    for (col in c("E_obs", "E_null", "NLES", "NLES_z", "NLES_status")) {
      expect_identical(b[[col]][b$pathway == pw], a[[col]][a$pathway == pw],
        label = paste(pw, col)
      )
    }
  }
})
