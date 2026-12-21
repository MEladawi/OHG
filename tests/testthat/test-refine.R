test_that(".adaptive_draw_increment records exceedance positions up to the quota", {
  N <- 120L
  m <- 8L
  obs <- c(-2.0, -0.5, -30) # common, rare-ish, never exceeded
  inc <- .adaptive_draw_increment(
    obs_log_stats = obs, m = m, N = N, boundaries = seq_len(N), n_new = 300L,
    rng_state = NULL, c_prev = c(0L, 0L, 0L), b_used_prev = 40L, seed = 3L,
    target_hits = 10L, pos_quota = c(5L, 1000L, 7L)
  )
  set.seed(3L + m)
  nb <- ohg_permutation_null(N, m, 300L, seq_len(N))
  for (i in seq_along(obs)) {
    all_pos <- 40L + which(.log_le(nb$log_stat_b, obs[i]))
    want <- all_pos[seq_len(min(c(5L, 1000L, 7L)[i], length(all_pos)))]
    expect_identical(inc$pos[[i]], as.integer(want))
  }
  expect_length(inc$pos[[3]], 0L)
  # positions agree with the stopping draw the increment reports
  expect_identical(inc$L_hit[2], inc$pos[[2]][10])
  # no quota, no positions
  inc0 <- .adaptive_draw_increment(
    obs_log_stats = obs, m = m, N = N, boundaries = seq_len(N), n_new = 30L,
    rng_state = NULL, c_prev = c(0L, 0L, 0L), b_used_prev = 0L, seed = 3L,
    target_hits = 10L
  )
  expect_null(inc0$pos)
})

test_that("h_max = target_hits reproduces the golden columns", {
  golden <- readRDS(test_path("fixtures", "refine_off_golden.rds"))
  for (nm in setdiff(names(golden), "tied_both_2cores")) {
    got <- run_refine_scenario(nm, h_max = 10L)
    expect_identical(golden_view(got)[refine_old_columns],
      golden_view(golden[[nm]])[refine_old_columns],
      label = nm
    )
    expect_identical(attr(got, "X_used"), attr(golden[[nm]], "X_used"))
  }
})

test_that("new columns sit after resolution_limited and are consistent", {
  for (nm in c("distinct_up", "tied_both", "collapse")) {
    for (hm in c(10L, 100L)) {
      r <- run_refine_scenario(nm, h_max = hm)
      at <- match("resolution_limited", names(r))
      expect_identical(
        names(r)[at + 1:5],
        c("h_final", "L_hit", "p_ci_low", "p_ci_high", "decision_stable")
      )
      expect_type(r$h_final, "integer")
      expect_type(r$L_hit, "integer")
      expect_type(r$decision_stable, "logical")
      res <- !r$resolution_limited
      expect_true(all(!is.na(r$h_final[res]) & r$h_final[res] >= 10L &
        r$h_final[res] <= hm))
      expect_true(all(is.na(r$h_final[!res]) & is.na(r$L_hit[!res])))
      # resolved p is h_final / L_hit (doubled under collapse_both)
      mult <- if (nm == "collapse") 2 else 1
      expect_equal(r$p_value[res], pmin(1, mult * r$h_final[res] / r$L_hit[res]))
      expect_true(all(r$p_ci_low <= r$p_value + 1e-12 & r$p_value <= r$p_ci_high + 1e-12))
      expect_false(anyNA(r$decision_stable))
    }
  }
})

test_that("off-switch rows that were stable keep their estimate when refinement is on", {
  for (nm in c("distinct_up", "tied_both")) {
    off <- run_refine_scenario(nm, h_max = 10L)
    on <- run_refine_scenario(nm)
    key <- function(r) paste(r$pathway, r$direction)
    on <- on[match(key(off), key(on)), ]
    climbed <- !is.na(on$h_final) & on$h_final > 10L
    expect_true(any(climbed), label = paste(nm, "has a refined row"))
    # in these fixtures only rows straddling at h = target_hits climb
    expect_true(all(!off$decision_stable[climbed]))
    same <- !climbed
    expect_identical(on$p_value[same], off$p_value[same])
    expect_identical(on$L_hit[same], off$L_hit[same])
    # a row still uncertain at the end reached the top of the ladder
    unsure <- !on$decision_stable & !on$resolution_limited
    expect_true(all(on$h_final[unsure] == 100L))
    # the NLES axis does not depend on refinement
    for (col in c("E_obs", "E_null", "NLES", "NLES_signed", "NLES_z", "NLES_status")) {
      expect_identical(on[[col]], off[[col]], label = paste(nm, col))
    }
  }
})

# A strong pathway that caps and a moderate one of the same size (one group),
# with alpha set at the moderate pathway's adjusted p so it must straddle.
refine_capped_case <- function(...) {
  set.seed(11)
  N <- 400L
  genes <- paste0("g", seq_len(N))
  sets <- list(
    STRONG = genes[1:10],
    MOD = c(genes[c(3, 9, 20, 41)], sample(genes[100:N], 6))
  )
  suppressWarnings(ohg_enrichment(genes, sets,
    n_perm = 500L, min_perm_nles = 100L, n_perm_max = 2000L, seed = 3, ...
  ))
}

test_that("a stable capped row stays at the cap when its group draws further", {
  off <- refine_capped_case(h_max = 10L)
  a <- off$p_adjust[off$pathway == "MOD"]
  on <- refine_capped_case(alpha = a)
  s_off <- off[off$pathway == "STRONG", ]
  s_on <- on[on$pathway == "STRONG", ]
  m_on <- on[on$pathway == "MOD", ]
  expect_true(s_on$resolution_limited)
  expect_gt(m_on$n_perm_used, 2000) # the group was reopened
  expect_identical(s_on$p_value, s_off$p_value)
  expect_identical(s_on$n_exceed, s_off$n_exceed)
  expect_identical(s_on$n_perm_used, s_off$n_perm_used)
  expect_identical(s_on$n_perm_used, 2000L)
  expect_equal(m_on$h_final, 100L)
})

test_that("a straddling capped row extends its own horizon past the cap", {
  off <- refine_capped_case(h_max = 10L)
  s_off <- off[off$pathway == "STRONG", ]
  expect_true(s_off$resolution_limited)
  a <- s_off$p_adjust # alpha at the capped row's own adjusted p: it must straddle
  on <- refine_capped_case(alpha = a)
  s_on <- on[on$pathway == "STRONG", ]
  expect_gt(s_on$n_perm_used, 2000L)
  if (s_on$resolution_limited) {
    expect_equal(s_on$p_value, unname((s_on$n_exceed + 1) / (s_on$n_perm_used + 1)))
    expect_equal(
      c(s_on$p_ci_low, s_on$p_ci_high),
      as.vector(.cp_interval(s_on$n_exceed, s_on$n_perm_used))
    )
  } else {
    expect_equal(s_on$p_value, s_on$h_final / s_on$L_hit)
    expect_gt(s_on$L_hit, 2000L)
  }
  # with the ceiling at the cap there is nowhere to go: the row is unchanged
  ce <- refine_capped_case(alpha = a, n_perm_refine_max = 2000L)
  s_ce <- ce[ce$pathway == "STRONG", ]
  expect_identical(s_ce$p_value, s_off$p_value)
  expect_identical(s_ce$n_perm_used, 2000L)
  expect_false(s_ce$decision_stable)
})

test_that("a capped row that reaches target_hits past the cap resolves there", {
  # A sits in the top half of a 60-gene list: exceedances are rare enough to cap
  # at 200 draws (3 of them) but common enough to resolve within a few thousand.
  genes <- paste0("g", 1:60)
  set.seed(10)
  A <- sample(genes[1:30], 8)
  sets <- list(A = A, B = sample(genes, 8))
  run <- function(...) {
    suppressWarnings(ohg_enrichment(genes, sets,
      n_perm = 100L, min_perm_nles = 100L, n_perm_max = 200L, seed = 5, ...
    ))
  }
  off <- run(h_max = 10L)
  a_off <- off[off$pathway == "A", ]
  skip_if_not(a_off$resolution_limited, "fixture no longer caps")
  on <- run(alpha = a_off$p_adjust)
  a_on <- on[on$pathway == "A", ]
  expect_false(a_on$resolution_limited)
  expect_gt(a_on$L_hit, 200L)
  expect_equal(a_on$p_value, a_on$h_final / a_on$L_hit)
})

test_that("the refinement ceiling stops the ladder and leaves the call unstable", {
  off <- refine_capped_case(h_max = 10L)
  a <- off$p_adjust[off$pathway == "MOD"]
  ce <- refine_capped_case(alpha = a, n_perm_refine_max = 2000L)
  m <- ce[ce$pathway == "MOD", ]
  expect_false(m$resolution_limited)
  expect_false(m$decision_stable)
  expect_lt(m$h_final, 100L)
  expect_gt(m$h_final, 10L) # free rungs from positions already drawn
  expect_identical(m$n_perm_used, off$n_perm_used[off$pathway == "MOD"])
  expect_equal(m$p_value, m$h_final / m$L_hit)
})

test_that("refinement is identical sequentially and with two workers", {
  skip_if_not_installed("furrr")
  skip_if_not_installed("future")
  golden <- readRDS(test_path("fixtures", "refine_off_golden.rds"))
  off2 <- run_refine_scenario("tied_both_2cores", h_max = 10L)
  expect_identical(
    golden_view(off2)[refine_old_columns],
    golden_view(golden$tied_both_2cores)[refine_old_columns]
  )
  r1 <- run_refine_scenario("tied_both")
  r2 <- run_refine_scenario("tied_both_2cores")
  expect_identical(r2, r1)
  expect_true(any(r1$h_final > 10L, na.rm = TRUE))
})

test_that("the new columns are NA under method = 'permutation'", {
  fx <- refine_inputs()
  r <- suppressWarnings(ohg_enrichment(fx$genes, fx$sets,
    rank_stat = fx$rank_stat, method = "permutation", n_perm = 300L, seed = 1
  ))
  expect_true(all(is.na(r$h_final) & is.na(r$L_hit) & is.na(r$p_ci_low) &
    is.na(r$p_ci_high) & is.na(r$decision_stable)))
})

test_that("h_max and n_perm_refine_max are validated", {
  g <- paste0("g", 1:50)
  s <- list(A = g[1:5])
  run <- function(...) ohg_enrichment(g, s, n_perm = 100L, min_perm_nles = 10L, seed = 1, ...)
  expect_error(run(h_max = 5L), "`h_max` must be a single integer >= `target_hits`")
  expect_error(run(h_max = 20.5), "`h_max`")
  expect_error(run(h_max = c(20L, 30L)), "`h_max`")
  expect_error(run(h_max = NA), "`h_max`")
  expect_error(run(target_hits = 20L, h_max = 10L), "`h_max`")
  expect_error(run(n_perm_refine_max = 0), "`n_perm_refine_max` must be NULL")
  expect_error(run(n_perm_refine_max = "a"), "`n_perm_refine_max` must be NULL")
  expect_error(
    run(n_perm_max = 5000L, n_perm_refine_max = 4000L),
    "`n_perm_refine_max` \\(4000\\) must be >= the permutation cap"
  )
})

test_that("interval helpers match their definitions", {
  ci <- .nb_interval(10L, 200L)
  expect_equal(ci[1, ], c(stats::qbeta(0.025, 10, 191), stats::qbeta(0.975, 10, 190)))
  expect_equal(.nb_interval(10L, 10L)[1, 2], 1)
  cp <- .cp_interval(c(0L, 3L, 50L), 50L)
  expect_equal(cp[1, 1], 0)
  expect_equal(cp[3, 2], 1)
  expect_equal(cp[2, ], c(stats::qbeta(0.025, 3, 48), stats::qbeta(0.975, 4, 47)))
})

test_that(".straddles agrees with recomputing every adjusted p", {
  set.seed(4)
  p <- sort(runif(30)^3)
  lo <- p * 0.6
  hi <- pmin(1, p * 1.5)
  for (meth in c("BH", "BY", "holm", "bonferroni", "hochberg", "hommel")) {
    got <- .straddles(p, lo, hi, meth, n = 40L, alpha = 0.05)
    want <- vapply(seq_along(p), function(j) {
      a <- p; a[j] <- lo[j]
      b <- p; b[j] <- hi[j]
      (stats::p.adjust(a, meth, n = 40L)[j] <= 0.05) !=
        (stats::p.adjust(b, meth, n = 40L)[j] <= 0.05)
    }, logical(1))
    expect_identical(got, want, label = meth)
  }
  expect_identical(.straddles(0.01, NA_real_, NA_real_, "BH", 1L, 0.05), NA)
})
