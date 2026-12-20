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

test_that("recording positions leaves the adaptive results unchanged", {
  golden <- readRDS(test_path("fixtures", "refine_off_golden.rds"))
  for (nm in setdiff(names(golden), "tied_both_2cores")) {
    got <- run_refine_scenario(nm)
    expect_identical(got[refine_old_columns], golden[[nm]][refine_old_columns],
      label = nm
    )
    expect_identical(attr(got, "L_used"), attr(golden[[nm]], "L_used"))
  }
})
