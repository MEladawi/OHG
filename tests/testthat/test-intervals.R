test_that("the adaptive engine reproduces the golden output", {
  golden <- readRDS(test_path("fixtures", "adaptive_golden.rds"))
  # decision_stable is compared with its definition below; n_perm_nles was added since
  for (nm in setdiff(names(golden), "tied_both_2cores")) {
    got <- run_adaptive_scenario(nm)
    cols <- setdiff(names(got), c("decision_stable", "n_perm_nles"))
    expect_setequal(setdiff(names(golden[[nm]]), removed_columns), setdiff(names(got), "n_perm_nles"))
    expect_identical(got[cols], golden[[nm]][cols], label = nm)
    expect_identical(attr(got, "L_used"), attr(golden[[nm]], "L_used"))
    expect_identical(attr(got, "X_used"), attr(golden[[nm]], "X_used"))
  }
})

test_that("the adaptive engine is identical sequentially and with two workers", {
  skip_if_not_installed("furrr")
  skip_if_not_installed("future")
  expect_identical(
    run_adaptive_scenario("tied_both_2cores"), run_adaptive_scenario("tied_both")
  )
})

test_that("p, its interval and decision_stable follow from the counts at fixed h", {
  n_family <- c(distinct_up = 11L, tied_both = 22L, collapse = 11L)
  for (nm in names(n_family)) {
    r <- run_adaptive_scenario(nm)
    at <- match("resolution_limited", names(r))
    expect_identical(
      names(r)[at + 1:4], c("L_hit", "p_ci_low", "p_ci_high", "decision_stable")
    )
    res <- !r$resolution_limited
    expect_true(any(res) && any(!res), label = paste(nm, "covers both kinds"))
    expect_true(all(is.na(r$L_hit[!res])))
    mult <- if (nm == "collapse") 2 else 1
    expect_equal(r$p_value[res], pmin(1, mult * 10 / r$L_hit[res]))
    expect_equal(
      r$p_value[!res], mult * (r$n_exceed[!res] + 1) / (r$n_perm_used[!res] + 1)
    )
    expect_true(all(r$p_ci_low <= r$p_value & r$p_value <= r$p_ci_high))
    if (nm != "collapse") {
      expect_equal(
        unname(as.matrix(r[res, c("p_ci_low", "p_ci_high")])),
        unname(.nb_interval(10L, r$L_hit[res]))
      )
      expect_equal(
        unname(as.matrix(r[!res, c("p_ci_low", "p_ci_high")])),
        unname(.cp_interval(r$n_exceed[!res], r$n_perm_used[!res]))
      )
    }
    adj <- function(p) stats::p.adjust(p, "BH", n = n_family[[nm]]) <= 0.05
    expect_identical(r$decision_stable, adj(r$p_ci_low) == adj(r$p_ci_high))
  }
})

test_that("alpha and the other pathways never change a p-value", {
  fx <- adaptive_inputs()
  run <- function(sets, ...) {
    suppressWarnings(ohg_enrichment(fx$genes, sets,
      rank_stat = fx$rank_stat, direction = "up", n_perm = 200L,
      min_perm_nles = 100L, n_perm_max = 20000L, seed = 7, ...
    ))
  }
  a <- run(fx$sets)
  b <- run(fx$sets, alpha = 0.3, p_adjust_method = "holm")
  one <- run(fx$sets["MOD_B"])
  expect_identical(b[match(a$pathway, b$pathway), ]$p_value, a$p_value)
  expect_identical(one$p_value, a$p_value[a$pathway == "MOD_B"])
  expect_identical(one$L_hit, a$L_hit[a$pathway == "MOD_B"])
})

test_that("the interval columns are NA under method = 'permutation'", {
  fx <- adaptive_inputs()
  r <- suppressWarnings(ohg_enrichment(fx$genes, fx$sets,
    rank_stat = fx$rank_stat, method = "permutation", n_perm = 300L, seed = 1
  ))
  expect_true(all(is.na(r$L_hit) & is.na(r$p_ci_low) & is.na(r$p_ci_high) &
    is.na(r$decision_stable)))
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

test_that("two pathways that can only cross together are not called stable", {
  # Same size, same two hits in the top 5, same null draws: both rows get the same
  # estimate and interval. Moving one alone never makes it significant (its sibling
  # stays above alpha), moving both does. Exact p = 55 / 1140 = 0.0482 for each.
  g <- paste0("g", 1:20)
  sets <- list(A = g[c(1, 3, 6)], B = g[c(1, 3, 7)])
  x <- ohg_enrichment(g, sets, target_hits = 10L, seed = 1)
  expect_equal(x$p_adjust, c(0.08, 0.08))
  expect_equal(x$p_ci_low, rep(stats::qbeta(0.025, 10, 116), 2))
  one_moved <- stats::p.adjust(c(x$p_ci_low[1], x$p_value[2]), "BH")
  expect_true(all(one_moved > 0.05))
  expect_true(all(stats::p.adjust(x$p_ci_low, "BH") <= 0.05))
  expect_identical(x$decision_stable, c(FALSE, FALSE))
})

test_that(".decision_stable moves the whole family to either end", {
  # five equal p-values: none rejected at the point values, all at the lower ends
  expect_true(all(stats::p.adjust(rep(0.0128, 5), "BH", n = 20) > 0.05))
  expect_identical(
    .decision_stable(rep(0.0085, 5), rep(0.0180, 5), "BH", 20, 0.05), rep(FALSE, 5)
  )
  # all rejected at the point values, none at the upper ends: the fifth pathway's
  # own interval is narrow, but its call rests on the other four
  p <- c(rep(0.0095, 4), 0.0120)
  lo <- c(rep(0.0060, 4), 0.0110)
  hi <- c(rep(0.0130, 4), 0.0124)
  expect_true(all(stats::p.adjust(p, "BH", n = 20) <= 0.05))
  expect_identical(.decision_stable(lo, hi, "BH", 20, 0.05), rep(FALSE, 5))
  # no interval, no statement
  expect_identical(.decision_stable(NA_real_, NA_real_, "BH", 1L, 0.05), NA)
})

test_that("a stable call holds for any p-values inside the intervals", {
  set.seed(4)
  p <- sort(stats::runif(30)^3)
  lo <- p * 0.6
  hi <- pmin(1, p * 1.5)
  for (meth in setdiff(stats::p.adjust.methods, "none")) {
    st <- .decision_stable(lo, hi, meth, n = 40L, alpha = 0.05)
    call0 <- stats::p.adjust(p, meth, n = 40L) <= 0.05
    same <- replicate(200, {
      q <- lo + stats::runif(30) * (hi - lo)
      all((stats::p.adjust(q, meth, n = 40L) <= 0.05)[st] == call0[st])
    })
    expect_true(all(same), label = meth)
  }
})
