# The p-value against complete enumeration of a small list: every placement of the
# set is scored by the kernel and the exact p-value is the share at least as extreme.
# The tie blocks matter here: a cutoff can only fall between them.

exact_p <- function(pos, N, b, L, X) {
  s <- utils::combn(N, length(pos), function(p) {
    .mhg_core(seq_len(N) %in% p, length(pos), N, b, L = L, X = X)$log_stat
  })
  mean(.log_le(s, .mhg_core(seq_len(N) %in% pos, length(pos), N, b, L = L, X = X)$log_stat))
}

test_that("p-values match exact enumeration, tied and untied", {
  N <- 14L
  g <- sprintf("g%02d", seq_len(N)) # ids in list order, so ties keep it
  tied <- c(9, 8, 8, 8, 7, 6, 6, 6, 6, 5, 4, 4, 4, 4)
  sets <- list(A = c(1, 2, 3, 6), B = c(1, 5, 9, 12), C = c(3, 4, 5, 10), D = c(2, 7, 8, 13))
  for (rs in list(NULL, tied)) {
    for (X in 1:2) {
      b <- tie_boundaries(rs, n = N)
      r <- suppressMessages(suppressWarnings(ohg_enrichment(
        g, lapply(sets, function(i) g[i]),
        rank_stat = rs, direction = "up", max_cutoff_frac = 0.75, min_hits = X,
        target_hits = 1500L, n_perm_max = 40000L, seed = 5
      )))
      expect_true(any(!r$resolution_limited))
      for (i in seq_len(nrow(r))) {
        p <- exact_p(sets[[r$pathway[i]]], N, b, attr(r, "L_used"), X)
        # 4 standard errors, from the number of exceedances behind the estimate: the
        # target, or the count expected at the cap
        hits <- if (r$resolution_limited[i]) 40000 * p else 1500
        expect_lt(abs(r$p_value[i] / p - 1), 4 * sqrt((1 - p) / hits) + 1e-9)
      }
      # a set without an eligible cutoff is dropped, and its exact p is 1
      for (nm in setdiff(names(sets), r$pathway)) {
        expect_equal(exact_p(sets[[nm]], N, b, attr(r, "L_used"), X), 1)
      }
    }
  }
})
