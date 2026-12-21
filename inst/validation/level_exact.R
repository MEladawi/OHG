# Exact level and interval coverage of the adaptive p-value. No simulation.
# Usage: Rscript level_exact.R [--lib=path]
#
# A valid p-value satisfies P(p <= t) <= t for EVERY t, so the level is evaluated on a
# dense grid of thresholds, not at a few of them. It is exact for the fixed target:
# the null distribution of the exact p-value q comes from exact_null(), and
# P(p <= t | q) is a binomial probability (p_at_most()).
a <- commandArgs(FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", a, value = TRUE)[1])), "common.R"))
arg <- parse_args(list(lib = ""))
library(OHG)

# --- exact_null() against complete enumeration through the package's kernel --------
heavy <- c(1L, 4L, 5L, 9L, 10L, 14L) # tie blocks of 1, 3, 1, 4, 1 and 4 genes
for (cs in list(
  list(N = 14L, m = 4L, L = 14L, X = 1L, b = 1:14), list(N = 14L, m = 4L, L = 6L, X = 2L, b = 1:14),
  list(N = 14L, m = 4L, L = 10L, X = 1L, b = heavy), list(N = 14L, m = 5L, L = 7L, X = 2L, b = heavy)
)) {
  g <- paste0("g", seq_len(cs$N))
  s <- utils::combn(cs$N, cs$m, function(p) OHG:::ohg_statistic(g, g[p], cs$N, cs$b, cs$L, cs$X)$log_stat)
  ex <- exact_null(cs$N, cs$m, cs$L, cs$X, cs$b)
  emp <- vapply(ex$score, function(x) mean(s <= x + 1e-12 * max(1, abs(x))), numeric(1))
  check(sprintf("exact null = enumeration of %d placements (N=%d m=%d L=%d X=%d, %d blocks)",
    length(s), cs$N, cs$m, cs$L, cs$X, length(cs$b)), max(abs(emp - ex$q)) < 1e-12)
}

# --- level on a dense grid -----------------------------------------------------------
set.seed(1)
tied <- which(c(diff(sort(round(stats::rnorm(500), 1), decreasing = TRUE)) != 0, TRUE))
nulls <- list(
  "500 ranks, m = 20" = exact_null(500L, 20L, 125L),
  "500 ranks in tie blocks, m = 20" = exact_null(500L, 20L, 125L, boundaries = tied),
  "500 ranks, m = 5, X = 3" = exact_null(500L, 5L, 125L, 3L)
)
grid <- sort(unique(c(seq(1e-4, 0.1999, 1e-4), seq(0.2, 1, 1e-3), 10^seq(-6, -4, 0.02))))
for (h in c(10, 25, 50, 100)) {
  for (b in c(500, 20000, 1e5)) {
    unif <- vapply(grid, function(t) { # q uniform: integral of the binomial cdf
      if (t >= h / b) h / ceiling(h / t - 1e-9) else floor(t * (b + 1) + 1e-9) / (b + 1)
    }, numeric(1))
    ex <- vapply(nulls, function(nu) {
      vapply(grid, function(t) sum(nu$mass * p_at_most(t, nu$q, h, b)), numeric(1))
    }, numeric(length(grid)))
    worst <- max(cbind(unif, ex) - grid)
    lo <- min(ex[grid >= 0.01 & grid <= 0.1, 1] / grid[grid >= 0.01 & grid <= 0.1])
    check(sprintf(
      "level <= t at %d thresholds, h = %d, cap %d (largest excess %.1e; at least %.3f t on 0.01-0.1)",
      length(grid), h, b, worst, lo
    ), worst <= 1e-12)
  }
}
cat("P(p <= t), h = 10, cap 1e5, 500 ranks, m = 20:\n")
for (t in c(0.001, 0.005, 0.01, 0.025, 0.0295, 0.03, 0.035, 0.05, 0.1)) {
  cat(sprintf("  t = %.4f  %.6f\n", t, sum(nulls[[1]]$mass * p_at_most(t, nulls[[1]]$q, 10, 1e5))))
}

# --- interval coverage ---------------------------------------------------------------
# Exact coverage for a fixed true p-value q: sum over the stopping draw (resolved,
# negative-binomial interval) and over the exceedance count at the cap (capped,
# binomial interval).
coverage <- function(q, h, b) {
  l <- h:b
  nb <- OHG:::.nb_interval(h, l)
  cp <- OHG:::.cp_interval(0:(h - 1), b)
  sum(stats::dnbinom(l - h, h, q)[nb[, 1] <= q & q <= nb[, 2]]) +
    sum(stats::dbinom(0:(h - 1), b, q)[cp[, 1] <= q & q <= cp[, 2]])
}
q_grid <- c(55 / 1140, 0.05, 10^seq(-4.5, -0.05, length.out = 150), seq(0.02, 0.08, 0.001))
for (h in c(10, 25, 50, 100)) {
  for (b in c(2000, 20000)) {
    cv <- vapply(q_grid, coverage, numeric(1), h = h, b = b)
    check(sprintf("95%% interval coverage, h = %d, cap %d: min %.4f, at p = 0.05 %.4f", h, b,
      min(cv), cv[2]), min(cv) >= 0.95 - 1e-9)
  }
}
finish()
