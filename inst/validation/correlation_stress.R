# What correlated genes do to a test that permutes gene labels.
# Usage: Rscript correlation_stress.R [--reps=20000] [--lib=path]
#
# One 20-gene pathway in 500 genes, no mean shift. Scores are standard normal; the
# pathway's genes share a pairwise correlation rho, all others are independent. Two rules
# are applied to the same rankings: the upper end alone, with the exact rejection region
# (exact_null()), so the excess over the exact size comes from the null model alone; and
# both ends collapsed (p = 2 min(p_up, p_down), from the package), the rule of the quick
# start. This is a known property of every gene-permutation (competitive) test, see Wu and
# Smyth (2012), Nucleic Acids Research 40:e133. It is reported, not checked, apart from the
# row rho = 0. correlation_family.R does the same for a family of 20 pathways.
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(script_dir, "common.R"))
arg <- parse_args(list(reps = 20000L, lib = ""))
ohg <- asNamespace("OHG")
N <- 500L; m <- 20L; L <- 125L; alpha <- 0.05
nu <- exact_null(N, m, L)
size <- max(nu$q[nu$q <= alpha])
crit <- max(nu$score[nu$q <= alpha])
# deepest rank at which the j-th hit still gives a rejecting tail
deepest <- vapply(seq_len(m), function(j) {
  k <- j:L
  s <- stats::phyper(j - 1, m, N - m, k, lower.tail = FALSE, log.p = TRUE)
  max(0L, k[s <= OHG:::.log_cut(crit)])
}, numeric(1))
end_p <- function(top, down) {
  hits <- lapply(top, function(h) {
    if (down) h <- N + 1L - h
    h[h <= L]
  })
  ohg$.exact_p(ohg$.mhg_draws(hits, m, N, NULL, L, 1L)$log_stat, m, N, L)
}
cat(sprintf("exact size of the one-end test at %.2f: %.4f\n", alpha, size))
set.seed(937014)
for (rho in c(0, 0.05, 0.1)) {
  top <- lapply(seq_len(arg$reps), function(b) {
    z <- c(sqrt(rho) * stats::rnorm(1) + sqrt(1 - rho) * stats::rnorm(m), stats::rnorm(N - m))
    sort(rank(-z)[seq_len(m)]) # ranks of the pathway genes
  })
  one <- vapply(top, function(h) any(h <= deepest), logical(1))
  both <- pmin(1, 2 * pmin(end_p(top, FALSE), end_p(top, TRUE))) <= alpha
  se <- c(stats::sd(one), stats::sd(both)) / sqrt(arg$reps)
  cat(sprintf(
    "rho = %.2f: one end rejected %.2f%% (SE %.2f); both ends collapsed %.2f%% (SE %.2f)\n",
    rho, 100 * mean(one), 100 * se[1], 100 * mean(both), 100 * se[2]
  ))
  if (rho == 0) {
    check("rho = 0, one end, rejects at the exact size", abs(mean(one) - size) <= 4 * se[1])
    check("rho = 0, both ends collapsed, holds the level", mean(both) <= alpha + 4 * se[2])
  }
}
finish()
