# What correlated genes do to a test that permutes gene labels.
# Usage: Rscript correlation_stress.R [--reps=20000]
#
# One 20-gene pathway in 500 genes, no mean shift. Scores are standard normal; the
# pathway's genes share a pairwise correlation rho, all others are independent. The
# rejection region is the exact one (exact_null()), so nothing here is Monte-Carlo
# error of the p-value: the excess over the exact size comes from the null model
# alone. This is a known property of every gene-permutation (competitive) test, see
# Wu and Smyth (2012), Nucleic Acids Research 40:e133. It is reported, not checked,
# apart from the row rho = 0.
a <- commandArgs(FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", a, value = TRUE)[1])), "common.R"))
arg <- parse_args(list(reps = 20000L, lib = ""))
N <- 500L; m <- 20L; L <- 125L; alpha <- 0.05
nu <- exact_null(N, m, L)
size <- max(nu$q[nu$q <= alpha])
crit <- max(nu$score[nu$q <= alpha])
# deepest rank at which the j-th hit still gives a rejecting tail
deepest <- vapply(seq_len(m), function(j) {
  k <- j:L
  s <- stats::phyper(j - 1, m, N - m, k, lower.tail = FALSE, log.p = TRUE)
  max(0L, k[s <= crit + 1e-12 * abs(crit)])
}, numeric(1))
cat(sprintf("exact size of the test at %.2f: %.4f\n", alpha, size))
set.seed(937014)
for (rho in c(0, 0.05, 0.1)) {
  rej <- replicate(arg$reps, {
    z <- c(sqrt(rho) * stats::rnorm(1) + sqrt(1 - rho) * stats::rnorm(m), stats::rnorm(N - m))
    any(sort(rank(-z)[seq_len(m)]) <= deepest)
  })
  se <- stats::sd(rej) / sqrt(arg$reps)
  cat(sprintf("rho = %.2f: rejected %.2f%% (SE %.2f)\n", rho, 100 * mean(rej), 100 * se))
  if (rho == 0) check("rho = 0 rejects at the exact size", abs(mean(rej) - size) <= 4 * se)
}
finish()
