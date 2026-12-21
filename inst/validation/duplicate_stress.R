# What keeping the strongest of several features per gene does to the test.
# Usage: Rscript duplicate_stress.R [--reps=20000] [--lib=path]
#
# One 20-gene pathway in 500 genes, no signal: every measurement is standard normal and
# independent. Background genes have one measurement each; pathway genes have 1, 2 or 3,
# and the one with the largest |z| is kept, as a table collapsed by its strongest row
# would be. Both ends are tested and collapsed (p = 2 min(p_up, p_down)) with the cutoff
# limit L = 125. With one measurement the genes are exchangeable and the test holds its
# level; with more, pathway genes have more chances at an extreme rank. OHG now refuses
# duplicated ids, so this choice is the caller's; the script shows why it matters. It is
# reported, not checked, apart from the row with one measurement.
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(script_dir, "common.R"))
arg <- parse_args(list(reps = 20000L, lib = ""))
ohg <- asNamespace("OHG")
N <- 500L; m <- 20L; L <- 125L; alpha <- 0.05
set.seed(314159)
for (k in 1:3) {
  top <- lapply(seq_len(arg$reps), function(b) {
    z <- stats::rnorm(N)
    for (i in seq_len(k - 1L)) {
      more <- stats::rnorm(m)
      z[1:m] <- ifelse(abs(more) > abs(z[1:m]), more, z[1:m])
    }
    order(order(-z))[1:m] # ranks of the pathway genes
  })
  p <- vapply(c("up", "down"), function(d) {
    hits <- lapply(top, function(h) {
      if (d == "down") h <- N + 1L - h
      h[h <= L]
    })
    ohg$.exact_p(ohg$.mhg_draws(hits, m, N, NULL, L, 1L)$log_stat, m, N, L)
  }, numeric(arg$reps))
  rej <- pmin(1, 2 * pmin(p[, 1], p[, 2])) <= alpha
  se <- stats::sd(rej) / sqrt(arg$reps)
  cat(sprintf("%d measurement(s) per pathway gene: rejected %.2f%% (SE %.2f)\n", k,
    100 * mean(rej), 100 * se))
  if (k == 1L) check("one measurement per gene holds the level", mean(rej) <= alpha + 4 * se)
}
finish()
