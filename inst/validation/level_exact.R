# The exact p-value and its level. No simulation.
# Usage: Rscript level_exact.R [--lib=path]
#
# 1. exact_null() (common.R), which applies the definition directly, equals the complete
#    enumeration of small lists.
# 2. The package's .exact_p() equals exact_null() at every threshold of longer
#    lists: untied and tied, min_hits 1 and 3, L < N and L = N, small and dense sets.
# 3. A valid p-value satisfies P(p <= t) <= t for EVERY t. With 2, the null distribution of
#    the reported p-value is known, so this is checked at each of its jumps.
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(script_dir, "common.R"))
arg <- parse_args(list(lib = ""))
library(OHG)

heavy <- c(1L, 4L, 5L, 9L, 10L, 14L) # tie blocks of 1, 3, 1, 4, 1 and 4 genes
for (cs in list(
  list(N = 14L, m = 4L, L = 14L, X = 1L, b = 1:14), list(N = 14L, m = 4L, L = 6L, X = 2L, b = 1:14),
  list(N = 14L, m = 4L, L = 10L, X = 1L, b = heavy), list(N = 14L, m = 5L, L = 7L, X = 2L, b = heavy)
)) {
  s <- utils::combn(cs$N, cs$m, function(p) {
    OHG:::.mhg_core(seq_len(cs$N) %in% p, cs$m, cs$N, cs$b, cs$L, cs$X)$log_stat
  })
  ex <- exact_null(cs$N, cs$m, cs$L, cs$X, cs$b)
  emp <- vapply(ex$score, function(x) mean(OHG:::.log_le(s, x)), numeric(1))
  check(sprintf("exact null = enumeration of %d placements (N=%d m=%d L=%d X=%d, %d blocks)",
    length(s), cs$N, cs$m, cs$L, cs$X, length(cs$b)), max(abs(emp - ex$q)) < 1e-12)
  seen <- vapply(ex$score, function(x) any(OHG:::.log_le(s, x) & OHG:::.log_le(x, s)), logical(1))
  check(sprintf("the %d attained scores among %d thresholds are those of the enumeration",
    sum(ex$attained), nrow(ex)), identical(seen, ex$attained))
}

set.seed(1)
tied <- OHG:::tie_boundaries(sort(round(stats::rnorm(500), 1), decreasing = TRUE))
for (cs in list(
  list("untied, m = 20", 20L, 125L, 1L, 1:500), list("tied, m = 20", 20L, 125L, 1L, tied),
  list("untied, m = 5, X = 3", 5L, 125L, 3L, 1:500), list("tied, m = 5, X = 3", 5L, 125L, 3L, tied),
  list("untied, m = 20, L = N", 20L, 500L, 1L, 1:500), list("tied, dense, m = 400", 400L, 60L, 1L, tied)
)) {
  nu <- exact_null(500L, cs[[2]], cs[[3]], cs[[4]], cs[[5]])
  be <- OHG:::.block_ends(cs[[5]], 500L)[seq_len(cs[[3]])]
  p <- OHG:::.exact_p(nu$score, cs[[2]], 500L, cs[[3]], cs[[4]], be)
  worst <- max(abs(p / nu$q - 1))
  check(sprintf("%s: .exact_p() = exact null at %d thresholds, %d of them attained (largest relative difference %.0e)",
    cs[[1]], nrow(nu), sum(nu$attained), worst), worst < 1e-11)
  # P(p <= t) jumps at the attained p-values only
  excess <- max(vapply(p, function(t) sum(nu$mass[p <= t]), numeric(1)) - p)
  size <- max(p[p <= 0.05])
  check(sprintf("%s: P(p <= t) <= t for every t (largest excess %.0e; exact size at 0.05: %.4f)",
    cs[[1]], excess, size), excess <= 1e-12)
}
finish()
