# Precision of the p-value against a known exact value, for several target_hits.
# Usage: Rscript precision_small_case.R [--seeds=400] [--lib=path]
#
# 20 genes, set at ranks 1, 3 and 6, L = 5: exact p = 55 / 1140 = 0.0482, just below
# 0.05. The relative error should shrink like 1 / sqrt(target_hits), and the 95%
# interval should cover the exact value.
a <- commandArgs(FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", a, value = TRUE)[1])), "common.R"))
arg <- parse_args(list(seeds = 400L, lib = ""))
library(OHG)
g <- paste0("g", 1:20)
exact <- 55 / 1140
for (h in c(10L, 25L, 50L, 100L)) {
  x <- do.call(rbind, lapply(seq_len(arg$seeds), function(sd) {
    ohg_enrichment(g, list(x = g[c(1, 3, 6)]), target_hits = h, seed = sd)[
      c("p_value", "p_ci_low", "p_ci_high", "decision_stable", "L_hit")]
  }))
  cover <- mean(x$p_ci_low <= exact & exact <= x$p_ci_high)
  rel <- stats::sd(x$p_value) / exact
  cat(sprintf(
    "h = %3d: mean %.4f, relative SD %.3f (1/sqrt(h) = %.3f), called at 0.05 %.2f, stable %.2f, mean L_hit %.0f\n",
    h, mean(x$p_value), rel, 1 / sqrt(h), mean(x$p_value <= 0.05), mean(x$decision_stable),
    mean(x$L_hit)
  ))
  check(sprintf("h = %d: interval covers the exact value in %.3f of seeds", h, cover),
    cover >= 0.95 - 3 * sqrt(0.95 * 0.05 / arg$seeds))
}
finish()
