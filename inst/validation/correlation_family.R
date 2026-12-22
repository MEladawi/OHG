# What correlated genes do to a family of pathways under the rule of the quick start.
# Usage: Rscript correlation_family.R [--reps=20000] [--lib=path]
#
# 20 disjoint 20-gene pathways and 100 independent background genes, 500 genes in all, no
# mean shift: every score is standard normal. The genes of each pathway share a pairwise
# correlation rho through a normal component of their own. Both ends are tested and
# collapsed (p = 2 min(p_up, p_down)), L = 125, and the family is adjusted by BH and by BY
# at 0.05. With no shift every discovery is false for the question "is this pathway
# differentially expressed", so the rate of families with at least one discovery is the
# false-discovery rate for that question. BY covers dependence between valid p-values; it
# cannot restore validity when the placement model fails. Reported, not checked, apart
# from rho = 0 and the agreement with ohg_enrichment() on the first 20 families of every
# rho. None of these rates estimates the error among the calls of a real study.
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(script_dir, "common.R"))
arg <- parse_args(list(reps = 20000L, lib = ""))
ohg <- asNamespace("OHG")
N <- 500L; m <- 20L; L <- 125L; K <- 20L; alpha <- 0.05; batch <- 500L
genes <- paste0("g", seq_len(N))
sets <- stats::setNames(asplit(matrix(genes[seq_len(K * m)], nrow = m), 2), paste0("S", seq_len(K)))
# Every one-end score a set of size m can have, and its exact p-value, once.
pairs <- expand.grid(q = seq_len(m), k = seq_len(L))
pairs <- pairs[pairs$q <= pairs$k, ]
scores <- unique(c(0, stats::phyper(pairs$q - 1L, m, N - m, pairs$k, lower.tail = FALSE, log.p = TRUE)))
exact <- ohg$.exact_p(scores, m, N, L)
end_p <- function(positions, down) {
  hits <- lapply(positions, function(i) {
    x <- if (down) N + 1L - i else i
    x[x <= L]
  })
  exact[match(ohg$.mhg_draws(hits, m, N, L = L)$log_stat, scores)]
}
rates <- function(p) {
  q <- min(sort(p) * K / seq_len(K))
  c(per_set = mean(p <= alpha), BH = q <= alpha, BY = q * sum(1 / seq_len(K)) <= alpha)
}
# the package, from the gene list, agrees with the table for both adjustments
api_agrees <- function(z, p) {
  all(vapply(c("BH", "BY"), function(method) {
    out <- OHG::ohg_enrichment(genes, sets, rank_stat = z, direction = "both",
      collapse_both = TRUE, p_adjust_method = method)
    api <- rep(1, K)
    api[match(out$pathway, names(sets))] <- out$p_value
    max(abs(api - p)) < 1e-13 && any(out$p_adjust <= alpha) == as.logical(rates(p)[[method]])
  }, logical(1)))
}
set.seed(932)
for (rho in c(0, 0.05, 0.1)) {
  agree <- TRUE
  collected <- lapply(seq_len(ceiling(arg$reps / batch)), function(b) {
    n <- min(batch, arg$reps - (b - 1L) * batch)
    z <- replicate(n, c(
      rep(sqrt(rho) * stats::rnorm(K), each = m) + sqrt(1 - rho) * stats::rnorm(K * m),
      stats::rnorm(N - K * m)
    ))
    ranks <- apply(z, 2, function(v) order(order(-v))[seq_len(K * m)])
    hits <- asplit(matrix(ranks, nrow = m), 2)
    p <- matrix(pmin(1, 2 * pmin(end_p(hits, FALSE), end_p(hits, TRUE))), nrow = K)
    if (b == 1L) {
      for (i in seq_len(min(20L, n))) agree <<- agree && api_agrees(z[, i], p[, i])
    }
    apply(p, 2, rates)
  })
  a <- do.call(cbind, collected)
  r <- rowMeans(a)
  se <- apply(a, 1, stats::sd) / sqrt(ncol(a))
  cat(sprintf(
    "rho = %.2f: per set %.2f%% (SE %.2f); any BH discovery %.2f%% (SE %.2f); any BY discovery %.2f%% (SE %.2f)\n",
    rho, 100 * r[["per_set"]], 100 * se[["per_set"]], 100 * r[["BH"]], 100 * se[["BH"]],
    100 * r[["BY"]], 100 * se[["BY"]]
  ))
  check(sprintf("rho = %.2f: the table agrees with ohg_enrichment() on 20 families", rho), agree)
  if (rho == 0) {
    check("rho = 0: the per-set rate holds the level", r[["per_set"]] <= alpha + 4 * se[["per_set"]])
    check("rho = 0: BH holds the level", r[["BH"]] <= alpha + 4 * se[["BH"]])
  }
}
finish()
