# The level through ohg_enrichment(), against the exact level.
# Usage: Rscript level_package.R [--reps=60000] [--workers=6] [--out=level_package.rds]
#          [--lib=path] [--inject_error=0]
#
# Each replicate puts a random 20-gene set into a 500-gene list and runs the test. The
# share of p-values at or below t must agree with the exact probability from
# exact_null() (level_exact.R checks that it is at most t), over 200 thresholds and for
# untied and tied lists. This checks the whole path from a gene list to the p-value.
#
# Acceptance rule: the largest |z| of a cell, over the thresholds where at least 25
# p-values are expected, is at most 4.
# --inject_error=k makes replicate k fail on purpose; the script must then exit with
# status 1 (see selftest.R).
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(script_dir, "common.R"))
arg <- parse_args(list(reps = 60000L, workers = 6L, out = "level_package.rds", lib = "",
  inject_error = 0L))
library(parallel)
N <- 500L
L <- OHG:::.cutoff_limit(0.25, N)
set.seed(1)
rs_tied <- sort(round(stats::rnorm(N), 1), decreasing = TRUE)
cells <- list(
  untied = list(rs = NULL, X = 1L), tied = list(rs = rs_tied, X = 1L),
  "tied, min_hits 3" = list(rs = rs_tied, X = 3L)
)
one <- function(r, cell, N, inject) {
  genes <- paste0("g", seq_len(N))
  set.seed(r)
  s <- list(S = sample(genes, 20L))
  x <- run_replicate({
    if (r == inject) stop("deliberate error")
    OHG::ohg_enrichment(genes, s, rank_stat = cell$rs, direction = "up",
      max_cutoff_frac = 0.25, min_hits = cell$X)
  })
  list(status = x$status, msg = x$msg, p = switch(x$status, ok = x$res$p_value, empty = 1, NA_real_))
}
cl <- start_workers(arg$workers, arg$lib)
clusterExport(cl, "run_replicate")
grid <- 10^seq(-3, 0, length.out = 200)
saved <- list()
for (nm in names(cells)) {
  cell <- cells[[nm]]
  # tied genes are listed in id order by the package, so the set is random over
  # positions either way
  t0 <- proc.time()[[3]]
  x <- parLapply(cl, seq_len(arg$reps), one, cell = cell, N = N,
    inject = arg$inject_error)
  status <- vapply(x, `[[`, "", "status")
  p <- vapply(x, `[[`, numeric(1), "p")
  saved[[nm]] <- data.frame(status, p)
  cat(sprintf("%s: %d replicates, %.0f s\n", nm, arg$reps, proc.time()[[3]] - t0))
  check_errors(status, seq_along(x), vapply(x, `[[`, "", "msg"), nm)
  p <- p[status != "error"]
  nu <- exact_null(N, 20L, L, cell$X, boundaries = OHG:::tie_boundaries(cell$rs, N))
  ex <- vapply(grid, function(t) sum(nu$mass[nu$q <= t + 1e-12]), numeric(1))
  obs <- vapply(grid, function(t) mean(p <= t + 1e-12), numeric(1))
  z <- (obs - ex) / sqrt(ex * (1 - ex) / length(p))
  z[ex >= 1 | ex * length(p) < 25] <- 0 # no normal approximation there
  i <- match(TRUE, grid >= 0.05)
  check(sprintf("%s: agrees with the exact level, max |z| = %.2f (at t = %.4f: %.5f, exact %.5f)",
    nm, max(abs(z)), grid[i], obs[i], ex[i]), max(abs(z)) <= 4)
}
stopCluster(cl)
saveRDS(saved, arg$out)
finish()
