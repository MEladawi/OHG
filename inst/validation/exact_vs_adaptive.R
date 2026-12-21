# Why the p-values are exact: the exact calculation against the engine it replaced.
# Usage: Rscript exact_vs_adaptive.R --case=case_study.rds --adaptive_lib=path
#          [--lib=path] [--workers=8] [--seeds=1,1000001,2000001,3000001,4000001]
#          [--draws=16000] [--out=exact_vs_adaptive]
#
# The previous engine estimated each p-value by adaptive permutation (Besag and Clifford
# 1991). Its code is kept under the git tag adaptive-engine; install it into a library of
# its own:
#   git archive adaptive-engine | tar -x -C dir && R CMD INSTALL --library=path dir
#
# On the ranking and gene sets of the case study this runs
#   1. the exact engine, with and without a weight, on 1 and on --workers processes;
#   2. the adaptive engine at its defaults, once per seed (one child process each, because
#      both builds are called OHG); a finished run is kept in <out>/ and used again;
#   3. direct sampling: --draws random placements per set size from a generator of its own
#      (Mersenne-Twister, --stream sets the seeds), compared with the exact p-value of every
#      tail. Tails of one set size share their draws and move together, up to 300 of them,
#      so the share beyond 1.96 over all tails varies a lot between streams. One tail
#      per set size gives independent values; that is what is tested.
# The seeds are far apart because streams of neighboring seeds are related.
a <- commandArgs(FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", a, value = TRUE)[1])), "common.R"))
arg <- parse_args(list(case = "", adaptive_lib = "", lib = "", workers = 8L,
  seeds = "1,1000001,2000001,3000001,4000001", draws = 16000L, stream = 7919L, out = "exact_vs_adaptive",
  child_seed = 0L))
source(file.path(script_dir, "case_inputs.R"))
inp <- readRDS(arg$case)$inputs
seeds <- as.integer(strsplit(arg$seeds, ",")[[1]])
run_file <- function(seed) file.path(arg$out, sprintf("adaptive_seed%d.rds", seed))
if (arg$child_seed > 0L) { # one adaptive run, with the adaptive build first in the library
  t <- system.time(r <- suppressWarnings(
    case_run(inp, arg$child_seed, arg$workers, collapse_both = TRUE)
  ))[["elapsed"]]
  stopifnot("p_ci_low" %in% names(r))
  saveRDS(list(res = r, time = t), run_file(arg$child_seed))
  quit(status = 0L)
}
dir.create(arg$out, showWarnings = FALSE, recursive = TRUE)

# --- 1. exact ---
timed <- function(workers, weight = TRUE) {
  x <- inp
  if (!weight) x$ranked$weight <- NULL
  t <- system.time(r <- case_run(x, 1L, workers, collapse_both = TRUE))[["elapsed"]]
  list(res = r, time = t)
}
exact <- timed(arg$workers)
bare <- timed(arg$workers, weight = FALSE)
one <- timed(1L)
one_bare <- timed(1L, weight = FALSE)
ex <- exact$res
check("exact: the same result on 1 and on several workers", identical(one$res, ex))
check("exact: the weight does not touch the p-values", identical(bare$res$p_value, ex$p_value))
cat(sprintf("exact, %d workers: %.0f s with NLES, %.0f s without; 1 worker: %.0f s and %.0f s\n",
  arg$workers, exact$time, bare$time, one$time, one_bare$time))
called <- ex$pathway[ex$p_adjust <= FDR_CUT]
cat(sprintf("exact: %d significant, smallest p_value %.3g, smallest p_adjust %.3g\n",
  length(called), min(ex$p_value), min(ex$p_adjust)))

# --- 2. adaptive, per seed ---
runs <- lapply(seeds, function(sd) {
  if (!file.exists(run_file(sd))) {
    status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(
      file.path(script_dir, "exact_vs_adaptive.R"), paste0("--case=", arg$case),
      paste0("--lib=", arg$adaptive_lib), paste0("--out=", arg$out),
      paste0("--workers=", arg$workers), paste0("--child_seed=", sd)
    )), env = paste0("R_LIBS=", shQuote(arg$adaptive_lib)))
    if (status != 0L) stop("adaptive run failed, seed ", sd)
  }
  readRDS(run_file(sd))
})
calls <- lapply(runs, function(r) r$res$pathway[r$res$p_adjust <= FDR_CUT])
for (i in seq_along(runs)) {
  r <- runs[[i]]$res
  q <- ex$p_value[match(r$pathway, ex$pathway)]
  inside <- q >= r$p_ci_low & q <= r$p_ci_high
  # rows of one set size share their draws, so the standard error is taken over set sizes
  n <- tapply(inside, r$set_size, length)
  dev <- tapply(inside, r$set_size, sum) - n * mean(inside)
  se <- sqrt(sum(dev^2)) / sum(n)
  sig <- r$p_adjust <= FDR_CUT
  cat(sprintf(
    paste0("adaptive, seed %d: %.0f s; %d significant (%d shared with exact), %d of them capped, ",
      "%d not stable, smallest p_adjust %.3g\n"),
    seeds[i], runs[[i]]$time, sum(sig), length(intersect(calls[[i]], called)),
    sum(r$resolution_limited & sig), sum(!r$decision_stable & sig), min(r$p_adjust)
  ))
  check(sprintf("seed %d: the exact p-value is inside the 95%% interval in %.1f%% of rows (SE %.1f)",
    seeds[i], 100 * mean(inside), 100 * se), abs(mean(inside) - 0.95) <= 4 * se)
  nles <- c("E_obs", "E_null", "NLES", "NLES_status")
  if (seeds[i] == 1L) {
    k <- match(r$pathway, ex$pathway)
    check("seed 1: NLES is byte-identical in both engines",
      identical(as.data.frame(ex[k, nles]), as.data.frame(r[nles])))
  }
}
ever <- unique(unlist(calls))
always <- Reduce(intersect, calls)
cat(sprintf("adaptive over %d seeds: %d significant in every seed, %d in any, %d calls that flip\n",
  length(seeds), length(always), length(ever), length(ever) - length(always)))
flip <- union(setdiff(ever, always), setdiff(union(ever, called), intersect(always, called)))
tab <- data.frame(
  pathway = flip, seeds_called = rowSums(sapply(calls, function(x) flip %in% x)),
  adaptive_fdr_min = apply(sapply(runs, function(r) r$res$p_adjust[match(flip, r$res$pathway)]), 1, min),
  adaptive_fdr_max = apply(sapply(runs, function(r) r$res$p_adjust[match(flip, r$res$pathway)]), 1, max),
  exact_fdr = ex$p_adjust[match(flip, ex$pathway)]
)
print(tab[order(tab$exact_fdr), ], row.names = FALSE, digits = 3)

# --- 3. direct sampling ---
both <- case_run(within(inp, ranked$weight <- NULL), 1L, arg$workers)
N <- nrow(inp$ranked)
L <- attr(both, "L_used")
if (anyDuplicated(inp$ranked$rank_stat)) stop("this comparison is written for a ranking without ties")
job <- lapply(split(both, both$set_size), function(d) {
  list(m = d$set_size[1], s = -d$neg_log10_mHG * log(10), p = d$p_value)
})
library(parallel)
cl <- start_workers(arg$workers, arg$lib)
z <- parLapplyLB(cl, job[order(-as.integer(names(job)))], function(j, N, L, B, stream) {
  RNGkind("Mersenne-Twister")
  set.seed(stream * j$m)
  hits <- numeric(length(j$s))
  for (n in rep(B / 8L, 8L)) {
    x <- OHG:::.mhg_draws(OHG:::.null_hits(N, j$m, n, L), j$m, N, L = L)$log_stat
    hits <- hits + vapply(j$s, function(v) sum(OHG:::.log_le(x, v)), numeric(1))
  }
  ok <- B * j$p > 5 & B * (1 - j$p) > 5 # normal approximation
  ((hits - B * j$p) / sqrt(B * j$p * (1 - j$p)))[ok]
}, N = N, L = L, B = arg$draws, stream = arg$stream, chunk.size = 1L)
stopCluster(cl)
n <- lengths(z)
all_z <- unlist(z)
se <- sqrt(sum((vapply(z, sum, numeric(1)) - n * mean(all_z))^2)) / sum(n)
check(sprintf(
  "direct sampling, %d draws, %d tails: mean z %.3f (SE %.3f), %.1f%% beyond 1.96, largest %.2f",
  arg$draws, length(all_z), mean(all_z), se, 100 * mean(abs(all_z) > 1.96), max(abs(all_z))
), abs(mean(all_z)) <= 4 * se && max(abs(all_z)) < 6)
set.seed(1)
one_z <- vapply(z[n > 0], function(v) v[sample.int(length(v), 1L)], numeric(1))
ks <- stats::ks.test(one_z, "pnorm")$p.value
check(sprintf("direct sampling, one tail per set size (%d): mean z %.3f, SD %.3f, %.1f%% beyond 1.96, KS p = %.2f",
  length(one_z), mean(one_z), stats::sd(one_z), 100 * mean(abs(one_z) > 1.96), ks), ks > 0.001)
saveRDS(list(exact = exact, times = c(exact = exact$time, exact_no_weight = bare$time,
  exact_1 = one$time, exact_1_no_weight = one_bare$time), runs = runs, seeds = seeds, table = tab),
  file.path(arg$out, "exact_vs_adaptive.rds"))
finish()
