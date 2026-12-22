# Why the p-values are exact: the exact calculation against the engine it replaced.
# Usage: Rscript exact_vs_adaptive.R --case=case_study.rds --adaptive_lib=path
#          --out=dir [--lib=path] [--workers=8] [--draws=16000]
#
# The previous engine estimated each p-value by adaptive permutation (Besag and Clifford
# 1991). Its code is kept under the git tag adaptive-engine; install it into a library of
# its own:
#   git archive adaptive-engine | tar -x -C dir && R CMD INSTALL --library=path dir
#
# On the ranking and gene sets of the case study this runs
#   1. the exact engine, with and without a weight, on 1 and on --workers processes;
#   2. the adaptive engine at its defaults, once per seed (one child process each, because
#      both builds are called OHG); a finished run is kept in <out>/ and used again if the
#      ranking, the gene sets, the arguments, the build and the number of workers are the same;
#   3. direct sampling: --draws random placements per set size from a generator of its own
#      (Mersenne-Twister, --stream sets the seeds), compared with the exact p-value of every
#      tail. Tails of one set size share their draws and move together, up to 300 of them,
#      so the share beyond 1.96 over all tails varies a lot between streams. One tail
#      per set size gives independent values; that is what is tested.
# The null draws of NLES come from other streams than in the adaptive build, so NLES agrees
# up to sampling error. (In the last build before that change it was byte-identical.)
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(script_dir, "common.R"))
arg <- parse_args(list(case = "", adaptive_lib = "", lib = "", workers = 8L,
  draws = 16000L, stream = 7919L, out = "", child_seed = 0L, key = ""))
if (!nzchar(arg$out)) {
  stop("--out is required: the saved runs hold the leading edges of the contrast, ",
    "so choose a directory outside the clone.")
}
source(file.path(script_dir, "case_inputs.R"))
inp <- readRDS(arg$case)$inputs
seeds <- SEEDS
run_file <- function(seed) file.path(arg$out, sprintf("adaptive_seed%d.rds", seed))
if (arg$child_seed > 0L) { # one adaptive run, with the adaptive build first in the library
  t <- system.time(r <- suppressWarnings(
    case_run(inp, arg$workers, utils::modifyList(CASE_ARGS, list(seed = arg$child_seed)))
  ))[["elapsed"]]
  stopifnot("p_ci_low" %in% names(r))
  saveRDS(list(res = r, time = t, key = arg$key), run_file(arg$child_seed))
  quit(status = 0L)
}
dir.create(arg$out, showWarnings = FALSE, recursive = TRUE)

# --- 1. exact ---
timed <- function(workers, weight = TRUE) {
  x <- inp
  if (!weight) x$ranked$weight <- NULL
  t <- system.time(r <- case_run(x, workers))[["elapsed"]]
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
build <- file.path(arg$adaptive_lib, "OHG", "R", "OHG.rdb")
key <- md5_of(list(inp$ranked, inp$sets, CASE_ARGS, arg$workers, tools::md5sum(build)[[1]]))
old_libs <- Sys.getenv("R_LIBS")
Sys.setenv(R_LIBS = arg$adaptive_lib) # for the workers of the child (system2(env = ) fails on Windows)
runs <- lapply(seeds, function(sd) {
  if (!file.exists(run_file(sd)) || !identical(readRDS(run_file(sd))$key, key)) {
    status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(
      file.path(script_dir, "exact_vs_adaptive.R"), paste0("--case=", arg$case),
      paste0("--lib=", arg$adaptive_lib), paste0("--out=", arg$out),
      paste0("--workers=", arg$workers), paste0("--child_seed=", sd), paste0("--key=", key)
    )))
    if (status != 0L) stop("adaptive run failed, seed ", sd)
  }
  readRDS(run_file(sd))
})
Sys.setenv(R_LIBS = old_libs)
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
  if (i == 1L) {
    k <- match(r$pathway, ex$pathway)
    ratio <- ex$E_null[k] / r$E_null
    check(sprintf("seed %d: the same E_obs and NLES_status in both engines, E_null within %.1f%% (median ratio %.4f)",
      seeds[i], 100 * max(abs(ratio - 1)), stats::median(ratio)),
    identical(ex$E_obs[k], r$E_obs) && identical(ex$NLES_status[k], r$NLES_status) &&
      abs(stats::median(ratio) - 1) < 0.01)
  }
}
ever <- unique(unlist(calls))
always <- Reduce(intersect, calls)
cat(sprintf("adaptive over %d seeds: %d significant in every seed, %d in any, %d calls that flip\n",
  length(seeds), length(always), length(ever), length(ever) - length(always)))
flip <- union(setdiff(ever, always), setdiff(union(ever, called), intersect(always, called)))
by_run <- function(f) matrix(vapply(seq_along(runs), f, numeric(length(flip))), nrow = length(flip))
fdr <- by_run(function(i) runs[[i]]$res$p_adjust[match(flip, runs[[i]]$res$pathway)])
tab <- data.frame(
  pathway = flip, seeds_called = rowSums(by_run(function(i) as.numeric(flip %in% calls[[i]]))),
  adaptive_fdr_min = apply(fdr, 1, min), adaptive_fdr_max = apply(fdr, 1, max),
  exact_fdr = ex$p_adjust[match(flip, ex$pathway)]
)
print(tab[order(tab$exact_fdr), ], row.names = FALSE, digits = 3)

# --- 3. direct sampling ---
both <- case_run(within(inp, ranked$weight <- NULL), arg$workers,
  utils::modifyList(CASE_ARGS, list(collapse_both = FALSE)))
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
  for (b in split(seq_len(B), ceiling(seq_len(B) / 2000))) {
    placed <- lapply(b, function(i) { # by definition: all m genes, then the cut at L
      pos <- sample.int(N, j$m)
      pos[pos <= L]
    })
    x <- OHG:::.mhg_draws(placed, j$m, N, L = L)$log_stat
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
