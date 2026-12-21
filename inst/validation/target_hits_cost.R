# Cost and seed stability of target_hits on the README case-study contrast.
# Usage: Rscript target_hits_cost.R --de=de.csv [--seeds=5] [--workers=10]
#          [--out=target_hits_cost.rds] [--lib=path]
#
# Settings: target_hits 10, 25, 50 and 100 at the default cap, and 100 with
# n_perm_max 5e5 and 1e6. For one seed all of them read the same null stream of each
# set size and differ only in where they stop, so one pass per seed that records the
# first 100 exceedance positions of every pathway (up to 1e6 draws) yields the exact
# result of every setting. On seed 1 each setting is also run through
# ohg_enrichment(collapse_both = TRUE): that gives the wall times, and its p-values,
# calls and stability flags must be identical to the ones derived from the pass.
#
# Results are saved after every step and a rerun resumes.
a <- commandArgs(FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", a, value = TRUE)[1])), "common.R"))
arg <- parse_args(list(de = "", seeds = 5L, workers = 10L, out = "target_hits_cost.rds", lib = ""))
source(file.path(script_dir, "case_inputs.R"))
inp <- case_inputs(arg$de)
N <- nrow(inp$ranked)
stopifnot("this shortcut needs an untied ranking" = !anyDuplicated(inp$ranked$rank_stat))
n_fam <- length(inp$sets)
cap0 <- max(1e5, ceiling(2 * n_fam / FDR_CUT))
settings <- data.frame(
  name = c("h10", "h25", "h50", "h100", "h100_5e5", "h100_1e6"),
  h = c(10L, 25L, 50L, 100L, 100L, 100L), cap = c(rep(cap0, 4), 5e5, 1e6)
)
x <- if (file.exists(arg$out)) readRDS(arg$out) else list(pass = list(), run = list())
x$meta <- list(OHG = as.character(utils::packageVersion("OHG")), msigdb = inp$msigdb,
  md5_ranked = inp$md5_ranked, md5_sets = inp$md5_sets, workers = arg$workers,
  n_genes = N, n_sets = n_fam, settings = settings)

quiet_run <- function(...) suppressMessages(suppressWarnings(case_run(inp, n_cores = arg$workers, ...)))
if (is.null(x$obs)) { # observed statistics of both tails; they do not depend on the seed
  r <- quiet_run(seed = 1L, target_hits = 10L)
  x$obs <- data.frame(r[c("pathway", "direction", "set_size", "neg_log10_mHG")])
  saveRDS(x, arg$out)
}
obs <- x$obs

# First 100 exceedance positions of every pathway of one set size, and its counts at
# each cap. Stops once all pathways have 100.
pass_size <- function(job) {
  set.seed(OHG:::.keyed_seed(job$seed, job$m), kind = "L'Ecuyer-CMRG")
  pos <- rep(list(integer(0)), length(job$obs))
  at_cap <- matrix(0L, length(job$obs), length(job$caps))
  done <- 0L
  while (done < max(job$caps) && any(lengths(pos) < 100L)) {
    n <- min(10000L, min(job$caps[job$caps > done]) - done)
    ls <- OHG:::.mhg_draws(OHG:::.null_hits(job$N, job$m, n, job$L), job$m, job$N, L = job$L)$log_stat
    for (i in which(lengths(pos) < 100L)) {
      pos[[i]] <- c(pos[[i]], done + which(OHG:::.log_le(ls, job$obs[i])))
    }
    done <- done + n
    if (done %in% job$caps) at_cap[, match(done, job$caps)] <- lengths(pos)
  }
  list(pos = lapply(pos, utils::head, 100L), at_cap = at_cap)
}
caps <- as.integer(sort(unique(settings$cap)))
sizes <- sort(unique(obs$set_size), decreasing = TRUE)
# as.integer: the engine's doubling schedule from its baseline of 2000 draws
drawn_to <- function(need, cap) {
  b <- 2000
  while (b < min(need, cap)) b <- min(2 * b, cap)
  b
}
derive <- function(pass, s) {
  h <- settings$h[s]; cap <- settings$cap[s]
  L <- vapply(pass$pos, function(p) if (length(p) >= h && p[h] <= cap) p[h] else NA_integer_, integer(1))
  c_cap <- pass$at_cap[, match(cap, caps)]
  res <- !is.na(L)
  p <- ifelse(res, h / L, (c_cap + 1) / (cap + 1))
  ci <- matrix(NA_real_, length(p), 2)
  ci[res, ] <- OHG:::.nb_interval(h, L[res])
  ci[!res, ] <- OHG:::.cp_interval(c_cap[!res], cap)
  f <- OHG:::.family_p(obs$pathway, p, ci[, 1], ci[, 2], obs$neg_log10_mHG, obs$direction)
  need <- tapply(ifelse(res, L, Inf), paste(obs$set_size, obs$direction), max)
  list(
    fam = data.frame(pathway = obs$pathway[f$keep], direction = obs$direction[f$keep], p = f$p,
      padj = stats::p.adjust(f$p, "BH", n = n_fam), capped = !res[f$keep],
      stable = OHG:::.decision_stable(f$lo, f$hi, "BH", n_fam, FDR_CUT)),
    draws = sum(vapply(need, drawn_to, numeric(1), cap = cap))
  )
}

cl <- start_workers(arg$workers, arg$lib)
for (sd in seq_len(arg$seeds)) {
  key <- paste0("s", sd)
  if (!is.null(x$pass[[key]])) next
  t0 <- proc.time()[[3]]
  jobs <- lapply(sizes, function(m) {
    list(N = N, m = m, L = as.integer(ceiling(MAX_CUTOFF_FRAC * N)), seed = sd, caps = caps,
      obs = -obs$neg_log10_mHG[obs$set_size == m] * log(10))
  })
  out <- parallel::parLapplyLB(cl, jobs, pass_size, chunk.size = 1L)
  pass <- list(pos = vector("list", nrow(obs)), at_cap = matrix(0L, nrow(obs), length(caps)))
  for (j in seq_along(sizes)) {
    i <- which(obs$set_size == sizes[j])
    pass$pos[i] <- out[[j]]$pos
    pass$at_cap[i, ] <- out[[j]]$at_cap
  }
  x$pass[[key]] <- lapply(stats::setNames(seq_len(nrow(settings)), settings$name), derive, pass = pass)
  saveRDS(x, arg$out)
  cat(sprintf("pass, seed %d: %.0f s\n", sd, proc.time()[[3]] - t0))
}
parallel::stopCluster(cl)

for (s in seq_len(nrow(settings))) {
  nm <- settings$name[s]
  if (is.null(x$run[[nm]])) {
    more <- if (settings$cap[s] == cap0) list() else list(n_perm_max = settings$cap[s])
    t <- system.time(r <- do.call(quiet_run, c(list(seed = 1L, collapse_both = TRUE,
      target_hits = settings$h[s]), more)))[["elapsed"]]
    f <- x$pass$s1[[nm]]$fam
    i <- match(r$pathway, f$pathway)
    x$run[[nm]] <- list(time = t, same = nrow(r) == nrow(f) && !anyNA(i) &&
      identical(r$p_value, f$p[i]) && identical(r$p_adjust, f$padj[i]) &&
      identical(r$direction, f$direction[i]) && identical(r$decision_stable, f$stable[i]) &&
      identical(r$resolution_limited, f$capped[i]))
    saveRDS(x, arg$out)
  }
  check(sprintf("%s: ohg_enrichment() on seed 1 equals the pass (%.0f s)", nm, x$run[[nm]]$time),
    x$run[[nm]]$same)
}

# --- table: calls are compared as pathway + direction -----------------------------------
jaccard <- function(a, b) {
  u <- length(union(a, b))
  if (u == 0L) 1 else length(intersect(a, b)) / u # no calls on either side: agreement
}
tab <- do.call(rbind, lapply(settings$name, function(nm) {
  runs <- lapply(x$pass, `[[`, nm)
  calls <- lapply(runs, function(r) with(r$fam[r$fam$padj <= FDR_CUT, ], paste(pathway, direction)))
  jac <- if (length(calls) > 1L) {
    utils::combn(length(calls), 2, function(i) jaccard(calls[[i[1]]], calls[[i[2]]]))
  } else NA
  any_call <- Reduce(union, calls); all_call <- Reduce(intersect, calls)
  m <- function(f) mean(vapply(runs, f, numeric(1)))
  data.frame(
    setting = nm, draws_M = m(function(r) r$draws) / 1e6, time_s = x$run[[nm]]$time,
    capped = m(function(r) sum(r$fam$capped)), calls_min = min(lengths(calls)),
    calls_max = max(lengths(calls)), in_all = length(all_call), in_any = length(any_call),
    flip = length(any_call) - length(all_call), jac_mean = mean(jac), jac_min = min(jac),
    capped_called = m(function(r) sum(r$fam$capped & r$fam$padj <= FDR_CUT)),
    unstable = m(function(r) sum(!r$fam$stable)),
    unstable_called = m(function(r) sum(!r$fam$stable & r$fam$padj <= FDR_CUT))
  )
}))
cat(sprintf("\n%d genes, %d sets, %d seeds, default cap %.0f; draws are millions per run, summed over set sizes and tails; time_s is seed 1 alone\n",
  N, n_fam, length(x$pass), cap0))
print(tab, digits = 3, row.names = FALSE)
x$table <- tab
saveRDS(x, arg$out)
finish()
