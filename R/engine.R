# The engine behind ohg_enrichment(). Internal.
#
# The unit of work is a group: all tested pathways of one set size in one orientation.
# They share the null distribution, so their exact p-values come from one pass, and, with
# weights, the null draws behind NLES.
#
# Workers run the top-level function .score_jobs() on arguments that hold only what it
# reads. A closure defined inside ohg_enrichment() would carry that call's whole frame
# (ranked list, all gene sets, all groups) to every worker.

# The groups to score: one record per set size and direction with at least one pathway
# that has an eligible leading edge, holding the observed statistics of those pathways
# (`log_stat`, `cutoff`, `overlap` and the positions `le_idx`). `sets` are the positions
# from .match_sets(), `ctxs` the directions from .run_context(). `d` is the index of the
# direction. Internal.
.observed_groups <- function(sets, ctxs, N, L, X) {
  groups <- list()
  for (i in split(seq_along(sets), lengths(sets))) {
    m <- length(sets[[i[1L]]])
    for (d in seq_along(ctxs)) {
      hits <- lapply(sets[i], function(pos) {
        pos <- .from_end(pos, N, ctxs[[d]]$label)
        pos[pos <= L]
      })
      x <- .mhg_draws(hits, m, N, ctxs[[d]]$block_end, L, X)
      on <- which(x$overlap > 0L)
      if (length(on) == 0L) next
      groups <- c(groups, list(list(
        m = m, d = d, pathway = names(sets)[i[on]], log_stat = x$log_stat[on],
        cutoff = x$cutoff[on], overlap = x$overlap[on],
        le_idx = unname(split(x$pos, x$draw))
      )))
    }
  }
  groups
}

# The jobs of a run. A job holds the groups of one set size that share their tie blocks,
# so one pass gives the p-values of all of them and one set of draws serves their nulls.
# The two directions of an untied ranking always do, which halves the cost of
# direction = "both". `groups` come from .observed_groups(), `streams` from
# .size_streams(). Internal.
.make_jobs <- function(groups, block_ends, streams = NULL) {
  same_blocks <- length(unique(block_ends)) == 1L
  key <- vapply(groups, function(g) paste(g$m, if (same_blocks) "" else g$d), character(1))
  lapply(unname(split(seq_along(groups), factor(key, levels = unique(key)))), function(i) {
    m <- groups[[i[1L]]]$m
    list(
      index = i, m = m, stream = streams[[as.character(m)]],
      groups = lapply(groups[i], `[`, c("d", "log_stat"))
    )
  })
}

# The exact p-values of one job and, with weights, the null summary behind its NLES.
# `run` holds what all jobs share: N, L, X, n_perm, robust, min_perm_nles, and block_ends
# and weights with one vector per direction (weights is NULL without them). The p-values
# use no random numbers. The draws come from the stream of the job: first the number of hits
# in the top L of all n_perm draws, then their positions, in chunks that bound the memory
# and do not change the stream. Returns, per group, `p` and `nles`, the value of
# .nles_null_summary() (NULL without weights). Internal.
.score_job <- function(job, run) {
  gs <- job$groups
  block_end <- run$block_ends[[gs[[1L]]$d]]
  obs <- lapply(gs, `[[`, "log_stat")
  p <- .exact_p(unlist(obs), job$m, run$N, run$L, run$X, block_end)
  p <- unname(split(p, rep.int(seq_along(gs), lengths(obs))))
  if (is.null(run$weights)) {
    return(lapply(p, function(p) list(p = p, nles = NULL)))
  }
  assign(".Random.seed", job$stream, envir = .GlobalEnv)
  counts <- .null_counts(run$N, job$m, run$n_perm, run$L)
  E_b <- lapply(split(counts, .null_chunks(counts)), function(k) {
    null <- .mhg_draws(.null_hits(k, run$L), job$m, run$N, block_end, run$L, run$X)
    lapply(gs, function(g) .eb_from_draws(null, run$weights[[g$d]], run$robust))
  })
  lapply(seq_along(gs), function(i) {
    e <- unlist(lapply(E_b, `[[`, i), use.names = FALSE)
    list(p = p[[i]], nles = .nles_null_summary(e, run$robust, run$min_perm_nles))
  })
}

# What one worker runs. Internal.
.score_jobs <- function(jobs, run) lapply(jobs, .score_job, run = run)

# Deal the jobs to the workers: one vector of job numbers per worker, all with about the
# same work. The jobs are dealt from the most to the least expensive, back and forth over
# the workers. `cost` only has to rank them. Internal.
.balance_jobs <- function(cost, workers) {
  i <- seq_along(cost) - 1L
  seat <- i %% workers
  bin <- ifelse((i %/% workers) %% 2L == 0L, seat, workers - 1L - seat)
  unname(split(order(cost, decreasing = TRUE), bin))
}

# lapply(work, .score_jobs, run) with one process per element of `work`. The workers are
# started for this call and stopped after it. They get the library paths of the session,
# which find the installed package. Internal.
.on_workers <- function(work, run) {
  cl <- parallel::makePSOCKcluster(length(work))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl, eval, call(".libPaths", .libPaths()), envir = .GlobalEnv)
  parallel::clusterApply(cl, work, .score_jobs, run = run)
}

# Score all groups: adds the exact p-values `p` and the null summary `nles` to each.
# Internal.
.score_groups <- function(groups, jobs, run, workers) {
  # The exact pass costs about m per distinct score; the draws, when there are weights,
  # cost about m per job and dominate.
  cost <- vapply(jobs, function(j) {
    scores <- unique(unlist(lapply(j$groups, `[[`, "log_stat")))
    j$m * if (is.null(run$weights)) length(scores) else 1
  }, numeric(1))
  bins <- .balance_jobs(cost, workers)
  work <- lapply(bins, function(b) jobs[b])
  scored <- if (workers > 1L) .on_workers(work, run) else lapply(work, .score_jobs, run = run)
  scored <- unlist(unlist(scored, recursive = FALSE), recursive = FALSE)
  index <- unlist(lapply(jobs[unlist(bins)], `[[`, "index"))
  groups[index] <- Map(c, groups[index], scored)
  groups
}
