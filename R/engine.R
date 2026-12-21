# The engine behind ohg_enrichment(). Internal.
#
# The unit of work is a group: all tested pathways of one set size in one orientation.
# They share the null distribution, so their exact p-values come from one pass, and, with
# weights, the null draws behind NLES.
#
# Workers run the top-level function .score_job() on arguments that hold only what it
# reads. A closure defined inside ohg_enrichment() would carry that call's whole frame
# (ranked list, all gene sets, all groups) to every multisession worker.

# The groups to score: one record per set size and direction with at least one pathway
# that has an eligible leading edge, holding the observed statistics of those pathways.
# `sets` are the positions from .match_sets(), `ctxs` the directions from .run_context()
# with their `block_end`. `d` is the index of the direction. Internal.
.observed_groups <- function(sets, ctxs, N, L, X) {
  groups <- list()
  for (i in split(seq_along(sets), lengths(sets))) {
    m <- length(sets[[i[1L]]])
    for (d in seq_along(ctxs)) {
      stats <- lapply(sets[i], function(pos) {
        if (ctxs[[d]]$label == "down") pos <- N + 1L - rev(pos)
        .mhg_core_pos(pos, m, N, ctxs[[d]]$block_end, L, X)
      })
      stats <- stats[vapply(stats, function(s) s$overlap >= 1L, logical(1))]
      if (length(stats) == 0L) next
      groups <- c(groups, list(list(
        m = m, d = d, pathway = names(stats), stats = unname(stats)
      )))
    }
  }
  groups
}

# The exact p-values of one job and, with weights, the null magnitudes behind its NLES. A
# job holds the groups of one set size that share their tie blocks (see .bundle_groups()),
# so one pass gives the p-values of all of them and one set of draws serves their nulls.
# The p-values use no random numbers. The `n_perm` draws open the stream at `seed` and are
# made in chunks, which bounds the memory and does not change the stream. `block_ends` and
# `weights` hold one vector per direction (or NULL); they are the same for all jobs, so as
# arguments of their own they reach each worker once. Returns, per group, `p` and `E_b`
# (NULL without weights). Internal.
.score_job <- function(job, block_ends, weights = NULL) {
  gs <- job$groups
  block_end <- block_ends[[gs[[1L]]$d]]
  obs <- lapply(gs, `[[`, "obs")
  p <- .exact_p(unlist(obs), job$m, job$N, job$L, job$X, block_end)
  p <- split(p, rep.int(seq_along(gs), lengths(obs)))
  E_b <- lapply(gs, function(g) list())
  if (!is.null(weights)) {
    set.seed(job$seed)
    chunk <- .null_chunk(job$N, job$m, job$L)
    done <- 0L
    while (done < job$n_perm) {
      n <- min(job$n_perm - done, chunk)
      null <- .mhg_draws(
        .null_hits(job$N, job$m, n, job$L), job$m, job$N, block_end,
        L = job$L, X = job$X
      )
      for (i in seq_along(gs)) {
        E_b[[i]] <- c(E_b[[i]], list(.eb_from_draws(null, weights[[gs[[i]]$d]], job$robust)))
      }
      done <- done + n
    }
  }
  Map(function(p, e) list(p = p, E_b = unlist(e)), unname(p), E_b)
}

# Partition the groups into bundles that share their null distribution: the same set size
# and the same tie blocks. The two directions of an untied ranking always do, which halves
# the cost of direction = "both". Internal.
.bundle_groups <- function(groups, block_ends) {
  same_blocks <- length(unique(block_ends)) == 1L
  key <- vapply(groups, function(g) paste(g$m, if (same_blocks) "" else g$d), character(1))
  unname(split(seq_along(groups), factor(key, levels = unique(key))))
}

# An order of the jobs that gives contiguous, equally long chunks about the same
# work. The parallel map hands each worker one such chunk, and jobs come sorted by
# set size: without this one worker gets all the large sets and the others wait. The
# jobs are dealt out from the most to the least expensive, back and forth over the
# workers. `cost` only has to rank them. Internal.
.balance_jobs <- function(cost, workers) {
  n <- length(cost)
  if (workers <= 1L || n <= workers) {
    return(seq_len(n))
  }
  turn <- (seq_len(n) - 1L) %/% workers
  seat <- (seq_len(n) - 1L) %% workers
  bin <- ifelse(turn %% 2L == 0L, seat, workers - 1L - seat)
  order(cost, decreasing = TRUE)[order(bin, turn)]
}

# The jobs of a run, one per bundle of groups. `groups` come from .observed_groups().
# Internal.
.make_jobs <- function(groups, bundles, N, L, X, seed, n_perm, robust) {
  lapply(bundles, function(b) {
    m <- groups[[b[1L]]]$m
    list(
      N = N, m = m, L = L, X = X, seed = if (!is.null(seed)) .keyed_seed(seed, m),
      n_perm = n_perm, robust = robust,
      groups = lapply(groups[b], function(g) {
        list(d = g$d, obs = vapply(g$stats, `[[`, numeric(1), "log_stat"))
      })
    )
  })
}

# Score all groups: adds the exact p-values `p` and the null magnitudes `E_b` to each.
# `block_ends` and `weights` (NULL without weights) hold one vector per direction, `map` is
# lapply() or its parallel twin on `workers` processes. Internal.
.score_groups <- function(groups, bundles, jobs, block_ends, weights, map = lapply,
                          workers = 1L) {
  o <- .balance_jobs(vapply(jobs, `[[`, integer(1), "m"), workers)
  scored <- vector("list", length(jobs))
  scored[o] <- map(jobs[o], .score_job, block_ends = block_ends, weights = weights)
  scored <- unlist(scored, recursive = FALSE)
  groups[unlist(bundles)] <- Map(c, groups[unlist(bundles)], scored)
  groups
}

# Result rows of one scored group. Internal.
.group_rows <- function(g, ctx, summ) {
  lapply(seq_along(g$p), function(i) {
    st <- g$stats[[i]]
    .result_row(
      g$pathway[i], ctx$label, g$m, st, ctx$rg, ctx$rs,
      .nles_from_summary(st$le_idx, ctx$w, ctx$dir_sign, summ), p_value = g$p[i]
    )
  })
}
