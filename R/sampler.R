# The sampling engine behind ohg_enrichment(). Internal.
#
# The unit of work is a group: all tested pathways of one set size in one
# orientation, which share one stream of null draws. Both methods run through it:
# "adaptive" ramps a group from its baseline to the cap until every pathway has
# target_hits exceedances; "permutation" is a single round of n_perm draws.
#
# Workers run the top-level functions .prep_size() and .sampling_block() on
# arguments that hold only what they read. A closure defined inside
# ohg_enrichment() would carry that call's whole frame (ranked list, all gene sets,
# all groups) to every multisession worker.

# Observed statistics of the pathways of one set size, for each orientation in
# `lists` (ranked list and tie boundaries). Returns one record per orientation with
# at least one pathway that has an eligible leading edge. The scan reads the whole
# list once per pathway, so it runs on the workers, one size per task. Internal.
.prep_size <- function(sets_m, m, lists, N, L, X) {
  out <- list()
  for (d in seq_along(lists)) {
    stats <- lapply(sets_m, function(set) {
      .observed_stat(lists[[d]]$rg, set$genes, N, lists[[d]]$boundaries, L, X)
    })
    keep <- unname(which(vapply(stats, function(s) s$overlap >= 1L, logical(1))))
    if (length(keep) == 0L) next
    out <- c(out, list(list(
      m = m, d = d, pathway = names(sets_m)[keep], stats = unname(stats[keep])
    )))
  }
  out
}

# Exceedances of each observed log statistic among a block of null log statistics,
# and the global index of the draw at which a pathway reaches `target_hits`.
# `c_prev` counts the exceedances before the block, `L_hit` holds the stopping draws
# already known (NA while a pathway is open; those already set are kept) and
# `b_prev` is the number of draws before the block. Internal.
.count_exceedances <- function(log_stat_b, obs, c_prev, L_hit, b_prev, target_hits) {
  for (i in seq_along(obs)) {
    hits <- .log_le(log_stat_b, obs[i])
    if (is.na(L_hit[i])) {
      at <- which(hits)
      need <- target_hits - c_prev[i]
      if (length(at) >= need) L_hit[i] <- b_prev + at[need]
      c_prev[i] <- c_prev[i] + length(at)
    } else {
      c_prev[i] <- c_prev[i] + sum(hits)
    }
  }
  list(c = c_prev, L_hit = L_hit)
}

# Draw the next `n_new` permutations of one set size and score them for every group
# in the job. Groups are put into one job only when their next block of draws is
# identical (see .bundle_groups), so it is drawn once. The stream opens at `seed`
# or resumes from `rng_state`; the draws are made in chunks, which bounds the memory
# of one block and does not change the stream. Leading edges are needed only for
# groups that name a weight vector (`w`, an index into `weights`: the NLES null of the
# first round); without them the cheaper .null_log_stats() is used. `weights` is an
# argument of its own because it is the same for all jobs, so it reaches each worker
# once. Returns the new stream state and, per group, the
# updated counts, stopping draws and new null magnitudes. Internal.
.sampling_block <- function(job, weights = NULL) {
  if (is.null(job$rng_state)) {
    set.seed(job$seed)
  } else {
    assign(".Random.seed", job$rng_state, envir = .GlobalEnv)
  }
  gs <- job$groups
  with_edges <- !all(vapply(gs, function(g) is.null(g$w), logical(1)))
  E_b <- lapply(gs, function(g) list())
  chunk <- .null_chunk(job$N, job$m, job$L)
  done <- 0L
  while (done < job$n_new) {
    n <- min(job$n_new - done, chunk)
    if (with_edges) {
      nb <- .null_draws(job$N, job$m, n, job$block_end, job$L, job$X)
      log_stat_b <- vapply(nb, `[[`, numeric(1), "log_stat")
    } else {
      log_stat_b <- .null_log_stats(job$N, job$m, n, job$block_end, job$L, job$X)
    }
    for (i in seq_along(gs)) {
      g <- gs[[i]]
      gs[[i]][c("c", "L_hit")] <- .count_exceedances(
        log_stat_b, g$obs, g$c, g$L_hit, job$b_used + done, job$target_hits
      )
      if (!is.null(g$w)) {
        E_b[[i]] <- c(E_b[[i]], list(
          .eb_from_leidx(lapply(nb, `[[`, "le_idx"), weights[[g$w]], job$robust)
        ))
      }
    }
    done <- done + n
  }
  list(
    rng_state = get(".Random.seed", envir = .GlobalEnv),
    groups = Map(function(g, e) {
      list(c = g$c, L_hit = g$L_hit, E_b = if (is.null(g$w)) NULL else unlist(e))
    }, gs, E_b)
  )
}

# Partition the groups `active` into bundles whose next block of draws is
# identical: same set size, same draws so far, same tie blocks and same stream
# state. The two orientations of an untied ranking always qualify until one of them
# has resolved, which halves the cost of direction = "both". Internal.
.bundle_groups <- function(groups, active) {
  bundles <- list()
  for (gi in active) {
    g <- groups[[gi]]
    hit <- 0L
    for (bi in seq_along(bundles)) {
      h <- groups[[bundles[[bi]][1L]]]
      if (h$m == g$m && h$b_used == g$b_used && h$b0 == g$b0 &&
        identical(h$block_end, g$block_end) && identical(h$rng_state, g$rng_state)) {
        hit <- bi
        break
      }
    }
    if (hit > 0L) {
      bundles[[hit]] <- c(bundles[[hit]], gi)
    } else {
      bundles <- c(bundles, list(gi))
    }
  }
  bundles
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

# Run every group to its stopping point. `groups` are .prep_size() records with
# `block_end` and the baseline `b0` added, `weights` holds one weight vector per
# orientation (NULL without weights), and `map` is lapply() or its parallel twin on
# `workers` processes. A group draws while one of its pathways is still short of
# target_hits, first b0 draws, then doubling its total up to `b_max`. Which rounds
# are drawn never affects a pathway's stopping draw, only when it is found. The NLES
# null E_b holds the first round only: its size must not depend on how long the
# group kept drawing, i.e. on the results. Internal.
.run_groups <- function(groups, weights, N, L, X, seed, target_hits, b_max, robust,
                        map = lapply, workers = 1L) {
  groups <- lapply(groups, function(g) {
    k <- length(g$pathway)
    c(g, list(
      obs = vapply(g$stats, `[[`, numeric(1), "log_stat"), b_used = 0L,
      c = integer(k), L_hit = rep(NA_integer_, k)
    ))
  })
  repeat {
    active <- which(vapply(groups, function(g) {
      anyNA(g$L_hit) && g$b_used < b_max
    }, logical(1)))
    if (length(active) == 0L) break
    bundles <- .bundle_groups(groups, active)
    jobs <- lapply(bundles, function(b) {
      g1 <- groups[[b[1L]]]
      # in double arithmetic, so that doubling cannot overflow
      target <- if (g1$b_used == 0L) g1$b0 else min(2 * as.double(g1$b_used), b_max)
      list(
        N = N, m = g1$m, L = L, X = X, block_end = g1$block_end,
        seed = .keyed_seed(seed, g1$m), rng_state = g1$rng_state,
        b_used = g1$b_used, n_new = as.integer(target) - g1$b_used,
        target_hits = target_hits, robust = robust,
        groups = lapply(groups[b], function(g) {
          list(obs = g$obs, c = g$c, L_hit = g$L_hit, 
            w = if (g$b_used == 0L && !is.null(weights)) g$d)
        })
      )
    })
    # a draw costs about 20 us for the permutation and 0.3 us per hit in the top L
    cost <- vapply(jobs, function(j) j$n_new * (60 + .top_hits(N, j$m, L)), numeric(1))
    o <- .balance_jobs(cost, workers)
    first <- any(vapply(groups[active], function(g) g$b_used == 0L, logical(1)))
    drawn <- vector("list", length(jobs))
    drawn[o] <- map(jobs[o], .sampling_block, weights = if (first) weights)
    for (j in seq_along(bundles)) {
      for (k in seq_along(bundles[[j]])) {
        gi <- bundles[[j]][k]
        new <- drawn[[j]]$groups[[k]]
        groups[[gi]]$c <- new$c
        groups[[gi]]$L_hit <- new$L_hit
        if (groups[[gi]]$b_used == 0L) groups[[gi]]$E_b <- new$E_b
        groups[[gi]]$b_used <- groups[[gi]]$b_used + jobs[[j]]$n_new
        groups[[gi]]$rng_state <- drawn[[j]]$rng_state
      }
    }
  }
  groups
}

# Result rows of one finished group. A pathway with target_hits exceedances is
# resolved under "adaptive": p = target_hits / L_hit (Besag and Clifford 1991), with
# the exact negative-binomial interval. Otherwise the group ran to the cap and
# p = (c + 1) / (b_used + 1), the fixed-B estimate, flagged resolution_limited; the
# same estimate is used throughout under "permutation". Do NOT use it for a resolved
# pathway: it is valid only for a number of draws chosen beforehand. n_exceed counts
# over all draws of the group, which go on after a pathway has resolved while a
# sibling is open. Internal.
.group_rows <- function(g, ctx, adaptive, target_hits, summ) {
  short <- g$c < target_hits
  resolved <- adaptive & !short
  p <- (g$c + 1) / (g$b_used + 1)
  p[resolved] <- target_hits / g$L_hit[resolved]
  ci <- matrix(NA_real_, length(p), 2L)
  if (adaptive) {
    ci[resolved, ] <- .nb_interval(target_hits, g$L_hit[resolved])
    ci[short, ] <- .cp_interval(g$c[short], g$b_used)
  }
  lapply(seq_along(p), function(i) {
    st <- g$stats[[i]]
    .result_row(
      g$pathway[i], ctx$label, g$m, st, ctx$rg, ctx$rs,
      .nles_from_summary(st$le_idx, ctx$w, ctx$dir_sign, summ),
      p_value = p[i], n_perm_used = g$b_used, n_exceed = g$c[i],
      resolution_limited = short[i],
      L_hit = if (resolved[i]) g$L_hit[i] else NA_integer_,
      p_ci_low = ci[i, 1L], p_ci_high = ci[i, 2L]
    )
  })
}
