test_that("infer_direction: signed => both, non-negative/NULL => up", {
  expect_identical(infer_direction(c(3, 1, -1, -4)), "both")
  expect_identical(infer_direction(c(5, 4, 3, 1)), "up")
  expect_identical(infer_direction(NULL), "up")
})

test_that("infer_direction: all-negative => down (signal sits at the bottom)", {
  # A signed statistic that never crosses zero (every gene down-regulated) puts
  # its strongest genes at the bottom of the descending sort, so the meaningful
  # tail is the bottom -- defaulting to "up" would test the weakest genes.
  expect_identical(infer_direction(c(-1, -2, -4)), "down")
  expect_identical(infer_direction(c(0, -1, -3)), "down") # zeros don't count as positive
  expect_identical(infer_direction(c(0, 0, 0)), "up") # no negatives => still "up"
})

test_that("inferred all-negative direction finds bottom enrichment by default", {
  ranked <- paste0("g", 1:200)
  rs <- seq(-1, -200) # strictly decreasing, all negative => default "down"
  sets <- list(TOP = ranked[1:12], BOTTOM = ranked[189:200])
  res <- ohg_enrichment_quiet(ranked, sets, rank_stat = rs, n_perm = 500L, seed = 1)
  # default inference must pick the down tail, where BOTTOM is strongly enriched
  expect_false("up" %in% res$direction)
  expect_lt(res$p_value[res$pathway == "BOTTOM"][1], 0.05)
})

test_that("explicit direction always overrides inference", {
  expect_identical(infer_direction(c(3, -1), supplied = "up"), "up")
  expect_identical(infer_direction(c(5, 4), supplied = "both"), "both")
})

test_that("down == up on the reversed list; both pools one adjustment", {
  set.seed(3)
  ranked <- paste0("g", 1:200)
  rs <- seq(100, -99) # signed, strictly decreasing
  sets <- list(TOP = ranked[1:12], BOTTOM = ranked[189:200])

  dn <- ohg_enrichment_quiet(ranked, sets,
    rank_stat = rs, direction = "down",
    n_perm = 500L, seed = 1
  )
  # The down run is the up run on reversed inputs: BOTTOM is strongly enriched down.
  expect_lt(dn$p_value[dn$pathway == "BOTTOM"][1], 0.05)

  both <- ohg_enrichment_quiet(ranked, sets,
    rank_stat = rs, direction = "both",
    n_perm = 500L, seed = 1
  )
  expect_true(all(c("up", "down") %in% both$direction))
  # One pooled BH adjustment over BOTH tails, with the family counting every
  # tested hypothesis (each kept pathway x each direction). TOP enriches up but
  # not down, and BOTTOM the reverse, so the TOP-down and BOTTOM-up tails are
  # tested null results (p = 1) dropped from the output -- they still belong in
  # the family, hence n = 2 * kept, not the emitted-row count.
  kept <- length(prune_gene_sets(coerce_gene_sets(sets), ranked, 3L, length(ranked))$kept)
  expect_equal(both$p_adjust, stats::p.adjust(both$p_value, "BH", n = 2L * kept))
})

test_that("both-direction rows match separate up/down runs (shared-null safety)", {
  ranked <- paste0("g", 1:200)
  rs <- seq(100, -99) # distinct => up and down share boundaries
  sets <- list(TOP = ranked[1:12], BOTTOM = ranked[189:200])

  # p-values match only without refinement: with it, a pathway's p can depend on
  # the rest of the family, which differs between a "both" run and one tail.
  run <- function(direction) {
    ohg_enrichment_quiet(ranked, sets,
      rank_stat = rs, direction = direction, weight = abs(rs), n_perm = 1200L,
      seed = 1, h_max = 10L
    )
  }
  both <- run("both")
  up <- run("up")
  dn <- run("down")

  bu <- both[both$direction == "up", ]
  bd <- both[both$direction == "down", ]
  expect_equal(bu$p_value[order(bu$pathway)], up$p_value[order(up$pathway)])
  expect_equal(bd$p_value[order(bd$pathway)], dn$p_value[order(dn$pathway)])
  # effect axis too: null reuse must not corrupt direction-specific E_obs / NLES
  expect_equal(bd$E_obs[order(bd$pathway)], dn$E_obs[order(dn$pathway)])
  expect_equal(bd$NLES_signed[order(bd$pathway)], dn$NLES_signed[order(dn$pathway)])

  # With refinement on, draws and the NLES axis still match the separate runs.
  run_on <- function(direction) {
    ohg_enrichment_quiet(ranked, sets,
      rank_stat = rs, direction = direction, weight = abs(rs), n_perm = 1200L,
      seed = 1
    )
  }
  both_on <- run_on("both")
  dn_on <- run_on("down")
  bd_on <- both_on[both_on$direction == "down", ]
  for (col in c("E_obs", "E_null", "NLES", "NLES_z")) {
    expect_identical(bd_on[[col]][order(bd_on$pathway)], dn_on[[col]][order(dn_on$pathway)])
  }
})

test_that("collapse_both keeps the more significant direction with a x2 penalty", {
  set.seed(8)
  ranked <- paste0("g", 1:200)
  rs <- seq(100, -99)
  sets <- list(TOP = ranked[1:12], BOTTOM = ranked[189:200])

  both <- ohg_enrichment_quiet(ranked, sets,
    rank_stat = rs, direction = "both", n_perm = 500L, seed = 1
  )
  coll <- ohg_enrichment_quiet(ranked, sets,
    rank_stat = rs, direction = "both", collapse_both = TRUE,
    n_perm = 500L, seed = 1
  )

  # one row per pathway after collapsing
  expect_equal(nrow(coll), length(unique(coll$pathway)))
  expect_setequal(coll$pathway, c("TOP", "BOTTOM"))

  # collapsed p_value is the per-pathway minimum, x2-penalized and capped at 1
  best <- dplyr::summarise(both, p = min(p_value), .by = pathway)
  expected <- pmin(1, best$p[match(coll$pathway, best$pathway)] * 2)
  expect_equal(coll$p_value, expected)
})

test_that("direction column is always present, naming the tested end", {
  set.seed(5)
  ranked <- paste0("g", 1:120)
  res_both <- ohg_enrichment_quiet(ranked, list(S = ranked[1:10]),
    rank_stat = seq(60, -59), n_perm = 300L, seed = 1
  )
  expect_true("direction" %in% names(res_both))

  res_up <- ohg_enrichment_quiet(ranked, list(S = ranked[1:10]),
    rank_stat = seq(120, 1), n_perm = 300L, seed = 1
  )
  expect_true(all(res_up$direction == "up"))
})

test_that("sign(NLES_signed) matches direction; down mirrors up on the reversed list", {
  set.seed(21)
  N <- 300L
  genes <- paste0("g", seq_len(N))
  rs <- rnorm(N)
  w <- abs(rnorm(N))
  top <- genes[order(rs, decreasing = TRUE)]
  bot <- rev(top)
  sets <- list(T1 = top[1:10], T2 = top[c(1:5, 100:110)], B1 = bot[1:12],
               R1 = sample(genes, 15))
  both <- ohg_enrichment_quiet(genes, sets,
    rank_stat = rs, weight = w, direction = "both", method = "permutation",
    n_perm = 1500L, min_perm_nles = 500L, seed = 3
  )
  ok <- both$NLES_status == "ok" & both$NLES > 0
  expect_true(any(ok))
  expect_identical(
    sign(both$NLES_signed[ok]),
    ifelse(both$direction[ok] == "up", 1, -1)
  )
  expect_identical(both$NLES < 1, both$NLES_z < 0)

  # Reversing rank_stat swaps the ends: the down rows of the reversed run equal
  # the up rows of the original run, with the opposite sign.
  rev_run <- ohg_enrichment_quiet(genes, sets,
    rank_stat = -rs, weight = w, direction = "both", method = "permutation",
    n_perm = 1500L, min_perm_nles = 500L, seed = 3
  )
  up <- both[both$direction == "up", ]
  dn <- rev_run[rev_run$direction == "down", ]
  up <- up[order(up$pathway), ]
  dn <- dn[order(dn$pathway), ]
  expect_identical(dn$pathway, up$pathway)
  expect_identical(dn$p_value, up$p_value)
  expect_identical(dn$hits, up$hits)
  expect_identical(dn$NLES, up$NLES)
  expect_identical(dn$NLES_signed, -up$NLES_signed)
})

test_that("collapse_both picks the smaller raw p before clipping at 1", {
  N <- 100L
  genes <- paste0("g", seq_len(N))
  rs <- seq(N, 1) - 50.5 # crosses zero
  # both tails weak (p > 0.5); down is the smaller one
  sets <- list(S = genes[c(13, 40, 48, 81, 89)])
  both <- ohg_enrichment_quiet(genes, sets,
    rank_stat = rs, direction = "both", method = "permutation",
    n_perm = 500L, min_set_size = 1L, max_cutoff_frac = 1, seed = 1
  )
  coll <- ohg_enrichment_quiet(genes, sets,
    rank_stat = rs, direction = "both", method = "permutation",
    n_perm = 500L, min_set_size = 1L, max_cutoff_frac = 1, seed = 1,
    collapse_both = TRUE
  )
  best <- both[which.min(both$p_value), ]
  expect_identical(best$direction, "down") # the row that comes second
  expect_identical(coll$direction, best$direction)
  expect_identical(coll$hits, best$hits)
  expect_identical(coll$p_value, min(1, best$p_value * 2))
})

test_that("hit sign counts show the genes' signs, whatever the tested end", {
  # rank_stat = c(1, -(1:99)): a set at ranks 2-9 sits at the top of the list
  # ("up") although every one of its genes has a negative rank_stat.
  genes <- paste0("g", 1:100)
  rs <- c(1, -(1:99))
  sets <- list(NEG_TOP = genes[2:9], MIXED = genes[c(1:4, 50)])
  r <- ohg_enrichment_quiet(genes, sets,
    rank_stat = rs, direction = "up",
    method = "permutation", n_perm = 500L, seed = 1
  )
  nt <- r[r$pathway == "NEG_TOP", ]
  expect_identical(nt$direction, "up")
  expect_identical(c(nt$hits_pos, nt$hits_neg, nt$hits_zero), c(0L, nt$overlap, 0L))
  expect_identical(r$hits_pos + r$hits_neg + r$hits_zero, r$overlap)
  expect_identical(lengths(r$hits), r$overlap)
  # zero rank_stat and no rank_stat
  r0 <- ohg_enrichment_quiet(genes, list(Z = genes[1:6]),
    rank_stat = c(rep(0, 10), -(1:90)), direction = "up",
    method = "permutation", n_perm = 300L, seed = 1
  )
  expect_identical(r0$hits_zero, r0$overlap)
  rn <- ohg_enrichment_quiet(genes, list(Z = genes[1:6]),
    method = "permutation", n_perm = 300L, seed = 1
  )
  expect_true(is.na(rn$hits_pos) && is.na(rn$hits_neg) && is.na(rn$hits_zero))
})

test_that("hits is a list column of ids in rank order from the tested end", {
  genes <- paste0("g", 1:60)
  r <- ohg_enrichment_quiet(genes, list(B = genes[c(60, 58, 57, 30)]),
    direction = "down", method = "permutation", n_perm = 300L, seed = 1
  )
  expect_type(r$hits, "list")
  expect_identical(r$hits[[1]], c("g60", "g58", "g57"))
  expect_identical(vapply(r$hits, paste, "", collapse = ";"), "g60;g58;g57")
})

test_that("tied_tails marks a collapsed pathway whose two tails tie", {
  genes <- paste0("g", 1:40)
  sets <- list(MIRROR = genes[c(1, 2, 4, 37, 39, 40)], TOP = genes[1:5])
  coll <- ohg_enrichment_quiet(genes, sets,
    direction = "both", collapse_both = TRUE,
    method = "permutation", n_perm = 200L, seed = 3
  )
  expect_identical(coll$tied_tails[coll$pathway == "MIRROR"], TRUE)
  expect_identical(coll$tied_tails[coll$pathway == "TOP"], FALSE)
  both <- ohg_enrichment_quiet(genes, sets,
    direction = "both", method = "permutation", n_perm = 200L, seed = 3
  )
  expect_true(all(is.na(both$tied_tails)))
  expect_type(both$tied_tails, "logical")
})
