# Byte-identity regression guard for the adaptive engine output. The goldens are a
# snapshot of run_redraw_fixture() on the current build; if a change alters
# observable output they fail, flagging it for review. (Originally created to prove
# the finalize-redraw elimination changed nothing; regenerated after the accept-gate
# removal, which legitimately changed one fixture pathway -- a single-pathway group
# the gate used to accept-stop early now resolves normally. Regenerated again after
# the multiple-testing fix: p_adjust now divides by the full tested family (4 sets x
# 2 directions = 8, not the 6 emitted rows), so the two tails with no eligible
# leading edge are counted; only p_adjust moved. The goldens predate the
# interval columns, so they are compared on their own columns. Regenerated once more when tied genes were put in id order, names
# were dropped from the p-value columns and counts became integers; the fixtures
# have no ties, and only those types and the row order changed.)

test_that("heterogeneous-group adaptive result is byte-identical to golden", {
  golden <- readRDS(test_path("fixtures", "redraw_golden_hetero.rds"))
  got <- suppressWarnings(run_redraw_fixture(FALSE))
  expect_equal(golden_view(got)[names(golden_view(golden))], golden_view(golden))
  expect_identical(attr(got, "L_used"), attr(golden, "L_used"))
  expect_identical(attr(got, "X_used"), attr(golden, "X_used"))
})

test_that("signed-weight adaptive result is byte-identical to golden", {
  golden <- readRDS(test_path("fixtures", "redraw_golden_signed.rds"))
  got <- suppressWarnings(run_redraw_fixture(TRUE))
  expect_equal(golden_view(got)[names(golden_view(golden))], golden_view(golden))
  expect_identical(attr(got, "L_used"), attr(golden, "L_used"))
  expect_identical(attr(got, "X_used"), attr(golden, "X_used"))
})

test_that("the engine equals one continuous stream scored by hand", {
  # Replay: open the stream of the set size, draw n_perm_used permutations in one go
  # and compute every reported quantity from them, for a resolved and a capped
  # pathway, with ties and with weights.
  set.seed(4)
  N <- 200L
  genes <- paste0("g", seq_len(N))
  rs <- sort(round(rnorm(N), 1), decreasing = TRUE)
  w <- rnorm(N)
  ids <- validate_inputs(genes, rs, w)
  sets <- list(A = ids$ranked_genes[c(3, 9, 30, 44, 90, 120, 150, 180)],
    TOP = ids$ranked_genes[1:8])
  r <- suppressWarnings(ohg_enrichment(genes, sets,
    rank_stat = rs, weight = w, direction = "up", n_perm = 100L, min_perm_nles = 50L,
    n_perm_max = 3000L, target_hits = 10L, seed = 9
  ))
  expect_setequal(r$resolution_limited, c(TRUE, FALSE))
  expect_identical(unique(r$n_perm_used), 3000L)
  b <- tie_boundaries(ids$rank_stat)
  L <- attr(r, "L_used")
  kind <- RNGkind("L'Ecuyer-CMRG")
  set.seed(9 + 8)
  nb <- ohg_permutation_null(N, 8L, 3000L, b, L = L)
  do.call(RNGkind, as.list(kind))
  for (i in seq_len(nrow(r))) {
    obs <- ohg_statistic(ids$ranked_genes, sets[[r$pathway[i]]], N, b, L = L)$log_stat
    at <- which(.log_le(nb$log_stat_b, obs))
    expect_identical(r$n_exceed[i], length(at))
    p <- if (length(at) >= 10L) 10 / at[10] else (length(at) + 1) / 3001
    expect_identical(r$p_value[i], p)
    expect_identical(r$L_hit[i], if (length(at) >= 10L) at[10] else NA_integer_)
    # NLES null: the 100 baseline draws only
    e <- .eb_from_leidx(nb$le_idx_b[1:100], ids$weight, TRUE)
    expect_identical(r$E_null[i], stats::median(e))
    expect_identical(r$n_perm_nles[i], length(e))
  }
})

test_that("a sampling block needs no state beyond its arguments and stays small", {
  job <- list(
    N = 20000L, m = 30L, L = 5000L, X = 1L, block_end = NULL, seed = 1L,
    rng_state = NULL, b_used = 0L, n_new = 50L, target_hits = 10L, robust = TRUE,
    groups = list(list(obs = c(-2, -9), c = integer(2), L_hit = rep(NA_integer_, 2), w = NULL))
  )
  expect_lt(length(serialize(job, NULL)), 2000)
  out <- .sampling_block(job)
  expect_named(out, c("rng_state", "groups"))
  expect_null(out$groups[[1]]$E_b)
  # the functions sent to workers belong to the namespace, not to a call frame
  expect_identical(environment(.sampling_block), asNamespace("OHG"))
  expect_identical(environment(.prep_size), asNamespace("OHG"))
})
