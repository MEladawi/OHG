test_that("de-dup keeps the largest |rank_stat| copy and warns", {
  expect_warning(
    v <- validate_inputs(c("g1", "g2", "g1"), rank_stat = c(3, 2, 1), weight = NULL),
    "duplicate"
  )
  expect_identical(v$ranked_genes, c("g1", "g2"))
  expect_identical(v$rank_stat, c(3, 2))
})

test_that("unsorted rank_stat is sorted descending; genes and weight follow", {
  v <- validate_inputs(
    c("g1", "g2", "g3"),
    rank_stat = c(1, 5, 3), weight = c(10, 20, 30)
  )
  expect_identical(v$ranked_genes, c("g2", "g3", "g1")) # by rank_stat 5, 3, 1
  expect_identical(v$rank_stat, c(5, 3, 1))
  expect_identical(v$weight, c(20, 30, 10)) # weight tracks the gene order
})

test_that("tie fraction is reported when rank_stat has ties", {
  expect_message(
    validate_inputs(paste0("g", 1:4), rank_stat = c(5, 5, 3, 1), weight = NULL),
    "ties"
  )
  expect_silent(
    validate_inputs(paste0("g", 1:4), rank_stat = c(5, 4, 3, 1), weight = NULL)
  )
})

test_that("weight guard: hard error on non-finite, soft warn on extreme range", {
  expect_error(validate_inputs(c("a", "b"), NULL, weight = c(1, Inf)), "finite")
  expect_error(validate_inputs(c("a", "b"), NULL, weight = c(1, NA)), "finite")
  expect_warning(
    validate_inputs(paste0("g", 1:4), NULL, weight = c(1e9, 1, 1, 1)),
    "dynamic range|extreme"
  )
})

test_that("p_adjust_method validated against stats::p.adjust.methods", {
  expect_error(
    validate_inputs(c("a", "b"), NULL, NULL, p_adjust_method = "nope"),
    "p_adjust_method"
  )
})

test_that("set_size m = |T intersect U|; min_set_size gates inclusion not NLES", {
  v <- validate_inputs(paste0("g", 1:10), NULL, NULL)
  sets <- list(BIG = paste0("g", 1:5), TINY = c("g1", "zzz"))
  pruned <- prune_gene_sets(sets, universe = v$ranked_genes, min_set_size = 3L, N = 10L)
  expect_named(pruned$kept, "BIG")
  expect_identical(pruned$kept$BIG$m, 5L)
  expect_true("TINY" %in% pruned$dropped$pathway) # m=1 < 3 dropped from inclusion
})

test_that("de-dup keeps the strongest copy of a signed duplicate", {
  expect_warning(
    v <- validate_inputs(c("g1", "g2", "g1", "g3"), rank_stat = c(0.1, 2, -10, -1),
                         weight = c(1, 2, 3, 4)),
    "duplicate"
  )
  expect_identical(v$ranked_genes, c("g2", "g3", "g1")) # g1 kept at -10, not 0.1
  expect_identical(v$rank_stat, c(2, -1, -10))
  expect_identical(v$weight, c(2, 4, 3))
})

test_that("missing, empty and whitespace-only gene ids are rejected", {
  for (bad in list(NA_character_, "", "  ")) {
    expect_error(
      validate_inputs(c("g1", bad, "g2"), rank_stat = NULL, weight = NULL),
      "missing, empty or whitespace-only"
    )
  }
  # the literal string "NA" is a valid id
  expect_silent(validate_inputs(c("g1", "NA"), rank_stat = NULL, weight = NULL))
})

test_that("a missing gene-set name is rejected", {
  sets <- list(a = "g1", b = "g2")
  names(sets)[2] <- NA
  expect_error(coerce_gene_sets(sets), "fully named")
})

test_that("names on rank_stat are dropped so the tie-free fast path applies", {
  v <- validate_inputs(c("a", "b", "c"), rank_stat = c(a = 3, b = 2, c = 1), weight = NULL)
  expect_null(names(v$rank_stat))
  expect_identical(tie_boundaries(v$rank_stat, n = 3L), seq_len(3L))
})

test_that("control knobs are validated up front", {
  ranked <- paste0("g", 1:50)
  sets <- list(S = ranked[1:5])
  run <- function(..., n_perm = 100L) ohg_enrichment(ranked, sets, n_perm = n_perm, ...)
  expect_error(run(n_perm = 0L), "`n_perm` must be a single integer")
  expect_error(run(target_hits = 0L), "`target_hits` must be a single integer")
  expect_error(run(min_hits = 0L), "`min_hits` must be a single integer")
  expect_error(run(alpha = 0), "`alpha` must be")
  expect_error(run(alpha = 1), "`alpha` must be")
  expect_error(run(max_cutoff_frac = 0), "`max_cutoff_frac` must be")
  expect_error(run(max_cutoff_frac = 1.5), "`max_cutoff_frac` must be")
  expect_error(run(method = "exact"), "should be one of")
  expect_error(run(seed = c(1, 2)), "`seed` must be NULL or a single finite number")
  expect_error(run(seed = NA), "`seed` must be NULL or a single finite number")
  expect_error(run(robust_nles = NA), "`robust_nles` must be TRUE or FALSE")
  expect_error(run(collapse_both = "yes"), "`collapse_both` must be TRUE or FALSE")
})
