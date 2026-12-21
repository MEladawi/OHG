# Contracts of the arguments: a wrong input must fail, not change the result.

test_that("a non-finite weight is an error even on a duplicate that is dropped", {
  expect_error(
    suppressWarnings(validate_inputs(
      c("g1", "g2", "g1"), rank_stat = c(5, 2, 1), weight = c(1.5, 2, NA)
    )),
    "non-finite"
  )
})

test_that("TRUE is not accepted as the number 1", {
  g <- paste0("g", 1:20)
  s <- list(A = g[1:5])
  expect_error(ohg_enrichment(g, s, max_cutoff_frac = TRUE, seed = 1), "max_cutoff_frac")
  expect_error(ohg_enrichment(g, s, n_perm = TRUE, seed = 1), "n_perm")
  expect_error(ohg_winsorize(c(1, 2, 3), p = TRUE), "`p`")
  expect_error(ohg_shrink_lfc(c(TRUE, FALSE), c(1, 2)), "must be numeric")
  expect_error(ohg_shrink_lfc(c("1", "2"), c(1, 2)), "must be numeric")
  expect_error(ohg_shrink_lfc(c(1, 2), c("1", "2")), "must be numeric")
})

test_that("a matrix is not accepted as a gene set", {
  expect_error(
    coerce_gene_sets(list(OK = "a", M = matrix(letters[1:4], 2))),
    "vector of gene ids; not: M"
  )
})

test_that("names that contradict the order of ranked_genes are an error", {
  g <- paste0("g", 1:20)
  w <- stats::setNames(as.numeric(20:1), g)
  expect_identical(validate_inputs(g, NULL, w)$weight, as.numeric(20:1))
  expect_error(validate_inputs(g, NULL, rev(w)), "`weight` is named, and 20 name")
  expect_error(validate_inputs(g, rev(w), NULL), "`rank_stat` is named")
  # names that are not genes of the list carry no information
  p <- stats::setNames(w, paste0("probe", 1:20))
  expect_identical(validate_inputs(g, NULL, p)$weight, as.numeric(20:1))
  part <- stats::setNames(w, c(NA, g[2:19], "g20.1"))
  expect_identical(validate_inputs(g, NULL, part)$weight, as.numeric(20:1))
})

test_that("the exported kernels reject inputs that would hide or double hits", {
  g <- paste0("g", 1:20)
  expect_error(ohg_statistic(c("a", "a", "b", "c"), "a", 4), "unique")
  expect_error(ohg_statistic(g, g[1:3], 19), "`N` must equal")
  expect_error(ohg_statistic(g, g[1:3], 20, X = 0), "`X`")
  expect_error(ohg_statistic(g, g[1:3], 20, L = 0), "`L`")
  bad <- list(integer(0), c(5, 3, 20), c(5, 5, 20), c(5, 10), c(0, 20), c(1.5, 20), c(NA, 20))
  for (b in bad) {
    expect_error(ohg_statistic(g, g[1:3], 20, boundaries = b), "`boundaries`")
    expect_error(ohg_permutation_null(20, 3, 5, boundaries = b), "`boundaries`")
  }
  for (a in list(c(20, 3, 0), c(20, 0, 5), c(20, 21, 5), c(20, 2.5, 5))) {
    expect_error(ohg_permutation_null(a[1], a[2], a[3]), "whole numbers")
  }
  expect_error(tie_boundaries(NULL, n = -1), "`n`")
  expect_error(tie_boundaries(c(2, 1, 2)), "sorted")
  expect_error(tie_boundaries(c(2, NA, 1)), "finite")
  expect_identical(tie_boundaries(c(1, 1, 2)), 2:3) # reversed list of a down run
})

test_that("a tiny positive max_cutoff_frac still allows the first rank", {
  g <- paste0("g", 1:20)
  r <- suppressWarnings(ohg_enrichment(g, list(A = g[1:5]), max_cutoff_frac = 1e-18, seed = 1))
  expect_identical(attr(r, "L_used"), 1L)
  expect_identical(r$cutoff_rank, 1L)
})

test_that("min_hits above the deepest cutoff is named as the cause", {
  g <- paste0("g", 1:20)
  expect_warning(
    r <- ohg_enrichment(g, list(A = g[1:8]), min_hits = 6L, seed = 1),
    "min_hits = 6 is larger than the deepest cutoff L = 5"
  )
  expect_identical(nrow(r), 0L)
})

test_that("set size equal to the list and a one-gene list give p = 1", {
  g <- paste0("g", 1:12)
  r <- ohg_enrichment(g, list(ALL = g), seed = 1)
  expect_identical(r$p_value, 1)
  expect_identical(r$set_size, 12L)
  one <- ohg_enrichment("g1", list(A = "g1"), min_set_size = 1L, seed = 1)
  expect_identical(one$p_value, 1)
  expect_identical(one$cutoff_rank, 1L)
})

test_that("read_gmt trims Unicode spaces and keeps repeated names", {
  f <- tempfile(fileext = ".gmt")
  on.exit(unlink(f))
  writeLines(c("A\u00a0\td\tg1\u00a0\t\u2009g2\tg3", "A\td\tg4"), f, useBytes = TRUE)
  x <- read_gmt(f)
  expect_identical(names(x), c("A", "A"))
  expect_identical(x[[1]], c("g1", "g2", "g3"))
  expect_warning(y <- coerce_gene_sets(f), "made unique")
  expect_identical(names(y), c("A", "A.1"))
})

test_that("the leading arguments keep their positions", {
  expect_identical(
    names(formals(plot_ohg_leading_edge)),
    c("ranked_genes", "gene_set", "rank_stat", "max_cutoff_frac", "min_hits", "direction")
  )
  expect_identical(names(formals(ohg_enrichment))[1:11], c(
    "ranked_genes", "gene_sets", "rank_stat", "weight", "direction",
    "p_adjust_method", "n_perm", "max_cutoff_frac", "min_hits", "min_set_size",
    "min_perm_nles"
  ))
})
