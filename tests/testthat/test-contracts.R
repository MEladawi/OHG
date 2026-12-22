# Contracts of the arguments: a wrong input must fail, not change the result.

test_that("a non-finite weight is an error", {
  expect_error(
    validate_inputs(c("g1", "g2", "g3"), rank_stat = c(5, 2, 1), weight = c(1.5, 2, NA)),
    "non-finite"
  )
})

test_that("TRUE is not accepted as the number 1", {
  g <- paste0("g", 1:20)
  s <- list(A = g[1:5])
  expect_error(ohg_enrichment(g, s, max_cutoff_frac = TRUE), "max_cutoff_frac")
  expect_error(ohg_enrichment(g, s, n_perm = TRUE, seed = 1), "n_perm")
  expect_error(ohg_winsorize(c(1, 2, 3), p = TRUE), "`p`")
  expect_error(ohg_shrink_lfc(c(TRUE, FALSE), c(1, 2)), "must be numeric")
  expect_error(ohg_shrink_lfc(c("1", "2"), c(1, 2)), "must be numeric")
  expect_error(ohg_shrink_lfc(c(1, 2), c("1", "2")), "must be numeric")
})

test_that("a matrix is not accepted as a gene set", {
  expect_error(
    coerce_gene_sets(list(OK = "a", M = matrix(letters[1:4], 2))),
    "vector of gene ids .*; not: M"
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

test_that("tie_boundaries needs a sorted finite statistic", {
  expect_error(tie_boundaries(c(2, 1, 2)), "sorted")
  expect_error(tie_boundaries(c(2, NA, 1)), "finite")
  expect_identical(tie_boundaries(c(1, 1, 2)), 2:3) # reversed list of a down run
})

test_that("a tiny positive max_cutoff_frac still allows the first rank", {
  g <- paste0("g", 1:20)
  r <- ohg_enrichment_quiet(g, list(A = g[1:5]), max_cutoff_frac = 1e-18)
  expect_identical(attr(r, "L_used"), 1L)
  expect_identical(r$cutoff_rank, 1L)
})

test_that("min_hits above the deepest cutoff is named as the cause", {
  g <- paste0("g", 1:20)
  expect_warning(
    r <- ohg_enrichment(g, list(A = g[1:8]), min_hits = 6L),
    "min_hits = 6 is larger than the deepest cutoff L = 5"
  )
  expect_identical(nrow(r), 0L)
})

test_that("set size equal to the list and a one-gene list give p = 1", {
  g <- paste0("g", 1:12)
  r <- ohg_enrichment(g, list(ALL = g))
  expect_identical(r$p_value, 1)
  expect_identical(r$set_size, 12L)
  one <- ohg_enrichment("g1", list(A = "g1"), min_set_size = 1L)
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


test_that("numbers with a class, such as integer64, are rejected", {
  # bit64 stores an integer64 in the bits of a double: sorted, printed or summed as a
  # double it is another number, and the results changed without an error.
  i64 <- function(x) structure(x, class = "integer64")
  g <- paste0("g", 1:20)
  s <- list(A = g[1:3], B = g[18:20])
  expect_error(ohg_enrichment(g, s, rank_stat = i64(as.double(20:1))), "`rank_stat` is numeric of class integer64")
  expect_error(ohg_enrichment(g, s, weight = i64(as.double(1:20))), "`weight` is numeric of class integer64")
  expect_error(ohg_enrichment(i64(as.double(1:20)), s), "`ranked_genes` is numeric of class")
  expect_error(ohg_enrichment(g, list(A = i64(c(1, 2)))), "`gene_sets\\$A` is numeric of class")
  expect_error(ohg_enrichment(g, s, rank_stat = structure(20:1, class = "myclass")), "class myclass")
  expect_error(ohg_enrichment(g, s, n_perm = i64(2000)), "`n_perm`")
  expect_error(ohg_enrichment(g, s, max_cutoff_frac = i64(0.25)), "`max_cutoff_frac`")
  expect_error(ohg_winsorize(i64(c(1, 2))), "`x` is numeric of class")
  expect_error(ohg_shrink_lfc(i64(c(1, 2)), c(1, 1)), "`lfc` is numeric of class")
  expect_error(ohg_shrink_lfc(c(1, 2), i64(c(1, 1))), "`se` is numeric of class")
  skip_if_not_installed("ggplot2")
  expect_error(plot_ohg_leading_edge(g, i64(c(1, 2))), "`gene_set` is numeric of class")
})

test_that("NaN is not a gene id, like Inf; NA is a missing one", {
  expect_error(coerce_gene_sets(list(A = c(1, 2, NaN))), "not: A")
  expect_identical(coerce_gene_sets(list(A = c(1, 2, NA))), list(A = c("1", "2")))
  expect_error(validate_inputs(c(1, NaN), NULL, NULL), "whole-number ids")
})

test_that("zero is written without a sign", {
  expect_identical(.as_ids(c(-0, 0, 5)), c("0", "0", "5"))
  ctx <- list(rs = NULL, w = c(0, 1), dir_sign = -1, label = "down", rg = c("a", "b"))
  summ <- .nles_null_summary(c(1, 2, 3), TRUE, 1L)
  row <- .bind_result_rows(list(.result_row(list(
    le_idx = list(1L), pathway = "A", m = 1L, cutoff = 1L, overlap = 1L, log_stat = 0,
    p = 1, nles = summ
  ), 1L, ctx)))
  expect_identical(1 / row$neg_log10_mHG, Inf) # +0, not -0
  expect_identical(row$NLES, 0)
  expect_identical(1 / row$NLES_signed, Inf)
})
