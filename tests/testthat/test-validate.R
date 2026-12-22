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

test_that("set_size m = |T intersect U|; min_set_size gates inclusion not NLES", {
  v <- validate_inputs(paste0("g", 1:10), NULL, NULL)
  sets <- list(BIG = paste0("g", 1:5), TINY = c("g1", "zzz"))
  expect_identical(.match_sets(sets, v$ranked_genes, 3L), list(BIG = 1:5)) # TINY has m = 1
  expect_identical(.match_sets(sets, v$ranked_genes, 1L), list(BIG = 1:5, TINY = 1L))
  # ascending positions whatever the order of the members; sets without any are dropped
  sets <- list(NONE = "zzz", REV = c("g9", "x", "g2"), EMPTY = character(0))
  expect_identical(.match_sets(sets, v$ranked_genes, 1L), list(REV = c(2L, 9L)))
  expect_length(.match_sets(sets, v$ranked_genes, 3L), 0L)
})

test_that("a duplicated gene id is an error, with or without rank_stat", {
  # Keeping one copy by the statistic would favour genes with more features.
  for (rs in list(NULL, c(0.1, 2, -10, -1))) {
    expect_error(
      validate_inputs(c("g1", "g2", "g1", "g3"), rank_stat = rs, weight = NULL),
      "1 duplicated id\\(s\\) \\(g1\\)\\. Collapse to one prespecified result per gene"
    )
  }
  expect_error(
    validate_inputs(rep(paste0("g", 1:5), 2), NULL, NULL),
    "5 duplicated id\\(s\\) \\(g1, g2, g3, \\.\\.\\.\\)"
  )
  # whole-number ids are compared as the text they become
  expect_error(validate_inputs(c(7, 8, 7), NULL, NULL), "\\(7\\)")
  expect_error(
    ohg_enrichment(c("a", "b", "a"), list(S = c("a", "b"))), "duplicated id"
  )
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
  expect_error(run(min_hits = 0L), "`min_hits` must be a single integer")
  expect_error(run(max_cutoff_frac = 0), "`max_cutoff_frac` must be")
  expect_error(run(max_cutoff_frac = 1.5), "`max_cutoff_frac` must be")
  expect_error(run(seed = c(1, 2)), "`seed` must be NULL or a single whole number")
  expect_error(run(seed = NA), "`seed` must be NULL or a single whole number")
  expect_error(run(robust_nles = NA), "`robust_nles` must be TRUE or FALSE")
  expect_error(run(collapse_both = "yes"), "`collapse_both` must be TRUE or FALSE")
})

test_that("seed must be a whole number within the integer range", {
  g <- paste0("g", 1:60)
  s <- list(A = g[1:5])
  run <- function(seed) {
    ohg_enrichment_quiet(g, s, seed = seed)
  }
  expect_error(run(1.1), "whole number")
  expect_error(run(2^40), "whole number")
  expect_error(run("1"), "whole number")
  expect_s3_class(run(-5), "tbl_df")
  expect_identical(run(7), run(7L))
})

test_that("p_adjust_method must be a single known method", {
  for (bad in list("nope", c("BH", "BY"), character(0), 1, NA_character_)) {
    expect_error(.check_method(bad), "`p_adjust_method` must be one of")
  }
  expect_error(
    ohg_enrichment(c("a", "b"), list(A = "a"), p_adjust_method = "nope"),
    "`p_adjust_method` must be one of"
  )
})

test_that("Unicode white-space ids are blank: rejected in the ranking, dropped from sets", {
  ids <- intToUtf8(c(160L, 8199L, 8201L), multiple = TRUE) # no-break, figure, thin
  g <- paste0("g", 4:100)
  expect_error(validate_inputs(c(ids, g), NULL, NULL), "whitespace-only")
  sets <- coerce_gene_sets(list(S = c("g4", ids[1], NA, "g5", "  ")))
  expect_identical(sets$S, c("g4", "g5"))
  expect_error(coerce_gene_sets(stats::setNames(list("g1"), ids[2])), "fully named")
})

test_that("coerce_gene_sets names the problem with a path or a data frame", {
  d <- tempfile()
  dir.create(d)
  expect_error(coerce_gene_sets(d), "is a directory")
  expect_error(coerce_gene_sets(file.path(d, "none.gmt")), "file not found")
  expect_error(
    coerce_gene_sets(data.frame(term = c("a", "b"), gene = c("g1", "g2"))),
    "data frame"
  )
  expect_error(coerce_gene_sets(list(A = c("g1", "g2"), B = list("g3"))), "not: B")
})

test_that("read_gmt reports malformed rows by line number", {
  f <- tempfile(fileext = ".gmt")
  writeLines(c("ok\tdesc\tg1\tg2\tg3", "", "broken\tg1", "only-name", "ok2\td\tg4\t"), f)
  expect_warning(x <- read_gmt(f), "dropped: 3, 4")
  expect_named(x, c("ok", "ok2"))
  expect_identical(x$ok2, "g4")
  writeLines(c("ok\tdesc\tg1", "\tdesc\tg2"), f)
  expect_error(read_gmt(f), "without a set name: 2")
})

test_that("a set counts only list genes, once each", {
  g <- paste0("g", 1:100)
  run <- function(x) ohg_enrichment(g, list(S = x))
  expect_identical(run(c(g[1:3], "g1")), run(g[1:3]))
  expect_identical(run(c(g[1:3], "absent")), run(g[1:3]))
})

test_that("a matrix with more than one column is rejected wherever a vector is expected", {
  # As a 3-row matrix the repeated "a" passed the duplicate check (it compares rows) and
  # was counted three times: a one-gene set was reported with 300% coverage.
  ids <- matrix(c("a", "a", "a", letters[4:12]), nrow = 3L)
  expect_error(
    ohg_enrichment(ids, list(A = "a"),
      min_set_size = 1L
    ),
    "`ranked_genes` must be a vector or a one-column matrix; its dimensions are 3 x 4"
  )
  g <- paste0("g", 1:20)
  wide <- matrix(as.numeric(20:1), 10)
  s <- list(A = g[1:4])
  expect_error(ohg_enrichment(g, s, rank_stat = wide), "`rank_stat` must be a vector")
  expect_error(ohg_enrichment(g, s, weight = wide), "`weight` must be a vector")
  expect_error(ohg_enrichment(g, s, rank_stat = array(20:1, c(5, 2, 2))), "5 x 2 x 2")
  expect_error(ohg_enrichment(g, list(A = matrix(g[1:4], 2))), "must be a vector of gene ids")
  expect_error(ohg_winsorize(wide), "`x` must be a vector")
  expect_error(ohg_shrink_lfc(wide, wide), "`lfc` must be a vector")
  skip_if_not_installed("ggplot2")
  expect_error(plot_ohg_leading_edge(g, matrix(g[1:4], 2)), "`gene_set` must be a vector")
})

test_that("a one-column matrix is the same as the vector", {
  g <- paste0("g", 1:40)
  rs <- rnorm(40)
  w <- abs(rnorm(40))
  s <- list(A = g[1:6], B = g[c(3, 20:26)])
  run <- function(...) ohg_enrichment_quiet(..., n_perm = 200L, seed = 1)
  ref <- run(g, s, rank_stat = rs, weight = w)
  expect_identical(
    run(matrix(g), lapply(s, matrix), rank_stat = matrix(rs), weight = matrix(w)), ref
  )
  expect_true(all(ref$overlap <= ref$set_size))
  # row names are checked against the ranking like the names of a vector
  expect_error(
    run(g, s, rank_stat = matrix(rs, dimnames = list(rev(g), NULL))), "is named"
  )
  expect_identical(as.vector(ohg_winsorize(matrix(rs))), as.vector(ohg_winsorize(rs)))
})

test_that("whole-number gene ids are the same as their text, logical values are not ids", {
  ids <- c(100000, 200000, 1:58) # as.character(1e5) is "1e+05"
  txt <- c("100000", "200000", as.character(1:58))
  sets <- list(A = c(100000, 200000, 3, NA), B = c(5L, 9L, 40L))
  sets_txt <- list(A = c("100000", "200000", "3"), B = c("5", "9", "40"))
  ref <- ohg_enrichment(txt, sets_txt)
  expect_identical(ohg_enrichment(ids, sets), ref)
  expect_identical(ohg_enrichment(txt, sets), ref)
  expect_identical(ohg_enrichment(ids, lapply(sets_txt, factor)), ref)
  # a statistic passed in the place of the ids
  expect_error(ohg_enrichment(c(1.5, 2, 3), sets), "non-empty character vector")
  expect_error(ohg_enrichment(txt, list(A = c(0.5, 1))), "not: A")
  expect_error(ohg_enrichment(txt, list(A = "1", B = c(TRUE, FALSE))), "not: B")
  skip_if_not_installed("ggplot2")
  p <- plot_ohg_leading_edge(ids, sets$A)
  expect_identical(p$data, plot_ohg_leading_edge(txt, sets_txt$A)$data)
  expect_match(p$labels$subtitle, "overlap = 3 of 3")
  expect_error(plot_ohg_leading_edge(txt, c(TRUE, FALSE)), "`gene_set` must be")
})

test_that("a blank set name is an error for every kind of collection", {
  expect_error(coerce_gene_sets(stats::setNames(list("g1", "g2"), c("A", " "))), "none blank")
  skip_if_not_installed("GSEABase")
  gsc <- GSEABase::GeneSetCollection(list(
    GSEABase::GeneSet("g1", setName = "A"), GSEABase::GeneSet("g2", setName = "  ")
  ))
  expect_error(coerce_gene_sets(gsc), "none blank")
})

test_that("the tie message counts every gene of a tie block", {
  expect_message(validate_inputs(paste0("g", 1:4), c(1, 1, 2, 2), NULL), "100.0% of genes")
  expect_message(validate_inputs(paste0("g", 1:4), c(1, 1, 2, 3), NULL), "50.0% of genes")
})

test_that("a factor of ids reads as its labels, and a factor with dimensions is an error", {
  g <- paste0("g", 1:40)
  sets <- list(A = g[c(1:3, 20)], B = g[5:12])
  ref <- ohg_enrichment(g, sets, rank_stat = 40:1)
  expect_identical(ohg_enrichment(factor(g), sets, rank_stat = 40:1), ref)
  # the labels, never the codes: levels in another order than the values
  ids <- c("20", "10", "30")
  f <- factor(ids, levels = c("30", "20", "10"))
  expect_identical(validate_inputs(f, NULL, NULL)$ranked_genes, ids)
  fm <- factor(g)
  dim(fm) <- c(40L, 1L)
  expect_error(ohg_enrichment(fm, sets), "`ranked_genes` is a factor with dimensions")
  sm <- factor(g[1:3])
  dim(sm) <- c(3L, 1L)
  expect_error(ohg_enrichment(g, list(A = sm)), "not: A")
  skip_if_not_installed("ggplot2")
  expect_identical(
    plot_ohg_leading_edge(g, factor(sets$A), rank_stat = 40:1)$data,
    plot_ohg_leading_edge(g, sets$A, rank_stat = 40:1)$data
  )
  expect_error(plot_ohg_leading_edge(g, sm), "`gene_set` is a factor with dimensions")
})
