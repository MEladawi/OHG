# The result must not depend on incidental input order, locale or floating-point
# noise: tied genes, duplicate copies, the cutoff limit, row order, collapsed tails
# and the types of the count columns are all fixed by rule.

test_that("genes tied on rank_stat are put in id order, whatever the input order", {
  genes <- c("b", "a", "d", "c", "e")
  rs <- c(2, 2, 1, 1, 0)
  v1 <- validate_inputs(genes, rs, weight = 1:5)
  v2 <- validate_inputs(rev(genes), rev(rs), weight = 5:1)
  expect_identical(v1$ranked_genes, c("a", "b", "c", "d", "e"))
  expect_identical(v1$weight, c(2L, 1L, 4L, 3L, 5L))
  expect_identical(v2, v1)
  # byte order, not locale order: upper case sorts before lower case
  v3 <- validate_inputs(c("a", "B"), c(1, 1), weight = NULL)
  expect_identical(v3$ranked_genes, c("B", "a"))
})

test_that("reversing a tied block leaves the whole result unchanged", {
  # A 25-gene tied block holding 14 zero weights: before the id order, reversing
  # the block moved E_null from 0 to 0.5 and NLES from NA to 2 at the same seed.
  set.seed(4)
  N <- 120L
  genes <- sprintf("g%03d", seq_len(N))
  rs <- c(rep(5, 25), seq(4, -4, length.out = N - 25))
  w <- c(rep(0, 14), runif(N - 14, 0.5, 2))
  sets <- list(A = genes[c(1:6, 40:44)], B = genes[c(3, 9, 30:38)])
  run <- function(o) {
    suppressWarnings(ohg_enrichment(genes[o], sets,
      rank_stat = rs[o], weight = w[o], direction = "up", n_perm = 1000L, min_perm_nles = 200L, seed = 1
    ))
  }
  o_rev <- c(25:1, 26:N)
  expect_identical(run(o_rev), run(seq_len(N)))
  expect_identical(run(sample.int(N)), run(seq_len(N)))
})

test_that("a tie in |rank_stat| between duplicate copies keeps the copy given first", {
  expect_warning(v <- validate_inputs(c("a", "b", "a"), c(-5, 1, 5), NULL), "duplicate")
  expect_identical(v$rank_stat[v$ranked_genes == "a"], -5)
  expect_warning(v <- validate_inputs(c("a", "b", "a"), c(5, 1, -5), NULL), "duplicate")
  expect_identical(v$rank_stat[v$ranked_genes == "a"], 5)
})

test_that("the cutoff limit snaps products within a few ulps of an integer", {
  expect_identical(.cutoff_limit(0.07, 100L), 7L) # 0.07 * 100 = 7.000000000000001
  expect_identical(.cutoff_limit(0.25, 300L), 75L)
  expect_identical(.cutoff_limit(0.0701, 100L), 8L) # genuinely above 7
  expect_identical(.cutoff_limit(0.0699, 100L), 7L)
  expect_identical(.cutoff_limit(1, 37L), 37L)
  genes <- paste0("g", 1:100)
  # a set at ranks 6-8 needs L = 8 to reach three hits, so with L = 7 it has no
  # eligible cutoff and is not reported
  r <- ohg_enrichment_quiet(genes, list(S = genes[c(6:8, 90:95)], TOP = genes[1:5]),
    min_hits = 3L, max_cutoff_frac = 0.07,
    n_perm = 200L, seed = 1, direction = "up"
  )
  expect_identical(attr(r, "L_used"), 7L)
  expect_identical(r$pathway, "TOP")
})

test_that("rows tied on p_value are ordered by statistic, then pathway and direction", {
  genes <- paste0("g", 1:60)
  sets <- list(
    Z = genes[c(1, 3, 5)], A = genes[c(2, 4, 6)], M = genes[c(1, 2, 4)],
    Q = genes[c(55, 57, 59)]
  )
  r <- ohg_enrichment_quiet(genes, sets,
    direction = "both",
    n_perm = 50L, seed = 1
  )
  o <- order(r$p_value, -r$neg_log10_mHG, r$pathway, r$direction, method = "radix")
  expect_identical(o, seq_len(nrow(r)))
  # equally enriched sets of one size have the same p-value: here the names decide
  s2 <- ohg_enrichment(genes, list(B = genes[c(1, 2, 50)], A = genes[c(1, 2, 49)]))
  expect_identical(s2$p_value[1], s2$p_value[2])
  expect_identical(s2$pathway, c("A", "B"))
})

test_that("p-value and count columns carry no names and counts are integers", {
  genes <- paste0("g", 1:80)
  sets <- list(A = genes[1:6], B = genes[seq(2, 80, 8)])
  r <- ohg_enrichment(genes, sets,
    weight = 80:1, n_perm = 200, min_perm_nles = 100, seed = 2
  )
  for (cn in setdiff(names(r), "hits")) expect_null(names(r[[cn]]), label = cn)
  for (cn in c("set_size", "cutoff_rank", "overlap", "n_perm_nles")) {
    expect_type(r[[cn]], "integer")
  }
})

test_that("collapse_both treats mirror-image tails as tied and keeps up", {
  genes <- paste0("g", 1:40)
  # equal enrichment at both ends: the two tails are mathematically equal
  sets <- list(MIRROR = genes[c(1, 2, 4, 37, 39, 40)], TOP = genes[1:5])
  r <- ohg_enrichment_quiet(genes, sets,
    direction = "both", collapse_both = TRUE, n_perm = 200L, seed = 3
  )
  both <- ohg_enrichment_quiet(genes, sets,
    direction = "both", n_perm = 200L, seed = 3
  )
  mb <- both[both$pathway == "MIRROR", ]
  expect_identical(mb$p_value[1], mb$p_value[2])
  expect_true(.log_le(-mb$neg_log10_mHG[1] * log(10), -mb$neg_log10_mHG[2] * log(10)))
  expect_true(.log_le(-mb$neg_log10_mHG[2] * log(10), -mb$neg_log10_mHG[1] * log(10)))
  expect_identical(r$direction[r$pathway == "MIRROR"], "up")
  # tied_tails marks it; without collapse_both there is nothing to mark
  expect_identical(r$tied_tails[r$pathway == "MIRROR"], TRUE)
  expect_identical(r$tied_tails[r$pathway == "TOP"], FALSE)
  expect_identical(both$tied_tails, rep(NA, nrow(both)))
})

test_that("edge cases: equal tails from different ranks, ties blocking every cutoff", {
  g <- paste0("g", 1:48)
  # the two tails come from different rank patterns yet are mathematically equal
  ss <- list(equal = g[c(1:3, 19:25, 44, 45, 47, 48)])
  z <- ohg_enrichment_quiet(g, ss, direction = "both",
    n_perm = 500L, seed = 1)
  expect_true(.log_le(-z$neg_log10_mHG[1] * log(10), -z$neg_log10_mHG[2] * log(10)))
  expect_true(.log_le(-z$neg_log10_mHG[2] * log(10), -z$neg_log10_mHG[1] * log(10)))
  zc <- ohg_enrichment_quiet(g, ss, direction = "both", collapse_both = TRUE, n_perm = 500L, seed = 1)
  expect_identical(z$p_value[1], z$p_value[2]) # one null serves both tails
  expect_identical(zc$direction, "up")
  expect_true(zc$tied_tails)
  # one tie block over the whole list: no cutoff within the top L is eligible
  g100 <- paste0("g", 1:100)
  expect_warning(
    e <- ohg_enrichment(g100, list(top = g100[1:3]), rank_stat = rep(1, 100),
      n_perm = 100L, min_perm_nles = 100L, seed = 1),
    "No pathway had an eligible leading edge"
  )
  expect_identical(nrow(e), 0L)
})

test_that("equal tails from different tie blocks are tied, whatever the rounding", {
  # One eligible block at each end: all 3 of the first 3 genes, 4 of the last 5. The two
  # probabilities are equal as integer counts and differ by one ulp when computed.
  expect_identical(
    choose(14, 3) * choose(48, 5), sum(choose(14, 4:5) * choose(34, 1:0)) * choose(48, 3)
  )
  g <- sprintf("g%02d", 1:48)
  rs <- rep(c(1, 0, -1), c(3, 40, 5))
  s <- list(S = g[c(1:3, 10:16, 44:47)])
  run <- function(rs, ...) {
    ohg_enrichment_quiet(g, s, rank_stat = rs, direction = "both", weight = 1:48, seed = 1, ...)
  }
  tails <- run(rs)
  expect_equal(tails$p_value, rep(choose(14, 3) / choose(48, 3), 2), tolerance = 1e-14)
  for (x in list(rs, -rs)) {
    r <- run(x, collapse_both = TRUE)
    expect_identical(r$direction, "up")
    expect_true(r$tied_tails)
    expect_identical(r$p_value, 2 * min(tails$p_value))
  }
})

test_that(".family_p uses a relative tolerance and a fixed tie rule", {
  one <- function(p, nl10 = c(1, 1), direction = c("up", "down")) {
    .family_p(c("S", "S"), p, nl10, direction)
  }
  ulp <- 1 + .Machine$double.eps
  # an ulp is a tie at any scale, and the order of the rows does not matter
  for (p in c(0.02, 1e-200)) {
    for (q in list(c(p * ulp, p), c(p, p * ulp))) {
      expect_identical(one(q), list(keep = 1L, p = 2 * p, tied = TRUE))
      expect_identical(one(q, direction = c("down", "up")), list(keep = 2L, p = 2 * p, tied = TRUE))
    }
  }
  # a factor of two is not a tie, however small the numbers
  expect_identical(one(c(2e-200, 1e-200)), list(keep = 2L, p = 2e-200, tied = FALSE))
  # equal p: the sharper statistic decides, and the p-value is still that of the smaller tail
  expect_identical(one(c(0.02, 0.02 * ulp), c(1, 3)), list(keep = 2L, p = 0.04, tied = FALSE))
  expect_identical(.family_p("A", 0.7, 1, "down"), list(keep = 1L, p = 1, tied = FALSE))
})
