# The exact p-value against complete enumeration, against an independent recursion, and
# through ohg_enrichment().

test_that(".exact_p equals enumeration for ties, X = 1-3 and L < N, at both ends", {
  set.seed(1)
  worst <- 0
  for (r in 1:60) {
    N <- sample(6:13, 1L)
    m <- sample.int(min(6L, N), 1L)
    L <- sample.int(N, 1L)
    X <- sample.int(3L, 1L)
    b <- if (r %% 3 == 0) seq_len(N) else sort(unique(c(sample.int(N, sample.int(N, 1L)), N)))
    from_below <- sort(unique(c(N - b[-length(b)], N))) # the same blocks from the other end
    for (ends in list(b, from_below)) {
      s <- enumerated_scores(N, m, ends, L, X)
      u <- unique(s)
      ref <- vapply(u, function(x) mean(.log_le(s, x)), numeric(1))
      p <- .exact_p(u, m, N, L, X, .block_ends(ends, N)[seq_len(L)])
      worst <- max(worst, abs(p / ref - 1))
    }
  }
  expect_lt(worst, 1e-13)
})

test_that("ohg_enrichment reports the enumerated p-value, both ends and collapsed", {
  N <- 14L
  g <- sprintf("g%02d", seq_len(N)) # ids in list order, so ties keep it
  tied <- c(9, 8, 8, 8, 7, 6, 6, 6, 6, 5, 4, 4, 4, 4)
  pos <- list(A = c(1, 2, 3, 6), B = c(1, 5, 9, 12), C = c(3, 4, 5, 10), D = c(9, 11, 13, 14))
  for (rs in list(NULL, tied)) {
    for (X in 1:3) {
      b <- list(up = tie_boundaries(rs, n = N), down = tie_boundaries(rev(rs), n = N))
      run <- function(...) {
        ohg_enrichment_quiet(g, lapply(pos, function(i) g[i]),
          rank_stat = rs, direction = "both", max_cutoff_frac = 0.75, min_hits = X, ...
        )
      }
      r <- run()
      L <- attr(r, "L_used")
      ref <- sapply(names(b), function(d) {
        s <- enumerated_scores(N, 4L, b[[d]], L, X)
        vapply(pos, function(i) {
          if (d == "down") i <- N + 1 - i
          mean(.log_le(s, .mhg_core(seq_len(N) %in% i, 4L, N, b[[d]], L = L, X = X)$log_stat))
        }, numeric(1))
      })
      expect_equal(r$p_value, ref[cbind(r$pathway, r$direction)], tolerance = 1e-13)
      # a tail without an eligible cutoff is not listed, and its p-value is 1
      listed <- paste(r$pathway, r$direction)
      all_tails <- outer(names(pos), colnames(ref), paste)
      expect_true(all(abs(ref[!all_tails %in% listed] - 1) < 1e-13))
      expect_equal(r$p_adjust, stats::p.adjust(r$p_value, "BH", n = 8L))
      cl <- run(collapse_both = TRUE)
      stronger <- apply(ref, 1L, min)[cl$pathway]
      expect_equal(cl$p_value, pmin(1, 2 * unname(stronger)), tolerance = 1e-13)
      expect_equal(cl$p_adjust, stats::p.adjust(cl$p_value, "BH", n = 4L))
    }
  }
})

test_that("three genes at ranks 1, 3 and 6 of 20 have p = 55/1140", {
  g <- paste0("g", 1:20)
  r <- ohg_enrichment(g, list(A = g[c(1, 3, 6)], B = g[c(1, 3, 7)]))
  expect_equal(r$p_value, rep(55 / 1140, 2), tolerance = 1e-14)
})

test_that(".exact_p equals an independent recursion on a longer list", {
  set.seed(2)
  N <- 400L
  tied <- tie_boundaries(sort(round(rnorm(N), 1), decreasing = TRUE))
  for (b in list(seq_len(N), tied)) {
    for (cs in list(c(15, 100, 1), c(5, 100, 3), c(150, 100, 2), c(390, 100, 1), c(30, 400, 1))) {
      m <- cs[1]
      L <- cs[2]
      X <- cs[3]
      be <- .block_ends(b, N)
      # observed statistics from random to strongly enriched
      s <- vapply(c(1, 2, 5, 20), function(tilt) {
        pos <- sort(sample.int(N, m, prob = (N:1)^tilt))
        .mhg_draws(list(pos[pos <= L]), m, N, be, L, X)$log_stat
      }, numeric(1))
      s <- s[s < 0] # 0 is "no eligible cutoff", p = 1 by definition
      ref <- vapply(s, function(x) log_exact_p(x, N, m, L, X, b), numeric(1))
      expect_equal(log(.exact_p(s, m, N, L, X, be[seq_len(L)])), ref, tolerance = 1e-10)
    }
  }
})

test_that("precision holds down to the floor, and the floor is reported below it", {
  N <- 20000L
  L <- 5000L
  # all m hits in the top m: only that one placement is as extreme, p = 1 / choose(N, m)
  for (m in c(5L, 50L, 100L, 115L)) {
    s <- -lchoose(N, m)
    expect_equal(log(.exact_p(s, m, N, L)), s, tolerance = 1e-13)
  }
  expect_identical(.exact_p(-lchoose(N, 150), 150L, N, L), .P_FLOOR)
  expect_identical(.P_FLOOR, 2^-1022)
  # near the floor with many contributing paths, against the recursion in log space
  for (s in c(-640, -690, -706)) {
    ref <- log_exact_p(s, 2000L, 260L, 500L)
    expect_gt(ref, log(.P_FLOOR))
    expect_equal(log(.exact_p(s, 260L, 2000L, 500L)), ref, tolerance = 1e-12)
  }
})

test_that("pathways at the floor are ordered by neg_log10_mHG", {
  N <- 20000L
  g <- paste0("g", seq_len(N))
  sets <- list(A150 = g[1:150], B200 = g[1:200], C170 = g[c(1:169, 9000)], D10 = g[1:10])
  r <- ohg_enrichment(g, sets)
  expect_identical(r$pathway, c("B200", "C170", "A150", "D10"))
  expect_identical(r$p_value[1:3], rep(.Machine$double.xmin, 3))
  expect_true(all(is.finite(r$p_adjust)) && all(r$p_adjust > 0))
  expect_false(is.unsorted(rev(r$neg_log10_mHG)))
  # both ends at the floor: the sharper one is kept
  both <- list(S = g[c(1:150, N - 0:159)])
  k <- ohg_enrichment(g, both, direction = "both", collapse_both = TRUE)
  expect_identical(k$direction, "down")
  expect_identical(k$p_value, 2 * .Machine$double.xmin)
  expect_false(k$tied_tails)
})

test_that("the p-value never falls below the statistic, and grows with it", {
  s <- -c(0.01, 0.5, 2, 8, 30, 100)
  for (be in list(NULL, .block_ends(tie_boundaries(rep(400:1, each = 5)), 2000L)[1:500])) {
    p <- .exact_p(s, 60L, 2000L, 500L, 1L, be)
    expect_true(all(diff(p) < 0))
    if (is.null(be)) expect_true(all(p >= exp(s)))
  }
  # scores below what any placement reaches, alone and beside a possible one
  expect_identical(.exact_p(-1e6, 60L, 2000L, 500L), .P_FLOOR)
  expect_identical(.exact_p(c(-1e6, -2), 60L, 2000L, 500L)[2], .exact_p(-2, 60L, 2000L, 500L))
  # a statistic of 0 has no eligible cutoff
  expect_identical(.exact_p(c(0, 0), 60L, 2000L, 500L), c(1, 1))
  expect_identical(.exact_p(-1, 3L, 2000L, 500L, X = 4L), 1)
  # neither does a list whose first tie block crosses L
  expect_identical(.exact_p(c(-1, 0), 5L, 100L, 20L, 1L, rep(30L, 20)), c(1, 1))
})

test_that("the columns do not interact: one score at a time gives identical values", {
  set.seed(3)
  s <- -c(stats::rexp(30, 0.2), 0, 5, 5)
  p <- .exact_p(s, 40L, 3000L, 750L)
  expect_identical(p, vapply(s, function(x) .exact_p(x, 40L, 3000L, 750L), numeric(1)))
  # many scores are done in chunks
  many <- -seq(0.5, 40, length.out = 60)
  L <- 40000L # 50 scores per chunk
  expect_identical(
    .exact_p(many, 6L, 160000L, L)[c(1, 50, 51, 60)],
    .exact_p(many[c(1, 50, 51, 60)], 6L, 160000L, L)
  )
})

test_that("a score within the tolerance of 0 has p = 1, as every placement reaches it", {
  # it used to run the pass and count only placements with at least X hits in the top L
  expect_identical(.exact_p(c(-5e-13, -1e-13), 5L, 500L, 10L, 3L), c(1, 1))
})

test_that("scores certain to land at the floor skip the pass, with the same value", {
  # 400 hits in the top 400 of 2000: about -1000 nats, so L * exp(score) < .P_FLOOR
  s <- -lchoose(2000, 400)
  expect_lt(.log_cut(s) + log(500), log(.P_FLOOR))
  expect_identical(.exact_p(s, 400L, 2000L, 500L), .P_FLOOR)
  expect_identical(
    .crossing_p(.critical_cutoffs(s, 400L, 2000L, 500L, 1L), 400L, 2000L, 500L, 1L), .P_FLOOR
  )
})

test_that("a strong score beside weak ones leaves every value unchanged", {
  # scores are passed in groups by the number of overlap rows they need
  set.seed(8)
  for (be in list(NULL, .block_ends(tie_boundaries(rep(600:1, each = 5)), 3000L)[1:750])) {
    s <- c(-stats::rexp(20, 0.3), -80, -300, -lchoose(3000, 200))
    p <- .exact_p(s, 200L, 3000L, 750L, 2L, be)
    expect_identical(p, vapply(s, function(x) .exact_p(x, 200L, 3000L, 750L, 2L, be), 1))
    expect_identical(p[23], .P_FLOOR)
  }
})

test_that("a large tied ranking agrees with direct sampling and with separate runs", {
  set.seed(6)
  N <- 12000L
  g <- sprintf("g%05d", seq_len(N))
  rs <- round(rnorm(N), 2) # a few hundred blocks, up to about 50 genes
  top <- g[order(-rs, g, method = "radix")]
  sets <- list(
    UP = c(top[sample.int(1500, 14)], sample(g, 26)), DOWN = c(top[N - sample.int(900, 10)], sample(g, 50)),
    R1 = sample(g, 40), R2 = sample(g, 60), BIG = sample(g, 900)
  )
  sets <- lapply(sets, unique)
  run <- function(d) ohg_enrichment_quiet(g, sets, rank_stat = rs, direction = d)
  r <- run("both")
  sep <- rbind(run("up"), run("down"))
  cols <- setdiff(names(r), "p_adjust")
  key <- function(x) order(x$pathway, x$direction)
  expect_identical(r[key(r), cols], sep[key(sep), cols])
  # share of random placements that score at least as well
  B <- 4000L
  sorted <- sort(rs, decreasing = TRUE)
  L <- attr(r, "L_used")
  be <- list(up = .block_ends(tie_boundaries(sorted), N), down = .block_ends(tie_boundaries(rev(sorted)), N))
  z <- vapply(which(r$set_size < 100), function(i) {
    m <- r$set_size[i]
    x <- .mhg_draws(.null_hits(.null_counts(N, m, B, L), L), m, N, be[[r$direction[i]]], L)$log_stat
    p <- r$p_value[i]
    (mean(.log_le(x, -r$neg_log10_mHG[i] * log(10))) - p) / sqrt(p * (1 - p) / B)
  }, numeric(1))
  expect_lt(max(abs(z)), 4)
})

test_that("the output equals the golden of the exact engine", {
  golden <- readRDS(test_path("fixtures", "exact_golden.rds"))
  expect_setequal(names(golden), names(exact_scenarios()))
  num <- c("p_value", "p_adjust", "neg_log10_mHG", "E_obs", "E_null", "NLES", "NLES_signed")
  for (nm in names(golden)) {
    got <- run_exact_scenario(nm)
    expect_identical(names(got), names(golden[[nm]]))
    rest <- setdiff(names(got), num)
    expect_identical(got[rest], golden[[nm]][rest], label = nm)
    # phyper() and the libm differ by a few ulps across platforms
    expect_equal(got[num], golden[[nm]][num], tolerance = 1e-12, label = nm)
    expect_identical(attributes(got)[c("L_used", "X_used")], attributes(golden[[nm]])[c("L_used", "X_used")])
  }
})
