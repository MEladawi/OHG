test_that("plot marks the same cutoff and overlap as ohg_enrichment, both tails", {
  skip_if_not_installed("ggplot2")
  set.seed(2)
  N <- 200L
  genes <- paste0("g", seq_len(N))
  rs <- rnorm(N)
  bot <- genes[order(rs)]
  set <- c(bot[c(1:4, 9, 15)], sample(genes, 6))
  res <- suppressWarnings(ohg_enrichment(genes, list(S = set),
    rank_stat = rs, direction = "both"
  ))
  for (dir in c("up", "down")) {
    row <- res[res$direction == dir, ]
    if (nrow(row) == 0L) next
    p <- plot_ohg_leading_edge(genes, set, rank_stat = rs, direction = dir)
    b <- ggplot2::ggplot_build(p)
    expect_identical(as.integer(b$data[[2]]$xintercept), row$cutoff_rank)
    # the curve at the marker equals the reported overlap
    expect_identical(p$data$cum_hits[row$cutoff_rank], row$overlap)
  }
})

test_that("plot rejects duplicated ids and handles a set with no eligible cutoff", {
  skip_if_not_installed("ggplot2")
  genes <- c(paste0("g", 1:40), "g1") # duplicate id
  expect_error(
    plot_ohg_leading_edge(genes, c("g1", "g2", "g3"), rank_stat = c(40:1, 0.5)),
    "1 duplicated id\\(s\\) \\(g1\\)"
  )
  p <- plot_ohg_leading_edge(genes[1:40], c("g1", "g2", "g3"), rank_stat = 40:1)
  expect_identical(max(p$data$cum_hits), 3L)
  q <- plot_ohg_leading_edge(paste0("g", 1:40), c("g38", "g39", "g40"))
  expect_length(ggplot2::ggplot_build(q)$data, 1L) # no cutoff line
  expect_match(q$labels$subtitle, "no eligible cutoff")
})

test_that("plot arguments are validated like ohg_enrichment()'s", {
  skip_if_not_installed("ggplot2")
  g <- paste0("g", 1:50)
  expect_error(plot_ohg_leading_edge(g, g[1:3], max_cutoff_frac = 5), "max_cutoff_frac")
  expect_error(plot_ohg_leading_edge(g, g[1:3], min_hits = -2), "min_hits")
  expect_error(plot_ohg_leading_edge(g, list("g1", "g2")), "gene_set")
  p <- plot_ohg_leading_edge(g, g[c(6:8)], max_cutoff_frac = 0.14, min_hits = 3L)
  # 0.14 * 50 is 7.000000000000001; snapped, L = 7 holds only two of the three hits
  expect_match(p$labels$subtitle, "no eligible cutoff within the top 7")
})
