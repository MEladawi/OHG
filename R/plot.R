#' Plot the running leading-edge curve for one gene set
#'
#' Shows the cumulative number of pathway genes along the ranked list, scanned from
#' the tested end, and marks the optimal mHG cutoff. The list is prepared exactly as
#' in [ohg_enrichment()]: sorted by `rank_stat`, checked for duplicates, reversed for
#' `direction = "down"`, with the same tie blocks and `L`/`X` restriction, so the
#' marked cutoff and overlap match the result row for the same pathway and
#' direction. Requires the suggested `ggplot2` package.
#'
#' @param ranked_genes Character vector of unique gene ids, whole-number ids, which
#'   become text, or a factor, which gives its labels. When `rank_stat` is supplied the order is irrelevant (the plot sorts by
#'   it); with `rank_stat = NULL` it is the ranking.
#' @param gene_set Pathway genes: a character vector, whole-number ids or a factor.
#' @param rank_stat Optional numeric ordering statistic for a tie-aware cutoff.
#' @param max_cutoff_frac,min_hits XL-mHG restriction for the marked cutoff, as in
#'   [ohg_enrichment()] (`L = ceil(max_cutoff_frac * N)`, `X = min_hits`); the
#'   defaults match its defaults. Pass the values used for the analysis.
#' @param direction `"up"` (scan from the top of the list) or `"down"` (scan from
#'   the bottom). Use the `direction` of the result row you are plotting.
#'
#' @return A `ggplot` object.
#'
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   genes <- paste0("g", 1:50)
#'   lfc <- rnorm(50)
#'   p <- runif(50)
#'   # same recipe as ohg_enrichment(): rank by signed significance sign(lfc) * -log10(p)
#'   plot_ohg_leading_edge(
#'     genes, genes[c(1, 2, 3, 20)],
#'     rank_stat = sign(lfc) * -log10(p)
#'   )
#' }
#'
#' @export
plot_ohg_leading_edge <- function(ranked_genes, gene_set, rank_stat = NULL,
                                  max_cutoff_frac = 0.25, min_hits = 1L,
                                  direction = c("up", "down")) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "`plot_ohg_leading_edge()` needs the 'ggplot2' package (in Suggests).",
      call. = FALSE
    )
  }
  direction <- match.arg(direction)
  gene_set <- .as_vector(gene_set, "gene_set")
  if (!.is_ids(gene_set)) {
    stop("`gene_set` must be a vector of gene ids (text, whole numbers or a factor).", call. = FALSE)
  }
  .check_fraction(max_cutoff_frac, "max_cutoff_frac")
  min_hits <- .check_count(min_hits, "min_hits")
  # Same preprocessing as ohg_enrichment(): id checks, sort.
  v <- validate_inputs(ranked_genes, rank_stat, weight = NULL)
  N <- v$N
  L <- .cutoff_limit(max_cutoff_frac, N)
  ctx <- .run_context(v, direction, L)
  is_hit <- ctx$rg %in% .clean_sets(list(gene_set))[[1L]]
  m <- sum(is_hit)
  stat <- .mhg_core(is_hit, m, N, ctx$boundaries, L = L, X = min_hits)

  subtitle <- if (is.na(stat$cutoff)) {
    sprintf("%s: no eligible cutoff within the top %d", direction, L)
  } else {
    sprintf("%s: cutoff = %d, overlap = %d of %d", direction, stat$cutoff, stat$overlap, m)
  }
  .leading_edge_plot(
    tibble::tibble(rank = seq_len(N), cum_hits = cumsum(is_hit)), stat$cutoff,
    sprintf("Rank position (from the %s end)", if (direction == "up") "top" else "bottom"),
    subtitle
  )
}

# Draws the curve. A ggplot keeps the frame it was made in, so it is made here, where the
# frame holds nothing but what is drawn. Internal.
.leading_edge_plot <- function(df, cutoff, x_label, subtitle) {
  p <- ggplot2::ggplot(df, ggplot2::aes(x = rank, y = cum_hits)) +
    ggplot2::geom_step()
  if (!is.na(cutoff)) {
    p <- p + ggplot2::geom_vline(
      xintercept = cutoff, linetype = "dashed", colour = "firebrick"
    )
  }
  p +
    ggplot2::labs(
      x = x_label, y = "Cumulative pathway genes", title = "OHG leading edge",
      subtitle = subtitle
    ) +
    ggplot2::theme_minimal()
}
