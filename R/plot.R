#' Plot the running leading-edge curve for one gene set
#'
#' Shows the cumulative number of pathway genes along the ranked list, scanned from
#' the tested end, and marks the optimal mHG cutoff. The list is prepared exactly as
#' in [ohg_enrichment()]: sorted by `rank_stat`, de-duplicated, reversed for
#' `direction = "down"`, with the same tie blocks and `L`/`X` restriction, so the
#' marked cutoff and overlap match the result row for the same pathway and
#' direction. Requires the suggested `ggplot2` package.
#'
#' @param ranked_genes Character vector. When `rank_stat` is supplied the order is
#'   irrelevant (the plot sorts by it); with `rank_stat = NULL` it is the ranking.
#' @param gene_set Character vector of pathway genes.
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
  if (!is.character(gene_set) && !is.factor(gene_set)) {
    stop("`gene_set` must be a character vector of gene ids.", call. = FALSE)
  }
  if (length(max_cutoff_frac) != 1L || !is.numeric(max_cutoff_frac) ||
    !is.finite(max_cutoff_frac) || max_cutoff_frac <= 0 || max_cutoff_frac > 1) {
    stop("`max_cutoff_frac` must be a single number in (0, 1].", call. = FALSE)
  }
  if (length(min_hits) != 1L || !is.numeric(min_hits) || !is.finite(min_hits) ||
    min_hits < 1 || min_hits != round(min_hits) || min_hits > .Machine$integer.max) {
    stop("`min_hits` must be a single integer >= 1.", call. = FALSE)
  }
  # Same preprocessing as ohg_enrichment(): id checks, sort, de-duplication.
  v <- validate_inputs(ranked_genes, rank_stat, weight = NULL)
  rg <- v$ranked_genes
  rs <- v$rank_stat
  if (direction == "down") {
    rg <- rev(rg)
    rs <- if (is.null(rs)) NULL else rev(rs)
  }
  N <- v$N
  L <- .cutoff_limit(max_cutoff_frac, N)
  t_eff <- intersect(.clean_members(gene_set), rg)
  stat <- .observed_stat(
    rg, t_eff, N,
    boundaries = tie_boundaries(rs, n = N), L = L, X = as.integer(min_hits)
  )

  df <- tibble::tibble(rank = seq_len(N), cum_hits = cumsum(rg %in% t_eff))
  p <- ggplot2::ggplot(df, ggplot2::aes(x = rank, y = cum_hits)) +
    ggplot2::geom_step()
  if (!is.na(stat$cutoff)) {
    p <- p + ggplot2::geom_vline(
      xintercept = stat$cutoff, linetype = "dashed", colour = "firebrick"
    )
  }
  p +
    ggplot2::labs(
      x = sprintf("Rank position (from the %s end)", if (direction == "up") "top" else "bottom"),
      y = "Cumulative pathway genes",
      title = "OHG leading edge",
      subtitle = if (is.na(stat$cutoff)) {
        sprintf("%s: no eligible cutoff within the top %d", direction, L)
      } else {
        sprintf(
          "%s: cutoff = %d, overlap = %d of %d", direction, stat$cutoff,
          stat$overlap, length(t_eff)
        )
      }
    ) +
    ggplot2::theme_minimal()
}
