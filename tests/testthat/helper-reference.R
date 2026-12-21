# Slow, direct versions of what the package does in bulk, for the tests to compare with.
# They score every set with .mhg_core(), the definition of the statistic.

# The statistic of one gene set on a ranked list. `boundaries` are the ends of the tie
# blocks from tie_boundaries().
ohg_statistic <- function(ranked_genes, T_eff, boundaries = seq_along(ranked_genes),
                          L = length(ranked_genes), X = 1L) {
  is_hit <- ranked_genes %in% T_eff
  .mhg_core(is_hit, sum(is_hit), length(ranked_genes), boundaries, L = L, X = X)
}

# B null draws, scored one at a time: `log_stat_b`, `overlap_b` and the list `le_idx_b`.
ohg_permutation_null <- function(N, m, B, boundaries = seq_len(N), L = N, X = 1L) {
  draws <- lapply(.null_hits(.null_counts(N, m, B, L), L), function(pos) {
    .mhg_core(seq_len(N) %in% pos, m, N, boundaries, L = L, X = X)
  })
  list(
    log_stat_b = vapply(draws, `[[`, numeric(1), "log_stat"),
    overlap_b = vapply(draws, `[[`, integer(1), "overlap"),
    le_idx_b = lapply(draws, `[[`, "le_idx")
  )
}

# The magnitudes of null leading edges given as a list of positions. A draw without a
# leading edge has none.
eb_from_leidx <- function(le_idx_b, weight, robust) {
  center <- .center(robust)
  le_idx_b <- le_idx_b[lengths(le_idx_b) > 0L]
  vapply(le_idx_b, function(idx) as.double(center(abs(weight)[idx])), numeric(1))
}

# NLES of one leading edge `le_obs` against null leading edges.
compute_effect <- function(le_obs, weight, le_idx_b, dir_sign, robust, min_perm_nles) {
  summary <- if (!is.null(weight)) {
    .nles_null_summary(eb_from_leidx(le_idx_b, weight, robust), robust, min_perm_nles)
  }
  .nles_from_summary(le_obs, weight, dir_sign, summary)
}
