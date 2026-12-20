#' Normalized leading-edge score (NLES) and observed magnitude
#'
#' Expresses the observed leading-edge magnitude as a ratio to the permutation
#' null of leading-edge magnitudes for the same set size, in the spirit of GSEA's
#' NES (observed score divided by the same-sign null mean). `NLES = 1` is a typical
#' random leading edge, `> 1` larger effects, `< 1` smaller ones; it is never
#' negative, so `NLES_signed = dir_sign * NLES` always carries the tested direction
#' in its sign. The magnitude axis is always `abs(weight)`; the sign of `weight` is
#' never read (direction comes from `dir_sign`). The null is conditioned on a
#' non-empty leading edge: permutation draws whose hits all fall below the cutoff
#' cap have no leading-edge magnitude and are excluded, matching the event the
#' observed statistic conditions on. The column -- not the pathway -- is gated to
#' `NA` when too few non-empty draws remain or the null center is ~0.
#'
#' @param le_obs Integer positions of the observed leading-edge hits.
#' @param weight Numeric per-gene magnitude aligned to the ranked list, or `NULL`.
#' @param le_idx_b List of per-permutation leading-edge position vectors.
#' @param dir_sign `+1` (up run) or `-1` (down run).
#' @param robust If `TRUE`, center with the median; if `FALSE`, the mean.
#' @param min_perm_nles Minimum number of non-empty permutations for a reported NLES.
#' @param min_nles_support Deprecated and ignored (it guarded the spread of the
#'   former z-score form of NLES, which the ratio no longer uses).
#'
#' @return A list with `E_obs`, `NLES`, and `NLES_signed`.
#'
#' @examples
#' null <- ohg_permutation_null(N = 100L, m = 8L, B = 1500L)
#' compute_effect(1:6, runif(100), null$le_idx_b, 1, TRUE, 1000L)
#'
#' @export
compute_effect <- function(le_obs, weight, le_idx_b, dir_sign, robust,
                           min_perm_nles, min_nles_support = NULL) {
  if (is.null(weight)) {
    return(list(E_obs = NA_real_, NLES = NA_real_, NLES_signed = NA_real_))
  }
  summary <- .nles_null_summary(le_idx_b, weight, robust, min_perm_nles)
  .nles_from_summary(le_obs, weight, dir_sign, summary)
}

# Single definition of E_b -- the per-permutation null leading-edge
# magnitudes -- from leading-edge indices. `weight` (= ctx$w) is SIGNED, so
# this helper owns the abs; the magnitude axis is always abs(weight). Both the
# fixed-B path (.nles_null_summary) and the adaptive path
# (.adaptive_draw_increment) call this, so their E_b match by construction.
# Internal kernel helper (cf. .mhg_core).
.eb_from_leidx <- function(le_idx_b, weight, robust) {
  w <- abs(weight)
  center <- if (robust) stats::median else mean
  # A null draw whose hits all fall below the cutoff cap L has no top-L leading
  # edge (le_idx = integer(0)) and therefore no leading-edge magnitude. Drop it
  # so the null is the distribution of leading-edge magnitude GIVEN a non-empty
  # leading edge -- the same event the observed statistic conditions on. Coercing
  # an empty draw to center(numeric(0)) = NA instead would poison E_b with NAs,
  # collapsing the spread to NA and silently gating NLES off for every pathway.
  le_idx_b <- le_idx_b[lengths(le_idx_b) > 0L]
  vapply(le_idx_b, function(idx) center(w[idx]), numeric(1))
}

# Summarize a precomputed null E_b vector for ONE set size+direction: its center
# and the stability gates, plus the single warning. Depends only on (E_b, robust,
# min_perm_nles) -- never on the observed pathway -- so every pathway of a given
# size+direction shares it. E_b holds one entry per null draw WITH a non-empty
# leading edge (empty draws are dropped upstream in .eb_from_leidx), so
# B = length(E_b) counts the informative draws. Two gates: too few informative
# draws (B < min_perm_nles), or a null center that is ~0 relative to the largest
# null magnitude, where the ratio E_obs / center would blow up on noise. A zero
# null SPREAD is not a gate: with constant weights every edge has the same
# magnitude and the ratio is exactly 1. Internal kernel helper (cf. .mhg_core).
.nles_summary_from_Eb <- function(E_b, robust, min_perm_nles) {
  center <- if (robust) stats::median else mean
  B <- length(E_b)
  center_b <- if (B > 0L) center(E_b) else NA_real_
  eps <- .Machine$double.eps^0.5

  msg <- NULL
  if (B < min_perm_nles) {
    msg <- sprintf(
      paste0(
        "NLES skipped: only %d permutation(s) with a non-empty leading edge ",
        "(< min_perm_nles = %d), too few to size the effect reliably. Increase ",
        "`n_perm`."
      ),
      B, min_perm_nles
    )
  } else if (!is.finite(center_b) || center_b <= eps * max(E_b)) {
    msg <- paste0(
      "NLES skipped: the permutation null's typical leading-edge magnitude is ~0. ",
      "This usually means the `weight` vector is dominated by exact-zero values ",
      "(e.g. heavy shrinkage), so the ratio to the null would be unstable."
    )
  }
  if (!is.null(msg)) warning(msg, call. = FALSE)

  list(center = center, center_b = center_b, gated = !is.null(msg))
}

# Summarize the permutation null of leading-edge magnitudes for ONE set size
# from a fresh le_idx_b (fixed-B path / compute_effect). Builds E_b via the
# shared .eb_from_leidx() helper, then delegates to .nles_summary_from_Eb().
# The hot path (ohg_enrichment, method = "permutation") computes this once per
# size and reuses it across all pathways of that size. Internal kernel helper
# (cf. .mhg_core).
.nles_null_summary <- function(le_idx_b, weight, robust, min_perm_nles) {
  E_b <- .eb_from_leidx(le_idx_b, weight, robust)
  .nles_summary_from_Eb(E_b, robust, min_perm_nles)
}

# Express ONE observed leading edge as a ratio to a precomputed null summary.
# Cheap per-pathway step: the observed center and a divide. The ratio is >= 0, so
# NLES_signed = dir_sign * NLES never points against the tested direction (a
# centered z-score would: a below-typical down edge would come out positive).
# Internal kernel helper (cf. .mhg_core).
.nles_from_summary <- function(le_obs, weight, dir_sign, summary) {
  if (is.null(weight)) {
    return(list(E_obs = NA_real_, NLES = NA_real_, NLES_signed = NA_real_))
  }
  E_obs <- summary$center(abs(weight)[le_obs])
  if (summary$gated) {
    return(list(E_obs = E_obs, NLES = NA_real_, NLES_signed = NA_real_))
  }
  nles <- E_obs / summary$center_b
  list(E_obs = E_obs, NLES = nles, NLES_signed = dir_sign * nles)
}
