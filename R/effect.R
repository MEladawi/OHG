#' Normalized leading-edge score (NLES) and observed magnitude
#'
#' Sizes the observed leading-edge magnitude against the permutation null of
#' leading-edge magnitudes for the same set size and direction. Two forms are
#' reported:
#'
#' * `NLES = E_obs / E_null`, a ratio to the null median (`E_null`). `1` is a typical
#'   random leading edge, `2` twice its magnitude, `0.5` half. It is never negative,
#'   so `NLES_signed = dir_sign * NLES` carries the tested direction in its sign,
#'   like GSEA's NES. It is a descriptive relative magnitude, not a significance
#'   statistic, and it is scale-invariant in `weight`.
#' * `NLES_z = (E_obs - E_null) / spread(E_b)`, the robust z-score (median/MAD by
#'   default) that `NLES` meant before version 2.0.0. `NLES < 1` exactly when
#'   `NLES_z < 0`.
#'
#' The magnitude axis is always `abs(weight)`; the sign of `weight` is never read
#' (direction comes from `dir_sign`). The null is conditioned on a non-empty
#' leading edge: draws whose hits all fall below the cutoff cap are excluded. The
#' columns -- not the pathway -- are gated to `NA`, and `NLES_status` names the
#' reason for `NLES`:
#'
#' * `"ok"`: `NLES` reported.
#' * `"no_weight"`: `weight` is `NULL`.
#' * `"insufficient_perm"`: fewer than `min_perm_nles` null draws with a non-empty
#'   leading edge (`NLES` and `NLES_z` are both `NA`).
#' * `"zero_null_median"`: `E_null` is not a positive finite number.
#' * `"nonfinite"`: `E_obs` or the ratio `E_obs / E_null` is not finite.
#'
#' `NLES_z` keeps its own validity rules on top of these: it is also `NA` when the
#' null spread is ~0 (at most `sqrt(.Machine$double.eps)` times the largest null
#' magnitude, a relative test, so `NLES_z` does not depend on the scale of
#' `weight`) or the null has fewer than `min_nles_support` distinct magnitudes. A
#' zero spread does not affect `NLES`.
#'
#' @param le_obs Integer positions of the observed leading-edge hits.
#' @param weight Numeric per-gene magnitude aligned to the ranked list, or `NULL`.
#' @param le_idx_b List of per-permutation leading-edge position vectors.
#' @param dir_sign `+1` (up run) or `-1` (down run).
#' @param robust If `TRUE`, use median/MAD; if `FALSE`, mean/SD.
#' @param min_perm_nles Minimum number of null draws with a non-empty leading edge.
#' @param min_nles_support Minimum number of distinct null magnitudes for `NLES_z`.
#'
#' @return A list with `E_obs`, `E_null`, `n_perm_nles` (null draws with a non-empty
#'   leading edge, the number `E_null` rests on), `NLES`, `NLES_signed`, `NLES_z`,
#'   and `NLES_status`.
#'
#' @examples
#' null <- ohg_permutation_null(N = 100L, m = 8L, B = 1500L)
#' compute_effect(1:6, runif(100), null$le_idx_b, 1, TRUE, 1000L, 10L)
#'
#' @export
compute_effect <- function(le_obs, weight, le_idx_b, dir_sign, robust,
                           min_perm_nles, min_nles_support = 10L) {
  if (is.null(weight)) {
    return(.nles_from_summary(le_obs, NULL, dir_sign, NULL))
  }
  summary <- .nles_null_summary(
    le_idx_b, weight, robust, min_perm_nles, min_nles_support
  )
  .nles_from_summary(le_obs, weight, dir_sign, summary)
}

# Null draws needed so that at least `min_perm_nles` of them have a non-empty leading
# edge. A draw has one when at least X of its m hits sit at or above the deepest
# eligible cutoff k (the last tie boundary at or above L), which is a hypergeometric
# event: with max_cutoff_frac = 0.25 it has probability 0.58 at m = 3, X = 1 and
# 0.08 at m = 10, X = 5. The number of draws until the min_perm_nles-th such draw is
# negative binomial, and its 1 - 1e-6 quantile is returned (Inf when the event is
# impossible). Everything here is fixed before any draw is made and does not involve
# gene-set membership, so the null stays independent of the results. Internal.
.nles_draws_needed <- function(min_perm_nles, m, N, L, X, boundaries) {
  k <- boundaries[boundaries <= L]
  rate <- if (length(k) == 0L) {
    0
  } else {
    stats::phyper(X - 1L, m, N - m, k[length(k)], lower.tail = FALSE)
  }
  if (rate <= 0) {
    return(Inf)
  }
  min_perm_nles + stats::qnbinom(1e-6, min_perm_nles, min(rate, 1), lower.tail = FALSE)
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

# Summarize a precomputed null E_b vector for ONE set size+direction: the null
# median E_null, the spread and the gates; with `warn = TRUE` one warning naming
# the gates that fired (ohg_enrichment passes FALSE and warns once per run). Depends
# only on (E_b, robust, gates) -- never on the observed pathway -- so every pathway
# of a given size+direction shares it. E_b holds one entry per null draw WITH a
# non-empty leading edge (empty draws are dropped upstream in .eb_from_leidx), so
# B = length(E_b) counts the informative draws.
#
# Gates. The count gate (B < min_perm_nles) blanks both NLES and NLES_z. The ratio
# NLES otherwise needs only a positive finite E_null: no threshold, no pseudocount,
# so it stays scale-invariant. NLES_z keeps its own rules (near-zero spread, too
# few distinct magnitudes), computed exactly as before so NLES_z reproduces the
# former NLES on the same E_b. Internal kernel helper (cf. .mhg_core).
.nles_summary_from_Eb <- function(E_b, robust, min_perm_nles, min_nles_support,
                                  warn = TRUE) {
  center <- if (robust) stats::median else mean
  scale_fn <- if (robust) stats::mad else stats::sd

  B <- length(E_b)
  spread <- scale_fn(E_b)
  eps <- .Machine$double.eps^0.5
  n_distinct <- length(unique(E_b))
  # NA, not the NaN that mean(numeric(0)) gives, when no draw had a leading edge
  E_null <- if (B == 0L) NA_real_ else center(E_b)

  status <- if (B < min_perm_nles) {
    "insufficient_perm"
  } else if (!is.finite(E_null) || E_null <= 0) {
    "zero_null_median"
  } else {
    "ok"
  }
  # Relative to the null's own scale: an absolute threshold gated NLES_z off for
  # every pathway when weight sat on a small scale (1e-9), although the z-score is
  # scale-invariant. All-zero E_b gives 0 <= 0, still degenerate.
  degenerate_spread <- !is.finite(spread) || spread <= eps * max(abs(E_b))
  z_gated <- B < min_perm_nles || degenerate_spread ||
    n_distinct < min_nles_support

  # Which gates fired, for the warning. The count gate blanks both columns, so the
  # NLES_z-only gates are not reported on top of it.
  gate <- list(
    status = status, B = B,
    spread = status != "insufficient_perm" && degenerate_spread,
    support = status != "insufficient_perm" && !degenerate_spread &&
      n_distinct < min_nles_support
  )
  if (warn) {
    msg <- .nles_gate_message(
      list(gate), NULL, robust, min_perm_nles, min_nles_support
    )
    if (!is.null(msg)) warning(msg, call. = FALSE)
  }

  list(
    center = center, E_null = E_null, spread = spread, B = B,
    status = status, z_gated = z_gated, gate = gate
  )
}

# One warning text for the NLES gates that fired in one or more null summaries
# (`gates`: gate records from .nles_summary_from_Eb; `n_rows`: pathway rows per
# summary, or NULL for a single standalone summary). One sentence per gate, naming
# how many set-size/direction groups and rows it hit; NULL when nothing fired.
# `raise` names the argument that buys more usable draws. ohg_enrichment() calls it
# once per run, so a run warns at most once. Internal.
.nles_gate_message <- function(gates, n_rows, robust, min_perm_nles, min_nles_support,
                               raise = "`n_perm`") {
  where <- function(k) {
    if (is.null(n_rows)) {
      return("this null")
    }
    sprintf(
      "%d pathway row(s) in %d set-size/direction group(s)",
      sum(n_rows[k]), sum(k)
    )
  }
  status <- vapply(gates, `[[`, "", "status")
  spread <- vapply(gates, `[[`, logical(1), "spread")
  support <- vapply(gates, `[[`, logical(1), "support")
  B <- vapply(gates, `[[`, numeric(1), "B")
  parts <- character(0)
  k <- status == "insufficient_perm"
  if (any(k)) {
    parts <- c(parts, sprintf(
      paste0(
        "NLES and NLES_z skipped for %s: fewer than min_perm_nles = %d permutations ",
        "had a non-empty leading edge (as few as %d), too few to size the effect ",
        "reliably. Increase %s."
      ),
      where(k), min_perm_nles, as.integer(min(B[k])), raise
    ))
  }
  k <- status == "zero_null_median"
  if (any(k)) {
    parts <- c(parts, sprintf(
      paste0(
        "NLES skipped for %s: the permutation null's %s leading-edge magnitude is ",
        "not positive. This usually means `weight` is dominated by exact zeros."
      ),
      where(k), if (robust) "median" else "mean"
    ))
  }
  if (any(spread)) {
    parts <- c(parts, sprintf(
      paste0(
        "NLES_z skipped for %s: the permutation null has near-zero spread ",
        "(%s(E_b) ~= 0 relative to its magnitudes), so the z-score is undefined.%s"
      ),
      where(spread), if (robust) "mad" else "sd",
      if (all(status[spread] == "ok")) " NLES (the ratio) is unaffected." else ""
    ))
  }
  if (any(support)) {
    parts <- c(parts, sprintf(
      paste0(
        "NLES_z skipped for %s: the permutation null has fewer than ",
        "min_nles_support = %d distinct leading-edge magnitudes, too thin to ",
        "standardize against."
      ),
      where(support), min_nles_support
    ))
  }
  if (length(parts) == 0L) NULL else paste(parts, collapse = "\n")
}

# Summarize the permutation null of leading-edge magnitudes for ONE set size
# from a fresh le_idx_b (fixed-B path / compute_effect). Builds E_b via the
# shared .eb_from_leidx() helper, then delegates to .nles_summary_from_Eb().
# The hot path (ohg_enrichment, method = "permutation") computes this once per
# size and reuses it across all pathways of that size. Internal kernel helper
# (cf. .mhg_core).
.nles_null_summary <- function(le_idx_b, weight, robust, min_perm_nles,
                               min_nles_support, warn = TRUE) {
  E_b <- .eb_from_leidx(le_idx_b, weight, robust)
  .nles_summary_from_Eb(E_b, robust, min_perm_nles, min_nles_support, warn = warn)
}

# Size ONE observed leading edge against a precomputed null summary: the observed
# center, a ratio and a z-score. NLES is >= 0, so NLES_signed never points against
# the tested direction. `summary = NULL` (or weight = NULL) means no weight.
# Internal kernel helper (cf. .mhg_core).
.nles_from_summary <- function(le_obs, weight, dir_sign, summary) {
  if (is.null(weight) || is.null(summary)) {
    return(list(
      E_obs = NA_real_, E_null = NA_real_, n_perm_nles = NA_integer_, NLES = NA_real_,
      NLES_signed = NA_real_, NLES_z = NA_real_, NLES_status = "no_weight"
    ))
  }
  E_obs <- summary$center(abs(weight)[le_obs])
  status <- if (summary$status != "ok") {
    summary$status
  } else if (!is.finite(E_obs)) {
    "nonfinite"
  } else {
    "ok"
  }
  nles <- if (status == "ok") E_obs / summary$E_null else NA_real_
  # The ratio itself can overflow (1e200 / 1e-200): not a finite magnitude.
  if (status == "ok" && !is.finite(nles)) {
    status <- "nonfinite"
    nles <- NA_real_
  }
  nles_z <- if (summary$z_gated || !is.finite(E_obs)) {
    NA_real_
  } else {
    (E_obs - summary$E_null) / summary$spread
  }
  if (!is.finite(nles_z)) nles_z <- NA_real_
  list(
    E_obs = E_obs, E_null = summary$E_null, n_perm_nles = summary$B, NLES = nles,
    NLES_signed = dir_sign * nles, NLES_z = nles_z, NLES_status = status
  )
}
