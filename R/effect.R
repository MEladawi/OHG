#' Normalized leading-edge score (NLES) and observed magnitude
#'
#' Sizes the observed leading-edge magnitude against the permutation null of
#' leading-edge magnitudes for the same set size and direction:
#' `NLES = E_obs / E_null`, a ratio to the null median. `1` is a typical random leading
#' edge, `2` twice its magnitude, `0.5` half. It is never negative, so
#' `NLES_signed = dir_sign * NLES` carries the tested direction in its sign, like
#' GSEA's NES. It is a descriptive relative magnitude, not a significance statistic, and
#' it is scale-invariant in `weight`.
#'
#' The magnitude axis is always `abs(weight)`; the sign of `weight` is never read
#' (direction comes from `dir_sign`). The null is conditioned on a non-empty
#' leading edge: draws whose hits all fall below the cutoff cap are excluded. The
#' column -- not the pathway -- is gated to `NA`, and `NLES_status` names the reason:
#'
#' * `"ok"`: `NLES` reported.
#' * `"no_weight"`: `weight` is `NULL`.
#' * `"insufficient_perm"`: fewer than `min_perm_nles` null draws with a non-empty
#'   leading edge.
#' * `"zero_null_median"`: `E_null` is 0.
#' * `"nonfinite"`: `E_obs`, `E_null` or the ratio `E_obs / E_null` is not finite.
#'
#' [ohg_enrichment()] computes the null summary once per set size and direction; this
#' function does both steps for one pathway.
#'
#' @param le_obs Integer positions of the observed leading-edge hits.
#' @param weight Numeric per-gene magnitude aligned to the ranked list, or `NULL`.
#' @param le_idx_b List of per-permutation leading-edge position vectors.
#' @param dir_sign `+1` (up run) or `-1` (down run).
#' @param robust If `TRUE`, use the median; if `FALSE`, the mean.
#' @param min_perm_nles Minimum number of null draws with a non-empty leading edge.
#'
#' @return A list with `E_obs`, `E_null`, `n_perm_nles` (null draws with a non-empty
#'   leading edge, the number `E_null` rests on), `NLES`, `NLES_signed` and
#'   `NLES_status`.
#'
#' @noRd
compute_effect <- function(le_obs, weight, le_idx_b, dir_sign, robust, min_perm_nles) {
  summary <- if (!is.null(weight)) {
    .nles_null_summary(.eb_from_leidx(le_idx_b, weight, robust), robust, min_perm_nles)
  }
  .nles_from_summary(le_obs, weight, dir_sign, summary)
}

# The center of a set of magnitudes: median or mean. Both add values before they divide,
# which can overflow for finite values near the end of the double range; the sum is then
# taken over the values divided by their number. Internal.
.center <- function(robust) {
  f <- if (robust) stats::median else mean
  function(x) {
    out <- f(x)
    if (length(x) > 0L && !is.finite(out) && all(is.finite(x))) {
      out <- f(x / length(x)) * length(x)
    }
    out
  }
}

# Leading-edge magnitudes of the null draws from their leading-edge indices. `weight`
# (= ctx$w) is SIGNED, so this helper owns the abs; the magnitude axis is always
# abs(weight). A null draw whose hits all fall below the cutoff cap L has no leading
# edge (le_idx = integer(0)) and therefore no magnitude. It is dropped, so the null is
# the distribution of leading-edge magnitude GIVEN a non-empty leading edge -- the same
# event the observed statistic conditions on. Internal.
.eb_from_leidx <- function(le_idx_b, weight, robust) {
  w <- abs(weight)
  center <- .center(robust)
  le_idx_b <- le_idx_b[lengths(le_idx_b) > 0L]
  vapply(le_idx_b, function(idx) as.double(center(w[idx])), numeric(1))
}

# .eb_from_leidx() for the leading edges of one .mhg_draws() call, without a loop over the
# draws for the median. The mean keeps one mean() per draw: a sum by group rounds
# differently. Internal.
.eb_from_draws <- function(edges, weight, robust) {
  x <- as.double(abs(weight))[edges$pos] # an integer sum could overflow
  if (!robust) {
    return(vapply(split(x, edges$draw), .center(FALSE), numeric(1), USE.NAMES = FALSE))
  }
  x <- x[order(edges$draw, x, method = "radix")]
  n <- edges$overlap[edges$overlap > 0L]
  before <- cumsum(n) - n
  mid <- x[before + (n + 1L) %/% 2L]
  even <- n %% 2L == 0L
  lower <- mid[even]
  upper <- x[(before + n %/% 2L + 1L)[even]]
  half <- (lower + upper) / 2
  over <- !is.finite(half)
  half[over] <- lower[over] / 2 + upper[over] / 2
  mid[even] <- half
  mid
}

# Summarize the null magnitudes E_b of ONE set size and direction: the null median
# E_null, the number of usable draws B (E_b holds one entry per draw WITH a leading
# edge) and the gate status. It depends only on (E_b, robust, min_perm_nles), never on
# an observed pathway, so every pathway of the group shares it. Beyond the count gate
# the ratio needs only a positive finite E_null: no threshold, no pseudocount, so it
# stays scale-invariant in the weights. Internal.
.nles_null_summary <- function(E_b, robust, min_perm_nles) {
  center <- .center(robust)
  B <- length(E_b)
  # NA, not the NaN that mean(numeric(0)) gives, when no draw had a leading edge
  E_null <- if (B == 0L) NA_real_ else center(E_b)
  status <- if (B < min_perm_nles) {
    "insufficient_perm"
  } else if (!is.finite(E_null)) {
    "nonfinite"
  } else if (E_null <= 0) {
    "zero_null_median"
  } else {
    "ok"
  }
  list(center = center, E_null = E_null, B = B, status = status)
}

# One warning text for the NLES gates that fired in a run: `summaries` are the
# .nles_null_summary() of each set size and direction, `n_rows` the pathway rows each
# one serves. NULL when nothing fired. Internal.
.nles_gate_message <- function(summaries, n_rows, robust, min_perm_nles) {
  status <- vapply(summaries, `[[`, "", "status")
  where <- function(k) {
    sprintf(
      "%d pathway row(s) in %d set-size/direction group(s)", sum(n_rows[k]), sum(k)
    )
  }
  parts <- character(0)
  k <- status == "insufficient_perm"
  if (any(k)) {
    parts <- c(parts, sprintf(
      paste0(
        "NLES skipped for %s: fewer than min_perm_nles = %d permutations had a ",
        "non-empty leading edge (as few as %d), too few to size the effect reliably. ",
        "Raise `n_perm`."
      ),
      where(k), min_perm_nles, min(vapply(summaries[k], `[[`, integer(1), "B"))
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
  if (length(parts) == 0L) NULL else paste(parts, collapse = "\n")
}

# Size ONE observed leading edge against the null summary of its group. NLES is >= 0,
# so NLES_signed never points against the tested direction. `summary = NULL` means no
# weight. Internal.
.nles_from_summary <- function(le_obs, weight, dir_sign, summary) {
  if (is.null(summary)) {
    return(list(
      E_obs = NA_real_, E_null = NA_real_, n_perm_nles = NA_integer_, NLES = NA_real_,
      NLES_signed = NA_real_, NLES_status = "no_weight"
    ))
  }
  E_obs <- summary$center(abs(weight[le_obs]))
  status <- summary$status
  nles <- if (status == "ok") E_obs / summary$E_null else NA_real_
  # E_obs, or the ratio itself (1e200 / 1e-200), can be beyond the double range.
  if (status == "ok" && !is.finite(nles)) {
    status <- "nonfinite"
    nles <- NA_real_
  }
  list(
    E_obs = E_obs, E_null = summary$E_null, n_perm_nles = summary$B, NLES = nles,
    NLES_signed = dir_sign * nles, NLES_status = status
  )
}
