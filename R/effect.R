# NLES: the size of a leading edge against random leading edges of the same set size and
# direction. Internal.
#
# NLES = E_obs / E_null, a ratio to the null median. 1 is a typical random leading edge, 2
# twice its magnitude, 0.5 half. It is never negative, so NLES_signed = dir_sign * NLES
# carries the tested direction in its sign, like GSEA's NES. It is a descriptive relative
# magnitude, not a significance statistic, and it is scale-invariant in `weight`.
#
# The magnitude is always abs(weight); the sign of `weight` is never read (direction comes
# from `dir_sign`). The null is conditioned on a non-empty leading edge, the event the
# observed score conditions on: draws whose hits all fall below the cutoff cap have no
# magnitude and are left out. The column, not the pathway, is gated to NA, and NLES_status
# names the reason:
#
#   "ok"                 NLES reported
#   "no_weight"          `weight` is NULL
#   "insufficient_perm"  fewer than `min_perm_nles` draws with a leading edge
#   "zero_null"          E_null is 0
#   "nonfinite"          E_obs, E_null or their ratio is not finite

# The middle of two values, (lower + upper) / 2, also where the sum overflows. Internal.
.halfway <- function(lower, upper) {
  half <- (lower + upper) / 2
  over <- !is.finite(half)
  half[over] <- lower[over] / 2 + upper[over] / 2
  half
}

# The median, with the middle pair of an even count averaged by .halfway(). stats::median
# averages it with mean(), whose last bit depends on the platform's long double (it differs
# on arm64), so the observed and the null magnitudes, and every platform, use this one.
# Internal.
.median <- function(x) {
  n <- length(x)
  if (n == 0L) {
    return(NA_real_)
  }
  half <- (n + 1L) %/% 2L
  if (n %% 2L == 1L) {
    return(sort(x, partial = half)[half])
  }
  s <- sort(x, partial = half + 0:1)[half + 0:1]
  .halfway(as.double(s[1L]), as.double(s[2L])) # two large integers overflow their sum
}

# The center of a set of magnitudes: median or mean. The mean adds values before it
# divides, which can overflow for finite values near the end of the double range; it is
# then taken of the values divided by the largest one, which are at most 1, and scaled
# back. Internal.
.center <- function(x, robust) {
  f <- if (robust) .median else mean
  out <- f(x)
  if (length(x) > 0L && !is.finite(out) && all(is.finite(x))) {
    s <- max(abs(x))
    out <- f(x / s) * s
  }
  out
}

# The magnitudes of the leading edges of one .mhg_draws() call, one per draw that has a
# leading edge, without a loop over the draws for the median. The mean keeps one mean() per
# draw: a sum by group rounds differently. Internal.
.eb_from_draws <- function(edges, weight, robust) {
  x <- as.double(abs(weight))[edges$pos] # an integer sum could overflow
  if (!robust) {
    return(vapply(split(x, edges$draw), .center, numeric(1), robust = FALSE, USE.NAMES = FALSE))
  }
  x <- x[order(edges$draw, x, method = "radix")]
  n <- edges$overlap[edges$overlap > 0L]
  before <- cumsum(n) - n
  mid <- x[before + (n + 1L) %/% 2L]
  even <- n %% 2L == 0L
  mid[even] <- .halfway(mid[even], x[(before + n %/% 2L + 1L)[even]])
  mid
}

# Summarize the null magnitudes E_b of ONE set size and direction: their center E_null,
# their number B (draws with a leading edge) and the gate status. It never depends on an
# observed pathway, so every pathway of the group shares it. Beyond the count gate the
# ratio needs only a positive finite E_null: no threshold, no pseudocount, so it stays
# scale-invariant in the weights. Internal.
.nles_null_summary <- function(E_b, robust, min_perm_nles) {
  B <- length(E_b)
  # NA, not the NaN that mean(numeric(0)) gives, when no draw had a leading edge
  E_null <- if (B == 0L) NA_real_ else .center(E_b, robust)
  status <- if (B < min_perm_nles) {
    "insufficient_perm"
  } else if (!is.finite(E_null)) {
    "nonfinite"
  } else if (E_null <= 0) {
    "zero_null"
  } else {
    "ok"
  }
  list(robust = robust, E_null = E_null, B = B, status = status)
}

# One warning text for the NLES gates that fired on the reported rows: after
# collapse_both, so a discarded tail is not counted. `status`, `B`, `size` and `direction`
# are the columns NLES_status, n_perm_nles, set_size and direction. NULL when nothing
# fired. Internal.
.nles_gate_message <- function(status, B, size, direction, robust, min_perm_nles) {
  where <- function(k) {
    sprintf(
      "%d pathway row(s) in %d set-size/direction group(s)", sum(k),
      length(unique(paste(size[k], direction[k])))
    )
  }
  parts <- character(0)
  k <- status == "insufficient_perm"
  if (any(k)) {
    parts <- c(parts, sprintf(
      paste0(
        "NLES skipped for %s: fewer than min_perm_nles = %d null draws had a ",
        "non-empty leading edge (as few as %d), too few to size the effect reliably. ",
        "Raise `n_perm`."
      ),
      where(k), min_perm_nles, min(B[k])
    ))
  }
  k <- status == "zero_null"
  if (any(k)) {
    parts <- c(parts, sprintf(
      paste0(
        "NLES skipped for %s: the %s leading-edge magnitude of the null draws is ",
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
  E_obs <- .center(as.double(abs(weight[le_obs])), summary$robust) # always a double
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
