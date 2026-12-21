#' Permutation null for the mHG statistic
#'
#' Draws `B` random position sets `R_b` of size `m` uniformly from the universe
#' `seq_len(N)` (a random placement of `m` hits among `N` positions) and evaluates
#' the identical tie-aware mHG statistic on each. Every draw is a size-`m` subset of
#' the universe, so it has exactly `m` hits; but with the cutoff restriction a draw
#' whose hits all fall below rank `L` (or that has fewer than `X` hits there) has no
#' eligible cutoff and returns `log_stat_b = 0` with an empty leading edge, exactly
#' as an observed set would. The
#' position draws depend only on `(N, m)`, and `log_stat_b` on
#' `(N, m, boundaries, L, X)`: neither reads the genes or their weights. This is the
#' one-draw-at-a-time reference for .mhg_draws(), which ohg_enrichment() uses for the null
#' of NLES; the p-values are exact (.exact_p()) and use no draws.
#'
#' @param N Universe size.
#' @param m Number of hits (the set size).
#' @param B Number of permutations.
#' @param boundaries Integer tie-block boundaries; `NULL` or `seq_len(N)` for distinct
#'   ranks.
#' @param L,X XL-mHG restriction passed to the shared kernel (largest cutoff `L`,
#'   minimum prefix hits `X`); must match the observed path.
#'
#' @return A list with `log_stat_b` (length-`B` numeric), `overlap_b` (length-`B`
#'   integer), and `le_idx_b` (length-`B` list of leading-edge position vectors).
#'
#' @noRd
ohg_permutation_null <- function(N, m, B, boundaries = seq_len(N), L = N, X = 1L) {
  if (!.is_count(N) || !.is_count(B) || !.is_count(m) || m > N) {
    stop("`N`, `m` and `B` must be whole numbers >= 1, with `m` <= `N`.", call. = FALSE)
  }
  .check_kernel_args(N, boundaries, L, X)
  block_end <- .block_ends(boundaries, N)
  draws <- lapply(.null_hits(N, m, B, L), function(pos) {
    .mhg_core_pos(sort.int(pos), m, N, block_end, L = L, X = X)
  })
  list(
    log_stat_b = vapply(draws, `[[`, numeric(1), "log_stat"),
    overlap_b = vapply(draws, `[[`, integer(1), "overlap"),
    le_idx_b = lapply(draws, `[[`, "le_idx")
  )
}

# Hit positions within the top L of B null draws. Hits below rank L never matter, so
# they are dropped. This is the only place that draws: one sample.int(N, m) per
# permutation and nothing else, so every caller reads the same stream. Internal.
.null_hits <- function(N, m, B, L) {
  lapply(seq_len(B), function(b) {
    pos <- sample.int(N, m)
    pos[pos <= L]
  })
}

# Draws handled at a time: at most 50000, fewer when each draw places many hits in
# the top L (about two million hit positions per chunk). Bounds memory only; the
# results do not depend on it. The ratio comes first: m * L can exceed the integer
# range. Internal.
.null_chunk <- function(N, m, L) {
  top_hits <- m * (min(L, N) / N)
  as.integer(min(50000, max(1, floor(2e6 / max(1, top_hits)))))
}

# A seed must be NULL or a whole number within the integer range: a fraction
# (1.1, 1.9) was silently truncated to the same stream, and beyond the range
# `seed + m` loses unit precision, so every set size got the same stream. Internal.
.check_seed <- function(seed) {
  if (!is.null(seed) && (length(seed) != 1L || !is.numeric(seed) ||
    !is.finite(seed) || seed != round(seed) ||
    abs(seed) > .Machine$integer.max)) {
    stop(
      "`seed` must be NULL or a single whole number within +/- .Machine$integer.max.",
      call. = FALSE
    )
  }
  invisible(seed)
}

# Per-size RNG seed keyed to m, overflow-safe. `seed + m` on two integers can
# exceed .Machine$integer.max and silently overflow to NA, which then makes
# set.seed(NA) abort ("supplied seed is not a valid integer") for large seeds.
# Add in double precision and wrap into the valid integer range first; the wrap
# is deterministic, so the per-m streams stay reproducible.
#
# Known limitation: L'Ecuyer streams opened at neighboring seeds are not independent
# (single uniforms of seeds 1 to 20 apart correlate up to about 0.6), so the NLES nulls of
# neighboring set sizes, and of runs whose seeds differ by a few units, are related. Each
# null by itself is a proper sample, and p-values use no random numbers.
# parallel::nextRNGStream() would give independent streams, at the price of other draws
# for a given seed. Internal helper.
.keyed_seed <- function(seed, m) {
  as.integer((as.double(seed) + as.double(m)) %% .Machine$integer.max)
}

# Switch the session to L'Ecuyer-CMRG, the generator of the parallel workers, so that
# a stream opened with set.seed() is the same in every process. Returns the function
# that restores the caller's generator and then its state (removed if there was none):
# RNGkind() itself changes the state, so the kind has to come first. Internal.
.use_lecuyer <- function() {
  state <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  kind <- RNGkind("L'Ecuyer-CMRG")
  function() {
    do.call(RNGkind, as.list(kind))
    if (is.null(state)) {
      rm(".Random.seed", envir = .GlobalEnv)
    } else {
      assign(".Random.seed", state, envir = .GlobalEnv)
    }
  }
}
