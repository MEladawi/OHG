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
#' `(N, m, boundaries, L, X)`: neither reads the genes or their weights; the per-permutation leading-edge indices are returned for the
#' call-specific effect-size null.
#'
#' @param N Universe size.
#' @param m Number of hits (the set size).
#' @param B Number of permutations.
#' @param boundaries Integer tie-block boundaries; `NULL` or `seq_len(N)` for distinct
#'   ranks.
#' @param L,X XL-mHG restriction passed to the shared kernel (largest cutoff `L`,
#'   minimum prefix hits `X`); must match the observed path for a valid p-value.
#'
#' @return A list with `log_stat_b` (length-`B` numeric), `overlap_b` (length-`B`
#'   integer), and `le_idx_b` (length-`B` list of leading-edge position vectors).
#'
#' @examples
#' ohg_permutation_null(N = 100L, m = 8L, B = 200L)
#'
#' @export
ohg_permutation_null <- function(N, m, B, boundaries = seq_len(N), L = N, X = 1L) {
  if (!.is_count(N) || !.is_count(B) || !.is_count(m) || m > N) {
    stop("`N`, `m` and `B` must be whole numbers >= 1, with `m` <= `N`.", call. = FALSE)
  }
  .check_kernel_args(N, boundaries, L, X)
  draws <- .null_draws(N, m, B, .block_ends(boundaries, N), L, X)
  list(
    log_stat_b = vapply(draws, `[[`, numeric(1), "log_stat"),
    overlap_b = vapply(draws, `[[`, integer(1), "overlap"),
    le_idx_b = lapply(draws, `[[`, "le_idx")
  )
}

# B null draws through the position kernel, one result list per draw. Hits below
# rank L never matter, so they are dropped before sorting. Every variant below draws
# with one sample.int(N, m) per permutation and nothing else, so all of them read the
# same stream. Internal.
.null_draws <- function(N, m, B, block_end, L, X) {
  lapply(seq_len(B), function(b) {
    pos <- sample.int(N, m)
    .mhg_core_pos(sort.int(pos[pos <= L]), m, N, block_end, L = L, X = X)
  })
}

# The log statistics of the same B draws, without the leading edges. Internal.
.null_log_stats <- function(N, m, B, block_end, L, X) {
  hits <- lapply(seq_len(B), function(b) {
    pos <- sample.int(N, m)
    pos[pos <= L]
  })
  .mhg_log_stats(hits, m, N, block_end, L = L, X = X)
}

# Expected hits of one draw in the top L. The ratio comes first: m * L can exceed the
# integer range. Internal.
.top_hits <- function(N, m, L) m * (min(L, N) / N)

# Draws handled at a time: at most 50000, fewer when each draw places many hits in
# the top L (about two million hit positions per chunk). Bounds memory only; the
# results do not depend on it. Internal.
.null_chunk <- function(N, m, L) {
  as.integer(min(50000, max(1, floor(2e6 / max(1, .top_hits(N, m, L))))))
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
# is deterministic, so the per-m streams stay reproducible. Internal helper.
.keyed_seed <- function(seed, m) {
  as.integer((as.double(seed) + as.double(m)) %% .Machine$integer.max)
}

#' Build one permutation null per distinct set size, reproducibly
#'
#' Constructs `ohg_permutation_null()` once per distinct `m` (descending, for load
#' balance). When `n_cores > 1` and both `furrr` and `future` are installed, the
#' builds run in parallel under the caller's `future` plan (unlike
#' [ohg_enrichment()], this helper does not set one up); each `m` seeds an
#' independent L'Ecuyer-CMRG stream keyed to `m` (not execution order), so results
#' are identical to the sequential path for the same `seed`. The caller's RNG kind
#' and state are restored on exit.
#'
#' @param ms Integer set sizes (duplicates collapsed internally).
#' @param N Universe size.
#' @param B Permutations per `m`.
#' @param boundaries Integer tie-block boundaries.
#' @param n_cores Any value `> 1` maps the sizes with `furrr` (when furrr and future
#'   are installed); the number of workers is set by the caller's `future` plan,
#'   not by this value.
#' @param seed Integer base seed or `NULL`.
#' @param L,X XL-mHG restriction forwarded to [ohg_permutation_null()].
#'
#' @return A named list of nulls, keyed by `as.character(m)`.
#'
#' @keywords internal
#' @export
build_nulls <- function(ms, N, B, boundaries, n_cores = 1L, seed = NULL,
                        L = N, X = 1L) {
  .check_seed(seed)
  ms <- sort(unique(ms), decreasing = TRUE)
  if (!is.null(seed)) {
    # Parallel workers (furrr, seed = TRUE) run L'Ecuyer-CMRG, so set.seed() there
    # opens an L'Ecuyer stream; use the same kind sequentially or n_cores would
    # change the draws. Restore the caller's kind and state on exit.
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    old_kind <- RNGkind("L'Ecuyer-CMRG")
    on.exit({
      do.call(RNGkind, as.list(old_kind))
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    })
  }
  one <- function(mm) {
    if (!is.null(seed)) set.seed(.keyed_seed(seed, mm)) # stream keyed to m, not order
    ohg_permutation_null(N, mm, B, boundaries, L = L, X = X)
  }
  use_par <- n_cores > 1L &&
    requireNamespace("furrr", quietly = TRUE) &&
    requireNamespace("future", quietly = TRUE)
  res <- if (use_par) {
    furrr::future_map(ms, one, .options = furrr::furrr_options(seed = TRUE))
  } else {
    lapply(ms, one)
  }
  stats::setNames(res, as.character(ms))
}
