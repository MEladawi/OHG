#' Tie-block boundary positions
#'
#' Given the ordering statistic, returns the last position of each maximal run of
#' equal values. Cutoffs in the mHG scan are restricted to these boundaries so a
#' tie block is included whole or not at all (within a tie block, gene order is
#' arbitrary). With distinct ranks this reduces to `seq_len(n)`.
#'
#' @param rank_stat Finite numeric ordering statistic, already sorted (in either
#'   direction, so that equal values are adjacent), or `NULL` for a fully-resolved
#'   order.
#' @param n Length of the ranked list; used when `rank_stat` is `NULL`.
#'
#' @return Integer vector of boundary positions, strictly increasing, ending at `n`.
#'
#' @noRd
tie_boundaries <- function(rank_stat, n = length(rank_stat)) {
  if (is.null(rank_stat)) {
    # length(NULL) == 0, so the default n would silently yield integer(0). Require
    # an explicit n: the caller alone knows the list length when no rank_stat is
    # given to measure it from.
    if (missing(n)) {
      stop("`n` is required when `rank_stat` is NULL.", call. = FALSE)
    }
    if (!.is_count(n, min = 0)) {
      stop("`n` must be a single whole number >= 0.", call. = FALSE)
    }
    return(seq_len(n))
  }
  if (!is.numeric(rank_stat) || any(!is.finite(rank_stat))) {
    stop("`rank_stat` must be finite numeric or NULL.", call. = FALSE)
  }
  if (is.unsorted(rank_stat) && is.unsorted(-rank_stat)) {
    stop("`rank_stat` must be sorted, so that equal values are adjacent.", call. = FALSE)
  }
  n <- length(rank_stat)
  if (n == 0L) {
    return(integer(0))
  }
  changed <- c(rank_stat[-n] != rank_stat[-1L], TRUE)
  which(changed)
}

#' Infer the default test direction from `rank_stat`
#'
#' A signed `rank_stat` (one that crosses zero) defaults to `"both"` -- both ends
#' are meaningful. An all-negative `rank_stat` defaults to `"down"` -- every gene
#' is on one side of zero and the strongest sit at the bottom of the descending
#' sort, so the meaningful tail is the bottom. A non-negative or absent
#' `rank_stat` defaults to `"up"` -- only the top is meaningful. A user-supplied
#' `direction` always wins.
#'
#' @param rank_stat Numeric ordering statistic, or `NULL`.
#' @param supplied A user-supplied direction (`"up"`/`"down"`/`"both"`) or `NULL`.
#'
#' @return One of `"up"`, `"down"`, `"both"`.
#'
#' @noRd
infer_direction <- function(rank_stat, supplied = NULL) {
  if (!is.null(supplied)) {
    return(match.arg(supplied, c("up", "down", "both")))
  }
  if (is.null(rank_stat)) {
    return("up")
  }
  has_neg <- any(rank_stat < 0)
  has_pos <- any(rank_stat > 0)
  if (has_neg && has_pos) "both" else if (has_neg) "down" else "up"
}

# The list as one direction reads it: ranked genes, rank_stat and weights from the
# tested end, the tie boundaries and the sign of NLES_signed. `v` is the value of
# validate_inputs(). Internal.
.run_context <- function(v, direction) {
  turn <- if (direction == "down") rev else identity
  rs <- turn(v$rank_stat)
  list(
    label = direction, dir_sign = if (direction == "down") -1 else 1,
    rg = turn(v$ranked_genes), rs = rs, w = turn(v$weight),
    boundaries = tie_boundaries(rs, n = v$N)
  )
}
