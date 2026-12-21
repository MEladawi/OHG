#' Optional, tool-agnostic LFC shrinkage
#'
#' Shrinks log-fold-changes from `(LFC, SE)` under a unimodal prior via `ashr`.
#' Shrinkage is a function of `(LFC, SE)`, not `(LFC, p-value)`, so it cannot be
#' recovered from a table carrying only LFC and p. The OHG core never shrinks and
#' never reverse-engineers an SE from a p-value; this is a user-facing convenience
#' only, agnostic to the DE tool that produced the estimates.
#'
#' @param lfc Numeric log-fold-changes, at least one. Names (gene ids) are kept.
#' @param se Numeric standard errors, the same length as `lfc`; all positive. Matched to
#'   `lfc` by position. If both are named, a name of `se` that belongs to another element of
#'   `lfc` is an error; names that `lfc` does not have are ignored.
#'
#' @return Numeric vector of posterior-mean shrunken LFCs, with the names of `lfc`.
#'
#' @examples
#' if (requireNamespace("ashr", quietly = TRUE)) {
#'   ohg_shrink_lfc(c(3, 0.1, -2), c(0.2, 2.0, 0.3))
#' }
#'
#' @export
ohg_shrink_lfc <- function(lfc, se) {
  .check_plain(lfc, "lfc")
  .check_plain(se, "se")
  lfc <- .as_vector(lfc, "lfc")
  se <- .as_vector(se, "se")
  if (!is.numeric(lfc) || !is.numeric(se)) {
    stop("`lfc` and `se` must be numeric.", call. = FALSE)
  }
  if (length(lfc) != length(se)) {
    stop("`lfc` and `se` must be the same length.", call. = FALSE)
  }
  if (length(lfc) == 0L) {
    stop("`lfc` and `se` are empty.", call. = FALSE)
  }
  if (!is.null(names(lfc))) {
    .check_names_align(se, names(lfc), "se", against = "lfc", how = "names(lfc)")
  }
  if (any(!is.finite(lfc)) || any(!is.finite(se))) {
    stop("`lfc` and `se` must be finite (no NA/NaN/Inf).", call. = FALSE)
  }
  if (any(se <= 0)) {
    stop(
      "`se` must be positive (it is a standard error; zero means no uncertainty ",
      "and gives a degenerate fit).",
      call. = FALSE
    )
  }
  if (!requireNamespace("ashr", quietly = TRUE)) {
    stop(
      "`ohg_shrink_lfc()` needs the 'ashr' package (in Suggests). ",
      "Install it, or pass an already-shrunken LFC.",
      call. = FALSE
    )
  }
  fit <- ashr::ash(betahat = unname(lfc), sebetahat = unname(se), mixcompdist = "normal")
  stats::setNames(ashr::get_pm(fit), names(lfc))
}
