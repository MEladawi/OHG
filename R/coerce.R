#' Coerce a gene-set collection to a named list of character vectors
#'
#' Normalizes the three accepted `gene_sets` inputs at the package boundary: a
#' named `list` of character vectors, a path to a `.gmt` file, or a
#' `GSEABase::GeneSetCollection`. Each set is de-duplicated, and missing or blank
#' members (white space only, Unicode included) are dropped. Whole-number ids become
#' text. A blank set name is an error for all three. A data frame is
#' rejected (split it into a list first), and so is a set given as a matrix with more
#' than one column, as logical values, or as numbers with a class (such as
#' integer64). The `.gmt` path is
#' parsed by [read_gmt()]; the `GeneSetCollection` branch needs the suggested
#' GSEABase package.
#'
#' @param gene_sets A named list of id vectors, a single `.gmt` file path,
#'   or a `GSEABase::GeneSetCollection`.
#'
#' @return A named list of unique character vectors.
#'
#' @noRd
coerce_gene_sets <- function(gene_sets) {
  if (is.character(gene_sets) && length(gene_sets) == 1L) {
    if (dir.exists(gene_sets)) {
      stop("`gene_sets` is a directory, not a .gmt file: ", gene_sets, call. = FALSE)
    }
    if (!file.exists(gene_sets)) {
      stop("`gene_sets` file not found: ", gene_sets, call. = FALSE)
    }
    # read_gmt() returns clean sets; only the names are left to check
    sets <- read_gmt(gene_sets)
    attr(sets, "descriptions") <- NULL
    return(.dedupe_set_names(sets))
  }
  if (is.data.frame(gene_sets)) {
    stop(
      "`gene_sets` is a data frame; pass a named list instead, e.g. ",
      "split(df$gene, df$term).",
      call. = FALSE
    )
  }
  if (methods::is(gene_sets, "GeneSetCollection")) {
    if (!requireNamespace("GSEABase", quietly = TRUE)) {
      stop(
        "A `GeneSetCollection` was supplied but the 'GSEABase' package is not ",
        "installed. Install GSEABase or pass a named list / .gmt path instead.",
        call. = FALSE
      )
    }
    return(coerce_gene_sets(GSEABase::geneIds(gene_sets)))
  }
  if (is.list(gene_sets)) {
    nm <- names(gene_sets)
    if (is.null(nm) || any(.blank_id(nm))) {
      stop("`gene_sets` must be fully named (one name per gene set, none blank).", call. = FALSE)
    }
    for (i in seq_along(gene_sets)) {
      .check_plain(gene_sets[[i]], paste0("gene_sets$", nm[i]))
    }
    ok <- vapply(gene_sets, function(g) {
      is.null(g) || (.is_ids(g) && .is_one_column(g))
    }, logical(1))
    if (!all(ok)) {
      stop(
        "Every gene set must be a vector of gene ids (text, whole numbers or a factor); not: ",
        paste(nm[!ok], collapse = ", "), ".",
        call. = FALSE
      )
    }
    return(.dedupe_set_names(.clean_sets(gene_sets)))
  }
  stop(
    "`gene_sets` must be a named list, a `.gmt` file path, or a ",
    "`GSEABase::GeneSetCollection`.",
    call. = FALSE
  )
}

# Gene sets as unique ids without missing or blank members (they could only match blank
# ids, which the ranking rejects); `trim` also removes white space around the ids. A
# collection repeats most genes many times, so the patterns run once per id. Internal.
.clean_sets <- function(sets, trim = FALSE) {
  x <- as.character(unlist(lapply(sets, .as_ids), use.names = FALSE))
  raw <- unique(x)
  id <- if (trim) .trim_ws(raw) else raw
  i <- match(x, raw)
  keep <- !.blank_id(id)[i]
  set <- factor(rep.int(seq_along(sets), lengths(sets)), levels = seq_along(sets))
  stats::setNames(unname(lapply(split(id[i][keep], set[keep]), unique)), names(sets))
}

# Guard against duplicate gene-set names, which would otherwise silently collapse
# (one set overwriting another keyed by the same name). Disambiguates with a
# warning rather than dropping, so both sets survive in the output.
.dedupe_set_names <- function(sets) {
  nm <- names(sets)
  if (anyDuplicated(nm)) {
    dup <- unique(nm[duplicated(nm)])
    warning(
      "Duplicate gene-set name(s) made unique: ", paste(dup, collapse = ", "), ".",
      call. = FALSE
    )
    names(sets) <- make.unique(nm)
  }
  sets
}
