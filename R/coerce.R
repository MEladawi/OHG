#' Coerce a gene-set collection to a named list of character vectors
#'
#' Normalizes the three accepted `gene_sets` inputs at the package boundary: a
#' named `list` of character vectors, a path to a `.gmt` file, or a
#' `GSEABase::GeneSetCollection`. Each set is de-duplicated, and missing or blank
#' members (white space only, Unicode included) are dropped. A data frame is
#' rejected (split it into a list first), and so is a set given as a matrix with more
#' than one column. The `.gmt` path is
#' parsed by [read_gmt()]; the `GeneSetCollection` branch needs the suggested
#' GSEABase package.
#'
#' @param gene_sets A named list of character vectors, a single `.gmt` file path,
#'   or a `GSEABase::GeneSetCollection`.
#'
#' @return A named list of unique character vectors.
#'
#' @examples
#' coerce_gene_sets(list(SET_A = c("g1", "g2"), SET_B = c("g2", "g3")))
#'
#' @export
coerce_gene_sets <- function(gene_sets) {
  if (is.character(gene_sets) && length(gene_sets) == 1L) {
    if (dir.exists(gene_sets)) {
      stop("`gene_sets` is a directory, not a .gmt file: ", gene_sets, call. = FALSE)
    }
    if (!file.exists(gene_sets)) {
      stop("`gene_sets` file not found: ", gene_sets, call. = FALSE)
    }
    return(coerce_gene_sets(read_gmt(gene_sets)))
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
    ids <- GSEABase::geneIds(gene_sets)
    return(.dedupe_set_names(lapply(ids, .clean_members)))
  }
  if (is.list(gene_sets)) {
    nm <- names(gene_sets)
    if (is.null(nm) || any(.blank_id(nm))) {
      stop("`gene_sets` list must be fully named (one name per gene set).", call. = FALSE)
    }
    ok <- vapply(gene_sets, function(g) {
      d <- dim(g)
      is.null(g) || (is.atomic(g) && (length(d) < 2L || (length(d) == 2L && d[2L] == 1L)))
    }, logical(1))
    if (!all(ok)) {
      stop(
        "Every gene set must be a vector of gene ids; not: ",
        paste(nm[!ok], collapse = ", "), ".",
        call. = FALSE
      )
    }
    return(.dedupe_set_names(lapply(gene_sets, .clean_members)))
  }
  stop(
    "`gene_sets` must be a named list, a `.gmt` file path, or a ",
    "`GSEABase::GeneSetCollection`.",
    call. = FALSE
  )
}

# One gene set as unique ids, without missing or blank members (they could only
# match blank ids, which the ranking rejects). Internal.
.clean_members <- function(g) {
  g <- as.character(g)
  unique(g[!.blank_id(g)])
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
