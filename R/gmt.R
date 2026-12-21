#' Read a GMT gene-set file
#'
#' Parses an MSigDB / Enrichr / g:Profiler `.gmt` file (UTF-8, which includes plain
#' ASCII, whatever the locale of the session) in which each line is
#' `set_name <tab> description <tab> gene1 <tab> gene2 ...`. The description
#' field is read and dropped from the values, but retained on the
#' `"descriptions"` attribute of the returned list. White space around names and genes
#' is trimmed, Unicode spaces included. Repeated set names are kept as they are;
#' [coerce_gene_sets()] and [ohg_enrichment()] make them unique with a warning.
#' Base R only.
#'
#' @param path Path to a `.gmt` file.
#'
#' @return A named list of unique character vectors (genes per set), with a named
#'   character vector of descriptions on `attr(x, "descriptions")`.
#'
#' @examples
#' gmt <- tempfile(fileext = ".gmt")
#' writeLines("SET_A\tdescription\tg1\tg2\tg3", gmt)
#' read_gmt(gmt)
#'
#' @export
read_gmt <- function(path) {
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) {
    stop("`path` must be a single existing file path to a .gmt file.", call. = FALSE)
  }
  if (dir.exists(path)) {
    stop("`path` is a directory, not a .gmt file: ", path, call. = FALSE)
  }
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  # An invalid byte would make the pattern matching below misread the whole line.
  if (!all(validUTF8(lines))) {
    stop(
      "GMT line(s) not valid UTF-8: ", paste(which(!validUTF8(lines)), collapse = ", "),
      ". Save the file as UTF-8.",
      call. = FALSE
    )
  }
  line_no <- which(!.blank_id(lines))
  lines <- lines[line_no]
  if (length(lines) == 0L) {
    stop("GMT file is empty: ", path, call. = FALSE)
  }

  fields <- strsplit(lines, "\t", fixed = TRUE)
  set_names <- vapply(fields, function(f) .trim_ws(f[[1L]]), character(1))
  # A row needs a name, a description and at least one gene. Report malformed rows
  # by line number rather than letting them through as empty or misread sets.
  no_name <- .blank_id(set_names)
  if (any(no_name)) {
    stop(
      "GMT line(s) without a set name: ", paste(line_no[no_name], collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  short <- lengths(fields) < 3L
  if (any(short)) {
    warning(
      "GMT line(s) with fewer than three tab-separated fields (name, description, ",
      "genes) dropped: ", paste(line_no[short], collapse = ", "), ".",
      call. = FALSE
    )
    fields <- fields[!short]
    set_names <- set_names[!short]
  }
  descriptions <- vapply(
    fields,
    function(f) if (length(f) >= 2L) .trim_ws(f[[2L]]) else "",
    character(1)
  )
  genes <- lapply(fields, function(f) .clean_members(.trim_ws(f[-(1:2)])))

  names(genes) <- set_names
  names(descriptions) <- set_names
  attr(genes, "descriptions") <- descriptions
  genes
}
