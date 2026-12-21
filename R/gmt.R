#' Read a GMT gene-set file
#'
#' Parses an MSigDB / Enrichr / g:Profiler `.gmt` file (UTF-8, which includes plain
#' ASCII, whatever the locale of the session) in which each line is
#' `set_name <tab> description <tab> gene1 <tab> gene2 ...`. The description
#' field is read and dropped from the values, but retained on the
#' `"descriptions"` attribute of the returned list. White space around names and genes
#' is trimmed, Unicode spaces included. A line without any gene is dropped with a
#' warning, and a file without any gene set is an error, as is a file with an embedded
#' NUL byte (a damaged file, which would otherwise cut lines short without notice).
#' Repeated set names are kept as they are; [ohg_enrichment()] makes them unique with a
#' warning.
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
  # readLines() cuts a line at a NUL byte and goes on, so a damaged line would come back
  # as a shorter gene set. Find them in the bytes first.
  bytes <- readBin(path, "raw", file.size(path))
  nul <- which(bytes == as.raw(0L))
  if (length(nul) > 0L) {
    at <- unique(findInterval(nul, which(bytes == as.raw(10L))) + 1L)
    stop(
      "GMT line(s) with an embedded NUL byte: ", paste(at, collapse = ", "),
      ". The file is damaged; repair or download it again.",
      call. = FALSE
    )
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
  set_names <- .trim_ws(vapply(fields, `[[`, character(1), 1L))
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
  # A line without a gene, whether its gene fields are missing or only blank, is
  # dropped the same way.
  descriptions <- .trim_ws(vapply(fields, function(f) c(f, "")[2L], character(1)))
  genes <- .clean_sets(lapply(fields, `[`, -(1:2)), trim = TRUE)
  empty <- lengths(genes) == 0L
  if (all(empty)) {
    stop("GMT file has no line with a gene (name, description, genes): ", path,
      call. = FALSE
    )
  }
  if (any(empty)) {
    warning(
      "GMT line(s) without a gene (a line needs a name, a description and at least ",
      "one gene) dropped: ", paste(line_no[empty], collapse = ", "), ".",
      call. = FALSE
    )
    genes <- genes[!empty]
    set_names <- set_names[!empty]
    descriptions <- descriptions[!empty]
  }

  names(genes) <- set_names
  names(descriptions) <- set_names
  attr(genes, "descriptions") <- descriptions
  genes
}
