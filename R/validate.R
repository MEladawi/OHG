# TRUE for one whole number from `min` up to the integer range. Internal.
.is_count <- function(x, min = 1) {
  .is_plain_number(x) && length(x) == 1L && is.finite(x) && x >= min && x == round(x) &&
    x <= .Machine$integer.max
}

# A count argument as an integer, so that n_perm = 2000 and 2000L give the same
# result, or an error naming the argument. Internal.
.check_count <- function(x, arg) {
  if (!.is_count(x)) {
    stop(sprintf("`%s` must be a single integer >= 1.", arg), call. = FALSE)
  }
  as.integer(x)
}

# Stop unless `x` is one number in (0, 1]. Internal.
.check_fraction <- function(x, arg) {
  if (!.is_plain_number(x) || length(x) != 1L || !is.finite(x) || x <= 0 || x > 1) {
    stop(sprintf("`%s` must be a single number in (0, 1].", arg), call. = FALSE)
  }
  invisible(x)
}

# Stop unless `method` is one of stats::p.adjust.methods. Internal.
.check_method <- function(method) {
  if (!is.character(method) || length(method) != 1L ||
    !method %in% stats::p.adjust.methods) {
    stop(
      "`p_adjust_method` must be one of: ",
      paste(stats::p.adjust.methods, collapse = ", "), ".",
      call. = FALSE
    )
  }
  invisible(method)
}

# Stop unless `x` is TRUE or FALSE. Internal.
.check_flag <- function(x, arg) {
  if (!isTRUE(x) && !isFALSE(x)) {
    stop(sprintf("`%s` must be TRUE or FALSE.", arg), call. = FALSE)
  }
  invisible(x)
}

# A seed must be NULL or a whole number within the integer range: a fraction
# (1.1, 1.9) would be truncated to the same stream by set.seed(). Internal.
.check_seed <- function(seed) {
  if (!is.null(seed) && !.is_count(seed, min = -.Machine$integer.max)) {
    stop(
      "`seed` must be NULL or a single whole number within +/- .Machine$integer.max.",
      call. = FALSE
    )
  }
  invisible(seed)
}

# TRUE for numbers that base R reads as they are: a numeric vector or matrix without a
# class. A class such as bit64's integer64 stores its values in a form that sorting,
# sprintf() and arithmetic read as other numbers, without an error. Internal.
.is_plain_number <- function(x) is.numeric(x) && is.null(oldClass(x))

# Stop when `x` is numeric with a class (see .is_plain_number()). Internal.
.check_plain <- function(x, arg) {
  if (is.numeric(x) && !.is_plain_number(x)) {
    stop(sprintf(
      paste0(
        "`%s` is numeric of class %s, which base R would misread. Pass ids as text ",
        "(as.character()) and values as plain numbers (as.double(), after checking ",
        "that no precision is lost)."
      ),
      arg, paste(class(x), collapse = "/")
    ), call. = FALSE)
  }
  invisible(x)
}

# TRUE for a vector or a matrix with one column. Internal.
.is_one_column <- function(x) {
  d <- dim(x)
  length(d) < 2L || (length(d) == 2L && d[2L] == 1L)
}

# TRUE for what can hold gene ids: text, a factor (its labels are the ids, never its
# codes), or whole numbers such as Entrez ids. Logical values are not ids, nor numbers
# with a class, nor a factor with dimensions. NA is a missing id; NaN, like Inf, is not a
# number an id can be. Internal.
.is_ids <- function(x) {
  if (is.numeric(x)) {
    v <- x[!is.na(x) | is.nan(x)]
    return(.is_plain_number(x) && all(is.finite(v) & v == round(v)))
  }
  is.character(x) || (is.factor(x) && is.null(dim(x)))
}

# Gene ids as text. Numbers are written out in full: as.character(100000) is "1e+05".
# Internal.
.as_ids <- function(x) {
  if (!is.numeric(x)) {
    return(as.character(x))
  }
  out <- sprintf("%.0f", x + 0) # + 0 turns -0 into 0, which sprintf() writes as "-0"
  out[is.na(x)] <- NA_character_
  out
}

# TRUE for a missing id or one made only of white space, Unicode included (PCRE
# \h and \v cover the no-break, figure and thin spaces). Used for the ranking, the
# gene sets and their names. Internal.
.blank_id <- function(x) {
  is.na(x) | grepl("^[\\h\\v]*$", enc2utf8(as.character(x)), perl = TRUE)
}

# White space trimmed from both ends, Unicode included (the same classes .blank_id()
# uses; the trimws() default leaves a no-break space in place). Internal.
.trim_ws <- function(x) {
  trimws(enc2utf8(x), whitespace = "[\\h\\v]")
}

# A per-gene argument as a plain vector. A one-column matrix (what scale() returns) is
# one, with its row names as names. Anything with more columns is rejected: a matrix
# counts cells in length() and %in% but rows in duplicated(), so a repeated gene passed
# the duplicate check and was counted once per copy. So are numbers with a class
# (.check_plain()), and a factor with dimensions: as.vector() would turn it into its
# labels or its codes depending on how it was built. Internal.
.as_vector <- function(x, arg) {
  .check_plain(x, arg)
  if (is.null(dim(x))) {
    return(x)
  }
  if (is.factor(x)) {
    stop(sprintf("`%s` is a factor with dimensions; pass a plain vector.", arg), call. = FALSE)
  }
  if (!.is_one_column(x)) {
    stop(sprintf(
      "`%s` must be a vector or a one-column matrix; its dimensions are %s.", arg,
      paste(dim(x), collapse = " x ")
    ), call. = FALSE)
  }
  stats::setNames(as.vector(x), rownames(x))
}

# rank_stat and weight are aligned to ranked_genes by position. A vector that carries
# gene names in another order would be misaligned without notice, so where a name is
# itself one of the ranked genes it must be the gene at that position. Names that are
# not gene ids of this list (probe ids, row numbers) say nothing and are ignored.
# `against` names the vector that `ids` comes from in the message. Internal.
.check_names_align <- function(x, ids, arg, against = "ranked_genes",
                               how = "ranked_genes") {
  nm <- names(x)
  if (is.null(nm) || length(x) != length(ids)) {
    return(invisible(NULL))
  }
  off <- nm != ids & nm %in% ids
  if (any(off, na.rm = TRUE)) {
    stop(sprintf(
      paste0(
        "`%s` is named, and %d name(s) differ from the gene at the same position of ",
        "`%s`. Values are matched by position: reorder with ",
        "%s[%s], or drop the names with unname()."
      ),
      arg, sum(off, na.rm = TRUE), against, arg, how
    ), call. = FALSE)
  }
  invisible(NULL)
}

#' Validate and normalize OHG inputs
#'
#' Enforces the input contract: a non-empty character ranking, an aligned finite
#' `rank_stat` (if present), and a `weight` that is finite (hard error) but
#' otherwise the user's responsibility (soft warnings on pathological-but-finite
#' values). When `rank_stat` is given, **OHG sorts the genes by it (descending)**
#' so callers need not pre-sort; genes tied on `rank_stat` are put in id order
#' (byte order, independent of locale and of the input order). Missing, empty and
#' whitespace-only gene ids are an error, and so is a duplicated id: which copy to keep
#' is the caller's decision, made before ranking. `rank_stat`
#' and `weight` are matched to `ranked_genes` by position; if they carry gene names
#' that contradict that order the call is an error, otherwise names are dropped. Each
#' of the three can also be a one-column matrix; a wider one is an error, and so is
#' numeric input with a class (such as integer64). Every supplied value must be finite.
#'
#' @param ranked_genes Character vector, or whole-number ids or a factor, which become
#'   text (a factor's labels). When `rank_stat` is supplied the order is
#'   irrelevant (OHG sorts); with `rank_stat = NULL` it is taken as the ranking.
#' @param rank_stat Numeric ordering statistic aligned to `ranked_genes`, or `NULL`.
#' @param weight Numeric magnitude aligned to `ranked_genes`, or `NULL`.
#'
#' @return A list with the sorted `ranked_genes`, aligned `rank_stat` and `weight`, and
#'   `N`.
#'
#' @noRd
validate_inputs <- function(ranked_genes, rank_stat, weight) {
  ranked_genes <- .as_vector(ranked_genes, "ranked_genes")
  rank_stat <- .as_vector(rank_stat, "rank_stat")
  weight <- .as_vector(weight, "weight")
  if (length(ranked_genes) == 0L || !.is_ids(ranked_genes)) {
    stop("`ranked_genes` must be a non-empty character vector (or whole-number ids, or a factor).",
      call. = FALSE
    )
  }
  ranked_genes <- .as_ids(ranked_genes)
  # A missing or blank id would sit in the universe and match the same junk in a
  # gene set (intersect() and %in% match NA and "" like any other value). Blank
  # includes Unicode white space (no-break, figure, thin space), which trimws()
  # does not strip.
  bad_id <- .blank_id(ranked_genes)
  if (any(bad_id)) {
    stop(sprintf(
      "`ranked_genes` has %d missing, empty or whitespace-only id(s); remove them first.",
      sum(bad_id)
    ), call. = FALSE)
  }
  .check_names_align(rank_stat, ranked_genes, "rank_stat")
  .check_names_align(weight, ranked_genes, "weight")
  # names carry nothing beyond that check
  rank_stat <- unname(rank_stat)
  weight <- unname(weight)

  n0 <- length(ranked_genes)
  if (!is.null(rank_stat) &&
    (!is.numeric(rank_stat) || length(rank_stat) != n0 || any(!is.finite(rank_stat)))) {
    stop("`rank_stat` must be finite numeric aligned to `ranked_genes`.", call. = FALSE)
  }
  if (!is.null(weight) && (!is.numeric(weight) || length(weight) != n0)) {
    stop("`weight` must be numeric aligned to `ranked_genes`.", call. = FALSE)
  }
  if (!is.null(weight) && any(!is.finite(weight))) {
    stop(
      "`weight` has non-finite values (NA/NaN/Inf). Build any -log10(p) term ",
      "in log space from the finite log-p, never as -log10(0).",
      call. = FALSE
    )
  }

  # A gene measured by several features has several chances at an extreme rank. Keeping
  # the strongest copy (or the first row of a table sorted by p-value) then moves the
  # gene up whatever the truth, and a pathway of such genes looks enriched: with 2 or 3
  # features per pathway gene and no signal, 42% or 81% of tests rejected at 5%. Only
  # the caller can pick a copy without looking at the statistic.
  dup <- duplicated(ranked_genes)
  if (any(dup)) {
    ids <- unique(ranked_genes[dup])
    stop(sprintf(
      paste0(
        "`ranked_genes` has %d duplicated id(s) (%s%s). Collapse to one prespecified ",
        "result per gene before ranking: a gene-level test, or a rule that does not use ",
        "the statistic, such as the feature with the highest average expression. ",
        "Keeping the strongest copy, or the first row of a table sorted by p-value, ",
        "favours genes with more features and creates enrichment where there is none."
      ),
      length(ids), paste(ids[seq_len(min(3L, length(ids)))], collapse = ", "),
      if (length(ids) > 3L) ", ..." else ""
    ), call. = FALSE)
  }

  # OHG orders the list itself -- callers pass genes and rank_stat in any order.
  # Sort by rank_stat (descending). Inside a tie block the genes are put in a
  # fixed order by id (radix: byte order, independent of locale), so the result
  # does not depend on the order the caller listed tied genes in. The cutoff only
  # sits at block ends, so this order never moves the statistic, but it decides
  # which weights sit at which positions of the NLES null.
  if (!is.null(rank_stat)) {
    ord <- order(-rank_stat, ranked_genes, method = "radix")
    ranked_genes <- ranked_genes[ord]
    rank_stat <- rank_stat[ord]
    weight <- weight[ord]
  }
  N <- length(ranked_genes)

  # every gene of a tie block, the first one included; nothing without rank_stat
  tied <- duplicated(rank_stat) | duplicated(rank_stat, fromLast = TRUE)
  if (any(tied)) {
    message(sprintf(
      paste0(
        "rank_stat has ties (%.1f%% of genes share a value); using tie-aware ",
        "evaluation. Rank by a finer statistic to shrink tie blocks."
      ),
      100 * mean(tied)
    ))
  }

  if (!is.null(weight)) {
    aw <- abs(weight)
    pos <- aw[aw > 0]
    med <- if (length(pos)) stats::median(pos) else 0
    if (is.finite(med) && med > 0 && max(aw) / med > 1e6) {
      warning(
        "`weight` has extreme dynamic range (max/median > 1e6); consider ",
        "winsorizing. Proceeding with values as given.",
        call. = FALSE
      )
    }
    if (all(aw == 0)) {
      warning(
        "`weight` is all zero; NLES will be NA for every pathway.",
        call. = FALSE
      )
    } else {
      if (mean(aw == 0) > 0.5) {
        warning("`weight` is >50% exact zeros; NLES may be NA.", call. = FALSE)
      }
      if (length(unique(aw)) == 1L) {
        warning(
          "`abs(weight)` is all-equal; NLES will be 1 for every pathway where it is ",
          "estimable.",
          call. = FALSE
        )
      }
    }
  }

  list(ranked_genes = ranked_genes, rank_stat = rank_stat, weight = weight, N = N)
}

# The positions of each gene set in the ranked list `universe`, ascending, for the sets
# with at least `min_size` genes in it. The number of positions is the set size m.
# `gene_sets` comes from coerce_gene_sets(), so its members are unique. A set below
# min_set_size is left out by choice, and one below min_hits can never reach an eligible
# cutoff whatever the ranking; neither is a hypothesis, and neither enters the
# multiple-testing family. Both screens depend on set size only. Internal.
.match_sets <- function(gene_sets, universe, min_size) {
  pos <- match(unlist(gene_sets, use.names = FALSE), universe)
  set <- rep.int(seq_along(gene_sets), lengths(gene_sets))
  o <- order(set, pos, method = "radix", na.last = NA)
  sets <- split(pos[o], factor(set[o], levels = seq_along(gene_sets)))
  names(sets) <- names(gene_sets)
  sets[lengths(sets) >= min_size]
}
