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
# the duplicate check and was counted once per copy. Internal.
.as_vector <- function(x, arg) {
  d <- dim(x)
  if (is.null(d)) {
    return(x)
  }
  if (length(d) > 2L || (length(d) == 2L && d[2L] != 1L)) {
    stop(sprintf(
      "`%s` must be a vector or a one-column matrix; its dimensions are %s.", arg,
      paste(d, collapse = " x ")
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
#' whitespace-only gene ids are an error. De-duplicates `ranked_genes`, keeping the
#' copy with the largest `abs(rank_stat)` (the strongest evidence in either
#' direction; the copy given first when `rank_stat` is `NULL` or the absolute
#' values tie). `rank_stat`
#' and `weight` are matched to `ranked_genes` by position; if they carry gene names
#' that contradict that order the call is an error, otherwise names are dropped. Each
#' of the three can also be a one-column matrix; a wider one is an error.
#' Every supplied value must be finite, also on a duplicate that is dropped.
#'
#' @param ranked_genes Character vector. When `rank_stat` is supplied the order is
#'   irrelevant (OHG sorts); with `rank_stat = NULL` it is taken as the ranking.
#' @param rank_stat Numeric ordering statistic aligned to `ranked_genes`, or `NULL`.
#' @param weight Numeric magnitude aligned to `ranked_genes`, or `NULL`.
#' @param p_adjust_method One of `stats::p.adjust.methods`.
#'
#' @return A list with the de-duplicated `ranked_genes`, aligned `rank_stat` and
#'   `weight`, `N`, `tie_fraction`, and the validated `p_adjust_method`.
#'
#' @noRd
validate_inputs <- function(ranked_genes, rank_stat, weight, p_adjust_method = "BH") {
  ranked_genes <- .as_vector(ranked_genes, "ranked_genes")
  rank_stat <- .as_vector(rank_stat, "rank_stat")
  weight <- .as_vector(weight, "weight")
  if (!is.character(ranked_genes) || length(ranked_genes) == 0L) {
    stop("`ranked_genes` must be a non-empty character vector.", call. = FALSE)
  }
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
  # Names carry nothing beyond the alignment check and would ride along into the result.
  ranked_genes <- unname(ranked_genes)
  .check_names_align(rank_stat, ranked_genes, "rank_stat")
  .check_names_align(weight, ranked_genes, "weight")
  rank_stat <- unname(rank_stat)
  weight <- unname(weight)
  if (!is.character(p_adjust_method) || length(p_adjust_method) != 1L ||
    !p_adjust_method %in% stats::p.adjust.methods) {
    stop(
      "`p_adjust_method` must be one of: ",
      paste(stats::p.adjust.methods, collapse = ", "), ".",
      call. = FALSE
    )
  }

  n0 <- length(ranked_genes)
  if (!is.null(rank_stat) &&
    (!is.numeric(rank_stat) || length(rank_stat) != n0 || any(!is.finite(rank_stat)))) {
    stop("`rank_stat` must be finite numeric aligned to `ranked_genes`.", call. = FALSE)
  }
  if (!is.null(weight) && (!is.numeric(weight) || length(weight) != n0)) {
    stop("`weight` must be numeric aligned to `ranked_genes`.", call. = FALSE)
  }
  # Before de-duplication, like rank_stat: a bad value on a dropped copy still means
  # the input table is broken.
  if (any(!is.finite(weight))) {
    stop(
      "`weight` has non-finite values (NA/NaN/Inf). Build any -log10(p) term ",
      "in log space from the finite log-p, never as -log10(0).",
      call. = FALSE
    )
  }

  # De-duplicate first, on the input order. Keep the copy with the largest
  # |rank_stat|: with a signed metric the strongest copy may sit at the bottom (a
  # down run), and keeping the top-most copy would keep the weakest one there. A
  # tie in |rank_stat| (e.g. -5 and +5) goes to the copy given first, so neither
  # sign is preferred; with rank_stat = NULL the first copy is kept.
  dup <- duplicated(ranked_genes)
  if (any(dup)) {
    warning(
      sum(dup), " duplicate gene(s) dropped, keeping ",
      if (is.null(rank_stat)) {
        "the first copy."
      } else {
        "the copy with the largest |rank_stat| (the first given on a tie)."
      },
      call. = FALSE
    )
    o <- if (is.null(rank_stat)) {
      seq_along(ranked_genes)
    } else {
      order(-abs(rank_stat), seq_along(rank_stat), method = "radix")
    }
    keep <- logical(length(ranked_genes))
    keep[o[!duplicated(ranked_genes[o])]] <- TRUE
    ranked_genes <- ranked_genes[keep]
    rank_stat <- rank_stat[keep]
    weight <- weight[keep]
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

  tie_fraction <- 0
  if (!is.null(rank_stat)) {
    tie_fraction <- mean(duplicated(rank_stat))
    if (tie_fraction > 0) {
      message(sprintf(
        paste0(
          "rank_stat has ties (%.1f%% of genes share a value); using tie-aware ",
          "evaluation. Rank by a finer statistic to shrink tie blocks."
        ),
        100 * tie_fraction
      ))
    }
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
          "`abs(weight)` is all-equal; NLES will be 1 for every pathway.",
          call. = FALSE
        )
      }
    }
  }

  list(
    ranked_genes = ranked_genes, rank_stat = rank_stat, weight = weight,
    N = N, tie_fraction = tie_fraction, p_adjust_method = p_adjust_method
  )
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
