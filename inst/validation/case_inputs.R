# Inputs of the README case study, shared by case_study.R and exact_vs_adaptive.R so
# that both analyse the same ranking and gene sets. Source it, then call
# case_inputs(de_csv). Needs dplyr and msigdbr.
#
# de.csv needs columns gene, logFC, P.Value, one row per tested feature. A gene with
# several features (rows) is collapsed to one before ranking, by COLLAPSE_RULE: the feature
# with the highest average expression (column AveExpr, as limma writes it), and on equal
# averages the smallest feature id (column ensemblID or feature_id). The rule does not look
# at the contrast, nor at the row order: a table sorted by p-value would otherwise decide
# ties. Keeping the strongest row would favour genes with more features
# (duplicate_stress.R), and OHG refuses duplicated ids.

MIN_SIZE <- 15L
MAX_SIZE <- 500L
FDR_CUT <- 0.05

# The arguments of the OHG run besides the data. The run and the record of its settings
# both come from this list; everything not named here is a package default.
CASE_ARGS <- list(
  direction = "both", collapse_both = TRUE, max_cutoff_frac = 0.25, min_hits = 1L,
  min_set_size = MIN_SIZE, p_adjust_method = "BH", n_perm = 2000L, seed = 1L
)

COLLAPSE_RULE <- paste(
  "one feature per gene: the highest average expression (AveExpr),",
  "then the smallest feature id (ensemblID or feature_id, byte order)"
)

# The collapse rule that produced a set of inputs: inputs reused with --from keep the rule
# they were built with, which may be an older one, or none.
inputs_rule <- function(inp) {
  if (is.null(inp$collapsed$rule)) "unknown: the inputs record no rule" else inp$collapsed$rule
}

# The rows of `de` with one row per gene, by COLLAPSE_RULE, in their original order. Stops
# when the rule cannot decide: a duplicated gene without a finite numeric average
# expression in each of its rows, or without a unique feature id. Base R only.
collapse_features <- function(de) {
  dup <- unique(de$gene[duplicated(de$gene)])
  if (length(dup) == 0L) {
    return(de)
  }
  ave <- intersect(c("AveExpr", "AveExpr."), names(de))[1]
  fid <- intersect(c("ensemblID", "feature_id"), names(de))[1]
  if (is.na(ave) || is.na(fid)) {
    stop(length(dup), " gene(s) have several rows; columns AveExpr and a feature id ",
      "(ensemblID or feature_id) are needed to keep one.", call. = FALSE)
  }
  grp <- which(de$gene %in% dup)
  a <- de[[ave]][grp]
  f <- as.character(de[[fid]][grp])
  if (!is.numeric(a) || !all(is.finite(a))) {
    stop(ave, " must be a finite number in every row of a duplicated gene (",
      paste(head(dup, 3), collapse = ", "), if (length(dup) > 3) ", ..." else "", ").",
      call. = FALSE)
  }
  if (anyNA(f) || any(f == "") || anyDuplicated(f)) {
    stop("The feature ids (", fid, ") of duplicated genes must be present and unique.",
      call. = FALSE)
  }
  o <- grp[order(de$gene[grp], -a, f, method = "radix")]
  drop <- o[duplicated(de$gene[o])]
  de[-drop, , drop = FALSE]
}

# The seeds of repeated runs. The first one is the reported run.
SEEDS <- 1L + 1000000L * 0:4

case_inputs <- function(de_csv) {
  de <- utils::read.csv(de_csv)
  # A sentinel such as -1 would become an extreme score, and a value above 1 a reversed one.
  p <- de$P.Value
  if (!is.numeric(p) || anyNA(p) || any(p < 0 | p > 1)) {
    stop("P.Value must be a number between 0 and 1 in every row; drop or repair the others first.")
  }
  kept <- dplyr::filter(de, !is.na(gene), gene != "", is.finite(logFC))
  dup <- unique(kept$gene[duplicated(kept$gene)])
  n_features <- nrow(kept)
  ranked <- collapse_features(kept) |>
    dplyr::mutate(
      P.Value = pmax(P.Value, .Machine$double.xmin),
      rank_stat = sign(logFC) * -log10(P.Value), # signed significance
      weight = abs(as.numeric(OHG::ohg_winsorize(logFC))) # magnitude, feeds NLES only
    ) |>
    dplyr::arrange(dplyr::desc(rank_stat))
  go <- msigdbr::msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
  sets <- go |>
    dplyr::distinct(gs_name, gene_symbol) |>
    dplyr::filter(gene_symbol %in% ranked$gene) |>
    dplyr::summarise(genes = list(gene_symbol), .by = gs_name) |>
    dplyr::mutate(size = lengths(genes)) |>
    dplyr::filter(size >= MIN_SIZE, size <= MAX_SIZE)
  list(
    ranked = as.data.frame(ranked[c("gene", "rank_stat", "weight", "logFC", "P.Value")]),
    sets = stats::setNames(sets$genes, sets$gs_name),
    n_rows = nrow(de),
    collapsed = list(rule = COLLAPSE_RULE, genes = sort(dup), rows_dropped = n_features - nrow(ranked)),
    n_sets_all = dplyr::n_distinct(go$gs_name),
    msigdb = paste(unique(go$db_version), collapse = ", "),
    # fingerprints: the DE table is not distributed, so these identify the run
    md5_de = unname(tools::md5sum(de_csv)),
    md5_ranked = md5_of(ranked[c("gene", "rank_stat", "weight")]),
    md5_sets = md5_of(stats::setNames(sets$genes, sets$gs_name))
  )
}

# The case-study call with the arguments `args`.
case_run <- function(inp, n_cores, args = CASE_ARGS) {
  do.call(OHG::ohg_enrichment, c(
    list(inp$ranked$gene, inp$sets, rank_stat = inp$ranked$rank_stat, weight = inp$ranked$weight),
    args, list(n_cores = n_cores)
  ))
}
