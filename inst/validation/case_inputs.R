# Inputs of the README case study, shared by case_study.R and target_hits_cost.R so
# that both analyse the same ranking and gene sets. Source it, then call
# case_inputs(de_csv). Needs dplyr and msigdbr.
#
# de.csv needs columns gene, logFC, P.Value, one row per tested feature.

MIN_SIZE <- 15L
MAX_SIZE <- 500L
MAX_CUTOFF_FRAC <- 0.25
FDR_CUT <- 0.05

case_inputs <- function(de_csv) {
  de <- utils::read.csv(de_csv)
  ranked <- de |>
    dplyr::filter(!is.na(gene), gene != "", !is.na(logFC), !is.na(P.Value)) |>
    dplyr::mutate(
      P.Value = pmax(P.Value, .Machine$double.xmin),
      clean_lfc = as.numeric(OHG::ohg_winsorize(logFC)),
      rank_stat = sign(clean_lfc) * -log10(P.Value), # signed significance
      weight = abs(clean_lfc) # magnitude, feeds NLES only
    ) |>
    dplyr::slice_max(abs(rank_stat), n = 1L, by = gene, with_ties = FALSE) |>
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
    n_sets_all = dplyr::n_distinct(go$gs_name),
    msigdb = paste(unique(go$db_version), collapse = ", "),
    # fingerprints: the DE table is not distributed, so these identify the run
    md5_de = unname(tools::md5sum(de_csv)),
    md5_ranked = md5_of(ranked[c("gene", "rank_stat", "weight")]),
    md5_sets = md5_of(stats::setNames(sets$genes, sets$gs_name))
  )
}

md5_of <- function(x) {
  f <- tempfile()
  on.exit(unlink(f))
  writeLines(utils::capture.output(dput(x, control = "digits17")), f)
  unname(tools::md5sum(f))
}

# The case-study call. Extra arguments override the defaults it leaves alone.
case_run <- function(inp, seed, n_cores, ...) {
  OHG::ohg_enrichment(inp$ranked$gene, inp$sets,
    rank_stat = inp$ranked$rank_stat, weight = inp$ranked$weight,
    direction = "both", min_set_size = MIN_SIZE, max_cutoff_frac = MAX_CUTOFF_FRAC,
    n_perm = 2000L, alpha = FDR_CUT, seed = seed, n_cores = n_cores, ...
  )
}
