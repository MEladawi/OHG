# README case study: OHG and preranked GSEA on one contrast, GO:BP.
# Usage: Rscript case_study.R --de=de.csv --out=dir [--workers=8] [--commit=hash] [--lib=path]
#        Rscript case_study.R --from=old.rds --out=dir ...   (the ranking and the sets of an
#                                     earlier saved object; new OHG and GSEA runs)
#        Rscript case_study.R --out=dir      (rebuild the report from the saved object)
#
# One OHG run (CASE_ARGS in case_inputs.R) and one fgsea run on the same ranked list and
# gene sets are saved in <out>/case_study.rds with the ranking, the sets, the arguments of
# the call, input checksums, warnings, package versions and session information. Two side
# questions are saved with them: how many pathways fgsea calls with other seeds, and how
# many OHG calls with other cutoff limits. Every number, figure and table is then derived
# from that object only.
#
# Outputs besides the object:
#   case_study_summary.txt         the numbers quoted in the README
#   case_study_terms.csv           every term significant by either method
#   ohg_significant_lead_genes.csv leading-edge genes of the OHG calls
#   ohg_vs_gsea_overlap.png, ohg_vs_gsea_scatter.png, ohg_vs_gsea_top10.png,
#   ohg_leading_edge_top.png       README figures (copied to man/figures by hand)
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(script_dir, "common.R"))
arg <- parse_args(list(de = "", from = "", out = "", workers = 8L, commit = "", lib = ""))
if (!nzchar(arg$out)) {
  stop("--out is required: the saved object holds the whole ranking of the contrast, ",
    "so choose a directory outside the clone, for example --out=../ohg-runs/case_study.")
}
source(file.path(script_dir, "case_inputs.R"))
suppressPackageStartupMessages({
  library(OHG)
  library(dplyr)
  library(ggplot2)
  library(stringr)
})
dir.create(arg$out, showWarnings = FALSE, recursive = TRUE)
rds <- file.path(arg$out, "case_study.rds")

if (nzchar(arg$de) || nzchar(arg$from)) {
  inp <- if (nzchar(arg$from)) readRDS(arg$from)$inputs else case_inputs(arg$de)
  stopifnot(!anyNA(inp$ranked), inp$ranked$P.Value > 0, inp$ranked$P.Value <= 1)
  warned <- character(0)
  t_ohg <- system.time(ohg <- withCallingHandlers(
    case_run(inp, arg$workers),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  ))[["elapsed"]]
  called <- function(pathway, fdr) pathway[which(fdr <= FDR_CUT)]
  bare <- within(inp, ranked$weight <- NULL) # the calls do not need the weight
  limits <- c(0.10, 0.25, 0.50)
  by_limit <- lapply(stats::setNames(limits, format(limits)), function(f) {
    r <- if (f == CASE_ARGS$max_cutoff_frac) { # the main run; p-values ignore the weight
      ohg
    } else {
      case_run(bare, arg$workers, utils::modifyList(CASE_ARGS, list(max_cutoff_frac = f)))
    }
    called(r$pathway, r$p_adjust)
  })
  t_gsea <- system.time(gsea_runs <- lapply(SEEDS, function(seed) {
    set.seed(seed)
    fgsea::fgsea(
      pathways = inp$sets, stats = stats::setNames(inp$ranked$rank_stat, inp$ranked$gene),
      minSize = MIN_SIZE, maxSize = MAX_SIZE, eps = 0, nproc = 1
    )
  }))[["elapsed"]] / length(SEEDS)
  saveRDS(list(
    ohg = ohg, gsea = tibble::as_tibble(gsea_runs[[1]]), inputs = inp,
    settings = c(list(min_size = MIN_SIZE, max_size = MAX_SIZE, fdr = FDR_CUT), CASE_ARGS,
      list(collapse = inputs_rule(inp))),
    gsea_calls = lapply(gsea_runs, function(r) called(r$pathway, r$padj)), gsea_seeds = SEEDS,
    calls_by_limit = by_limit,
    workers = arg$workers, time = c(ohg = t_ohg, gsea = t_gsea), warnings = warned,
    commit = arg$commit, session = utils::sessionInfo(),
    versions = vapply(c("OHG", "dplyr", "ggplot2", "stringr", "fgsea", "msigdbr"),
      function(p) as.character(utils::packageVersion(p)), "")
  ), rds)
}

# ---- Everything below reads only the saved object --------------------------------------
cs <- readRDS(rds)
FDR_CUT <- cs$settings$fdr
MIN_SIZE <- cs$settings$min_size
MAX_SIZE <- cs$settings$max_size
ohg <- cs$ohg
gsea <- cs$gsea
ranked <- cs$inputs$ranked
sets <- cs$inputs$sets
# Cell-cycle and chromosome terms are recognized by name with this rule.
cc_pat <- "CELL_CYCLE|MITOTIC|MITOSIS|CHROMATID|CHROMOSOME|NUCLEAR_DIVISION|ORGANELLE_FISSION|CENTRIOLE|CENTROSOME|SPINDLE|CYTOKINESIS|DNA_REPLICATION|KINETOCHORE|CELL_DIVISION"
merged <- full_join(
  ohg |> transmute(pathway, set_size, direction_ohg = direction, p_ohg = p_value, padj_ohg = p_adjust,
    E_obs, NLES, overlap, cutoff_rank, leading_edge_fraction),
  gsea |> transmute(pathway, direction_gsea = if_else(NES > 0, "up", "down"),
    p_gsea = pval, padj_gsea = padj, NES),
  by = "pathway"
) |>
  mutate(
    sig_ohg = !is.na(padj_ohg) & padj_ohg <= FDR_CUT,
    sig_gsea = !is.na(padj_gsea) & padj_gsea <= FDR_CUT,
    agreement = case_when(
      sig_ohg & sig_gsea ~ "Both", sig_ohg ~ "OHG only",
      sig_gsea ~ "GSEA only", TRUE ~ "Neither"
    ),
    cell_cycle_name = grepl(cc_pat, pathway)
  )
# These hold for any result, so a run without a single discovery is checked too.
check("the joined table has every pathway of either tool once",
  !anyDuplicated(merged$pathway) && setequal(merged$pathway, c(ohg$pathway, gsea$pathway)))
check("the joined table has the calls of each tool",
  setequal(merged$pathway[merged$sig_ohg], ohg$pathway[ohg$p_adjust <= FDR_CUT]) &&
    setequal(merged$pathway[merged$sig_gsea], gsea$pathway[which(gsea$padj <= FDR_CUT)]))
check("no overlap exceeds its set size", all(ohg$overlap <= ohg$set_size))
terms <- merged |> filter(agreement != "Neither") |>
  arrange(match(agreement, c("Both", "OHG only", "GSEA only")), pmin(padj_ohg, padj_gsea, na.rm = TRUE))
utils::write.csv(
  terms |> select(-sig_ohg, -sig_gsea),
  file.path(arg$out, "case_study_terms.csv"), row.names = FALSE
)
sig <- ohg |> filter(p_adjust <= FDR_CUT) # already in order of p-value
utils::write.csv(
  sig |> transmute(pathway, direction, p_value, p_adjust, E_obs, NLES, cutoff_rank, overlap,
    set_size, lead_genes = vapply(hits, paste, "", collapse = ";")),
  file.path(arg$out, "ohg_significant_lead_genes.csv"), row.names = FALSE
)

co <- merged |> filter(!is.na(padj_ohg), !is.na(padj_gsea))
group <- function(g) terms |> filter(agreement == g)
n_both <- nrow(group("Both"))
n_ohg_only <- nrow(group("OHG only"))
n_gsea_only <- nrow(group("GSEA only"))
n_any <- n_both + n_ohg_only + n_gsea_only
log_fdr <- function(p) -log10(pmax(p, .Machine$double.xmin))
rho <- if (nrow(co) < 2L) NA_real_ else {
  suppressWarnings(stats::cor(log_fdr(co$padj_ohg), log_fdr(co$padj_gsea), method = "spearman"))
}
jaccard <- if (n_any == 0L) NA_real_ else n_both / n_any

sink(file.path(arg$out, "case_study_summary.txt"))
cat("versions:", paste(names(cs$versions), cs$versions, collapse = "; "), "| MSigDB", cs$inputs$msigdb,
  "|", cs$session$R.version$version.string, "| commit", cs$commit, "\n")
cat("checksums (MD5): table", cs$inputs$md5_de, "| ranking", cs$inputs$md5_ranked, "| sets", cs$inputs$md5_sets, "\n")
cat("settings:", paste(names(cs$settings), vapply(cs$settings, function(x) paste(format(x), collapse = " "), ""),
  sep = " = ", collapse = "; "), "; workers =", cs$workers, "\n")
cat(sprintf("table rows %d; genes ranked %d; GO:BP sets %d, of which %d with %d-%d genes tested\n",
  cs$inputs$n_rows, nrow(ranked), cs$inputs$n_sets_all, length(sets), MIN_SIZE, MAX_SIZE))
if (!is.null(cs$inputs$collapsed)) {
  cat(sprintf("features collapsed: %d rows of %d genes dropped; rule: %s\n",
    cs$inputs$collapsed$rows_dropped, length(cs$inputs$collapsed$genes), cs$inputs$collapsed$rule))
}
cat(sprintf("tested without an eligible leading edge (p = 1, not listed): %d\n", length(sets) - nrow(ohg)))
cat(sprintf("time: OHG %.0f s on %d workers, fgsea %.0f s on 1\n", cs$time[["ohg"]], cs$workers, cs$time[["gsea"]]))
cat(sprintf("significant (FDR <= %.2f): OHG %d, GSEA %d, both %d, OHG only %d, GSEA only %d; Jaccard %.2f\n",
  FDR_CUT, sum(merged$sig_ohg), sum(merged$sig_gsea), n_both, n_ohg_only, n_gsea_only, jaccard))
cat(sprintf("both: same direction in %d of %d\n", sum(group("Both")$direction_ohg == group("Both")$direction_gsea), n_both))
cat(sprintf("co-tested %d: Spearman rho of -log10 FDR %.2f; opposite directions in %d, of which %d significant by either\n",
  nrow(co), rho, sum(co$direction_ohg != co$direction_gsea),
  sum(co$direction_ohg != co$direction_gsea & co$agreement != "Neither")))
if (nrow(ohg)) cat(sprintf("OHG: smallest p_value %.3g, smallest p_adjust %.3g\n", min(ohg$p_value), min(ohg$p_adjust)))
for (g in c("Both", "OHG only")) {
  d <- group(g)
  if (nrow(d)) cat(sprintf("%s: mean leading_edge_fraction %.3f, mean cutoff_rank %.0f\n", g,
    mean(d$leading_edge_fraction), mean(d$cutoff_rank)))
}
cat(sprintf("OHG calls: NLES below 1 in %d of %d; Spearman rho of NLES and cutoff_rank %.2f\n",
  sum(sig$NLES < 1), nrow(sig),
  if (nrow(sig) < 2L) NA_real_ else stats::cor(sig$NLES, sig$cutoff_rank, method = "spearman")))
cat(sprintf("OHG-only terms with a GSEA FDR of at most 0.10: %d of %d\n",
  sum(group("OHG only")$padj_gsea <= 0.10, na.rm = TRUE), n_ohg_only))
cat(sprintf("GSEA-only cell-cycle and chromosome terms, by name: %d of %d\n",
  sum(group("GSEA only")$cell_cycle_name), n_gsea_only))
n_values <- function(x) length(unique(x))
cat(sprintf("adjusted values shared by several calls (BH): OHG %d calls, %d p_value, %d p_adjust, largest group %d; GSEA %d calls, %d pval, %d padj\n",
  nrow(sig), n_values(sig$p_value), n_values(sig$p_adjust), if (nrow(sig)) max(table(sig$p_adjust)) else 0L,
  sum(merged$sig_gsea), n_values(merged$p_gsea[merged$sig_gsea]), n_values(merged$padj_gsea[merged$sig_gsea])))
cat(sprintf("GSEA with seed %d: %d calls, %d shared with OHG\n", cs$gsea_seeds, lengths(cs$gsea_calls),
  vapply(cs$gsea_calls, function(x) length(intersect(x, sig$pathway)), 1L)), sep = "")
if (length(cs$gsea_calls)) cat(sprintf("GSEA over these seeds: %d called every time, %d at least once\n",
  length(Reduce(intersect, cs$gsea_calls)), length(unique(unlist(cs$gsea_calls)))))
cat(sprintf("OHG with max_cutoff_frac = %s: %d calls, %d of them among the reported ones\n",
  names(cs$calls_by_limit), lengths(cs$calls_by_limit),
  vapply(cs$calls_by_limit, function(x) length(intersect(x, sig$pathway)), 1L)), sep = "")
cat("warnings:", if (length(cs$warnings)) paste("\n  -", cs$warnings) else "none", "\n\n")
print(as.data.frame(terms |> transmute(agreement, pathway = sub("^GOBP_", "", pathway), direction_ohg,
  direction_gsea, padj_ohg = signif(padj_ohg, 2), padj_gsea = signif(padj_gsea, 2), overlap, cutoff_rank, NLES = signif(NLES, 2))),
  row.names = FALSE)
sink()

# ---- Figures ------------------------------------------------------------------
agree_cols <- c("Both" = "#1b7837", "OHG only" = "#2166ac", "GSEA only" = "#b2182b",
  "Neither" = "grey75")
# Raw and adjusted p-values side by side. BH gives neighboring ranks one adjusted value where
# the raw p-values rise more slowly than the ranks, which draws rows of points that the
# left panel does not have.
panels <- c("p-value", "BH-adjusted p-value (FDR)")
both_scales <- bind_rows(
  co |> transmute(agreement, x = log_fdr(p_gsea), y = log_fdr(p_ohg), panel = panels[1]),
  co |> transmute(agreement, x = log_fdr(padj_gsea), y = log_fdr(padj_ohg), panel = panels[2])
) |>
  mutate(panel = factor(panel, levels = panels))
cut_line <- tibble::tibble(panel = factor(panels[2], levels = panels), at = -log10(FDR_CUT))
scatter <- ggplot(both_scales, aes(x, y, color = agreement)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey50") +
  geom_hline(aes(yintercept = at), cut_line, linetype = 3, color = "grey40") +
  geom_vline(aes(xintercept = at), cut_line, linetype = 3, color = "grey40") +
  geom_point(alpha = 0.6, size = 1.3) +
  facet_wrap(~panel, scales = "free") +
  scale_color_manual(values = agree_cols, name = NULL) +
  labs(title = "OHG vs GSEA on GO:BP",
    subtitle = sprintf("%d co-tested terms; Spearman rho of the adjusted values = %.2f; dotted: FDR %.2f",
      nrow(co), rho, FDR_CUT),
    caption = paste0("The rows of points on the right come from the BH adjustment, which gives neighboring ranks the same value.\n",
      "Their p-values, on the left, differ."),
    x = "-log10, GSEA (fgsea)", y = "-log10, OHG") +
  theme_minimal(base_size = 12) +
  theme(strip.text = element_text(face = "bold"), legend.position = "bottom")
ggsave(file.path(arg$out, "ohg_vs_gsea_scatter.png"), scatter, width = 10, height = 6, dpi = 150)

overlap_df <- tibble::tibble(
  category = factor(c("OHG only", "Both", "GSEA only"), levels = c("OHG only", "Both", "GSEA only")),
  n = c(n_ohg_only, n_both, n_gsea_only)
)
overlap <- ggplot(overlap_df, aes(category, n, fill = category)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = n), vjust = -0.3, size = 4) +
  scale_fill_manual(values = agree_cols[c("OHG only", "Both", "GSEA only")], guide = "none") +
  labs(title = sprintf("Significant GO:BP terms (FDR <= %.2f)", FDR_CUT),
    subtitle = sprintf("Jaccard agreement = %.2f", jaccard),
    x = NULL, y = "number of terms") +
  theme_minimal(base_size = 12)
ggsave(file.path(arg$out, "ohg_vs_gsea_overlap.png"), overlap, width = 6, height = 5, dpi = 150)

clean_go <- function(x) {
  x <- str_to_sentence(tolower(gsub("_", " ", sub("^GOBP_", "", x))))
  x <- str_replace_all(x, c("(?i)\\bdna\\b" = "DNA", "(?i)\\bdsrna\\b" = "dsRNA", "(?i)\\btor\\b" = "TOR",
    "\\bgolgi\\b" = "Golgi", "\\bg2 m\\b" = "G2/M"))
  str_wrap(x, 45)
}
top10 <- bind_rows(
  merged |> filter(!is.na(padj_ohg)) |>
    transmute(tool = "OHG", pathway, direction = str_to_title(direction_ohg), p = p_ohg, fdr = padj_ohg),
  merged |> filter(!is.na(padj_gsea)) |>
    transmute(tool = "GSEA", pathway, direction = str_to_title(direction_gsea), p = p_gsea, fdr = padj_gsea)
) |>
  mutate(score = log_fdr(fdr)) |>
  # many terms share an adjusted value: the p-value and then the name order them
  arrange(fdr, p, pathway) |>
  slice_head(n = 10, by = c(tool, direction)) |>
  mutate(term = clean_go(pathway),
    facet = factor(paste(tool, direction), levels = c("OHG Up", "GSEA Up", "OHG Down", "GSEA Down"))) |>
  arrange(facet, desc(fdr), desc(p), desc(pathway)) |> # the axis runs from the bottom up
  mutate(ykey = factor(paste0(as.integer(facet), "||", term),
    levels = paste0(as.integer(facet), "||", term)))
top10_plot <- ggplot(top10, aes(score, ykey, fill = direction)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = -log10(FDR_CUT), linetype = 2, color = "grey40") +
  facet_wrap(~facet, scales = "free_y", ncol = 2) +
  scale_y_discrete(labels = function(x) sub("^[0-9]+\\|\\|", "", x)) +
  scale_fill_manual(values = c(Up = "#b2182b", Down = "#2166ac"), guide = "none") +
  labs(title = "Top 10 GO:BP per direction: OHG vs GSEA",
    subtitle = sprintf("ranked by FDR, then p-value; dashed line = FDR %.2f", FDR_CUT),
    x = "-log10(FDR)", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(strip.text = element_text(face = "bold"))
ggsave(file.path(arg$out, "ohg_vs_gsea_top10.png"), top10_plot, width = 11, height = 8, dpi = 150)

check("the top-10 panels follow the p-value", all(vapply(
  split(top10$p, top10$facet, drop = TRUE), function(p) !is.unsorted(rev(p)), logical(1)
)))
le_file <- file.path(arg$out, "ohg_leading_edge_top.png")
unlink(le_file) # a run without calls must not leave the figure of an earlier one
if (nrow(sig)) {
  top <- sig[1, ]
  le_plot <- plot_ohg_leading_edge(ranked$gene, sets[[top$pathway]], rank_stat = ranked$rank_stat,
    direction = top$direction, max_cutoff_frac = cs$settings$max_cutoff_frac, min_hits = cs$settings$min_hits)
  # the curve must pass through the saved cutoff and overlap
  marked <- le_plot$data$cum_hits[top$cutoff_rank]
  check(sprintf("plotted count at rank %d is %d, saved overlap %d", top$cutoff_rank, marked, top$overlap),
    marked == top$overlap && identical(le_plot$layers[[2]]$data$xintercept, top$cutoff_rank))
  le_plot <- le_plot + labs(
    title = paste0("OHG leading edge: ", clean_go(top$pathway)),
    subtitle = sprintf("%s end, FDR = %.2g: %d of %d genes within the top %d", top$direction,
      top$p_adjust, top$overlap, top$set_size, top$cutoff_rank)
  )
  ggsave(le_file, le_plot, width = 8, height = 5, dpi = 150)
}
cat(readLines(file.path(arg$out, "case_study_summary.txt")), sep = "\n")
finish()
