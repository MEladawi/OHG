# The validation scripts must fail when something is wrong.
# Usage: Rscript selftest.R [--lib=path]
#
# Runs short versions of level_package.R and fdr.R with and without a deliberate error
# in one replicate, and fdr.R with every call dropped, and checks the exit status. Then checks that the
# report of case_study.R works for a run without any discovery, also in the directory of
# an earlier run that had some (this one needs dplyr,
# ggplot2 and stringr and is left out without them). Last, that the feature collapse of
# case_inputs.R does not depend on the row order and stops where its rule cannot decide.
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(script_dir, "common.R"))
arg <- parse_args(list(lib = ""))
run_script <- function(script, out, ..., output = FALSE) {
  suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(
    shQuote(file.path(script_dir, script)), paste0("--out=", shQuote(out)),
    if (nzchar(arg$lib)) paste0("--lib=", shQuote(arg$lib)), ...
  ), stdout = output, stderr = output))
}
status <- function(script, ...) {
  out <- tempfile()
  on.exit(unlink(out))
  run_script(script, out, "--workers=2", ...)
}
check("level_package.R passes on a sound build", status("level_package.R", "--reps=300") == 0L)
check("level_package.R fails on an injected error",
  status("level_package.R", "--reps=300", "--inject_error=3") == 1L)
check("fdr.R passes on a sound build", status("fdr.R", "--reps=40", "--cells=null_collapse") == 0L)
check("fdr.R fails on an injected error",
  status("fdr.R", "--reps=40", "--cells=null_collapse", "--inject_error=3") == 1L)
check("fdr.R passes with power on a sound build",
  status("fdr.R", "--reps=40", "--cells=mixed_collapse") == 0L)
check("fdr.R fails when no call is made",
  status("fdr.R", "--reps=40", "--cells=mixed_collapse", "--inject_nocalls=1") == 1L)

# --- a case study without discoveries ---
if (all(vapply(c("dplyr", "ggplot2", "stringr"), requireNamespace, logical(1), quietly = TRUE))) {
  genes <- paste0("g", 1:200)
  ranked <- data.frame(gene = genes, rank_stat = seq(3, -3, length.out = 200), weight = 1)
  set.seed(1)
  sets <- lapply(stats::setNames(nm = paste0("GOBP_TERM_", 1:30)), function(i) sample(genes, 20))
  run <- function(sets) {
    suppressWarnings(OHG::ohg_enrichment(genes, sets, rank_stat = ranked$rank_stat, weight = ranked$weight,
      direction = "both", collapse_both = TRUE, n_perm = 200L,
      min_perm_nles = 100L, seed = 1L))
  }
  out <- tempfile()
  dir.create(out)
  figure <- file.path(out, "ohg_leading_edge_top.png")
  report <- function(ohg) {
    set.seed(2)
    p <- stats::runif(30)
    saveRDS(list(
      ohg = ohg, gsea = tibble::tibble(pathway = names(sets), pval = p, padj = 1, NES = rep_len(c(-1, 1), 30)),
      inputs = list(ranked = ranked, sets = sets, msigdb = "none", md5_de = "", md5_ranked = "",
        md5_sets = "", n_rows = 200L, n_sets_all = 30L),
      gsea_calls = list(character(0)), gsea_seeds = 1L, calls_by_limit = list("0.25" = character(0)),
      workers = 1L, time = c(ohg = 0, gsea = 0), warnings = character(0),
      settings = list(min_size = 15L, max_size = 500L, fdr = 0.05, max_cutoff_frac = 0.25, min_hits = 1L, seed = 1L),
      commit = "", session = utils::sessionInfo(), versions = c(OHG = "0")
    ), file.path(out, "case_study.rds"))
    log <- run_script("case_study.R", out, output = TRUE)
    if (!is.null(attr(log, "status"))) cat(utils::tail(log, 5), sep = "\n")
    is.null(attr(log, "status")) && file.exists(file.path(out, "ohg_vs_gsea_top10.png"))
  }
  some <- run(sets)
  some$p_adjust[1] <- 0.01
  check("case_study.R reports a run with a discovery", report(some) && file.exists(figure))
  none <- some
  none$p_adjust <- pmax(none$p_adjust, 0.5)
  check("case_study.R reports a run with zero discoveries, without the earlier figure",
    report(none) && !file.exists(figure))
  check("case_study.R reports a run with an empty result", report(none[0, ]))
  unlink(out, recursive = TRUE)
} else {
  cat("SKIP case_study.R with zero discoveries: dplyr, ggplot2 or stringr is missing\n")
}

# --- the feature collapse of the case study ---
source(file.path(script_dir, "case_inputs.R"))
de <- data.frame(
  gene = c("A", "A", "B", "B", "C"), ensemblID = c("E2", "E1", "E3", "E4", "E5"),
  AveExpr = c(5, 5, 1, 2, 3), logFC = c(0.1, 3, 0.2, 0.3, 0.4)
)
fails <- function(d) inherits(try(collapse_features(d), silent = TRUE), "try-error")
kept <- function(d) sort(collapse_features(d)$ensemblID)
check("collapse keeps the highest average, then the smallest feature id, in any row order",
  identical(kept(de), c("E1", "E4", "E5")) && identical(kept(de[5:1, ]), kept(de)))
check("collapse stops on a missing average expression",
  fails(within(de, AveExpr[2] <- NA)) && !fails(within(de, AveExpr[5] <- NA)))
check("collapse stops on an average expression stored as text", fails(within(de, AveExpr <- as.character(AveExpr))))
check("collapse stops without a unique feature id",
  fails(de[setdiff(names(de), "ensemblID")]) && fails(within(de, ensemblID[2] <- "E2")))
check("reused inputs report the rule they were built with, or none",
  identical(inputs_rule(list(collapsed = list(rule = "an older rule"))), "an older rule") &&
    grepl("^unknown", inputs_rule(list())))
finish()
