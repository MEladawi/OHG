# The validation scripts must fail when something is wrong.
# Usage: Rscript selftest.R [--lib=path]
#
# Runs short versions of level_package.R and fdr.R with and without a deliberate error
# in one replicate and checks the exit status. Then checks that the cache of
# target_hits_cost.R never returns a result made from something else, and that the
# report of case_study.R works for a run without any discovery (this one needs dplyr,
# ggplot2 and stringr and is left out without them).
a <- commandArgs(FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", a, value = TRUE)[1])), "common.R"))
arg <- parse_args(list(lib = ""))
status <- function(script, ...) {
  out <- tempfile()
  on.exit(unlink(out))
  suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(
    shQuote(file.path(script_dir, script)), "--workers=2", paste0("--out=", shQuote(out)),
    if (nzchar(arg$lib)) paste0("--lib=", shQuote(arg$lib)), ...
  ), stdout = FALSE, stderr = FALSE))
}
check("level_package.R passes on a sound build", status("level_package.R", "--reps=300") == 0L)
check("level_package.R fails on an injected error",
  status("level_package.R", "--reps=300", "--inject_error=3") == 1L)
check("fdr.R passes on a sound build", status("fdr.R", "--reps=40", "--cells=null_collapse") == 0L)
check("fdr.R fails on an injected error",
  status("fdr.R", "--reps=40", "--cells=null_collapse", "--inject_error=3") == 1L)

# --- the cache ---
path <- tempfile(fileext = ".rds")
n_run <- 0L
ask <- function(inputs, value) open_cache(path)("run", inputs, function() {
  n_run <<- n_run + 1L
  value
})
check("the cache returns a stored result for the same inputs",
  ask(list(sets = 1:3, h = 50L), "a") == "a" && ask(list(sets = 1:3, h = 50L), "b") == "a" && n_run == 1L)
check("the cache computes again for other inputs or settings",
  ask(list(sets = 1:4, h = 50L), "b") == "b" && ask(list(sets = 1:3, h = 10L), "c") == "c" && n_run == 3L)
unlink(path)

# --- a case study without discoveries ---
if (all(vapply(c("dplyr", "ggplot2", "stringr"), requireNamespace, logical(1), quietly = TRUE))) {
  genes <- paste0("g", 1:200)
  ranked <- data.frame(gene = genes, rank_stat = seq(3, -3, length.out = 200), weight = 1)
  set.seed(1)
  sets <- lapply(stats::setNames(nm = paste0("GOBP_TERM_", 1:30)), function(i) sample(genes, 20))
  run <- function(sets) {
    suppressWarnings(OHG::ohg_enrichment(genes, sets, rank_stat = ranked$rank_stat, weight = ranked$weight,
      direction = "both", collapse_both = TRUE, method = "permutation", n_perm = 200L,
      min_perm_nles = 100L, seed = 1L))
  }
  report <- function(ohg) {
    out <- tempfile()
    dir.create(out)
    on.exit(unlink(out, recursive = TRUE))
    saveRDS(list(
      ohg = ohg, gsea = tibble::tibble(pathway = names(sets), padj = 1, NES = rep_len(c(-1, 1), 30)),
      inputs = list(ranked = ranked, sets = sets, msigdb = "none", md5_de = "", md5_ranked = "",
        md5_sets = "", n_rows = 200L, n_sets_all = 30L),
      seed = 1L, workers = 1L, time = c(ohg = 0, gsea = 0), warnings = character(0),
      settings = list(min_size = 15L, max_size = 500L, fdr = 0.05, max_cutoff_frac = 0.25, min_hits = 1L),
      commit = "", session = utils::sessionInfo(), versions = c(OHG = "0")
    ), file.path(out, "case_study.rds"))
    log <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(
      shQuote(file.path(script_dir, "case_study.R")), paste0("--out=", shQuote(out)),
      if (nzchar(arg$lib)) paste0("--lib=", shQuote(arg$lib))
    ), stdout = TRUE, stderr = TRUE))
    if (!is.null(attr(log, "status"))) cat(utils::tail(log, 5), sep = "\n")
    is.null(attr(log, "status")) && file.exists(file.path(out, "ohg_vs_gsea_top10.png"))
  }
  none <- run(sets)
  none$p_adjust <- pmax(none$p_adjust, 0.5)
  check("case_study.R reports a run with zero discoveries", report(none))
  check("case_study.R reports a run with an empty result", report(none[0, ]))
} else {
  cat("SKIP case_study.R with zero discoveries: dplyr, ggplot2 or stringr is missing\n")
}
finish()
