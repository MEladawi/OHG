# Regenerate the adaptive-output goldens in tests/testthat/fixtures/:
#   refine_off_golden.rds   the refinement scenarios with refinement off
#   redraw_golden_hetero.rds, redraw_golden_signed.rds   the redraw fixtures
# Run from the package root with the build to snapshot installed:
#   R CMD INSTALL . && Rscript inst/validation/make_goldens.R
# The scenarios are defined in tests/testthat/helper-refine-fixtures.R and
# helper-redraw-fixtures.R.
#
# History. refine_off_golden.rds was first generated on the build before refinement
# existed (commit 85daa29, where ohg_enrichment() has no h_max argument), so that
# h_max = target_hits had to reproduce the earlier columns exactly. The goldens were
# regenerated after genes tied on rank_stat were put in id order: before
# regenerating, the new output was compared with the old goldens after dropping
# names, storing counts as integers and applying the new row order. The untied
# scenarios matched exactly; the tied ones differed only in E_null, NLES,
# NLES_signed, NLES_z and the order of hits (the NLES null reads weights by
# position, and positions inside a tie block now follow the gene ids).
library(OHG)
source("tests/testthat/helper-refine-fixtures.R")
source("tests/testthat/helper-redraw-fixtures.R")
cat("OHG", as.character(packageVersion("OHG")), "\n")
off <- if ("h_max" %in% names(formals(ohg_enrichment))) list(h_max = 10L) else list()

gold <- lapply(stats::setNames(nm = names(refine_scenarios())), function(nm) {
  t0 <- Sys.time()
  r <- do.call(run_refine_scenario, c(list(nm), off))
  cat(nm, nrow(r), "rows", format(Sys.time() - t0), "\n")
  r
})
stopifnot(identical(gold$tied_both, gold$tied_both_2cores))
saveRDS(gold, "tests/testthat/fixtures/refine_off_golden.rds", version = 2)

for (signed in c(FALSE, TRUE)) {
  r <- suppressWarnings(do.call(run_redraw_fixture, c(list(signed), off)))
  keep <- r[c(
    "pathway", "direction", "set_size", "cutoff_rank", "overlap",
    "leading_edge_fraction", "neg_log10_mHG", "mHG_stat", "p_value", "p_adjust",
    "p_adjust_method", "n_perm_used", "n_exceed", "resolution_limited", "E_obs",
    "E_null", "NLES", "NLES_signed", "NLES_z", "NLES_status", "hits"
  )]
  attr(keep, "L_used") <- attr(r, "L_used")
  attr(keep, "X_used") <- attr(r, "X_used")
  f <- if (signed) "redraw_golden_signed.rds" else "redraw_golden_hetero.rds"
  saveRDS(keep, file.path("tests/testthat/fixtures", f), version = 2)
}
