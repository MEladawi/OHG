# Regenerate the adaptive-output goldens in tests/testthat/fixtures/:
#   adaptive_golden.rds   the scenarios of helper-adaptive-fixtures.R
#   redraw_golden_hetero.rds, redraw_golden_signed.rds   the redraw fixtures
# Run from the package root with the build to snapshot installed:
#   R CMD INSTALL . && Rscript inst/validation/make_goldens.R
#
# History. adaptive_golden.rds was generated on commit 29950f1, the last build with
# the experimental refinement ladder, with the ladder switched off (h_max = 10), so
# removing the ladder had to reproduce every column that survived. The one column
# whose definition changed in the same step is decision_stable (it now moves the
# whole family to its interval ends instead of one pathway at a time), so the test
# compares that column with its definition, not with the golden. Later the columns
# h_final, mHG_stat and NLES_z were removed; the goldens still hold them. The redraw goldens
# were last regenerated when genes tied on rank_stat were put in id order; they have
# no ties, and only column types and the row order changed.
library(OHG)
source("tests/testthat/helper-ohg.R")
source("tests/testthat/helper-adaptive-fixtures.R")
source("tests/testthat/helper-redraw-fixtures.R")
cat("OHG", as.character(packageVersion("OHG")), "\n")

gold <- lapply(stats::setNames(nm = names(adaptive_scenarios())), function(nm) {
  t0 <- Sys.time()
  r <- run_adaptive_scenario(nm)
  cat(nm, nrow(r), "rows", format(Sys.time() - t0), "\n")
  r
})
stopifnot(identical(gold$tied_both, gold$tied_both_2cores))
saveRDS(gold, "tests/testthat/fixtures/adaptive_golden.rds", version = 2)

for (signed in c(FALSE, TRUE)) {
  r <- suppressWarnings(run_redraw_fixture(signed))
  keep <- r[c(
    "pathway", "direction", "set_size", "cutoff_rank", "overlap",
    "leading_edge_fraction", "neg_log10_mHG", "p_value", "p_adjust",
    "p_adjust_method", "n_perm_used", "n_exceed", "resolution_limited", "E_obs",
    "E_null", "NLES", "NLES_signed", "NLES_status", "hits"
  )]
  attr(keep, "L_used") <- attr(r, "L_used")
  attr(keep, "X_used") <- attr(r, "X_used")
  f <- if (signed) "redraw_golden_signed.rds" else "redraw_golden_hetero.rds"
  saveRDS(keep, file.path("tests/testthat/fixtures", f), version = 2)
}
