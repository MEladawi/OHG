# Regenerate tests/testthat/fixtures/exact_golden.rds: the scenarios of
# helper-exact-fixtures.R. Run from the package root with the build to snapshot installed:
#   R CMD INSTALL . && Rscript inst/validation/make_goldens.R
#
# The golden notices unintended changes. It does not say that the values are right:
# test-exact.R does that, against enumeration and an independent recursion. Do not
# regenerate it to make a failing test pass.
#
# History. First made when exact p-values replaced the adaptive permutation engine (tag
# adaptive-engine). Before that engine's goldens were removed, every column the two
# engines share, except the p-values, was found byte-identical to them.
library(testthat)
ns <- asNamespace("OHG")
env <- new.env(parent = ns)
for (f in c("helper-ohg.R", "helper-exact-fixtures.R")) sys.source(file.path("tests/testthat", f), env)
gold <- lapply(stats::setNames(nm = names(env$exact_scenarios())), env$run_exact_scenario)
saveRDS(gold, "tests/testthat/fixtures/exact_golden.rds", version = 2)
cat("OHG", as.character(utils::packageVersion("OHG")), ":", vapply(gold, nrow, 1L), "rows\n")
