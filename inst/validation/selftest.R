# The validation scripts must fail when something is wrong.
# Usage: Rscript selftest.R [--lib=path]
#
# Runs short versions of level_package.R and fdr.R with and without a deliberate error
# in one replicate and checks the exit status.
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
finish()
