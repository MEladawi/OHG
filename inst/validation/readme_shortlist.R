# The two-pass recipe of the README ("Big jobs"), run as it is written.
# Usage: Rscript readme_shortlist.R [--lib=path] [--case=case_study.rds]
#
# Takes the code block of README.md that calls rows_update(), and runs it on a named list
# with duplicate names, a .gmt path, a GeneSetCollection (with GSEABase), a list in which
# nothing is significant, and, with --case, the saved case study. Every result must be
# identical to a weighted run on all pathways, filtered the same way. Needs dplyr.
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(script_dir, "common.R"))
arg <- parse_args(list(lib = "", case = ""))
suppressPackageStartupMessages({
  library(OHG)
  library(dplyr)
})
readme <- readLines(file.path(script_dir, "..", "..", "README.md"), encoding = "UTF-8")
starts <- grep("^```r$", readme)
ends <- grep("^```$", readme)
blocks <- lapply(starts, function(s) readme[(s + 1L):(min(ends[ends > s]) - 1L)])
recipe <- blocks[[which(vapply(blocks, function(b) any(grepl("rows_update(", b, fixed = TRUE)), TRUE))]]
check("README has one two-pass recipe that reads hallmark.gmt",
  sum(grepl('read_gmt("hallmark.gmt")', recipe, fixed = TRUE)) == 1L)
code <- sub('read_gmt("hallmark.gmt")', "given", recipe, fixed = TRUE)
code <- sub("n_cores = 8L", "n_cores = 2L", code, fixed = TRUE)

# The recipe on `given`, against one weighted run on every pathway.
same_as_full <- function(de, given, sets) {
  env <- new.env(parent = globalenv())
  env$de <- de
  env$given <- given
  eval(parse(text = code), env)
  names(sets) <- make.unique(names(sets))
  full <- ohg_enrichment(de$gene, sets, rank_stat = de$rank_stat,
    weight = abs(de$clean_lfc), direction = "both", collapse_both = TRUE, seed = 1, n_cores = 2L) |>
    filter(p_adjust <= 0.05)
  ok <- identical(env$res, full)
  if (!ok) print(all.equal(env$res, full))
  c(ok = ok, rows = nrow(full))
}

set.seed(7)
N <- 2000L
de <- data.frame(gene = paste0("g", seq_len(N)), rank_stat = sort(stats::rnorm(N), decreasing = TRUE))
de$clean_lfc <- de$rank_stat / 3 + stats::rnorm(N, sd = 0.2)
sets <- c(
  lapply(stats::setNames(nm = paste0("TOP", 1:6)), function(i) c(de$gene[sample(80, 15)], sample(de$gene, 10))),
  lapply(stats::setNames(nm = paste0("BOT", 1:4)), function(i) c(de$gene[N + 1L - sample(80, 15)], sample(de$gene, 10))),
  lapply(stats::setNames(nm = paste0("RND", 1:40)), function(i) sample(de$gene, sample(15:60, 1)))
)
names(sets)[c(2, 8)] <- c("TOP1", "BOT3") # duplicate names, one of them significant
gmt <- tempfile(fileext = ".gmt")
writeLines(vapply(seq_along(sets), function(i) paste(c(names(sets)[i], "d", sets[[i]]), collapse = "\t"), ""), gmt)

r <- same_as_full(de, sets, sets)
check(sprintf("named list with duplicate names: identical (%d rows)", r[["rows"]]), r[["ok"]] && r[["rows"]] > 0)
r <- same_as_full(de, read_gmt(gmt), sets)
check(sprintf(".gmt path: identical (%d rows)", r[["rows"]]), r[["ok"]] && r[["rows"]] > 0)
none <- sets[grep("^RND", names(sets))]
r <- same_as_full(de, none, none)
check(sprintf("nothing significant: identical (%d rows)", r[["rows"]]), r[["ok"]] && r[["rows"]] == 0)
if (requireNamespace("GSEABase", quietly = TRUE)) {
  u <- sets[!duplicated(names(sets))]
  gsc <- GSEABase::GeneSetCollection(Map(function(g, n) GSEABase::GeneSet(g, setName = n), u, names(u)))
  r <- same_as_full(de, GSEABase::geneIds(gsc), u)
  check(sprintf("GeneSetCollection: identical (%d rows)", r[["rows"]]), r[["ok"]] && r[["rows"]] > 0)
} else {
  cat("SKIP GeneSetCollection: GSEABase is missing\n")
}
if (nzchar(arg$case)) {
  cs <- readRDS(arg$case)
  inp <- cs$inputs
  de_case <- data.frame(gene = inp$ranked$gene, rank_stat = inp$ranked$rank_stat, clean_lfc = inp$ranked$weight)
  code <- sub("collapse_both = TRUE,", "collapse_both = TRUE, min_set_size = 15L,", code, fixed = TRUE)
  env <- new.env(parent = globalenv())
  env$de <- de_case
  env$given <- inp$sets
  t <- system.time(eval(parse(text = code), env))[["elapsed"]]
  full <- cs$ohg |> filter(p_adjust <= 0.05)
  cat(sprintf("case study: two passes on 2 workers took %.1f s\n", t))
  check(sprintf("saved case study: identical to the saved run (%d rows)", nrow(full)),
    identical(env$res, full))
}
finish()
