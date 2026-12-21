# False-discovery rate of the deployed decision rule.
# Usage: Rscript fdr.R [--reps=2000] [--workers=6] [--out=fdr.rds] [--cells=all]
#          [--target_hits=50] [--cap=10000]
#          [--lib=path] [--inject_error=0]
#
# Benjamini-Hochberg at alpha = 0.05 on 500 genes, for the way the package is used:
# direction = "both", with and without collapse_both, untied and tied rankings,
# disjoint-size random sets and nested, overlapping families, 20 and 200 pathways, and
# a cap low enough to bind. Global null: FDR = P(any rejection). Mixed: one set in four
# has 40% of its genes among the 60 top or bottom ranks; a rejection counts as false for the
# remaining sets, drawn at random. In the nested design a null set can share genes
# with an alternative and is then not strictly null, so nested cells are null only.
#
# These rankings are exchangeable by construction. The results say nothing about real
# expression data, where co-regulated genes break exchangeability (see
# correlation_stress.R).
#
# Acceptance rule: FDR <= alpha + 3 SE in every cell, and no errors.
a <- commandArgs(FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", a, value = TRUE)[1])), "common.R"))
arg <- parse_args(list(reps = 2000L, workers = 6L, out = "fdr.rds", cells = "all", lib = "",
  target_hits = 50L, cap = 10000L, inject_error = 0L))
library(parallel)
ALPHA <- 0.05
cells <- list(
  null_pooled = list(k = 20L), null_collapse = list(k = 20L, collapse = TRUE),
  null_tied_pooled = list(k = 20L, ties = TRUE),
  null_tied_collapse = list(k = 20L, ties = TRUE, collapse = TRUE),
  null_nested_pooled = list(k = 20L, nested = TRUE),
  null_nested_collapse = list(k = 20L, nested = TRUE, ties = TRUE, collapse = TRUE),
  null_200_nested = list(k = 200L, nested = TRUE, collapse = TRUE),
  null_cap = list(k = 20L, collapse = TRUE, b = 400L),
  mixed_pooled = list(k = 20L, mixed = TRUE), mixed_collapse = list(k = 20L, mixed = TRUE, collapse = TRUE),
  mixed_tied_collapse = list(k = 20L, mixed = TRUE, ties = TRUE, collapse = TRUE),
  mixed_cap = list(k = 20L, mixed = TRUE, collapse = TRUE, b = 1000L)
)
if (arg$cells != "all") cells <- cells[strsplit(arg$cells, ",")[[1]]]

one <- function(r, cell, alpha, inject, h, cap) {
  N <- 500L
  genes <- paste0("g", seq_len(N))
  set.seed(r)
  rs <- sort(stats::rnorm(N), decreasing = TRUE)
  if (isTRUE(cell$ties)) rs <- round(rs, 1)
  size <- rep_len(c(15L, 20L, 25L, 30L, 40L), cell$k)
  alt <- rep(FALSE, cell$k)
  if (isTRUE(cell$nested)) {
    # chains of five nested sets, each chain inside a random 80-gene parent
    sets <- unlist(lapply(seq_len(cell$k / 5L), function(i) {
      parent <- sample(genes, 80L)
      lapply(c(15L, 20L, 25L, 30L, 40L), function(m) parent[seq_len(m)])
    }), recursive = FALSE)
  } else {
    if (isTRUE(cell$mixed)) alt <- seq_len(cell$k) %% 4L == 1L
    sets <- lapply(seq_len(cell$k), function(i) {
      if (!alt[i]) return(sample(genes, size[i]))
      end <- if (i %% 8L == 1L) 1:60 else 441:500
      lead <- sample(genes[end], round(0.4 * size[i]))
      c(lead, sample(setdiff(genes, lead), size[i] - length(lead)))
    })
  }
  names(sets) <- paste0(ifelse(alt, "A", "N"), seq_along(sets))
  x <- run_replicate({
    if (r == inject) stop("deliberate error")
    OHG::ohg_enrichment(genes, sets, rank_stat = rs, direction = "both",
      collapse_both = isTRUE(cell$collapse), n_perm = 100L, min_perm_nles = 100L,
      n_perm_max = if (is.null(cell$b)) cap else cell$b, target_hits = h,
      alpha = alpha, seed = r)
  })
  out <- list(status = x$status, msg = x$msg, V = 0L, R = 0L, wrong_dir = 0L, power = 0,
    unstable = 0L, capped = 0L)
  if (x$status == "ok") {
    d <- x$res
    rej <- d$p_adjust <= alpha
    is_alt <- startsWith(d$pathway, "A")
    want <- ifelse(as.integer(sub("^.", "", d$pathway)) %% 8L == 1L, "up", "down")
    out$V <- sum(rej & !is_alt)
    out$R <- sum(rej)
    out$wrong_dir <- sum(rej & is_alt & d$direction != want)
    out$power <- if (any(alt)) length(unique(d$pathway[rej & is_alt])) / sum(alt) else NA_real_
    out$unstable <- sum(!d$decision_stable)
    out$capped <- sum(d$resolution_limited)
  }
  out
}
cl <- start_workers(arg$workers, arg$lib)
clusterExport(cl, "run_replicate")
saved <- list()
for (nm in names(cells)) {
  t0 <- proc.time()[[3]]
  x <- parLapplyLB(cl, seq_len(arg$reps), one, cell = cells[[nm]], alpha = ALPHA, inject = arg$inject_error,
    h = arg$target_hits, cap = arg$cap,
    chunk.size = 25L)
  df <- do.call(rbind, lapply(x, as.data.frame))
  saved[[nm]] <- df
  check_errors(df$status, seq_len(nrow(df)), df$msg, nm)
  df <- df[df$status != "error", ]
  fdp <- df$V / pmax(df$R, 1L)
  se <- stats::sd(fdp) / sqrt(length(fdp))
  check(sprintf(
    "%s: FDR %.4f (SE %.4f); power %.2f; wrong-end calls %d; unstable %.2f and capped %.2f rows per family; %.0f s",
    nm, mean(fdp), se, mean(df$power), sum(df$wrong_dir), mean(df$unstable), mean(df$capped),
    proc.time()[[3]] - t0
  ), mean(fdp) <= ALPHA + 3 * se)
}
stopCluster(cl)
saveRDS(saved, arg$out)
finish()
