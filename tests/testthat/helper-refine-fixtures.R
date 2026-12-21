# Deterministic fixtures for the decision-aware refinement tests. The golden
# (fixtures/refine_off_golden.rds) was first generated on the build before
# refinement existed, so refinement switched off (h_max = target_hits) had to
# reproduce the earlier columns exactly. It was regenerated once, when genes tied
# on rank_stat were put in id order (inst/validation/make_goldens.R records the
# check); test-refine.R requires those columns to match it exactly.

# A ranking with a graded mix of planted signals, so that some pathways land near
# the significance threshold (where refinement acts), some far below it, some far
# above it and some cap. `ties = TRUE` rounds the ranking statistic into tie blocks.
refine_inputs <- function(ties = FALSE) {
  set.seed(20261220L)
  N <- 300L
  genes <- paste0("g", seq_len(N))
  rank_stat <- rnorm(N)
  if (ties) rank_stat <- round(rank_stat, 1)
  weight <- abs(rnorm(N))
  top <- genes[order(rank_stat, decreasing = TRUE)]
  planted <- function(m, k, depth) {
    lead <- top[sample.int(depth, k)]
    c(lead, sample(setdiff(genes, lead), m - k))
  }
  sets <- list(
    STRONG = top[1:10],
    MOD_A = planted(12L, 4L, 40L),
    MOD_B = planted(12L, 3L, 40L),
    MOD_C = planted(15L, 4L, 60L),
    MOD_D = planted(15L, 5L, 75L),
    WEAK_A = planted(20L, 4L, 75L),
    WEAK_B = planted(20L, 3L, 60L),
    BOTTOM = top[(N - 11):N],
    RAND_A = sample(genes, 12L),
    RAND_B = sample(genes, 15L),
    RAND_C = sample(genes, 20L)
  )
  list(genes = genes, sets = sets, rank_stat = rank_stat, weight = weight)
}

# Named scenarios: the argument lists passed to ohg_enrichment() besides the data.
refine_scenarios <- function() {
  base <- list(
    method = "adaptive", n_perm = 200L, min_perm_nles = 100L,
    n_perm_max = 20000L, target_hits = 10L, seed = 7L
  )
  list(
    distinct_up = c(base, list(ties = FALSE, direction = "up", weight = TRUE)),
    tied_both = c(base, list(ties = TRUE, direction = "both", weight = TRUE)),
    collapse = c(base, list(
      ties = FALSE, direction = "both", weight = TRUE, collapse_both = TRUE
    )),
    noweight_up = c(base, list(ties = FALSE, direction = "up", weight = FALSE)),
    tied_both_2cores = c(base, list(
      ties = TRUE, direction = "both", weight = TRUE, n_cores = 2L
    ))
  )
}

# Run one scenario; `...` adds arguments (e.g. h_max) on builds that have them.
run_refine_scenario <- function(name, ...) {
  sc <- refine_scenarios()[[name]]
  fx <- refine_inputs(ties = sc$ties)
  use_w <- sc$weight
  sc$ties <- NULL
  sc$weight <- NULL
  args <- c(
    list(fx$genes, fx$sets, rank_stat = fx$rank_stat),
    if (use_w) list(weight = fx$weight),
    sc, list(...)
  )
  # Call through a wrapper so the recorded call stays short: do.call() on
  # ohg_enrichment itself would inline the data into it.
  run <- function(...) suppressWarnings(ohg_enrichment(...))
  do.call(run, args)
}

# The columns that existed before refinement; the off switch must leave them unchanged.
refine_old_columns <- c(
  "pathway", "direction", "set_size", "cutoff_rank",
  "overlap", "leading_edge_fraction", "neg_log10_mHG", "mHG_stat",
  "p_value", "p_adjust", "p_adjust_method", "n_perm_used", "n_exceed",
  "resolution_limited", "E_obs", "E_null", "NLES", "NLES_signed", "NLES_z",
  "NLES_status", "hits"
)

# The goldens predate `hits` as a list column and store the ids joined by spaces;
# compare either form through this view. Attributes (L_used, X_used) are kept.
golden_view <- function(x) {
  if (is.list(x$hits)) x$hits <- vapply(x$hits, paste, "", collapse = " ")
  x
}
