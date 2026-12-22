# Validation

Scripts behind the statistical claims for the p-values, and the README case study. They
are part of the source tree and are left out of the package build. The results of the
reported runs are in [RESULTS.md](RESULTS.md).

Run them against an *installed* build, because the parallel workers load it. Every
script takes `--name=value` arguments; `--lib=path` puts a library first. Each one prints
its checks and exits with status 1 if a check fails or a replicate stopped with an error.
An empty result (no eligible leading edge, p = 1) is counted apart from an error.

| Script | What it checks | Time |
|---|---|---|
| `level_exact.R` | The p-values of the package equal an independent exact calculation at every threshold the statistic can be compared with, and P(p <= t) <= t at every t. No simulation. Untied and tied lists, `min_hits` 1 and 3, small and dense sets, with and without a cutoff limit. | 1 min |
| `level_package.R` | `ohg_enrichment()`, from gene list to p-value, reproduces that exact level: untied, tied, and tied with `min_hits = 3`. | 2 min |
| `fdr.R` | Benjamini-Hochberg false-discovery rate of the rule as deployed: both tails, collapsed and pooled, tied and untied, nested overlapping families, 20 and 200 pathways, null and mixed. Reported beside it: the rate when a call at the wrong end counts as false. | 3 min |
| `exact_vs_adaptive.R` | The study in the README: the exact calculation against the permutation engine it replaced, over five seeds, and against direct sampling. Needs the earlier engine in a library of its own (tag `adaptive-engine`; the header has the commands). | 15 min |
| `correlation_stress.R` | What within-pathway correlation does to a null of exchangeable genes: one pathway, the upper end alone and both ends collapsed. A known limitation, reported rather than tested. | 1 min |
| `correlation_family.R` | The same for a family of 20 pathways, both ends collapsed: the rate of families with any BH or BY discovery when no gene is shifted. | 1 min |
| `duplicate_stress.R` | What keeping the strongest of several features per gene does, with no signal: why duplicated ids are an error. Reported, apart from the row with one feature per gene. | 1 min |
| `readme_shortlist.R` | The two-pass recipe of the README, run as written, gives the rows of a weighted run on every pathway: a list with duplicate names, a `.gmt` path, a `GeneSetCollection`, no significant pathway and, with `--case`, the saved case study. Needs `dplyr`. | 1 min |
| `selftest.R` | `level_package.R` and `fdr.R` fail when an error is injected, and `fdr.R` when no call is made; `case_study.R` reports a run with a discovery, one without and an empty one; the feature collapse of `case_inputs.R` ignores the row order and stops where it cannot decide. | 1 min |
| `case_study.R` | The README case study: numbers, figures and leading-edge genes from one saved object, with five seeds of GSEA and three cutoff limits of OHG. | 1 min |
| `make_goldens.R` | Regenerates the regression fixture of `test-exact.R`. | 1 min |

`common.R` (workers, error reporting, the exact null distribution) and `case_inputs.R`
(inputs of the case study) are sourced by the others.

## Where the outputs go

Every script writes to `--out`, relative to the working directory. Point it outside the
clone, for example `--out=../ohg-runs/case_study`: `case_study.R` saves the whole ranking,
the gene sets and the statistics of the contrast, which may not be yours to share, so it
and `exact_vs_adaptive.R` have no default and stop without `--out`. The repository has no ignore rule for these
outputs. The package build leaves out everything
but the package files (`.Rbuildignore`), but `git add` would not.

## What these checks do and do not show

The rankings in `level_*.R` and `fdr.R` are random, so genes are exchangeable by
construction, which is what the null hypothesis assumes. The results show that the
computation is right under that assumption. They are not evidence that false discoveries
are controlled on real expression data, where co-regulated genes are correlated; see
`correlation_stress.R`.

## Acceptance rules

- `level_exact.R`: relative difference from the independent calculation below 1e-11; no
  threshold may exceed its nominal level.
- `level_package.R`: at most 4 standard errors from the exact level, over all thresholds
  where at least 25 p-values are expected.
- `fdr.R`: false-discovery rate at most 0.05 plus 3 standard errors in every cell, and
  power of at least 0.5 in the cells with planted sets, so that a rule that never rejects
  fails.
- `exact_vs_adaptive.R`: the same `E_obs` and `NLES_status` in both engines and `E_null` within 1% in
  the median (the engines draw from different streams); interval coverage and the mean of
  the sampling comparison within 4 standard errors, clustered by set size.

## Dependencies and data

The simulation scripts need only the package. `exact_vs_adaptive.R` and `case_study.R`
also need `dplyr` (1.2.1 used) and `msigdbr` (26.2.0), and the permutation engine needs
`future` and `furrr`; `case_study.R`
needs `fgsea` (1.36.2, Bioconductor), `ggplot2` (4.0.5) and `stringr` (1.6.0). They read a
differential-expression table with columns `gene`, `logFC` and `P.Value`, and stop if a
`P.Value` is missing or outside 0 to 1. A gene with several rows keeps the one with the
highest average expression (`AveExpr`), and on equal averages the smallest feature id
(`ensemblID` or `feature_id`): a rule that looks neither at the contrast nor at the row
order. It stops when a duplicated gene lacks a finite numeric average or a unique feature
id. The rule and the number of rows dropped are recorded with the results. The contrast
used for the README is not distributed; its checksum is recorded with the results.
