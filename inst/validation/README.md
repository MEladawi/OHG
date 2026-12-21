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
| `level_exact.R` | P(p <= t) <= t on a dense grid of 2,900 thresholds, and the coverage of the 95% intervals, by exact calculation: no simulation. Untied and tied lists, `min_hits` 1 and 3, `target_hits` 10-100, binding and wide caps. | 1 min |
| `level_package.R` | `ohg_enrichment()` reproduces that exact level: untied, tied and with a binding cap, at the default `target_hits`. | 7 min |
| `fdr.R` | Benjamini-Hochberg false-discovery rate of the rule as deployed: both tails, collapsed and pooled, tied and untied, nested overlapping families, 20 and 200 pathways, binding caps, null and mixed, at the default `target_hits`. | 30 min |
| `precision_small_case.R` | Error and interval coverage for a known exact p-value (55/1140), for `target_hits` 10-100. | 1 min |
| `correlation_stress.R` | What within-pathway correlation does to a gene-label null. A known limitation, reported rather than tested. | 1 min |
| `selftest.R` | `level_package.R` and `fdr.R` fail when an error is injected; the run cache notices changed inputs; `case_study.R` reports a run without discoveries and an empty one. | 1 min |
| `target_hits_cost.R` | Cost and seed stability of `target_hits` on the case-study contrast. Finished runs are cached under a hash of their inputs, settings and code; `--settings=h10,h50 --seeds=1` limits the work. | about 1 h |
| `case_study.R` | The README case study: numbers, figures and leading-edge genes from one saved object. | 5 min |
| `make_goldens.R` | Regenerates the byte-identity test fixtures; its header records where each one comes from. | 1 min |

`common.R` (workers, error reporting, the run cache, the exact null distribution) and `case_inputs.R`
(inputs of the case study) are sourced by the others.

## What these checks do and do not show

The rankings in `level_*.R` and `fdr.R` are random, so genes are exchangeable by
construction, which is what the null hypothesis assumes. The results show that the
computation is right under that assumption. They are not evidence that false discoveries
are controlled on real expression data, where co-regulated genes are correlated; see
`correlation_stress.R`.

## Acceptance rules

- `level_exact.R`: no threshold may exceed its nominal level; no interval may cover less
  than 95%.
- `level_package.R`: at most 4 standard errors from the exact level, over all thresholds
  where at least 25 p-values are expected.
- `fdr.R`: false-discovery rate at most 0.05 plus 3 standard errors in every cell.

## Dependencies and data

The simulation scripts need only the package. `target_hits_cost.R` and `case_study.R`
also need `dplyr` (1.2.1 used), `msigdbr` (26.2.0) and `future`/`furrr`; `case_study.R`
needs `fgsea` (1.36.2, Bioconductor), `ggplot2` (4.0.5) and `stringr` (1.6.0). They read a
differential-expression table with columns `gene`, `logFC` and `P.Value`. The contrast
used for the README is not distributed; its checksum is recorded with the results.
