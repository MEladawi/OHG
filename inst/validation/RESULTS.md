# Results

Runs of the scripts in this directory (see [README.md](README.md)) on OHG 2.0.0, R 4.5.3,
Windows 11. Genes are exchangeable in all of them except the correlation section, so they
show that the computation is right under the null hypothesis the test assumes. They are
not evidence about real, correlated expression data.

## Exact level and interval coverage (`level_exact.R`)

No simulation: for a pathway with exact tail probability q, P(p <= t | q) follows from the
binomial distribution of the stopping rule, and q is summed over the exact null
distribution of the statistic. 22 of 22 checks pass.

- P(p <= t) <= t at all 2,900 thresholds, for `target_hits` 10, 25, 50 and 100, caps of
  500, 20,000 and 100,000, a uniform q and three exact null distributions (untied, tied,
  `min_hits = 3`).
- The 95% intervals cover the exact p-value with probability at least 0.95 everywhere on
  the grid, for resolved and capped p-values.

One 20-gene set in 500 distinct ranks, `target_hits = 10`:

| t | 0.025 | 0.0295 | 0.03 | 0.035 | 0.05 | 0.1 |
|---|---:|---:|---:|---:|---:|---:|
| P(p <= t) | 0.024685 | 0.029151 | 0.029589 | 0.034577 | 0.049509 | 0.098399 |

## Level through the package (`level_package.R`)

60,000 runs of `ohg_enrichment()` per configuration, compared with the exact level above at
every threshold where at least 25 p-values are expected. No run failed. Runs without an
eligible leading edge count as p = 1.

| configuration | largest deviation, in standard errors | P(p <= 0.0505), run | exact | no leading edge |
|---|---:|---:|---:|---:|
| untied | 1.87 | 0.04892 | 0.05001 | 167 |
| tied | 1.85 | 0.04752 | 0.04836 | 309 |
| binding cap | 1.81 | 0.04892 | 0.05001 | 167 |

(The threshold shown is the one with the largest deviation.)

## False-discovery rate of the deployed rule (`fdr.R`)

2,000 families per cell, Benjamini-Hochberg at 0.05, `direction = "both"`, 500 genes,
`target_hits = 10`, `n_perm_max = 5000` unless the cap is meant to bind. 24 of 24 checks
pass, no run failed. "Unstable" (`decision_stable = FALSE`)
and "capped" are mean rows per family.

| signal | design | FDR | SE | power | unstable | capped |
|---|---|---:|---:|---:|---:|---:|
| none | 20 sets, both ends pooled | 0.0450 | 0.0046 | | 0.11 | 0.08 |
| none | 20 sets, collapsed | 0.0450 | 0.0046 | | 0.11 | 0.08 |
| none | 20 sets, tied, pooled | 0.0445 | 0.0046 | | 0.10 | 0.07 |
| none | 20 sets, tied, collapsed | 0.0445 | 0.0046 | | 0.10 | 0.07 |
| none | 20 nested sets, pooled | 0.0350 | 0.0041 | | 0.17 | 0.07 |
| none | 20 nested sets, tied, collapsed | 0.0335 | 0.0040 | | 0.17 | 0.07 |
| none | 200 nested sets, collapsed | 0.0175 | 0.0029 | | 0.43 | 0.81 |
| none | 20 sets, collapsed, cap 400 | 0.0075 | 0.0019 | | 0.35 | 1.00 |
| 1 set in 4 | 20 sets, pooled | 0.0391 | 0.0018 | 0.96 | 0.66 | 4.50 |
| 1 set in 4 | 20 sets, collapsed | 0.0390 | 0.0018 | 0.96 | 0.65 | 4.50 |
| 1 set in 4 | 20 sets, tied, collapsed | 0.0370 | 0.0018 | 0.95 | 0.68 | 4.42 |
| 1 set in 4 | 20 sets, collapsed, cap 1000 | 0.0364 | 0.0017 | 0.95 | 1.24 | 5.17 |

With one set in four carrying signal, the expected rate is 0.75 x 0.05 = 0.0375. The two
lowest rates come from caps too low for the smallest Benjamini-Hochberg threshold: a capped
p-value is then too coarse to be called. That costs power, not validity.

## Precision on a known p-value (`precision_small_case.R`)

Three genes at ranks 1, 3 and 6 of 20: exact p = 55/1140 = 0.0482, 400 seeds.

| `target_hits` | relative SD of the p-value | interval coverage |
|---:|---:|---:|
| 10 | 0.335 | 0.970 |
| 25 | 0.210 | 0.970 |
| 50 | 0.143 | 0.938 |
| 100 | 0.096 | 0.950 |

## Correlation within a pathway (`correlation_stress.R`)

A known limitation, not a pass or fail check. 20,000 rankings per row, one 20-gene pathway,
correlation only within the pathway, no shift in means, exact rejection region at 0.05.

| within-pathway correlation | rejection rate | standard error |
|---:|---:|---:|
| 0 | 5.08% | 0.16% |
| 0.05 | 8.15% | 0.19% |
| 0.10 | 10.80% | 0.22% |

## Injected errors (`selftest.R`)

4 of 4 checks pass: `level_package.R` and `fdr.R` exit with status 0 on a sound build and with
status 1 when one replicate is made to fail.
