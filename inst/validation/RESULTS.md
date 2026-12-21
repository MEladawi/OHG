# Results

Runs of the scripts in this directory (see [README.md](README.md)) on OHG 2.0.0, R 4.5.3,
Windows 11. Genes are exchangeable in all of them except the correlation section, so they
show that the computation is right under the null hypothesis the test assumes. They are
not evidence about real, correlated expression data.

## Exact p-values and their level (`level_exact.R`)

No simulation. 16 of 16 checks pass.

- The independent calculation used as the reference equals the enumeration of all 1,001 or
  2,002 placements in four small designs (untied and tied, `min_hits` 1 and 2, `L < N` and
  `L = N`).
- The package's p-value equals that reference at every attainable score of 500-gene lists; the
  largest relative difference is 2e-15.
- P(p <= t) <= t at every attainable p-value, which covers every t.

| design (500 genes) | attainable scores | largest attainable p-value up to 0.05 |
|---|---:|---:|
| untied, 20-gene set, top 125 | 2,311 | 0.0497 |
| tied, 20-gene set, top 125 | 298 | 0.0486 |
| untied, 5-gene set, top 125, `min_hits = 3` | 616 | 0.0497 |
| tied, 5-gene set, top 125, `min_hits = 3` | 92 | 0.0435 |
| untied, 20-gene set, whole list | 8,927 | 0.0500 |
| tied, 400-gene set, top 60 | 233 | 0.0485 |

The last column is also the exact probability of a p-value of at most 0.05. It stays a little
below 0.05 because the statistic is discrete, more so with ties.

## Level through the package (`level_package.R`)

60,000 runs of `ohg_enrichment()` per configuration, one 20-gene set in 500 genes, compared with
the exact level at every threshold where at least 25 p-values are expected. 6 of 6 checks
pass, no run failed. Runs without an eligible leading edge count as p = 1.

| configuration | largest deviation, in standard errors | P(p <= 0.0505), run | exact | no leading edge |
|---|---:|---:|---:|---:|
| untied | 2.31 | 0.04922 | 0.05002 | 167 |
| tied | 1.72 | 0.04795 | 0.04859 | 309 |
| tied, `min_hits = 3` | 1.40 | 0.04552 | 0.04608 | 7,923 |

## False-discovery rate of the deployed rule (`fdr.R`)

2,000 families per cell, Benjamini-Hochberg at 0.05, `direction = "both"`, 500 genes. 20 of 20
checks pass, no run failed.

| signal | design | FDR | SE | power |
|---|---|---:|---:|---:|
| none | 20 sets, both ends pooled | 0.0485 | 0.0048 | |
| none | 20 sets, collapsed | 0.0485 | 0.0048 | |
| none | 20 sets, tied, pooled | 0.0475 | 0.0048 | |
| none | 20 sets, tied, collapsed | 0.0475 | 0.0048 | |
| none | 20 nested sets, pooled | 0.0380 | 0.0043 | |
| none | 20 nested sets, tied, collapsed | 0.0345 | 0.0041 | |
| none | 200 nested sets, collapsed | 0.0395 | 0.0044 | |
| 1 set in 4 | 20 sets, pooled | 0.0400 | 0.0018 | 0.96 |
| 1 set in 4 | 20 sets, collapsed | 0.0400 | 0.0018 | 0.96 |
| 1 set in 4 | 20 sets, tied, collapsed | 0.0351 | 0.0017 | 0.95 |

With one set in four carrying signal, the expected rate is 0.75 x 0.05 = 0.0375.

## Exact against permutation (`exact_vs_adaptive.R`)

The contrast of the README: 19,484 ranked genes without ties, 3,428 GO:BP sets (MSigDB
2026.2.Hs), both ends, collapsed, Benjamini-Hochberg at 0.05, 8 workers. The permutation
engine is the last development build of 2.0.0 that had it (tag `adaptive-engine`), at its
defaults: `target_hits = 50`, at most 137,120 shuffles per set size and end. Its seed-1 run ran
alone, the others two at a time, so the time of seed 1 is the one to compare.

| | time (s) | significant | shared with exact | of these capped | open to shuffling error | smallest `p_adjust` | exact p inside the 95% interval |
|---|---:|---:|---:|---:|---:|---:|---:|
| exact | 19 | 45 | | none | none | 0.0037 | |
| permutation, seed 1 | 115 | 47 | 45 | 47 | 15 | 0.0167 | 93.9% (SE 1.8) |
| seed 1000001 | 168 | 47 | 45 | 47 | 11 | 0.0167 | 96.8% (SE 0.7) |
| seed 2000001 | 168 | 45 | 44 | 45 | 14 | 0.0125 | 96.5% (SE 0.5) |
| seed 3000001 | 174 | 44 | 44 | 44 | 14 | 0.0125 | 96.8% (SE 0.6) |
| seed 4000001 | 171 | 45 | 45 | 45 | 11 | 0.0125 | 96.8% (SE 0.6) |

"Capped" and "open to shuffling error" count significant pathways. Standard errors are taken
over set sizes, because pathways of one size share their shuffles. The exact run takes 6 s
without a weight; on one worker it takes 66 s, and 16 s without a weight.

Over the five seeds 43 pathways are significant every time and 48 at least once:

| pathway | seeds that call it | `p_adjust`, permutation | exact `p_adjust` |
|---|---:|---:|---:|
| cellular response to oxidative stress | 4 | 0.0442-0.0533 | 0.0447 |
| negative regulation of cell cycle process | 4 | 0.0387-0.0532 | 0.0447 |
| DNA-templated DNA replication | 3 | 0.0478-0.0547 | 0.0510 |
| DNA recombination | 1 | 0.0488-0.0631 | 0.0546 |
| lymphocyte migration | 1 | 0.0489-0.0609 | 0.0546 |

`NLES` is byte-identical in both engines (seed 1).

**Direct sampling.** 16,000 random placements per set size from another random generator,
compared with the exact p-value of 6,793 tails; z is the difference in binomial standard
errors. Tails of one set size share their placements (up to 306 of them), so the columns over
all tails vary between streams. One tail per set size gives 352 independent values, whose
z should have SD 1 and 5% beyond 1.96.

| stream | all tails: mean z (SE) | beyond 1.96 | one per size: mean z | SD | beyond 1.96 | KS p |
|---:|---:|---:|---:|---:|---:|---:|
| 7919 | 0.119 (0.101) | 9.4% | 0.079 | 1.085 | 7.7% | 0.22 |
| 104729 | 0.035 (0.076) | 4.9% | -0.026 | 1.020 | 5.4% | 0.33 |
| 15485 | -0.073 (0.083) | 5.3% | -0.030 | 1.032 | 6.2% | 0.43 |

**Extreme and dense cases.** With all m genes at the top of 20,000, p must be 1 / choose(20000, m);
for m = 115 that is 9.8e-307 and the result agrees to 13 digits. A 30,000-gene set in 60,000
genes with a limit of 15,000 ranks takes 6.6 s for four scores and 58 MB.

This is one dataset. The agreement shows that both engines compute the same probability; it
does not show that the calls are biologically right.

## Correlation within a pathway (`correlation_stress.R`)

A known limitation, not a pass or fail check. 20,000 rankings per row, one 20-gene pathway,
correlation only within the pathway, no shift in means, exact rejection region at 0.05.

| within-pathway correlation | rejection rate | standard error |
|---:|---:|---:|
| 0 | 5.08% | 0.16% |
| 0.05 | 8.15% | 0.19% |
| 0.10 | 10.80% | 0.22% |

## Injected errors (`selftest.R`)

6 of 6 checks pass: `level_package.R` and `fdr.R` exit with status 0 on a sound build and with
status 1 when one replicate is made to fail; `case_study.R` reports a run without discoveries
and an empty one.
