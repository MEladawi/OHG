# Results

Runs of the scripts in this directory (see [README.md](README.md)) on OHG 2.0.0, R 4.5.3,
Windows 11. Genes are exchangeable in all of them except the sections on correlation and on
duplicated features, so they
show that the computation is right under the null hypothesis the test assumes. They are
not evidence about real, correlated expression data.

## Exact p-values and their level (`level_exact.R`)

No simulation. 20 of 20 checks pass.

- The independent calculation used as the reference equals the enumeration of all 1,001 or
  2,002 placements in four small designs (untied and tied, `min_hits` 1 and 2, `L < N` and
  `L = N`).
- The package's p-value equals that reference at every threshold of 500-gene lists; the largest
  relative difference is 2e-15. The thresholds are the hypergeometric tails of every hit count at
  every possible cutoff. Not all of them are the score of some placement: another cutoff may
  always score better, or the tail belongs to fewer hits than `min_hits`. The attained scores are
  counted apart, and in the small designs they are exactly those of the enumeration.
- P(p <= t) <= t at every threshold, which covers every t.

| design (500 genes) | thresholds checked | attained by a placement | largest attainable p-value up to 0.05 |
|---|---:|---:|---:|
| untied, 20-gene set, top 125 | 2,311 | 2,311 | 0.0497 |
| tied, 20-gene set, top 125 | 298 | 298 | 0.0486 |
| untied, 5-gene set, top 125, `min_hits = 3` | 616 | 367 | 0.0497 |
| tied, 5-gene set, top 125, `min_hits = 3` | 92 | 53 | 0.0435 |
| untied, 20-gene set, whole list | 8,927 | 8,927 | 0.0500 |
| tied, 400-gene set, top 60 | 233 | 233 | 0.0485 |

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

2,000 families per cell, Benjamini-Hochberg at 0.05, `direction = "both"`, 500 genes. 23 of 23
checks pass (the level of all ten cells, no failed replicate, power in the three mixed
cells), no run failed.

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

A planted set draws 40% of its genes from the 60 top or bottom ranks and the rest at random,
so the random part can add further hits at that end. With one set in four carrying signal,
BH under independence would give 0.75 x 0.05 = 0.0375; overlap and the two ends of one set
make that a reference, not an exact target. A planted set
called at the wrong end is a true pathway with a false direction. That happened 6, 1 and 1 times in
the three rows, and counting those calls as false gives 0.0405, 0.0401 and 0.0352.

## Exact against permutation (`exact_vs_adaptive.R`)

The contrast of the README: 19,484 ranked genes without ties (one feature per gene, the one
with the highest average expression, then the smallest feature id; no averages were equal), 3,428 GO:BP sets (MSigDB 2026.2.Hs), both ends,
collapsed, Benjamini-Hochberg at 0.05, 8 workers. The permutation
engine is the last development build of 2.0.0 that had it (tag `adaptive-engine`), at its
defaults: `target_hits = 50`, at most 137,120 shuffles per set size and end. The runs ran one
after another.

| | time (s) | significant | shared with exact | of these capped | open to shuffling error | smallest `p_adjust` | exact p inside the 95% interval |
|---|---:|---:|---:|---:|---:|---:|---:|
| exact | 8 | 46 | | none | none | 0.0037 | |
| permutation, seed 1 | 116 | 47 | 46 | 47 | 15 | 0.0167 | 93.9% (SE 1.8) |
| seed 1000001 | 123 | 48 | 46 | 48 | 12 | 0.0167 | 96.8% (SE 0.7) |
| seed 2000001 | 125 | 45 | 45 | 45 | 14 | 0.0125 | 96.4% (SE 0.5) |
| seed 3000001 | 124 | 44 | 44 | 44 | 14 | 0.0125 | 96.7% (SE 0.6) |
| seed 4000001 | 126 | 45 | 45 | 45 | 11 | 0.0125 | 96.8% (SE 0.6) |

"Capped" and "open to shuffling error" count significant pathways. Standard errors are taken
over set sizes, because pathways of one size share their shuffles. The exact run takes 3 s
without a weight; on one worker it takes 34 s, and 9 s without a weight.

Over the five seeds 43 pathways are significant every time and 49 at least once:

| pathway | seeds that call it | `p_adjust`, permutation | exact `p_adjust` |
|---|---:|---:|---:|
| cellular response to oxidative stress | 4 | 0.0442-0.0522 | 0.0439 |
| negative regulation of cell cycle process | 4 | 0.0385-0.0532 | 0.0439 |
| DNA-templated DNA replication | 3 | 0.0478-0.0536 | 0.0499 |
| DNA recombination | 1 | 0.0476-0.0631 | 0.0536 |
| lymphocyte migration | 1 | 0.0489-0.0584 | 0.0536 |
| regulation of glial cell proliferation | 1 | 0.0500-0.0585 | 0.0536 |

`E_obs` and `NLES_status` are the same in both engines. They draw the random sets of `NLES` from
different streams, so `E_null` agrees up to sampling error: within 5.6% for every pathway, with a
median ratio of 1.001 (seed 1).

**Direct sampling.** 16,000 random placements per set size from another random generator,
compared with the exact p-value of 6,793 tails; z is the difference in binomial standard
errors. Tails of one set size share their placements (up to 306 of them), so the columns over
all tails vary between streams. One tail per set size gives 352 independent values, whose
z should have SD 1 and 5% beyond 1.96.

| stream | all tails: mean z (SE) | beyond 1.96 | one per size: mean z | SD | beyond 1.96 | KS p |
|---:|---:|---:|---:|---:|---:|---:|
| 7919 | 0.118 (0.100) | 9.3% | 0.069 | 1.086 | 8.0% | 0.38 |
| 104729 | 0.037 (0.076) | 4.8% | -0.019 | 1.026 | 6.0% | 0.52 |
| 15485 | -0.071 (0.083) | 5.3% | -0.021 | 1.034 | 6.8% | 0.95 |

**Extreme and dense cases.** With all m genes at the top of 20,000, p must be 1 / choose(20000, m);
for m = 115 that is 9.8e-307 and the result agrees to 13 digits. A 30,000-gene set in 60,000
genes with a limit of 15,000 ranks takes 6.6 s for four scores and 58 MB.

This is one dataset. The agreement shows that both engines compute the same probability; it
does not show that the calls are biologically right.

## Correlation within a pathway (`correlation_stress.R`, `correlation_family.R`)

A known limitation, not a pass or fail check (apart from the rows without correlation).
20,000 rankings per row, 500 genes, `L = 125`, correlation only within a pathway, no shift
in means, rejection at 0.05.

One 20-gene pathway. "One end" is the upper end alone with its exact rejection region (exact
size 0.0497); "both ends" is the rule of the quick start, both ends collapsed. Both columns
come from the same rankings.

| within-pathway correlation | one end | SE | both ends, collapsed | SE |
|---:|---:|---:|---:|---:|
| 0 | 5.08% | 0.16% | 5.04% | 0.15% |
| 0.05 | 8.15% | 0.19% | 10.12% | 0.21% |
| 0.10 | 10.80% | 0.22% | 15.02% | 0.25% |

A family of 20 disjoint 20-gene pathways and 100 independent background genes, each pathway
with a correlated component of its own, both ends collapsed. With no shift in means every
discovery is false for the question whether a pathway is differentially expressed, so the
rate of families with at least one discovery is the false-discovery rate for that question.
`ohg_enrichment()` gives the same p-values and decisions as the script on the first 20
families of every row.

| within-pathway correlation | per pathway | any BH discovery | SE | any BY discovery | SE |
|---:|---:|---:|---:|---:|---:|
| 0 | 4.97% | 5.17% | 0.16% | 1.40% | 0.08% |
| 0.05 | 10.34% | 27.90% | 0.32% | 12.92% | 0.24% |
| 0.10 | 15.52% | 57.46% | 0.35% | 36.09% | 0.34% |

BY covers dependence between valid p-values; it does not restore validity when genes are
not exchangeable. These are stress scenarios: none of these rates estimates the error rate
among the calls of the case study.

## Several features per gene (`duplicate_stress.R`)

Why duplicated gene ids are an error. 20,000 rankings per row, one 20-gene pathway in 500
genes, independent standard normal measurements and no signal. Background genes have one
measurement; each pathway gene has the number in the first column, and the one with the
largest |z| is kept. Both ends, collapsed, `L = 125`, rejection at 0.05. The first row is
checked against the level; the others are reported.

| measurements per pathway gene | rejection rate | standard error |
|---:|---:|---:|
| 1 | 5.00% | 0.15% |
| 2 | 42.48% | 0.35% |
| 3 | 80.84% | 0.28% |

The design is extreme on purpose: only the pathway genes have extra features. It shows the
mechanism, not the size of the bias in a real table. Keeping the first row of a table sorted
by p-value is the same rule as keeping the largest |z|.

## Injected errors (`selftest.R`)

14 of 14 checks pass: `level_package.R` and `fdr.R` exit with status 0 on a sound build and with
status 1 when one replicate is made to fail, and `fdr.R` exits with status 1 when every call is
dropped; `case_study.R` reports a run with a discovery, one
without any and an empty one, and does not leave the figure of an earlier run behind. The
feature collapse of `case_inputs.R` keeps the same rows when the table is reversed and stops
on a missing or text average expression and on a missing feature id, and inputs reused
with `--from` report the collapse rule they were built with.
