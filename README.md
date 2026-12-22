# OHG: Ordered Hypergeometric Pathway Enrichment

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.20628295-1682D4?logo=zenodo)](https://doi.org/10.5281/zenodo.20628295)

OHG takes a ranked gene list from a differential-expression analysis and finds which pathways are concentrated among your top genes. For each pathway it tells you how unusual that concentration is relative to random gene sets of the same size, which genes form the leading edge that drives it, and how strongly those genes are differentially expressed — without asking you to choose a significance cutoff first.

It is built to sit alongside GSEA and over-representation analysis, not to replace them: the three ask different questions of the same ranked list. Where they agree on the same data, that is supporting evidence rather than independent replication; where they differ, you learn something about the shape of the signal.

**Read this before you trust a p-value.** OHG is a tool for exploration: it orders pathways and generates hypotheses. It is a *competitive* test under a gene-label null: it asks whether a pathway's genes sit higher in your ranking than random gene sets of the same size, with genes as the sampling unit, not samples. That treats genes as exchangeable. The p-value is computed exactly under that assumption, but exact arithmetic does not repair the assumption: genes in one pathway are usually co-regulated, and then the p-values are too small.

In simulations with no true signal and the rule of the quick start (both ends tested, collapsed to one p-value per pathway), a test of one 20-gene pathway at the 5% level rejected 5.0% of the time with uncorrelated genes, 10.1% with a within-pathway correlation of 0.05, and 15.0% with 0.10 (the upper end alone: 5.1%, 8.2% and 10.8%). In a family of 20 such pathways, Benjamini-Hochberg at 5% made at least one discovery in 5.2%, 27.9% and 57.5% of the families, and Benjamini-Yekutieli in 1.4%, 12.9% and 36.1%; with no signal, every one of those discoveries is false. These are stress scenarios: they do not estimate the false-discovery rate of the case study below, or of your data ([inst/validation](inst/validation/RESULTS.md)). The limitation is shared by all methods that treat genes as exchangeable, including preranked GSEA (Wu and Smyth, 2012).

For confirmatory inference, fix the hypotheses, the gene-set family and the settings in advance and use a method that works from the samples and models the correlation, such as CAMERA (Wu and Smyth, 2012) or ROAST (Wu et al., 2010), or test the shortlist in an independent cohort. Agreement with another method on the same ranking is a sensitivity check, not a confirmation.

The same assumption breaks when a gene measured by several features (probes, transcripts) keeps its strongest one: it gets more chances at an extreme rank. In a simulation with no true signal, where only the pathway's genes had extra features, the test rejected 5.0% of the time with one feature per gene, 42.5% with two and 80.8% with three. Keeping the first row of a table sorted by p-value is the same rule. OHG therefore refuses duplicated gene IDs: collapse your table to one prespecified result per gene before ranking, with a gene-level test or a rule that does not look at the statistic, such as the feature with the highest average expression.

---

# Quick start

## Install

```r
# install.packages("remotes")
remotes::install_github("MEladawi/OHG")
```

Optional extras, installed only if you need them: `ashr` (for `ohg_shrink_lfc()` fold-change shrinkage) and `ggplot2` (for `plot_ohg_leading_edge()`). Parallel runs need nothing extra. The examples on this page use `dplyr` and `purrr` for readability; OHG itself does not need them.

## Run

Start from a differential-expression table — a gene identifier, a log fold change, and a p-value per gene.

```r
library(OHG)
library(dplyr)

# 1. Build the ranking metric: signed significance. OHG sorts by it for you.
#    Check the p-values first: OHG never sees them, and a placeholder such as -1 or a
#    percentage would become a wrong rank without an error.
#    One row per gene: collapse genes with several features before this step (see above).
#    pmax() keeps p-values that underflowed to 0 finite.
de <- de |>
  filter(!is.na(log2FC), !is.na(pvalue))
stopifnot(all(between(de$pvalue, 0, 1)), !anyDuplicated(de$gene))

de <- de |>
  mutate(
    rank_stat = sign(log2FC) * -log10(pmax(pvalue, .Machine$double.xmin)),
    clean_lfc = ohg_winsorize(log2FC)   # or ohg_shrink_lfc(log2FC, se) with a standard error
  )

# 2. Run OHG.
res <- ohg_enrichment(
  ranked_genes = de$gene,
  gene_sets    = "hallmark.gmt",        # a named list, a .gmt file, or a GeneSetCollection
  rank_stat    = de$rank_stat,          # orders the genes; its sign sets up- vs down-regulated
  weight       = abs(de$clean_lfc),     # the effect size behind the NLES column
  direction    = "both",                # test the up- and the down-regulated end
  collapse_both = TRUE,                 # one row per pathway: its stronger end, corrected for looking twice
  seed         = 1
)

# 3. Shortlist: gate on significance and order by it (direction says which end).
#    NLES says how strongly the leading-edge genes moved. It falls with cutoff depth,
#    so read it next to overlap and cutoff_rank rather than sorting by it. If a call on
#    3 genes is of no use to you, set min_hits = 4 or 5 before the run, not after.
res |>
  filter(p_adjust <= 0.05) |>
  arrange(p_value) |>
  select(pathway, direction, p_adjust, overlap, cutoff_rank, NLES, E_obs, set_size)
```

## Read the result

OHG turns a ranked list into ranked pathways through one pass:

```
ranked genes ──▶ scan every cutoff ──▶ optimal cutoff ──▶ leading-edge genes
                                                              │
                            exact p-value of the scan ◀───────┘
                                          │
                                          ▼
                                 p_adjust (FDR) + NLES (effect size)
```

One row per pathway, most enriched first (without `collapse_both = TRUE` a signed ranking gives up to two, one for each end). Three questions, three separate groups of columns:

| Question | Columns |
|---|---|
| **Is it enriched near the top?** | `p_adjust` (FDR-corrected), `p_value` |
| **Where does the signal sit, and which genes carry it?** | `cutoff_rank` (where the leading edge ends), `leading_edge_fraction` (share of the pathway inside it), `hits` (its genes, a list column) |
| **How strongly are those genes regulated, and in which direction?** | `NLES` (effect size in multiples of a typical random leading edge, 1 = typical), `E_obs` (the magnitude itself), `NLES_signed` (with the sign of the direction), `direction` |

A pathway can be highly significant on a modest effect or modestly significant on a large one, and a single combined number couldn't tell you which. The groups are separate, not independent: pathways whose leading edge reaches deep into the list tend to have a low `NLES` (see *The effect-size column*).

## Sensible defaults

- **One row per gene**, chosen without looking at the statistic (see the top of this page); a duplicated ID is an error.
- **Rank genes** by `sign(log2FC) × −log10(p)`, or by any signed gene-level statistic you already have (a moderated-*t* or Wald *z* from limma/DESeq2 works directly).
- **Use the absolute log fold change** as the effect weight, regularized first — `ohg_shrink_lfc(log2FC, se)` when you have a standard error, otherwise `ohg_winsorize(log2FC)` — so noisy low-count genes don't dominate.
- **Pathways** can be a named list, a `.gmt` file (MSigDB, Enrichr, g:Profiler), or a `GSEABase::GeneSetCollection`.
- **No calls on a handful of genes:** set `min_hits` to `4` or `5` before the run if a call resting on 3 genes is of no use to you (default `1`).
- **Sharper or broader leading edges:** lower or raise `max_cutoff_frac` (default `0.25`). Fix this value and `min_hits` before you look at any result; trying several and keeping the best one is not covered by the p-value.
- **Run in parallel:** just set `n_cores > 1` — OHG starts the processes and stops them itself.

The other functions are `read_gmt()`, `ohg_shrink_lfc()`, `ohg_winsorize()` and `plot_ohg_leading_edge()`. See the help pages (e.g. `?ohg_enrichment`) for the full reference.

---

# A real comparison: what OHG adds alongside GSEA

This is one contrast, shown to illustrate how the two methods behave. It is not a benchmark, and there is no known truth to score them against. We ran OHG 2.0.0 with its default cutoff limits (`max_cutoff_frac = 0.25`, `min_hits = 1`), `min_set_size = 15`, `n_perm = 2000` and `seed = 1`, and preranked GSEA (fgsea 1.36.2) on the same ranked list from a postmortem cortical case–control contrast: 19,484 genes (18 genes measured by several features kept the one with the highest average expression, a rule fixed before the run that never looks at the contrast; no two of their features had equal averages) and 3,428 GO:BP gene sets of 15–500 genes (MSigDB 2026.2.Hs). OHG tested both ends together (`direction = "both"`, `collapse_both = TRUE`) and took 8 seconds on 8 cores.

| At FDR ≤ 0.05 | Pathways |
|---|---:|
| Significant by OHG | 46 |
| Significant by GSEA | 40 |
| Both, always in the same direction | 22 |
| OHG only | 24 |
| GSEA only | 18 |

<p align="center"><img src="man/figures/ohg_vs_gsea_overlap.png" alt="Significant GO:BP terms (FDR of at most 0.05) by method: 24 OHG only, 22 both, 18 GSEA only" width="480"></p>

The counts are specific to these settings. fgsea estimates its p-values by sampling: with five seeds it called 35 to 50 pathways, 30 of them every time, and shared 22 to 24 with OHG. The table and the figures show the first seed. The OHG calls do not depend on a seed, but they do depend on how deep the cutoff may go (see the last point below).

**What both methods find.** Most of the 22 shared pathways belong to three programs: cell division and genome maintenance, lower in cases (mitotic nuclear division, chromosome segregation, DNA replication, double-strand break repair); immune response, lower in cases (antimicrobial humoral response, lymphocyte and cell chemotaxis); and synaptic function, higher in cases (regulation of membrane potential, regulation of trans-synaptic signaling). Both methods read the same ranking, so this agreement shows that the result does not hinge on one statistic. It is not independent replication. In postmortem cortex such programs can also track cell-type composition, which is worth checking before interpretation.

**Where they differ, most differences are near the line.** Of the 24 OHG-only pathways, 15 have a GSEA FDR of at most 0.10; of the 18 GSEA-only pathways, 7 have an OHG FDR of at most 0.10, and 15 of at most 0.20. A pathway called by one method is usually a near miss for the other. Some examples:

| Pathway | Direction | OHG `p_adjust` | GSEA `padj` | Called by |
|---|---|---:|---:|---|
| response to tumor necrosis factor | down | 0.024 | 0.19 | OHG |
| GABA transport | up | 0.014 | 0.068 | OHG |
| regulation of synaptic plasticity | up | 0.024 | 0.14 | OHG |
| response to chemokine | down | 0.024 | 0.11 | OHG |
| amine transport | up | 0.076 | 0.0084 | GSEA |
| neurotransmitter transport | up | 0.11 | 0.031 | GSEA |
| regulation of nuclear division | down | 0.21 | 0.035 | GSEA |
| cell killing | down | 0.52 | 0.025 | GSEA |

<p align="center"><img src="man/figures/ohg_vs_gsea_scatter.png" alt="Two panels comparing OHG and GSEA across 3,428 co-tested GO:BP terms, colored by agreement: −log10 of the p-values, and −log10 of the adjusted p-values, Spearman rho 0.75" width="760"></p>

The rows of points in the right panel are not a loss of resolution in either test. The Benjamini-Hochberg correction gives neighboring ranks the same adjusted value wherever the p-values grow more slowly than their ranks: the 46 OHG calls have 46 different p-values and 18 different adjusted ones, the 40 GSEA calls 40 and 24. The left panel shows the p-values themselves. To order pathways with the same `p_adjust`, use `p_value`.

**What the OHG columns add.**

- *Which genes, and how deep.* Double-strand break repair is called because 66 of its 298 genes lie in the top 2,173. `hits` lists them.
- *How strongly they move.* Double-strand break repair has `NLES = 0.67`: many genes, modest changes. Antimicrobial humoral response has the same `p_adjust` (0.0037) and `NLES = 3.5`: fewer genes, large changes. The p-value alone does not separate the two. `NLES` is descriptive and goes with depth: 27 of the 46 calls have `NLES < 1`, and its rank correlation with `cutoff_rank` among them is −0.63.
- *Calls that rest on very few genes.* The two OHG-only pathways that GSEA does not support at all (FDR 0.67 and 0.74: retrograde transport from endosome to Golgi, and cytosolic transport) are called on the same 3 genes within the top 7. `overlap` and `cutoff_rank` show it at once. If you do not want such calls, set `min_hits` before the run: `4` or `5` excludes a 3-gene cutoff, `3` does not. The pathway can still be called on a deeper cutoff.
- *A limit you have to choose in advance.* The default lets the cutoff go down to the top quarter of the list. With `max_cutoff_frac = 0.10` this contrast gives 12 calls, with `0.25` it gives 46, and with `0.50` it gives 54; each longer list contains the shorter one. Every one of these runs is valid by itself, and none of them is the right one: the limit says how deep a signal may reach and still interest you. Decide it before you see results, and report it.

<p align="center"><img src="man/figures/ohg_vs_gsea_top10.png" alt="Top 10 GO:BP terms per direction for OHG and GSEA, ranked by FDR, then p-value" width="720"></p>

**In practice, run both.** Start from the pathways that both call in the same direction. Treat a pathway called by only one as a lead, and look at why: its leading edge, its `NLES`, and its FDR in the other method.

The [script](inst/validation/case_study.R) is in the repository. The expression data and the full list of terms are not distributed.

---

# Method and rationale

The rest of this document explains how OHG works and the reasoning behind each design choice.

## The problem with the usual approaches

When you have a differential-expression result, the two standard ways to ask "which pathways are involved" both throw away information you paid for.

Over-representation analysis (ORA — Enrichr, DAVID, g:Profiler) first splits your genes into a significant set and the rest, using a cutoff such as FDR < 0.05. Two costs follow. The cutoff is arbitrary — FDR < 0.05 versus < 0.10, with or without a fold-change filter, gives you a different gene list and different enriched pathways. And inside the significant set the ranking is gone: a gene that barely cleared the cutoff counts the same as your strongest hit, and everything below the cutoff counts for nothing.

GSEA keeps the ranking and is the right tool for many questions: its enrichment score is a running statistic that weights genes by the magnitude of the ranking metric (controlled by the fgsea exponent, default = 1), making it particularly sensitive to coordinated shifts distributed across a pathway. OHG asks a different question. It uses the ranking metric only to order genes and then tests whether pathway members are unusually concentrated within the top prefix of the ranked list. GSEA combines rank position and magnitude within one statistic; OHG reports significance (FDR) and leading-edge effect size (`NLES`) separately.

OHG keeps the ranking and removes the cutoff. It walks down your ranked list, tries every possible cutoff, scores each one with a hypergeometric test, and keeps the most enriched. The genes above that cutoff are the **leading edge** — the part of the pathway actually driving the signal. This is the minimum-hypergeometric (mHG) idea (Eden et al., 2007, 2009). Because it searched many cutoffs and kept the best, that raw score is not yet a p-value; OHG then calibrates it (below) so the result is honest and comparable across pathways.

## Where OHG sits among ORA, GSEA, and itself

| Method | What it asks of your ranked list | Uses the ranking | Uses effect magnitude |
|---|---|---|---|
| ORA | Is the pathway over-represented in the set I cut out? | No | No |
| GSEA | Do the pathway's genes drift to one end, weighted by how much they moved? | Yes | Yes, inside the score |
| OHG | Are the pathway's genes packed near the top, and where exactly? | Yes | No in the test; reported separately as `NLES` |

Because the three test different questions, a pathway called by all of them is robust to how you analyze the data, and a pathway called by only one tells you which assumption it depends on.

## How OHG compares to other ordered-hypergeometric tools

The mHG idea is not new, and several tools implement it. They differ in what surrounds the statistic.

| Tool | Interface | p-value of the scan | Cutoff restriction | Strength measure it reports | Direction | Gene sets |
|---|---|---|:--:|---|---|---|
| GOrilla (Eden et al., 2009) | Web | Exact | — | Fold enrichment at the cutoff | One end per run | All GO terms |
| `mHG` (CRAN) | R | Exact | — | — | One end per run | One list per call |
| `xlmhg` (Wagner, 2015) | Python | Exact | ✓ (`X`, `L`) | Fold enrichment, E-score | One end per run | One list per call |
| ActivePathways (CRAN) | R | Minimum over the scan, then a family correction (Holm by default) | — | — | Directional *integration* of several datasets | GMT |
| OHG | R | Exact, with tied genes as blocks | ✓ | `NLES`, from a separate magnitude such as `\|log2FC\|` | Both ends of one ranking, corrected together | List, GMT or `GeneSetCollection` |

GOrilla, `mHG`, and `xlmhg` compute the statistic and an exact p-value. `mHG` and `xlmhg` test one gene set per call, so looping over a pathway collection and correcting for it is left to you; `xlmhg` is Python. GOrilla does return a table over all GO terms, but it is a web tool limited to Gene Ontology. All three test one end of the ranking per run. The fold enrichment (GOrilla, `xlmhg`) and E-score (`xlmhg`) they report say how *concentrated* the hits are; `NLES` says something else, how large a second, user-supplied quantity is for the leading-edge genes.

ActivePathways is the closest R workhorse and brought the ordered hypergeometric to multi-omics integration: it takes the minimum hypergeometric p-value observed during the scan, together with the corresponding cutoff, and then corrects across pathways. Its directional option combines datasets whose effects should agree or disagree in sign, which is a different task from testing the two ends of one ranked list.

OHG extends this framework by calibrating that scan statistic per pathway exactly, as GOrilla, `mHG` and `xlmhg` do (a scan statistic — the minimum over many cutoffs — needs calibration before it behaves like a p-value that FDR correction can trust; see *Why OHG calibrates*). What differs is around the p-value: tied genes are one block in the statistic and in its null distribution, both ends of the ranking enter one multiple-testing correction, a separate effect-size axis (`NLES`) sits beside the significance, and it all runs in one R pipeline that reads the gene-set formats you already use. The statistic itself is owed to Eden et al. (2007, 2009) and the `X`/`L` cutoff idea to Wagner (2015).

## Why OHG calibrates instead of reporting the best score

The score OHG finds is the most enriched point out of every cutoff it tried, so it always looks impressive — even for a pathway with no real signal, because it is the best of many overlapping tries. Taking that best-of-many score and calling it a p-value makes every pathway look more significant than it is, and your results fill with enrichments that aren't there. A downstream FDR correction does not rescue this: BH assumes each p-value going in is already honest, and feeding it inflated scores lets false pathways through at a rate well above the FDR you asked for. (This is exactly what happens when a lowest-of-the-search score is reported directly.)

OHG reports instead the probability that a random gene set of the same size, put through the identical cutoff search, scores at least as well as your pathway did. Because the reference is the *same* procedure, that number is valid and BH-correctable. The check that it works: on randomly ordered lists the chance of a p-value at or below *t* never exceeds *t*, computed at every attainable value ([validation results](inst/validation/RESULTS.md)). Exchangeable genes are the assumption there, too.

**How it is computed.** No shuffling is involved. For the score of a pathway, OHG finds for each possible number of hits the deepest cutoff at which that many hits would score at least as well. It then walks down the ranks once, following the probability of every hit count of a random set, and adds up the probability of reaching one of those cutoffs. This is the dynamic-programming idea of Eden et al. (2007) with the `X`/`L` restriction of Wagner (2015). OHG's test treats tied genes as one block, and that enters in one place: a cutoff inside a block moves back to the end of the previous block. The calculation only adds and multiplies non-negative numbers, so it keeps its precision down to the smallest value a double holds in full, about 2.2e-308. A pathway beyond that is reported at that value; `neg_log10_mHG` still orders such pathways.

So `p_value` has no simulation error: it does not depend on `seed` or `n_perm`, and two runs always agree. Random sets are drawn for `NLES` only.

## Study: why the p-values are exact

Development versions of OHG 2.0.0, and version 1.0.0, estimated this same probability by shuffling, with an adaptive scheme (Besag and Clifford, 1991) that spent more shuffles on the promising pathways. Before the release we compared that engine, at its defaults, with the exact calculation on the contrast above (19,484 genes, 3,428 gene sets, both ends, 8 cores). The shuffling engine was run with five seeds.

| | Shuffling (adaptive) | Exact |
|---|---:|---:|
| Time | 116 to 126 s | 8 s |
| Significant pathways (FDR ≤ 0.05) | 44 to 48, depending on the seed | 46 |
| Called with every seed / with any seed | 43 / 49 | 46 / 46 |
| Smallest `p_adjust` | 0.0125 to 0.017, set by the cap on shuffles | 0.0037 |
| Significant pathways whose p-value was limited by the cap | all | none |
| Significant calls flagged as open to shuffling error | 11 to 15 | none |

**Both give the same answer.** The exact p-value lies inside the 95% interval of the shuffling engine for 94% to 97% of the pathways, whichever the seed. The shuffling engine was valid; it was imprecise where it mattered most.

**The calls that changed were all near the line.** Six pathways were called with some seeds and not with others:

| Pathway | Seeds that called it (of 5) | FDR by shuffling | Exact FDR |
|---|---:|---:|---:|
| cellular response to oxidative stress | 4 | 0.044 to 0.052 | 0.0439 |
| negative regulation of cell cycle process | 4 | 0.039 to 0.053 | 0.0439 |
| DNA-templated DNA replication | 3 | 0.048 to 0.054 | 0.0499 |
| DNA recombination | 1 | 0.048 to 0.063 | 0.0536 |
| lymphocyte migration | 1 | 0.049 to 0.058 | 0.0536 |
| regulation of glial cell proliferation | 1 | 0.050 to 0.059 | 0.0536 |

Against the run with seed 1, the exact calculation drops one of 47 calls (DNA recombination) and adds none.

**What decided it.** The exact calculation is faster, has no seed, no cap and no precision settings to explain, and agrees with complete enumeration of small lists to about 15 digits. The one argument for shuffling had been tied genes, and the block rule above settles it. What it does not change is the assumption of exchangeable genes: an exact p-value is as optimistic for co-regulated pathways as a shuffled one.

The [comparison script](inst/validation/exact_vs_adaptive.R) and its [results](inst/validation/RESULTS.md) are in the repository. The code of the shuffling engine is kept under the git tag [`adaptive-engine`](https://github.com/MEladawi/OHG/tree/adaptive-engine).

## Why the cutoff is restricted to the top of the list

Left to roam, the "most enriched cutoff" can land three-quarters of the way down your ranked list — technically the best hypergeometric point for a pathway whose genes are spread thinly, but a "leading edge" of several thousand genes tells you nothing about which genes matter. OHG caps how deep the cutoff can go (`max_cutoff_frac`, default the top 25% — the `L` idea from XL-mHG), so a leading edge stays a short, interpretable list. An optional floor (`min_hits`, the `X` idea) requires a few pathway genes in the leading edge before a cutoff counts, so one stray top-ranked gene can't carry a call; `4` or `5` excludes calls on 3 genes. The p-value accounts for the same cap, so it stays honest. This restriction is what keeps OHG's hits focused, and it is the main thing separating its calls from the broad, diffuse shifts that both an unrestricted scan and a magnitude-weighted score will report.

## The effect-size column (`NLES`)

The hypergeometric test only counts genes — it asks how many of a pathway's genes are near the top, not how strongly they moved. So changing the weights alone leaves every p-value as it is, whether a leading edge's genes barely changed or changed dramatically. The **Normalized Leading-Edge Score (`NLES`)** adds that missing magnitude back as its own column. For each pathway, OHG takes the median `|weight|` of the leading-edge genes (`E_obs`) and divides it by the median of the same summary over the leading edges of random gene sets of the same size, scanned from the same end (`E_null`):

```
NLES        = E_obs / E_null
            = median(|weight| of leading-edge genes) / median(|weight| of random leading edges)
NLES_signed = +NLES for the up end, −NLES for the down end
```

`NLES` is a descriptive relative magnitude: `1` means the leading edge moved about as much as a typical random leading edge, `2` twice as much, `0.5` half. It is not a p-value, a pathway fold change or evidence of causation, and `NLES = 1` is a reference point, not a threshold. It is never negative, so the sign of `NLES_signed` is always the tested direction, as with GSEA's NES. Rescaling the weights leaves it unchanged. It is a *biological* effect size when `weight` is `|log2FC|` (the recommended choice below); with another weight it is the relative size of that quantity.

The normalization follows GSEA's NES: divide by the center of a size-matched random background. NES normalizes the enrichment statistic itself; `NLES` normalizes a separate magnitude that never enters the p-value.

**Magnitude and depth are associated.** The background comes from random leading edges, and a random gene set usually reaches its best cutoff fairly near the top. With the recommended ranking, the top of the list is also where `|log2FC|` tends to be largest. A real pathway whose leading edge reaches deep into the list collects many genes with moderate effects, so it tends to have `NLES < 1` even when it is highly significant. Its leading-edge genes did move less than a typical random leading edge, but `NLES` and `cutoff_rank` are not independent: in the contrast above their rank correlation is −0.63 among the 46 significant pathways. `NLES` does not correct for depth, so do not read a low value as weak evidence or a high one as strong. Report it together with `E_obs`, `E_null`, `overlap`, `cutoff_rank`, `leading_edge_fraction`, the direction and the sign counts, and `n_perm_nles`, the number of random leading edges behind `E_null`. Two edge cases: a very small `E_null` can give a huge ratio, and a magnitude of exactly 0 has no sign to read, so take the direction from the `direction` column.

**Why the median.** Fold changes are dominated by a few genes with very large values, so an average gets hijacked by outliers. The median reflects the *typical* leading-edge gene rather than the loudest one, and since the observed number is a median, the background is a median too. (Set `robust_nles = FALSE` for the mean instead.)

## Up, down, or both

OHG scans the top of whatever list you hand it, so `direction` points it at the end you care about: `"up"` uses the list as-is (most up-regulated genes), `"down"` reverses it (most down-regulated), and `"both"` does each end separately and corrects them together. `direction` names the end that was scanned, not the sign of the genes in the leading edge: with a ranking that is mostly negative, a set can sit at the top of the list while its genes have negative `rank_stat`. The `hits_pos`, `hits_neg` and `hits_zero` columns count the leading-edge genes by the sign of their `rank_stat`, so you can see which case you have. With `collapse_both = TRUE` each pathway is reported once, at its stronger end, and its `p_value` is twice that end's: exact per direction, Bonferroni-combined, which is valid and slightly conservative. A pathway with a significant up part and a significant down part then shows only one of them; use `collapse_both = FALSE` to see both. `tied_tails = TRUE` marks a pathway whose two ends were exactly as enriched as each other, so the reported direction (`"up"`) is arbitrary. Direction comes from the tested end and the sign of `rank_stat` — never from the sign of the effect weight, because the weight measures magnitude only, and letting it also encode direction would make `NLES` undefined for pathways whose leading edge mixes up- and down-regulated genes. The result is signed for you as `NLES_signed`. Leave `direction` unset and OHG infers it from the sign of `rank_stat`: a metric that crosses zero scans both ends, an all-positive one scans the top, and an all-negative one scans the bottom.

## The two inputs you supply: `rank_stat` and `weight`

They come from different columns of your DE table and do different jobs, and mixing them up is the one easy mistake.

`rank_stat` sets the order of the genes and, through its sign, splits them into up- and down-regulated; it is used for ties and direction and never enters the test itself. The recommended choice is **signed significance, `sign(log2FC) × −log10(p)`** — the p-value sets how far up a gene sits, the fold-change sign sets which end. Ranking this way keeps the ordering driven by *evidence* while leaving magnitude to `NLES`. Avoid a fold-change-weighted ranking such as `log2FC × −log10(p)`: it pulls the leading edge toward gene families that characteristically have big fold changes (cytokines, chemokines) and under-detects broad, coordinated, modest-effect programs — magnitude belongs in `NLES`, not in the ordering. Any signed gene-level statistic (a moderated-*t* or Wald *z*) works and stays finite even when p-values underflow.

`weight` is the per-gene effect size behind `NLES`; its magnitude is used and its sign ignored. The recommended choice is the **absolute log fold change**, regularized first so a low-count gene with a wild fold change doesn't dominate:

```r
de <- de |>
  mutate(
    rank_stat = sign(log2FC) * -log10(pmax(pvalue, .Machine$double.xmin)),
    clean_lfc = ohg_shrink_lfc(log2FC, se)   # adaptive shrinkage (needs the 'ashr' package)
    # clean_lfc = ohg_winsorize(log2FC)      # no standard error? cap the tails instead
  )

res <- ohg_enrichment(
  ranked_genes = de$gene,
  gene_sets    = pathways,
  rank_stat    = de$rank_stat,
  weight       = abs(de$clean_lfc),
  seed         = 1
)
```

Regularize in your own script, not silently inside OHG — the core never transforms your weight, it only warns about clearly broken values, so what you did stays visible. (OHG rejects non-finite values of `rank_stat` and `weight`: floor p-values as above, or rank by the test statistic.) `ohg_shrink_lfc()` uses `ashr`, which is an optional dependency (`Suggests`, not installed with OHG); install it with `install.packages("ashr")` to use shrinkage, or use `ohg_winsorize()`, which needs nothing extra.

## Turning the table into a shortlist

Gate on significance and order by `p_value`, keeping the `direction` column to see which end each pathway came from. Show `NLES` next to `overlap` and `cutoff_rank` rather than sorting by it: it falls with depth, so a sort by `NLES` puts shallow leading edges of a few genes first (see *The effect-size column*).

```r
res |>
  filter(p_adjust <= 0.05) |>
  arrange(p_value) |>
  select(pathway, direction, p_adjust, overlap, cutoff_rank, leading_edge_fraction, NLES, E_obs, E_null)
```

`hits` is a list column; to write the table to a flat file, join each row's genes first:

```r
library(purrr)

res |>
  mutate(hits = map_chr(hits, \(genes) paste(genes, collapse = ";"))) |>
  write.csv("ohg_results.csv", row.names = FALSE)
```

To see why a pathway was called, plot its leading edge — the cumulative count of pathway genes down the ranking, with the chosen cutoff marked. A curve that climbs early is the visual signature of a concentrated signal:

```r
plot_ohg_leading_edge(
  de$gene,
  pathways[["GOBP_DOUBLE_STRAND_BREAK_REPAIR"]],
  rank_stat = de$rank_stat,
  direction = "down"   # the row's direction; the marked cutoff then matches cutoff_rank
)
```

<p align="center"><img src="man/figures/ohg_leading_edge_top.png" alt="OHG leading-edge curve for the top term — cumulative pathway hits along the ranking, with the optimal mHG cutoff marked (dashed)" width="600"></p>

Use `leading_edge_fraction` to read a hit, not to rank it. A low fraction with a high `NLES` means that a few genes of a large pathway moved a lot; whether they act together as a sub-module is a question for follow-up, not something the test shows. A high fraction with a low `NLES` is broad, gentle involvement. It is what keeps "pathway X is enriched" from being over-read as the whole pathway when the signal is really a handful of its genes — a distinction the p-value alone can't make.

## A few practical notes

**Ties.** Genes with the exact same `rank_stat` form a block; OHG takes the whole block or none, and puts the genes inside a block in a fixed order (by gene ID), so the order in which you list tied genes never changes any result. The cost is resolution — a metric with big tied blocks (raw `log2FC` with many repeats, or p-values all equal to 1) gives OHG few places to put the cutoff, while a continuous metric like `sign(log2FC) × −log10(p)` lets it place the leading edge precisely.

**When `NLES` is `NA`.** The pathway keeps its p-value; only the magnitude is blanked, and `NLES_status` says why: `"no_weight"` (no `weight` given), `"insufficient_perm"` (fewer than `min_perm_nles` random sets had a leading edge, which happens with small sets, a high `min_hits` or a low `max_cutoff_frac`: raise `n_perm`. With `min_hits = 5`, 4 of the 46 case-study calls had no `NLES` at the default `n_perm = 2000`, and 4000 recovered all four. A random set of size `m` has an eligible leading edge with probability `phyper(min_hits - 1, m, N - m, D, lower.tail = FALSE)`, where `D` is the deepest eligible cutoff (`L` without ties), so `n_perm` times that is the number of draws to expect), `"zero_null"` (the background median, or mean, is 0, typically a weight that is mostly exact zeros) or `"nonfinite"` (an infinite magnitude or ratio).

**Dependence between genes and between pathways.** The p-values are too small for co-regulated pathways (see the top of this page). That is a property of the null hypothesis, and no correction repairs it. The Benjamini-Hochberg correction has its own condition, on the joint dependence of the p-values across overlapping pathways; `p_adjust_method = "BY"` covers general dependence.

**`NLES` and the seed.** `NLES` divides by a median over `n_perm` random sets, so it moves slightly with `seed`. Use a fixed seed for a reproducible table; to see how much it moves, run a few seeds. Each set size has its own random stream, so the `NLES` of a pathway does not depend on which other pathways you test. The p-values are not affected.

**Big jobs.** Set `n_cores > 1` to run in parallel. OHG starts up to that many R processes with R's own `parallel` package, no more than it has jobs (one per distinct set size, or two when the ends of a tied list have different tie blocks), and stops them when the call ends. Results are identical across core counts for a fixed `seed`.

```r
res <- ohg_enrichment(
  de$gene, pathways,
  rank_stat = de$rank_stat, weight = abs(de$clean_lfc),
  seed = 1, n_cores = 8L
)
```

Most of the time goes into `NLES`: the p-values alone, with `weight = NULL`, are several times faster (8 s against 33 s on one core for the case study above). When `NLES` is needed only for the significant pathways, run the significance pass on everything, then a weighted run on the shortlist. Each set size has its own random stream, so the second run gives each pathway the same `NLES` as a weighted run on all of them. Keep `p_value` and `p_adjust` from the first run: the second run corrects over the shortlist only. For the quick-start analysis:

```r
pathways <- read_gmt("hallmark.gmt")             # read once; a named list needs no reading
names(pathways) <- make.unique(names(pathways))  # the names that both runs report

run <- function(sets, ...) {
  ohg_enrichment(de$gene, sets, rank_stat = de$rank_stat,
    direction = "both", collapse_both = TRUE, n_cores = 8L, ...)
}
res <- run(pathways) |> filter(p_adjust <= 0.05)
if (nrow(res) > 0) {
  nles <- run(pathways[res$pathway], weight = abs(de$clean_lfc), seed = 1) |>
    select(pathway, direction, E_obs, E_null, n_perm_nles, NLES, NLES_signed, NLES_status)
  res <- rows_update(res, nles, by = c("pathway", "direction"))
}
```

`run()` keeps every setting the same in both calls. Read a `.gmt` file once and settle the names before the first run: OHG would make duplicate names unique inside each call, and a shortlist indexed by those names would then miss. For a `GeneSetCollection`, start from `GSEABase::geneIds()`. With both ends kept apart (`collapse_both = FALSE`), add `unmatched = "ignore"` to `rows_update()`: the second run also returns the end of a pathway that was not significant. `inst/validation/readme_shortlist.R` runs this code on several kinds of input and checks it against a weighted run on every pathway.

---

# Reference

## Inputs

| Input | Type | Notes |
|---|---|---|
| `ranked_genes` | character vector, or whole numbers | Gene IDs; this list is the background. Numeric IDs such as Entrez become text; numbers with a class such as `integer64` are an error (pass them as text). Missing, empty or whitespace-only IDs (Unicode spaces included) are an error, and so is a duplicated ID: collapse to one row per gene first. When `rank_stat` is given OHG sorts by it, so the order you pass doesn't matter; with `rank_stat = NULL` the given order is the ranking (most significant first). |
| `gene_sets` | named list, `.gmt` path, or `GeneSetCollection` | Each pathway is intersected with `ranked_genes`, so `set_size` counts only genes present in your list. IDs are text or whole numbers; logical values are an error. Blank members are dropped, a blank set name is an error; a `.gmt` file is read as UTF-8, a line without genes is dropped with a warning that gives its number, and a damaged file (an embedded NUL byte) is an error. A data frame is not accepted: pass `split(df$gene, df$term)`. |
| `rank_stat` | numeric, aligned to `ranked_genes` | Values OHG orders the genes by (sorted descending for you); its sign sets ties and the inferred direction. Optional. |
| `weight` | numeric, aligned, finite | Per-gene effect magnitude for `NLES`; the absolute value is used. Optional. |

## Arguments of `ohg_enrichment()`

| Argument | Default | What it does |
|---|---|---|
| `ranked_genes`, `gene_sets` | required | Your ranked gene list and the pathways to test. |
| `rank_stat` | `NULL` | Values you ordered by; sets ties and the default direction. |
| `weight` | `NULL` | Effect magnitude behind `NLES`; `NULL` gives `NLES = NA`. |
| `direction` | `NULL` | `"up"`, `"down"`, `"both"`; inferred from the sign of `rank_stat` when `NULL`. |
| `max_cutoff_frac` | `0.25` | How deep the leading-edge cutoff may sit (the `L` restriction). Fix it before looking at results. |
| `min_hits` | `1` | Minimum pathway genes in the leading edge before a cutoff counts (the `X` restriction); `4` or `5` excludes calls on 3 genes. Pathways with fewer genes than this cannot be tested and are left out of the multiple-testing correction. |
| `p_adjust_method` | `"BH"` | Multiple-testing correction; any method in `stats::p.adjust.methods`. |
| `n_perm` | `2000` | Random sets drawn per set size for `NLES`. The p-value does not use them; without `weight` nothing is drawn. |
| `min_set_size` | `3` | Minimum pathway size to include; does not gate `NLES`. |
| `min_perm_nles` | `1000` | Minimum random sets with a leading edge before `NLES` is reported; if it is not reached, raise `n_perm`. |
| `robust_nles` | `TRUE` | Median (`TRUE`) or mean (`FALSE`) for `E_obs` and `E_null`. |
| `collapse_both` | `FALSE` | With `"both"`, keep the direction with the smaller p-value per pathway, then apply a factor-two (Bonferroni) penalty. One row per pathway; `FALSE` shows both ends. |
| `seed` | `NULL` | Reproducibility of `NLES`: a whole number. With a seed your RNG state is restored afterward; with `NULL` a seed is drawn from your RNG (advancing it by one draw), so repeated calls differ and `set.seed()` before the call reproduces it. Not used without `weight`. |
| `n_cores` | `1` | Number of parallel processes; identical results across core counts for a fixed seed. |

## Output columns

One row per pathway (or pathway × direction) with an eligible leading edge, ordered by `p_value` (ties by the sharper statistic, then name and direction). A tested pathway without one has `p_value = 1`, counts in the correction and is not listed; if no pathway has one, you get a zero-row table with the same columns and a warning.

| Column | Meaning |
|---|---|
| `pathway` | pathway name |
| `direction` | `"up"`/`"down"`: the tested end (always present) |
| `tied_tails` | with `collapse_both`, `TRUE` when the two ends tied and the kept direction is arbitrary; `NA` otherwise |
| `set_size` | pathway genes present in your list |
| `cutoff_rank` | rank of the chosen cutoff |
| `overlap` | pathway genes in the leading edge |
| `leading_edge_fraction` | `overlap / set_size` (coverage) |
| `hits_pos`, `hits_neg`, `hits_zero` | leading-edge genes with positive, negative and zero `rank_stat` (`NA` without `rank_stat`) |
| `neg_log10_mHG` | `−log10` of the raw mHG score (not a p-value) |
| `p_value`, `p_adjust` | exact p-value of the cutoff search, raw and corrected; with `collapse_both` `p_value` is twice the smaller of the two ends, at most 1 (exact per direction, Bonferroni-combined). The smallest value reported is about 2.2e-308 |
| `p_adjust_method` | the correction used |
| `E_obs` | observed leading-edge magnitude (median absolute weight; mean with `robust_nles = FALSE`) |
| `E_null` | median (or mean) magnitude of random leading edges (same size and direction) |
| `n_perm_nles` | random leading edges behind `E_null` |
| `NLES`, `NLES_signed` | `E_obs / E_null`, unsigned and with the direction's sign |
| `NLES_status` | why `NLES` is or is not reported |
| `hits` | leading-edge gene IDs, a list column (one character vector per row, in rank order from the tested end) |

---

## References

Eden E, Lipson D, Yogev S, Yakhini Z (2007). Discovering motifs in ranked lists of DNA sequences. *PLoS Computational Biology* 3(3):e39.

Eden E, Navon R, Steinfeld I, Lipson D, Yakhini Z (2009). GOrilla: a tool for discovery and visualization of enriched GO terms in ranked gene lists. *BMC Bioinformatics* 10:48.

Wagner F (2015). The XL-mHG test for enrichment: a technical report. *arXiv:1507.07905*.

Subramanian A, et al. (2005). Gene set enrichment analysis. *PNAS* 102(43):15545–15550.

Besag J, Clifford P (1991). Sequential Monte Carlo p-values. *Biometrika* 78(2):301–304.

Wu D, Lim E, Vaillant F, Asselin-Labat ML, Visvader JE, Smyth GK (2010). ROAST: rotation gene set tests for complex microarray experiments. *Bioinformatics* 26(17):2176–2182.

Wu D, Smyth GK (2012). Camera: a competitive gene set test accounting for inter-gene correlation. *Nucleic Acids Research* 40(17):e133.

## Citation

If you use OHG, please cite it via its Zenodo archive:

> Mahmoud Eladawi. (2026). *OHG: Ordered Hypergeometric Pathway Enrichment*. Zenodo. https://doi.org/10.5281/zenodo.20628295

The DOI above always resolves to the latest version; each release also has its own version DOI on Zenodo. A machine-readable `CITATION.cff` is included in the repository.

## License

MIT © 2026 Mahmoud Eladawi.
