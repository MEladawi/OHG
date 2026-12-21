# OHG: Ordered Hypergeometric Pathway Enrichment

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.20628295-1682D4?logo=zenodo)](https://doi.org/10.5281/zenodo.20628295)

OHG takes a ranked gene list from a differential-expression analysis and finds which pathways are concentrated among your top genes. For each pathway it tells you whether that concentration is real, which genes form the leading edge that drives it, and how strongly those genes are differentially expressed — without asking you to choose a significance cutoff first.

It is built to sit alongside GSEA and over-representation analysis, not to replace them: the three ask different questions of the same ranked list. Where they agree on the same data, that is supporting evidence rather than independent replication; where they differ, you learn something about the shape of the signal.

**Read this before you trust a p-value.** OHG is a *competitive* test: it asks whether a pathway's genes sit higher in your ranking than random gene sets of the same size, and it answers by permuting gene labels, not samples. That treats genes as exchangeable. Genes in one pathway are usually co-regulated, and then the p-values are too small. In a simulation with one 20-gene pathway and no true signal, a test at the 5% level rejected 5.1% of the time with uncorrelated genes, 8.2% with a within-pathway correlation of 0.05, and 10.8% with 0.10. This limitation is shared by all gene-permutation methods, including preranked GSEA (Wu and Smyth, 2012). Use OHG to order and explore pathways; when you have the sample-level data and need error control under correlation, confirm the key ones with a method that models it, such as CAMERA.

---

# Quick start

## Install

```r
# install.packages("remotes")
remotes::install_github("MEladawi/OHG")
```

Optional extras, installed only if you need them: `ashr` (for `ohg_shrink_lfc()` fold-change shrinkage) and `future` + `furrr` (for parallel runs with `n_cores > 1`). The examples on this page use `dplyr` and `purrr` for readability; OHG itself does not need them.

## Run

Start from a differential-expression table — a gene identifier, a log fold change, and a p-value per gene.

```r
library(OHG)
library(dplyr)

# 1. Build the ranking metric: signed significance. OHG sorts by it for you.
#    pmax() keeps p-values that underflowed to 0 finite.
de <- de |>
  mutate(rank_stat = sign(log2FC) * -log10(pmax(pvalue, .Machine$double.xmin)))

# 2. Run OHG.
res <- ohg_enrichment(
  ranked_genes = de$gene,
  gene_sets    = "hallmark.gmt",        # a named list, a .gmt file, or a GeneSetCollection
  rank_stat    = de$rank_stat,          # orders the genes; its sign sets up- vs down-regulated
  weight       = abs(de$log2FC),        # the effect size behind the NLES column
  direction    = NULL,                  # NULL: inferred from the sign of rank_stat
  seed         = 1
)

# 3. Shortlist: keep what's significant, rank by effect size (direction says which end).
res |>
  filter(p_adjust <= 0.05) |>
  arrange(desc(NLES))
```

## Read the result

OHG turns a ranked list into ranked pathways through one pass:

```
ranked genes ──▶ scan every cutoff ──▶ optimal cutoff ──▶ leading-edge genes
                                                              │
                              permutation calibration ◀───────┘
                                          │
                                          ▼
                                 p_adjust (FDR) + NLES (effect size)
```

One row per pathway, most enriched first. The main columns:

| Column | Meaning |
|---|---|
| `p_adjust` | pathway significance (FDR-corrected) |
| `NLES` / `NLES_signed` | relative magnitude — the leading edge's effect size in multiples of a typical random leading edge (1 = typical); `NLES_signed` adds the direction's sign |
| `cutoff_rank` | the optimal cutoff (where the leading edge ends) |
| `leading_edge_fraction` | share of the pathway inside the leading edge (coverage) |
| `hits` | the leading-edge genes driving the signal (a list column: one character vector per row) |

The columns are deliberately separate readouts, answering three different questions:

| Question | Columns |
|---|---|
| **Is it enriched near the top?** | `p_value`, `p_adjust` |
| **Where does the signal sit, and which genes carry it?** | `cutoff_rank`, `leading_edge_fraction`, `hits` |
| **How strongly are those genes regulated, and in which direction?** | `NLES`, `NLES_signed` |

Significance (`p_adjust`) and effect size (`NLES`) are reported separately on purpose: a pathway can be highly significant on a modest effect or modestly significant on a large one, and a single combined number couldn't tell you which. They are separate readouts, not fully independent ones: pathways whose leading edge reaches deep into the list tend to have `NLES < 1` (see *The effect-size column*). The sign of `NLES_signed` is the tested direction — `> 0` up-regulated end, `< 0` down-regulated end — and the `direction` column states it explicitly. `leading_edge_fraction` is for interpreting a hit, not for ranking it.

## Sensible defaults

- **Rank genes** by `sign(log2FC) × −log10(p)`, or by any signed gene-level statistic you already have (a moderated-*t* or Wald *z* from limma/DESeq2 works directly).
- **Use the absolute log fold change** as the effect weight, regularized first — `ohg_shrink_lfc(log2FC, se)` when you have a standard error, otherwise `ohg_winsorize(log2FC)` — so noisy low-count genes don't dominate.
- **Pathways** can be a named list, a `.gmt` file (MSigDB, Enrichr, g:Profiler), or a `GSEABase::GeneSetCollection`.
- **Sharper or broader leading edges:** lower or raise `max_cutoff_frac` (default `0.25`).
- **Run in parallel:** just set `n_cores > 1` (with `future` + `furrr` installed) — OHG sets up and tears down the parallel backend itself.

Helpers: `read_gmt()`, `ohg_shrink_lfc()`, `ohg_winsorize()`, `plot_ohg_leading_edge()`. See each function's help page (e.g. `?ohg_enrichment`) for the full argument and output reference.

---

# A real comparison: what OHG adds alongside GSEA

This is one contrast, shown to illustrate how the two methods behave. It is not a benchmark, and there is no known truth to score them against. We ran OHG 2.0.0 with its default settings and preranked GSEA (fgsea 1.36.2) on the same ranked list from a postmortem cortical case–control contrast: 19,484 genes and 3,428 GO:BP gene sets of 15–500 genes (MSigDB 2026.2.Hs). OHG tested both ends together (`direction = "both"`, `collapse_both = TRUE`) and took about 3 minutes on 8 cores.

| At FDR ≤ 0.05 | Pathways |
|---|---:|
| Significant by OHG | 47 |
| Significant by GSEA | 47 |
| Both, always in the same direction | 25 |
| OHG only | 22 |
| GSEA only | 22 |

<p align="center"><img src="man/figures/ohg_vs_gsea_overlap.png" alt="Significant GO:BP terms (FDR of at most 0.05) by method: 22 OHG only, 25 both, 22 GSEA only" width="480"></p>

**What both methods find.** Most of the 25 shared pathways belong to three programs: cell division and genome maintenance, lower in cases (mitotic nuclear division, chromosome segregation, DNA replication, double-strand break repair); immune response, lower in cases (antimicrobial humoral response, lymphocyte and cell chemotaxis); and synaptic function, higher in cases (regulation of membrane potential, regulation of trans-synaptic signaling). Both methods read the same ranking, so this agreement shows that the result does not hinge on one statistic. It is not independent replication. In postmortem cortex such programs can also track cell-type composition, which is worth checking before interpretation.

**Where they differ, most differences are near the line.** Of the 22 OHG-only pathways, 14 have a GSEA FDR of at most 0.10; of the 22 GSEA-only pathways, 7 have an OHG FDR of at most 0.10, and 17 of at most 0.20. A pathway called by one method is usually a near miss for the other. Some examples:

| Pathway | Direction | OHG `p_adjust` | GSEA `padj` | Called by |
|---|---|---:|---:|---|
| response to tumor necrosis factor | down | 0.025 | 0.19 | OHG |
| GABA transport | up | 0.020 | 0.083 | OHG |
| regulation of synaptic plasticity | up | 0.026 | 0.12 | OHG |
| response to chemokine | down | 0.026 | 0.094 | OHG |
| amine transport | up | 0.071 | 0.012 | GSEA |
| neurotransmitter transport | up | 0.11 | 0.028 | GSEA |
| regulation of nuclear division | down | 0.23 | 0.029 | GSEA |
| cell killing | down | 0.49 | 0.028 | GSEA |

<p align="center"><img src="man/figures/ohg_vs_gsea_scatter.png" alt="−log10(FDR) for OHG vs GSEA across 3,428 co-tested GO:BP terms, colored by agreement; Spearman rho 0.74" width="560"></p>

The OHG values stop at about 0.017 in this plot because of the shuffle cap, not because the evidence stops there: with `n_perm_max` at its default, no pathway can get a p-value below `1/(n_perm_max + 1)`, doubled here by `collapse_both`. Compare the calls across methods, not the size of the FDR values.

**What the OHG columns add.**

- *Which genes, and how deep.* Double-strand break repair is called because 66 of its 298 genes lie in the top 2,175. `hits` lists them.
- *How strongly they move.* Double-strand break repair has `NLES = 0.67`: many genes, modest changes. Antimicrobial humoral response has the same `p_adjust` (0.017) and `NLES = 3.5`: fewer genes, large changes. The p-value alone does not separate the two.
- *Calls that rest on very few genes.* The two OHG-only pathways that GSEA does not support at all (FDR 0.67 and 0.74: retrograde transport from endosome to Golgi, and cytosolic transport) are called on the same 3 genes within the top 7. `overlap` and `cutoff_rank` show it at once. If you do not want such calls, set `min_hits` to 3–5 or more before the run.
- *Which calls are settled.* `decision_stable` is `FALSE` for 15 of the 47, 10 of them OHG-only. More shuffles could change those calls. Over five seeds at these settings, 45 pathways were called every time and 49 at least once ([details](inst/validation/RESULTS.md)). For a final analysis, use the publication settings (`target_hits = 100`, `n_perm_max = 5e5`).

<p align="center"><img src="man/figures/ohg_vs_gsea_top10.png" alt="Top 10 GO:BP terms per direction for OHG and GSEA, ranked by FDR" width="720"></p>

**In practice, run both.** Start from the pathways that both call in the same direction. Treat a pathway called by only one as a lead, and look at why: its leading edge, its `NLES`, its FDR in the other method and `decision_stable`.

The [script](inst/validation/case_study.R) is in the repository. The expression data and the full list of terms are not distributed.

---

# Method and rationale

The rest of this document explains how OHG works and the reasoning behind each design choice. The recurring theme: each choice is made to avoid either calling pathways that aren't there or missing the genes that matter.

## The problem with the usual approaches

When you have a differential-expression result, the two standard ways to ask "which pathways are involved" both throw away information you paid for.

Over-representation analysis (ORA — Enrichr, DAVID, g:Profiler) first splits your genes into a significant set and the rest, using a cutoff such as FDR < 0.05. Two costs follow. The cutoff is arbitrary — FDR < 0.05 versus < 0.10, with or without a fold-change filter, gives you a different gene list and different enriched pathways. And inside the significant set the ranking is gone: a gene that barely cleared the cutoff counts the same as your strongest hit, and everything below the cutoff counts for nothing.

GSEA keeps the ranking and is the right tool for many questions: its enrichment score is a running statistic that weights genes by the magnitude of the ranking metric (controlled by the fgsea exponent, default = 1), making it particularly sensitive to coordinated shifts distributed across a pathway. OHG asks a different question. It uses the ranking metric only to order genes and then tests whether pathway members are unusually concentrated within the top prefix of the ranked list. Thus, GSEA combines rank position and ranking-metric magnitude within the enrichment statistic itself, whereas OHG separates pathway significance from biological magnitude by reporting statistical significance (FDR) alongside a separately computed summary of leading-edge effect size (NLES). This distinction allows significance and effect size to be interpreted as complementary, rather than interchangeable, aspects of pathway behavior.

OHG keeps the ranking and removes the cutoff. It walks down your ranked list, tries every possible cutoff, scores each one with a hypergeometric test, and keeps the most enriched. The genes above that cutoff are the **leading edge** — the part of the pathway actually driving the signal. This is the minimum-hypergeometric (mHG) idea (Eden et al., 2007, 2009). Because it searched many cutoffs and kept the best, that raw score is not yet a p-value; OHG then calibrates it (below) so the result is honest and comparable across pathways.

## Where OHG sits among ORA, GSEA, and itself

| Method | What it asks of your ranked list | Uses the ranking | Uses effect magnitude |
|---|---|---|---|
| ORA | Is the pathway over-represented in the set I cut out? | No | No |
| GSEA | Do the pathway's genes drift to one end, weighted by how much they moved? | Yes | Yes, inside the score |
| OHG | Are the pathway's genes packed near the top, and where exactly? | Yes | No in the test; reported separately as `NLES` |

Because the three test different questions, a pathway called by all of them is robust to how you analyze the data, and a pathway called by only one tells you which assumption it depends on. OHG's part in that trio is to find pathways *concentrated* near the top and to hand back the leading edge and a separate effect size.

## How OHG compares to other ordered-hypergeometric tools

The mHG idea is not new, and several tools implement it. They differ in what surrounds the statistic.

| Tool | Interface | p-value of the scan | Cutoff restriction | Strength measure it reports | Direction | Gene sets |
|---|---|---|:--:|---|---|---|
| GOrilla (Eden et al., 2009) | Web | Exact | — | Fold enrichment at the cutoff | One end per run | All GO terms |
| `mHG` (CRAN) | R | Exact | — | — | One end per run | One list per call |
| `xlmhg` (Wagner, 2015) | Python | Exact | ✓ (`X`, `L`) | Fold enrichment, E-score | One end per run | One list per call |
| ActivePathways (CRAN) | R | Minimum over the scan, then a family correction (Holm by default) | — | — | Directional *integration* of several datasets | GMT |
| OHG | R | Permutation, per pathway | ✓ | `NLES`, from a separate magnitude such as `\|log2FC\|` | Both ends of one ranking, corrected together | List, GMT or `GeneSetCollection` |

GOrilla, `mHG`, and `xlmhg` compute the statistic and an exact p-value. `mHG` and `xlmhg` test one gene set per call, so looping over a pathway collection and correcting for it is left to you; `xlmhg` is Python. GOrilla does return a table over all GO terms, but it is a web tool limited to Gene Ontology. All three test one end of the ranking per run. The fold enrichment (GOrilla, `xlmhg`) and E-score (`xlmhg`) they report say how *concentrated* the hits are; `NLES` says something else, how large a second, user-supplied quantity is for the leading-edge genes.

ActivePathways is the closest R workhorse and brought the ordered hypergeometric to multi-omics integration: it takes the minimum hypergeometric p-value observed during the scan, together with the corresponding cutoff, and then corrects across pathways. Its directional option combines datasets whose effects should agree or disagree in sign, which is a different task from testing the two ends of one ranked list.

OHG extends this framework by calibrating that scan statistic per pathway (a scan statistic — the minimum over many cutoffs — needs calibration before it behaves like a p-value that FDR correction can trust; see *Why OHG calibrates*). It also adds a tie-aware cutoff that stays concentrated, a separate effect-size axis, and one correction over both ends of the ranking — in one R pipeline that reads the gene-set formats you already use. The statistic itself is owed to Eden et al. (2007, 2009) and the `X`/`L` cutoff idea to Wagner (2015).

## Why OHG calibrates instead of reporting the best score

The score OHG finds is the most enriched point out of every cutoff it tried, so it always looks impressive — even for a pathway with no real signal, because it is the best of many overlapping tries. Taking that best-of-many score and calling it a p-value makes every pathway look more significant than it is, and your results fill with enrichments that aren't there. A downstream FDR correction does not rescue this: BH assumes each p-value going in is already honest, and feeding it inflated scores lets false pathways through at a rate well above the FDR you asked for. (This is exactly what happens when a lowest-of-the-search score is reported directly.)

OHG fixes this by asking the empirical question instead: shuffle the genes, run the identical cutoff search on random gene sets of the same size, and see how often random genes score as well as your pathway did. That fraction is the p-value, and because it was produced by the *same* procedure, it is valid and BH-correctable. The check that it works: on randomly ordered lists the chance of a p-value at or below *t* never exceeds *t*. That was computed exactly on a dense grid of thresholds, not only simulated ([inst/validation](inst/validation/RESULTS.md)). Exchangeable genes are the assumption there, too.

**Why shuffling rather than an exact formula.** GOrilla and `xlmhg` get a calibrated p-value from an exact formula instead of shuffling; `xlmhg`'s formula already covers the `X`/`L` cutoff restriction that OHG also uses. OHG's test adds one more ingredient: it treats tied genes as one block, so a cutoff can only fall between blocks (next sections). Shuffling scores whatever the test actually does, ties and cap included, so calibration always matches the statistic; an exact formula would have to be re-derived for tie blocks. The price is Monte-Carlo error, which OHG reports and controls (below).

**Spending the shuffles where they matter.** Resolving a tiny p-value precisely takes many shuffles, and doing that for every pathway is wasteful when most will not survive FDR anyway. OHG draws a baseline number of shuffles for all pathways, then keeps shuffling a pathway only until it has seen `target_hits` shuffled sets at least as enriched as itself (Besag and Clifford's sequential p-value, `h / L`). Weak pathways stop almost at once; strong ones continue, which removes the floor that a fixed shuffle count imposes (you can't report a p below `1/(shuffles+1)`). 

**Two settings control the precision.** `target_hits` is the number of exceedances after which a pathway stops, so its relative Monte-Carlo error is about `1/sqrt(target_hits)`: 32% at 10, 14% at 50 (the default) and 10% at 100. `n_perm_max` is the cap on shuffles. A pathway that reaches the cap first gets `(exceedances + 1)/(shuffles + 1)`. Both are fixed before any shuffling, which keeps the p-value valid; every row of this table gives a valid test:

| Use | `target_hits` | `n_perm_max` |
|---|---|---|
| Exploratory | `10` | automatic |
| Default | `50` | automatic |
| Publication | `100` | `5e5` |
| Sensitivity check | `100` | `1e6` |

Which one matters depends on the pathway. The automatic cap is about `n_tests / alpha` shuffles. There, a pathway sitting on the Benjamini-Hochberg threshold at rank *R* expects about *R* exceedances, and one further inside expects fewer. So unless more than `target_hits` pathways are significant, **the significant pathways are all capped**, and `n_perm_max` sets their precision. `target_hits` sets the precision of the pathways that stop before the cap: those with larger p-values and, once the cap is higher, those near the significance line. That is why the publication row raises both.

**`resolution_limited = TRUE` is not a warning about the call.** Together with `decision_stable = TRUE` it means the call is settled and only the p-value is limited by the cap: valid, slightly conservative on average, and coarser than a resolved one. The pathways to check are those with `decision_stable = FALSE`. [Measured cost and stability](inst/validation/RESULTS.md) on real data: going from 10 to 50 took 1.4 times as long and cut the calls that changed between seeds from 18 to 4.

## Why the cutoff is restricted to the top of the list

Left to roam, the "most enriched cutoff" can land three-quarters of the way down your ranked list — technically the best hypergeometric point for a pathway whose genes are spread thinly, but a "leading edge" of several thousand genes tells you nothing about which genes matter. OHG caps how deep the cutoff can go (`max_cutoff_frac`, default the top 25% — the `L` idea from XL-mHG), so a leading edge stays a short, interpretable list. An optional floor (`min_hits`, the `X` idea) requires a few pathway genes in the leading edge before a cutoff counts, so one stray top-ranked gene can't carry a call. The shuffled background uses the same cap, so the p-value stays honest. This restriction is what keeps OHG's hits focused, and it is the main thing separating its calls from the broad, diffuse shifts that both an unrestricted scan and a magnitude-weighted score will report.

## The effect-size column (`NLES`)

The hypergeometric test only counts genes — it asks how many of a pathway's genes are near the top, not how strongly they moved. So two pathways with the same leading edge get the same p-value even if one's genes barely changed and the other's changed dramatically. The **Normalized Leading-Edge Score (`NLES`)** adds that missing magnitude back as its own column. For each pathway, OHG takes the median `|weight|` of the leading-edge genes (`E_obs`) and divides it by the median of the same summary over the leading edges of shuffled gene sets of the same size, scanned from the same end (`E_null`):

```
NLES        = E_obs / E_null
            = median(|weight| of leading-edge genes) / median(|weight| of shuffled leading edges)
NLES_signed = +NLES for the up end, −NLES for the down end
```

`NLES` is a descriptive relative magnitude: `1` means the leading edge moved about as much as a typical random leading edge, `2` twice as much, `0.5` half. It is not a p-value, a pathway fold change or evidence of causation, and `NLES = 1` is a reference point, not a threshold. It is never negative, so the sign of `NLES_signed` is always the tested direction, as with GSEA's NES. Rescaling the weights leaves it unchanged. It is a *biological* effect size when `weight` is `|log2FC|` (the recommended choice below); with another weight it is the relative size of that quantity.

The normalization follows the same idea as GSEA's NES — divide the observed score by the center of a size-matched permutation null. The difference is *what* is normalized: GSEA's NES normalizes its enrichment statistic, so significance and magnitude move together, whereas `NLES` normalizes a separate leading-edge magnitude and is never folded into the p-value or the FDR correction.

**Magnitude and depth are associated.** The background comes from shuffled leading edges, and a random gene set usually reaches its best cutoff fairly near the top. With the recommended ranking, the top of the list is also where `|log2FC|` tends to be largest. A real pathway whose leading edge reaches deep into the list collects many genes with moderate effects, so it tends to have `NLES < 1` even when it is highly significant. That is an honest reading — its leading-edge genes moved less than a typical random leading edge — but it means `NLES` and `cutoff_rank` are not independent. `NLES` does not correct for depth. Report it together with `E_obs`, `E_null`, `overlap`, `cutoff_rank`, `leading_edge_fraction`, the direction and the sign counts, and `n_perm_nles`, the number of shuffled leading edges behind `E_null`. Two edge cases: a very small `E_null` can give a huge ratio, and a magnitude of exactly 0 has no sign to read, so take the direction from the `direction` column.

**Why the median.** Fold changes are dominated by a few genes with very large values, so an average gets hijacked by outliers. The median reflects the *typical* leading-edge gene rather than the loudest one, and since the observed number is a median, the background is a median too. (Set `robust_nles = FALSE` for the mean instead.)

**`NLES_z`: the standardized form.** OHG also reports the robust z-score that `NLES` meant before version 2.0.0, `NLES_z = (E_obs − E_null) / MAD`, with the MAD (a robust spread) of the shuffled leading-edge magnitudes; it is mean/SD with `robust_nles = FALSE`. `NLES < 1` exactly when `NLES_z < 0`. The MAD only enters `NLES_z`, so a background with no spread (for example, constant weights) leaves `NLES` valid and sets `NLES_z` to `NA`.

## Up, down, or both

OHG scans the top of whatever list you hand it, so `direction` points it at the end you care about: `"up"` uses the list as-is (most up-regulated genes), `"down"` reverses it (most down-regulated), and `"both"` does each end separately and corrects them together. `direction` names the end that was scanned, not the sign of the genes in the leading edge: with a ranking that is mostly negative, a set can sit at the top of the list while its genes have negative `rank_stat`. The `hits_pos`, `hits_neg` and `hits_zero` columns count the leading-edge genes by the sign of their `rank_stat`, so you can see which case you have. With `collapse_both`, `tied_tails = TRUE` marks a pathway whose two ends were exactly as enriched as each other, so the reported direction (`"up"`) is arbitrary. Direction comes from the tested end and the sign of `rank_stat` — never from the sign of the effect weight, because the weight measures magnitude only, and letting it also encode direction would make `NLES` undefined for pathways whose leading edge mixes up- and down-regulated genes. The result is signed for you as `NLES_signed`. Leave `direction` unset and OHG infers it from the sign of `rank_stat`: a metric that crosses zero scans both ends, an all-positive one scans the top, and an all-negative one scans the bottom.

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

Gate on significance, then order by effect size, keeping the `direction` column to see which end each pathway came from (sorting by `NLES_signed` would put every up pathway before every down one):

```r
res |>
  filter(p_adjust <= 0.05) |>
  arrange(desc(NLES))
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

Use `leading_edge_fraction` to read a hit, not to rank it. A low fraction with a high `NLES` is a strong driver sub-module of a large pathway; a high fraction with a low `NLES` is broad, gentle involvement. It is what keeps "pathway X is enriched" from being over-read as the whole pathway when the signal is really a handful of its genes — a distinction the p-value alone can't make.

## A few practical notes

**Ties.** Genes with the exact same `rank_stat` form a block; OHG takes the whole block or none, and puts the genes inside a block in a fixed order (by gene ID), so the order in which you list tied genes never changes any result. The cost is resolution — a metric with big tied blocks (raw `log2FC` with many repeats, or p-values all equal to 1) gives OHG few places to put the cutoff, while a continuous metric like `sign(log2FC) × −log10(p)` lets it place the leading edge precisely.

**When `NLES` is `NA`.** The pathway is always kept with its p-value intact; only the magnitude columns are blanked, and `NLES_status` says why: `"no_weight"` (no `weight` given), `"insufficient_perm"` (fewer than `min_perm_nles` shuffled sets had a leading edge; `NLES_z` is `NA` too; raise `n_perm_max`, or `n_perm` with `method = "permutation"`), `"zero_null_median"` (the background median is 0, typically a weight that is mostly exact zeros) or `"nonfinite"` (an infinite magnitude or ratio). Warnings about these gates come once per run, naming how many pathways each one affected. `NLES_z` is also `NA` when the background has no spread or fewer than `min_nles_support` distinct values.

**What the p-value tests.** The null hypothesis is competitive: the pathway's genes sit no higher in this ranking than random gene sets of the same size. OHG permutes gene labels, not samples, so it treats gene positions as exchangeable and does not model correlation between genes. Correlated genes within a pathway make concentrated placements more likely than the null assumes, so p-values for co-regulated pathways are too small (the numbers are at the top of this page; Wu and Smyth, 2012). The Benjamini-Hochberg correction has its own condition, on the joint dependence of the p-values across overlapping pathways; `p_adjust_method = "BY"` covers general dependence, but no correction repairs p-values whose null hypothesis does not fit. Treat agreement with other methods on the same ranking as supporting evidence, not independent validation.

**Monte-Carlo precision.** `p_ci_low` and `p_ci_high` give a 95% interval for each p-value. It is a pointwise Monte-Carlo interval: it measures shuffling error only, not biological or sampling uncertainty, and it does not cover all pathways at once. `decision_stable = FALSE` marks a pathway whose call (`p_adjust <= alpha`) differs between two extremes, all p-values at their lower ends and all at their upper ends. It never changes a p-value. Before relying on such a call, re-run with the publication settings (`target_hits = 100`, `n_perm_max = 5e5`), chosen before looking at the result. A call very close to the threshold can stay open at any setting.

**Big jobs.** Set `n_cores > 1` to shuffle in parallel (you need `future` and `furrr` installed). OHG owns the parallel backend itself: it picks a forking `multicore` plan on Linux/macOS — where workers share the large vectors via copy-on-write instead of copying them — and falls back to `multisession` where forking isn't available (e.g. Windows), then restores whatever plan you had on exit. You don't call `future::plan()` yourself; just pass `n_cores`. Results are identical across core counts for a fixed `seed`.

```r
res <- ohg_enrichment(de$gene, pathways, n_perm = 5000L, seed = 1, n_cores = 8L)
```

---

# Reference

## Inputs

| Input | Type | Notes |
|---|---|---|
| `ranked_genes` | character vector | Gene IDs; this list is the background. Missing, empty or whitespace-only IDs (Unicode spaces included) are an error; a duplicated ID keeps the copy with the largest `\|rank_stat\|`, the first one given on a tie. When `rank_stat` is given OHG sorts by it, so the order you pass doesn't matter; with `rank_stat = NULL` the given order is the ranking (most significant first). |
| `gene_sets` | named list, `.gmt` path, or `GeneSetCollection` | Each pathway is intersected with `ranked_genes`, so `set_size` counts only genes present in your list. Blank members are dropped; a malformed `.gmt` line is reported by line number. A data frame is not accepted: pass `split(df$gene, df$term)`. |
| `rank_stat` | numeric, aligned to `ranked_genes` | Values OHG orders the genes by (sorted descending for you); its sign sets ties and the inferred direction. Optional. |
| `weight` | numeric, aligned, finite | Per-gene effect magnitude for `NLES`; the absolute value is used. Optional. |

## Arguments of `ohg_enrichment()`

| Argument | Default | What it does |
|---|---|---|
| `ranked_genes`, `gene_sets` | required | Your ranked gene list and the pathways to test. |
| `rank_stat` | `NULL` | Values you ordered by; sets ties and the default direction. |
| `weight` | `NULL` | Effect magnitude behind `NLES`; `NULL` gives `NLES = NA`. |
| `direction` | `NULL` | `"up"`, `"down"`, `"both"`; inferred from the sign of `rank_stat` when `NULL`. |
| `max_cutoff_frac` | `0.25` | How deep the leading-edge cutoff may sit (the `L` restriction). |
| `min_hits` | `1` | Minimum pathway genes in the leading edge before a cutoff counts (the `X` restriction). Pathways with fewer genes than this cannot be tested and are left out of the multiple-testing correction. |
| `p_adjust_method` | `"BH"` | Multiple-testing correction; any method in `stats::p.adjust.methods`. |
| `n_perm` | `2000` | Baseline shuffles; promising pathways are shuffled further as needed. |
| `target_hits` | `50` | Exceedances a pathway must reach before its adaptive p-value resolves as `target_hits / L_hit`; larger is more precise and slower (use `100` with `n_perm_max = 5e5` for publication); with `method = "permutation"` it only sets the `resolution_limited` flag. |
| `n_perm_max` | (automatic) | Cap on shuffles per set size and direction; defaults to `max(1e5, ceil(n_tests / alpha), B0)`, where `B0 = max(n_perm, min_perm_nles)` is the baseline and `n_tests` the pathways times directions tested. It sets the precision of the significant pathways. |
| `alpha` | `0.05` | Significance level; sets the default `n_perm_max`, and the call that `decision_stable` and the cap warning refer to. |
| `min_set_size` | `3` | Minimum pathway size to include; does not gate `NLES`. |
| `min_perm_nles` | `1000` | Minimum shuffled sets with a leading edge before `NLES` and `NLES_z` are reported. When few random sets of a size have one, the baseline is enlarged to reach it (up to `n_perm_max`). |
| `min_nles_support` | `10` | Minimum distinct background magnitudes before `NLES_z` is reported; does not gate `NLES`. |
| `robust_nles` | `TRUE` | Median/MAD (`TRUE`) or mean/SD (`FALSE`) for `E_obs`, `E_null` and `NLES_z`. |
| `collapse_both` | `FALSE` | With `"both"`, keep the direction with the smaller p-value per pathway, then apply a factor-two penalty. |
| `method` | `"adaptive"` | Calibration: `"adaptive"` (Besag–Clifford sequential, removes the `1/(n_perm+1)` floor) or `"permutation"` (fixed `n_perm`). |
| `seed` | `NULL` | Reproducibility: a whole number. With a seed your RNG state is restored afterward; with `NULL` a seed is drawn from your RNG (advancing it by one draw), so repeated calls differ and `set.seed()` before the call reproduces it. |
| `n_cores` | `1` | Parallel workers; identical results across core counts for a fixed seed. |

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
| `neg_log10_mHG`, `mHG_stat` | the raw mHG score (not a p-value) |
| `p_value`, `p_adjust` | calibrated significance, raw and corrected. `p_value` is `target_hits / L_hit`, or `(n_exceed + 1)/(n_perm_max + 1)` for a capped pathway; with `collapse_both` it is twice that, at most 1 |
| `p_adjust_method` | the correction used |
| `n_perm_used` | shuffles spent on this set size and direction |
| `n_exceed` | shuffled sets at least as enriched as the pathway |
| `resolution_limited` | `TRUE` if the p-value rests on fewer than `target_hits` exceedances (the shuffle cap was reached first, or with `method = "permutation"` the `n_perm` shuffles held fewer); the p-value is then valid but coarse (not a bound). Normal for significant pathways at the default cap; the call is settled if `decision_stable` is `TRUE` |
| `L_hit` | the shuffle at which the `target_hits`-th exceedance occurred; `NA` for a capped pathway |
| `p_ci_low`, `p_ci_high` | pointwise 95% Monte-Carlo interval for `p_value` |
| `decision_stable` | `TRUE` if the call `p_adjust <= alpha` is the same with every pathway at its lower end and every pathway at its upper end |
| `E_obs` | observed leading-edge magnitude (median absolute weight; mean with `robust_nles = FALSE`) |
| `E_null` | median (or mean) magnitude of shuffled leading edges (same size and direction) |
| `n_perm_nles` | shuffled leading edges behind `E_null` |
| `NLES`, `NLES_signed` | `E_obs / E_null`, unsigned and with the direction's sign |
| `NLES_z` | robust z-score `(E_obs − E_null) / MAD`, with R's `mad()` scaled by 1.4826 (the meaning of `NLES` before 2.0.0) |
| `NLES_status` | why `NLES` is or is not reported |
| `hits` | leading-edge gene IDs, a list column (one character vector per row, in rank order from the tested end) |

---

## References

Eden E, Lipson D, Yogev S, Yakhini Z (2007). Discovering motifs in ranked lists of DNA sequences. *PLoS Computational Biology* 3(3):e39.

Eden E, Navon R, Steinfeld I, Lipson D, Yakhini Z (2009). GOrilla: a tool for discovery and visualization of enriched GO terms in ranked gene lists. *BMC Bioinformatics* 10:48.

Wagner F (2015). The XL-mHG test for enrichment: a technical report. *arXiv:1507.07905*.

Subramanian A, et al. (2005). Gene set enrichment analysis. *PNAS* 102(43):15545–15550.

Besag J, Clifford P (1991). Sequential Monte Carlo p-values. *Biometrika* 78(2):301–304.

Wu D, Smyth GK (2012). Camera: a competitive gene set test accounting for inter-gene correlation. *Nucleic Acids Research* 40(17):e133.

## Citation

If you use OHG, please cite it via its Zenodo archive:

> Mahmoud Eladawi. (2026). *OHG: Ordered Hypergeometric Pathway Enrichment*. Zenodo. https://doi.org/10.5281/zenodo.20628295

The DOI above always resolves to the latest version; each release also has its own version DOI on Zenodo. A machine-readable `CITATION.cff` is included in the repository.

## License

MIT © 2026 Mahmoud Eladawi.
