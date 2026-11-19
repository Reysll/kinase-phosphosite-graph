# CHAPTER V: RESULTS

This chapter reports Experiment 1 in Sections 5.1 to 5.9 and Experiment 2 in
Sections 5.10 to 5.24. Results are stated before they are interpreted. Where a
reading is offered it is labeled as such, and Chapter VI carries the extended
discussion.

The Experiment 1 sections apply the controls of Section 4.7 to the four
Experiment 1 networks of Section 3.2, in which the curated Generic network is
compared with the three liver-derived networks built from the control samples,
the tumor samples and their fold-change ratio. All runs use the frozen
multi-kinase trial set of 6,909 trials over 2,459 sites, of which 6,894 are
rankable in every run. Eight runs were produced, four networks by two
embeddings, and their integrity was verified before any comparison: identical
trial indices, identical held-out kinase per index, identical unrankable set of fifteen and 355 distinct held-out kinases. The four controls are reported
in the order that makes the mechanism legible, and Section 5.6 traces that
mechanism to its origin. Appendix F holds the detailed tables behind each
measurement.

## 5.1 The Four-Network Comparison

<!-- source: thesis/analysis/out/stat_tests.txt sections 1 and 2; stat_tests_trial_level.csv; stat_tests_kinase_level.csv; t12_spearman.csv; t12_top10_overlap.csv -->

At the trial level all ten paired contrasts in the family reach significance
after Holm correction over the 6,894 trials. Adding liver context improves the
median adjusted rank, from 188.0 under the generic network to 165.0 under
liver fold change with node2vec, and the spectral embedding improves it by
more than context does, from 188.0 to 79.0 on the generic network alone. Under
the spectral embedding the three context networks are indistinguishable, all
at a median of 74.0, their rank orderings correlating at Spearman 0.999.
Correlation type, which was the variable the four-network design was built to
study, does not differentiate the result. Appendix Table F.1 gives all ten
contrasts.

Aggregating each held-out kinase's trials to one value per kinase, n = 355,
changes the picture. None of the three node2vec context contrasts is
significant, with Holm-adjusted p at 1.0000 in all three and rank-biserial
between +0.007 and +0.022, and the three spectral context contrasts are
significant in the opposite direction, favoring the generic network at
rank-biserial -0.232 to -0.247. The two levels answer different questions. The
trial level asks whether a randomly chosen trial does better and is dominated
by the kinases with the most trials; the kinase level weights a kinase with
three trials the same as one with two hundred. No claim in this thesis rests
on the trial-level result alone.

## 5.2 Seed Variance Exceeds the Effect

<!-- source: thesis/analysis/out/seedvar_compare.txt, seedvar_compare.csv, seed_averaged.txt, seed_averaged_top1.csv, seed_averaged_medians.csv -->

Node2vec was refitted under three seeds, 42, 7 and 13, and the resulting
contrasts placed beside the context contrast they are supposed to support.
The largest effect attributable to the seed alone is a rank-biserial of 0.373
and a median paired difference of 17 ranks, against 0.249 and 7 ranks for the
context effect. Changing nothing but the seed moves the generic network
further than switching to the liver network does. Across the three seeds that
network's median adjusted rank spans 40 ranks, 188 to 148, and the six runs produced five distinct top-ranked kinases, with ULK1 first in both seed-42 runs, each taking the top position in the large majority of its own trials. Appendix Table F.2 gives the five
contrasts.

A single-seed node2vec comparison on these data is therefore not interpretable
on its own, and the dominance of a few kinases at the top rank is a property of one seed and not of the method.

## 5.3 The Degree-Preserving Null

<!-- source: thesis/analysis/out/null_compare.txt, null_compare.csv -->

The null replaces the liver correlation edges with random edges of identical
degree sequence, which destroys about 99.9% of the original pairings.
The comparison was run at two rewiring seeds.

**Table 5.1.** Generic against Liver FC and against the degree-preserving null,
spectral embedding, over the 6,894 rankable trials.

| Contrast | Median A | Median B | Paired diff | Rank-biserial | Ties | p (Holm) |
|---|---|---|---|---|---|---|
| Generic vs Null, seed 1 | 79.0 | 74.0 | 6.0 | +0.380 | 0.70% | 7.05e-163 |
| Generic vs Liver FC | 79.0 | 74.0 | 6.0 | +0.380 | 0.70% | 7.05e-163 |
| Null seed 1 vs Liver FC | 74.0 | 74.0 | 0.0 | +0.264 | **95.75%** | 9.22e-06 |
| Generic vs Null, seed 2 | 79.0 | 74.0 | 6.0 | +0.380 | 0.70% | 8.15e-163 |
| Null seed 2 vs Liver FC | 74.0 | 74.0 | 0.0 | +0.317 | **96.17%** | 4.41e-07 |

The first two rows are identical to three decimal places: the randomized
network improves on the generic network by exactly as much as the real one
does. Comparing the two directly, 95.75% of trials receive an
identical rank at the first rewiring seed and 96.17% at the second,
and the residual difference, though significant, is computed over the 4% of
trials that differ at all. The agreement holds inside every
substrate-count category, where null and liver fold change give the same
median in all three and both make average and poor kinases worse than the
generic network instead of better. Appendix Table F.3 gives the categories.

**Figure 5.1.** Rank agreement between the real liver network and the degree-preserving null, as a two-dimensional histogram of adjusted rank under each over the 6,894 trials, with the identity line drawn and the tie fraction annotated.

The one biologically coherent pattern in the Experiment 1 rankings was a cluster
of kinases gaining predicted relevance under the liver networks, IRAK4,
RIPK1, RIPK3, TRPM7 and MLKL, of which three are the core necroptosis
pathway. Scored against the null, **100% of that shift is
reproduced**, so the cluster follows from those kinases' degree and not
from which sites the correlation edges connect. TTK shifts by one rank, a median of 6 to 7, which is too small to evaluate against a null, so it is not treated as an exception.

Within-category ranking, adopted as the primary metric for this comparison,
removes the unfairness of making a kinase with three known
substrates compete against one with seventy, and it does fix the denominator:
a poor kinase's median moves from a global 231 to a within-category 75. It
does not separate the context effect from the null. Of 415 scored kinases,
184 have a liver within-category rank distribution differing from the null at
Benjamini-Hochberg FDR below 0.05, but **159 of those 184 have a median shift
of exactly zero ranks** and none exceeds two, because each kinase is tested
across 3,228 sites and the Kolmogorov-Smirnov test resolves differences far
below one rank position. Across all 415 kinases the liver shift and the null
shift correlate at **r = 0.9944**.

## 5.4 Site Invariance

<!-- source: thesis/analysis/out/site_dependence.txt, site_dependence.csv -->

A model that answers "which kinase phosphorylates this site" must produce
ranks that depend on the site. Decomposing the variance of a kinase's
within-site rank, kinase identity accounts for **99.97%** of it under
the spectral embedding on either context network, and the median kinase holds
its rank to within about one position across 3,228 sites, 1.05 for control
and 1.18 for liver fold change. Just under half the kinases, 48.2%
under control, hold the same rank at essentially every site. Node2vec's
per-kinase rank standard deviations are eight to ten positions. Appendix
Table F.4 gives all six network and embedding combinations.

The spectral model on a context network is therefore producing one global
ordering of kinases and applying it at every site. Its median adjusted rank of
74 measures the quality of that single ordering and not of a per-site
prediction. Node2vec's ranks vary more, but Section 5.2 places part of that
spread inside seed noise, so a claim that node2vec is more site-aware is not
established here.

**Figure 5.2.** Per-kinase standard deviation of within-site rank, as histograms by embedding and network, with the median annotated.

## 5.5 The Popularity Baseline

<!-- source: thesis/analysis/out/popularity_baseline.txt, popularity_baseline_global.csv, popularity_baseline_tests.csv, popularity_parity_stratified.csv, popularity_parity_within-category.csv -->

The baseline ranks kinases by substrate count with no embedding, no features
and no classifier, at parity with the models on training information and
candidate set.

**Table 5.2.** The popularity baseline and the models over the 6,894 rankable
trials.

| Method | n | Median adjusted rank | Hit@20 |
|---|---|---|---|
| **Popularity baseline, parity-corrected** | 6,894 | **25.0** | **45.1%** |
| Popularity baseline, pre-parity variant | 6,894 | 26.0 | 44.5% |
| Generic, spectral | 6,894 | 79.0 | 10.6% |
| Liver FC, spectral | 6,894 | 74.0 | 22.0% |
| Generic, node2vec seed-averaged | 6,894 | 174.3 | |
| Liver FC, node2vec seed-averaged | 6,894 | 158.3 | |

Paired against each model over the same trials the baseline wins decisively,
at rank-biserial from -0.686 against liver fold-change spectral to -0.873
against generic node2vec, all four significant at a Holm-adjusted p of zero to
machine precision. Appendix Table F.5 gives the pairings. The pre-parity
variant is listed because it is the one whose per-trial ranks were saved and
therefore the one Figure 5.3 plots; it had a 2.11-fold information advantage,
counting substrates over all 14,596 known edges and not the 6,909 training
edges, and is nonetheless the weaker of the two.

**Figure 5.3.** Distribution of adjusted rank for the popularity baseline and for each model, as empirical cumulative distribution functions over the 6,894 trials, with the Hit@20 cutoff marked.

Stratifying by substrate-count category reverses the direction for poor
kinases on global rank, with rank-biserial between +0.48 and +0.81 in the
models' favor. The baseline's advantage comes from rich kinases, which is
what a substrate-count prior is built to be good at, and the models retain an
advantage precisely where the annotation prior has nothing to say, which is
the part of the problem that matters for the motivation in Chapter I.

## 5.6 The Mechanism: The Ranking Is Graph Degree

<!-- source: thesis/analysis/out/relational_only/degree_rank.txt, degree_rank_{network}.csv, spectral_spectrum.txt, spectral_nullspace.txt, spectral_fix.txt, degree_composition.csv -->

A kinase's mean within-site rank was regressed on its degree in the embedding
graph, which excludes the `phosphorylates` relation and therefore carries no
direct label information. Under the spectral embedding on a context network,
degree predicts the rank almost exactly, at Spearman **-0.9995** for control
and -0.9973 for liver fold change, with R squared above 0.96, while substrate
count, the baseline's only input, reaches only -0.44. The ranking is therefore
not the annotation prior but a connectivity prior that resembles one. Under
node2vec the same correlations are -0.32 to -0.44. Appendix Table F.6 gives
all six combinations.

**Figure 5.4.** Mean within-site rank against embedding-graph degree, one panel per network, spectral and node2vec overlaid, with the Spearman coefficient annotated per panel.

Degree enters the embedding through the defect described in Section 4.2.3. The
implementation requested 33 eigenvectors and discarded one, which is correct
only for a connected graph, and the embedding graphs had 34, 116 and 122
connected components of size two or more, and of 72 eigenvalues computed for them, 13, 18 and 17 were numerically zero, below 1e-6. Null vectors restricted to
the giant component are scalar multiples of the square root of degree, and the
null dimensions placed in the embedding regress on it at **R squared = 1.0000**, against
0.0011 for generic's informative dimensions. Retaining only eigenvectors with
eigenvalue above 1e-6 leaves **0 of 32** dimensions correlated with degree.

Degree itself largely reflects pathway annotation. Of the edges touching a candidate kinase,
excluding the prediction target, 95.5% are pathway edges (Table 5.3).

**Table 5.3.** Edges touching a candidate kinase, by relation, excluding the
prediction target.

| Relation | Edges | Share |
|---|---|---|
| `protein_same_pathway` | 273,279 | **95.5%** |
| `ppi_high_confidence` | 11,115 | 3.9% |
| `has_site` | 1,824 | 0.6% |
| `dephosphorylates` | 1 | 0.0% |

The chain is therefore complete: pathway annotation breadth determines degree,
degree is placed as a third to a half of the spectral embedding through the undiscarded null space and the resulting ranking is degree-ordered. That
single mechanism accounts for the null reproducing the result, for site
invariance, for the popularity baseline's strength and for the hub behavior.

### 5.6.1 The Site Embeddings Are Collapsed

<!-- source: thesis/analysis/out/relational_only/embedding_geometry.txt, corr_edge_variants.txt -->

A second measurement explains why no feature layout can recover site
specificity from these embeddings. The share of site-embedding magnitude
common to all 3,228 sites is **0.9160** under the liver network against 0.1239
under generic, and the median share of the Hadamard feature block that is a
per-kinase constant is 95% under liver against 47 under generic. The
collapse survives both repairs applied to the null space, leaving liver at
0.8882.

The cause is the correlation edges and it is reversible. Varying the threshold
moves site commonality from 0.8882 at the current 80th percentile to **0.3685**
at the top quarter by absolute correlation, while keeping all 3,228 sites and
widening the spectral gap from 3.68e-03 to 8.08e-03. A magnitude threshold is
the right filter: a sample-size floor strands sites detected in few samples,
dropping 699 at the strictest setting, and a false discovery control removes
only 13% of edges because 86.7% of the already-thresholded
pool passes it. Appendix Table F.7 gives the six variants, and Section 7.2
carries this forward as a recommendation.

## 5.7 Negative Sampling

<!-- source: thesis/analysis/out/negative_sampling_audit.txt, negative_sampling_audit.csv; random_negatives/randneg_compare.txt, randneg_vs_original.csv, randneg_context_effect.csv, randneg_site_dependence.csv, randneg_vs_popularity.csv -->

The negative sampler truncates an ordered candidate list instead of sampling
it, so only **55 of 420** candidate kinases are ever used as a negative and
87.0% of those scored never are. A rerun with uniform random
negatives, six leave-one-out runs and 7.06 hours of logged compute, settles what that costs. With
all 420 kinases used as negatives the generic network moves from a median
adjusted rank of 79 to 74 and the liver network barely moves, the context
effect shrinks from +0.380 to +0.283, site invariance gets **worse** with eta
squared rising from 0.9997 to 1.0000 and the baseline's global advantage is
unchanged at -0.742 against -0.758.

Four results are therefore known not to be sampler artifacts: the
fixed global ordering, the baseline's strength, the models' advantage on poor
kinases and the trial-level context effect. The sampler defect is real and it
is not the explanation for anything in Experiment 1.

## 5.8 KSEA and the Rankings

Two results concern KSEA on the Experiment 1 workbook. Under a
two-tailed test, **12 of 64** scoreable kinases reach an adjusted p below 0.05,
not the 17 of 64 obtained by applying a one-tailed test to the absolute score. KSEA and the model rankings do not nominate disjoint kinase sets: the sets
overlap in 0, 1 and 3 kinases at the top ten, twenty and fifty cutoffs, against
0.56, 1.50 and 3.56 expected by chance, with no significant depletion in any of
the six comparisons tested. The two methods nominate few kinases in common,
but no more rarely than chance, which follows from both nominating small sets
from a large pool.

## 5.9 Summary of Experiment 1

Of the four controls defined in Section 4.7, two failed outright and one
returned a result that removes the interpretation instead of supporting it.

**Table 5.4.** The Experiment 1 controls and the outcome of each.

| Control | Outcome |
|---|---|
| degree-preserving null | **failed.** 95.8 to 96.2% identical ranks; 100% of the necroptosis shift; within-category shifts correlate with the null at r = 0.9944 |
| seed control, node2vec | **failed.** Seed noise of 0.373 exceeds the context effect of 0.249; six runs give five distinct top kinases |
| popularity baseline | **model loses.** Median 25.0 against 74.0, Hit@20 45.1 against 22.0% |
| site dependence | **effect removed.** eta squared 0.9997; median per-kinase rank SD about 1 across 3,228 sites |

Eight conclusions that the Experiment 1 rankings and analyses might appear to
support do not survive this evidence: a network difference read from single-seed node2vec comparisons, the dominance of a few kinases at the top rank as a property of the method and not of one seed, the necroptosis cluster as a liver-specific result, the statement that the spectral embedding halves the median rank as a per-kinase effect, the KSEA figure of 17 of 64 significant kinases under a one-tailed convention applied to absolute scores, the attribution of a runtime difference to a batching parameter, the claim that the correlation threshold preferentially admits low-sample pairs and TTK as a kinase whose shift the null failed to reproduce. Two general statements about spectral embedding also fail on these data: that the normalized Laplacian penalizes high-degree nodes by construction and that spectral embeddings do not share node2vec's hub bias. Section 7.1.2 lists them.

The four controls agree on one reading, and Section 5.6 identifies the
mechanism behind it: the context edges acted through node degree and not
through which sites they connect, and degree reached the ranking through the
undiscarded Laplacian null space and through a per-kinase constant in the
features. Experiment 2 addresses each part of that mechanism. It repairs the
embedding, builds two graphs on one shared node set and, as Section 5.11
reports, removes the per-kinase constant from the features.

## 5.10 The Experiment 2 Graphs and the Seed Control

The Experiment 2 graphs are those of Chapter III: 32,523 nodes shared by both,
2,126,905 shared edges and 1,703,156 normal and 1,703,157 tumor
co-phosphorylation edges, overlapping in 13.1% of their site pairs. Each
embedding graph has 15 components with a giant component of 32,348 of 32,384
nodes. Every Experiment 2 result is computed on the strict set of Section
4.10.1, the 299 kinases detected in the cohort ranked at the 13,051 measured
sites, which hold 1,407 known PhosphoSitePlus kinase-site pairs.

The seed control passed for all three models. Embedding the healthy graph
twice, under seeds 42 and 7, gives a median shift of exactly zero for every one
of the 299 kinases under the embedding-feature, the motif-augmented and the
pair-only model alike. Under the pair-only model a single site of 13,051 has
any pair whose rank moves between the two seeds, and every other pair is
identical. The real comparison is far from that floor: between the healthy and
the cancer graph, the absolute rank change of a kinase at a site has a median
of 12 ranks and a 90th percentile of 57. The embedding therefore does not move the ranks, and the differences between
the healthy and the cancer rankings come from the graphs.

## 5.11 Site Specificity: From Embedding Features to Pair Features

The three Experiment 2 models differ only in their features (Section 4.4.2),
and Table 5.5 shows what that difference does to the ranking.

**Table 5.5.** Site specificity and recovery of known pairs for the three
Experiment 2 models, over all 13,051 measured sites and the 1,407 known pairs.
Ranks are among the 299 kinases; a random order gives a median rank of 150
and places 3.3% of known pairs in the top 10 and 6.7% in the top 20.

| Model | Graph | Distinct kinases in any top 10 | Median rank of known pairs | Known pairs in top 10 | Known pairs in top 20 |
|---|---|---|---|---|---|
| embedding-feature | healthy | 26 | 69 | 59 | 154 |
| embedding-feature | cancer | 27 | 63 | 55 | 176 |
| motif-augmented | healthy | 113 | 29 | 252 | 519 |
| motif-augmented | cancer | 90 | 32 | 231 | 444 |
| **pair-only** | **healthy** | **267** | **24** | **381** | **630** |
| **pair-only** | **cancer** | **261** | **25** | **345** | **626** |

Under the embedding-feature model only 27 of the 299 kinases ever reach the top
10 of the cancer graph at any of 13,051 sites, so a few kinases fill every
site's top 10. The same five kinases, TRPM7, CHEK2, LRRK2, MLKL and CHEK1, lead
every one of the eight focus sites of Section 5.16. Adding the motif feature
raises the count to 90 and halves the median rank of known pairs, but the
motif-augmented model still puts TRPM7, MAP3K20, CDK13 and NEK3 at the head of
almost every focus site. Section 4.4.2 gives the reason: in that model the
kinase-only term carries 99.3% of the variance of the score across kinases at a site in a 500-site sample of the cancer graph, and the cosine and motif terms 0.4%. Removing the kinase-only and
site-only terms brings the count to 261 in the cancer graph and 267 in the
healthy graph, so nearly every one of the 299 kinases is a top-10 prediction
somewhere, and the known pairs improve again, to a median rank of 25 with 345
of 1,407 in the top 10.

The structure of the shift between the two graphs changes in the same way
(Figure 5.5). For each kinase the percentage of sites at which it ranks better
in the cancer graph says whether its median shift is a uniform move or a
site-specific one. Under the motif-augmented model 227 of the 299 kinases
improve at 5% of sites or fewer or at 95% or more: each kinase moves up or down
at essentially every site together, which is what a per-kinase constant
produces. Under the pair-only model no kinase does, and the 10th to 90th
percentile range of the share is 37 to 57%. Under the embedding-feature model
11 kinases are at the extremes and the range is 19 to 79%.

**Figure 5.5.** Percentage of the 13,051 measured sites at which each of the 299 kinases ranks better in the cancer graph than in the healthy graph, for the three Experiment 2 models. A value near 0 or 100% means the kinase moves the same way at every site.

## 5.12 Recovery of Known Pairs

Under the pair-only model the known kinase of a known pair has a median rank of
24 of 299 in the healthy graph and 25 in the cancer graph, against 150 for a
random order. 381 of the 1,407 known pairs (27.1%) rank in the top 10 in the healthy graph and 630 (44.8%) in the top 20; in the cancer graph the figures are 345 (24.5%) and 626 (44.5%). These pairs are training labels, since the
predict-all regime scores every pair with one model trained on all known
pairs (Section 4.9), so the figures measure how well the model recovers the
biology it was given and not held-out accuracy. They are comparable across
the three models, which share the same training pairs, and they place the
pair-only model ahead of both ablations on every measure in Table 5.5.
Section 5.12.1 measures held-out accuracy directly.

### 5.12.1 Held-Out Evaluation

Five-fold cross-validation over the same 1,407 known pairs (Section 4.9)
gives the held-out accuracy of each model. Each pair is ranked by a model that
never saw it as a positive label, and Table 5.6 sets the held-out figures next
to the training-recovery figures of Table 5.5.

**Table 5.6.** Held-out accuracy of the three Experiment 2 models by five-fold
cross-validation over the 1,407 known pairs, with the training-recovery median
rank for comparison. Ranks are among the 299 kinases. MRR is the mean
reciprocal rank.

| Model | Graph | Median rank, training | Median rank, held out | Top 10, held out | Top 20, held out | MRR, held out |
|---|---|---|---|---|---|---|
| embedding-feature | healthy | 69 | 68 | 59 (4.2%) | 159 (11.3%) | 0.028 |
| embedding-feature | cancer | 63 | 62 | 55 (3.9%) | 175 (12.4%) | 0.029 |
| motif-augmented | healthy | 29 | 29 | 250 (17.8%) | 518 (36.8%) | 0.054 |
| motif-augmented | cancer | 32 | 32 | 233 (16.6%) | 445 (31.6%) | 0.056 |
| **pair-only** | **healthy** | **24** | **24** | **379 (26.9%)** | **627 (44.6%)** | **0.110** |
| **pair-only** | **cancer** | **25** | **25** | **342 (24.3%)** | **627 (44.6%)** | **0.097** |
| random order | | | 150 | 3.3% | 6.7% | 0.021 |

The held-out figures match the training figures to within one rank of median
for every model and graph, and the pair-only model keeps its lead on every
measure. Under the pair-only model 84% of held-out pairs in the healthy graph
and 77% in the cancer graph keep exactly their training rank, and no pair moves
by more than 4 ranks. The reason is that the known pairs never enter the
embedding, whose phosphorylates edges are removed before it is fitted, and a
fold removes about 280 of the 14,596 positive labels from a classifier with
three coefficients. The training-recovery figures are therefore not inflated
by memorization of the labels.

The pair-only model's lead in median rank holds within every annotation
stratum, but every model ranks the pairs of less annotated kinases worse
(Table B.3). Most known pairs belong to rich kinases, 1,265 of 1,407, whose
held-out median rank under the pair-only model is 22 in the healthy graph and
23 in the cancer graph. The 119 pairs of average kinases have medians of 44 and
52, and the 23 pairs of poorly annotated kinases have medians of 102 and 69,
against 207 and 191 under the embedding-feature model. A pair of a poorly
annotated kinase is still ranked well above random, but far below a pair of a
rich one.

## 5.13 The Tumor Shift Against Fifty Nulls

Under the pair-only model the median absolute median shift of a kinase between
the healthy and the cancer graph is 3 ranks, and the median of its largest
absolute null shift over the 50 rewirings is 12. Most kinases therefore move
less between the two real graphs than between the healthy graph and a
degree-preserving rewiring of the tumor edges. 32 kinases beat every one of
the 50 nulls. Of these, 3 have a degenerate null, with all 50 null shifts equal,
and are held out of the z test, AKT2, CLK3 and SMG1; 6 fail the Holm-corrected
z test, GRK2, GRK5, IRAK4, PIP4K2A, PRKG1 and STK10; and **23 are candidates**
(Figure 5.6). Five further kinases with degenerate nulls do not beat every null.

**Figure 5.6.** Absolute real median shift of each of the 299 kinases under the pair-only model against the largest absolute median shift over the 50 degree-preserving nulls, on symmetric-log axes. Candidates lie above the identity line and pass the Holm-corrected z test.

Of the 23 candidates, 9 gain predicted relevance in tumor and 14 lose it, and
22 are catalytic. The exception, FAM20C, is flagged only because UniProt
annotates no domain for it (Section 4.10.6). By annotation stratum, 8 of 108 poor kinases are candidates (7.4%), 10 of 94 average kinases (10.6%) and 5 of 97 rich kinases (5.2%), so poorly annotated kinases are not under-represented.
Eleven of the 23 are detected in the cohort both as protein and as
phosphosite, eight as protein only and four as phosphosite only. Table 5.7
lists them.

**Table 5.7.** The 23 pair-only candidates, ordered by margin and then by
absolute median shift. A negative shift means a better rank in tumor. Margin
is the absolute median shift minus the largest absolute null shift over 50
nulls. Holm is the Holm-adjusted p of the z test; 0.000 is below 0.0005.

| Kinase | Median shift | Sites improved | Null maximum | Margin | Holm | Stratum | Detected by |
|---|---|---|---|---|---|---|---|
| GAK | -9 | 60.3% | 4 | 5 | 0.000 | poor | both |
| MAP3K3 | +9 | 36.3% | 4 | 5 | 0.000 | average | phospho |
| CDK16 | +8 | 33.5% | 3 | 5 | 0.000 | poor | both |
| TNIK | -9 | 57.0% | 5 | 4 | 0.000 | poor | both |
| FLT1 | +7 | 35.2% | 3 | 4 | 0.000 | average | protein |
| AAK1 | -6 | 58.5% | 2 | 4 | 0.000 | poor | both |
| FAM20C | -5 | 59.1% | 1 | 4 | 0.000 | average | both |
| CSF1R | +17 | 39.9% | 14 | 3 | 0.000 | poor | both |
| PRKACB | +7 | 35.8% | 4 | 3 | 0.044 | average | protein |
| MAP4K5 | +6 | 34.4% | 3 | 3 | 0.000 | poor | both |
| AXL | +5 | 37.3% | 2 | 3 | 0.000 | average | protein |
| CSK | +5 | 41.0% | 3 | 2 | 0.000 | average | protein |
| ROCK1 | -4 | 56.4% | 2 | 2 | 0.000 | rich | both |
| RIPK2 | -3 | 55.8% | 1 | 2 | 0.000 | average | both |
| EIF2AK2 | +3 | 35.7% | 1 | 2 | 0.000 | rich | protein |
| PIK3C2A | +11 | 40.4% | 10 | 1 | 0.027 | poor | phospho |
| MAP3K11 | -6 | 57.4% | 5 | 1 | 0.000 | average | both |
| FGR | +6 | 36.9% | 5 | 1 | 0.001 | average | both |
| CDKL5 | -5 | 56.0% | 4 | 1 | 0.000 | rich | phospho |
| HCK | +5 | 37.1% | 4 | 1 | 0.000 | rich | protein |
| PDK4 | +4 | 36.4% | 3 | 1 | 0.000 | poor | protein |
| MAP3K1 | -3 | 55.8% | 2 | 1 | 0.038 | average | phospho |
| DAPK3 | +2 | 39.3% | 1 | 1 | 0.000 | rich | protein |

The shifts are small. The largest median shift is 17 ranks, for CSF1R, and the
margins over the strongest null run from 1 to 5 ranks. A candidate improves or
worsens at 34 to 60% of sites, not at all of them, so each is a consistent,
modest tendency over thousands of sites and not a large move at a few. The
margins are upper bounds at fifty nulls (Section 4.10.3), and a candidate
whose margin is one rank would be lost to a single further null that came out
one rank larger.

## 5.14 Candidates Depend on Model Design

The same rule over the same fifty nulls was applied to each of the three
models, and the candidate lists barely overlap (Table 5.8).

**Table 5.8.** The tumor shift under the three Experiment 2 models, each against its own fifty nulls. Shifts are paired: a kinase's rank difference is taken site by site and summarized by its median over sites.

| Measure | Embedding-feature | Motif-augmented | Pair-only |
|---|---|---|---|
| median absolute median shift | 12 | 31 | 3 |
| median largest absolute null shift | 32 | 111 | 12 |
| kinases at 5% or less, or 95% or more, of sites improved | 11 | 227 | 0 |
| beat every null | 66 | 12 | 32 |
| degenerate null | 20 | 0 | 8 |
| **candidates** | **60** | **5** | **23** |
| gained relevance in tumor | 34 | 2 | 9 |
| non-catalytic candidates | 7 | 2 | 1 |
| candidates, poor / average / rich | 27 / 19 / 14 | 3 / 1 / 1 | 8 / 10 / 5 |

The motif-augmented model's five candidates are MKNK1, MLKL, TGM2, PHKA1 and
CDK1, and its two that gain relevance in tumor, TGM2 and PHKA1, are both
non-catalytic. None of the five is a pair-only candidate. Of the 60
embedding-feature candidates, 3 are pair-only candidates, CSF1R, GAK and
MAP3K11, and all three shift in the opposite direction under the two models;
8 of the 60 beat every pair-only null. The strongest embedding-feature
candidates do not survive: MYLK, the first by margin with a median shift of
-116 ranks, shifts by -17 under the motif-augmented model and is not a
candidate under either later model, and EEF2K and GAK reverse sign.

This result concerns the measurement as well as the kinases. A
kinase-level shift is the sum of a per-kinase constant and a site-dependent
part, and under the two ablations the constant dominates (Section 5.11), so
their candidate lists record how a fixed ordering of kinases moved between two
fitted models. The pair-only model removes the constant, and what is left is
smaller, at a median absolute shift of 3 ranks against 12 and 31, and is
measured against a null that is smaller in proportion. A kinase-level
candidate list from this kind of pipeline therefore depends on the feature
design as much as on the graphs, and should be reported with the design that
produced it.

## 5.15 Top-K Gain

Top-K gain counts, for each kinase, the sites at which it enters or leaves the
top K between the healthy and the cancer graph (Section 4.10.5). Under the ablations it has little to count, because few kinases ever reach a top K: under the embedding-feature model 297, 279 and 254 of the 299 kinases have a degenerate null at K = 5, 10 and 20.

**Table 5.9.** Top-K gain under the three models: kinases reaching the top K at
any site in either graph, and candidates by the null rule applied to the
absolute gain.

| K | Embedding-feature: any top K / candidates | Motif-augmented: any top K / candidates | Pair-only: any top K / candidates | Pair-only candidates that are also shift candidates |
|---|---|---|---|---|
| 5 | 7 / 0 | 68 / 6 | 264 / 38 | 3 |
| 10 | 32 / 5 | 139 / 9 | 272 / 39 | 6 |
| 20 | 61 / 5 | 205 / 13 | 286 / 38 | 9 |

Under the pair-only model almost every kinase reaches a top K somewhere, and 38
to 39 kinases pass the rule at each K. The largest gains in tumor at K = 20
belong to MAP3K20, LATS1, OXSR1, GAK and TAOK2, each entering the top 20 at
more than 1,100 additional sites, and the largest losses to CDK12, CDK16, PKN1
and PKN2, each leaving it at more than 1,000. Only 3, 6 and 9 of these are also
shift candidates. The two measures answer different questions: the median
shift summarizes a kinase's position over all 13,051 sites, while top-K gain
counts only the sites where it crosses a cutoff, so a shift of one or two ranks
near the cutoff at many sites produces a large gain. Top-K gain is therefore
informative under the pair-only model, where the head of the ranking varies by
site, and it is read beside the median shift and not in place of it.

## 5.16 Focus Sites

Eight focus sites selected for this thesis were examined individually: NPM1
S254, T199 and S70, SQSTM1 T269 and S272, TOP2A S1106, TPX2 S738 and MCM2 S139.
Table 5.10 gives the rank of every known PhosphoSitePlus kinase of these sites
that is among the 299 ranked kinases. NPM1 S254 and TOP2A S1106 have none.

**Table 5.10.** Ranks of the known kinases at the focus sites, out of 299, with
1 the best. The pair-only ranks are given for both graphs; the ablations are
given for the cancer graph.

| Site | Known kinase | Pair-only, healthy | Pair-only, cancer | Motif-augmented, cancer | Embedding-feature, cancer |
|---|---|---|---|---|---|
| NPM1 S70 | CDK2 | 1 | 1 | 17 | 17 |
| NPM1 S70 | CDK1 | 3 | 2 | 23 | 18 |
| NPM1 T199 | CDK2 | 11 | 8 | 26 | 20 |
| NPM1 T199 | CDK1 | 19 | 14 | 35 | 18 |
| NPM1 T199 | CDK6 | 20 | 17 | 13 | 57 |
| NPM1 T199 | MAP3K8 | 176 | 176 | 238 | 93 |
| SQSTM1 S272 | CDKL5 | 5 | 3 | 33 | 222 |
| SQSTM1 S272 | MAPK13 | 9 | 12 | 17 | 128 |
| SQSTM1 S272 | CDK1 | 51 | 42 | 47 | 14 |
| SQSTM1 T269 | CDKL5 | 84 | 68 | 100 | 221 |
| SQSTM1 T269 | MAPK13 | 69 | 87 | 38 | 129 |
| SQSTM1 T269 | CDK1 | 148 | 139 | 110 | 14 |
| MCM2 S139 | CSNK2A1 | 1 | 2 | 4 | 45 |
| MCM2 S139 | CDK2 | 119 | 108 | 88 | 17 |
| MCM2 S139 | CDK7 | 138 | 150 | 109 | 55 |
| TPX2 S738 | CDK1 | 6 | 17 | 31 | 49 |

Under the pair-only model, CDK2 ranks first and CDK1 second at NPM1 S70 in the
cancer graph, CSNK2A1 second at MCM2 S139 and CDKL5 third at SQSTM1 S272. The
improvement over the ablations is not uniform: CDK1 at SQSTM1 T269 and S272,
CDK2 and CDK7 at MCM2 S139 and MAP3K8 at NPM1 T199 rank better under the
embedding-feature model, which placed CDK1 at 14 at both SQSTM1 sites because
CDK1 ranked near the top at every site. Of the 16 pairs, 11 rank better under the pair-only model in the cancer graph than under the embedding-feature model and 5 worse.

The tops of the rankings at these sites now differ from site to site. Under
the pair-only model the cancer top five are CDK2, CDK1, CDK6, MTOR and CDK18 at
NPM1 S70; FAM20C, DYRK1A, CDKL5, CDK4 and STK16 at SQSTM1 S272; CDKL5, CDK18,
MAPK1, MAPK3 and MAPK14 at TPX2 S738; and GRK5, CSNK2A1, MAP3K8, GRK6 and PLK1
at TOP2A S1106. Under the motif-augmented model TRPM7 and MAP3K20 head all
eight sites, and under the embedding-feature model TRPM7, CHEK2, LRRK2, MLKL
and CHEK1 fill the top five of all eight.

## 5.17 The RokaiXplorer Activity Check

RokaiXplorer scores 162 kinases at a minimum of two substrates and 234 at a
minimum of one. At two substrates 148 of the 162 are significant at FDR 0.1,
so kinases are read by their z score. The largest z scores are CDK2 at 64.05, CDK1 at 63.94 and CDC7 at 42.67, all up in tumor, and the most negative are CAMK2G at -29.67, PRKCZ at -28.44 and PRKG2 at -27.33. CDKL5 has the highest activity of any kinase, +0.448, at a z score of 24.15. The export at a minimum of one substrate lists RET
twice, under its canonical accession and under an isoform, and the row with
more substrates is kept.

Of the 23 pair-only candidates, RokaiXplorer scores 6 at a minimum of two
substrates and 12 at a minimum of one. At two substrates 2 of the 6 agree in
direction with the tumor shift, CDKL5 and HCK, and 4 disagree, CDK16, PRKACB,
ROCK1 and EIF2AK2. At one substrate 5 of the 12 agree, RIPK2, FGR, CDKL5, HCK
and MAP3K1. Agreement is therefore no better than an even split, which is
expected when the two tests measure different things: RokaiXplorer reads a
kinase's activity from the abundance of its substrates, while the tumor shift
reads where the co-phosphorylation network places the kinase among 299 at each
site. CDKL5 is the one candidate scored strongly by both, and Section 5.21
examines it.

## 5.18 Activity from Known and Motif-Predicted Substrates

The two activity estimates of Section 4.11.2 score 118 kinases from their
curated PhosphoSitePlus substrates and 243 from their motif-predicted
substrates, and 108 kinases are scored both ways. Only 8 of the 118 reach
Benjamini-Hochberg significance with curated substrates, against 203 of the
243 with motif-predicted substrates,
because a motif-predicted substrate set is far larger than a curated one.

Of the 108 kinases scored both ways, **41 change direction** between the two
estimates, and **39 of those 41** have an absolute curated-substrate z below 1.96 (Figure
5.7). A kinase's inferred activity therefore depends on which substrates are
attributed to it, but the changes of direction fall almost entirely on
kinases whose curated substrates gave no significant signal to begin with.
Of the 20 kinases whose curated-substrate z is at least 1.96 in absolute value,
18 keep their direction with motif-predicted substrates. Of the 23 pair-only candidates, 4 are scored both ways and
2 of them change direction.

**Figure 5.7.** Kinase activity from curated PhosphoSitePlus substrates against activity from motif-predicted substrates with a Kinase Library percentile of at least 90, as KSEA z scores, with the 1.96 lines dashed. The eight kinases that change direction with the largest absolute motif-predicted-substrate z are labeled.

## 5.19 Kinase Expression

Of the 299 ranked kinases, 262 are identified in the coverage-filtered protein
table, and 219 of them differ between tumor and normal at a
Benjamini-Hochberg adjusted p below 0.05, 113 up and 106 down. In the RNA-seq
table 294 are identified and 235 differ, 127 up and 108 down. Protein and RNA
fold changes agree, at a Spearman correlation of 0.753 over the 257 kinases
measured in both. Of the kinases with measured phosphosites of their own, 206
kinases with 597 sites, 188 have at least one site that differs. With about
155 samples per group most measured genes differ, so expression separates
little.

Among the 23 candidates, protein is measured for 19, of which 18 differ, and
RNA for all 23, of which 19 differ. Expression is a condition for a kinase's
activity to change and does not show that it did, so these figures say that
the candidates are expressed and regulated in this cohort and nothing more.

## 5.20 Differential Phosphosites

An analysis independent of the graph and the model was run on the
phosphosites themselves (Section 4.11.4). Of the 13,051 measured sites, 10,663
differ between tumor and normal at a Benjamini-Hochberg adjusted p below 0.05,
and **1,854** also have an absolute log2 fold change of at least 1, 742 up in
tumor and 1,112 down. The paired t test that matches columns by position gives
1,850 differential sites; 1,849 are differential under both tests, 5 under the
Welch test only, whose paired fold change falls just below 1 and 1 under the paired test only, and no site changes direction. Matching the columns therefore leaves the differential set almost unchanged. Appendix C describes the deliverable file.

## 5.21 Case Study: CDKL5 at SQSTM1 S272

SQSTM1, the autophagy receptor p62, carries two neighboring sites, T269 and
S272, whose known kinases in PhosphoSitePlus are CDK1, CDKL5, MAPK12 and
MAPK13. Both sites rise in tumor, S272 by 1.58 log2 units at an adjusted p of
2.9e-30 and T269 by 1.94 at 3.1e-37. MAPK12 is not among the 299 detected
kinases.

Four observations bear on CDKL5 at S272.

- **The site-level rank.** Under the pair-only model CDKL5 ranks fifth of 299
  at S272 in the healthy graph and third in the cancer graph. Its Kinase
  Library percentile at S272 is 91.4, against 73.6 at T269, where it ranks 84
  and 68. The embedding-feature model placed it at 215 and 222 at S272.
- **The kinase-level shift.** CDKL5 is a pair-only candidate. It gains
  predicted relevance in tumor, with a median shift of -5 ranks over the
  13,051 sites and a better rank in tumor at 56.0% of them, and its margin
  over the strongest null is 1 rank at a Holm-adjusted p of 0.0004.
- **Activity.** RokaiXplorer gives CDKL5 the highest activity of any kinase at a minimum of two substrates, +0.448, up in tumor, at a z score of 24.15. The
  score rests on five substrate sites, all up in tumor and all known CDKL5
  sites, two of which are T269 and S272.
- **Literature.** Thinwa et al. (2024) report that CDKL5 binds p62 directly
  and phosphorylates it at T269 and S272, in antiviral autophagy in neurons.

The four agree in direction: the site rises, the kinase's inferred activity rises and the network ranks the kinase near the top at the site and better in
tumor than in normal. Under the embedding-feature model the same kinase lost predicted relevance in tumor, with a median shift of +12 ranks, and ranked in the bottom third at the site, so
the agreement is a property of the pair-only model. Two qualifications apply.
The RokaiXplorer score and the site's own rise share two of the five
substrate sites, so they are not independent observations. The site change is also not corrected for the abundance of p62 protein, which is upregulated in the development of hepatocellular carcinoma (Umemura et al., 2016).

## 5.22 Non-Catalytic Kinases

Twenty-eight of the 435 candidate kinases are flagged non-catalytic (Section
4.10.6). Among the pair-only candidates only FAM20C is flagged, and FAM20C is a
genuine protein kinase that the rule marks only for a missing domain
annotation. The ablations are more exposed: 7 of the 60 embedding-feature
candidates are flagged, BCR, BLVRA, KHK, PCK1, PIK3R1, PRKAG2 and STK19, and
both motif-augmented candidates that gain relevance in tumor, TGM2 and PHKA1,
are. The pair-only model's motif-missing feature contributes here: 56 of the
299 ranked kinases have no Kinase Library matrix, 30 of them flagged catalytic and 26 not, and the negative weight on the missing indicator demotes all of them at every site.

## 5.23 Alternatives Not Adopted

**Pathway nodes.** Replacing the pathway cliques by pathway nodes (Section
4.12.1) was tested on 500 measured sites of the cancer graph, of which 56 known
pairs fall among the 299 ranked kinases.

**Table 5.11.** Pathway nodes against pathway cliques on 500 measured sites of
the cancer graph.

| Features | Pathway encoding | Distinct kinases in any top 10 | Median rank of known pairs | Known pairs in top 10 | Known pairs in top 20 |
|---|---|---|---|---|---|
| embedding features | cliques | 18 | 55.0 | 4 | 15 |
| embedding features | pathway nodes | 11 | 59.5 | 6 | 9 |
| embedding and motif features | cliques | 63 | 23.0 | 13 | 25 |
| embedding and motif features | pathway nodes | 38 | 26.0 | 2 | 20 |

Pathway nodes made the ranking less site-specific under both feature sets, and
with the motif feature they also worsened the recovery of known pairs. Under
pathway nodes alone the same phosphoinositide 3-kinase and MAP kinase hubs,
PIK3CA, PIK3R1, MAPK3, MAPK1 and SRC among them, fill the top 10 of the focus
sites. Pathway cliques were therefore kept.

**Residual2Vec.** Both forms of Residual2Vec (Section 4.12.2) failed the seed
control, so neither could be used for the comparison.

**Table 5.12.** The seed control for the spectral embedding and for Residual2Vec: the healthy graph embedded twice under seeds 42 and 7. Shifts here are unpaired: the difference between a kinase's two median ranks. This is why the spectral row, which is the embedding-feature model, shows 15 where the paired measure of Table 5.8 shows 12.

| Embedding | Kinases | Seed control: kinases flagged | Seed control: median absolute shift | Healthy against cancer: median absolute shift |
|---|---|---|---|---|
| spectral | 299 | 0 | 0 | 15 |
| Residual2Vec, stochastic gradient | 299 | 299 | 65 | 80 |
| Residual2Vec, stochastic gradient | 432 | 432 | 102 | 110 |
| Residual2Vec, matrix factorization | 432 | 432 | 42 | not run |

Rerunning the stochastic-gradient form on the same graph moves a kinase's
median rank by 65 ranks against 80 between the healthy and the cancer graph, so
a tumor shift cannot be told apart from rerunning the same graph; under the
candidate rule with twenty nulls it gives 14 kinases that beat every null and
no candidate. The matrix-factorization form is more stable, at a median seed
shift of 42, but its ranks under the two seeds correlate at a Spearman
coefficient of only 0.716 and agree exactly for 1.4% of pairs. The remaining
seed dependence comes from the block approximation, whose blocks are refitted
for every graph, so fixing its seed would not remove it from a comparison
between two graphs. The healthy-versus-cancer comparison and its nulls were
therefore not run with it.

## 5.24 Summary of Results

**Table 5.13.** The controls of both experiments and the outcome of each.

| Control | Pipeline | Outcome |
|---|---|---|
| degree-preserving null | Experiment 1, leave-one-out | failed, 95.8 to 96.2% identical ranks |
| seed control | Experiment 1, node2vec | failed, noise 0.373 against effect 0.249 |
| popularity baseline | Experiment 1, all models | model loses, 25.0 against 74.0 |
| site dependence | Experiment 1, spectral on context | effect removed, eta squared 0.9997 |
| seed control | Experiment 2, spectral, all three models | **passed, 0 of 299** |
| site specificity | Experiment 2, pair-only | **passed**, 261 of 299 kinases reach a top 10; no kinase moves uniformly |
| degree-preserving null, per kinase | Experiment 2, pair-only | 32 of 299 beat all 50 nulls; 23 candidates, margins 1 to 5 ranks |
| seed control | Experiment 2, Residual2Vec | failed, 299 of 299 flagged |

**Table 5.14.** What each research question returned.

| Question | Answer |
|---|---|
| Does adding liver co-phosphorylation change the predicted ranking? | Yes. Between the Experiment 2 healthy and cancer graphs a kinase's rank at a site changes by a median of 12 ranks under the pair-only model, against a seed control of zero. |
| Does any such change survive the controls? | In Experiment 1, no: the null reproduces 96% of ranks and the ranking is graph degree. In Experiment 2, for a minority of kinases: 23 of 299 beat all 50 degree-preserving nulls and pass a Holm-corrected z test, by margins of 1 to 5 ranks, and the list depends on the feature design. |
| Can the pipeline nominate validation candidates? | Yes, at two levels. 23 kinases with small, consistent tumor shifts, and site-level predictions that recover known pairs, CDKL5 at SQSTM1 S272 with RokaiXplorer and the site's own rise in agreement. Separately, 1,854 differential phosphosites computed from the measurements alone. |
