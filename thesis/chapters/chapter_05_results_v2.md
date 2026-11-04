# CHAPTER V: RESULTS

> Draft 2026-11-03. Supersedes `chapter_05_experiments_and_results.md`, which it
> absorbs and reorganises into four parts. Every number carries the artefact it
> came from in an HTML comment. Where a figure does not yet exist it is marked
> and its data source is named.

This chapter has four parts. Part A evaluates the original pipeline and reports
the controls it failed, which is retained as a validation study because it is
the finding that reorganised the project. Part B reports the rebuilt graphs and
the reproducibility work that made a sound comparison possible. Part C reports
the three validation tests. Part D reports the single candidate the pipeline
nominates and what that candidate rests on.

Results are stated before they are interpreted. Where a reading is offered it
is labelled as such, and Chapter VI carries the extended discussion.

---

# PART A. EVALUATION OF THE ORIGINAL PIPELINE

Part A concerns the earlier four-network design, in which a context-free
generic graph was compared with three liver-derived variants built from the
control samples, the tumour samples and their fold-change ratio. All runs use
the frozen multi-kinase trial set of 6,909 trials over 2,459 sites, of which
6,894 are rankable in every run. Eight runs were produced, four networks by two
embeddings, and their integrity was verified before any comparison: identical
trial indices, identical held-out kinase per index, identical unrankable set of
fifteen, and 355 distinct held-out kinases.

<!-- source: thesis/analysis/out/verify_tests.txt, section V5 -->

## 5.1 The Four-Network Comparison

### 5.1.1 Trial Level

<!-- source: thesis/analysis/out/stat_tests.txt, section 1; stat_tests_trial_level.csv -->

All ten paired contrasts in the family reach significance after Holm
correction over the 6,894 trials.

| Contrast | Median A | Median B | Paired diff | Rank-biserial | p (Holm) |
|---|---|---|---|---|---|
| Generic vs Control, node2vec | 188.0 | 166.5 | 16.0 | +0.175 | 5.53e-36 |
| Generic vs Cancer, node2vec | 188.0 | 174.0 | 2.0 | +0.037 | 0.0085 |
| Generic vs Liver FC, node2vec | 188.0 | 165.0 | 7.0 | +0.249 | 3.21e-70 |
| Generic vs Control, spectral | 79.0 | 74.0 | 6.0 | +0.391 | 1.95e-172 |
| Generic vs Cancer, spectral | 79.0 | 74.0 | 6.0 | +0.380 | 6.77e-163 |
| Generic vs Liver FC, spectral | 79.0 | 74.0 | 6.0 | +0.380 | 1.40e-162 |
| Generic node2vec vs Generic spectral | 188.0 | 79.0 | 81.5 | +0.508 | 1.08e-291 |
| Control node2vec vs Control spectral | 166.5 | 74.0 | 73.0 | +0.626 | 0.0 |
| Cancer node2vec vs Cancer spectral | 174.0 | 74.0 | 92.0 | +0.640 | 0.0 |
| Liver FC node2vec vs Liver FC spectral | 165.0 | 74.0 | 67.0 | +0.583 | 0.0 |

Taken at face value these are the results the project reported for most of its
duration. Adding liver context improves the median adjusted rank, and the
spectral embedding improves it by more than context does. Under the spectral
embedding the three context networks are indistinguishable from each other, all
at a median of 74.

### 5.1.2 Kinase Level

<!-- source: thesis/analysis/out/stat_tests.txt, section 2; stat_tests_kinase_level.csv -->

Aggregating each held-out kinase's trials to one value per kinase, n = 355,
changes the picture. None of the three node2vec context contrasts is
significant, with Holm-adjusted p at 1.0000 in all three and rank-biserial
between +0.007 and +0.022. The three spectral context contrasts are
significant and point the other way, favouring the **generic** network with
rank-biserial between -0.232 and -0.247. None of the four embedding contrasts
is significant at the kinase level.

The two levels answer different questions. The trial level asks whether a
randomly chosen trial does better, and is dominated by the kinases with the
most trials. The kinase level asks whether a randomly chosen kinase does
better, and weights a kinase with three trials the same as one with two
hundred. They are complementary rather than contradictory, and no claim in this
thesis rests on the trial-level result alone.

### 5.1.3 How Similar Are the Context Networks?

<!-- source: thesis/analysis/out/t12_spearman.csv, t12_top10_overlap.csv -->

Under the spectral embedding the three context networks produce rank orderings
that correlate at Spearman 0.999, and their per-site top-ten leaderboards
agree on 57 to 99 per cent of entries depending on the pair. Correlation type,
which was the variable the four-network design was built to study, does not
differentiate the result.

## 5.2 Seed Variance Exceeds the Effect

<!-- source: thesis/analysis/out/seedvar_compare.txt, seedvar_compare.csv -->

Node2vec is refitted under three seeds, 42, 7 and 13, and the resulting
contrasts are placed beside the context contrast they are supposed to support.

| Family | Contrast | Median A | Median B | Paired diff | Rank-biserial |
|---|---|---|---|---|---|
| context effect | Generic seed 42 vs Liver FC seed 42 | 188.0 | 165.0 | 7.0 | **+0.249** |
| seed noise | Generic seed 42 vs Generic seed 13 | 188.0 | 148.0 | 17.0 | **+0.373** |
| seed noise | Generic seed 42 vs Generic seed 7 | 188.0 | 177.0 | 4.0 | +0.071 |
| seed noise | Liver FC seed 42 vs seed 13 | 165.0 | 153.0 | -3.0 | -0.020 |
| seed noise | Liver FC seed 42 vs seed 7 | 165.0 | 157.0 | 8.0 | +0.117 |

The largest effect attributable to the random seed alone is a rank-biserial of
0.373 and a median paired difference of 17 ranks. The context effect it is
meant to be compared against is 0.249 and 7 ranks. Changing nothing but the
seed moves the generic network further than switching to the liver network
does.

<!-- source: thesis/analysis/out/seed_averaged.txt, seed_averaged_top1.csv, seed_averaged_medians.csv -->

Across the three seeds the generic network's median adjusted rank spans 40
ranks, 188 to 148, with a standard deviation of 20.7 between the medians. The
per-trial standard deviation of rank across seeds has a median of 38.7 in the
generic network and 35.5 in the liver network, with maxima near 190.

The identity of the most-predicted kinase is not stable either. Six runs
produced six different top-ranked kinases, and in each case that kinase took
the top position in the large majority of trials: ULK1 at 76.5 per cent and
YES1 at 98.7 per cent and WNK4 at 80.9 per cent in the generic network under
seeds 42, 7 and 13, and ULK1 at 100 per cent, WEE1 at 96.7 per cent and ZAP70
at 91.2 per cent in the liver network under the same seeds.

**Reading.** Any single-seed node2vec comparison in this project is
uninterpretable, and the hub-monopoly tables reported earlier describe a
property of seed 42 rather than of the method.

## 5.3 The Degree-Preserving Null

<!-- source: thesis/analysis/out/null_compare.txt, null_compare.csv -->

The null replaces the liver correlation edges with random edges of identical
degree sequence, which destroys about 99.9 per cent of the original pairings.
The comparison is run at two rewiring seeds.

| Contrast | Median A | Median B | Paired diff | Rank-biserial | Ties | p (Holm) |
|---|---|---|---|---|---|---|
| Generic vs Null, seed 1 | 79.0 | 74.0 | 6.0 | +0.380 | 0.70% | 7.05e-163 |
| Generic vs Liver FC | 79.0 | 74.0 | 6.0 | +0.380 | 0.70% | 7.05e-163 |
| Null seed 1 vs Liver FC | 74.0 | 74.0 | 0.0 | +0.264 | **95.75%** | 9.22e-06 |
| Generic vs Null, seed 2 | 79.0 | 74.0 | 6.0 | +0.380 | 0.70% | 8.15e-163 |
| Null seed 2 vs Liver FC | 74.0 | 74.0 | 0.0 | +0.317 | **96.17%** | 4.41e-07 |

The first two rows are identical to three decimal places. The randomized
network improves on the generic network by exactly as much as the real one
does. Comparing the real and the null network directly, 95.75 per cent of
trials receive an identical rank at the first rewiring seed and 96.17 per cent
at the second. The residual difference is statistically significant but it is
computed over the four per cent of trials that differ at all.

The agreement holds inside every substrate-count category.

| Category | n | Generic | Null | Liver FC |
|---|---|---|---|---|
| rich | 5,872 | 69.0 | **53.0** | **53.0** |
| average | 824 | 209.0 | **212.0** | **212.0** |
| poor | 198 | 231.0 | **272.5** | **272.5** |

Null and Liver FC are identical in all three categories, and both make average
and poor kinases worse than the generic network rather than better.

### 5.3.1 The Necroptosis Cluster

<!-- source: thesis/analysis/out/null_casestudy.txt, null_casestudy_ks.csv, null_casestudy_medians.csv -->

The one biologically coherent finding the earlier work produced was a cluster
of kinases gaining predicted relevance under the liver networks, IRAK4, RIPK1,
RIPK3, TRPM7 and MLKL, of which three are the core necroptosis pathway. Scored
against the degree-preserving null, **100 per cent of that shift is
reproduced**. The cluster is a consequence of those kinases' degree in the
liver graph and not of which sites the liver correlation edges connect.

One kinase, TTK, was reported as an exception the null did not reproduce. That
is retracted. Its shift from the control to the liver network was **one rank**,
a median of 6 to 7, and a null failing to reproduce a one-rank shift is noise
rather than evidence. The correct statement is that TTK's shift was too small
to evaluate against the null.

### 5.3.2 Within-Category Ranking Against the Null

<!-- source: thesis/analysis/out/withincat_null.txt, withincat_null_per_kinase.csv, withincat_null_ks.csv -->

Within-category ranking was adopted as the headline metric on the advisor's
direction, because it removes the unfairness of making a kinase with three
known substrates compete against one with seventy. It does fix the denominator
problem: a poor kinase's median moves from a global 231 to a within-category
75. It does not rescue the context effect.

Of 415 scored kinases, **184, or 44.3 per cent**, have a liver within-category
rank distribution that differs from the null at Benjamini-Hochberg FDR below
0.05. That significance is a sample-size artefact. Each kinase is tested across
3,228 sites, so the Kolmogorov-Smirnov test resolves differences far below one
rank position. Among those 184 kinases, **159 have a median shift of exactly
zero ranks**, 23 have one, one has two, and none exceeds two. Across all 415
kinases the liver shift and the null shift correlate at **r = 0.9944**,
Spearman 0.9600, and the median gap between them is zero. Control against
Liver FC is significant for 75.9 per cent of kinases and Control against Null
for 74.9 per cent, which are the same number within noise.

## 5.4 Site Invariance

<!-- source: thesis/analysis/out/site_dependence.txt, site_dependence.csv -->

A model that answers "which kinase phosphorylates this site" must produce
ranks that depend on the site. The variance of a kinase's within-site rank is
decomposed into a between-kinase and a within-kinase part.

| Embedding | Network | Sites | eta squared | Median per-kinase rank SD | Kinases with SD at most 1 |
|---|---|---|---|---|---|
| spectral | Generic | 391 | 0.9886 | 4.93 | 6.0% |
| spectral | Control | 3,228 | **0.9997** | **1.05** | 48.2% |
| spectral | Liver FC | 3,228 | **0.9997** | **1.18** | 42.2% |
| node2vec | Generic | 391 | 0.9879 | 10.20 | 2.4% |
| node2vec | Control | 3,228 | 0.9903 | 9.08 | 3.4% |
| node2vec | Liver FC | 3,228 | 0.9920 | 8.20 | 3.9% |

Under the spectral embedding on the context networks, kinase identity accounts
for 99.97 per cent of the variance in within-site rank, and the median kinase
holds its rank to within about one position across 3,228 sites. Just under half
the kinases hold the same rank at essentially every site.

**Reading.** The spectral model on a context network is producing one global
ordering of kinases and applying it at every site. Its median adjusted rank of
74 is the quality of that single ordering, not of a per-site prediction.
Node2vec's ranks vary by eight to ten positions, which is more, but Section 5.2
places part of that spread inside seed noise, so "node2vec is more site-aware"
is not established here. What stands is that spectral's ranks barely move.

## 5.5 The Popularity Baseline

<!-- source: thesis/analysis/out/popularity_baseline.txt, popularity_baseline_global.csv, popularity_baseline_tests.csv -->

The baseline ranks kinases by substrate count with no embedding, no features
and no classifier, at parity with the models on training information and
candidate set.

| Method | n | Median adjusted rank | Mean | Hit@10 | Hit@20 |
|---|---|---|---|---|---|
| **Popularity baseline, parity-corrected** | 6,894 | **25.0** | 54.9 | **33.4%** | **45.1%** |
| Popularity baseline, pre-parity variant | 6,894 | 26.0 | 57.5 | 32.6% | 44.5% |
| Generic, spectral | 6,894 | 79.0 | | | 10.6% |
| Liver FC, spectral | 6,894 | 74.0 | | | 22.0% |
| Generic, node2vec seed-averaged | 6,894 | 174.3 | | | |
| Liver FC, node2vec seed-averaged | 6,894 | 158.3 | | | |

Paired against each model over the same trials, the baseline wins decisively.

| Contrast | Median A | Median B | Rank-biserial | Baseline wins | Model wins |
|---|---|---|---|---|---|
| Popularity vs Generic spectral | 25.0 | 79.0 | **-0.758** | 5,775 | 949 |
| Popularity vs Liver FC spectral | 25.0 | 74.0 | **-0.686** | 5,271 | 1,513 |
| Popularity vs Generic node2vec | 25.0 | 174.3 | -0.873 | 6,159 | 734 |
| Popularity vs Liver FC node2vec | 25.0 | 158.3 | -0.863 | 6,039 | 847 |

All four contrasts are significant at a Holm-adjusted p of zero to machine
precision.

The pre-parity variant is shown because it is the one whose per-trial ranks
were saved, and therefore the one Figure 5.3 plots. It counted substrates over
all 14,596 known edges rather than the 6,909 training edges and ranked 420
candidates rather than 415, which is a 2.11-fold information advantage, and it
is nonetheless the **weaker** of the two. Correcting the parity made the
baseline better, not worse.

### 5.5.1 Where the Models Do Win

<!-- source: thesis/analysis/out/popularity_parity_stratified.csv, popularity_parity_within-category.csv -->

Stratifying by substrate-count category reverses the direction for poor
kinases on global rank, with rank-biserial between +0.48 and +0.81 in the
models' favour. The baseline's advantage comes from rich kinases, which is what
a substrate-count prior is built to be good at, and the models retain an
advantage precisely where the annotation prior has nothing to say.

**Reading.** Taken together with Section 5.4, the trained models on the
context networks are reproducing an annotation-breadth prior less accurately
than the prior itself, except for the understudied kinases, which is the part
of the problem that matters for the motivation in Chapter I.

## 5.6 The Mechanism: The Ranking Is Graph Degree

<!-- source: thesis/analysis/out/relational_only/degree_rank.txt, degree_rank_{network}.csv -->

A kinase's mean within-site rank is regressed on its degree in the embedding
graph, which excludes the `phosphorylates` relation and therefore carries no
direct label information.

| Network | Embedding | Degree rho | Degree R squared | Substrate-count rho | Median rank SD |
|---|---|---|---|---|---|
| generic | spectral | -0.9387 | 0.8546 | -0.3272 | 4.93 |
| control | spectral | **-0.9995** | **0.9707** | -0.4382 | 1.05 |
| liver FC | spectral | **-0.9973** | 0.9669 | -0.4483 | 1.18 |
| generic | node2vec | -0.3206 | 0.1070 | -0.0285 | 10.20 |
| control | node2vec | -0.4362 | 0.1949 | -0.1227 | 9.08 |
| liver FC | node2vec | -0.3594 | 0.1354 | -0.1788 | 8.20 |

Under the spectral embedding on a context network, graph degree predicts the
rank almost exactly. Substrate count, which is the popularity baseline's only
input, reaches only -0.44. So the ranking is not the annotation prior; it is a
connectivity prior that happens to resemble one.

### 5.6.1 Why the Spectral Embedding Carries Degree

<!-- source: thesis/analysis/out/relational_only/spectral_spectrum.txt, spectral_nullspace.txt, spectral_fix.txt -->

The mechanism is the defect described in Section 4.2.3. The embedding requested
33 eigenvectors and discarded one, which is correct only for a connected graph.
The embedding graphs had 34, 116 and 122 connected components of size two or
more, so 13, 18 and 17 of the 33 computed eigenvalues were numerically zero at
about 1.7e-08, and the first genuinely non-zero eigenvalue was 3.53e-02 for
generic against 3.65e-03 and 3.68e-03 for the context networks. Null vectors
restricted to the giant component are scalar multiples of the square root of
degree, and the shipped null dimensions regress on it at **R squared =
1.0000**, against 0.0011 for generic's informative dimensions. For the control
network the median R squared **over all 32 shipped dimensions** is 1.0000.

Retaining only eigenvectors with eigenvalue above 1e-6 leaves **0 of 32**
dimensions correlated with degree.

### 5.6.2 What Degree Is Made Of

<!-- source: thesis/analysis/out/relational_only/degree_composition.csv -->

Of the edges touching a candidate kinase, excluding the prediction target:

| Relation | Edges | Share |
|---|---|---|
| `protein_same_pathway` | 273,279 | **95.5%** |
| `ppi_high_confidence` | 11,115 | 3.9% |
| `has_site` | 1,824 | 0.6% |
| `dephosphorylates` | 1 | 0.0% |

A kinase's degree is, to 95.5 per cent, the number of MSigDB pathway cliques it
appears in. The chain is therefore complete: pathway annotation breadth
determines degree, degree is shipped as a third to a half of the spectral
embedding through the undiscarded null space, and the resulting ranking is
degree-ordered. That single mechanism accounts for the null reproducing the
result, for site invariance, for the popularity baseline's strength and for the
hub behaviour reported earlier as a finding.

### 5.6.3 The Site Embeddings Are Collapsed

<!-- source: thesis/analysis/out/relational_only/embedding_geometry.txt, corr_edge_variants.txt -->

A second measurement explains why no feature layout can recover site
specificity from these embeddings. The share of site-embedding magnitude common
to all 3,228 sites is **0.9160** under the liver network against 0.1239 under
generic, and the median share of the Hadamard feature block that is a
per-kinase constant is **95 per cent** under liver, 88 under control and 47
under generic. The collapse survives both repairs applied to the null space,
leaving liver at 0.8882.

The cause is the correlation edges and it is reversible. Varying the
correlation threshold:

| Variant | Site commonality | Spectral gap | Components | Sites kept |
|---|---|---|---|---|
| current, 80th percentile | 0.8882 | 3.68e-03 | 122 | 3,228 |
| FDR below 0.05 | 0.8462 | 3.93e-03 | 122 | 3,228 |
| at least 12 channels in common | 0.2244 | 5.53e-03 | 338 | 3,228 |
| **top 25 per cent by absolute r** | **0.3685** | **8.08e-03** | 127 | **3,228** |
| all 18 channels | 0.1622 | 1.14e-02 | 667 | 2,529 |
| no correlation edges | 0.0588 | 3.02e-02 | 998 | **1,860** |

A magnitude threshold is the right filter. A sample-size floor strands sites
detected in few samples, dropping 699 sites at the strictest setting, and a
false discovery control removes only 13 per cent of edges because 86.7 per cent
of the already-thresholded pool passes it.

## 5.7 Negative Sampling

<!-- source: thesis/analysis/out/negative_sampling_audit.txt, negative_sampling_audit.csv -->

The negative sampler truncates an ordered candidate list rather than sampling
it, so only **55 of 420** candidate kinases are ever used as a negative and
**361 of the 415 scored, 87.0 per cent**, never are. The local consequence,
whether the 55 are pushed down relative to the rest, is not detected, with p
between 0.060 and 0.840 across six tests.

<!-- source: thesis/analysis/out/random_negatives/randneg_compare.txt, randneg_vs_original.csv, randneg_context_effect.csv, randneg_site_dependence.csv, randneg_vs_popularity.csv -->

A rerun with uniform random negatives, six runs and 10.4 hours of compute,
settles the global question. With all 420 kinases used as negatives the generic
network moves from a median adjusted rank of 79 to 74, rank-biserial +0.68 and
stable across three sampler seeds, while the liver network barely moves. The
context effect shrinks from +0.380 to +0.283. Site invariance gets **worse**,
with eta squared rising from 0.9997 to 1.0000, the median per-kinase rank
standard deviation falling from 1.05 to 0.16 and the share of kinases holding
rank to within one position rising from 48.2 to 93.3 per cent. The popularity
baseline's global advantage is unchanged, -0.758 to -0.742.

**Reading.** Four results are therefore known not to be sampler artefacts: the
fixed global ordering, the baseline's strength, the models' advantage on poor
kinases and the trial-level context effect. The sampler defect is real and it
is not the explanation for anything in Part A.

## 5.8 Part A Summary

Of the four controls defined in Section 4.8, two failed outright and one
returned a result that removes the interpretation rather than supporting it.

| Control | Outcome |
|---|---|
| degree-preserving null | **failed.** 95.8 to 96.2 per cent identical ranks; 100 per cent of the necroptosis shift; within-category shifts correlate with the null at r = 0.9944 |
| seed control, node2vec | **failed.** Seed noise of 0.373 exceeds the context effect of 0.249; six runs give six different top kinases |
| popularity baseline | **model loses.** Median 25.0 against 74.0, Hit@20 45.1 against 22.0 per cent |
| site dependence | **effect removed.** eta squared 0.9997; median per-kinase rank SD about 1 across 3,228 sites |

Eight claims the project had reported are retracted on this evidence, including
the node2vec single-seed comparisons, the hub-monopoly tables, the necroptosis
cluster as a liver-specific result and the statement that the spectral
embedding fixes node2vec's hub bias.

---

# PART B. REBUILD AND REPRODUCIBILITY

## 5.9 The Rebuilt Graphs

<!-- source: outputs/rebuild_union_meta.json; thesis/analysis/out/graph_protein_audit_rebuild.txt -->

The construction of Chapter III yields 19,480 nodes, 14,930 sites and 4,550
proteins of which 435 are kinases and 114 phosphatases, with 4,903,876 edge
rows giving a healthy graph of 3,071,110 edges and a cancer graph of 3,229,525
sharing 1,396,759. All 14,596 known kinase-site labels are retained, over
10,146 labelled sites, and 275 kinases carry five or more labels.

The audit that found the previous builder's defects returns zero on all four
of its conditions: no edge-referenced undeclared nodes, no missing `has_site`
parents, no sites without a parent edge and no nan-like identifier anywhere.
Component counts fall from 122 to 21 for the healthy graph and 24 for the
cancer graph, with 70 for the base relations alone, and the giant component
holds 19,423 of 19,476 edge-bearing nodes.

Both builds of the union graph are **byte-identical once decompressed**.

The strict node-set variant is reported as the alternative rather than used.
It retains 923 of the 14,596 labels, 6.3 per cent, leaving 40 kinases with five
or more labels against 275, which is why the union variant is the design
choice.

<!-- source: outputs/rebuild_strict_meta.json -->

## 5.10 The Spectral Repair Verified

<!-- source: src_prediction/embeddings/embedding_strategy.py comment block; thesis/analysis/out/test3_shortlist.txt -->

Two measurements verify the repair of Section 4.2.3, one on the embedding and
one on the pipeline's output.

On the embedding, the per-dimension absolute correlation between the
embeddings produced under seeds 42 and 7 of the healthy graph has a median of
0.0009 with 2 of 32 dimensions above 0.9 under the original configuration,
1.0000 with 21 of 32 when the solver is given a buffer but only one vector is
discarded, and 1.0000 with **32 of 32** when the whole null space is
discarded. Both halves of the repair are required.

Those figures are from the earlier union build, which had 19,358 nodes and 29
components. Recomputed on the current build, which has 19,476 nodes and **21**
components, the original configuration is much less badly affected, at a median
of 1.0000 with 25 of 32 dimensions above 0.9, while the repair again gives 32
of 32. The reason is that the solver is asked for 33 vectors whatever C is, so
the room above the null space is 33 minus C, four on the earlier build and
twelve on the current one. The defect's severity is therefore a property of the
graph as well as of the code, and Section 4.2.3 takes that up. Even on the
favourable build the original configuration leaves 7 of 32 dimensions
irreproducible.

<!-- source: thesis/figures/fig_4_3_seedcorr.csv, recomputed 2026-11-03 -->

On the output, the seed control scores the same healthy graph twice under
different embedding seeds and asks how many kinases the comparison flags as
shifted. Under spectral with the repair it flags **0 of 432**, with every
kinase's median rank difference exactly zero and every Kolmogorov-Smirnov
statistic exactly zero. Before the repair the same control flagged **423**.

| Mode | Spectral, Holm significant | Median absolute shift | Median KS |
|---|---|---|---|
| healthy vs cancer | 419 | 27.75 | 0.73 |
| seed control | **0** | **0.00** | **0.00** |
| degree null | 424 | 36.00 | 0.80 |

The spectral embedding is now a function of the graph alone. This is the one
unambiguously positive methodological result in this thesis, and it is what
makes the comparison in Part C interpretable at all.

## 5.11 Concat Fails Its Seed Control

<!-- source: thesis/analysis/out/test3_rule_concat.csv; thesis/RESEARCH_LOG.md 2026-11-03 -->

The concatenated embedding was specified for this phase and is reported as
dropped.

| Mode | Concat, Holm significant | Median absolute shift | Median KS |
|---|---|---|---|
| healthy vs cancer | 428 of 432 | 56.75 | 0.99 |
| **seed control** | **429 of 432** | **50.50** | 0.99 |
| degree null | 423 | 53.50 | 0.99 |

Scoring the same healthy graph twice under different embedding seeds
reproduces almost the entire healthy-versus-cancer result. Two measures were
taken against this and neither worked: averaging node2vec over seeds 42, 7 and
13, and aligning each run onto the first seed's basis by orthogonal Procrustes
before averaging. The alignment rules out basis rotation as the whole
explanation and does not identify what remains.

A second and independent reason is that concat's Kolmogorov-Smirnov statistics
are saturated at a median of 0.99 in all three modes, so the statistic has no
headroom to separate a shift from noise and only the median rank difference
carries information. Spectral's medians, 0.73, 0.00 and 0.80, do separate.

**Reading.** A comparison whose seed control reproduces 429 of 432 kinases
cannot answer the question asked of it in either direction. All code for the
concatenated embedding and all three completed runs are retained, so the
comparison can be repeated if the node2vec instability is ever diagnosed.

---

# PART C. THE THREE VALIDATION TESTS

## 5.12 Test 1: Kinase Activity by RokaiXplorer

<!-- source: scripts/rokai/data/rokaixplorer_kinases.csv.csv, rokaixplorer_targets.csv.csv -->

RokaiXplorer was run on the liver phosphoproteomics with UniProt human
identifiers, PhosphoSitePlus and Signor annotations, kinase-substrate, protein
interaction, structural distance and co-evolution network components, a minimum
of three substrates, false discovery control on with a cutoff of 0.1 and
phosphorylation data only.

| Quantity | Count |
|---|---|
| kinases scored | 96 |
| kinases significant | 55 |
| unique target sites | 533 |
| target sites significant | 126 |

The most strongly down-regulated kinase is PRKACA, activity -0.430 at a z of
-11.754 over 67 substrates, and the most strongly up-regulated is CDKL5,
activity +0.597 at a z of 4.764 over 3 substrates. That asymmetry in substrate
count is relevant to Part D.

<!-- source: outputs_prediction/rokai/rokai_prep_summary.txt -->

An earlier attempt to run RoKAI (Yılmaz et al., 2021) locally through its R
package produced an input
file but not a result, because the installation step required network access
the environment refused. The input preparation is retained and recorded: of
4,363 sites with a usable fold change, 2,113, or 48.4 per cent, mapped to a
UniProt accession through PhosphoSitePlus, and the unmapped remainder is listed
in its own file. The result reported above comes from the hosted RokaiXplorer
application rather than from that local path.

## 5.13 Test 2: Presence in the Liver Data

<!-- source: outputs_prediction/kinase_filters/kinase_filters_report.txt, kinases_all.csv -->

Two readings of the instruction to filter candidate kinases by expression were
computed and neither was applied to any run.

| Filter | Kinases retained | Share of 435 |
|---|---|---|
| A, a row anywhere in the protein expression sheet | 21 | 4.8% |
| A, after the six-abundance identification rule | **2** | **0.5%** |
| B, the kinase is itself phospho-detected | 108 | 24.8% |
| in both A unfiltered and B | 3 | |

**Reading.** Filter A as specified is not satisfiable. The protein expression
sheet holds 444 rows in total and 96 pass the identification rule, so requiring
a candidate kinase to appear in it leaves two kinases, which is below the point
at which a ranking exists. This is a property of the dataset and not of the
pipeline, and it is the same scarcity that caused protein co-expression edges
to be disabled in Chapter III. Filter B keeps a usable set and still excludes
kinases with no evidence of being present in liver tissue. The choice between
them is the advisor's and is recorded as open.

## 5.14 Test 3: The Healthy-Versus-Cancer Rank Shift

### 5.14.1 Runs Completed

<!-- source: outputs_prediction/rank_shift/logs/, outputs_prediction/rank_shift_allsites/logs/ -->

| Sweep | Sites | Runs | Wall clock |
|---|---|---|---|
| the original six | 150 | 2 embeddings by 3 modes | 43.5 min |
| nulls, seeds 1 to 20 | 150 | 20 | 93.7 min |
| all sites | 14,930 | comparison, seed control, 5 nulls | 55 min |

All-sites runs took 5.7 to 5.8 minutes for the comparison and the seed control
and 8.7 to 8.8 minutes per null, with peak memory between 3.41 and 3.72 GB
against a 12 GB ceiling. The site count is nearly free: scoring 150 sites takes
0.5 seconds, so the cost is almost entirely the fixed work of loading the
graph, fitting the embedding and fitting the model.

### 5.14.2 The Single-Null Result

<!-- source: thesis/analysis/out/test3_shortlist.txt -->

The first analysis compared each kinase's real shift against one null draw. The
result is the opposite of what a positive finding would look like.

| Quantity | Concat | Spectral |
|---|---|---|
| real absolute shift exceeds the null | 220 of 432, 50.9% | **177 of 432, 41.0%** |
| binomial test against 50 per cent | p = 0.74 | **p = 2.0e-04** |
| median real against median null shift | 56.75 / 53.50 | **27.75 / 36.00** |
| paired Wilcoxon, real against null | p = 0.24 | **p = 6.5e-06** |

Concat's pass rate is the coin flip exactly. Spectral's departs from chance in
the wrong direction: a degree-preserving rewiring of the cancer
co-phosphorylation edges produces **larger** rank shifts than the real cancer
edges do, significantly so. The 177 kinases whose real shift exceeds their null
are the upper tail of a distribution that sits below its own null.

Two further checks agree. The Spearman correlation of the shift between the two
embeddings is **0.134**, p = 0.005, so the embeddings barely agree on which
kinases move. And of the 56 kinases passing in both embeddings, 23, or 41 per
cent, are pushed in opposite directions.

**Reading.** At 150 sites, under this design, the healthy-versus-cancer rank
shift does not survive its own degree-preserving null in either embedding. The
seed control is clean for spectral, so the obstacle is no longer
reproducibility. It is that the shift is carried by the degree sequence of the
added correlation edges rather than by which sites those edges connect.

### 5.14.3 Twenty Nulls at 150 Sites

<!-- source: thesis/analysis/out/test3_null_fdr.txt, test3_null_fdr.csv -->

One null draw gives each kinase a fifty per cent chance of passing, so the rule
was rebuilt around a null distribution. Twenty rewirings were run at 150 sites.

| Quantity | Value |
|---|---|
| kinases with a real shift and a null | 432 |
| degenerate null, zero variance across draws | **205** |
| in the standardized-statistic family | 227 |
| median standardized statistic | **-17.66** |
| standardized test, FDR below 0.10 | 92 |
| add-one empirical test, FDR below 0.10 | **0** |
| kinases beating every null draw | 175 |
| Shapiro-Wilk p below 0.05, non-normal null | 222 |
| of the 92 passers, carrying that flag | 91 |

The empirical zero is arithmetic and not evidence. Its floor is 1/21 = 0.0476,
and Benjamini-Hochberg adjusts the k-th smallest p-value to p times n over k,
so reaching an FDR below 0.10 requires 206 of 432 kinases to sit at the floor
simultaneously. 175 were there, 31 short. That bound is a property of twenty
draws.

The median standardized statistic being -17.66 restates Section 5.14.2 in the
new units: the typical kinase's real shift is far below its null mean.

### 5.14.4 All Sites

<!-- source: thesis/analysis/out/test3_null_fdr_allsites.txt -->

The all-sites sweep expands from 150 to all 14,930 sites with **five** null
draws. Five draws resolve an empirical p no finer than 1/6 = 0.167, which under
Benjamini-Hochberg over 432 kinases cannot reach any conventional FDR
threshold at all, so the empirical test is not reportable at this null count
and the margin-based rule of Section 5.14.5 is used instead. Every all-sites
margin in this chapter is therefore computed against five draws and is an upper
bound, because a maximum over more draws can only rise.

The null count reported here is the number of all-sites null files on disk,
N = 5, and every all-sites quantity in this chapter is computed against that
number. The regeneration script prints the count it read in its own header, so
a later run at a higher count identifies itself, and the candidate counts in
Section 5.15 can then only fall.

| Quantity | Value |
|---|---|
| degenerate null, zero variance | **359 of 432** |
| in the standardized-statistic family | 73 |
| median standardized statistic | -12.05 |
| passing both FDR thresholds | 27 |
| kinases beating every null draw | 175 |
| non-normal nulls | 67 |

The 150-site result replicates. Of the 27 kinases passing the standardized test
at all sites, 23 are among the 92 that passed at 150 sites, all 23 in the same
direction with shifts agreeing to within about two ranks, and 173 of the 175
kinases beating every null are the same in both site sets. **Every one of the
432 kinases moves in the same direction in both site sets.**

The number of degenerate nulls rises from 205 to 359 as the site set grows,
which sharpens rather than relieves the concern of Section 5.4: a kinase whose
shift is identical across twenty rewirings and across a hundredfold expansion
of the site set is not responding to the sites.

### 5.14.5 The Selection Rule

<!-- source: thesis/analysis/out/test3_candidates.txt, test3_candidates.csv -->

The standardized statistic was replaced as the primary rule because it must
discard every kinase with a zero-variance null, 205 of 432 at 150 sites and 359
of 432 at all sites, and those are often the clearest cases rather than the
weakest. The replacement takes the margin against the null maximum, which
treats a degenerate null on the same footing as any other.

| Criterion | Kinases |
|---|---|
| with a real shift and a null | 432 |
| beating every null in both site sets | 173 |
| direction agreeing across site sets | **432** |
| excess at least 10 ranks in both | 93 |
| **excess at least 20 ranks in both** | **62** |
| excess at least 40 ranks in both | 21 |

**51 of the 62 candidates are kinases the standardized statistic had
discarded** for lacking null variance, and 16 of its 27 all-sites passers are
not candidates, so the change of rule is substantive rather than cosmetic.

Two properties of the rule are reported with it. The direction clause selects
nothing, because all 432 kinases move the same way in both site sets. Read one
way that is reassuring about the 150-site sample. Read strictly it is the
site-invariance pattern of Section 5.4 appearing again, since a shift that does
not depend on which sites are scored is a property of the kinase's own
embedding. And **120 kinases have a real shift at least 20 ranks below their
null maximum in both site sets**, reported separately as suppressed by the real
pairing. That coexists with 173 beating every null rather than contradicting
it, the two statements describing different parts of one distribution, and it
is the per-kinase form of the aggregate result in Section 5.14.2.

### 5.14.6 The Candidates

The ten largest margins, with ranks from the all-sites run:

| Kinase | Healthy rank | Cancer rank | Shift | Null max | Excess | Direction |
|---|---|---|---|---|---|---|
| GSK3A | 100 | 281 | +181 | 32 | 148 | lost |
| MAP2K2 | 85 | 279 | +194 | 57 | 137 | lost |
| PRKCZ | 189 | 374 | +185 | 52 | 131 | lost |
| AKT3 | 131 | 293 | +162 | 42 | 120 | lost |
| GAK | 330 | 160 | -170 | 69 | 100 | gained |
| PIK3CA | 177 | 270 | +93 | 6 | 86 | lost |
| PRKCE | 143 | 258 | +115 | 32 | 81 | lost |
| MAP3K8 | 138 | 234 | +96 | 17 | 79.5 | lost |
| PRKCB | 116 | 294 | +178 | 103 | 75.5 | lost |
| AKT2 | 82 | 183 | +101 | 35 | 66 | lost |

### 5.14.7 Cross-Referencing the Three Tests

<!-- source: thesis/analysis/out/test3_candidates_shortlist.csv -->

Each candidate's Test 3 direction is compared with the sign of its KSEA score
and of its RokaiXplorer activity.

| Comparison | Agree | Disagree | Not scoreable |
|---|---|---|---|
| Test 3 against KSEA | 8 | 2 | 52 |
| Test 3 against RokaiXplorer | 14 | 4 | 44 |
| all three | **7** | 5 | 50 incomplete |

The seven agreeing in all three tests are AKT3, PRKCE, AKT2, PRKCQ, CDKL5,
PAK1 and PRKCI. Of the 62 candidates, 3 appear in the protein expression sheet,
**0** pass that sheet's identification rule and 23 are phospho-detected.

Two qualifications belong with that table. Agreement does not require
significance: of the seven, only PRKCE, PAK1 and CDKL5 have both
cross-references significant at 0.05, three agree on a significant
RokaiXplorer score and a non-significant KSEA score, and AKT3, which has the
largest margin of the seven, agrees on two non-significant scores. And 52 of
the 62 candidates are not KSEA-scoreable at all, so that column reflects KSEA's
substrate coverage more than it reflects Test 3.

---

# PART D. THE CANDIDATE

Part D follows one phosphosite pair through all three tests, because that pair
accounts for most of what the three tests agree on.

## 5.15 SQSTM1 T269 and S272

<!-- source: thesis/analysis/out/sqstm1_lead_site.txt -->

Position 269 is localised to a threonine in this dataset at 100 per cent
confidence and is a threonine in PhosphoSitePlus. RokaiXplorer and much of the
literature write the pair as 269/272 with no residue letter.

### 5.15.1 Four Estimators of One Change

| Estimator | T269 | S272 |
|---|---|---|
| log2 of the ratio of means, which KSEA uses | **+6.94** | **+6.38** |
| mean of the per-sample log2 ratios | +3.12 | +3.47 |
| RokaiXplorer's own estimate | +2.67 | +3.49 |
| `log2(abundance) ~ condition + batch` | **+4.03** | **+3.81** |

The batch-aware model is significant for both sites, T269 at p = 3.0e-08 with a
standard error of 0.54 and S272 at p = 1.2e-06 with 0.62. The pair is elevated
in tumour by about three to four on a log2 scale under every estimator except
the ratio of means, which is inflated by one batch.

### 5.15.2 One Batch Carries the Magnitude and Another Opposes It

Tumour over control by acquisition batch, for the singly phosphorylated peptide
of each site:

| Batch | F4-F6 | F10-F12 | F16-F18 | F22-F24 | F34-F36 | F46-F48 |
|---|---|---|---|---|---|---|
| T269 | 25x | 8x | 67x | **0.8x** | 5x | **409x** |
| S272 | 25x | 11x | 51x | **0.2x** | 5x | **438x** |

Leaving out the F46-F48 batch lowers the batch-aware estimate to +3.11 and
+2.82. Leaving out F22-F24 raises it to +4.92 and +5.01.

### 5.15.3 The F46-F48 Controls Are Not at the Detection Floor

The control channels of that batch read 1.36e6, 1.28e6 and 1.49e6 for T269 and
1.19e6, 1.29e6 and 1.27e6 for S272, each at the 90th to 92nd percentile of its
own channel's distribution, where those channels bottom out near 1.1e3 to
1.7e3. Nothing is missing and nothing is near a floor. The asymmetry is
entirely in that batch's tumour channels, which reach 4.5e8 to 6.4e8 where no
other channel in the sheet exceeds about 1e7.

### 5.15.4 The Protein Level Cannot Be Checked

SQSTM1 is absent from the protein expression sheet, 0 of its 444 rows, so
whether the site change exceeds a change in SQSTM1 itself cannot be answered
from this dataset. Since p62 abundance is itself the established finding in
liver cancer, this is the obvious competing explanation and it stays open.

### 5.15.5 How KSEA Reaches Its Value

KSEA credits a whole peptide to one site whenever only one site is localised on
it. `SITE:SQSTM1-T269` is therefore the mean of two peptide rows, a singly
phosphorylated row at +6.94 and a triply phosphorylated row at +1.55, giving
the +4.25 that appears in the KSEA table.

## 5.16 The Four Kinases Annotated to the Pair

<!-- source: data/raw/Kinase_Substrate_Dataset.tsv; thesis/analysis/out/test3_candidates_shortlist.csv, test2_lookup.txt -->

PhosphoSitePlus annotates T269 and S272 to CDKL5, CDK1, MAPK12 and MAPK13, and
to no other kinase.

| Kinase | Test 3, healthy to cancer | Excess | KSEA | KSEA adj p | Rokai activity | Rokai FDR | All three agree | Test 2 |
|---|---|---|---|---|---|---|---|---|
| CDKL5 | 290 to 122, gained | +29 | +5.45 | 5.2e-07 | +0.60 | 9.6e-06 | **yes** | not detected |
| MAPK12 | 17 to 18, lost | +1 | +5.62 | 3.4e-07 | +0.34 | 8.1e-07 | not a candidate | not detected |
| MAPK13 | 144 to 169, lost | +21 | +5.10 | 2.7e-06 | +0.25 | 3.2e-04 | no | not detected |
| CDK1 | 14 to 10, gained | +4 | +1.79 | 0.102 | +0.10 | 1.4e-02 | not a candidate | not detected |

CDKL5 and MAPK13 clear the 20-rank margin. MAPK12 and CDK1 do not, because
both already sit inside the top twenty ranks under the healthy graph and barely
move. MAPK13 is the clearest disagreement in the shortlist, Test 3 having it
lose predicted relevance while both activity methods score it up.

**None of the four kinases is detected in the liver data.** Neither sheet
carries a protein row or a phosphosite row for any of them, so all four fail
Test 2 under either filter. SQSTM1 itself is phospho-detected, 51 rows of which
38 pass the identification rule, and is absent from the protein sheet.

## 5.17 What the Agreements Rest On

<!-- source: thesis/analysis/out/test3_substrate_overlap.txt, test3_substrate_overlap.csv -->

Both cross-references score a kinase from its annotated substrates measured in
this dataset, so two tests agreeing is not two independent observations.

CDKL5's KSEA score rests on three sites, S272 at +6.38, T269 at +4.25 and
MPLKIP S40 at +1.47, and its RokaiXplorer activity on the same three, where
MPLKIP S40 is not significant at an FDR of 0.78. MAPK12's three are the two
SQSTM1 sites plus HSF1 S303 at +1.79. MAPK13's four are those three plus MEF2D
S251 at +1.09. **Removing the two SQSTM1 sites drops all three kinases below
KSEA's three-substrate threshold, so they stop being scoreable at all.** CDK1
is the exception, scored from 61 sites with a mean fold change of +0.83 against
a global +0.58, so its KSEA score does not depend on the pair.

The same pattern holds across the whole agreeing set and concentrates on a
different protein. Of the seven kinases agreeing in all three tests, **BAD S118
carries five and BAD S75 carries four**, so six of the seven are linked through
one protein, and BAD S75 is annotated to twenty kinases in all. No agreeing
pair of kinases shares more than three sites. CDKL5 is the only one of the seven
outside that cluster.

| Site | Agreeing kinases on it | All scored kinases on it |
|---|---|---|
| BAD S118 | 5 | 18 |
| BAD S75 | 4 | 20 |
| AKT1S1 T246 | 2 | 5 |
| CTNNB1 S552 | 2 | 10 |
| HSPB1 S82 | 2 | 11 |
| SQSTM1 T269 | 1 | 4 |
| SQSTM1 S272 | 1 | 4 |

The three highest-scoring kinases in the entire KSEA table of 64 scoreable
kinases, MAPK12 at +5.62, CDKL5 at +5.45 and MAPK13 at +5.10, all rest on the
same two SQSTM1 sites. The fourth, CSNK2A1 at +3.10, is the first that does
not.

<!-- source: outputs_prediction/ksea/ksea_psp.csv -->

## 5.18 KSEA and the Rankings

<!-- source: thesis/analysis/out/ksea_twotailed.txt, ksea_ranking_overlap.txt -->

Two corrections to the KSEA results as previously reported. Under a two-tailed
test, **12 of 64** scoreable kinases reach an adjusted p below 0.05, not the 17
of 64 obtained by applying a one-tailed test to the absolute score. And the
claim that KSEA and the model rankings nominate disjoint kinase sets does not
hold: the sets overlap in 0, 1 and 3 kinases at the top ten, twenty and fifty
cutoffs, against 0.56, 1.50 and 3.56 expected by chance, with no significant
depletion in any of the six comparisons tested. The two methods nominate few
kinases in common, but no more rarely than chance, which follows from both
nominating small sets from a large pool.

## 5.19 Differential Phosphosites

<!-- source: thesis/analysis/out/diffsites/diffsites.txt, normalization_check.txt, diffsites_limitations.txt -->

An analysis independent of the graph and the model was run to supply the
collaborator deliverable, and it is reported here because it is the only
analysis in this thesis whose conclusions do not depend on any embedding.

The phosphorylation sheet is not normalized: per-channel medians span a factor
of 6.13, which is 2.62 on a log2 scale, so per-channel median centering is
applied first. Of 2,973 testable sites, **1,548 are significant** at a
Benjamini-Hochberg FDR below 0.05 under a batch-aware linear model, 801 up and
747 down, and 659 reach the shortlist. A Welch test without the batch term
gives 939, so **643 sites, 21.6 per cent, change significance** when batch is
modelled.

Three limitations are recorded with the result. The dataset does not record
which control channel is paired with which tumour channel, so no paired test is
possible. The protein expression sheet is 91.7 per cent empty with two rows
having six or more measurements in both groups, and **0 of the 659 shortlist
sites** have usable protein data, so no change reported here is
protein-corrected. And presence-and-absence sites are filter artefacts but not
batch artefacts: 0 of 114 are confined to one batch and all 114 had the
opposite group covered.

## 5.20 Summary of Results

**Table 5.1.** The four controls and the outcome of each.

| Control | Pipeline | Outcome |
|---|---|---|
| degree-preserving null | original, LOO | failed, 95.8 to 96.2 per cent identical ranks |
| degree-preserving null | rebuilt, Test 3 | failed, real shift sits **below** the null at p = 6.5e-06 |
| seed control | node2vec | failed, noise 0.373 against effect 0.249 |
| seed control | spectral, unrepaired | failed, 423 of 432 kinases flagged |
| seed control | spectral, repaired | **passed, 0 of 432** |
| seed control | concat | failed, 429 of 432 flagged |
| popularity baseline | all models | model loses, 25.0 against 74.0 |
| site dependence | spectral on context | effect removed, eta squared 0.9997 |

**Table 5.2.** What each research question returned.

| Question | Answer |
|---|---|
| Does adding liver co-phosphorylation change the predicted ranking? | Yes, measurably and reproducibly after the spectral repair. 419 of 432 kinases shift significantly at 150 sites and the shift replicates across site sets in direction for all 432. |
| Does any such change survive a degree-preserving null? | **No.** In the original pipeline the null reproduces 96 per cent of ranks and 100 per cent of the one coherent cluster. In the rebuilt pipeline the real shift is significantly **smaller** than the null's. |
| Can the pipeline nominate validation candidates? | One, with its caveats measured. SQSTM1 T269/S272 and CDKL5, resting on two measurements, one acquisition batch and four annotated kinases of which none is detected in the liver data. |

## 5.21 Figures

**Figure 5.1.** Rank agreement between the real liver network and the
degree-preserving null, as a two-dimensional histogram of adjusted rank under
each over the 6,894 trials, with the identity line drawn and the tie fraction
annotated. Data: `thesis/analysis/out/null_compare.csv`.

**Figure 5.2.** Mean within-site rank against embedding-graph degree, one panel
per network, spectral and node2vec overlaid, with the Spearman coefficient
annotated per panel. Data:
`thesis/analysis/out/relational_only/degree_rank_{network}.csv`.

**Figure 5.3.** Distribution of adjusted rank for the popularity baseline and
for each model, as empirical cumulative distribution functions over the 6,894
trials, with the Hit@20 cutoff marked. Data:
`thesis/analysis/out/popularity_baseline_trials.csv.gz`.

**Figure 5.4.** Per-kinase standard deviation of within-site rank, as
histograms by embedding and network, with the median annotated. Data:
`thesis/analysis/out/site_dependence.csv`.

**Figure 5.5.** Test 3 margins: each kinase's real absolute shift against its
null maximum, with the diagonal marked, the 20-rank margin band shaded, the 62
candidates highlighted and the 120 suppressed kinases marked. Data:
`thesis/analysis/out/test3_candidates.csv`.

**Figure 5.6.** SQSTM1 T269 and S272 per-channel abundance, control and tumour,
grouped by acquisition batch on a log axis, with the F22-F24 and F46-F48
batches labelled. Data: `data/liver/LiverCancer_ProtExp_Phospho_casecntrl.xlsx`
through `thesis/analysis/sqstm1_lead_site.py`.
