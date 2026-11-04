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

Part A applies the validation suite of Section 4.8 to the earlier
four-network design, in which a context-free generic graph was compared with
three liver-derived variants built from the control samples, the tumour
samples and their fold-change ratio. All runs use the frozen multi-kinase
trial set of 6,909 trials over 2,459 sites, of which 6,894 are rankable in
every run. Eight runs were produced, four networks by two embeddings, and
their integrity was verified before any comparison: identical trial indices,
identical held-out kinase per index, identical unrankable set of fifteen, and
355 distinct held-out kinases.

<!-- source: thesis/analysis/out/verify_tests.txt, section V5 -->

The four controls are reported in the order that makes the mechanism legible,
and Section 5.6 traces that mechanism to its origin. Appendix F holds the
detailed tables behind each measurement.

## 5.1 The Four-Network Comparison

<!-- source: thesis/analysis/out/stat_tests.txt sections 1 and 2; stat_tests_trial_level.csv; stat_tests_kinase_level.csv; t12_spearman.csv; t12_top10_overlap.csv -->

At the trial level all ten paired contrasts in the family reach significance
after Holm correction over the 6,894 trials, and these are the results the
project reported for most of its duration. Adding liver context improves the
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
significant in the opposite direction, favouring the generic network at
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
network's median adjusted rank spans 40 ranks, 188 to 148, and six runs
produced six different top-ranked kinases, each taking the top position in
the large majority of its own trials. Appendix Table F.2 gives the five
contrasts.

**Reading.** A single-seed node2vec comparison in this project is not
interpretable on its own, and the hub-monopoly tables reported earlier
describe a property of seed 42 rather than of the method.

## 5.3 The Degree-Preserving Null

<!-- source: thesis/analysis/out/null_compare.txt, null_compare.csv -->

The null replaces the liver correlation edges with random edges of identical
degree sequence, which destroys about 99.9 per cent of the original pairings.
The comparison was run at two rewiring seeds.

| Contrast | Median A | Median B | Paired diff | Rank-biserial | Ties | p (Holm) |
|---|---|---|---|---|---|---|
| Generic vs Null, seed 1 | 79.0 | 74.0 | 6.0 | +0.380 | 0.70% | 7.05e-163 |
| Generic vs Liver FC | 79.0 | 74.0 | 6.0 | +0.380 | 0.70% | 7.05e-163 |
| Null seed 1 vs Liver FC | 74.0 | 74.0 | 0.0 | +0.264 | **95.75%** | 9.22e-06 |
| Generic vs Null, seed 2 | 79.0 | 74.0 | 6.0 | +0.380 | 0.70% | 8.15e-163 |
| Null seed 2 vs Liver FC | 74.0 | 74.0 | 0.0 | +0.317 | **96.17%** | 4.41e-07 |

The first two rows are identical to three decimal places: the randomized
network improves on the generic network by exactly as much as the real one
does. Comparing the two directly, 95.75 per cent of trials receive an
identical rank at the first rewiring seed and 96.17 per cent at the second,
and the residual difference, though significant, is computed over the four
per cent of trials that differ at all. The agreement holds inside every
substrate-count category, where null and liver fold change give the same
median in all three and both make average and poor kinases worse than the
generic network rather than better. Appendix Table F.3 gives the categories.

**Figure 5.1** shows the trial-by-trial agreement.

The one biologically coherent finding the earlier work produced was a cluster
of kinases gaining predicted relevance under the liver networks, IRAK4,
RIPK1, RIPK3, TRPM7 and MLKL, of which three are the core necroptosis
pathway. Scored against the null, **100 per cent of that shift is
reproduced**, so the cluster follows from those kinases' degree rather than
from which sites the correlation edges connect. One kinase, TTK, was reported
as an exception the null did not reproduce; its shift was one rank, a median
of 6 to 7, which is too small to evaluate against a null, and the exception
is retracted.

Within-category ranking, adopted as the headline metric on the advisor's
direction, removes the unfairness of making a kinase with three known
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
within-site rank, kinase identity accounts for **99.97 per cent** of it under
the spectral embedding on either context network, and the median kinase holds
its rank to within about one position across 3,228 sites, 1.05 for control
and 1.18 for liver fold change. Just under half the kinases, 48.2 per cent
under control, hold the same rank at essentially every site. Node2vec's
per-kinase rank standard deviations are eight to ten positions. Appendix
Table F.4 gives all six network and embedding combinations.

**Figure 5.4** shows the per-kinase distributions.

**Reading.** The spectral model on a context network is producing one global
ordering of kinases and applying it at every site. Its median adjusted rank of
74 is the quality of that single ordering rather than of a per-site
prediction. Node2vec's ranks vary more, but Section 5.2 places part of that
spread inside seed noise, so a claim that node2vec is more site-aware is not
established here.

## 5.5 The Popularity Baseline

<!-- source: thesis/analysis/out/popularity_baseline.txt, popularity_baseline_global.csv, popularity_baseline_tests.csv, popularity_parity_stratified.csv, popularity_parity_within-category.csv -->

The baseline ranks kinases by substrate count with no embedding, no features
and no classifier, at parity with the models on training information and
candidate set.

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
counting substrates over all 14,596 known edges rather than the 6,909 training
edges, and is nonetheless the weaker of the two.

**Figure 5.3** shows the four rank distributions.

Stratifying by substrate-count category reverses the direction for poor
kinases on global rank, with rank-biserial between +0.48 and +0.81 in the
models' favour. The baseline's advantage comes from rich kinases, which is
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

**Figure 5.2** shows rank against degree for all three networks.

Degree enters the embedding through the defect described in Section 4.2.3. The
implementation requested 33 eigenvectors and discarded one, which is correct
only for a connected graph, and the embedding graphs had 34, 116 and 122
connected components of size two or more, so 13, 18 and 17 of the 33 computed
eigenvalues were numerically zero at about 1.7e-08. Null vectors restricted to
the giant component are scalar multiples of the square root of degree, and the
shipped null dimensions regress on it at **R squared = 1.0000**, against
0.0011 for generic's informative dimensions. Retaining only eigenvectors with
eigenvalue above 1e-6 leaves **0 of 32** dimensions correlated with degree.

Degree itself is pathway annotation. Of the edges touching a candidate kinase,
excluding the prediction target:

| Relation | Edges | Share |
|---|---|---|
| `protein_same_pathway` | 273,279 | **95.5%** |
| `ppi_high_confidence` | 11,115 | 3.9% |
| `has_site` | 1,824 | 0.6% |
| `dephosphorylates` | 1 | 0.0% |

The chain is therefore complete: pathway annotation breadth determines degree,
degree is shipped as a third to a half of the spectral embedding through the
undiscarded null space, and the resulting ranking is degree-ordered. That
single mechanism accounts for the null reproducing the result, for site
invariance, for the popularity baseline's strength and for the hub behaviour
reported earlier as a finding.

### 5.6.1 The Site Embeddings Are Collapsed

<!-- source: thesis/analysis/out/relational_only/embedding_geometry.txt, corr_edge_variants.txt -->

A second measurement explains why no feature layout can recover site
specificity from these embeddings. The share of site-embedding magnitude
common to all 3,228 sites is **0.9160** under the liver network against 0.1239
under generic, and the median share of the Hadamard feature block that is a
per-kinase constant is 95 per cent under liver against 47 under generic. The
collapse survives both repairs applied to the null space, leaving liver at
0.8882.

The cause is the correlation edges and it is reversible. Varying the threshold
moves site commonality from 0.8882 at the current 80th percentile to **0.3685**
at the top quarter by absolute correlation, while keeping all 3,228 sites and
widening the spectral gap from 3.68e-03 to 8.08e-03. A magnitude threshold is
the right filter: a sample-size floor strands sites detected in few samples,
dropping 699 at the strictest setting, and a false discovery control removes
only 13 per cent of edges because 86.7 per cent of the already-thresholded
pool passes it. Appendix Table F.7 gives the six variants, and Section 7.2
carries this forward as a recommendation.

## 5.7 Negative Sampling

<!-- source: thesis/analysis/out/negative_sampling_audit.txt, negative_sampling_audit.csv; random_negatives/randneg_compare.txt, randneg_vs_original.csv, randneg_context_effect.csv, randneg_site_dependence.csv, randneg_vs_popularity.csv -->

The negative sampler truncates an ordered candidate list rather than sampling
it, so only **55 of 420** candidate kinases are ever used as a negative and
87.0 per cent of those scored never are. A rerun with uniform random
negatives, six runs and 10.4 hours of compute, settles what that costs. With
all 420 kinases used as negatives the generic network moves from a median
adjusted rank of 79 to 74 and the liver network barely moves, the context
effect shrinks from +0.380 to +0.283, site invariance gets **worse** with eta
squared rising from 0.9997 to 1.0000, and the baseline's global advantage is
unchanged at -0.742 against -0.758.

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

Eight claims the project had reported are retracted on this evidence,
including the node2vec single-seed comparisons, the hub-monopoly tables, the
necroptosis cluster as a liver-specific result and the statement that the
spectral embedding fixes node2vec's hub bias. Section 7.1.2 lists them.

The four controls agree on one reading, and Section 5.6 identifies the
mechanism behind it: the context edges acted through node degree rather than
through which sites they connect, and degree reached the ranking through the
undiscarded Laplacian null space. Both halves of that mechanism are
addressable. Part B reports the repair of the embedding defect and the rebuilt
graphs that make a clean comparison possible, and Section 7.2 carries the
magnitude threshold of Section 5.6.1 forward as the change the geometry says
to make next.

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
