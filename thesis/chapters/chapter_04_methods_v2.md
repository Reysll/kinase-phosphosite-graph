# CHAPTER IV: METHODS

> Draft 2026-11-03. Supersedes `chapter_04_prediction_methodology.md`, which it
> absorbs and extends with the spectral null-space repair, the chunked
> inference pass and the three validation tests. The earlier draft is retained
> because it is the only record of the pipeline as it stood before the repair.
> Every number carries the artefact it came from in an HTML comment.

## 4.1 Overview

The prediction problem is posed as binary classification over kinase and site
pairs. A node embedding is computed on a graph from which the prediction target
has been removed, a pair of embeddings is combined into a feature vector, a
logistic regression is trained on known kinase-substrate edges as positives and
unlabelled pairs as negatives, and for a given site every candidate kinase is
scored and ranked.

Two evaluation regimes are used. **Leave-one-out** holds out one known edge at
a time and asks where the held-out kinase lands among its competitors, which
measures recovery of known biology. **Predict-all** fits one model per graph
and scores every pair without holding anything out, which produces a complete
rank matrix and is what the healthy-versus-cancer comparison requires. The
second regime exists because the first can only ever evaluate the kinase that
happened to be held out.

The chapter is organised around a claim it has to earn: that a measured
difference between two graphs is a property of the biology those graphs encode
rather than of the embedding, the classifier, the sampler or the random seed.
Section 4.8 describes the four controls that test that claim, and Chapter V
reports that two of them failed on the original pipeline. The methods are
presented with their defects in place, because the defects are findings.

## 4.2 Node Embeddings

### 4.2.1 The Strategy Interface

An embedding is any object implementing a single method, `fit(graph)`, that
returns a mapping from node identifier to a fixed-length real vector, together
with a `directed` attribute the caller reads before it constructs the graph to
pass in. Three strategies are used in this thesis and a fourth is retained but
not used.

<!-- source: src_prediction/embeddings/embedding_strategy.py -->

### 4.2.2 Random-Walk Embeddings

`Node2VecStrategy` implements node2vec (Grover & Leskovec, 2016). With the
return and in-out parameters both at 1.0 it reduces to DeepWalk (Perozzi et
al., 2014) and takes a faster path that skips the transition-probability
precomputation. Settings are 32 dimensions, walk length 10, 25 walks per node,
window 5 and minimum count 1, on the directed graph.

Two settings differ between callers and the difference is not cosmetic. The
class defaults are 8 workers and a `batch_words` of 4, while every run script
of the earlier phase passes 4 workers and 10,000. `batch_words` changes how
the corpus is batched into the training routine and therefore changes the
result, not only the runtime, so a run that does not pass it explicitly is not
comparable with one that does. One null run was quarantined for exactly this
reason.

<!-- source: src_prediction/embeddings/embedding_strategy.py; thesis/STATE.md, Quarantined -->

`SeedAveragedNode2VecStrategy` averages node2vec over seeds 42, 7 and 13. A
plain mean of three fits would be wrong, because the node2vec objective is
invariant to rotation and each fit lands in its own arbitrary orthogonal basis,
so averaging raw vectors cancels structure rather than reinforcing it. Each run
is therefore rotated onto the first seed's basis by an orthogonal Procrustes
solution before averaging. This reduces seed variance and does not remove it:
the rotation is fitted on the nodes the runs share, so a node whose
neighbourhood two runs disagree about stays disagreed about.

### 4.2.3 Spectral Embeddings and the Null-Space Defect

`SpectralEmbeddingStrategy` embeds the graph by the eigenvectors of the
symmetric normalized Laplacian,

$$L = I - D^{-1/2} A D^{-1/2}$$

computed on the symmetrized, binarized adjacency matrix, with isolated nodes
given a unit diagonal so their rows are finite. The eigenvectors of the
smallest eigenvalues are taken by ARPACK, through `scipy.sparse.linalg.eigsh`
with `which="SM"` and a seeded random starting vector.

**The defect.** The normalized Laplacian of a graph with C connected components
has a C-dimensional null space, and the original implementation requested
exactly `dimensions + 1` eigenvectors and discarded one. Discarding one is
correct only when C = 1. Two consequences follow, and both were measured.

The first is that the retained dimensions are not informative. Any orthonormal
basis of the null space is a valid answer, and on a graph with C components the
null vectors restricted to a component are scalar multiples of the square root
of the degree. On the earlier graphs, which had 34, 116 and 122 components of
size two or more, 13 to 18 of the 33 computed eigenvalues were numerically zero
at about 1.7e-08, and the shipped null dimensions regressed on the square root
of degree at **R-squared = 1.0000**, against 0.0011 for the informative
dimensions. So between a third and a half of the embedding was the degree
sequence rescaled.

<!-- source: thesis/analysis/out/relational_only/spectral_spectrum.txt, spectral_nullspace.txt -->

The second is that the embedding is not reproducible. Asking for 33 vectors
when 29 of them must span a degenerate eigenspace leaves the solver no room, so
it returns a differently converged basis for each starting vector.

**The repair** has two halves, and both are necessary. Give the solver a buffer
by requesting `C + dimensions + 1` vectors, and discard one vector per
component rather than exactly one. C is taken from the graph by counting
connected components rather than from an eigenvalue threshold, because the
solver does not resolve the degenerate eigenvalues to better than about 1e-6
even with the buffer.

**Table 4.1.** The repair measured on two builds of the healthy graph. The
statistic is the per-dimension absolute correlation between the embeddings
produced under seeds 42 and 7, so 1.0 means the dimension is reproducible.

| Build | Configuration | Median correlation | Dimensions above 0.9 |
|---|---|---|---|
| earlier, 19,358 nodes, C = 29 | `k = 33`, drop 1 (original) | 0.0009 | 2 of 32 |
| earlier, 19,358 nodes, C = 29 | `k = C + 33`, drop 1 | 1.0000 | 21 of 32 |
| earlier, 19,358 nodes, C = 29 | `k = C + 33`, drop all C (the repair) | **1.0000** | **32 of 32** |
| current, 19,476 nodes, C = 21 | `k = 33`, drop 1 (original) | 1.0000 | 25 of 32 |
| current, 19,476 nodes, C = 21 | `k = C + 33`, drop all C (the repair) | **1.0000** | **32 of 32** |

<!-- source: earlier build from src_prediction/embeddings/embedding_strategy.py,
     SpectralEmbeddingStrategy comment block, measured 2026-11-03. Current build
     recomputed for Figure 4.3, thesis/figures/fig_4_3_seedcorr.csv -->

The two builds disagree about how bad the unrepaired code is, and the
disagreement is informative rather than contradictory. The solver is asked for
`dimensions + 1 = 33` vectors regardless of C, so the number left over above
the null space is `33 - C`: four on the earlier build and twelve on the
current one. With four the solver has almost no room and returns a different
basis for each starting vector, which is the 0.0009. With twelve it mostly
converges and 25 of 32 dimensions come out reproducible.

Two things follow. The defect's severity is a property of the graph and not
only of the code, so the same implementation can look broken on one build and
nearly sound on another, which is exactly the kind of failure that survives
casual testing. And even on the favourable build the original configuration
leaves 7 of 32 dimensions irreproducible, where the repair leaves none. The
repair is therefore worth applying at any C.

Dropping the whole null space also removes the degree channel. Keeping only
eigenvectors whose eigenvalue exceeds 1e-6 leaves **0 of 32** dimensions
correlated with the square root of degree.

<!-- source: thesis/analysis/out/relational_only/spectral_fix.txt -->

The repair is opt-in, controlled by a `drop_null_space` flag that defaults to
false, so every result produced before it reproduces unchanged. All Test 3 runs
in this thesis have it on. Section 5.9 reports its verification.

Two claims about spectral embeddings that appear in this project's own code
comments and documentation are withdrawn here, because they are not merely
unsupported but inverted on this data. The claim that high-degree nodes are
penalized by construction is correct for the non-trivial eigenvectors and false
for the null space the original code failed to discard. The claim that spectral
embeddings do not share node2vec's hub bias is contradicted by Section 5.6,
where the spectral ranking correlates with graph degree at Spearman -0.9995
against node2vec's -0.4362.

### 4.2.4 Concatenation, and Why It Is Not Used

`ConcatEmbeddingStrategy` concatenates a node2vec and a spectral embedding,
fitting node2vec on the directed graph it is given and spectral on an explicit
undirected copy, since each sub-strategy requires its own appropriately
directed graph.

It is retained in the code and is not used for any conclusion in this thesis.
The reason is a control failure reported in Section 5.10: scoring the same
healthy graph twice under different embedding seeds reproduces almost the
entire healthy-versus-cancer result, flagging 429 of 432 kinases where the real
comparison flags 428. Averaging node2vec over three seeds with Procrustes
alignment did not fix it. A comparison whose seed control reproduces 429 of 432
kinases cannot answer the question asked of it in either direction. Dropping it
is a departure from the design this phase was specified against, and it is
recorded as a departure rather than presented as a result.

### 4.2.5 Dimensions

All embeddings in this thesis use 32 dimensions per sub-embedding, giving 64
for the concatenated variant. Earlier cluster runs used 64, so feature counts
quoted in older project notes are double those in Section 4.4.

## 4.3 The Leakage Guard

The embedding is always fitted on a graph from which every `phosphorylates`
edge has been removed. Those edges are the prediction target, so an embedding
computed with them in place would encode the labels directly and the
classifier's task would be trivial and meaningless.

The guard is independent of holding out individual edges for evaluation. It
applies in both regimes, including the predict-all regime of Section 4.7 where
nothing is held out, because the two measures address different problems: the
guard stops the representation from containing the answer, while holding out an
edge stops the classifier from having been trained on the specific case being
scored.

<!-- source: src_prediction/engine/leave_one_out.py -->

## 4.4 Pair Features

A kinase embedding K and a site embedding S are combined into one feature
vector by horizontal concatenation of four blocks,

$$x(K, S) = [\,K,\; S,\; |K - S|,\; K \odot S\,]$$

where the absolute difference and the Hadamard product are taken
element-wise. At 32 dimensions this gives 128 features.

<!-- source: src_prediction/data_prep/pair_features.py -->

The layout has a consequence that Chapter VI returns to. The first block is
constant for a given kinase across every site, so the classifier can learn a
per-kinase base rate that is added at every site. Under the context networks
the Hadamard block is largely constant too: the median share of the product
vector that is a per-kinase constant no weight vector can make site-dependent
is **95%** for the liver graph, 88% for control and 47% for generic. That is a
property of the embeddings rather than of the feature layout, and Section 5.6
gives the mechanism.

<!-- source: thesis/analysis/out/relational_only/embedding_geometry.txt -->

A feature layout dropping the K and S blocks and keeping only the relational
ones was proposed as a diagnostic. **No such run exists.** It is listed in
Section 7.3 as future work and no result in this thesis depends on it.

## 4.5 The Classifier and Its Negatives

The classifier is a logistic regression, liblinear solver, maximum 1,000
iterations, balanced class weights, fixed random state.

<!-- source: src_prediction/engine/inference_all.py, _fit_model -->

Positives are known kinase-substrate edges. Negatives are built per site by
taking the candidate kinases not known to act on that site, capped at 50 per
site.

**The cap is a head slice, not a sample.** The implementation truncates the
candidate list, which is in a fixed order, so the same early-alphabet kinases
become the negatives at every site. Measured on the frozen trial set, only **55
of 420** candidate kinases are ever used as a negative and **361 of the 415
scored kinases, 87.0%**, never are.

<!-- source: src_prediction/data_prep/negative_sampling.py; thesis/analysis/out/negative_sampling_audit.txt -->

The defect was audited in two stages and the distinction matters. A **local**
test asks whether the 55 ever-negative kinases are pushed down relative to the
other 360, and it detects nothing, with p between 0.060 and 0.840 across six
tests. That test cannot detect a **global** effect: if the classifier only ever
separates positives from the same 55 kinases, it learns a direction in feature
space that shifts every kinase's score. A rerun with uniform random negatives
was therefore performed, six runs in all, and it establishes that the global
effect is real and that it does not rescue the ranking. Replacing the sampler
moves the generic network's median adjusted rank from 79 to 74 with a
rank-biserial of +0.68, stable over three sampler seeds, and shrinks the
context effect from +0.380 to +0.283. It also makes site invariance worse, with
eta squared rising from 0.9997 to 1.0000 and the median per-kinase rank
standard deviation falling from 1.05 to 0.16, and it leaves the popularity
baseline's advantage unchanged.

<!-- source: thesis/analysis/out/random_negatives/randneg_compare.txt, randneg_site_dependence.csv, randneg_vs_popularity.csv -->

The head-slice sampler remains the project default. Every run reported in
Chapter V uses it except those explicitly labelled random-negative, and the
reason for not adopting the fix is comparability with the frozen trial set
rather than a judgement that the defect does not matter.

## 4.6 Leave-One-Out Evaluation

### 4.6.1 The Frozen Trial Set

Trials are frozen to a file before any run, so that every experiment evaluates
the identical set in the identical order. The multi-kinase set restricts
attention to sites with more than one known kinase, giving **6,909 trials over
2,459 sites**. Fifteen trials are unrankable in every run, because the held-out
kinase has no embedding, so all metrics are computed over **n = 6,894**. The
candidate list holds 420 kinases of which **415** are scored in every run, the
other five lacking an embedding. Integrity was verified across the eight runs
of the earlier phase: identical trial indices, identical held-out kinase per
index, identical unrankable set and 355 distinct held-out kinases.

<!-- source: thesis/analysis/out/verify_tests.txt, section V5 -->

### 4.6.2 A Single Trial

For trial i with held-out edge (k, s), the model is refitted on the training
matrix with that edge's row masked, every candidate kinase is scored against
site s, and the position of k in the descending score order is recorded. The
embedding is **not** recomputed per trial. It is fitted once per run on the
graph with `phosphorylates` stripped, which is what makes 6,909 trials
affordable, and is sound because the embedding never saw any label.

### 4.6.3 Adjusted Rank

The primary per-trial metric is the **adjusted** rank. Before the held-out
kinase is ranked, every other known true kinase for that site is removed from
the scored list. Without this adjustment a co-kinase whose edge was not held
out can outrank the held-out kinase and inflate its position, which measures
the co-kinase's edge rather than the prediction. The unadjusted rank is
retained in the output for backward compatibility and is not used for any
conclusion.

### 4.6.4 Within-Category Rank

Kinases differ enormously in how many substrates are known for them, so a
kinase with three annotated substrates competing against one with seventy is
not being asked a fair question. Kinases are therefore assigned to three
categories by their global PhosphoSitePlus substrate count, **poor** at five or
fewer, **average** at six to twenty and **rich** above twenty, which splits the
420 candidates into 166, 133 and 121. The count is global rather than
post-filter, so a kinase is not called poor merely because most of its
substrates fall outside the evaluated set. Within-category rank then ranks a
kinase only against the members of its own category, which reduces the
denominator from 420 to roughly 120 to 166.

<!-- source: src_prediction/data_prep/kinase_categories.py -->

This metric was adopted at the advisor's direction as the headline in place of
global prediction performance. Section 5.3 reports that it does not change the
conclusion: within-category ranking is also indistinguishable from the
degree-preserving null at any effect size that matters.

## 4.7 Predict-All Inference

Leave-one-out can only evaluate the kinase that was held out, at the sites
where it was held out. A comparison between two graphs needs every kinase's
rank at every site, so a second regime fits **one model per graph** and scores
the complete matrix.

Leakage is handled in two tiers. A pair that is a known positive is scored by a
model trained with only that one edge masked. Every other pair is scored by a
single global model trained on all known edges, there being nothing to leak for
a pair that was never a positive label. This masking is controlled by a flag.
Test 3 passes it **off**, deliberately: the specification asked for no cross
validation and for the trained data itself to be ranked, because the quantity
of interest is the shift between two graphs rather than held-out accuracy.
Section 4.9.3 states that choice as a limitation.

<!-- source: src_prediction/engine/inference_all.py -->

### 4.7.1 Chunking the Scoring Cache

The feature matrix for all pairs does not fit in memory. At 14,930 sites and
432 candidate kinases there are 6,449,760 pairs, which at 128 features is 6.2
GiB for a spectral run and at 256 features is 12.3 GiB for a concatenated one,
on a machine with 15.9 GiB that also has to hold the graph, the embeddings, a
1.05 GB training matrix and a six-million-row result frame.

The cache is therefore built, scored and discarded one chunk of sites at a
time, 500 sites per chunk by default, with only the sites carrying a known
positive retained for the masked tier. The loop iterates the chunk's site list
rather than the chunk's dictionary, which is what preserves emission order.

Chunking was verified identical rather than assumed equivalent. A 150-site run
at a chunk size of 40, four chunks instead of one, reproduces the stored
unchunked run **bit for bit**: 64,800 rows each, scores exactly equal with a
maximum absolute difference of zero, ranks equal on every row and the row order
unchanged. This is expected from the construction, since the feature builder is
row-wise, but it was checked because the alternative was to trust it.

Peak memory is measured by the process asking the operating system for its own
high-water mark rather than by polling from outside, which misses a short run's
peak. Measured peaks are flat in the site count, 3.27 GiB at 150 sites, 3.26 at
2,000 and 3.32 at 6,000, because the peak is set by loading the graph. All-sites
runs peaked at 3.41 to 3.72 GB.

<!-- source: thesis/RESEARCH_LOG.md 2026-11-03; outputs_prediction/rank_shift_allsites/logs/ -->

## 4.8 Evaluation Controls

Four controls are used. Each one answers a specific question of the form "would
this result appear anyway", and each is reported in Chapter V whether it passed
or failed.

**Table 4.2.** The controls and what each one rules out.

| Control | Construction | Rules out |
|---|---|---|
| degree-preserving null | rewire the added correlation edges, preserving every node's degree | that the effect is the degree sequence rather than the pairing |
| seed control | score the same graph twice, changing only the embedding seed | that the effect is embedding randomness |
| popularity baseline | rank kinases by substrate count, no embedding at all | that the model adds anything over an annotation prior |
| site-dependence check | variance decomposition of rank across sites within a kinase | that the model is answering the per-site question at all |

### 4.8.1 The Degree-Preserving Null

The null rewires the correlation edges that distinguish the two graphs while
preserving the degree sequence exactly, by repeated double edge swaps applied
per relation, with the number of swaps set to the edge count and the attempt
limit to twenty times that. Every node keeps its degree and almost every
pairing is destroyed. A graph scored against this null answers whether a
measured shift is carried by which sites the correlation edges connect or
merely by how many edges each node received.

<!-- source: src_prediction/runners/run_rank_shift.py, _degree_preserving_null -->

One rewiring is one draw. A kinase carrying no information beats a single null
draw about half the time, so a rule of the form "the real shift exceeds the
null shift" selects about half the kinases by construction. Test 3 therefore
uses twenty draws at 150 sites and reads a margin against the distribution,
which Section 4.9.3 describes. At all sites the sweep that exists is five
draws, so every all-sites figure in Chapter V rests on five.

### 4.8.2 The Seed Control

The seed control scores the **same** graph in both arms of the comparison,
changing only the embedding seed. A difference found by the real comparison is
interpretable only if the seed control finds none. For a deterministic
embedding the expected result is exactly zero, which makes this control a test
of the implementation as much as of the result.

### 4.8.3 The Popularity Baseline

The baseline ranks kinases by their substrate count with no embedding, no
features and no classifier, breaking ties by identifier to match the scoring
code, and applying the same adjusted-rank rule. Parity with the models is
enforced on two points that an earlier version of the baseline got wrong.
Substrate counts are taken over the 6,909 training edges rather than all 14,596
known edges, which removes a 2.11-fold information advantage, and the baseline
ranks the same 415 kinases the models score. Both variants are computed so the
effect of the correction is visible.

<!-- source: thesis/analysis/popularity_baseline.py; out/popularity_baseline.txt -->

### 4.8.4 Site Dependence

The site-dependence check decomposes the variance of a kinase's rank across
sites, reporting eta squared for the kinase factor and the per-kinase standard
deviation of rank. A model that answers "which kinase for this site" must
produce ranks that vary with the site. If almost all variance is between
kinases, the model is producing one ordering and applying it everywhere, and
the per-site question is not being answered regardless of how good the ranks
look.

<!-- source: thesis/analysis/site_dependence.py -->

## 4.9 The Three Validation Tests

Three tests were specified for nominating experimental validation candidates.
They are independent of each other by design, resting respectively on an
external tool, on the liver measurements alone and on the graphs.

### 4.9.1 Test 1: Kinase Activity by RokaiXplorer

RokaiXplorer (Yılmaz et al., 2024) is the hosted interface to RoKAI, which
infers kinase activity by propagating site-level measurements over a functional
network of substrate, interaction and co-evolution evidence before scoring each
kinase, so that a kinase's estimate does not rest only on the sites annotated
to it (Yılmaz et al., 2021).

RokaiXplorer is run on the liver phosphoproteomics to infer kinase activity
independently of the graph. Settings are recorded with the result: UniProt
human, PhosphoSitePlus and Signor as annotation sources, kinase-substrate,
protein interaction, structural distance and co-evolution as the network
components, a minimum of three substrates, false discovery control on with a
cutoff of 0.1, phosphorylation data only. The run returns a signed activity, a
z score and an FDR per kinase, and a per-target-site table.

<!-- source: scripts/rokai/, scripts/rokai/data/rokaixplorer_{kinases,targets}.csv.csv -->

### 4.9.2 Test 2: Presence in the Liver Data

Test 2 filters candidate kinases by whether they are observed in the liver
data at all. Two readings are computed and neither is applied to any run.
Filter A, the literal reading, requires a row in the protein expression sheet,
optionally surviving the six-abundance identification rule. Filter B requires
that the kinase itself carries a phosphosite row passing the same rule. The
same three flags can be computed for any gene, including substrates, which is
needed in Section 5.16.

<!-- source: src_prediction/runners/run_kinase_filters.py; thesis/analysis/test2_lookup.py -->

Filter A as specified is barely usable, and that is a result rather than an
implementation problem: the protein expression sheet holds 444 rows in total,
so almost no kinase survives it. Section 5.12 gives the counts.

### 4.9.3 Test 3: The Healthy-Versus-Cancer Rank Shift

Test 3 is the comparison the rebuilt graphs were constructed for. One embedding
and one model are fitted per graph, every pair is scored under both, and for
each kinase the distribution of its within-site rank under the healthy graph is
compared with its distribution under the cancer graph by a two-sample
Kolmogorov-Smirnov test, with Holm correction across kinases. The reported
effect size is the shift in median within-site rank.

Three runs are made per embedding: the real comparison, the seed control and
the null. Sites are sampled with a fixed seed for the 150-site smoke runs and
the full set is used for the all-sites runs.

A caveat applies to the KS statistic and is carried in the output rather than
left for the reader. Within one graph most kinases' within-site rank is nearly
constant across sites, so a one-rank shift yields a KS statistic near 1.0
trivially. Each kinase therefore also carries its within-graph rank standard
deviation and an `informative` flag at a threshold of 1.0. Significance is the
Holm-adjusted p-value alone, and the flag is descriptive, because a uniform
shift is a real shift and is what the test asks for. An earlier version of the
analysis used the flag to gate significance, which discarded a synthetic case
with a genuine five-rank shift at p = 7e-23.

**The selection rule.** The rule that turns Test 3 into a candidate list was
replaced on 2026-11-03. The previous rule standardized each kinase's shift by
the standard deviation of its null shifts, which forces the exclusion of every
kinase whose null draws come out identical, 205 of 432 at 150 sites and 359 of
432 at all sites. Those are often the clearest cases rather than the weakest: a
rewiring that returns the same shift on all twenty draws, against a real shift
a hundred ranks away, is strong evidence discarded for having no variance to
divide by. The same denominator inflates the statistic without bound at the
other end.

The replacement takes the margin against the null **maximum**:

| Quantity | Definition |
|---|---|
| `beats_all_nulls` | real absolute shift exceeds every null absolute shift |
| `excess` | real absolute shift minus the maximum null absolute shift, in ranks |
| candidate | `beats_all_nulls` and `excess` at least 20 ranks in both site sets and the direction agreeing between them |

With identical null draws the maximum equals the mean, so a degenerate null is
judged on the same footing as any other and no kinase is held out for lacking
variance. The threshold is a parameter and counts at 10, 20 and 40 ranks are
always reported. The standardized statistic and an add-one empirical p are kept
as reference columns and select nothing.

Kinases whose real shift falls at least 20 ranks **below** their null maximum
in both site sets are reported separately. They are not candidates and they are
not noise either: the real cancer edges move them less than a degree-preserving
rewiring of those same edges does, which is a result about the pairing.

<!-- source: thesis/analysis/test3_candidates.py; test3_null_fdr.py -->

Two limitations of Test 3 as specified. Nothing is held out, so the ranks of
known edges are produced by a model that trained on them; this is deliberate
and is sound for a between-graph comparison but means no Test 3 number is a
held-out accuracy. And the margin is an **upper bound** at the null count used,
because a maximum over more draws can only rise. The script prints the number
of null files it read in its header for this reason. The all-sites margins in
Chapter V are computed against five draws, so they can only fall.

### 4.9.4 Cross-Referencing the Three Tests

A candidate's direction under Test 3 is compared with the sign of its KSEA
score and with the sign of its RokaiXplorer activity. Agreement means a kinase
gaining predicted relevance scores up, or losing predicted relevance scores
down. Agreement is three-valued rather than binary: a kinase a test cannot
score carries no evidence either way, which is a weaker objection than one
scored in the opposite direction, so it is ordered between agreement and
disagreement.

Because both cross-references score a kinase from its annotated substrates
measured in this dataset, two tests agreeing is not two independent
observations. A companion analysis lists, for every kinase agreeing in all
three tests, the sites each score rests on and groups the kinases that share
them, over all scored kinases rather than only the agreeing ones.

<!-- source: thesis/analysis/test3_substrate_overlap.py -->

### 4.9.5 KSEA

Kinase-substrate enrichment analysis follows Wiredja et al. (2017), scoring a
kinase by the mean log2 fold change of its annotated substrates present in the
dataset,

$$\text{score}_k = (\bar{s}_k - \bar{p})\,\frac{\sqrt{m_k}}{\delta}$$

where the bar terms are the substrate and global mean log2 fold change, m is
the number of substrates present and delta is the global standard deviation.
The square root of m belongs in the numerator, so larger substrate sets are
rewarded through a lower standard error rather than penalized.

Two implementation notes bear on Chapter V. The fold change is computed as the
log2 of the ratio of means across conditions, which is not the same quantity as
the mean of the per-sample log2 ratios and can differ substantially when one
batch carries extreme values; Section 5.15 shows a case where the two differ by
three log2 units. And a peptide carrying more than one phosphate is credited
entirely to a single site whenever only one site is localized on it, so a site
can inherit the abundance of a peptide that is not specific to it.

<!-- source: src_prediction/analysis/ksea.py -->

The significance convention matters too. The published figure of 17 of 64
scoreable kinases at adjusted p below 0.05 uses a one-tailed test applied to
the absolute score. The two-tailed figure is **12 of 64** and is the one used
in this thesis, with 17 of 64 cited once as the original convention.

<!-- source: thesis/analysis/out/ksea_twotailed.txt -->

## 4.10 Metrics and Statistics

Ranking is reported as the median adjusted rank and as Hit@10 and Hit@20, the
fraction of trials whose adjusted rank is at most 10 or 20. These are absolute
cutoffs, not percentiles. Earlier project documentation labels them "top-10%"
and "top-20%", which wrongly implies a percentile, and that labelling is not
used here.

Paired comparisons between runs over the same trial set use the Wilcoxon signed
rank test with the rank-biserial correlation as the effect size, and every
p-value is reported with its effect size. Families of tests are corrected by
Holm where the question is which individual members are significant, and by
Benjamini-Hochberg where the question is the proportion of discoveries. The
Holm implementation was checked against an independent implementation on random
families after an earlier version of it was found to be computing
Benjamini-Hochberg under the Holm name; the shared helper was correct, so no
earlier result was affected.

Empirical p-values against N null draws use the add-one form,

$$p = \frac{1 + \#\{\text{null} \geq \text{real}\}}{1 + N}$$

with the tie counted against the kinase. This has a floor of 1/(N+1), and under
Benjamini-Hochberg the k-th smallest p-value is adjusted to p times n over k,
so reaching a false discovery rate of q at the floor requires more than p times
n over q kinases to sit at the floor together. At N = 20 and n = 432 that is
206 kinases for q = 0.10. This is arithmetic rather than evidence, and it is
stated so that a zero count from the empirical test is not read as a finding.

<!-- source: thesis/analysis/test3_null_fdr.py; thesis/analysis/stat_tests.py -->

## 4.11 Figures and Tables

**Figure 4.1.** The pipeline as a flow diagram: graph, strip the target, embed,
pair features, train, score, rank, with the two evaluation regimes as branches
and the four controls attached to the branch each one tests. Source: this
chapter.

**Figure 4.2.** The eigenvalue spectrum of the normalized Laplacian for the
healthy graph, the lowest 60 eigenvalues on a log scale, with the
C-dimensional null space shaded and the first genuinely non-zero eigenvalue
marked. Source: `thesis/analysis/out/relational_only/spectral_spectrum.txt`.
[TODO: recompute the spectrum on the rebuilt healthy graph; the values quoted
in Section 4.2.3 are from the earlier graphs.]

**Figure 4.3.** Per-dimension correlation between seeds 42 and 7 under the
three configurations of Table 4.1, as three overlaid strips of 32 points.
Source: Table 4.1.

Tables 4.1 and 4.2 are given in place above. Two further tables are proposed:
a feature-layout table giving the four blocks and their dimensions, and a table
of the three tests with their inputs, outputs and what each one cannot answer.

## 4.12 Summary

The pipeline is a logistic regression over pair features built from node
embeddings of a graph that has had the prediction target removed. Two
evaluation regimes serve two purposes, recovery of known biology by leave-one-out
and a complete rank matrix by predict-all. Three implementation facts from this
chapter are load-bearing in Chapter V. The spectral embedding shipped the
Laplacian null space as between a third and a half of its dimensions until it
was repaired, and the repair is what makes a reproducible between-graph
comparison possible. The negative sampler is a head slice over 55 of 420
kinases, whose global effect is real and measured. And the feature layout gives
the classifier a per-kinase constant that the context embeddings leave almost
nothing else to work with.

Four controls are defined, and they are reported in Chapter V whether they
passed or failed. Two of them failed on the original pipeline.

## References Cited in This Chapter

Grover, A., & Leskovec, J. (2016). node2vec: Scalable feature learning for
networks. *Proceedings of the 22nd ACM SIGKDD International Conference on
Knowledge Discovery and Data Mining*, 855-864.
https://doi.org/10.1145/2939672.2939754

Perozzi, B., Al-Rfou, R., & Skiena, S. (2014). DeepWalk: Online learning of
social representations. *Proceedings of the 20th ACM SIGKDD International
Conference on Knowledge Discovery and Data Mining*, 701-710.
https://doi.org/10.1145/2623330.2623732

von Luxburg, U. (2007). A tutorial on spectral clustering. *Statistics and
Computing, 17*(4), 395-416. https://doi.org/10.1007/s11222-007-9033-z

Wiredja, D. D., Koyutürk, M., & Chance, M. R. (2017). The KSEA App: A web-based
tool for kinase activity inference from quantitative phosphoproteomics.
*Bioinformatics, 33*(21), 3489-3491.
https://doi.org/10.1093/bioinformatics/btx415

Yılmaz, S., Ayati, M., Schlatzer, D., Çiçek, A. E., Chance, M. R., & Koyutürk,
M. (2021). Robust inference of kinase activity using functional networks.
*Nature Communications, 12*, 1177. https://doi.org/10.1038/s41467-021-21211-6

Yılmaz, S., Blasco Tavares Pereira Lopes, F., Schlatzer, D., Ayati, M., Chance,
M. R., & Koyutürk, M. (2024). Making proteomics accessible: RokaiXplorer for
interactive analysis of phospho-proteomic data. *Bioinformatics Advances,
4*(1), vbae077. https://doi.org/10.1093/bioadv/vbae077
