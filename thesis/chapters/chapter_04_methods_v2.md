# CHAPTER IV: METHODS

## 4.1 Overview

The prediction problem is posed as binary classification over kinase and site
pairs. A node embedding is computed on a graph from which the prediction target
has been removed, a kinase and a site are combined into a feature vector, a
logistic regression is trained on known kinase-substrate edges as positives and
unlabeled pairs as negatives and for a given site every candidate kinase is
scored and ranked.

Two evaluation regimes are used. **Leave-one-out** holds out one known edge at
a time and asks where the held-out kinase lands among its competitors, which
measures recovery of known biology; it is the regime of Experiment 1.
**Predict-all** fits one model per graph and scores every pair without holding
anything out, which produces a complete rank matrix and is what a comparison
between two graphs requires; it is the regime of Experiment 2. The second
regime exists because the first can only ever evaluate the kinase that
happened to be held out.

The chapter is organized around one claim: that a measured difference between two graphs
reflects the biology those graphs encode and not the embedding, the features, the classifier, the sampler or the
random seed. Section 4.7 describes the controls that test that claim in
Experiment 1, and Section 4.10 the controls and the selection rule of
Experiment 2. Section 4.4 describes the change of feature design that
Experiment 2 required, which is the main methodological step between the two
experiments. The methods are described as they were run, including their defects, because
those defects are among the results.

**Figure 4.1.** The final pipeline. Two graphs are built from 165 normal and 165 tumor samples on one shared node set. Spectral embedding, pair-only features and logistic regression run on each graph, and the rankings go to held-out evaluation and to the tumor shift against 50 degree-preserving nulls.

### 4.1.1 The Problem, Stated Formally

Let the graph be a heterogeneous graph whose node set is the disjoint union of
a protein set and a phosphosite set, whose relations are named and whose edges
are triples of two nodes and a relation.

$$G = (V, E, R), \quad V = P \cup S, \quad E \subseteq V \times V \times R$$

The candidate kinases are a distinguished subset of the proteins, written as a
script K below and in Table 4.1. The known kinase-substrate associations are
the edges of the relation `phosphorylates`, written Y, and the embedding graph
is the graph with every such edge removed.

$$Y = \{(k, s) \in \mathcal{K} \times S : (k, s, \mathrm{phosphorylates}) \in E\}, \quad G \setminus Y$$

A model is a pair of maps. An embedding assigns to each node of the embedding
graph a vector of d real coordinates, and a scorer assigns to each kinase and
site pair a value in the unit interval, computed from the two vectors and from
features of the pair. At a site the scorer orders the candidate kinases by
descending score, and the rank of a kinase is its position in that order.

$$\mathrm{rank}(k \mid s) = |\{k' \in \mathcal{K} : f(k', s) > f(k, s)\}| + 1$$

The prediction task is to produce that order at every site, given the embedding
graph and Y. Two instances of it are used. The leave-one-out instance removes
one element of Y, refits the scorer and reports the rank of the removed kinase,
which is Experiment 1. The predict-all instance fits one scorer per graph and
reports the whole matrix of ranks, which is Experiment 2.

The context question is a comparison of two such instances. Given two graphs on
one shared node set that differ in exactly one relation, the shift of a kinase
at a site is its rank in the second graph minus its rank in the first. The
question RQ1 asks is how large that shift is, and the question RQ2 asks is
whether its distribution over sites, summarized per kinase, exceeds what a
degree-preserving rewiring of the differing relation produces.

### 4.1.2 Notation

Table 4.1 lists every symbol used in this chapter and in Chapter V, with the
section where each is defined. Two symbols share the letter K and are not the
same object. The candidate kinase set is written as a script K in the display
equations above. The plain K of Section 4.4.1 is the matrix whose rows are the
kinase embedding vectors of a batch of pairs, which is how the feature
expression is written in the code and in the figures, and it is left in that
form here.

**Table 4.1.** Notation. Sections are where the symbol is first defined.

| Symbol | Meaning | Defined in |
|---|---|---|
| G, V, E, R | the graph, its nodes, its edges and its relations | 4.1.1 |
| P, S | protein nodes and phosphosite nodes | 3.4 |
| script K | the candidate kinases, a subset of P. 435 in Experiment 2, of which 299 are ranked | 4.10.1 |
| Y | the known kinase-substrate associations, 14,596 in Experiment 2 | 4.1.1 |
| G minus Y | the embedding graph, every `phosphorylates` edge removed | 4.3 |
| C | connected components of the embedding graph | 4.2.3 |
| A, D, L | adjacency, degree and the symmetric normalized Laplacian | 4.2.3 |
| d | embedding dimensions, 32 throughout | 4.2.1 |
| K, S in a feature expression | the matrices of kinase and site embedding vectors for a batch of pairs | 4.4.1 |
| x(k, s) | the feature vector of one kinase and site pair | 4.4.1 |
| m(k, s) | the Kinase Library percentile of the pair, divided by 100 | 4.4.3 |
| miss(k, s) | 1 when the pair has no percentile, 0 otherwise | 4.4.3 |
| f(k, s) | the scorer, a probability in the unit interval | 4.1.1 |
| rank(k given s) | the position of kinase k among the candidates at site s | 4.1.1 |
| r_H, r_C | rank in the healthy graph and in the cancer graph, 1 to 299 | 4.10.2 |
| d(k, s) | the shift, r_C minus r_H. Negative is a better rank in tumor | 4.10.2 |
| N | degree-preserving rewirings drawn, 50 in Experiment 2 | 4.10.3 |
| eta squared | the share of rank variance carried by kinase identity | 4.7.4 |
| rho | the Spearman rank correlation | 4.13 |

## 4.2 Node Embeddings

### 4.2.1 The Strategy Interface

An embedding is any object implementing a single method that takes a graph and
returns a mapping from node identifier to a fixed-length real vector, together
with an attribute stating whether it expects a directed graph. Three strategies
are used in this thesis, and a fourth, Residual2Vec, was tested in Experiment 2
and not adopted (Section 4.12.2).

### 4.2.2 Random-Walk Embeddings

The random-walk strategy implements node2vec (Grover & Leskovec, 2016). With
the return and in-out parameters both at 1.0 it reduces to DeepWalk (Perozzi et
al., 2014) and takes a faster path that skips the transition-probability
precomputation. Settings are 32 dimensions, walk length 10, 25 walks per node,
window 5 and minimum count 1, on the directed graph.

Two settings differ between callers, and the difference affects the results. The
implementation's own defaults for thread count and for training batch size are
not the values the prediction runs use. Batch size changes how the corpus is
fed to the training routine and therefore changes the result, not only the
runtime, so a run that does not set it explicitly is not comparable with one
that does.

A seed-averaged variant averages node2vec over seeds 42, 7 and 13. A plain mean
of three fits would be wrong, because the node2vec objective is invariant to
rotation and each fit lands in its own arbitrary orthogonal basis, so averaging
raw vectors cancels structure instead of reinforcing it. Each run is therefore
rotated onto the first seed's basis by an orthogonal Procrustes solution before
averaging. This reduces seed variance and does not remove it: the rotation is
fitted on the nodes the runs share, so a node whose neighborhood two runs
disagree about stays disagreed about.

### 4.2.3 Spectral Embeddings and the Null-Space Defect

The spectral strategy embeds the graph by the eigenvectors of the symmetric
normalized Laplacian,

$$L = I - D^{-1/2} A D^{-1/2}$$

computed on the symmetrized, binarized adjacency matrix, with isolated nodes
given a unit diagonal so their rows are finite. The eigenvectors of the
smallest eigenvalues are computed by the ARPACK Lanczos solver from a seeded
random starting vector. It is the embedding of every Experiment 2 result.

#### The defect.
The normalized Laplacian of a graph with C connected components
has a C-dimensional null space, and the original implementation requested
exactly 33 eigenvectors for 32 dimensions and discarded one. Discarding one is
correct only when C = 1. Two consequences follow, and both were measured.

The first is that the retained dimensions are not informative. Any orthonormal
basis of the null space is a valid answer, and on a graph with C components the
null vectors restricted to a component are scalar multiples of the square root
of the degree. On the Experiment 1 networks, which have 34, 116 and 122
components of size two or more, 13 to 18 of 72 computed eigenvalues were numerically zero, below 1e-6, and the null dimensions placed in the embedding regressed on
the square root of degree at **R-squared = 1.0000**, against 0.0011 for the
informative dimensions. Between a third and a half of the embedding was therefore the
degree sequence rescaled.

The second is that the embedding is not reproducible. Asking for 33 vectors
when most of them must span a degenerate eigenspace leaves the solver no room,
so it returns a differently converged basis for each starting vector.

#### The repair.
It has two halves, and both are necessary. Give the solver a buffer
by requesting C + 33 vectors, and discard one vector per component instead of
exactly one. C is taken from the graph by counting connected components and
not from an eigenvalue threshold, because the solver does not resolve the
degenerate eigenvalues to better than about 1e-6 even with the buffer.

**Table 4.2.** The repair measured on two builds of a shared-node graph
assembled from the Experiment 1 workbook, which differ in their number of
components. The statistic is the per-dimension absolute correlation between
the embeddings produced under seeds 42 and 7, so 1.0 means the dimension is
reproducible.

| Build | Configuration | Median correlation | Dimensions above 0.9 |
|---|---|---|---|
| A, 19,358 edge-bearing nodes, C = 29 | 33 vectors, drop 1 (original) | 0.0009 | 2 of 32 |
| A, 19,358 edge-bearing nodes, C = 29 | C + 33 vectors, drop 1 | 1.0000 | 21 of 32 |
| A, 19,358 edge-bearing nodes, C = 29 | C + 33 vectors, drop all C (the repair) | **1.0000** | **32 of 32** |
| B, 19,476 edge-bearing nodes, C = 21 | 33 vectors, drop 1 (original) | 1.0000 | 25 of 32 |
| B, 19,476 edge-bearing nodes, C = 21 | C + 33 vectors, drop all C (the repair) | **1.0000** | **32 of 32** |

Appendix Table G.2 gives the archived output for each build.


The unrepaired code performs worse on build A than on build B, for the reason
given next. The solver is asked for
33 vectors regardless of C, so the number left over above the null space is
33 minus C: four on build A and twelve on build B. With four the solver has
almost no room and returns a different basis for each starting vector, which is
the 0.0009. With twelve it mostly converges and 25 of 32 dimensions come out
reproducible.

Two conclusions follow. The defect's severity is a property of the graph and not
only of the code, so the same implementation can look broken on one build and
nearly sound on another, and casual testing can miss the failure. Even on the favorable build the original configuration
leaves 7 of 32 dimensions irreproducible, where the repair leaves none. The
repair is therefore worth applying at any C.

Dropping the whole null space also removes the degree channel. Keeping only
eigenvectors whose eigenvalue exceeds 1e-6 leaves **0 of 32** dimensions
correlated with the square root of degree.

**Figure 4.2.** Per-dimension correlation between seeds 42 and 7 under the five configurations of Table 4.2, one row of 32 cells per configuration.

The repair is optional and off by default, so every result produced before it
reproduces unchanged. Every Experiment 2 run has it on, and Section 4.10.4
describes the seed control that tests it there.

#### A remaining limitation.
On the Experiment 2 cancer graph, C = 15, the
solver returns only seven numerically zero eigenvalues among the lowest it
computes, and the eighth smallest is 0.007 (Figure 4.3). The solver has
therefore converged to eight non-null vectors in place of eight of the null
vectors. Because the repair drops one vector per component counted from the
graph, it removes the seven null vectors and also eight informative vectors,
with eigenvalues from 0.007 to 0.209, and keeps 32 dimensions starting at
0.211. The embedding is still deterministic and contains no null vector, but it
lacks the eight lowest-frequency informative directions. All three Experiment 2
models share this embedding, so the limitation affects them equally and does
not bear on the comparison between them.

**Figure 4.3.** The lowest 40 eigenvalues returned by the solver for the Experiment 2 cancer graph, which has 15 components, on a log scale. Seven are numerically zero; the shaded band marks the 15 vectors the repair drops.

Two properties that a spectral embedding might be expected to have do not hold
on the Experiment 1 graphs, where they are inverted. High-degree nodes are
penalized by construction for the non-trivial eigenvectors but not for the null
space, which is one reason discarding the null space matters. The spectral embedding also shares node2vec's hub bias there: Section 5.6 reports its
ranking correlating with graph degree at Spearman -0.9995, against node2vec's
-0.4362.

**Figure 4.4.** The spectral embedding with the null-space repair, as run. The
component count is taken on the undirected embedding graph, the solver is asked
for C + d + 1 vectors rather than d + 1, and the first C are dropped rather
than the first one. Line 8 is the remaining limitation of Section 4.2.3: on the
Experiment 2 graphs the solver returns seven numerically zero eigenvalues where
C is 15, and the implementation drops C regardless.

### 4.2.4 Dimensions

All embeddings in this thesis use 32 dimensions, and the feature counts that
follow in Section 4.4 are those of a 32-dimensional embedding.

## 4.3 The Leakage Guard

The embedding is always fitted on a graph from which every `phosphorylates`
edge has been removed. Those edges are the prediction target, so an embedding
computed with them in place would encode the labels directly and the
classifier's task would be trivial and meaningless.

The guard is independent of holding out individual edges for evaluation. It
applies in both regimes, including the predict-all regime of Section 4.9 where
nothing is held out, because the two measures address different problems: the
guard stops the representation from containing the answer, while holding out an
edge stops the classifier from having been trained on the specific case being
scored.

## 4.4 Pair Features

### 4.4.1 Embedding Features

In Experiment 1 a kinase embedding K and a site embedding S are combined into
one feature vector by horizontal concatenation of four blocks,

$$x(K, S) = [\,K,\; S,\; |K - S|,\; K \odot S\,]$$

where the absolute difference and the Hadamard product are taken element-wise.
At 32 dimensions this gives 128 features.

The layout has a consequence that Chapter VI returns to. The first block is
constant for a given kinase across every site, so the classifier can learn a
per-kinase base rate that is added at every site. Under the context networks
the Hadamard block is largely constant too: the median share of the product
vector that is a per-kinase constant no weight vector can make site-dependent
is **95%** for the liver graph, 88% for control and 47% for generic. That is a
property of the embeddings and not of the feature layout, and Section 5.6 gives
the mechanism.

### 4.4.2 From Embedding Features to Pair Features

Experiment 2 fitted three models in sequence on the same graphs, the same
embedding, the same training pairs and the same sites, and they differ only in
their features.

**Table 4.3.** The three Experiment 2 models. The pair-only model is the final
model; the other two are ablations.

| Model | Features | Count |
|---|---|---|
| embedding-feature model | K, S, abs(K - S) and K times S, as in Experiment 1 | 128 |
| motif-augmented model | S, K, cosine(K, S), motif percentile, motif missing | 67 |
| pair-only model | cosine(K, S), motif percentile, motif missing | 3 |

The step from the second model to the third rests on an identity of logistic
regression. The model's logit for a kinase k at a site s is a sum of
contributions from each feature block. A block that depends only on the site,
such as S, adds the same amount to every kinase at that site, so it cannot
change the ranking of kinases at the site at all. A block that depends only on
the kinase, such as K, adds the same amount to that kinase at every site, so it
gives every site the same baseline order. Only the blocks that depend on both,
the cosine and the motif terms, can make a ranking specific to a site.

How much of the ranking each block carries was measured directly. For the
motif-augmented model, the logit of each of the 299 ranked kinases was split
into its kinase-only part and its pair part at each site of a 500-site sample of the cancer graph, and the
variance of each part across kinases was taken within the site. The
kinase-only part explained **99.3%** of the within-site variance of the logit
and the pair part **0.4%**, with twice their covariance contributing the
remaining 0.3%. A model keeping the kinase embedding and the pair terms but
dropping the site embedding gives the same split. The motif feature therefore
entered the model, but the ranking at every site was still almost entirely a
fixed order of kinases, so the same kinases led every site and a kinase moved
the same way between the two graphs at almost every site. Chapter V reports
both consequences.

The pair-only model removes the kinase-only and site-only blocks and keeps the
three pair terms,

$$x(k, s) = [\,\cos(K, S),\; m(k, s),\; \mathrm{miss}(k, s)\,]$$

where m is the Kinase Library percentile of Section 4.4.3 divided by 100 and
miss is 1 when no percentile exists for the pair, in which case m is set to
0.5, the middle of the percentile scale. Every column is standardized on the
training matrix. Standardizing matters whenever embedding coordinates and the
motif enter one model: spectral coordinates are of the order of the inverse
square root of the node count, about 0.005 here, against 0 to 1 for the
motif, and an L2-penalized regression on raw columns would shrink the
embedding terms by scale alone. The fitted pair-only model weights the three
standardized features at 0.35, 0.67 and -1.41 on the healthy graph and 0.32,
0.67 and -1.41 on the cancer graph, so a higher cosine and a higher motif
percentile both raise a kinase's score, and a kinase without a motif score is
demoted.

**Figure 4.5.** Pair features, the classifier and the ranking, as run for all
three feature designs. Only line 7 differs between them: the design selects
which blocks of the feature vector are assembled, and Table 4.3 gives the
three. Lines 2 to 5 are the negative sampler of Section 4.5, capped at 50 per
site. Line 13 is the tie-break that makes the ranking deterministic, and it is
the rule the popularity baseline of Section 4.7.3 matches.

### 4.4.3 The Kinase Library Motif Percentile

The Kinase Library (Johnson et al., 2023; Yaron-Barir et al., 2024) gives each
kinase a position-specific substrate preference measured on synthetic peptide
libraries, and scores a site sequence against it. Its percentile places that
score within the distribution of scores of the kinase over a reference
phosphoproteome, so a percentile of 90 means the site matches the kinase's
motif better than 90% of reference sites. Version 1.8.0 is used. Each site's
15-residue window, centered on the phosphorylated residue, is scored: serine
and threonine sites against the 311 serine/threonine matrices and tyrosine
sites against the 93 tyrosine matrices, including the non-canonical ones.

Of the 404 matrices, 367 map onto one of the 435 candidate kinases through the
library's own table of matrix and gene names, so 364 of the 435 candidates,
and 243 of the 299 ranked kinases, have a matrix. The 56 ranked kinases
without one include lipid and metabolic kinases and proteins without a
protein kinase domain, such as the PI3K subunits, PCK1, PKM and PRKAG2, as well as
protein kinases the library does not cover, such as ARAF, CDK11A and MAST3. Windows come from the
CoPheeMap tables for measured sites and from PhosphoSitePlus for the other
labeled sites, and 22,145 of the 22,445 graph sites, including 12,907 of the
13,051 measured ones, have a window. Over the 299 ranked kinases at the 13,051
measured sites, 37.8% of pairs have no percentile, because the kinase has no
matrix, the site has no window or the kinase and the residue are of different
types.

The percentile cannot leak the labels. The matrices are measured on peptide
libraries and not taken from PhosphoSitePlus, and the percentile is computed
against the library's own reference phosphoproteome, so a known
kinase-substrate pair receives no information from its being known.

The running example is a case where the percentile carries the whole
distinction. CDKL5's Kinase Library percentile is 91.4 at SQSTM1 S272 and 73.6
at the neighboring T269. The two sites are three residues apart on one protein,
so their embeddings are close and the cosine term separates them barely; the
motif term is what the model has to tell them apart with.

## 4.5 The Classifier and Its Negatives

The classifier is a logistic regression, liblinear solver, maximum 1,000
iterations, balanced class weights, fixed random state.

Positives are known kinase-substrate edges. Negatives are built per site by
taking the candidate kinases not known to act on that site, capped at 50 per
site.

**The cap is a head slice, not a sample.** The implementation truncates the
candidate list, which is in a fixed order, so the same early-alphabet kinases
become the negatives at every site. Measured on the frozen trial set of
Experiment 1, only **55 of 420** candidate kinases are ever used as a negative
and **361 of the 415 scored kinases, 87.0%**, never are.

The defect was audited in two stages and the distinction matters. A **local** test asks whether the ever-negative kinases are pushed down relative to the others, 54 against 361 of the 415 scored kinases in the predict-all runs and 47 against 308 of the 355 held-out kinases in leave-one-out, and it detects nothing, with p between 0.060 and 0.840 across eight tests. That test cannot detect a **global** effect: if the classifier only ever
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

The head-slice sampler remains the default in both experiments. Every
Experiment 1 run reported in Chapter V uses it except those explicitly labeled
random-negative, and the reason for not adopting the fix is comparability with
the frozen trial set and not a judgement that the defect does not matter. In
Experiment 2 the classifier is trained on every known pair whose kinase and
site both have an embedding, with negatives drawn by the same rule from all 435
candidate kinases, which gives **511,744 training pairs**; the training set is
identical for the healthy and the cancer graph and for all three Experiment 2
models.

## 4.6 Leave-One-Out Evaluation

The leave-one-out evaluation of this section is run on the four Experiment 1
networks that Section 3.2 describes, Generic, Control, Cancer and Liver FC.
Every figure it produces is reported in Chapter V.

### 4.6.1 The Frozen Trial Set

Trials are frozen to a file before any run, so that every experiment evaluates
the identical set in the identical order. The multi-kinase set restricts
attention to sites with more than one known kinase, giving **6,909 trials over
2,459 sites**. Fifteen trials are unrankable in every run, because the held-out
kinase has no embedding, so all metrics are computed over **n = 6,894**. The
candidate list holds 420 kinases of which **415** are scored in every run, the
other five lacking an embedding. Integrity was verified across the eight
Experiment 1 runs: identical trial indices, identical held-out kinase per
index, identical unrankable set and 355 distinct held-out kinases.

### 4.6.2 A Single Trial

For trial i with held-out edge (k, s), the model is refitted on the training
matrix with that edge's row masked, every candidate kinase is scored against site s and the position of k in the descending score order is recorded. The
embedding is **not** recomputed per trial. It is fitted once per run on the
graph with `phosphorylates` removed, which is what makes 6,909 trials
affordable, and is sound because the embedding never saw any label.

### 4.6.3 Adjusted Rank

The primary per-trial metric is the **adjusted** rank. Before the held-out
kinase is ranked, every other known true kinase for that site is removed from
the scored list. Without this adjustment a co-kinase whose edge was not held
out can outrank the held-out kinase and inflate its position, which measures
the co-kinase's edge and not the prediction. The unadjusted rank is retained in
the output and is not used for any conclusion.

### 4.6.4 Within-Category Rank

Kinases differ enormously in how many substrates are known for them, so a
kinase with three annotated substrates competing against one with seventy is
not being asked a fair question. Kinases are therefore assigned to three
categories by their global PhosphoSitePlus substrate count, **poor** at five or
fewer, **average** at six to twenty and **rich** above twenty, which splits the
420 candidates into 166, 133 and 121. The count is global, not post-filter, so
a kinase is not called poor merely because most of its substrates fall outside
the evaluated set. Within-category rank then ranks a kinase only against the
members of its own category, which reduces the denominator from 420 to roughly
120 to 166. Experiment 2 uses the same three categories, counted over the
distinct substrate sites of each kinase in its graph, to stratify its results.

This metric was adopted as the primary metric for this comparison, in place
of global prediction performance. Section 5.3 reports that it does not change the
conclusion: within-category ranking is also indistinguishable from the
degree-preserving null at any effect size that matters.

## 4.7 Evaluation Controls

Four controls are used in Experiment 1. Each one answers a specific question of
the form "would this result appear anyway", and each is reported in Chapter V
whether it passed or failed.

All four run on Experiment 1, and all four run again on Experiment 2: the
degree-preserving null as fifty draws with a selection rule (Section 4.10.3),
the seed control (Section 4.10.4), the popularity baseline on the held-out pairs
(Section 5.23) and, in place of the variance decomposition of rank, the
within-site decomposition of the classifier's logit of Section 4.4.2, which is
the Experiment 2 form of the site test and the control that selected the final
model.

**Table 4.4.** The controls and what each one rules out.

| Control | Construction | Rules out |
|---|---|---|
| degree-preserving null | rewire the added correlation edges, preserving every node's degree | that the effect is the degree sequence and not the pairing |
| seed control | score the same graph twice, changing only the embedding seed | that the effect is embedding randomness |
| popularity baseline | rank kinases by substrate count, no embedding at all | that the model adds anything over an annotation prior |
| site-dependence check | variance decomposition of rank across sites within a kinase | that the model is answering the per-site question at all |

### 4.7.1 The Degree-Preserving Null

The null rewires the correlation edges that distinguish two graphs while
preserving the degree sequence exactly, by repeated double edge swaps applied
per relation, with the number of swaps set to the edge count and the attempt
limit to twenty times that. Every node keeps its degree and almost every
pairing is destroyed. A graph scored against this null answers whether a
measured shift is carried by which sites the correlation edges connect or
merely by how many edges each node received.

One rewiring is one draw. A kinase carrying no information beats a single null
draw about half the time, so a rule of the form "the real shift exceeds the
null shift" selects about half the kinases by construction. A selection rule
therefore needs many draws, and Experiment 2 uses fifty (Section 4.10.3).

### 4.7.2 The Seed Control

The seed control scores the **same** graph in both arms of the comparison,
changing only the embedding seed. A difference found by the real comparison is
interpretable only if the seed control finds none. For a deterministic
embedding the expected result is exactly zero, which makes this control a test
of the implementation as much as of the result. For a stochastic embedding it
measures the noise floor that a real difference has to exceed, which is how it
is used in Section 4.12.2.

### 4.7.3 The Popularity Baseline

The baseline ranks kinases by their substrate count with no embedding, no
features and no classifier, breaking ties by identifier to match the scoring code and applying the same adjusted-rank rule. Parity with the models
requires two conditions, and both are easy to miss. Substrate counts are taken
over the 6,909 training edges and not over all 14,596 known edges, which
removes a 2.11-fold information advantage, and the baseline ranks the same 415
kinases the models score. Both variants are computed so the size of that
advantage is visible.

The Experiment 2 form of the baseline is built the same way on that
experiment's quantities. Substrate counts are taken over each fold's training
positives, so the baseline and the model lose the same labels, and the baseline
ranks the same 299 kinases the models score, on the same 1,407 known pairs and
the same five folds as the held-out evaluation of Section 4.9. Two details
differ from the Experiment 1 form. The rank is the rank among all 299 kinases
at the site with no other kinase removed, because that is the rule the
Experiment 2 held-out rank uses, where Experiment 1 used the adjusted rank; and
the baseline uses no graph, so one ordering serves the healthy and the cancer
condition alike and a single set of figures answers for both. Results are in
Section 5.23.

### 4.7.4 Site Dependence

The site-dependence check decomposes the variance of a kinase's rank across
sites, reporting eta squared for the kinase factor and the per-kinase standard
deviation of rank. A model that answers "which kinase for this site" must
produce ranks that vary with the site. If almost all variance is between
kinases, the model is producing one ordering and applying it everywhere, and
the per-site question is not being answered regardless of how good the ranks
look.

## 4.8 KSEA

Kinase-substrate enrichment analysis is used in Experiment 1. It follows
Wiredja et al. (2017), scoring a kinase by the mean log2 fold change of its
annotated substrates present in the dataset,

$$\text{score}_k = (\bar{s}_k - \bar{p})\,\frac{\sqrt{m_k}}{\delta}$$

where the bar terms are the substrate and global mean log2 fold change, m is
the number of substrates present and delta is the global standard deviation.
The square root of m belongs in the numerator, so larger substrate sets are
rewarded through a lower standard error and not penalized.

Two implementation notes bear on Chapter V. The fold change is computed as the
log2 of the ratio of means across conditions, which is not the same quantity as
the mean of the per-sample log2 ratios. A peptide carrying more than one phosphate is credited entirely to a single site whenever only one site is
localized on it, so a site can inherit the abundance of a peptide that is not
specific to it.

The significance convention matters too. The count of 17 of 64 scoreable kinases at adjusted p below 0.05 comes from a one-tailed test applied to the absolute score. The two-tailed figure is **12 of 64** and is the one used
in this thesis, with 17 of 64 given once for the one-tailed convention.

## 4.9 Predict-All Inference

Leave-one-out can only evaluate the kinase that was held out, at the sites
where it was held out. A comparison between two graphs needs every kinase's
rank at every site, so a second regime fits **one model per graph** and scores
the complete matrix.

Leakage can be handled in two tiers: a pair that is a known positive is scored
by a model trained with only that one edge masked, and every other pair by a
single global model trained on all known edges, there being nothing to leak
for a pair that was never a positive label. The Experiment 2 comparison runs
with the masking off. The quantity of interest is the shift of every kinase
between two graphs, not held-out accuracy, so every pair, known pairs
included, is scored by one global model per graph. Both arms are scored the
same way, so the masking choice cannot create a difference between them; it
does mean that the recovery of known pairs
reported for Experiment 2 is measured on training labels.
Held-out accuracy is measured separately by five-fold cross-validation over
the 1,407 known pairs whose site is measured and whose kinase is in the strict
set, split by pair with a fixed seed: each fold's pairs are removed from the
positive labels, the model is retrained with the same negatives and the 299
kinases are ranked at the fold's sites.

### 4.9.1 Chunking the Scoring

The feature matrix for all pairs is built, scored and discarded one chunk of
sites at a time, 500 sites per chunk by default. In Experiment 2 each graph
scores 299 kinases at 13,051 sites, 3,902,249 pairs, and the embedding-feature
model's 128 features would otherwise hold about 4 GB at once on a
machine with 15.9 GiB that also holds the graph, the embedding and the
training matrix. The loop iterates the chunk's site list and not a
dictionary, which is what preserves emission order.

Chunked and unchunked scoring were compared and found identical. A 150-site run of the pair-only model at a chunk size of 40, four chunks instead of one, reproduces the unchunked run **bit for bit** in both graphs: 44,850 rows each, scores exactly equal with a maximum absolute difference of zero, ranks equal on every row and the row order unchanged.
This is expected from the construction, since the feature builder is row-wise, and it was also checked directly.

Peak memory is measured by the process asking the operating system for its own
high-water mark and not by polling from outside, which misses a short run's
peak. Each pair-only run, two embeddings, two fits and the scoring of both
graphs, took 3.3 to 5.1 minutes and peaked at 2.03 GiB.

## 4.10 Experiment 2: The Tumor Shift

### 4.10.1 The Strict Set and the Kinase Detection Filter

The kinase detection filter asks whether a kinase is observed in the cohort
at all. A kinase passes
when it is in the coverage-filtered protein table or has at least one measured
phosphosite of its own after the coverage filter. Of the 435 candidate
kinases, 262 pass on protein, 206 on a phosphosite and 169 on both, so **299
pass**. RNA-seq is not used for the filter.

The filter labels the ranking and does not change the model. The classifier is
trained on all 435 candidates, so its training is identical whatever the filter says, and the 299 passing kinases are then ranked among themselves at each
site, 1 to 299, in the order the full scoring gives them. Excluding kinases
from training instead would change the negatives and therefore every score.
Only the 13,051 measured sites are ranked, since only they have a
co-phosphorylation context of their own. The 299 kinases at the 13,051
measured sites are the **strict set**, and every Experiment 2 result is
computed on it.

### 4.10.2 The Paired Per-Site Shift

For a kinase k at a site s, let r_H(k, s) and r_C(k, s) be its ranks among the
299 kinases at that site in the healthy and in the cancer graph. The shift at
the site is

$$d(k, s) = r_C(k, s) - r_H(k, s)$$

so a negative d means the kinase ranks better, and so gains predicted
relevance, in tumor. Each kinase is summarized over the 13,051 measured sites
by the **median of d**, which is the test statistic, by the mean of d and by
the **percentage of sites improved**, the share of sites with d below zero.

The shift is paired: each kinase is compared with itself at the same site, so
site-to-site differences in how easily a site is ranked cancel. An unpaired
comparison of the two rank distributions of a kinase, such as a difference of
median ranks or a Kolmogorov-Smirnov test, compares the kinase at different
sites in the two arms. Within one graph most kinases' rank under the
embedding-feature model is nearly constant across sites, so a
Kolmogorov-Smirnov statistic is near 1.0 for a shift of one rank, and an
unpaired test flags almost every kinase. The percentage of sites improved is
reported because it shows whether a median shift is a uniform move at every
site or a site-specific change.

For the running example, d(CDKL5, SQSTM1 S272) is the kinase's rank among the
299 at that one site in the cancer graph minus its rank there in the healthy
graph, a single number. The statistic that enters the candidate rule is the
median of that quantity over all 13,051 measured sites, so a kinase can be a
candidate on the strength of its behavior across sites while moving little at
any particular one, and the reverse.

### 4.10.3 The Null and the Candidate Rule

The null is the degree-preserving rewiring of Section 4.7.1 applied to the
tumor co-phosphorylation edges, both signs, with the healthy graph left
unchanged. Fifty rewirings are drawn with seeds 1 to 50, and each is put
through the whole pipeline, embedding, training, scoring and ranking, so that
every kinase has fifty null median shifts against one real one.

A kinase is a **candidate** when both conditions hold:

- its absolute real median shift exceeds the absolute median shift in every
  one of the 50 nulls, and
- a one-sided z test of its absolute real shift against the mean and standard
  deviation of its 50 absolute null shifts has a Holm-adjusted p below 0.05,
  the Holm correction taken across the kinases tested.

The **margin**, the absolute real shift minus the largest absolute null shift,
is reported as an effect size and selects nothing. It is an upper bound at the
count of nulls used, because a maximum over more draws can only rise, so every
margin is reported against fifty.

A kinase whose fifty null shifts are all equal has a standard deviation of
zero and no z; such a kinase is held out of the Holm family and cannot become
a candidate, even when its real shift exceeds the null. Holding it out is
accepted because a null with no spread gives no basis for a significance
statement, while the first condition alone would admit every kinase that beats
a constant, however slightly. The number held out is reported with each result.

**Figure 4.6.** The null-model shift test and the candidate rule, as run. Lines
1 to 3 are the real comparison and lines 4 to 7 repeat it against each of the
50 rewirings, so the whole pipeline is rerun per draw, not only the ranking.
Line 10 is the degenerate-null rule, line 13 is the conjunction of the two
conditions above, and the margin is reported beside the result without entering
the selection.

Kinases are stratified by their annotation as in Section 4.6.4: of the 299
ranked kinases, 108 are poor, 94 average and 97 rich, counted over their
distinct PhosphoSitePlus substrate sites in the graph.

### 4.10.4 The Seed Control

The seed control runs the same pipeline with the healthy graph in both arms,
embedded with seeds 42 and 7, and applies the same summaries. The spectral
solver is deterministic once the repair of Section 4.2.3 is applied, so the
expected result is a shift of zero for every kinase. A non-zero seed control
would mean that the embedding, and not the graph, moves the ranks.

### 4.10.5 Top-K Gain

The median shift describes a kinase's position over all sites. Top-K gain
describes the head of the ranking instead: for K of 5, 10 and 20 it is the
number of sites at which the kinase ranks within the top K in the cancer graph
minus the number at which it does so in the healthy graph. The same null rule is
applied to the absolute gain. Because a count of top-K positions changes when a
kinase crosses the cutoff by one rank, top-K gain is read alongside the median
shift and not in place of it.

### 4.10.6 The Catalytic Flag

Some kinases in the PhosphoSitePlus vocabulary have no catalytic protein kinase
domain, so each candidate kinase carries a catalytic flag from its reviewed
UniProt entry. A kinase is catalytic when the entry has Pfam domain PF00069 or
PF07714, or the keyword Kinase together with a domain annotation naming a
kinase domain, a PI3K/PI4K catalytic domain or a PIPK domain. The last two
cover ATM, ATR, MTOR, PRKDC, SMG1, the PI3Ks and PIP4K2A, whose catalytic
domains are of those types. Gene names are matched to UniProt by primary name,
then synonym, then the reference proteome's identifier mapping. By this rule
407 of the 435 candidates are catalytic and 28 are not. The flag is open to
question in a few cases: FAM20C is a secreted-pathway protein kinase that the
rule marks non-catalytic only because UniProt annotates no domain for it, ILK
passes through PF07714 although it is often described as a pseudokinase and CKB passes through a phosphagen kinase domain although it is a creatine kinase.
The flag labels results and removes nothing.

## 4.11 Experiment 2: Supporting Analyses

### 4.11.1 The RokaiXplorer Activity Check

RokaiXplorer (Yılmaz et al., 2024) is an interactive application for
phosphoproteomic analysis built on RoKAI, which infers kinase activity by
propagating site-level measurements over a functional network of substrate,
interaction and co-evolution evidence before scoring each kinase, so that a
kinase's estimate does not rest only on the sites annotated to it (Yılmaz et
al., 2021). It infers kinase activity from the phosphoproteomics alone,
independently of the graph.

Version 1.0.0 is run locally, as a Shiny application under R 4.6.2 on the same
workstation as every other result in this thesis. Its input is the CoPheeMap
phosphosite table on UniProt canonical positions (Section 3.3.3), with the 165
normal samples as controls and the 165 tumor samples as cases, phosphorylation
data only and UniProt human as the reference. The application takes the log2
of its input itself, so the values are written back as intensities. The
minimum number of substrates per kinase is set to 2 and, in a second run, to
1, with the analysis threshold and the table threshold set alike, and the
false discovery cutoff is 0.1. The run returns a signed activity, a z score and
an FDR per kinase. At a minimum of two substrates, 148 of the 162 scored
kinases are significant at FDR 0.1, so significance does not discriminate and
kinases are read by their z score.

A kinase's RokaiXplorer direction **agrees** with its tumor shift when it gains
predicted relevance in tumor and its activity is up, or loses relevance and its
activity is down. A kinase RokaiXplorer cannot score carries no evidence either
way.

### 4.11.2 Activity from Known and Motif-Predicted Substrates

A second, simpler activity estimate tests how much a kinase's inferred activity
depends on which substrates are attributed to it. Every measured site's log2
fold change, tumor mean minus normal mean, is standardized to a z score over
all measured sites, and a kinase's activity is the mean z of its substrates
times the square root of their number, the KSEA z score, with a two-sided
normal p value and Benjamini-Hochberg correction. Two substrate sets are
compared, each requiring at least two substrates:

- **curated substrates**: the kinase's PhosphoSitePlus substrate sites among the measured
  sites;
- **motif-predicted substrates**: the measured sites at which the kinase's Kinase Library percentile
  is at least 90.

A kinase whose curated-substrate and motif-predicted-substrate scores have
opposite signs changes direction
depending only on how its substrates are defined.

### 4.11.3 Kinase Expression

Each of the 299 ranked kinases is tested for differential expression between
tumor and normal in the coverage-filtered protein table and in the RNA-seq
table, by a Welch t test on the log2 values with missing values dropped and at
least six values per condition, with the log2 fold change taken as the tumor
mean minus the normal mean and Benjamini-Hochberg correction across every gene
in the table. A kinase's own measured phosphosites are taken from the
differential-site analysis of Section 4.11.4.

### 4.11.4 Differential Phosphosites

Each of the 13,051 measured sites is tested by a Welch t test on its log2
values, tumor against normal, with Benjamini-Hochberg correction across all
13,051. The log2 fold change is the tumor mean minus the normal mean. A site is
called differential when its adjusted p is below 0.05 and its absolute log2
fold change is at least 1. With about 155 samples per group most sites reach
significance, so the fold-change cutoff is what selects. A paired t test that
matches the normal and tumor columns by position (Section 3.3.2) is run on the
same sites as a check on the unpaired result.

## 4.12 Alternatives Tested and Not Adopted

Two changes to the Experiment 2 pipeline were built, tested and not adopted.
Chapter V reports what each produced.

### 4.12.1 Pathway Nodes

Pathway cliques give every member of a set an edge to every other, so a
protein annotated to many sets acquires a very high degree for a reason
unconnected to phosphorylation (Section 3.2.2). The alternative replaces each
clique by a pathway node joined to its members: 3,976 MSigDB pathway nodes
with 115,094 membership edges replace the 1,922,579 protein clique edges, and
399 PTMsigDB nodes with 3,625 membership edges replace the 20,001 site clique
edges, with the same size limits as the cliques, sets of 2 to 100 proteins or 2
to 50 sites. Everything else in the graph is unchanged. The embedding graph
grows to 36,759 nodes and shrinks to about 1.99 million edges, with the same 15
components. It was evaluated on 500 measured sites of the cancer graph, alone
and together with the motif feature.

### 4.12.2 Residual2Vec

Residual2Vec (Kojaku et al., 2021) debiases a graph embedding against a random
graph null, so that the embedding reflects the structure that the graph has in
excess of what its degree sequence implies. Its configuration-model variant is
the natural remedy for the hub bias that Experiment 1 found, and it was tested
in two forms.

The matrix factorization form factorizes a truncated residual matrix. On the
healthy graph, 32,384 nodes and 3,757,936 edges, that matrix has 528 million
nonzeros, about half of all entries, and the reference implementation stores it
as a sparse matrix that needs a single array of 3.93 GiB and runs out of memory
on a 16 GB machine. A matrix-free implementation was therefore written that
applies the same operator without storing it, with its block approximation and
its randomized singular value decomposition seeded. It reproduces the reference
matrix to a maximum relative error of 2.7e-15 on 3,000-node test graphs, and
fits the healthy graph in 143 to 191 seconds at a peak of 2.14 GiB.

The stochastic gradient form trains on random walks with configuration-model
negative sampling, at the package defaults of 5 walks of length 40 per node
and a window of 10, in 32 dimensions, in about 3.8 minutes per graph at a peak
of 2.17 GiB.

Both forms are stochastic, so each was put through the seed control of Section
4.10.4 before any comparison: a debiased embedding is useful here only if
rerunning it on the same graph leaves the ranks in place.

## 4.13 Metrics and Statistics

Experiment 1 ranking is reported as the median adjusted rank and as Hit@10 and
Hit@20, the fraction of trials whose adjusted rank is at most 10 or 20. These
are absolute cutoffs, not percentiles, and are not labeled "top-10%" or
"top-20%", which would wrongly imply a percentile. Experiment 2 recovery of
known pairs is reported as the median rank of the known kinase at its site
among the 299, and the number of known pairs ranked within the top 10 and the
top 20; site specificity is reported as the number of distinct kinases that
reach the top 10 at any site.

Paired comparisons between runs over the same trial set use the Wilcoxon signed
rank test with the rank-biserial correlation as the effect size, and every
p-value is reported with its effect size. Families of tests are corrected by
Holm where the question is which individual members are significant, and by
Benjamini-Hochberg where the question is the proportion of discoveries. The
Holm implementation was verified against an independent implementation on
random families.

Empirical p-values against N null draws would use the add-one form,

$$p = \frac{1 + \#\{\text{null} \geq \text{real}\}}{1 + N}$$

with the tie counted against the kinase. This has a floor of 1/(N+1), and under
Benjamini-Hochberg the k-th smallest p-value is adjusted to p times n over k,
so reaching a false discovery rate of q at the floor requires more than p times
n over q kinases to sit at the floor together. At N = 50 and n = 299 that is
59 kinases for q = 0.10. This limit follows from the number of draws and is not evidence, which is why
the candidate rule of Section 4.10.3 combines beating every null with a z test
and does not rest on an empirical p.

## 4.14 Summary

The pipeline is a logistic regression over pair features built from node
embeddings of a graph that has had the prediction target removed. Two
evaluation regimes serve two purposes, recovery of known biology by
leave-one-out in Experiment 1 and a complete rank matrix by predict-all in
Experiment 2. Chapter V depends on three implementation facts. The
spectral embedding placed the Laplacian null space as between a third and a
half of its dimensions until it was repaired, and the repair is what makes a
reproducible comparison between two graphs possible; on the Experiment 2
graphs it also drops eight informative vectors, equally in every model. The
negative sampler is a head slice over 55 of 420 kinases, whose global effect is
real and measured. A feature that depends only on the kinase gives every
site the same ranking: in Experiment 2 such a term carried 99.3% of the within-site score variance in a 500-site sample of the cancer graph, which is why the final model keeps only the
cosine, motif and motif-missing pair features.

Experiment 2 measures context as the paired per-site rank shift of each of 299
kinases between the healthy and the cancer graph, and selects a kinase only
when its shift beats all fifty degree-preserving nulls and passes a Holm
corrected z test against them, after a seed control that must be zero.
Pathway nodes and Residual2Vec were tested as alternatives and not adopted.
