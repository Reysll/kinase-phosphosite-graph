# CHAPTER VI: DISCUSSION

## 6.1 What the Controls Revealed

The central result of this thesis concerns method and not biology.
A pipeline that produced a statistically significant, biologically plausible
and internally consistent set of findings was found to produce them through node degree and not through the hypothesis it was built to test.
Four controls established that, and each identified a specific part of the
pipeline as the source, which is what Experiment 2 was built around.
They are taken in the order they were applied.

<!-- source: Chapter V, sections 5.2 to 5.6 -->

**The seed control removed the node2vec results.** Refitting the same embedding
on the same graph under a different random seed moved the median adjusted rank
by more than switching from the generic graph to the liver graph did, 17 ranks
against 7, with a rank-biserial of 0.373 against 0.249. Six runs produced five distinct most-predicted kinases, with ULK1 first in both seed-42 runs, each dominating the large majority of trials.
Each node2vec network comparison in Section 5.1 used a single seed,
so each of those comparisons was measuring an effect smaller than its own noise
floor. The first lesson is that a stochastic embedding needs a seed control reported beside
every comparison that uses it, not a sensitivity check deferred to the end.

**The degree-preserving null removed the spectral results.** Rewiring the liver
correlation edges while preserving every node's degree left 95.8 to 96.2% of trials at an identical rank, reproduced the generic-to-liver improvement exactly and reproduced 100% of the one biologically
coherent cluster of Section 5.3. The within-category metric adopted to
replace prediction performance behaves the same way: 184 of 415 kinases differ
from the null at a false discovery rate below 0.05, but 159 of those 184 have a
median shift of exactly zero ranks and none exceeds two, and across all kinases
the real shift and the null shift correlate at 0.9944. This is statistical significance without a meaningful effect size, and the
two were reported together to show it.

**The popularity baseline removed the claim of utility.** Ranking kinases by
substrate count with no graph, no embedding and no classifier reaches a median
adjusted rank of 25.0 against the best model's 74.0, and a Hit@20 of 45.1%
against 22.0. The baseline is built at parity, counting substrates over the
same training edges and ranking the same candidate set, which removes a
2.11-fold information advantage. The models retain an advantage in one place,
the poor substrate-count category, with rank-biserial between +0.48 and +0.81, which is the part of the problem that motivates Chapter I. This narrow result is what the pipeline contributes.

**The site-dependence check removed the interpretation.** With kinase identity
accounting for 99.97% of the variance in within-site rank, and the
median kinase holding its rank to within about one position across 3,228 sites,
the spectral model on a context network is not making per-site predictions. It
is producing one ordering of kinases and applying it everywhere. The median
rank of 74 is a property of that ordering. A model of this shape can score well
on a ranking metric while answering a different question from the one posed,
and significance testing on the ranking metric could not reveal that,
whereas a variance decomposition did.

Two of these controls are standard practice in network representation learning
and two are less common. Each control overturned a result that looked sound without it.
A control can correct a result after the fact or, applied beforehand, form
part of the design.

### 6.1.1 The One Positive Methodological Result

<!-- source: Chapter V, section 5.10 -->

The spectral embedding was not reproducible across seeds, and the reason was a
single line of indexing. The normalized Laplacian of a graph with C connected
components has a C-dimensional null space, and the implementation discarded one
eigenvector where it should discard C. On the Experiment 1 networks, with 122
components, that placed between a third and a half of the embedding as the
square root of the degree sequence at an R squared of 1.0000.

The repair has two halves and both are necessary. Requesting a buffer of
eigenvectors above the null space raises the median across-seed per-dimension
correlation from 0.0009 to 1.0000 but leaves only 21 of 32 dimensions
reproducible; discarding one vector per component as well brings it to 32 of
32. Verified end to end on a shared-node graph built from the Experiment 1 workbook, the seed control flagged 423 of the 430 kinases tested before the repair and **0** of 432 after, and on the Experiment 2 graphs it is zero for every model.

This repair is a methodological contribution of this thesis. It is also what makes the Experiment 2 comparison interpretable at all: before the
repair, that comparison could not distinguish a real shift from a change of
starting vector.

## 6.2 Why Context Entered Through Degree

<!-- source: Chapter V, section 5.6 -->

The failures of Section 6.1 have one mechanical cause, traced below.

A kinase's degree in the embedding graph is 95.5% the number of MSigDB
pathway cliques it belongs to. Pathway membership is expanded into a clique, so
a kinase in a large annotated pathway acquires hundreds of edges for one
annotation. Degree here therefore measures annotation breadth, although it appears to be a
network property.

The undiscarded Laplacian null space then puts that statistic directly into the
embedding, as the square root of degree, in a third to a half of the
dimensions. The classifier reads it through the K block of the feature vector,
which is constant for a given kinase across every site. The resulting ranking is degree-ordered at Spearman -0.9995.

Every Experiment 1 finding follows from that chain. The degree-preserving null
reproduces the result because the null preserves degree exactly and degree is
all the ranking uses. Ranks are site-invariant because degree is a per-kinase
constant. The popularity baseline is competitive because substrate count and
pathway breadth are both measures of how well studied a kinase is, correlated
enough that one can stand in for the other. The kinases most often ranked first are the highest-degree nodes.

The effect of context can now be stated. Adding roughly 1.7 million
co-phosphorylation edges changed the degree sequence, and changing the degree
sequence changed the ranking. The edges acted through their number and not through their endpoints, which
the degree-preserving null was constructed to detect and did detect.

### 6.2.1 The Site Embeddings Collapse

A second measurement explains why this could not be fixed downstream. Under the
liver network, 91.6% of site-embedding magnitude is common to all 3,228
sites, and 95% of the Hadamard feature block is a per-kinase constant
that no weight vector can make site-dependent. Against the generic network the
same figures are 12.4 and 47%. There is very little site-specific
signal in the representation for any classifier to use, whatever the feature
layout.

The cause is the correlation edges and their threshold. The spectral gap, which
is the eigenvalue separating the informative eigenvectors from the null space,
is 3.68e-03 for the liver network against 3.53e-02 for generic, an order of
magnitude smaller. Nearly two million edges thresholded at the pooled 80th
percentile of absolute correlation make the graph so densely and uniformly
connected that its low-frequency structure is nearly degenerate. A site's embedding then carries little site-specific information.

### 6.2.2 Why a Magnitude Threshold Is the Right Filter

<!-- source: Chapter V, section 5.6.1 -->

Four alternative thresholds were measured and they do not behave alike. A
false-discovery control removes only 13% of edges, because 86.7% of an already-thresholded pool passes it, and barely moves the collapse.
Requiring a minimum number of shared channels works well on the collapse, 0.22,
but it discriminates against sites detected in few samples, which are
systematically the low-abundance ones, and at the strictest setting it strands
699 sites entirely. Taking the top quarter by absolute correlation moves the
collapse to 0.37 and more than doubles the spectral gap while retaining all
3,228 sites.

This is the most directly applicable recommendation in this thesis, and it is
untested on held-out ranks. Only the embeddings were measured. Whether a
magnitude-thresholded graph predicts better is an open question and is listed
as such in Section 7.4.

### 6.2.3 The Clique Expansion Itself

A further cause lies in the graph construction. Expanding a pathway into a clique
encodes a set membership as pairwise evidence, so one annotation of a pathway
with n members becomes n choose 2 edges. With 90.6% of the Generic
network's edges and 95.5% of kinase degree coming from that expansion,
the graph is mostly a re-encoding of pathway annotation. The size caps in
Chapter III limit the worst cases and do not change the character of the
representation. Encoding pathway membership as a typed node with one edge per member was tested in Experiment 2 and made the rankings less site-specific, with the same phosphoinositide 3-kinase and MAP kinase hubs at the head of every focus site (Section 5.23 and Appendix H.3). Weighting clique edges by the inverse of the pathway size remains untested.

## 6.3 From a Fixed Ordering to Site-Specific Rankings

The Experiment 1 mechanism has two halves, and Experiment 2 shows that
repairing the first is not enough. With the null space discarded and both
graphs on one node set, the embedding-feature model still ranked the same five
kinases at the head of every focus site and let only 27 of 299 kinases reach a
top 10 anywhere. The reason is in the features and not in the embedding. A
feature that depends only on the kinase adds the same amount to that kinase at
every site, and in the motif-augmented model such a term carried 99.3% of the score variance across kinases at a site in a 500-site sample of the cancer graph. A classifier given a kinase's own
embedding learns a base rate for each kinase, and a base rate is a ranking
that does not depend on the site.

Removing the per-kinase and per-site terms changes what the model can say.
With only the cosine of the kinase and site embeddings, the motif percentile
and the motif-missing flag, the score of a kinase at a site depends on the
pair, so the ranking can differ from site to site, and it does: 261 of 299
kinases reach a top 10 somewhere and no kinase moves uniformly between the two
graphs. Known pairs are recovered better as well, at a median rank of 25
against 63, so site specificity did not reduce the recovery of known pairs. The motif term supplies what the network cannot, which kinases could
phosphorylate a given sequence, and the cosine supplies what the motif cannot,
which kinases sit near the site in this tissue's network.

The same change explains why the candidate lists of the three models barely
overlap. Under the ablations a kinase's median shift between the two graphs is
mostly the difference between two fitted base rates, and the base rate of a
kinase moves with the whole fitted model; the nulls, refitted in the same way,
move as much, which is why the motif-augmented model's null maxima reach a
median of 111 ranks. The pair-only model's shifts are smaller, at a median of
3 ranks, and so are its nulls, at 12, because what remains is the
site-dependent part. A kinase-level candidate list is therefore a property of
the design that produced it as well as of the graphs, and the list from a
model whose ranking is a fixed ordering describes how that ordering moved and
not how the kinase's role at its sites changed.

One consequence follows for the pair-only model. The motif percentile and the
motif-missing flag are identical in the healthy and the cancer graph, since
they depend on sequence alone, so every difference between the two graphs'
rankings enters through the cosine term and through the two separately fitted
weights. The cosine weight is 0.35 in the healthy model and 0.32 in the cancer
model, against 0.67 for the motif in both. The tumor shift is therefore a
change in which kinases are near a site in the network, weighed against a
motif term that does not change, and the null applies the same refitting, so
a shift that beats every null is not explained by refitting alone.

## 6.4 What the Candidates Are

The 23 candidates are kinases whose position among 299 shifts between the
healthy and the cancer graph by more than any of fifty degree-preserving
rewirings of the tumor edges produces, and by a Holm-corrected margin. Three
properties bound what they mean.

**They are small effects.** The margins over the strongest null are 1 to 5
ranks and the largest median shift is 17 ranks. A candidate improves at 34 to
60% of sites, so it is a consistent tendency over thousands of sites and not a
large change at a few. A margin is an upper bound at fifty draws, and the eight
candidates with a margin of one rank would be lost to a single further null one
rank larger.

**They are not the kinases with the largest shifts.** Most kinases move less
between the two real graphs than between the healthy graph and a rewiring:
the median absolute median shift is 3 ranks against a median null maximum of
12. A candidate is a kinase whose real shift is unusual against its own nulls,
and the nulls for a kinase with a wide null spread can exceed a large real
shift. The selection is therefore conservative in the direction that matters,
toward shifts that the degree sequence cannot reproduce.

**They are not drawn from the well-annotated kinases.** Candidates come from
all three strata, at 7.4% of poor, 10.6% of average and 5.2% of rich kinases,
and four of the top seven by margin are poorly annotated. A model that ranked
by annotation would not produce that.

The supporting evidence is weak at the kinase level and stronger at the site
level. RokaiXplorer scores only 6 to 12 of the 23 and agrees in direction with
2 to 5 of them, no better than an even split, and almost all candidates are
differentially expressed in a cohort where almost all kinases are. That is
the expected outcome when two methods measure different quantities, activity
from substrate abundance against position in a network, and it means the
kinase list is a set of network observations and not of activity calls. At the
site level the model recovers known pairs at the focus sites, ranking CDK2 and
CDK1 first and second at NPM1 S70 and CSNK2A1 second at MCM2 S139, and the one
case where all lines of evidence meet is CDKL5 at SQSTM1 S272.

### 6.4.1 CDKL5, SQSTM1 and What the Literature Supports

At SQSTM1 S272 the pair-only model ranks CDKL5 third of 299 in tumor and fifth
in normal, the site rises 1.58 log2 units in tumor, RokaiXplorer gives CDKL5
the highest activity of any kinase and CDKL5 is a candidate that gains
predicted relevance in tumor. Three of those four agree independently, and the
embedding-feature model, which ranked CDKL5 at 222 at the site and as a kinase
that loses relevance in tumor, did not. The fourth is weaker than it looks, in
two ways. The RokaiXplorer score rests on five substrate sites of which S272
and T269 are two, so the site's rise and the activity call share data. More
than that, the site's rise is largely accounted for by the protein that carries
it: SQSTM1 protein rises 1.16 log2 units in this cohort at an adjusted p of
2.2e-22, so the site's 1.58 sits within 0.42 of it, and by the rule applied to
the candidate pairs of Section 5.25 the change is protein-explained. The
RokaiXplorer activity is computed from the same uncorrected site values and
inherits the same limitation. What the network contributes independently is the
site-level rank, which uses no abundance at all, and the motif percentile
behind it, 91.4 at S272 against 73.6 at T269, where CDKL5 ranks 68.

p62 abundance in hepatocellular carcinoma is established. Umemura et al. (2016)
show p62 is necessary and sufficient for tumor induction in mice and that high
p62 in non-tumor liver predicts faster recurrence after ablation, acting
through NRF2 and mTORC1, and Taniguchi et al. (2016) review the same protein's
dual role in protecting against oxidative stress while promoting liver cancer.
That makes the protein-level confound substantive rather than pro forma: a rise
in phosphosite abundance tracking a rise in p62 is the expected observation in
this disease, and at this site it is what the measurements show. No site change
in this thesis is expressed relative to its protein, and Section 5.25 reports
how far that reaches: of the 278 candidate pairs with a measured protein, 192
move within 1 log2 unit of their protein's own change.

Three of the four kinases annotated to the pair have published support and the fourth was not found to. Linares et al. (2011) report that CDK1
phosphorylates p62 at T269 and S272. Linares et al. (2015) place p38delta, the product of MAPK13, in a MEK3/6 cascade that phosphorylates p62 and links it to mTORC1 signaling, and Zhang et al. (2018) report the same kinase
acting on SQSTM1 under proteasomal stress instead. Thinwa et al. (2024) report
that CDKL5 binds p62 directly and phosphorylates it at T269/S272, in antiviral
autophagy in neurons. For MAPK12 no primary report isolating it as a direct
kinase at these sites was found, and it is not among the kinases detected in
the cohort.

No source connects T269/S272 phosphorylation to liver cancer. The site
literature is mitosis, amino acid sensing, proteasomal stress and antiviral
autophagy, and none of those settings is liver or cancer. Phosphorylation at
the pair inhibits p62's autophagic receptor activity (Zhang et al., 2022),
which is a mechanism that could matter in a disease where autophagy is
dysregulated, but the inference from that to liver cancer is unsupported by
anything cited here. A claim that CDKL5 acts at S272 in hepatocellular
carcinoma would be new, and the experiment in Section 7.4.4 is designed to be
the first step toward testing it and not the evidence for it.

## 6.5 Limitations

Seven limitations constrain what the Experiment 2 results can mean. They are
ordered by how much they constrain.

**The effects are small.** The candidate margins are 1 to 5 ranks over the
strongest of fifty nulls, and they are upper bounds at that count. More nulls
can only remove candidates, and the eight at a margin of one rank are the most
exposed.

**Held-out accuracy is measured by pair, not by site or kinase.** The
predict-all regime scores every pair with a model trained on all known pairs,
so the median rank of 25 for known pairs is recovery. Five-fold
cross-validation by pair gives the same held-out median, 24 in the healthy
graph and 25 in the cancer graph (Section 5.12.1), so the recovery figures are
not inflated by memorization. The folds hide single pairs, however, while the
other known kinases of the same site and the other substrates of the same
kinase stay in training, and the 23 held-out pairs of poorly annotated kinases
rank at a median of 102 and 69, far below the pairs of rich kinases.

**One embedding carries every result.** Residual2Vec, the natural second
embedding, could not be used because its seed control was far from zero, so
no second embedding confirms the spectral list. The spectral solver itself returns only seven of the fifteen null vectors of the Experiment 2 graphs, so
the repair drops eight informative low-frequency vectors as well. All three
models share that embedding, so the limitation does not bear on the
comparison between them, but it does bear on what the network contributes.

**The motif feature covers only part of the kinome.** 56 of the 299 ranked
kinases have no Kinase Library matrix and 37.8% of ranked pairs have no
percentile. The missing flag carries a negative weight, so a kinase without a
matrix is demoted at every site whatever its network position. That is
appropriate for the many metabolic and non-catalytic entries among them and
unfair to the protein kinases the library does not cover.

**No change is protein-corrected.** The CoPheeMap protein table covers 11,175
genes with 19% of cells missing, so a correction is possible, but no site
change reported here was expressed relative to its protein's abundance.

**The sample correspondence is not documented.** The 165 normal and 165 tumor
samples can be matched by the numbering of their labels, and a test using that
match gives nearly the same differential set as the unpaired test, 1,850 against
1,854 sites. The files do not state that the matched samples come from one
patient, and the correlations, computed within one condition, do not use the
match.

**The data come from one study.** Experiment 1 uses a workbook of 18 tumor and
18 adjacent non-tumor samples provided by Dr. Marzieh Ayati, who identified it as
a subset of Gao et al. (2019). Experiment 2 uses the CoPheeMap release, whose
record attributes it to the same study. No result here is replicated in a second
cohort.

### 6.5.1 Known Defects Left in Place

Three implementation defects are documented and were not fixed. The negative
sampler is a head slice over a fixed candidate order, whose global effect was
measured in Experiment 1 and found real but not explanatory; Experiment 2 uses
the same sampler for all three models, so their comparison is not affected by
it. The correlation threshold applies a percentile with no significance control. The truncated identifier map cost 1.5% of candidate interaction
rows in every Experiment 1 result. The extent of each is reported.

## 6.6 Threats to Validity

Three conditions would overturn conclusions in this thesis.

If the degree-preserving null is too strong a control, the conclusions drawn
from it are too strong too. The null preserves the degree sequence exactly and
destroys the pairing, so it removes any effect carried by degree, including a
real biological effect that happens to act through how many partners a site
has. For Experiment 1 the defense is that the measured mechanism is not merely
degree-correlated but degree-determined at Spearman -0.9995, with the causal
chain traced through the embedding's null space. For Experiment 2 the same
property makes the candidate list conservative: a kinase whose tumor shift is
real but carried by degree is not selected. A weaker null preserving degree
within node type would be a reasonable check and was not run.

If the spectral repair changes the ranking as well as its reproducibility, the
Experiment 1 conclusions are about a defective embedding and not about spectral
embeddings. This is likely true and is stated as such: Experiment 1 should be
read as an evaluation of the unrepaired pipeline, and the rerun that would
settle it is the first item of Section 7.4.

If the selection of a kinase depends on details of the design that are not
biological, the candidate list does not describe the tumor. Section 5.14 shows
that this is a real risk, since three feature designs gave lists of 60, 5 and
23 kinases with almost no overlap. The defense of the pair-only list is that
it is the only one of the three whose rankings vary by site, whose seed control is zero and whose shifts are not a uniform move of a fixed ordering,
but a second embedding or a second cohort is what would settle it.

## 6.7 Summary

The hypothesis that tissue-specific co-phosphorylation improves
kinase-substrate prediction was tested under controls twice. In Experiment 1
the apparent support is explained by node degree, and the mechanism is traced
in full, from pathway clique expansion to graph degree to the Laplacian null
space to a degree-ordered, site-invariant ranking. In Experiment 2 both ends of
that chain were acted on: the embedding was repaired, the two graphs share one node set and a decomposition of the classifier's score located the last part
of the problem in features that depend only on the kinase. Without them the
rankings become site-specific, known pairs are recovered better and a small set of kinases shifts between the healthy and the cancer graph by more than
fifty degree-preserving rewirings, by margins of a few ranks.

The work has three outputs. The first is a control suite that any
context-aware network comparison can be run through, including the within-site
variance decomposition that exposes a fixed ordering. The second is a set of 23
candidate kinases and a site-level case, CDKL5 at SQSTM1 S272, with their
weaknesses quantified. The third is 1,854 differential phosphosites computed
from the measurements alone, independent of the graph and the model.
