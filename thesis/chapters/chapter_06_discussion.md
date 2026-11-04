# CHAPTER VI: DISCUSSION

> Draft 2026-11-03. Interprets Chapter V. Numbers are not restated with their
> full provenance here; each is carried by the section of Chapter V named in an
> HTML comment.

## 6.1 What the Controls Revealed

The central result of this thesis is negative and it is a result about method
rather than about biology. A pipeline that produced a statistically significant,
biologically plausible and internally consistent set of findings turned out to
be producing them for a reason unrelated to the hypothesis it was built to
test. Four controls established that, and it is worth stating what each one
removed, because the order in which they were applied is the order in which the
project's confidence collapsed.

<!-- source: Chapter V, sections 5.2 to 5.6 -->

**The seed control removed the node2vec results.** Refitting the same embedding
on the same graph under a different random seed moved the median adjusted rank
by more than switching from the generic graph to the liver graph did, 17 ranks
against 7, with a rank-biserial of 0.373 against 0.249. Six runs produced six
different most-predicted kinases, each dominating the large majority of trials.
Every node2vec comparison in the project's earlier reporting was a single seed,
so each of those comparisons was measuring an effect smaller than its own noise
floor. This is not a subtle failure and it was not caught for months, which is
the first lesson: a stochastic embedding needs a seed control reported beside
every comparison that uses it, not a sensitivity check deferred to the end.

**The degree-preserving null removed the spectral results.** Rewiring the liver
correlation edges while preserving every node's degree left 95.8 to 96.2 per
cent of trials at an identical rank, reproduced the generic-to-liver
improvement exactly, and reproduced 100 per cent of the one biologically
coherent cluster the project had found. The within-category metric adopted to
replace prediction performance behaves the same way: 184 of 415 kinases differ
from the null at a false discovery rate below 0.05, but 159 of those 184 have a
median shift of exactly zero ranks and none exceeds two, and across all kinases
the real shift and the null shift correlate at 0.9944. Significance without an
effect size is what that looks like, and the two were reported together
precisely so it would be visible.

**The popularity baseline removed the claim of utility.** Ranking kinases by
substrate count with no graph, no embedding and no classifier reaches a median
adjusted rank of 25.0 against the best model's 74.0, and a Hit@20 of 45.1 per
cent against 22.0. The baseline was built at parity, counting substrates over
the same training edges and ranking the same candidate set, after an earlier
version of it was found to hold a 2.11-fold information advantage. The models
retain an advantage in one place, the poor substrate-count category, with
rank-biserial between +0.48 and +0.81, and that is the part of the problem the
motivation in Chapter I actually cares about. It is a narrow result and it is
the honest version of what the pipeline contributes.

**The site-dependence check removed the interpretation.** With kinase identity
accounting for 99.97 per cent of the variance in within-site rank, and the
median kinase holding its rank to within about one position across 3,228 sites,
the spectral model on a context network is not making per-site predictions. It
is producing one ordering of kinases and applying it everywhere. The median
rank of 74 is a property of that ordering. A model of this shape can score well
on a ranking metric while answering a different question from the one posed,
and no amount of significance testing on the ranking metric would have revealed
that. It took a variance decomposition.

Two of these controls are standard practice in network representation learning
and two are less common. The lesson worth carrying is not that the controls
exist but that each one invalidated a result that had already been written up.
A control applied after the fact is a correction; applied beforehand it is a
design.

### 6.1.1 The One Positive Methodological Result

<!-- source: Chapter V, section 5.10 -->

The spectral embedding was not reproducible across seeds, and the reason was a
single line of indexing. The normalized Laplacian of a graph with C connected
components has a C-dimensional null space, and the implementation discarded one
eigenvector where it should discard C. On the earlier graphs, with 122
components, that shipped between a third and a half of the embedding as the
square root of the degree sequence at an R squared of 1.0000.

The repair has two halves and both are necessary. Requesting a buffer of
eigenvectors above the null space raises the median across-seed per-dimension
correlation from 0.0009 to 1.0000 but leaves only 21 of 32 dimensions
reproducible; discarding one vector per component as well brings it to 32 of
32. Verified end to end, the seed control that previously flagged 423 of 432
kinases now flags **0**, with every rank difference and every
Kolmogorov-Smirnov statistic exactly zero.

That is the one result in this thesis that is unambiguously a contribution. It
is also the reason the negative result in Part C can be stated at all: before
the repair, the comparison could not distinguish a real shift from a change of
starting vector.

## 6.2 Why Context Entered Through Degree

<!-- source: Chapter V, sections 5.6 and 5.6.3 -->

The failures of Section 6.1 have one mechanical cause, and tracing it is more
useful than cataloguing the failures separately.

A kinase's degree in the embedding graph is 95.5 per cent the number of MSigDB
pathway cliques it belongs to. Pathway membership is expanded into a clique, so
a kinase in a large annotated pathway acquires hundreds of edges for one
annotation. Degree is therefore an annotation-breadth statistic wearing the
costume of a network property.

The undiscarded Laplacian null space then puts that statistic directly into the
embedding, as the square root of degree, in a third to a half of the
dimensions. The classifier reads it through the K block of the feature vector,
which is constant for a given kinase across every site. And the resulting
ranking is degree-ordered at Spearman -0.9995.

Every finding in Part A follows from that chain. The degree-preserving null
reproduces the result because the null preserves degree exactly and degree is
all the ranking uses. Ranks are site-invariant because degree is a per-kinase
constant. The popularity baseline is competitive because substrate count and
pathway breadth are both measures of how well studied a kinase is, correlated
enough that one can stand in for the other. And the hub kinases that dominated
the top-one tables are simply the highest-degree nodes.

What context actually did is now clear. Adding roughly 1.7 million
co-phosphorylation edges changed the degree sequence, and changing the degree
sequence changed the ranking. The edges did their work through their count and
not through their endpoints, which is exactly what the degree-preserving null
was constructed to detect and did.

### 6.2.1 The Site Embeddings Collapse

A second measurement explains why this could not be fixed downstream. Under the
liver network, 91.6 per cent of site-embedding magnitude is common to all 3,228
sites, and 95 per cent of the Hadamard feature block is a per-kinase constant
that no weight vector can make site-dependent. Against the generic network the
same figures are 12.4 and 47 per cent. There is very little site-specific
signal in the representation for any classifier to use, whatever the feature
layout.

The cause is the correlation edges and their threshold. The spectral gap, which
is the eigenvalue separating the informative eigenvectors from the null space,
is 3.68e-03 for the liver network against 3.53e-02 for generic, an order of
magnitude smaller. Nearly two million edges thresholded at the pooled 80th
percentile of absolute correlation make the graph so densely and uniformly
connected that its low-frequency structure is nearly degenerate. A site's
embedding then says little more than that it is a site.

### 6.2.2 Why a Magnitude Threshold Is the Right Filter

<!-- source: Chapter V, section 5.6.3 -->

Four alternative thresholds were measured and they do not behave alike. A
false-discovery control removes only 13 per cent of edges, because 86.7 per
cent of an already-thresholded pool passes it, and barely moves the collapse.
Requiring a minimum number of shared channels works well on the collapse, 0.22,
but it discriminates against sites detected in few samples, which are
systematically the low-abundance ones, and at the strictest setting it strands
699 sites entirely. Taking the top quarter by absolute correlation moves the
collapse to 0.37 and more than doubles the spectral gap while retaining all
3,228 sites.

This is the most actionable recommendation the thesis produces, and it is
untested on held-out ranks. Only the embeddings were measured. Whether a
magnitude-thresholded graph predicts better is an open question and is listed
as such in Section 7.3.

### 6.2.3 The Clique Expansion Itself

The deeper issue sits one level further back. Expanding a pathway into a clique
encodes a set membership as pairwise evidence, so one annotation of a pathway
with n members becomes n choose 2 edges. With 90.6 per cent of the earlier
graph's edges and 95.5 per cent of kinase degree coming from that expansion,
the graph is mostly a re-encoding of pathway annotation. The size caps in
Chapter III limit the worst cases and do not change the character of the
representation. A construction that encoded pathway membership as a typed node
with one edge per member, or that weighted clique edges by the inverse of the
pathway size, would carry the same information without letting annotation
breadth dominate every degree-sensitive quantity. That was not tested here.

## 6.3 The Candidate and Its Caveats

<!-- source: Chapter V, Part D -->

The pipeline nominates one candidate worth an experiment, and the useful part of
this section is the measurement of how thin that nomination is.

SQSTM1 T269 and S272 are elevated in tumour. That much survives every
estimator: about +3.1 to +3.5 on a log2 scale from the per-sample mean, +2.7 to
+3.5 from RokaiXplorer's own computation, and +3.8 to +4.0 from a batch-aware
model at p below 1.2e-06. The value KSEA uses, +6.4 to +6.9, is inflated,
because the log of a ratio of means is dominated by the largest sample and one
acquisition batch supplies tumour values about fifty times any other channel in
the sheet. That batch's control channels are ordinary, at the 90th to 92nd
percentile of their own distributions, so the asymmetry is not a missingness or
a detection-floor artefact. Whether it is biological or technical cannot be
settled from the file, and a batch in which the tumour values sit **below**
their own controls, F22-F24, sits in the same dataset.

The attribution to a kinase is where the nomination thins out. Four kinases are
annotated to the pair and none of the four is detected anywhere in the liver
data, neither as a protein nor as a phosphosite. Three of the four have a
primary report of direct phosphorylation at this pair, each in a different
stimulus: CDK1 in mitosis, p38delta in amino acid signalling and under
proteasomal stress, and CDKL5 in antiviral autophagy. The fourth, MAPK12, has
no primary report isolating it and is carried by annotation alone. So the
dataset cannot say which kinase acts here and the literature says that at least
three of them can, in contexts none of which is liver cancer.

The agreement across three tests is also less than it appears. CDKL5's KSEA
score rests on three sites, two of which are this pair, and its RokaiXplorer
activity rests on the same three. Removing the pair drops CDKL5, MAPK12 and
MAPK13 below KSEA's three-substrate threshold entirely, so they stop being
scoreable rather than merely scoring lower. Two tests agreeing on one pair of
measurements is one observation counted twice. The same structure holds across
the rest of the shortlist and concentrates on a different protein: BAD S118
carries five of the seven kinases agreeing in all three tests and BAD S75
carries four, so six of the seven are linked through one substrate.

What the candidate is, stated precisely: a phosphosite pair that is reliably
elevated in this cohort, whose magnitude is uncertain within about two log2
units, which four kinases could plausibly produce and whose kinase cannot be
assigned from these data. That is a reasonable thing to hand a collaborator and
it is not a finding about liver cancer.

### 6.3.1 What the Literature Does and Does Not Support

<!-- source: thesis/references.md, sections on SQSTM1 -->

p62 abundance in hepatocellular carcinoma is established. Umemura et al. (2016)
show p62 is necessary and sufficient for tumour induction in mice and that high
p62 in non-tumour liver predicts faster recurrence after ablation, acting
through NRF2 and mTORC1. That makes the protein-level confound in Section 6.3
substantive rather than pro forma: a rise in phosphosite abundance tracking a
rise in p62 is the expected observation in this disease, and SQSTM1's absence
from the protein sheet means this dataset cannot separate the two.

No source connects T269/S272 phosphorylation to liver cancer. The site
literature is mitosis, amino acid sensing, proteasomal stress and antiviral
autophagy. Phosphorylation at the pair inhibits p62's autophagic receptor
activity (Zhang et al., 2022), which is a mechanism that could matter in a
disease where autophagy is dysregulated, but the inference from that to liver
cancer is unsupported by anything cited here. A claim that the pair matters in
hepatocellular carcinoma would be new, and the experiment in Section 7.3 is
designed to be the first step toward testing it rather than the evidence for
it.

## 6.4 Limitations

Six limitations constrain what any of the results above can mean. They are
ordered by how much they constrain.

**The cohort is a selection whose criteria are not recorded.** The liver
workbook is a processed subset of 18 tumour and 18 control samples drawn from
the 159-patient cohort of Gao et al. (2019), and the basis of that selection is
not recorded in the project. Staging, treatment history and the processing
applied between the published tables and this workbook are therefore unknown,
which bounds every biological interpretation here.

**There is no patient pairing.** The design is consistent with eighteen matched
pairs and the file does not record which control channel belongs to which
tumour channel. Every comparison in this thesis is therefore unpaired, which
costs power and, more importantly, means within-patient variation cannot be
separated from between-patient variation.

**No change is protein-corrected.** The protein expression sheet is 91.7 per
cent empty, two of its rows have six or more measurements in both groups, and
zero of the 659 shortlisted differential sites have usable protein data. Every
phosphosite change reported here, the candidate included, is uncorrected for
the abundance of its protein.

**The all-sites null count is five.** The Test 3 margins rest on five rewirings
at all sites and twenty at 150 sites. Five draws resolve an empirical p no
finer than 0.167, which cannot reach any conventional false discovery threshold
over 432 kinases. The margin rule is used instead, and because a maximum over
more draws can only rise, every candidate count reported is an upper bound.
Every run reported in this thesis was executed on one workstation, and the
cluster runs written for an earlier plan were incomplete and are excluded.

**The concatenated embedding could not be evaluated.** It was specified for
this phase and its seed control reproduces 429 of 432 kinases, so the design
cannot be assessed in either direction with the tools available. Averaging over
three seeds with Procrustes alignment did not fix it and did not identify the
remaining cause.

**Test 2 is not satisfiable as specified.** Requiring a candidate kinase to
appear in the protein expression sheet and survive its identification rule
leaves two kinases of 435. This is a property of a 444-row sheet rather than of
the filter, and the alternative reading, requiring the kinase to be
phospho-detected, keeps 108.

### 6.4.1 Known Defects Left in Place

Three implementation defects are documented and were not fixed, because fixing
them would break comparability with the frozen trial set every result is
computed over. The negative sampler is a head slice over 55 of 420 kinases
whose global effect was measured and found real but not explanatory. The
earlier correlation threshold applies a pooled percentile with no significance
control and no account of how many channels each correlation rests on. And the
previously truncated identifier map cost 1.5 per cent of candidate interaction
rows in every result produced before the rebuild. Each is reported with its
blast radius rather than with an assurance that it does not matter.

## 6.5 Threats to Validity

Three things would overturn conclusions in this thesis, and naming them is more
useful than defending against them.

If the degree-preserving null is too strong a control, the negative result in
Part A is too strong too. The null preserves the degree sequence exactly and
destroys the pairing, so it removes any effect carried by degree, including a
real biological effect that happens to act through how many partners a site
has. The defence is that the measured mechanism is not merely degree-correlated
but degree-determined at Spearman -0.9995, with the causal chain traced through
the embedding's null space, and that a result indistinguishable from a rewiring
at 96 per cent of trials is not a result whatever the null's philosophical
status. A weaker null preserving degree within node type would be a reasonable
check and was not run.

If the spectral repair changes the ranking as well as its reproducibility, Part
A's conclusions are about a defective embedding rather than about spectral
embeddings. This is likely true and is stated as such: only the embeddings were
measured after the repair, not held-out ranks. Part A should be read as an
evaluation of the pipeline as it existed, which is what it is labelled, and the
rerun that would settle it is Section 7.3's first item.

If the F46-F48 acquisition batch is a technical artefact, the candidate's
magnitude falls by about one log2 unit and the candidate survives; if that
batch is the only place the biology occurs, the candidate is a single-batch
observation and does not survive. Nothing in the file distinguishes these, and
the first validation step in Section 7.3 is designed to.

## 6.6 Summary

The hypothesis that tissue-specific co-phosphorylation improves kinase-substrate
prediction was tested and the apparent support for it did not survive its
controls. The mechanism is traced completely, from pathway clique expansion to
graph degree to the Laplacian null space to a degree-ordered, site-invariant
ranking. One methodological defect was found and repaired with verification,
one phosphosite pair is nominated for experimental follow-up with its
weaknesses quantified, and one independent analysis, the differential
phosphosites, stands free of the graph and the model altogether.

The most useful output of this work is not a prediction. It is a control suite
and a mechanism, and a demonstration that a context-aware network comparison
reported without a degree-preserving null and a seed control should not be
believed, including when the person reporting it is the author.

## References Cited in This Chapter

Gao, Q., Zhu, H., Dong, L., Shi, W., Chen, R., Song, Z., Huang, C., Li, J.,
Dong, X., Zhou, Y., Liu, Q., Ma, L., Wang, X., Zhou, J., Liu, Y., Boja, E.,
Robles, A. I., Ma, W., Wang, P., ... Fan, J. (2019). Integrated proteogenomic
characterization of HBV-related hepatocellular carcinoma. *Cell, 179*(2),
561-577.e22. https://doi.org/10.1016/j.cell.2019.08.052

Umemura, A., He, F., Taniguchi, K., Nakagawa, H., Yamachika, S., Font-Burgada,
J., Zhong, Z., Subramaniam, S., Raghunandan, S., Duran, A., Linares, J. F.,
Reina-Campos, M., Umemura, S., Valasek, M. A., Seki, E., Yamaguchi, K., Koike,
K., Itoh, Y., Diaz-Meco, M. T., ... Karin, M. (2016). p62, upregulated during
preneoplasia, induces hepatocellular carcinogenesis by maintaining survival of
stressed HCC-initiating cells. *Cancer Cell, 29*(6), 935-948.
https://doi.org/10.1016/j.ccell.2016.04.006

Zhang, C., Huang, C., Xia, H., Xu, H., Tang, Q., & Bi, F. (2022). Autophagic
sequestration of SQSTM1 disrupts the aggresome formation of ubiquitinated
proteins during proteasome inhibition. *Cell Death & Disease, 13*(7), 615.
https://doi.org/10.1038/s41419-022-05061-8
