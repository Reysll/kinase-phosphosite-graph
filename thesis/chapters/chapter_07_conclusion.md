# CHAPTER VII: CONCLUSION AND FUTURE WORK

## 7.1 Conclusions Against the Research Questions

**RQ1. Does adding liver co-phosphorylation change which kinases are predicted
for a phosphosite?** Yes. On the four Experiment 1 networks the trial-level
median adjusted rank improves from 79 to 74 under the spectral embedding across
all three context networks. In Experiment 2, where the healthy and the cancer
graph share one node set and differ only in their co-phosphorylation edges, a
kinase's rank at a site changes by a median of 12 ranks between the two graphs
under the pair-only model, while the seed control, which embeds the same graph
twice, leaves every kinase's median shift at zero and moves ranks at one site
of 13,051.

**RQ2. Does any such change survive the controls?** In Experiment 1 it does
not, and establishing that is the principal finding of that experiment. The
degree-preserving null reproduces 95.8 to 96.2% of trial ranks exactly and
100% of the one biologically coherent cluster, the popularity baseline beats every model and kinase identity explains 99.97% of rank variance. The
mechanism is identified rather than inferred: graph degree is 95.5% pathway
clique membership, the undiscarded Laplacian null space places the square root
of degree as a third to a half of the spectral embedding, and the resulting
ranking is degree-ordered at Spearman -0.9995.

In Experiment 2 the answer is yes for a minority of kinases. With the
embedding repaired, one shared node set and features that carry no per-kinase
constant, 23 of the 299 kinases detected in the cohort shift between the
healthy and the cancer graph by more than every one of fifty degree-preserving
rewirings and pass a Holm-corrected z test. The margins are 1 to 5 ranks, and
most kinases move less between the two real graphs than between the healthy
graph and a rewiring. The list also depends on the feature design: models that
kept the kinase embedding as a feature gave 60 and 5 candidates, with almost no
overlap, because their rankings were a fixed ordering of kinases.

**RQ3. Can the pipeline nominate validation candidates a collaborator can
test?** Yes, at two levels and with their weaknesses measured. At the kinase
level the pipeline nominates 23 candidates with small, consistent tumor shifts,
from all three annotation strata. At the site level it gives rankings that recover known pairs at
the sites the research group follows, CDK2 and CDK1 first and second at NPM1
S70 and CSNK2A1 second at MCM2 S139, and one case where the network, an
independent activity estimate and the site's own change agree: CDKL5 at SQSTM1
S272, ranked third of 299 in tumor, with the highest RokaiXplorer activity of
any kinase and the site up 1.58 log2 units. Separately, 1,854 differential
phosphosites, computed from the measurements alone and almost unchanged by matching columns,
are the deliverable least dependent on any modeling choice.

### 7.1.1 What Was Contributed

This work makes four contributions.

A two-graph construction on one shared node set at cohort scale: 32,523 nodes
from 330 samples, correlations over 85,157,775 site pairs computed block-wise,
a 98th percentile rule chosen from a comparison of eight, sites placed on
UniProt canonical positions by their windows, all 14,596 known kinase-substrate
labels retained and a referential-integrity audit at zero on all four
conditions.

A diagnosis and repair of the spectral embedding's null-space defect, with
per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32
dimensions reproducible, a seed control of zero on every Experiment 2 model and an identified remaining limitation, the solver's return of seven of fifteen
null vectors on the Experiment 2 graphs.

A validation framework of a degree-preserving null, a seed control, a
parity-corrected annotation-count baseline and a site-dependence
decomposition, with the mechanism it traced in Experiment 1 and, in
Experiment 2, a within-site decomposition of the classifier's score that
exposed a fixed ordering and led to a pair-only model whose rankings are site
specific.

Candidate kinases and a site-level case with their weaknesses quantified, and a
graph-independent set of 1,854 differential phosphosites.

### 7.1.2 Claims the Controls Do Not Support

Eight conclusions that the Experiment 1 rankings and analyses might appear to
support do not survive the controls of Chapter V: a network difference read
from single-seed node2vec comparisons, the dominance of a few kinases at the
top rank as a property of the method and not of one seed, the necroptosis
cluster as a liver-specific result, the statement that the spectral embedding
halves the median rank as a per-kinase effect, the KSEA figure of 17 of 64
significant kinases under a one-tailed convention applied to absolute scores,
the attribution of a runtime difference to a batching parameter, the claim
that the correlation threshold preferentially admits low-sample pairs and TTK
as a kinase whose shift the null failed to reproduce.

Two general statements about spectral embedding that might be expected to
apply also fail on these data: that the
normalized Laplacian penalizes high-degree nodes by construction, which holds
for the non-trivial eigenvectors and not for the null space, and that spectral
embeddings do not share node2vec's hub bias, which is inverted on these data.
Two conclusions that the Experiment 2 results might appear to support also
do not survive its controls: that the candidate lists of
the embedding-feature or motif-augmented models describe tumor-specific
kinases, since their rankings are a fixed ordering, and that Residual2Vec
replicates the spectral result, since its seed control is not zero.

## 7.2 Methodological Recommendations

Six recommendations follow directly from measurements in this thesis and not
from preference. They are ordered by how much evidence supports them.

**Discard the entire Laplacian null space, not one eigenvector.** Requesting
one eigenvector more than the dimensions wanted and dropping one is correct
only on a connected graph, and biological graphs are frequently not connected.
The cost of the repair is one count of connected components and a slightly
larger eigensolver request, and it is the difference between an embedding that
is reproducible across seeds and one that is not. Check, as well, that the
solver returns as many zero eigenvalues as there are components.

**Report a degree baseline beside every result.** Node degree, with no
embedding and no model, predicted the Experiment 1 ranking at Spearman -0.9995.
A degree baseline is cheaper to compute than any model in this thesis and
would have detected the problem in the first comparison.

**Decompose the score within a site before reading a ranking.** A feature that
depends only on the kinase gives every site the same ranking, and in
Experiment 2 such a term carried 99.3% of the within-site score variance in a 500-site sample of the cancer graph while
the model's recovery of known pairs looked reasonable. Splitting the logit
into its kinase-only and pair parts takes minutes and shows at once whether a
per-site ranking is per-site.

**Report a seed control beside every comparison that uses a stochastic
embedding.** Scoring the same graph twice under two seeds is one extra run, and
on these data it exceeded the effect being reported for node2vec and for
Residual2Vec.

**Threshold correlation edges by magnitude and not by sample count or false
discovery rate.** Measured on the Experiment 1 site-embedding collapse, taking
the top quarter by absolute correlation moves the common-magnitude share from
0.89 to 0.37 and more than doubles the spectral gap while retaining all 3,228
sites, where a sample-count floor strands up to 699 sites and a false
discovery control removes only 13% of edges. This recommendation is measured
on the embeddings and is untested on held-out ranks.

**Do not expand pathway membership into unweighted cliques without checking
what it does to degree.** One annotation of an n-member pathway becomes n
choose 2 edges, which made 90.6% of the Generic network's edges and 95.5% of
kinase degree a re-encoding of pathway annotation. Replacing the cliques by
pathway nodes was tested in Experiment 2 and made rankings less site-specific,
so the remedy is not obvious; weighting clique edges by the inverse of the
pathway size remains untested.

## 7.3 Future Work

### 7.3.1 Rerun the Experiment 1 Comparison on a Repaired Pipeline

Every Experiment 1 result was produced by the unrepaired spectral embedding
and by features that carry a per-kinase constant, so Experiment 1 evaluates the unrepaired pipeline and not the method as such. Rerunning the
four-network leave-one-out comparison with the null space discarded and the
pair-only features would establish whether the context effect, the popularity
baseline's advantage and the site invariance are properties of those defects
or of the approach. Measured runtimes put a spectral leave-one-out run at
about 62 minutes, so the full set is under a day of compute.

### 7.3.2 Site-Level and Kinase-Level Held-Out Evaluation

Five-fold cross-validation by pair shows that the pair-only model's held-out
accuracy equals its training recovery (Section 5.12.1). Folds that hide every
known kinase of a site, or every known substrate of a kinase, would test the
harder cases: a site with no annotation at all, which is most measured sites,
and a kinase with none, which is where the model is meant to help. The
stratum results suggest the second case is the weaker one.

### 7.3.3 A Stable, Site-Specific Debiased Embedding

The spectral list is supported by one embedding only. Residual2Vec was the
natural second embedding and failed its seed control in both forms. A
seed-averaged stochastic Residual2Vec, or its matrix factorization with blocks
fixed across the two graphs, could give a debiased embedding stable enough to
compare, and would test whether the 23 candidates survive a change of
embedding. The spectral solver's return of seven of fifteen null vectors on the
Experiment 2 graphs should be resolved at the same time, by requesting more
vectors or by a shift-and-invert solve, so that the eight informative vectors
it drops are kept.

### 7.3.4 Experimental Validation of the Top Pairs

The site-level predictions are the most directly testable output. For CDKL5 at
SQSTM1 S272, a commercially available phospho-specific antibody against
T269/S272 makes the first step cheap: immunoblot matched tumor and normal tissue for the phosphosite beside
total p62 and a loading control, which answers whether the site rises faster
than the protein. If it does, knock down CDKL5 in a liver line, such as HepG2
or Huh7, with phospho-S272 as the readout, beside knockdown of CDK1 and MAPK13,
the other annotated kinases detected in the cohort, since the literature
supports all three in different settings. The same design applies to CDK2 and
CDK1 at NPM1 S70 and to CSNK2A1 at MCM2 S139.

### 7.3.5 Protein-Corrected Differential Sites and the Sample Correspondence

The CoPheeMap protein table makes a protein-corrected differential analysis
possible, expressing each site's change relative to its protein's abundance,
and that is the single improvement that would most strengthen the differential
deliverable. The correspondence between normal and tumor columns, read from the sample
labels, should be confirmed with the data provider before any paired analysis is reported as
such.

## 7.4 Closing

The work set out to show that tissue-specific co-phosphorylation improves
context-aware kinase-substrate prediction. In Experiment 1 it did not, and the
reason is known in full: the graph encoded pathway annotation breadth as
degree, a defective spectral embedding promoted degree to a third of its
dimensions, and the model ranked kinases by how well studied they are. In
Experiment 2 each link of that chain was addressed, the embedding repaired, the
two graphs built on one node set and the per-kinase constant removed from the
features, and what remains is a site-specific ranking that recovers known
biology and a small, measured tumor shift for 23 kinases.

The project delivers a repaired embedding with its verification, two graphs on
one shared node set so that the comparison between them is clean, a validation
framework that caught a fixed ordering twice, a pair-only model whose rankings
vary by site, a short list of candidate kinases with one site-level case where
independent evidence agrees and a differential phosphosite set that depends on
no model at all.
