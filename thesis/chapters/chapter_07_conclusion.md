# CHAPTER VII: CONCLUSION AND FUTURE WORK

## 7.1 Conclusions Against the Research Questions

Each question of Section 1.4 is answered here in one place, in the order the
questions were asked. Each answer gives the answer first, then the evidence
with its measurements, then the caveat that limits it. Table 1.1 maps every
answer back to the method, the experiment and the result section it rests on.

### 7.1.1 RQ1: Does Adding Co-Phosphorylation Change the Predictions?

**Answer.** Yes, and the size of the change depends on which comparison is
made.

**Evidence.** Between the Experiment 2 healthy and cancer graphs, which share
one node set and differ only in their co-phosphorylation edges, a kinase's rank
at a site changes by a median of 12 ranks with a 90th percentile of 57, while
the seed control that embeds the same graph twice leaves every kinase's median
shift at zero and moves ranks at one site of 13,051. Summarized per kinase the
change is smaller, a median absolute median shift of 3 ranks over the 13,051
measured sites. In Experiment 1 the same question returned a larger apparent
change, a median adjusted rank improving from 188.0 to 165.0 under node2vec and
from 79.0 to 74.0 under the spectral embedding.

The Experiment 1 figure is a real change in ranks and is reported as one. What
it is not is a measurement of the effect of context. Section 7.1.2 shows that
the change there is carried by node degree rather than by which sites the added
edges connect, and the four Experiment 1 networks do not share a node set, so
the comparison varies coverage and context together and cannot separate them.
Experiment 2 exists to measure the quantity RQ1 asks about with those two
confounds removed.

**Caveat.** The measured change is a change in a ranking and not a measured
change in biology. Two graphs built from different samples of the same tissue
will differ in their rankings for any reason that changes the graph, which is
what RQ2 exists to test.

### 7.1.2 RQ2: Does the Change Survive the Controls?

**Answer.** In Experiment 1, no, and establishing that is its principal result.
In Experiment 2, yes for a minority of kinases.

**Evidence, Experiment 1.** The degree-preserving rewiring left 95.8 to 96.2%
of trial ranks identical and reproduced 100% of the one biologically coherent
cluster. The seed control moved the median adjusted rank by more than the
context effect did, a rank-biserial of 0.373 against 0.249. The annotation-count
baseline, built at parity, reached a median adjusted rank of 25.0 against the
best model's 74.0 and a Hit@20 of 45.1% against 22.0%. Kinase identity
accounted for 99.97% of the variance in within-site rank over 3,228 sites. The
mechanism is identified and not inferred: the ranking is degree-ordered at
Spearman -0.9995, 95.5% of a candidate kinase's degree is pathway
co-membership and the undiscarded Laplacian null space placed the square root
of degree as a third to a half of the embedding at an R squared of 1.0000.

**Evidence, Experiment 2.** With the embedding repaired, one shared node set
and features carrying no per-kinase constant, the seed control is zero for all
299 kinases under all three models, 261 of 299 kinases reach a top 10 somewhere
and no kinase moves uniformly between the two graphs. Against fifty
degree-preserving rewirings, 32 of 299 kinases beat every null and 23 also pass
a Holm-corrected z test.

One control does not change its verdict. The annotation-count baseline still
wins overall in Experiment 2, at a median held-out rank of 13.0 against the
pair-only model's 25.0 in the cancer graph, a paired advantage of 8 ranks at a
rank-biserial of -0.249. The result reverses within the two less annotated
strata, where the model is ahead by 179 ranks for poorly annotated kinases and
81 for average ones, and the baseline's ordering is the same at every site, so
its top 10 is one fixed set of ten kinases everywhere. A ranking that wins on
median rank while naming the same ten kinases at all 13,051 sites is not
answering the per-site question, which is the distinction Section 5.11
measures and the reason the baseline's win is reported rather than explained
away.

**Caveat.** The 23 margins are 1 to 5 ranks and are measured at fifty draws, so
the beat-every-null condition can only lose candidates as draws increase. The
list also depends on the feature design: the three designs gave 60, 5 and 23
candidates with almost no overlap, and the defense of the pair-only list is
that it is the only one whose rankings vary by site and whose seed control is
zero.

### 7.1.3 RQ3: Can the Pipeline Nominate Testable Candidates?

**Answer.** Yes, at three levels, with the strength of each nomination measured
rather than asserted, and with the substrate half of the question answered by
an analysis that uses no graph and no model.

**Evidence.** At the kinase level the pipeline nominates 23 candidates drawn
from all three annotation strata, 8 of 108 poor, 10 of 94 average and 5 of 97
rich, each with its median shift, its share of sites improved, its null
maximum, its margin and its Holm-adjusted p reported in Table 5.8. At the site
level the rankings recover known pairs: held out by five-fold cross-validation,
342 of the 1,407 known pairs (24.3%) rank in the top 10 of the cancer graph at
a median rank of 25 of 299, and at the eight focus sites CDK2 and CDK1 rank
first and second at NPM1 S70 and CSNK2A1 second at MCM2 S139. At the pair level
the screen of Section 5.24 nominates 102 kinase and site pairs that are not
known associations, carry a Kinase Library percentile of at least 90, rank 10
or better in the graph that matches their direction, belong to a kinase whose
shift is specific to the direction of the site and, where their protein was
measured, are not explained by its abundance. The
lead nomination is TNIK at H1-2 T146, first of 299 in the cancer graph against
eighteenth in the healthy graph, at a percentile of 99.25 and a site rising 2.52
log2 units against its protein's 0.38. Two of the five kinases that fill the
table of Section 5.24, TNIK and GAK, are poorly annotated, and TNIK has the
clearest direction pattern of the seventeen tested, a median shift of -23 ranks
at up sites against +4 at down sites. For substrates, 1,854 of the 13,051
measured sites are differential at an adjusted p below 0.05 and an absolute
log2 fold change of at least 1, 742 up and 1,112 down, computed from the
measurements alone.

Kinases with few known substrates are where the model is weakest, at held-out
medians of 102 and 69 against 22 and 23 for well-studied kinases. They are
nonetheless ranked well above chance (150) and contribute 8 of the 23
candidates. A ranking by substrate count alone, which wins on the well-studied
kinases, places them at a median of 238 and names the same 10 kinases at every
site. The evidence for this group rests on 23 known pairs, so it is suggestive
and not conclusive.

**Caveat.** The kinase-level support from an independent activity estimate is
weak: RokaiXplorer scores only 6 to 12 of the 23 candidates and agrees in
direction with 2 to 5, no better than an even split. At the pair level the
binding constraint is protein abundance. No site change in this thesis is
expressed relative to its protein, and of the 321 pairs that pass the direction
filter, 192 of the 278 with a protein measurement move within 1 log2 unit of
their protein's own change and are excluded for that reason. The worked case of
CDKL5 at SQSTM1 S272 is an instance of the same limit rather than an exception
to it. The kinase ranks third of 299 in tumor and fifth in normal, the
association is independently reported by Thinwa et al. (2024) and the Kinase
Library percentile at the site is 91.4, but the site's rise of 1.58 log2 units
sits within 0.42 of the SQSTM1 protein's own rise of 1.16, and the RokaiXplorer
activity score is computed from the same uncorrected site values. The case
therefore shows the pipeline recovering and ranking a known association, and
the network rank, the motif percentile and the known association are what agree.
The site's change is not a further independent line of evidence for it.

### 7.1.4 What Was Contributed

This work makes four contributions, stated at length in Section 1.5.

A two-graph construction on one shared node set at cohort scale: 32,523 nodes
from 330 samples, correlations over 85,157,775 site pairs computed block-wise,
a 98th percentile rule chosen from a comparison of eight, all 14,596 known
kinase-substrate labels retained and a referential-integrity audit at zero on
all four conditions.

A diagnosis and repair of the spectral embedding's null-space defect, with
per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32
dimensions reproducible, and a seed control of zero on every Experiment 2 model.

A validation framework of a degree-preserving null, a seed control, a
parity-corrected annotation-count baseline and a site-dependence
decomposition, run on both experiments, with the mechanism it traced in
Experiment 1 and the within-site decomposition that exposed a fixed ordering in
Experiment 2 and led to the pair-only model.

Three deliverables separated by how far each depends on the model: 1,854
differential phosphosites that depend on none of it, 102 candidate kinase and
site pairs, and 23 candidate kinases whose margins are reported as small.

### 7.1.5 Claims the Controls Do Not Support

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
Three conclusions that the Experiment 2 results might appear to support also
do not survive its controls: that the candidate lists of
the embedding-feature or motif-augmented models describe tumor-specific
kinases, since their rankings are a fixed ordering; that Residual2Vec
replicates the spectral result, since its seed control is not zero; and that
the rise of SQSTM1 S272 is independent evidence of increased phosphorylation at
that site, since it lies within 0.42 log2 units of the rise of the protein that
carries it. The last of these narrows one claim rather than withdrawing the
case. CDKL5 is still ranked third of 299 at S272 in the cancer graph, its
Kinase Library percentile there is still 91.4 against 73.6 at the neighboring
T269, and the association is still independently reported. What does not stand
is counting the site's own rise as a fourth line of evidence beside them.

## 7.2 Why This Work Matters

Four points follow from the measurements above, and each one generalizes past
this dataset.

**A plausible result was produced by a mechanism unrelated to the hypothesis,
and the controls that caught it are cheap.** Experiment 1 produced significant,
internally consistent and biologically readable findings, including a
necroptosis kinase cluster, by ranking kinases on pathway annotation breadth
re-encoded as graph degree. One rewiring and one rerun cost about what the
result they test costs and returned 95.8 to 96.2% identical ranks. Any study
that adds context edges to a biological graph and reports an improvement is
exposed to the same failure, and the four controls of Section 4.7 are a
checklist for it.

**A defect in a widely used embedding is diagnosed and repaired.** The
normalized Laplacian of a graph with C components has a C-dimensional null
space, and discarding one eigenvector is correct only when C is one. Biological
graphs assembled from heterogeneous sources are routinely disconnected. The
repair raises the across-seed per-dimension correlation from 0.0009 to 1.0000
with 32 of 32 dimensions reproducible, and it removes the degree channel. The
defect is a property of the implementation and not of the method, so the
diagnosis transfers to any pipeline that uses the same construction.

**A ranking metric can look good while the model answers a different question,
and one decomposition exposes it.** Kinase identity carried 99.97% of
within-site rank variance in Experiment 1, and in Experiment 2 a kinase-only
feature term carried 99.3% of the within-site score variance in a 500-site
sample while the recovery of known pairs looked reasonable. Splitting the score
into its kinase-only and pair parts takes minutes and is the difference between
a per-site prediction and one global ordering applied everywhere. The repaired,
pair-only model moves the count of kinases reaching a top 10 somewhere from 27
to 261 of 299 and improves the median rank of known pairs from 63 to 25. The
same point is what makes the annotation-count baseline's overall win in Section
5.23 readable rather than fatal: the baseline attains it by naming ten kinases
everywhere.

**The outputs a collaborator can act on are separated by how much they depend
on the model.** Three deliverables are offered with their dependence stated:
1,854 differential phosphosites that depend on no graph and no model,
site-level rankings whose held-out accuracy equals their training recovery at a
median rank of 25 of 299, and candidate lists whose weaknesses are quantified,
23 kinases at margins of 1 to 5 ranks and 102 pairs, none of those with a
protein measurement explained by its protein's abundance. A collaborator deciding where to spend an
experiment can read that ordering directly, which is the practical form of
"quantified and not asserted" in RQ3.

## 7.3 Methodological Recommendations

Six recommendations follow directly from measurements in this thesis and not
from preference. They are ordered by how much evidence supports them.

**Discard the entire Laplacian null space, not one eigenvector.** Requesting
one eigenvector more than the dimensions wanted and dropping one is correct
only on a connected graph, and biological graphs are frequently not connected.
The repair costs one count of connected components and a slightly larger
eigensolver request, and it makes the embedding reproducible across seeds. Check, as well, that the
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

**Report an annotation-count baseline beside every result, and report it by
stratum.** Ranking kinases by substrate count alone beat every model in
Experiment 1 and still wins overall in Experiment 2, and in both experiments
the direction reverses for the poorly annotated kinases the problem is about.
An overall figure alone would have hidden that reversal in either direction.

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

## 7.4 Future Work

### 7.4.1 Rerun the Experiment 1 Comparison on a Repaired Pipeline

Every Experiment 1 result was produced by the unrepaired spectral embedding
and by features that carry a per-kinase constant, so Experiment 1 evaluates the unrepaired pipeline and not the method as such. Rerunning the
four-network leave-one-out comparison with the null space discarded and the
pair-only features would establish whether the context effect, the popularity
baseline's advantage and the site invariance are properties of those defects
or of the approach. Measured runtimes put a spectral leave-one-out run at
about 62 minutes, so the full set is under a day of compute.

### 7.4.2 Site-Level and Kinase-Level Held-Out Evaluation

Five-fold cross-validation by pair shows that the pair-only model's held-out
accuracy equals its training recovery (Section 5.12.1). Folds that hide every
known kinase of a site, or every known substrate of a kinase, would test the
harder cases: a site with no annotation at all, which is most measured sites,
and a kinase with none, which is where the model is meant to help. The
stratum results suggest the second case is the weaker one.

### 7.4.3 A Stable, Site-Specific Debiased Embedding

The spectral list is supported by one embedding only. Residual2Vec was the
natural second embedding and failed its seed control in both forms. A
seed-averaged stochastic Residual2Vec, or its matrix factorization with blocks
fixed across the two graphs, could give a debiased embedding stable enough to
compare, and would test whether the 23 candidates survive a change of
embedding. The spectral solver's return of seven of fifteen null vectors on the
Experiment 2 graphs should be resolved at the same time, by requesting more
vectors or by a shift-and-invert solve, so that the eight informative vectors
it drops are kept.

### 7.4.4 Experimental Validation of the Top Pairs

The site-level predictions are the most directly testable output, and the
protein-abundance filter of Section 5.24 is what makes a shortlist of them
worth an experiment. For CDKL5 at
SQSTM1 S272, a commercially available phospho-specific antibody against
T269/S272 makes the first step cheap: immunoblot matched tumor and normal tissue for the phosphosite beside
total p62 and a loading control, which answers whether the site rises faster
than the protein. On the measurements here it does not, by 0.42 log2 units, so
that experiment is a test of the protein correction before it is a test of the
kinase. If the site does outrun the protein, knock down CDKL5 in a liver line, such as HepG2
or Huh7, with phospho-S272 as the readout, beside knockdown of CDK1 and MAPK13,
the other annotated kinases detected in the cohort, since the literature
supports all three in different settings. The same design applies to CDK2 and
CDK1 at NPM1 S70, to CSNK2A1 at MCM2 S139 and to the pairs of Table 5.14,
whose sites were selected for moving further than their proteins.

### 7.4.5 Protein-Corrected Differential Sites and the Sample Correspondence

The CoPheeMap protein table makes a protein-corrected differential analysis
possible, expressing each site's change relative to its protein's abundance,
and that is the single improvement that would most strengthen the differential
deliverable. Section 5.24 applies the correction as a filter on 321 candidate
pairs and finds that 192 of the 278 with a measured protein do not survive it,
which is the scale of the problem for the 1,854 differential sites as a whole.
The correspondence between normal and tumor columns, read from the sample
labels, should be confirmed with the data provider before any paired analysis is reported as
such.

## 7.5 Closing

The work set out to show that tissue-specific co-phosphorylation improves
context-aware kinase-substrate prediction. In Experiment 1 it did not, for three traced reasons: the graph encoded pathway annotation breadth as
degree, a defective spectral embedding promoted degree to a third of its dimensions and the model ranked kinases by how well studied they are. In
Experiment 2 each link of that chain was addressed, the embedding repaired, the
two graphs built on one node set and the per-kinase constant removed from the
features, and what remains is a site-specific ranking that recovers known
biology and a small, measured tumor shift for 23 kinases.

The project delivers a repaired embedding with its verification, two graphs on
one shared node set so that the comparison between them is clean, a validation
framework that caught a fixed ordering twice, a pair-only model whose rankings
vary by site, three candidate lists ordered by how far each depends on the
model and a differential phosphosite set that depends on no model at all. The
annotation-count baseline still ranks known pairs better overall than the model
does, and the model is ahead only where annotation is sparse, which is both the
honest summary of the result and the reason the problem remains open.
