# CHAPTER I: INTRODUCTION

## 1.1 Phosphorylation and the Prediction Problem

Protein phosphorylation is the most widely studied post-translational
modification in eukaryotic biology. A protein kinase transfers a phosphate
group from ATP onto a serine, threonine or tyrosine residue of a substrate
protein, and that single chemical change can alter the substrate's
conformation, its catalytic activity, its binding partners, its subcellular
location or its rate of degradation. The human genome encodes roughly five hundred protein kinases (Manning et
al., 2002), and the sites they act on number in the hundreds of
thousands. Signal transduction, cell-cycle progression, metabolic regulation
and programmed cell death are all implemented largely through networks of such
events.

The object of interest in this thesis is one association in that network: the
statement that a particular kinase phosphorylates a particular site on a
particular protein. This statement is called a kinase-substrate association. Knowing which
kinase acts on a site is what converts a phosphoproteomic measurement into a
biological inference. A list of sites whose phosphorylation changed between
tumor and normal tissue says that signaling has been rewired; the same list
annotated with the kinases responsible says which signaling pathways to
interrogate and which inhibitors might matter. In cancer specifically, where
kinases are among the most tractable drug targets, the assignment of sites to
kinases is the step that connects a measurement to an intervention.

This assignment, however, is largely unknown.

## 1.2 The Annotation Gap and Its Bias

<!-- source: thesis/references.md, Annotation gap section, verified quotes -->

More than 95% of reported human phosphosites have no known
kinase (Deznabi et al., 2020). The gap is large, and its uneven distribution makes it worse. About 80% of annotated phosphosites are attributed to just 20% of kinases, and about 150 kinases have no known substrate (Maier et al., 2025).

This is a streetlight effect. A kinase becomes well annotated because reagents
exist for it, which is partly a consequence of its already being well
annotated. The result is that curated resources such as PhosphoSitePlus
(Hornbeck et al., 2012) are both the best available ground truth and a biased
sample of the underlying biology, dense for well-studied proteins and sparse elsewhere. Any method trained on such a resource inherits the bias, and
any method evaluated on it is rewarded for reproducing it.

Because that bias is a gradient and not a binary, this thesis stratifies
kinases by how much is already known about them. A kinase is **poor** if
PhosphoSitePlus records five or fewer substrates for it, **average** at six to
twenty and **rich** above twenty, which divides the 420 candidate kinases of
Experiment 1 into 166, 133 and 121 and the 299 kinases detected in the
Experiment 2 cohort into 108, 94 and 97. The strata carry through the whole evaluation, because a
method that helps only where annotation is already dense does not address the
gap the streetlight effect describes. Section 4.6.4 gives the ranking rule that
follows from them.

That observation has a methodological consequence for this thesis. A model that learns how
well-studied each kinase is will score well against a curated benchmark, and it
will score well for a reason that has nothing to do with the biology the
benchmark is a sample of. Distinguishing a method that has learned biology from
one that has learned annotation density requires controls designed for that
purpose. Chapter V reports what happened when those controls were applied to
the pipeline built here, which is the substance of this thesis.

## 1.3 Why Context Should Help

The second observation motivating this work is that kinase-substrate
associations are not fixed properties of a kinase and a site. They depend on
tissue, on cell state and on disease. A kinase and its substrate must be
present in the same cell, in the same compartment, at the same time, and the
kinase must be active. A curated resource aggregates evidence across every
experimental system in which an association was ever reported and therefore
cannot express any of this. It states that a kinase can phosphorylate a site,
not that it does so in hepatocellular carcinoma.

Phosphoproteomic measurements of a specific tissue carry exactly the
information a curated resource lacks. If two phosphosites rise and fall
together across a cohort of tumors, that covariation is evidence about the machinery operating in that tissue,
which literature curation does not supply. The natural hypothesis, and the one this thesis set out to
test, is that adding such covariation to a knowledge graph of curated
associations should improve the assignment of kinases to sites in that tissue,
and should improve it most for the understudied kinases that the curated
resource serves worst.

Hepatocellular carcinoma is a reasonable place to test this. It is a common and
lethal cancer, its signaling biology is actively studied and two
phosphoproteomic datasets were available for this work: a workbook of eighteen
tumor and eighteen adjacent non-tumor samples, used in Experiment 1, and the processed hepatocellular carcinoma data of the CoPheeMap study, 165 tumor and 165 normal samples (Jiang et al., 2025; Z. Shi, 2024), used in Experiment 2. The disease also supplies a
relevant precedent: p62, the product of the SQSTM1 gene, is necessary and
sufficient for liver tumor induction in mice and its abundance in non-tumor
liver predicts recurrence (Umemura et al., 2016), and one of its phosphosites is
the subject of the case study in Chapter V.

The thesis tests that hypothesis twice. The first test built a curated network
and three liver-context variants of it and evaluated them by leave-one-out. Its
apparent support did not survive the controls, and the reason was traceable:
the context edges acted through how many edges each node received and not
through which sites they connected. That result is what specified the second
test. Each part of the traced mechanism became a design requirement, one shared
node set so that coverage and context are not confounded, a repaired embedding
so that two runs of the same graph agree, and features that carry no per-kinase
constant so that a ranking can differ from site to site.

## 1.4 Research Questions

The work is organized around three questions. They are stated in the order they
must be answered, because an answer to RQ1 is often taken as an answer to RQ2.

**RQ1.** Does adding tissue-specific co-phosphorylation evidence to a
heterogeneous graph of curated kinase-substrate associations change which
kinases the model predicts for a phosphosite, and if so by how much?

**RQ2.** Does any such change survive controls designed to distinguish
biological signal from structural artifact, specifically a degree-preserving
rewiring of the added evidence, a change of random seed, a baseline that uses
annotation counts alone and tests of whether the predictions depend on the
site at all?

**RQ3.** Can the resulting pipeline nominate kinases, substrates or
kinase-substrate pairs that an experimental collaborator can test, with the
strength of each nomination quantified and not asserted?

RQ1 is a question about measurement, RQ2 about validity and RQ3 about output,
and this thesis addresses all three. The answers are given once, in Sections
7.1.1 to 7.1.3, where each is stated with the evidence it rests on and the
caveat that limits it.

### 1.4.1 How Each Question Is Answered

Table 1.1 is the roadmap of the thesis. One row per question: what it asks,
how it is tested, where the results are reported and where it is answered. The
evidence behind each row, method by method with the result each returned, is
Table 5.1 at the opening of Chapter V.

**Table 1.1.** The three research questions, how each is tested and where each
is answered.

| RQ | What it asks | How it is tested | Results in | Answered in |
|---|---|---|---|---|
| RQ1 | whether adding tissue co-phosphorylation changes which kinases a site is assigned, and by how much | two ranking regimes, leave-one-out on the four Experiment 1 networks and a paired per-site shift between the two Experiment 2 graphs | 5.1 and 5.10 | 7.1.1 |
| RQ2 | whether any such change survives controls that separate biological signal from structural artifact | four controls on both experiments, a degree-preserving rewiring, a seed control, an annotation-count baseline and a test of whether the ranking depends on the site, with the mechanism traced where a control fails | 5.2 to 5.9, 5.10, 5.11, 5.13, 5.14 and 5.23 | 7.1.2 |
| RQ3 | whether the pipeline can nominate kinases, substrates or pairs a collaborator can test, with each nomination quantified | a candidate rule over fifty rewirings for kinases, a held-out ranking and a filtered screen for pairs, and a test on the measurements alone for substrates | 5.12, 5.13, 5.16 to 5.21 and 5.24 | 7.1.3 |

## 1.5 Contributions and Significance

**A two-graph construction on one shared node set, at cohort scale.** For
Experiment 2 the healthy and the cancer graph are built in one pass over 32,523
nodes from 165 normal and 165 tumor samples and share every edge except
co-phosphorylation, which removes the coverage confound that made the
Experiment 1 comparison uninterpretable. Correlations over all 85,157,775 pairs
of measured sites are computed block-wise, the 98th percentile rule is chosen
from a comparison of eight edge rules, measured sites are placed on UniProt
canonical positions by their sequence windows, all 14,596 known
kinase-substrate labels are retained and the referential-integrity audit
returns zero on all four of its conditions. Three structural defects in
Experiment 1 were found by audit, including 1,133 proteins referenced by edges
but never declared as nodes, and none is present in the Experiment 2 build.

**A diagnosis and repair of a defect in spectral graph embedding.** The
normalized Laplacian of a graph with C connected components has a
C-dimensional null space, and the implementation in use discarded one
eigenvector where it should discard C. On the graphs in question this placed the square root of the degree sequence as between a third and a half of the
embedding, at an R squared of 1.0000, and made the embedding irreproducible
across random seeds. The repair raises the per-dimension across-seed
correlation from a median of 0.0009 to 1.0000 with all thirty-two dimensions
reproducible, and the seed control is zero for every Experiment 2 model. This
defect is a property of the implementation rather than of the method, and the
method is in common use, so the diagnosis is likely to apply elsewhere.

**A validation framework applied to every result, and the mechanisms it
identified.** Four controls are defined and run on a complete pipeline: a
degree-preserving rewiring of the added evidence, a seed control, an
annotation-count baseline at parity with the model and a decomposition of how
much of a kinase's rank depends on the site. Applied to Experiment 1, the
rewiring reproduces 95.8 to 96.2% of trial ranks exactly, seed noise exceeds
the context effect, the baseline reaches a median adjusted rank of 25.0
against the model's 74.0 and kinase identity accounts for 99.97% of rank
variance across 3,228 sites; the ranking is degree-ordered at Spearman -0.9995.
Applied to Experiment 2, a decomposition of the classifier's score shows that a
feature depending only on the kinase carries 99.3% of the score variance across kinases at a site in a 500-site sample of the cancer graph, which gives every site the same ranking. A model
with only pair features, the cosine similarity of the kinase and site
embeddings and the Kinase Library motif percentile, removes it: 261 of 299
kinases reach a top 10 somewhere, against 27, and known kinase-site pairs
reach a median rank of 25 of 299, against 63.

**Three candidate lists, separated by how far each depends on the model.**
Against fifty degree-preserving nulls, 23 of the 299 kinases detected in the
cohort shift between the healthy and the cancer graph by more than every null
and pass a Holm-corrected test, by margins of 1 to 5 ranks, and the comparison
of three feature designs shows that such a kinase list depends on the design.
At the pair level a screen of the two graphs' rankings nominates 102 kinase
and site pairs that are not known associations, carry a motif percentile of at
least 90, belong to a kinase whose shift is specific to the direction of the
site and, where their protein was measured, are not explained by its
abundance. Separately, 1,854
differential phosphosites are computed from the measurements alone, which is
the deliverable that depends on no modeling choice. The case study of CDKL5 at
SQSTM1 S272 is a worked example of the pipeline recovering and ranking a known
association, and Section 5.21 reports why the rise of the site itself is not
further evidence for it.

Why this matters reaches past this dataset. Experiment 1 produced significant,
internally consistent and biologically readable findings through a mechanism
that had nothing to do with the hypothesis, and the two controls that caught
it, one rewiring and one rerun, cost about what the result they test costs, so
any study that adds context edges to a biological graph and reports an
improvement can afford the same check. The embedding defect is a property of a
construction in common use, and graphs assembled from heterogeneous sources are
routinely disconnected, so both the diagnosis and the repair transfer to other
pipelines rather than ending with this one. A ranking metric can look
reasonable while the model answers a different question, and splitting a score
into its kinase-only and its pair parts exposes that in minutes: a kinase-only
term carried 99.3% of the within-site score variance here, which is one global
ordering applied at every site and not a prediction about any site. The outputs
are delivered with their dependence on the model stated, from 1,854
differential phosphosites that need no graph and no model to candidate lists
whose margins are reported as small, which is what an experimentalist needs in
order to choose what to test. Section 7.2 states each of these points against
the measurements that support it.

## 1.6 Conventions

Every measured result in this thesis is traceable to the output file that
produced it, apart from the approximate sweep time in Table E.1, and an effect size accompanies every p-value, because several results here are
significant and negligible at the same time. The claims the controls do not
support are collected in one place, Section 7.1.5.

## 1.7 Thesis Structure

**Chapter II** reviews kinase-substrate prediction by sequence, structure and
network methods, graph representation learning and its known degree bias,
context-specific biological networks, kinase activity inference and evaluation practice.

**Chapter III** describes the data sources and the construction of the two
graphs, including the identifier work, the corrections applied to the phosphatase source and the audit of Experiment 1 that motivated the
rebuild.

**Chapter IV** describes the methods: the embeddings and the null-space repair,
the leakage guard, the pair features, the classifier and its negative sampler,
the two evaluation regimes, the controls, the feature design of Experiment 2
with its tumor-shift test and supporting analyses and the alternatives tested.

**Chapter V** reports the results: the validation framework applied to
Experiment 1, then for Experiment 2 the site specificity of three feature
designs, the candidate kinases against fifty nulls, the focus sites, the
supporting analyses and the alternatives tested.

**Chapter VI** discusses what the controls revealed, traces the mechanism by
which context entered through degree, states what the candidates are and are not evidence for and lists the limitations and the threats to validity.

**Chapter VII** answers the research questions, gives six methodological
recommendations and sets out the experiments that would settle what remains
open.
