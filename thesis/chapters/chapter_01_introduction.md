# CHAPTER I: INTRODUCTION

> Draft 2026-11-03. Written after Chapters V to VII so that its claims and its
> contribution list match what the results establish.

## 1.1 Phosphorylation and the Prediction Problem

Protein phosphorylation is the most widely studied post-translational
modification in eukaryotic biology. A protein kinase transfers a phosphate
group from ATP onto a serine, threonine or tyrosine residue of a substrate
protein, and that single chemical change can alter the substrate's
conformation, its catalytic activity, its binding partners, its subcellular
location or its rate of degradation. The human genome encodes roughly five
hundred protein kinases, and the sites they act on number in the hundreds of
thousands. Signal transduction, cell-cycle progression, metabolic regulation
and programmed cell death are all implemented largely through networks of such
events.

The object of interest in this thesis is one association in that network: the
statement that a particular kinase phosphorylates a particular site on a
particular protein. Call it a kinase-substrate association. Knowing which
kinase acts on a site is what converts a phosphoproteomic measurement into a
biological inference. A list of sites whose phosphorylation changed between
tumor and normal tissue says that signaling has been rewired; the same list
annotated with the kinases responsible says which signaling pathways to
interrogate and which inhibitors might matter. In cancer specifically, where
kinases are among the most tractable drug targets, the assignment of sites to
kinases is the step that connects a measurement to an intervention.

The difficulty is that this assignment is largely unknown.

## 1.2 The Annotation Gap and Its Bias

<!-- source: thesis/references.md, Annotation gap section, verified quotes -->

More than 95% of reported human phosphosites have no known
kinase (Deznabi et al., 2020). The gap is not merely large; it is unevenly
distributed in a way that compounds it. Approximately 80% of
annotated phosphosites are attributed to just 20% of kinases, and
roughly one hundred and fifty human kinases have no known substrate at all
(Maier et al., 2025; Needham et al., 2019).

This is a streetlight effect. A kinase becomes well annotated because reagents
exist for it, which is partly a consequence of its already being well
annotated. The result is that curated resources such as PhosphoSitePlus
(Hornbeck et al., 2012) are both the best available ground truth and a biased
sample of the underlying biology, dense where the literature is dense and empty
where it is not. Any method trained on such a resource inherits the bias, and
any method evaluated on it is rewarded for reproducing it.

Because that bias is a gradient and not a binary, this thesis stratifies
kinases by how much is already known about them. A kinase is **poor** if
PhosphoSitePlus records five or fewer substrates for it, **average** at six to
twenty and **rich** above twenty, which divides the 420 candidate kinases into
166, 133 and 121. The strata carry through the whole evaluation, because a
method that helps only where annotation is already dense does not address the
gap the streetlight effect describes. Section 4.6.4 gives the ranking rule that
follows from them.

That observation has a methodological consequence which this thesis takes
seriously and which the field often does not. A model that learns how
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
together across a cohort of tumors, that covariation is evidence about the
machinery operating in that tissue, and it is evidence no amount of literature
curation supplies. The natural hypothesis, and the one this thesis set out to
test, is that adding such covariation to a knowledge graph of curated
associations should improve the assignment of kinases to sites in that tissue,
and should improve it most for the understudied kinases that the curated
resource serves worst.

Hepatocellular carcinoma is a reasonable place to test this. It is a common and
lethal cancer, its signaling biology is actively studied, and a
phosphoproteomic dataset of eighteen tumor and eighteen adjacent non-tumor
tissue samples was available for this work. The disease also supplies a
relevant precedent: p62, the product of the SQSTM1 gene, is necessary and
sufficient for liver tumor induction in mice and its abundance in non-tumor
liver predicts recurrence (Umemura et al., 2016), which is directly relevant to
the candidate reported in Chapter V.

## 1.4 Research Questions

The work is organized around three questions. They are stated in the order they
must be answered, because the second is the one the first is usually mistaken
for.

**RQ1.** Does adding tissue-specific co-phosphorylation evidence to a
heterogeneous graph of curated kinase-substrate associations change which
kinases the model predicts for a phosphosite, and if so by how much?

**RQ2.** Does any such change survive controls designed to distinguish
biological signal from structural artifact, specifically a degree-preserving
rewiring of the added evidence, a change of random seed, a baseline that uses
annotation counts alone, and a test of whether the predictions depend on the
site at all?

**RQ3.** Can the resulting pipeline nominate kinases, substrates or
kinase-substrate pairs that an experimental collaborator can test, with the
strength of each nomination quantified and not asserted?

RQ1 is a question about measurement, RQ2 about validity and RQ3 about output,
and the work answers all three. Adding the evidence changes the ranking
measurably. The controls establish that in the original design the change
acted through node degree and not through which sites the added edges
connect, and they identify the two mechanisms that made it do so, both of
which this thesis addresses: a construction that encoded pathway annotation
breadth as degree, and an embedding defect that promoted degree into a third
of its dimensions. The validation framework that answers RQ2 is itself one of
the results.

## 1.5 Contributions

<!-- source: Chapter VII, section 7.1.1 -->

**A reproducible two-graph construction on one shared node set.** Both the
healthy and the disease graph are built in one pass over 19,480 nodes and share
every edge except co-phosphorylation, which removes the coverage confound that
made the Experiment 1 comparison uninterpretable. All 14,596
known kinase-substrate labels are retained, the referential-integrity audit
returns zero on all four of its conditions, and repeated builds are
byte-identical. Three structural defects in Experiment 1 were
found by audit and fixed, including 1,133 proteins referenced by edges but
never declared as nodes.

**A diagnosis and repair of a defect in spectral graph embedding.** The
normalized Laplacian of a graph with C connected components has a
C-dimensional null space, and the implementation in use discarded one
eigenvector where it should discard C. On the graphs in question this shipped
the square root of the degree sequence as between a third and a half of the
embedding, at an R squared of 1.0000, and made the embedding irreproducible
across random seeds. The repair raises the per-dimension across-seed
correlation from a median of 0.0009 to 1.0000 with all thirty-two dimensions
reproducible, and takes a pipeline-level seed control from 423 of 432 kinases
flagged to zero. This defect is a property of the implementation rather than of
the method, and the method is in common use, so the diagnosis is likely to
apply elsewhere.

**A validation framework applied to every result, and the mechanism it
identified.** Four controls are defined and run on a complete pipeline: a
degree-preserving rewiring of the added evidence, a seed control, an
annotation-count baseline at parity with the model, and a decomposition of
how much of a kinase's rank depends on the site. Applied to the original
design, the rewiring reproduces 95.8 to 96.2% of trial ranks exactly,
seed noise exceeds the context effect, the baseline reaches a median adjusted
rank of 25.0 against the model's 74.0, and kinase identity accounts for 99.97% of rank variance across 3,228 sites. The framework also supplies the
mechanism behind those numbers: graph degree is 95.5% pathway clique
membership, the undiscarded null space promotes degree into the embedding, and
the ranking is degree-ordered at Spearman -0.9995. Eight claims do not survive
this evidence and are listed in Section 7.1.2.

**Two deliverables that do not depend on the graph or the model.** A candidate
phosphosite pair, SQSTM1 T269 and S272, elevated in tumor by about +3.1 to
+4.0 on a log2 scale under four independent estimators, reported with its three
measured weaknesses and a designed first experiment. And 1,548 differential
phosphosites at a false discovery rate below 0.05 under a batch-aware linear
model, of which 659 are shortlisted, computed from the liver measurements
alone.

## 1.6 Conventions

Every number in this thesis is traceable to the output file that produced it,
and an effect size accompanies every p-value, because several results here are
significant and negligible at the same time. The claims the controls do not
support are collected in one place, Section 7.1.2.

## 1.7 Thesis Structure

**Chapter II** reviews kinase-substrate prediction by sequence, structure and
network methods, graph representation learning and its known degree bias,
context-specific biological networks, kinase activity inference, and evaluation
practice.

**Chapter III** describes the data sources and the construction of the two
graphs, including the identifier work, the corrections applied to the
phosphatase source, and the audit of Experiment 1 that motivated the
rebuild.

**Chapter IV** describes the methods: the embeddings and the null-space repair,
the leakage guard, the pair features, the classifier and its negative sampler,
the two evaluation regimes, the four controls and the three validation tests.

**Chapter V** reports the results in four parts: the validation framework
applied to Experiment 1, the Experiment 2 graphs and the verified repair,
the three tests, and the candidate.

**Chapter VI** discusses what the controls revealed, traces the mechanism by
which context entered through degree, states what the candidate is and is not
evidence for, and lists the limitations and the threats to validity.

**Chapter VII** answers the research questions, gives five methodological
recommendations and sets out the experiments that would settle what remains
open.
