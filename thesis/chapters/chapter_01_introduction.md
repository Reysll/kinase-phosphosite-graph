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
tumour and normal tissue says that signalling has been rewired; the same list
annotated with the kinases responsible says which signalling pathways to
interrogate and which inhibitors might matter. In cancer specifically, where
kinases are among the most tractable drug targets, the assignment of sites to
kinases is the step that connects a measurement to an intervention.

The difficulty is that this assignment is largely unknown.

## 1.2 The Annotation Gap and Its Bias

<!-- source: thesis/references.md, Annotation gap section, verified quotes -->

More than ninety-five per cent of reported human phosphosites have no known
kinase (Deznabi et al., 2020). The gap is not merely large; it is unevenly
distributed in a way that compounds it. Approximately eighty per cent of
annotated phosphosites are attributed to just twenty per cent of kinases, and
roughly one hundred and fifty human kinases have no known substrate at all
(Maier et al., 2025; Needham et al., 2019).

This is a streetlight effect. A kinase becomes well annotated because reagents
exist for it, which is partly a consequence of its already being well
annotated. The result is that curated resources such as PhosphoSitePlus
(Hornbeck et al., 2012) are both the best available ground truth and a biased
sample of the underlying biology, dense where the literature is dense and empty
where it is not. Any method trained on such a resource inherits the bias, and
any method evaluated on it is rewarded for reproducing it.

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
together across a cohort of tumours, that covariation is evidence about the
machinery operating in that tissue, and it is evidence no amount of literature
curation supplies. The natural hypothesis, and the one this thesis set out to
test, is that adding such covariation to a knowledge graph of curated
associations should improve the assignment of kinases to sites in that tissue,
and should improve it most for the understudied kinases that the curated
resource serves worst.

Hepatocellular carcinoma is a reasonable place to test this. It is a common and
lethal cancer, its signalling biology is actively studied, and a
phosphoproteomic dataset of eighteen tumour and eighteen adjacent non-tumour
tissue samples was available to this project. The disease also supplies a
relevant precedent: p62, the product of the SQSTM1 gene, is necessary and
sufficient for liver tumour induction in mice and its abundance in non-tumour
liver predicts recurrence (Umemura et al., 2016), which is directly relevant to
the candidate reported in Chapter V.

## 1.4 Research Questions

The work is organised around three questions. They are stated in the order they
must be answered, because the second is the one the first is usually mistaken
for.

**RQ1.** Does adding tissue-specific co-phosphorylation evidence to a
heterogeneous graph of curated kinase-substrate associations change which
kinases the model predicts for a phosphosite, and if so by how much?

**RQ2.** Does any such change survive controls designed to distinguish
biological signal from structural artefact, specifically a degree-preserving
rewiring of the added evidence, a change of random seed, a baseline that uses
annotation counts alone, and a test of whether the predictions depend on the
site at all?

**RQ3.** Can the resulting pipeline nominate kinases, substrates or
kinase-substrate pairs that an experimental collaborator can test, with the
strength of each nomination quantified rather than asserted?

RQ1 is a question about measurement and the answer is yes. RQ2 is a question
about validity and the answer is no. The distance between those two answers is
the contribution of this thesis.

## 1.5 Contributions

<!-- source: Chapter VII, section 7.1.1 -->

**A reproducible two-graph construction on one shared node set.** Both the
healthy and the disease graph are built in one pass over 19,480 nodes and share
every edge except co-phosphorylation, which removes the coverage confound that
made the project's earlier four-network comparison uninterpretable. All 14,596
known kinase-substrate labels are retained, the referential-integrity audit
returns zero on all four of its conditions, and repeated builds are
byte-identical. Three structural defects in the previous construction were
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

**An evaluation suite that falsified this project's own headline result, and a
mechanism for why.** A degree-preserving null reproduces 95.8 to 96.2 per cent
of trial ranks exactly and 100 per cent of the single biologically coherent
cluster the project had reported. Seed noise exceeds the context effect. A
substrate-count baseline with no graph and no model reaches a median adjusted
rank of 25.0 against the best model's 74.0. Kinase identity accounts for 99.97
per cent of the variance in a kinase's rank across 3,228 sites. The cause is
traced completely: graph degree is 95.5 per cent pathway clique membership, the
undiscarded null space promotes degree into the embedding, and the ranking is
degree-ordered at Spearman -0.9995. Eight previously reported claims are
retracted on this evidence.

**Two deliverables that do not depend on the graph or the model.** A candidate
phosphosite pair, SQSTM1 T269 and S272, elevated in tumour by about +3.1 to
+4.0 on a log2 scale under four independent estimators, reported with its three
measured weaknesses and a designed first experiment. And 1,548 differential
phosphosites at a false discovery rate below 0.05 under a batch-aware linear
model, of which 659 are shortlisted, computed from the liver measurements
alone.

## 1.6 A Note on the Shape of This Thesis

A thesis whose principal finding is that its own hypothesis is unsupported
needs to be read in a particular way, and it is worth saying how.

The results are presented in the order they were obtained rather than in the
order that would be most flattering. Chapter V Part A evaluates the pipeline as
it existed when its positive results were written up, and it is retained in
full rather than compressed into a limitations section, because the failure of
four controls on a complete pipeline is more informative than the controls
would be in the abstract. Part B reports the rebuild and the repair that the
failures prompted. Part C reports the three validation tests run on the
repaired pipeline, which return a result in the same direction as Part A and
somewhat stronger. Part D follows the one candidate the work produced.

Three conventions are observed throughout. Numbers are reported with their
source file, so any figure in this thesis can be traced to the artefact that
produced it. Effect sizes accompany every p-value, because several results here
are significant and negligible at the same time, and the distinction is the
point. And claims that were made earlier in the project and did not survive are
listed as retracted rather than quietly dropped, in Section 7.1.2.

## 1.7 Thesis Structure

**Chapter II** reviews kinase-substrate prediction by sequence, structure and
network methods, graph representation learning and its known degree bias,
context-specific biological networks, kinase activity inference, and evaluation
practice.

**Chapter III** describes the data sources and the construction of the two
graphs, including the identifier work, the corrections applied to the
phosphatase source, and the audit of the previous construction that motivated
the rebuild.

**Chapter IV** describes the methods: the embeddings and the null-space repair,
the leakage guard, the pair features, the classifier and its negative sampler,
the two evaluation regimes, the four controls and the three validation tests.

**Chapter V** reports the results in four parts, as described in Section 1.6.

**Chapter VI** discusses what the controls revealed, traces the mechanism by
which context entered through degree, states what the candidate is and is not
evidence for, and lists the limitations and the threats to validity.

**Chapter VII** answers the research questions, gives five methodological
recommendations and sets out the experiments that would settle what remains
open.

## References Cited in This Chapter

Deznabi, I., Arabaci, B., Koyutürk, M., & Tastan, O. (2020). DeepKinZero:
Zero-shot learning for predicting kinase-phosphosite associations involving
understudied kinases. *Bioinformatics, 36*(12), 3652-3661.
https://doi.org/10.1093/bioinformatics/btaa013

Hornbeck, P. V., Kornhauser, J. M., Tkachev, S., Zhang, B., Skrzypek, E.,
Murray, B., Latham, V., & Sullivan, M. (2012). PhosphoSitePlus: A comprehensive
resource for investigating the structure and function of experimentally
determined post-translational modifications in man and mouse. *Nucleic Acids
Research, 40*(D1), D261-D270. https://doi.org/10.1093/nar/gkr1122

Maier, B. D., Petursson, B., Lussana, A., & Petsalaki, E. (2025). Data-driven
extraction of human kinase-substrate relationships from omics datasets.
*Molecular & Cellular Proteomics, 24*(8), 100994.
https://doi.org/10.1016/j.mcpro.2025.100994

Needham, E. J., Parker, B. L., Burykin, T., James, D. E., & Humphrey, S. J.
(2019). Illuminating the dark phosphoproteome. *Science Signaling, 12*(565),
eaau8645. https://doi.org/10.1126/scisignal.aau8645

Umemura, A., He, F., Taniguchi, K., Nakagawa, H., Yamachika, S., Font-Burgada,
J., Zhong, Z., Subramaniam, S., Raghunandan, S., Duran, A., Linares, J. F.,
Reina-Campos, M., Umemura, S., Valasek, M. A., Seki, E., Yamaguchi, K., Koike,
K., Itoh, Y., Diaz-Meco, M. T., Moscat, J., & Karin, M. (2016). p62, upregulated
during preneoplasia, induces hepatocellular carcinogenesis by maintaining
survival of stressed HCC-initiating cells. *Cancer Cell, 29*(6), 935-948.
https://doi.org/10.1016/j.ccell.2016.04.006
