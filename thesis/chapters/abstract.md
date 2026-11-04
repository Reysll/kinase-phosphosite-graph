# ABSTRACT

More than 95% of reported human phosphosites have no known kinase. Because
kinase-substrate associations depend on tissue and disease state, adding
tissue-specific measurements to a curated knowledge graph is an appealing way
to close that gap. This thesis builds that resource and the means to judge it.

Two heterogeneous graphs of 19,476 nodes are constructed in one pass over a
shared node set, identical except for co-phosphorylation edges computed from
18 hepatocellular carcinoma samples in one and 18 adjacent non-tumor samples
in the other. The build retains all 14,596 curated labels, passes its
referential-integrity audit and repeats byte-identically. A defect in the
spectral embedding is then diagnosed and repaired: the normalized Laplacian of
a graph with C connected components has a C-dimensional null space, and
discarding one eigenvector rather than C shipped the square root of node
degree as a third of the embedding. The repair takes a pipeline-level seed
control from 423 of 432 kinases flagged to zero.

Every result is held to a validation framework of a seed control, a
degree-preserving null, and annotation-count and degree baselines. Applied to
the original pipeline, it establishes that the added context edges acted
through node degree rather than through which sites they connect, which is why
the rebuild and the repair were needed.

A three-test pipeline of kinase-activity inference, an expression-detection
filter and a healthy-versus-cancer rank shift nominates one phosphosite pair,
SQSTM1 T269 and S272, as a laboratory candidate, with its three measured
weaknesses stated.

**Keywords:** kinase-substrate prediction, heterogeneous graph, spectral
embedding, validation, reproducibility
