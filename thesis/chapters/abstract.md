# ABSTRACT

More than 95% of human phosphosites have no known kinase. Because
kinase-substrate associations depend on tissue and disease state, adding
tissue-specific measurements to a curated graph is an appealing way
to close that gap. This thesis builds that resource and the means to judge it.

Experiment 1 builds a curated network of 13,317 nodes and extends it with
liver co-phosphorylation edges into three context networks. Experiment 2
rebuilds it as two graphs of 19,480 nodes over one shared node set, identical
except for co-phosphorylation edges from 18 hepatocellular carcinoma samples in
one and 18 adjacent non-tumor samples in the other, retaining all 14,596
curated labels and repeating byte-identically. A spectral embedding defect is
then diagnosed and repaired: the normalized Laplacian of a graph with C
components has a C-dimensional null space, and discarding one eigenvector
instead of C shipped node degree as a third of the embedding. The repair takes
a seed control from 423 of 432 kinases to zero.

Every result is held to a validation framework of a seed control, a
degree-preserving null and annotation-count and degree baselines. Applied to
Experiment 1, it establishes that the added context edges acted through node
degree and not through which sites they connect, the reason for Experiment 2.
A three-test pipeline of kinase-activity inference, an expression
filter and a rank shift nominates one phosphosite pair, SQSTM1 T269 and
S272, as a laboratory candidate, with its three measured weaknesses.

**Keywords:** kinase-substrate prediction, heterogeneous graph, spectral
embedding, validation, reproducibility
