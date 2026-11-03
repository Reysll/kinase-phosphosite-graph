# ABSTRACT

More than ninety-five per cent of reported human phosphosites have no known
kinase. Because kinase-substrate associations depend on tissue and disease
state, adding tissue-specific measurements to a curated knowledge graph is an
appealing way to close that gap. This thesis tests whether it does.

Two heterogeneous graphs of 19,480 nodes were built over one shared node set,
identical except for co-phosphorylation edges computed from eighteen
hepatocellular carcinoma samples in one and eighteen adjacent non-tumour
samples in the other. Prediction was evaluated under random-walk and spectral
embeddings.

Adding tissue context changes the predicted ranking measurably. It does not
survive validation. A degree-preserving rewiring of the added edges reproduces
96 per cent of trial ranks exactly, seed variation exceeds the context effect,
a substrate-count baseline reaches a median rank of 25.0 against the best
model's 74.0, and kinase identity explains 99.97 per cent of rank variance
across 3,228 sites. The cause is traced: graph degree is 95.5 per cent pathway
clique membership, a defect in the spectral embedding promoted degree into a
third of its dimensions, and the ranking is degree-ordered at a Spearman
correlation of -0.9995.

Three outputs survive: a verified repair of that defect, a control suite that
falsified the project's own direction, and one validation candidate, SQSTM1
T269 and S272, with its weaknesses quantified.

**Keywords:** kinase-substrate prediction, heterogeneous graph, spectral
embedding, degree bias, negative result
