# ABSTRACT

More than ninety-five per cent of reported human phosphorylation sites have no
known kinase, and the annotations that do exist concentrate on a minority of
well-studied kinases. Because kinase-substrate associations depend on tissue and
disease state, adding tissue-specific measurements to a curated knowledge graph
is an appealing way to close that gap. This thesis tests whether it works.

Two heterogeneous graphs of proteins and phosphosites were built over one shared
node set of 19,480 nodes from six curated resources, retaining all 14,596 known
kinase-substrate labels. The graphs are identical except for their
co-phosphorylation edges, which are computed from eighteen hepatocellular
carcinoma samples in one graph and eighteen adjacent non-tumour samples in the
other. Node embeddings were computed by random-walk and spectral methods, pair
features were formed from kinase and site vectors, and a logistic regression was
trained on known associations and evaluated both by leave-one-out and by a
complete predict-all pass.

Adding tissue context changes the predicted ranking measurably. It does not
survive validation. A degree-preserving rewiring of the added edges reproduces
95.8 to 96.2 per cent of trial ranks exactly and all of the one biologically
coherent cluster the pipeline had produced. Random-seed variation exceeds the
context effect. A baseline ranking kinases by substrate count alone reaches a
median rank of 25.0 against the best model's 74.0. Kinase identity accounts for
99.97 per cent of the variance in a kinase's rank across 3,228 sites. The cause
is traced in full: graph degree is 95.5 per cent pathway clique membership, a
defect in the spectral embedding promoted degree into a third of its dimensions,
and the resulting ranking is degree-ordered at a Spearman correlation of
-0.9995.

Three outputs survive. A diagnosis and repair of that embedding defect, verified
by a seed control falling from 423 flagged kinases to zero. A control suite that
falsified the project's own published direction. And one validation candidate,
the phosphosite pair SQSTM1 T269 and S272, nominated with its weaknesses
quantified, alongside 1,548 differential phosphosites computed independently of
the graph.

**Keywords:** kinase-substrate prediction, heterogeneous graph, spectral
embedding, degree bias, negative result, hepatocellular carcinoma,
phosphoproteomics
