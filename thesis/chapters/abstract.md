# ABSTRACT

Protein kinases control cell signaling by phosphorylating specific sites on
their substrates, yet more than 95% of known human phosphosites have no
assigned kinase. Curated databases also concentrate on a small set of
well-studied kinases, a bias known as the streetlight effect, so prediction
methods trained on them perform worst where knowledge is most needed. Because
kinase activity depends on tissue and disease state, this thesis asks whether
adding liver cancer phosphoproteomics to a curated network improves
kinase-substrate prediction, and builds the controls needed to answer that
question reliably.

Proteins and phosphosites are represented as nodes of a heterogeneous graph
that combines curated kinase-substrate, phosphatase, pathway and protein
interaction evidence with co-phosphorylation edges from 18 hepatocellular
carcinoma and 18 adjacent non-tumor samples. Node embeddings feed a classifier
that ranks candidate kinases for each site, evaluated by leave-one-out over 420
kinases and 6,909 trials and stratified by how well studied each kinase is.

In Experiment 1, a curated network of 13,317 nodes and three liver-context
variants appeared to improve rankings, including an apparent necroptosis kinase
cluster. Experiment 2 rebuilt it as two graphs of 19,480 nodes differing only
in co-phosphorylation. Three tests of kinase activity, liver expression and
rank shift nominate SQSTM1 T269 and S272 for validation. The main contribution is a reproducible pipeline and
a validation framework that separates real context effects from structural
artifacts.

**Keywords:** kinase-substrate prediction, heterogeneous graph, liver cancer,
phosphoproteomics, validation
