# ABSTRACT

Protein kinases control cell signaling by phosphorylating specific sites on
their substrates, yet more than 95% of known human phosphosites have no
assigned kinase, and curated databases concentrate on a small set of
well-studied kinases, a bias known as the streetlight effect. Because kinase
activity depends on tissue and disease state, this thesis asks whether liver
cancer co-phosphorylation, added to a heterogeneous graph of curated
kinase-substrate, phosphatase, pathway and protein interaction evidence,
changes which kinases are predicted for a phosphosite, and whether any change
survives controls that separate biological signal from structural artifact.

A classifier over node embeddings ranks candidate kinases at each site. In Experiment 1, a curated network and three liver-context variants
built from 18 tumor and 18 adjacent samples were evaluated by leave-one-out
over 420 kinases and 6,909 trials. Their apparent improvements, including a necroptosis kinase cluster, were reproduced by a degree-preserving null, and the ranking was traced to node degree through pathway cliques and a spectral embedding defect, since repaired.

Experiment 2 built two graphs of 32,523 nodes from the 165 tumor and 165
normal samples of the CoPheeMap hepatocellular carcinoma cohort, identical
except for their co-phosphorylation edges. A decomposition of the classifier's
score showed that features depending only on the kinase carried 99.3% of the variance across kinases at a site in a 500-site sample of the cancer graph, so the final model uses only pair features,
the cosine similarity of kinase and site embeddings and the Kinase Library
motif percentile. It places 261 of the 299 detected kinases in some site's top
10 and ranks known kinase-site pairs at a median of 25 of 299. Against 50
degree-preserving nulls, 23 kinases shift between the healthy and the cancer
graph beyond every null, by margins of 1 to 5 ranks, and comparing three feature designs shows that such lists depend on the design. At SQSTM1 S272, up 1.58 log2 units in tumor, CDKL5 ranks third and shows the highest inferred kinase activity.

The contributions are a validation framework that exposes degree and
fixed-ordering artifacts, a repaired spectral embedding, a site-specific
pair-only model with its candidate kinases and 1,854 differential phosphosites.

**Keywords:** kinase-substrate prediction, heterogeneous graph, liver cancer,
phosphoproteomics, validation
