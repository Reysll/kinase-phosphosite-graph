# ABSTRACT

Protein kinases control cell signaling by phosphorylating specific sites on
their substrates, yet more than 95% of known human phosphosites have no
assigned kinase, and curated databases concentrate on a small set of
well-studied kinases, a bias known as the streetlight effect. Because kinase
activity depends on tissue and disease state, this thesis asks three questions.
Does adding liver cancer co-phosphorylation to a heterogeneous graph of curated
kinase-substrate, phosphatase, pathway and protein interaction evidence change
which kinases are predicted for a phosphosite? Does any change survive controls
that separate biological signal from structural artifact? Can the result
nominate candidates an experimental collaborator can test?

To the first question, yes. A classifier over node embeddings ranks candidate
kinases at each site, and between two graphs of 32,523 nodes built from the 165
tumor and 165 normal samples of the CoPheeMap hepatocellular carcinoma cohort,
identical except for their co-phosphorylation edges, a kinase's rank at a site
changes by a median of 12 ranks against a seed control of zero.

To the second, not in the first experiment and only for a minority of kinases
in the second. A curated network and three liver-context variants built from 18
tumor and 18 adjacent samples, evaluated by leave-one-out over 420 kinases and
6,909 trials, produced apparent improvements including a necroptosis kinase
cluster that a degree-preserving null reproduced, and the ranking was traced to
node degree through pathway cliques and a spectral embedding defect, since
repaired. In the second experiment a decomposition of the classifier's score
showed that features depending only on the kinase carried 99.3% of the variance
across kinases at a site in a 500-site sample, so the final model uses only
pair features, the cosine similarity of kinase and site embeddings and the
Kinase Library motif percentile. It places 261 of the 299 detected kinases in
some site's top 10 and ranks held-out known pairs at a median of 25 of 299.
Against 50 degree-preserving nulls, 23 kinases shift beyond every null by
margins of 1 to 5 ranks. A baseline that ranks kinases by substrate count alone
still wins overall, at a median held-out rank of 13.0 against 25.0, and loses
where annotation is sparse.

To the third, yes at three levels, with the dependence of each on the model
stated: 1,854 differential phosphosites that use no graph and no model, 102
candidate kinase and site pairs that are direction-specific and, where their
protein was measured, not explained by its abundance, and 23 candidate
kinases. The contributions are a validation framework that exposes degree and
fixed-ordering artifacts, a
repaired spectral embedding and a site-specific pair-only model with its
candidate lists.

**Keywords:** kinase-substrate prediction, heterogeneous graph, liver cancer,
phosphoproteomics, validation
