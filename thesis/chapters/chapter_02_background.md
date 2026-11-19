# CHAPTER II: BACKGROUND AND RELATED WORK

## 2.1 Protein Phosphorylation and Kinase Signaling

Protein phosphorylation is the reversible attachment of a phosphate group to a
specific amino acid residue, most often serine, threonine or tyrosine. The
reaction is catalyzed by protein kinases and reversed by protein phosphatases.
Because adding a phosphate changes the local charge and shape of a protein, it
can switch enzymatic activity on or off, create or destroy a binding surface for another protein or mark a protein for degradation. Phosphorylation is therefore
one of the principal mechanisms by which cells transmit information from the
membrane to the nucleus and by which they respond to stress, growth signals and damage.

Two properties of this system matter for the computational problem addressed in
this thesis. First, phosphorylation is **site-specific**: a single protein may
carry many phosphorylation sites, and different sites on the same protein can be
controlled by different kinases and produce different functional outcomes. The
prediction target is therefore a kinase-to-site relationship, not a
kinase-to-protein relationship. Second, phosphorylation is **context-dependent
and transient**: which kinase acts on a given site depends on the tissue, the cell state and the presence of disease. A kinase-substrate relationship
observed in one cellular context does not necessarily hold in another.

The set of human protein kinases, collectively the kinome, comprises roughly 500 enzymes (Manning et al., 2002). Dysregulation of kinase signaling is a recurring feature of cancer, and
kinases are among the most successfully drugged protein families, which makes
the identification of disease-relevant kinase-substrate relationships
translationally important as well as biologically interesting.

## 2.2 The Annotation Gap and the Streetlight Effect

Although high-throughput mass spectrometry has cataloged hundreds of thousands
of human phosphorylation sites, the enzyme responsible for most of them is
unknown. Deznabi et al. (2020) state that "more than 95% of the reported human
phosphosites have no known kinases" (p. 3652). The gap is large and **structurally uneven**. Maier et al. (2025) report that about 80% of annotated
phosphosites are attributed to just 20% of kinases and that about 150 kinases
have no known substrate.

This imbalance produces a self-reinforcing bias often called the streetlight
effect: well-studied kinases accumulate more annotations, which makes them
easier to study further, while understudied kinases remain dark. This imbalance directly affects machine learning. A model trained on existing annotations
inherits the imbalance, and an evaluation built from the same annotations
rewards a model for performing well on kinases that were already well
characterized. Chapter V returns to this point with a quantitative
demonstration: in the evaluation set used here, 85.2% of trials involve
well-annotated kinases, and a baseline that ranks candidates purely by how many
substrates they already have does not merely compete with the trained models,
it beats all of them.

<!-- source: 5,872 of 6,894 trials are in the rich substrate-count category,
     thesis/analysis/out/null_compare.txt; baseline in
     thesis/analysis/out/popularity_baseline.txt -->

## 2.3 Resources for Kinase-Substrate Annotation

Several curated resources supply the evidence integrated in this work.

**PhosphoSitePlus** is the principal source of experimentally determined
kinase-substrate associations and of phosphorylation site definitions
(Hornbeck et al., 2012). Its curated kinase-substrate table provides
the positive labels used throughout this thesis.

**DEPOD** catalogs human phosphatase-substrate relationships, supplying the
dephosphorylation counterpart to the kinase annotations (Damle & Köhn, 2019).

**MSigDB** and **PTMsigDB** provide pathway membership at the protein level and
at the post-translational-modification site level respectively, allowing
proteins or sites that participate in the same biological process to be linked
(Krug et al., 2019; Liberzon et al., 2011). The MSigDB export used here is a curated collection whose largest
contributors, counted from the export, are Reactome (Milacic et al., 2024),
BioCarta, the Pathway Interaction Database and KEGG; the Reactome sets are the
single largest block.

**STRING** supplies physical and high-confidence functional associations
between proteins, and also supplies the identifier map from Ensembl protein
identifiers to gene symbols (Szklarczyk et al., 2023). The interaction file is
identified as STRING from its own contents, which carry STRING's human Ensembl
identifier format and a confidence score bounded below at 701. Section 3.3
gives the evidence.

**PTMcode2** provides evidence of co-evolution between modification sites, which
captures functional coupling not visible in interaction or pathway data
(Minguez et al., 2015).

These resources are complementary, not redundant: each supplies a
different kind of evidence about how proteins and sites relate, which is the
premise of the heterogeneous graph described in Chapter III.

## 2.4 Computational Approaches to Kinase-Substrate Prediction

Existing methods for predicting which kinase acts on which site fall broadly
into three families.

### 2.4.1 Sequence-Based Methods

The earliest and still most widely used approaches learn the amino acid motif
surrounding sites phosphorylated by a given kinase, then scan candidate sites
for matches to that motif. Motif-based scoring is fast, interpretable and effective for kinases with sharply defined specificity. Its limitations are
twofold. Many kinases share highly similar motifs, so sequence alone cannot
distinguish family members, and a motif model requires enough known substrates
to be estimated in the first place, which excludes the understudied kinases this thesis is concerned with.

The Kinase Library (Johnson et al., 2023; Yaron-Barir et al., 2024) removes the
second limitation for most of the kinome. It measures the intrinsic substrate
preference of each human serine/threonine and tyrosine kinase on synthetic
peptide libraries, independently of any curated substrate list, and scores a
site sequence by where it falls in the distribution of scores of that kinase
over a reference phosphoproteome. A motif score of this kind says which kinases
could phosphorylate a site and is silent about which do in a given tissue,
which is the part a context network is meant to supply. Experiment 2 uses it as
a feature.

### 2.4.2 Structure-Based Methods

Structure-aware approaches model the physical compatibility between a kinase
catalytic domain and a candidate substrate peptide. These methods can in
principle generalize to kinases with few known substrates, since they rely on
structural and not statistical evidence. They are limited by the
availability and accuracy of structural models and by the computational cost of
modeling every kinase-site pair.

### 2.4.3 Network-Based Methods

Network methods represent proteins, sites and their relationships as a graph
and predict kinase-substrate links from graph structure. The rationale is that
a kinase is more likely to act on a site if the two are close in a network of
pathway membership, physical interaction, co-expression or co-evolution, even
when sequence similarity is uninformative. This family is the one extended in
this thesis. Its appeal is that it naturally accommodates heterogeneous evidence
and can be made context-specific by changing the graph. Its risk, documented in
Chapter V, is that graph structure encodes connectivity as well as biology, and
a model may learn the former while appearing to learn the latter.

Methods that explicitly target understudied kinases have also been proposed.
DeepKinZero (Deznabi et al., 2020) uses zero-shot learning to transfer
information to kinases with no training substrates, an approach
motivated by the same annotation imbalance that motivates the stratified modeling in this thesis.

The closest precedent for using co-phosphorylation to assign kinases is CoPheeMap (Jiang et al., 2025). Jiang et al. trained a machine learning model on phosphoproteomic data from eleven cancer types, hepatocellular carcinoma among them, to predict which phosphosite pairs are co-regulated, and the resulting network connects 26,280 phosphosites. A second model, CoPheeKSA, predicts 24,015 associations between 9,399 phosphosites and 104 serine/threonine kinases. This thesis differs from that work in four respects. It places co-phosphorylation in a heterogeneous graph beside curated kinase-substrate, phosphatase-substrate, pathway and protein interaction evidence. It builds a tumor and a normal graph on one shared node set and tests each kinase's shift between them against degree-preserving nulls. It ranks 299 kinases, tyrosine kinases among them, where CoPheeKSA covers 104 serine/threonine kinases. It is restricted to liver cancer, using the hepatocellular carcinoma data released with that study (Z. Shi, 2024).

## 2.5 Graph Representation Learning

Converting a graph into fixed-length vectors suitable for a downstream
classifier is the central modeling step in network-based prediction. Two
families are compared in this work.

### 2.5.1 Random-Walk Embeddings

DeepWalk (Perozzi et al., 2014) and node2vec (Grover & Leskovec, 2016)
generate sequences of nodes by random walks over the graph and then apply a word
embedding model, treating node sequences as sentences. Nodes that frequently
co-occur in walks receive similar vectors. node2vec adds two parameters, `p` and
`q`, that bias walks toward breadth-first or depth-first exploration; with
`p = q = 1` the procedure reduces to DeepWalk. Random-walk embeddings capture
local neighborhood structure well and scale to large graphs.

Their central weakness for this application is **degree sensitivity**.
High-degree nodes appear in a disproportionate share of random walks, so their
embeddings become central in the resulting vector space. In a kinase-substrate
graph the highest-degree kinases are precisely the best-annotated ones, so the
embedding amplifies the annotation bias the method is intended to overcome.
Chapter V documents this effect empirically and also shows that random-walk
embeddings carry a second, less widely discussed problem: substantial
instability with respect to the random seed.

### 2.5.2 Spectral Embeddings

Spectral embedding derives coordinates from the eigenvectors of a graph
Laplacian. Using the symmetric normalized Laplacian

$$L = I - D^{-1/2} A D^{-1/2}$$

where `A` is the adjacency matrix and `D` the diagonal degree matrix, each row
and column of `A` is scaled by the inverse square root of the corresponding
node's degree. The eigenvectors associated with the smallest non-trivial
eigenvalues encode the coarse community structure of the graph. Spectral
methods have a long history in clustering and dimensionality reduction (Ng et al., 2002; J. Shi & Malik, 2000; von Luxburg, 2007).

The degree normalization is frequently described as making spectral embedding a
natural remedy for the degree sensitivity of random-walk methods. That description is correct only for the **non-trivial** eigenvectors,
and the qualifier is not a technicality. It is the subject of a defect
diagnosed in Section 4.2.3 and of the principal mechanism reported in Section
5.6.

The null space explains this. The normalized Laplacian is positive
semi-definite and its smallest eigenvalue is always zero, with multiplicity
equal to the number of connected components C of the graph. Those C
eigenvectors carry no community structure: restricted to a single component,
each is a scalar multiple of the square root of the degree vector. An
implementation that requests the lowest few eigenvectors must therefore discard
C of them, not one. Discarding one is correct only when the graph is connected,
and biological graphs assembled from heterogeneous sources frequently are not.
When C is large, the retained coordinates are substantially a rescaling of the
degree sequence, which inverts the property the method was chosen for.

A second consequence concerns determinism. Spectral embedding is deterministic
given the graph, which is often cited as an advantage over random-walk
methods. That holds for eigenvectors with distinct eigenvalues. Any orthonormal basis of a degenerate eigenspace is an
equally valid answer, so when C exceeds one and the solver is given no room
above the null space, the basis it returns depends on its starting vector. The
embedding is then as seed-dependent as node2vec, for a different reason.
Section 4.2.3 measures this on real graphs and gives the repair.

Finally, because only the leading eigenvectors are retained, spectral embedding
represents **global** community structure instead of local neighborhood
detail. Section 5.6.1 reports the consequence on these graphs: when enough
edges are added that the spectral gap closes, the low-frequency structure
becomes nearly degenerate and site-level coordinates collapse toward a common
vector.

### 2.5.3 Degree Bias as a Known Failure Mode

Degree bias in graph embeddings is a recognized issue, and the standard
diagnostic is to compare a model against a null graph in which degrees are
preserved but edges are rewired. If performance survives randomization, the
model is responding to the degree sequence and not to the specific pattern
of connections. This thesis applies that diagnostic directly in Chapter V,
using double-edge-swap randomization that preserves each node's degree exactly.

Three points about the diagnostic matter here, because much of this thesis
reports what it returned.

The diagnostic is inexpensive and gives a clear answer. One rewiring plus one rerun costs the
same as the result it tests, and on the data here it returned 95.8 to 96.2% identical ranks, which is not a borderline outcome requiring careful
interpretation.

It does not by itself show what degree measures. In a graph built by
expanding pathway memberships into cliques, a node's degree is close to a count
of how many annotated pathways it belongs to, so in such a graph degree bias and annotation bias coincide. Section 5.6 reports that 95.5% of the degree of a candidate kinase in these graphs comes from one
relation, pathway co-membership.

A degree-preserving null is also strong enough to remove any effect acting
through connectivity, whether or not that effect is biological. Section 6.6 states that as a threat to the validity of the findings
reported here.

Degree bias can also be addressed in the embedding itself. Residual2Vec
(Kojaku et al., 2021) learns an embedding of the structure a graph has in
excess of a random graph null, such as the configuration model that preserves
the degree sequence, so that the embedding does not simply reproduce degree.
It has a matrix factorization form and a stochastic form trained on random
walks, and both are tested in Experiment 2.

## 2.6 Context-Specific Biological Networks

A generic interaction network represents an average over cell types and
conditions. Because phosphorylation is context-dependent, a generic network may
mislead when applied to a particular tissue or disease. Context-specific network
construction addresses this by reweighting or filtering a generic network using
condition-specific measurements, most often transcriptomic or proteomic
abundance data.

A common approach is to add edges between molecular entities whose abundances
co-vary across samples from the condition of interest, on the assumption that
co-variation reflects shared regulation. This is the strategy adopted in
Chapter III, where phosphosite-level correlations computed from liver cancer
phosphoproteomics are added to the generic graph as new edges. The approach has
a known vulnerability that Chapter VI discusses at length: correlation edges add
connectivity as well as information, and if a model is sensitive to connectivity
alone then adding edges can appear to help for reasons unrelated to the biology
being encoded.

The liver cancer measurements of Experiment 1 provide protein and phosphoprotein
abundance for 18 tumor and 18 adjacent non-tumor samples of hepatocellular
carcinoma. They were provided by Dr. Marzieh Ayati, who selected and preprocessed
them before this work began and identified them as a subset of the cohort of
Gao et al. (2019), an integrated proteogenomic characterization of HBV-related
hepatocellular carcinoma that comprises 159 patients. Section 3.3 gives the full description of the file as
received. Experiment 2 uses the hepatocellular carcinoma data of the CoPheeMap study (Jiang et al., 2025), whose data availability statement gives the processed matrices as a Zenodo record (Z. Shi, 2024) and whose methods attribute them to the proteogenomic study of Gao et al. (2019). The release distributes phosphosite and protein measurements for 165 tumor and 165 normal samples and RNA-seq measurements for 159 of each; Section 3.3.2 describes it.

## 2.7 Inferring Kinase Activity from Phosphoproteomics

A complementary question to kinase-substrate prediction is kinase **activity**
inference: given measured changes in phosphorylation across conditions, which
kinases appear more or less active? Kinase-Substrate Enrichment Analysis (KSEA)
answers this by testing whether the known substrates of a kinase are
collectively shifted relative to the global distribution of changes (Wiredja
et al., 2017). The score takes the form

$$\text{score} = \frac{(\bar{s} - \bar{p})\sqrt{m}}{\delta}$$

where `s̄` is the mean log fold-change of the kinase's substrates, `p̄` the
global mean, `m` the number of substrates observed and `δ` the global standard
deviation. The `√m` term in the numerator rewards larger substrate sets through
a smaller standard error.

KSEA and network-based ranking answer different questions. Ranking asks which
kinase is structurally most plausible for a given site; KSEA asks which kinases
show coordinated substrate-level change. Whether the two nominate the same
kinases was computed directly and not assumed, over the 64 kinases both
methods can score, comparing the 12 kinases significant under two-tailed KSEA
against the kinases the predict-all pass ranks highest by median rank (Table
2.1).

**Table 2.1.** Overlap between the kinases significant under two-tailed KSEA
and the kinases ranked highest by the Experiment 1 predict-all pass.

| Ranking cutoff | Ranking set | Overlap with KSEA | Expected by chance |
|---|---|---|---|
| top 10 | 3 | 0 | 0.56 |
| top 20 | 8 | 1 | 1.50 |
| top 50 | 19 | 3 | 3.56 |

The overlap is small, but it is almost exactly what random assignment would
produce, and a hypergeometric test finds no significant depletion at any cutoff
in either network examined. The correct statement is therefore narrower than it
might appear: the two methods **nominate few kinases in common, but no more
rarely than chance would predict**. Their apparent disagreement is a consequence
of both nominating small sets from a large candidate pool, not evidence that
they systematically disagree. Chapter V reports both sets.

## 2.8 Evaluation Practice and Its Pitfalls

Three aspects of evaluation design recur in this thesis.

**Leave-one-out evaluation.** Holding out a single known kinase-substrate edge
and asking the model to recover it is the standard protocol. It uses the
available annotations efficiently, which matters when positives are scarce.

**Leakage through representation.** When a graph embedding is computed on a
graph that still contains the edges being predicted, information about the
answer propagates into the node vectors even if the specific edge is removed
from the classifier's training set. Preventing this requires removing the target
edge type from the graph before embedding, not merely from the label set. The
implementation in this thesis does so, and Chapter IV documents the effect.

**Baselines.** A model that outperforms random guessing has not necessarily
learned anything useful, because the relevant comparison is against the
simplest method that exploits the same statistical structure. In a domain with
severe annotation imbalance, the natural trivial baseline is to rank candidates
by annotation count. Chapter V shows that this baseline beats every model
evaluated here on the global metric, which changes the interpretation of the
headline results rather than qualifying it.

Two design requirements follow, and both are easy to violate. A baseline must
be given the same information the model has, not more: counting substrates over
all known edges, instead of over the edges the model trains on, confers a
2.11-fold advantage. It must also rank the same candidate set, since a model
that scores 415 kinases and a baseline that scores 420 are not answering the
same question. Section 4.7.3 records how both are enforced.

**Seed controls.** A fourth aspect, absent from most reported evaluations and
from the evaluations reported here before the controls of Section 4.7 were
applied, is scoring the same input twice under two random seeds. Where an embedding is stochastic, this is
the only measurement that establishes a noise floor, and a reported effect
smaller than that floor is not a finding. Section 5.2 reports a case where the
noise floor was roughly 1.5 times the effect.

## 2.9 Summary and the Gap Addressed

Existing kinase-substrate prediction methods are predominantly context-free
and are biased toward well-annotated kinases. Network-based methods offer a
route to incorporating disease context by modifying graph structure. Spectral
embeddings are widely described as reducing the degree sensitivity of
random-walk methods, and Section 2.5.2 states the condition under which that
description holds.

Two questions have been less thoroughly examined than the methods themselves,
and they are the gap this thesis addresses: whether the apparent benefit of
adding context to a biological graph reflects the biological content of the
added edges or merely their effect on connectivity and whether a model built
this way outperforms the annotation prior it inherits from its own training
labels.

Both are addressed here. A heterogeneous
protein-phosphosite network is built from six curated resources and extended
with liver cancer phosphoproteomic co-phosphorylation, in two graphs that share
one node set and differ only in which samples their correlation edges come
from. Kinase-substrate prediction is evaluated under two embedding families and
two evaluation regimes, and the resulting claims are then tested against a
degree-preserving null, a seed control, an annotation-count baseline and a
variance decomposition over sites. In Experiment 1 the context effect does not
survive the null and the models do not beat the baseline, and the mechanism
connecting those two outcomes is traced to pathway clique expansion by way of a
defect in the spectral embedding. In Experiment 2, with the defect repaired,
one shared node set and features that carry no per-kinase constant, the
rankings become site-specific and a small set of kinases shifts between the
healthy and the cancer graph by more than fifty degree-preserving rewirings.

Chapter III describes the data and graph construction.
