# CHAPTER II: BACKGROUND AND RELATED WORK

> Updated 2026-11-03 to match the final story. Every citation was verified
> against a publisher or PubMed Central record; the status of each, with its
> DOI or accessible link, is recorded in `thesis/references.md`. In-text
> citations follow APA 7. No citation is guessed. One source remains
> unresolved and is deliberately **not** cited, the liver dataset, whose
> originating study could not be identified; it is described by its contents
> instead. The protein-interaction source was unattributable in the October
> draft and is now identified as STRING, on the evidence given in Section
> 3.2. Sections 2.5.2, 2.5.3, 2.8 and 2.9 were rewritten in this revision,
> because the October text asserted two properties of spectral embedding that
> the results in Chapter V contradict.

## 2.1 Protein Phosphorylation and Kinase Signaling

Protein phosphorylation is the reversible attachment of a phosphate group to a
specific amino acid residue, most often serine, threonine, or tyrosine. The
reaction is catalyzed by protein kinases and reversed by protein phosphatases.
Because adding a phosphate changes the local charge and shape of a protein, it
can switch enzymatic activity on or off, create or destroy a binding surface for
another protein, or mark a protein for degradation. Phosphorylation is therefore
one of the principal mechanisms by which cells transmit information from the
membrane to the nucleus and by which they respond to stress, growth signals, and
damage.

Two properties of this system matter for the computational problem addressed in
this thesis. First, phosphorylation is **site-specific**: a single protein may
carry many phosphorylation sites, and different sites on the same protein can be
controlled by different kinases and produce different functional outcomes. The
prediction target is therefore a kinase-to-site relationship, not a
kinase-to-protein relationship. Second, phosphorylation is **context-dependent
and transient**: which kinase acts on a given site depends on the tissue, the
cell state, and the presence of disease. A kinase-substrate relationship
observed in one cellular context does not necessarily hold in another.

The set of human protein kinases, collectively the kinome, comprises roughly 500
enzymes. Dysregulation of kinase signaling is a recurring feature of cancer, and
kinases are among the most successfully drugged protein families, which makes
the identification of disease-relevant kinase-substrate relationships
translationally important as well as biologically interesting.

## 2.2 The Annotation Gap and the Streetlight Effect

Although high-throughput mass spectrometry has catalogued hundreds of thousands
of human phosphorylation sites, the enzyme responsible for most of them is
unknown. Deznabi et al. (2020) state that "more than 95% of the reported human
phosphosites have no known kinases". The gap is not merely large, it
is also **structurally uneven**. Maier et al. (2025) report that approximately
150 kinases have no known substrates at all, and that roughly 80% of annotated
phosphosites are attributed to just 20% of kinases.

This imbalance produces a self-reinforcing bias often called the streetlight
effect: well-studied kinases accumulate more annotations, which makes them
easier to study further, while understudied kinases remain dark. For machine
learning the consequence is direct. A model trained on existing annotations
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

**DEPOD** catalogues human phosphatase-substrate relationships, supplying the
dephosphorylation counterpart to the kinase annotations (Damle & Köhn, 2019).

**MSigDB** and **PTMsigDB** provide pathway membership at the protein level and
at the post-translational-modification site level respectively, allowing
proteins or sites that participate in the same biological process to be linked
(Krug et al., 2019; Liberzon et al., 2011). The MSigDB export used here is a
curated collection whose largest contributors are Reactome, BioCarta, the
Pathway Interaction Database and KEGG; the Reactome sets are the single largest
block (Milacic et al., 2024).

**STRING** supplies physical and high-confidence functional associations
between proteins, and since 2026-11-03 also supplies the identifier map from
Ensembl protein identifiers to gene symbols (Szklarczyk et al., 2023). The
interaction file's provenance was recorded as unknown in the October draft of
this chapter. It is now established from the file itself, which carries
STRING's own human Ensembl identifier format and a confidence score bounded
below at 701, and Section 3.2 gives the evidence.

**PTMcode2** provides evidence of co-evolution between modification sites, which
captures functional coupling not visible in interaction or pathway data
(Minguez et al., 2015).

These resources are complementary rather than redundant: each supplies a
different kind of evidence about how proteins and sites relate, which is the
premise of the heterogeneous graph described in Chapter III.

## 2.4 Computational Approaches to Kinase-Substrate Prediction

Existing methods for predicting which kinase acts on which site fall broadly
into three families.

### 2.4.1 Sequence-Based Methods

The earliest and still most widely used approaches learn the amino acid motif
surrounding sites phosphorylated by a given kinase, then scan candidate sites
for matches to that motif. Motif-based scoring is fast, interpretable, and
effective for kinases with sharply defined specificity. Its limitations are
twofold. Many kinases share highly similar motifs, so sequence alone cannot
distinguish family members, and a motif model requires enough known substrates
to be estimated in the first place, which excludes exactly the understudied
kinases that matter most.

### 2.4.2 Structure-Based Methods

Structure-aware approaches model the physical compatibility between a kinase
catalytic domain and a candidate substrate peptide. These methods can in
principle generalize to kinases with few known substrates, since they rely on
structural rather than statistical evidence. They are limited by the
availability and accuracy of structural models and by the computational cost of
modelling every kinase-site pair.

### 2.4.3 Network-Based Methods

Network methods represent proteins, sites, and their relationships as a graph
and predict kinase-substrate links from graph structure. The rationale is that
a kinase is more likely to act on a site if the two are close in a network of
pathway membership, physical interaction, co-expression, or co-evolution, even
when sequence similarity is uninformative. This family is the one extended in
this thesis. Its appeal is that it naturally accommodates heterogeneous evidence
and can be made context-specific by changing the graph. Its risk, documented in
Chapter V, is that graph structure encodes connectivity as well as biology, and
a model may learn the former while appearing to learn the latter.

Methods that explicitly target understudied kinases have also been proposed.
DeepKinZero (Deznabi et al., 2020) uses zero-shot learning to transfer
information to kinases with no training substrates, an approach
motivated by the same annotation imbalance that motivates the stratified
modeling in this thesis.

## 2.5 Graph Representation Learning

Converting a graph into fixed-length vectors suitable for a downstream
classifier is the central modelling step in network-based prediction. Two
families are compared in this work.

### 2.5.1 Random-Walk Embeddings

DeepWalk (Perozzi et al., 2014) and node2vec (Grover & Leskovec, 2016)
generate sequences of nodes by random walks over the graph and then apply a word
embedding model, treating node sequences as sentences. Nodes that frequently
co-occur in walks receive similar vectors. node2vec adds two parameters, `p` and
`q`, that bias walks toward breadth-first or depth-first exploration; with
`p = q = 1` the procedure reduces to DeepWalk. Random-walk embeddings capture
local neighbourhood structure well and scale to large graphs.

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
methods have a long history in clustering and dimensionality reduction (Ng et
al., 2002; Shi & Malik, 2000; von Luxburg, 2007).

The degree normalization is frequently described, including in the October
draft of this chapter and in this project's own source comments, as making
spectral embedding a natural remedy for the degree sensitivity of random-walk
methods. That description is correct only for the **non-trivial** eigenvectors,
and the qualifier is not a technicality. It is the subject of a defect
diagnosed in Section 4.2.3 and of the principal mechanism reported in Section
5.6.

The reason is the null space. The normalized Laplacian is positive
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
given the graph, which is often cited as an advantage over random-walk methods
and was so cited in the October draft. That holds for eigenvectors with
distinct eigenvalues. Any orthonormal basis of a degenerate eigenspace is an
equally valid answer, so when C exceeds one and the solver is given no room
above the null space, the basis it returns depends on its starting vector. The
embedding is then as seed-dependent as node2vec, for a different reason.
Section 5.10 measures this on a real graph and Section 4.2.3 gives the repair.

Finally, because only the leading eigenvectors are retained, spectral embedding
represents **global** community structure rather than local neighbourhood
detail. Section 5.6.3 reports the consequence on these graphs: when enough
edges are added that the spectral gap closes, the low-frequency structure
becomes nearly degenerate and site-level coordinates collapse toward a common
vector.

### 2.5.3 Degree Bias as a Known Failure Mode

Degree bias in graph embeddings is a recognized issue, and the standard
diagnostic is to compare a model against a null graph in which degrees are
preserved but edges are rewired. If performance survives randomization, the
model is responding to the degree sequence rather than to the specific pattern
of connections. This thesis applies that diagnostic directly in Chapter V,
using double-edge-swap randomization that preserves each node's degree exactly.

Three points about the diagnostic are worth stating in advance, because this
thesis is largely an account of what it returned.

The diagnostic is cheap and decisive. One rewiring plus one rerun costs the
same as the result it tests, and on the data here it returned 95.8 to 96.2 per
cent identical ranks, which is not a borderline outcome requiring careful
interpretation.

It is also not a substitute for asking what degree **is**. In a graph built by
expanding pathway memberships into cliques, a node's degree is close to a count
of how many annotated pathways it belongs to, so degree bias and annotation
bias are the same bias wearing two names. Section 5.6.2 reports that 95.5 per
cent of the degree of a candidate kinase in these graphs comes from one
relation, pathway co-membership.

And a degree-preserving null is a strong control, strong enough that it removes
any effect acting through connectivity whether or not that effect is
biological. Section 6.5 states that as a threat to the validity of the negative
result reported here, rather than leaving it for a reader to raise.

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

The liver cancer measurements used here provide protein and phosphoprotein
abundance for hepatocellular carcinoma tumor tissue and adjacent non-tumor
tissue, across 18 tumor and 18 control samples. The measurements come from the
integrated proteogenomic characterization of HBV-related hepatocellular
carcinoma reported by Gao et al. (2019), whose published cohort is 159
patients. The workbook used here is a processed subset of eighteen tumor and
eighteen control samples, and the basis on which those pairs were selected is
not recorded in the project. Section 3.2 gives the full description of the file
as received.

## 2.7 Inferring Kinase Activity from Phosphoproteomics

A complementary question to kinase-substrate prediction is kinase **activity**
inference: given measured changes in phosphorylation across conditions, which
kinases appear more or less active? Kinase-Substrate Enrichment Analysis (KSEA)
answers this by testing whether the known substrates of a kinase are
collectively shifted relative to the global distribution of changes (Wiredja
et al., 2017). The score takes the form

$$\text{score} = \frac{(\bar{s} - \bar{p})\sqrt{m}}{\delta}$$

where `s̄` is the mean log fold-change of the kinase's substrates, `p̄` the
global mean, `m` the number of substrates observed, and `δ` the global standard
deviation. The `√m` term in the numerator rewards larger substrate sets through
a smaller standard error.

KSEA and network-based ranking answer different questions. Ranking asks which
kinase is structurally most plausible for a given site; KSEA asks which kinases
show coordinated substrate-level change. Whether the two nominate the same
kinases was computed directly rather than assumed, over the 64 kinases both
methods can score, comparing the 12 kinases significant under two-tailed KSEA
against the kinases the predict-all pass ranks highest by median rank.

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

Two design requirements follow and both were violated by the first version of
the baseline built for this project. A baseline must be given the same
information the model has, not more: counting substrates over all known edges
rather than over the model's training edges gave the first version a 2.11-fold
advantage. And it must rank the same candidate set, since a model that scores
415 kinases and a baseline that scores 420 are not answering the same question.
Section 4.8.3 records both corrections.

**Seed controls.** A fourth aspect, absent from most reported evaluations
including this project's own for most of its duration, is scoring the same
input twice under two random seeds. Where an embedding is stochastic, this is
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
and they are the gap this thesis addresses. Whether the apparent benefit of
adding context to a biological graph reflects the biological content of the
added edges or merely their effect on connectivity. And whether a model built
this way outperforms the annotation prior it inherits from its own training
labels.

The work answers both, and the answers are negative. A heterogeneous
protein-phosphosite network is built from six curated resources and extended
with liver cancer phosphoproteomic co-phosphorylation, in two graphs that share
one node set and differ only in which samples their correlation edges come
from. Kinase-substrate prediction is evaluated under two embedding families and
two evaluation regimes, and the resulting claims are then tested against a
degree-preserving null, a seed control, an annotation-count baseline and a
variance decomposition over sites. The context effect does not survive the
null, the models do not beat the baseline, and the mechanism connecting those
two outcomes is traced to pathway clique expansion by way of a defect in the
spectral embedding.

Chapter III describes the data and graph construction.

## References Cited in This Chapter

The full verification record, including every DOI and PMC identifier, is in
`thesis/references.md`. The sources cited above are Damle and Köhn (2019),
Deznabi et al. (2020), Gao et al. (2019), Grover and Leskovec (2016), Hornbeck
et al. (2012), Krug et al. (2019), Liberzon et al. (2011), Milacic et al.
(2024), Minguez et al. (2015), Ng et al. (2002), Perozzi et al. (2014), Shi and
Malik (2000), Szklarczyk et al. (2023), von Luxburg (2007) and Wiredja et al.
(2017). All are verified. Ng et al.
(2002) predates DOI assignment for its proceedings and is cited with a freely
accessible publisher link, which is flagged in the verification record.
