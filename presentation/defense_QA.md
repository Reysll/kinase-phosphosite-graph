# Defense Q&A

Questions a computer science committee is likely to ask, with short answers. Every number is taken
from the thesis (HEAD 050f1a5); the section after each answer is where it comes from.

## 1. Is the model better than simply ranking the famous kinases?

The two experiments have to be kept apart. In Experiment 1, ranking kinases by their number of known
substrates, with no network and no model, reached a median adjusted rank of 25.0 against 74.0 for the
best model over 6,894 leave-one-out trials, and those models ran on the pipeline before its repair.
Experiment 2 did not rerun that baseline; it tested the same failure by asking whether the ranking
changes from site to site, and with each kinase's own coordinates as features only 27 of 299 kinases
ever reached a site's top 10 in the cancer graph, against 261 of 299 for the pair-only model.
Rerunning the popularity comparison on the repaired pipeline is listed as future work.

*Sections 5.5, 5.11 and 7.3.1.*

## 2. Why the 98th percentile for co-phosphorylation edges?

It was chosen from a comparison of eight edge rules. It gives each graph about 1.7 million
correlation edges, the same order as the 961,364 to 1,015,615 correlation edges of the Experiment 1
liver networks, while 12,834 normal and 12,968 tumor sites keep at least one correlation edge. One
step stricter, at the 99th percentile, about a thousand sites lose every correlation edge in the
healthy graph, and the 80th percentile used in Experiment 1 would keep about 17.0 million edges per
graph. The threshold is a percentile with no significance control, which the thesis reports as a
known defect.

*Sections 3.5.1 and 6.5.1, Table 3.8.*

## 3. Why a spectral embedding, and what was the repair?

In Experiment 1 the random-walk embedding, node2vec, moved the median adjusted rank by 17 ranks
between seeds against 7 between networks, so a single-seed comparison could not be read. The spectral
embedding uses the eigenvectors of the normalized Laplacian, and the original code discarded one null
vector where a graph with C connected components has C, so between a third and a half of the
embedding was the square root of node degree and the result changed with the seed. The repair asks
the solver for C + 33 vectors and discards one per component, which raises the median per-dimension
correlation across seeds from 0.0009 to 1.0000 with all 32 dimensions reproducible, and the seed
control flags 0 of 299 kinases in Experiment 2. One limitation remains: the solver returns only seven
of the fifteen null vectors of the Experiment 2 graphs.

*Sections 4.2.3, 5.2, 5.10 and 6.5.*

## 4. How do you know the known pairs did not leak into the model?

There are two guards. Every `phosphorylates` edge, the PhosphoSitePlus pairs the model is asked to
find, is removed from the graph before the embedding is fitted, so the coordinates cannot contain the
answer. Five-fold cross-validation by pair over the 1,407 known pairs gives held-out medians of 24 in
the healthy graph and 25 in the cancer graph, the same as training recovery, and 84% and 77% of
held-out pairs keep exactly their training rank, with none moving by more than 4. The folds hide
single pairs, however, so the other known kinases of the same site stay in training.

*Sections 4.3, 5.12.1 and 6.5.*

## 5. Why are the tumor shifts so small, and do they matter?

The margins over the strongest of fifty nulls are 1 to 5 ranks, and the largest median shift is 17
ranks, but a candidate improves at 34 to 60% of sites, so it is a consistent tendency over thousands
of sites. Most kinases move less between the two real graphs than between the healthy graph and a
rewiring, a median absolute median shift of 3 ranks against a median null maximum of 12, so a
candidate is a kinase whose shift its own degree-preserving nulls cannot reproduce. The margins are
upper bounds at fifty draws, and the eight candidates at a margin of one rank are the most exposed.
They are network observations and not activity calls; the strongest single case is CDKL5 at SQSTM1
S272.

*Sections 5.13, 6.4 and 6.5.*

## 6. CoPheeMap has 165 tumor and 165 normal samples, but Gao et al. report 159 patients. Which is it?

The phosphosite and protein tables each hold 165 tumor and 165 normal samples. The RNA-seq tables
hold 159 per condition, the patient count published by Gao et al. (2019), and all 159 RNA labels are
among the 165; the files do not explain the difference, and the thesis does not resolve it. The
correspondence between normal and tumor samples is not documented either: matching them by the
numbering of their labels gives nearly the same differential set as the unpaired test, 1,850 against
1,854 sites, and the correlations are computed within one condition, so they do not use the match.

*Sections 3.3.2, 6.5 and 7.3.5.*

## 7. How does this differ from CoPheeKSA?

Jiang et al. (2025) trained a machine learning model on phosphoproteomic data from eleven cancer
types to predict which phosphosite pairs are co-regulated, giving the CoPheeMap network of 26,280
phosphosites, and a second model, CoPheeKSA, predicts 24,015 associations between 9,399
phosphosites and 104 serine/threonine kinases. This thesis places co-phosphorylation in a
heterogeneous graph beside curated kinase-substrate, phosphatase-substrate, pathway and protein
interaction evidence. It compares a tumor and a normal graph on one node set against
degree-preserving nulls, it ranks 299 kinases with tyrosine kinases among them and it is restricted
to liver cancer, using the hepatocellular carcinoma data released with that study.

*Section 2.4.3.*

## 8. Why rank only 299 of the 435 kinases?

The kinase detection filter asks whether a kinase is observed in the cohort at all, in the protein
table or through a measured phosphosite of its own. Of the 435 candidates, 262 pass on protein, 206
on a phosphosite and 169 on both, so 299 pass. The filter labels the ranking and does not change the
model: the classifier is trained on all 435, and the 299 are then ranked among themselves at each
site, because excluding kinases from training would change the negatives and therefore every score.

*Section 4.10.1.*

## 9. What would you do next, and what should the lab test?

The most direct test is CDKL5 at SQSTM1 S272: a commercially available phospho-specific antibody
against T269/S272 allows an immunoblot of matched tumor and normal tissue beside total p62, which
shows whether the site rises faster than the protein. If it does, knocking down CDKL5 in a liver
line such as HepG2 or Huh7, with phospho-S272 as the readout, beside knockdown of CDK1 and MAPK13,
tests the assignment, and the same design applies to CDK2 and CDK1 at NPM1 S70 and to CSNK2A1 at
MCM2 S139. On the computational side the next steps are to rerun Experiment 1 on the repaired
pipeline, to hide whole sites and whole kinases and to find a stable second embedding.

*Sections 7.3.1 to 7.3.4.*

## 10. Why did Residual2Vec and pathway nodes not work?

Both forms of Residual2Vec failed the seed control. Rerunning the stochastic gradient form on the
same graph moves a kinase's median rank by 65 ranks against 80 between the healthy and the cancer
graph, and the matrix factorization form still moves it by 42, with ranks under two seeds
correlating at a Spearman coefficient of only 0.716. Replacing the pathway cliques by pathway nodes,
tested on 500 measured sites of the cancer graph, made the ranking less site-specific under both
feature sets, 18 to 11 and 63 to 38 kinases in any top 10, and with the motif feature it also
worsened the recovery of known pairs, from a median rank of 23.0 to 26.0.

*Sections 4.12 and 5.23, Tables 5.11 and 5.12.*

## 11. Why only three features?

When the classifier was given each kinase's own coordinates, the part of the score that depends only
on the kinase carried 99.3% of the within-site score variance in a 500-site sample of the cancer
graph, so every site got nearly the same ranking. The final model therefore uses only evidence about
the pair: the cosine similarity of the kinase and site coordinates, the Kinase Library motif
percentile and a flag for a missing percentile. Its weights on the healthy graph are 0.35, 0.67 and
-1.41, so a higher cosine and a better motif fit both raise the score.

*Sections 4.4.2 and 5.11.*

## 12. How are the negatives chosen, and is that a problem?

Negatives are built per site from the candidate kinases not known to act on it, capped at 50 per
site, and the cap is a head slice over a fixed order, so the same early-alphabet kinases become the
negatives at every site. In Experiment 1 only 55 of 420 candidate kinases were ever used as a
negative; the global effect was measured there and found real but not explanatory. Experiment 2 uses
the same sampler for all three models, so their comparison is not affected, and the defect is
documented and left in place.

*Sections 4.5 and 6.5.1.*

## 13. The tumor and normal graphs share most of their edges. Can a difference between them be real?

The two graphs share 32,523 nodes and 2,126,905 edges and differ only in co-phosphorylation, 1,703,156
normal and 1,703,157 tumor edges that overlap in 13.1% of their site pairs. Between them a kinase's
rank at a site changes by a median of 12 ranks, while embedding the same graph twice leaves every
kinase's median shift at zero and moves ranks at one site of 13,051. A difference is therefore
produced by the co-phosphorylation edges, and the fifty degree-preserving nulls then test whether
their degree alone would produce it.

*Sections 3.11, 5.10 and 5.13.*

## 14. What is the computer science contribution?

The main one is methodological: a validation framework of a degree-preserving null, a seed control,
a parity-corrected annotation-count baseline and a site-dependence decomposition, which showed that
the Experiment 1 ranking followed node degree, at Spearman -0.9995. It also includes a diagnosis and
repair of the spectral embedding's null-space defect, which applies to any graph that is not
connected, and a two-graph construction on one node set with correlations over 85,157,775 site pairs
computed block-wise. The thesis turns these into six methodological recommendations, the first two
being to discard the whole Laplacian null space and to report a degree baseline beside every result.

*Sections 7.1.1 and 7.2.*
