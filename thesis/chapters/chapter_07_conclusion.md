# CHAPTER VII: CONCLUSION AND FUTURE WORK

> Draft 2026-11-03.

## 7.1 Conclusions Against the Research Questions

**RQ1. Does adding liver co-phosphorylation change which kinases are predicted
for a phosphosite?** Yes, measurably and, after the spectral repair,
reproducibly. On the rebuilt graphs 419 of 432 kinases shift significantly
between the healthy and the cancer graph at 150 sites, and the direction of
every one of the 432 agrees between the 150-site and the all-sites run. On the
earlier four-network design the trial-level median adjusted rank improves from
79 to 74 under the spectral embedding across all three context variants.

<!-- source: Chapter V, sections 5.1.1, 5.10, 5.14.4 -->

**RQ2. Does any such change survive a degree-preserving null?** No. This is the
principal finding. In the earlier pipeline the null reproduces 95.8 to 96.2 per
cent of trial ranks exactly, reproduces the generic-to-liver improvement to
three decimal places, and reproduces 100 per cent of the one biologically
coherent cluster the project had identified. Under the within-category metric
the real shift and the null shift correlate at 0.9944 with a median gap of
zero. On the rebuilt graphs the result is stronger and in the opposite
direction from support: the real healthy-to-cancer shift is significantly
**smaller** than the null's, at a paired Wilcoxon p of 6.5e-06, and only 41.0
per cent of kinases exceed their own null where chance alone gives 50.

<!-- source: Chapter V, sections 5.3, 5.3.2, 5.14.2 -->

The mechanism is identified rather than inferred. Graph degree is 95.5 per cent
MSigDB pathway clique membership, the undiscarded Laplacian null space ships
the square root of degree as a third to a half of the spectral embedding, and
the resulting ranking is degree-ordered at Spearman -0.9995 with kinase
identity explaining 99.97 per cent of rank variance. The correlation edges
changed the degree sequence, and the degree sequence is what the model used.

<!-- source: Chapter V, sections 5.4, 5.6, 5.6.1, 5.6.2 -->

**RQ3. Can the pipeline nominate validation candidates a collaborator can
test?** One, with its weaknesses quantified. SQSTM1 T269 and S272 are elevated
in tumour by about +3.1 to +4.0 on a log2 scale under four independent
estimators, and the pair carries the three highest-scoring kinases in the
entire KSEA table. The nomination is thin in three measured ways: one
acquisition batch supplies most of the magnitude while another opposes it in
sign, SQSTM1 is absent from the protein expression sheet so the obvious
confound cannot be excluded, and none of the four annotated kinases is detected
anywhere in the liver data. A separate analysis, independent of the graph and
the model entirely, produced 1,548 differential phosphosites at a false
discovery rate below 0.05 under a batch-aware model, of which 659 are
shortlisted, and that is the deliverable most likely to be useful to a
collaborator.

<!-- source: Chapter V, Part D and section 5.19 -->

### 7.1.1 What Was Contributed

Four things, stated at the size they are.

A reproducible two-graph construction on one shared node set, which removes the
coverage confound in the earlier design, retains all 14,596 known
kinase-substrate labels, passes its referential-integrity audit at zero on all
four conditions and builds byte-identically on repetition.

A diagnosis and repair of the spectral embedding's null-space defect, verified
twice: per-dimension across-seed correlation from 0.0009 to 1.0000 with 32 of
32 dimensions reproducible, and a seed control from 423 of 432 kinases flagged
to **0 of 432**.

An evaluation suite that falsified the project's own headline, consisting of a
degree-preserving null, a seed control, a parity-corrected popularity baseline
and a site-dependence decomposition, together with a traced mechanism for why
the headline failed.

A candidate phosphosite pair with a designed first experiment, and a
graph-independent set of 1,548 differential phosphosites.

### 7.1.2 What Was Retracted

Eight claims the project had previously reported do not hold and are withdrawn
in this thesis: the node2vec single-seed network comparisons, the top-one
hub-monopoly tables, the necroptosis cluster as a liver-specific result, the
statement that the spectral embedding halves the median rank as a per-kinase
effect, the KSEA figure of 17 of 64 significant kinases under a one-tailed
convention applied to absolute scores, the attribution of a runtime difference
to a batching parameter, the claim that the correlation threshold
preferentially admits low-sample pairs, and TTK as a kinase whose shift the
null failed to reproduce.

<!-- source: thesis/STATE.md, Retracted or reframed claims -->

Two statements in the project's own source comments and documentation are also
withdrawn: that the normalized Laplacian penalizes high-degree nodes by
construction, which holds for the non-trivial eigenvectors and not for the null
space the code failed to discard, and that spectral embeddings do not share
node2vec's hub bias, which is inverted on this data.

## 7.2 Methodological Recommendations

Five recommendations follow directly from measurements in this thesis rather
than from preference. They are ordered by how much evidence supports them.

**Discard the entire Laplacian null space, not one eigenvector.** Requesting
`dimensions + 1` eigenvectors and dropping one is correct only on a connected
graph, and biological graphs are frequently not connected. The cost of the
repair is one call to count connected components and a slightly larger
eigensolver request, 0.1 minutes per embedding, and it is the difference between
an embedding that is reproducible across seeds and one that is not.

**Report a degree baseline beside every result.** Node degree, with no
embedding and no model, predicted the ranking at Spearman -0.9995 here. A
degree baseline is cheaper to compute than any model in this thesis and would
have detected the problem at the first reported result rather than after
eighteen months.

**Report a seed control beside every comparison that uses a stochastic
embedding.** Scoring the same graph twice under two seeds is one extra run, and
on this data it exceeded the effect being reported.

**Threshold correlation edges by magnitude rather than by sample count or false
discovery rate.** Measured on the site-embedding collapse, taking the top
quarter by absolute correlation moves the common-magnitude share from 0.89 to
0.37 and more than doubles the spectral gap while retaining all 3,228 sites,
where a sample-count floor strands up to 699 sites and a false discovery
control removes only 13 per cent of edges. This recommendation is measured on
the embeddings and is untested on held-out ranks.

**Do not expand pathway membership into unweighted cliques.** One annotation of
an n-member pathway becomes n choose 2 edges, which made 90.6 per cent of the
earlier graph's edges and 95.5 per cent of kinase degree a re-encoding of
pathway annotation. Encoding the pathway as a typed node, or weighting clique
edges by the inverse of the pathway size, would carry the same information
without letting annotation breadth dominate every degree-sensitive quantity.
This was not tested here.

## 7.3 Future Work

### 7.3.1 Rerun the Comparison on a Repaired Pipeline

The highest-value next experiment is also the cheapest. Every result in Part A
was produced by the unrepaired spectral embedding, so Part A evaluates the
pipeline as it existed rather than the method as such. Rerunning the
four-network leave-one-out comparison with the null space discarded would
establish whether the context effect, the popularity baseline's advantage and
the site invariance are properties of the defect or of the approach. Measured
runtimes put a spectral leave-one-out run at about 62 minutes, so the full set
is under a day of compute and nothing needs rebuilding.

Two further runs belong with it. The magnitude-thresholded graph at the top
quarter by absolute correlation should be built and evaluated on held-out
ranks, since the recommendation in Section 7.2 currently rests on embedding
geometry alone. And a feature layout dropping the per-kinase constant blocks,
keeping only the absolute difference and the product, would test directly
whether the classifier's reliance on a per-kinase base rate is removable. No
such run exists and nothing in this thesis depends on one.

### 7.3.2 Finish the Test 3 Null Sweep

The all-sites margins rest on five rewirings. Twenty at all sites costs about
three hours at the measured 8.7 minutes per null run, and the candidate counts
can only fall. [TODO: 20-null all-sites run.]

### 7.3.3 Validate SQSTM1 T269/S272

A phospho-specific antibody against the pair is commercially available, which
makes the first step cheap and makes it decisive.

The first step is to immunoblot the matched tumour and normal pairs for
phospho-T269/S272 beside total p62 and a loading control, on all six
acquisition batches with F22-F24 and F46-F48 included by name. Reading both
bands on the same lysate answers whether the site rises faster than the
protein, which the proteomics cannot because SQSTM1 is absent from the protein
sheet, and reading all six pairs answers whether F46-F48 is a genuine outlier
or a quantification artefact. If the phospho signal tracks total p62, the
candidate reduces to the known p62 abundance result and the remaining steps are
not worth running.

The second step is kinase attribution in a liver line, HepG2 or Huh7, by
separate knockdown of CDKL5, MAPK13 and CDK1 with phospho-T269/S272 as the
readout, plus a pan-p38 inhibitor arm to separate the p38 contribution. Four
annotated kinases on one pair means the proteomics cannot assign it, and the
three with primary literature were each demonstrated in a different stimulus,
so which holds in hepatocytes is open.

The third step, only if the first two hold, is to ask whether the site has a
function here, by comparing wild-type p62 against the T269A/S272A mutant for
growth or autophagic flux in the same line.

### 7.3.4 Resolve the Dataset and the Pairing

Two data questions bound every biological statement in this thesis and neither
requires compute. The source study of the liver workbook should be obtained
from whoever supplied the file, which would supply the cohort's clinical
characteristics. And the channel-to-patient mapping should be recovered, which
would permit a paired analysis of the differential sites and of the candidate.

### 7.3.5 Protein-Corrected Differential Sites

None of the 659 shortlisted differential sites has usable protein data in this
dataset. A matched protein quantification over the same 36 channels would allow
every reported change to be expressed relative to its protein's abundance,
which is the single improvement that would most strengthen the collaborator
deliverable.

## 7.4 Closing

The work set out to show that tissue-specific co-phosphorylation improves
context-aware kinase-substrate prediction. It does not, at least not through
the construction used here, and the reason is now known in full: the graph
encodes pathway annotation breadth as degree, a defective spectral embedding
promoted degree to a third of its dimensions, and the model learned to rank
kinases by how well studied they are. A degree-preserving rewiring of the
liver edges reproduces the result, and a substrate-count baseline beats the
model outright.

The project's most defensible outputs are consequently not the ones it was
designed to produce. They are a repaired embedding with its verification, a
control suite that caught a wrong answer that had already been written up, a
traced mechanism, and two deliverables that do not depend on the graph at all.
A negative result of this kind is worth reporting precisely because the
positive version of it was, for a long time, statistically significant,
biologically plausible and wrong.
