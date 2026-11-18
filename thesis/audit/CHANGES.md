# What changed in the thesis

Baseline: **`b5f9306`** (`b5f9306dd617ebf39ca267359c8ef212f6ee45a8`), 2026-11-04 14:59:38 -0600, "Number the Chapter V figures in order of appearance".
It is the last commit before the CoPheeMap redo: the next commit on the branch, `14276ac` (2026-11-04 23:11), adds the CoPheeMap preprocessing. `thesis/build/FORMAT_CHECK.md` at this commit records 143 pages (6 unnumbered, 14 roman, 123 arabic).

Current: **HEAD `5406d8e`** (`5406d8ef3377d7068d4165e269131999eb39c950`), 2026-11-17 19:43:11 -0600, "Defense deck: storytelling order (research, data, graph, bias problem, goal, methodology, ".
The last commit that touched `thesis/` is `3c0b743` (2026-11-13 00:15). Apart from this audit folder, `thesis/` has no uncommitted changes. `thesis/build/thesis.pdf` is git-ignored, so the 143-page PDF cannot be recovered from history; only its page counts and `thesis.docx` are tracked.

Word counts exclude HTML comments. Section matching is by heading, then by text similarity for renamed sections.

## 1. Per chapter and appendix

| Part | Words before | Words after | Change | Sections added | Removed | Edited | Unchanged |
|---|---:|---:|---:|---:|---:|---:|---:|
| Abstract | 236 | 358 | +122 | 0 | 0 | 1 | 1 |
| Chapter I | 1,811 | 2,028 | +217 | 0 | 0 | 5 | 3 |
| Chapter II | 3,162 | 3,301 | +139 | 0 | 0 | 9 | 7 |
| Chapter III | 5,866 | 6,281 | +415 | 3 | 0 | 19 | 5 |
| Chapter IV | 5,437 | 7,453 | +2,016 | 20 | 5 | 24 | 2 |
| Chapter V | 7,115 | 8,139 | +1,024 | 13 | 24 | 10 | 5 |
| Chapter VI | 3,338 | 4,030 | +692 | 2 | 1 | 9 | 3 |
| Chapter VII | 1,906 | 1,940 | +34 | 4 | 4 | 6 | 2 |
| Appendices | 5,821 | 5,653 | -168 | 10 | 7 | 16 | 4 |
| Front and back matter | 518 | 519 | +1 | 0 | 0 | 4 | 4 |
| References | 934 | 1,121 | +187 | 0 | 0 | 1 | 1 |
| **Total** | **36,144** | **40,823** | **+4,679** | | | | |

## 2. Current PDF, page breakdown

`thesis/build/thesis.pdf`, built 2026-11-13 00:14: **172 pages** against 143 at the baseline.

| Part | PDF pages | Count |
|---|---|---:|
| Front matter (title to list of figures), with text | 1 to 24 | 18 |
| Front matter, blank pages | 2, 4, 6, 10, 18, 22 | 6 |
| Body, Chapters I to VII | 25 to 139 | 115 |
| References | 140 to 143 | 4 |
| Appendix title pages | 144, 151, 156, 158, 162, 164, 168 | 7 |
| Appendix content | 144 to 171, less the title pages | 21 |
| Vita | 172 to 172 | 1 |
| **Total** | | **172** |

All 6 fully blank pages are in the front matter. PDF page 161 (printed 137) carries only its page number, inside Appendix D. Arabic numbering runs 1 to 148.

| Chapter | Pages | Printed |
|---|---:|---|
| CHAPTER I | 7 | 1 to 7 |
| CHAPTER II | 13 | 8 to 20 |
| CHAPTER III | 22 | 21 to 42 |
| CHAPTER IV | 25 | 43 to 67 |
| CHAPTER V | 28 | 68 to 95 |
| CHAPTER VI | 13 | 96 to 108 |
| CHAPTER VII | 7 | 109 to 115 |

## 3. Commits in `b5f9306..HEAD` that touched `thesis/`

| Commit | Date | Message | Files under thesis/ |
|---|---|---|---:|
| `ee16847` | 2026-11-12 17:13 | Stage 1: CWRU slide deck (13 slides), v5 tables, decisions log | 5 |
| `1e71b7a` | 2026-11-12 17:18 | Thesis update plan: v5 as the final Experiment 2 model | 4 |
| `54cc5c8` | 2026-11-12 17:40 | Stage 2: Chapters III and IV for Experiment 2 (CoPheeMap, pair-only model), new references and figures | 21 |
| `91801ef` | 2026-11-12 18:09 | Stage 3: Chapters V to VII, abstract and appendices for the pair-only model; Chapters I and II aligned | 19 |
| `b1f1296` | 2026-11-12 18:33 | Stage 4: UTRGV formatting (ProQuest Rev 1): title and committee pages, front matter, generated contents, headings, captions, continued tables, references, appendices, vita; automated format check | 12 |
| `ee9aab2` | 2026-11-12 18:34 | Master run report and built thesis.docx | 2 |
| `b01e290` | 2026-11-13 00:06 | Held-out 5-fold CV of the three Experiment 2 feature sets | 3 |
| `3c0b743` | 2026-11-13 00:15 | Held-out evaluation: Chapter V 5.12.1 and Table 5.6, Chapter IV method sentence, Table B.3, Chapters VI and VII aligned, slide 7, RESULTS_SUMMARY section 17; PDF rebuilt | 9 |

39 commits are in the range in all. The others touched code, outputs or the presentation only.

## 4. Every edited section from the old version

Verdicts: **formatting only** (source comments, draft notes, punctuation or cross-references), **wording only** (text changed, no number, table, figure or stated claim changed), **new text added, old text kept**, and **old content changed** (a number, table row, figure or sentence of the old version was changed or removed). Section renumbering is not counted as a change, and a sentence that moved to another section of the same chapter is not counted as removed or added. Numbers are quoted old -> new.

Of 110 edited sections: **74 changed old numbers, tables, figures or claims**, 14 kept the old text and added new text, 10 wording only, 12 formatting only.

| Part | Section | Verdict |
|---|---|---|
| Abstract | ABSTRACT | old content changed |
| Chapter I | CHAPTER I: INTRODUCTION | wording or formatting only |
| Chapter I | 1.2 The Annotation Gap and Its Bias | old content changed |
| Chapter I | 1.3 Why Context Should Help | old content changed |
| Chapter I | 1.4 Research Questions | new text added, old text kept |
| Chapter I | 1.5 Contributions | old content changed |
| Chapter I | 1.7 Thesis Structure | old content changed |
| Chapter II | CHAPTER II: BACKGROUND AND RELATED WORK | wording or formatting only |
| Chapter II | 2.1 Protein Phosphorylation and Kinase Signaling | wording or formatting only |
| Chapter II | 2.4.1 Sequence-Based Methods | new text added, old text kept |
| Chapter II | 2.4.3 Network-Based Methods | wording or formatting only |
| Chapter II | 2.5.2 Spectral Embeddings | wording or formatting only |
| Chapter II | 2.5.3 Degree Bias as a Known Failure Mode | new text added, old text kept |
| Chapter II | 2.6 Context-Specific Biological Networks | new text added, old text kept |
| Chapter II | 2.7 Inferring Kinase Activity from Phosphoproteomics | new text added, old text kept |
| Chapter II | 2.8 Evaluation Practice and Its Pitfalls | wording or formatting only |
| Chapter II | 2.9 Summary and the Gap Addressed | old content changed |
| Chapter III | CHAPTER III: DATA AND GRAPH CONSTRUCTION | wording or formatting only |
| Chapter III | 3.1 Overview | old content changed |
| Chapter III | 3.2 Experiment 1: The Original Heterogeneous Network | old content changed |
| Chapter III | 3.2.4 Connectivity | wording or formatting only |
| Chapter III | 3.3 Raw Sources | old content changed |
| Chapter III | 3.3.1 The Liver Proteomics Workbook | old content changed |
| Chapter III | 3.4 Experiment 2: The Shared Node Set | old content changed |
| Chapter III | 3.5 Edge Construction | old content changed |
| Chapter III | 3.5.1 Co-Phosphorylation Edges | old content changed |
| Chapter III | 3.5.2 Pathway Cliques and Their Size Limits | old content changed |
| Chapter III | 3.5.3 Relations Not Enabled | old content changed |
| Chapter III | 3.6 Identifier Handling | wording or formatting only |
| Chapter III | 3.6.1 The Identifier Map | old content changed |
| Chapter III | 3.6.2 Symbol Normalization | old content changed |
| Chapter III | 3.7 What Experiment 2 Fixes | old content changed |
| Chapter III | 3.8 The Phosphatase Source: A Correction and an Expansion | old content changed |
| Chapter III | 3.10.1 Referential Integrity | old content changed |
| Chapter III | 3.10.2 Component Counts | old content changed |
| Chapter III | 3.10.3 Reproducibility | old content changed |
| Chapter III | 3.11 Summary | old content changed |
| Chapter IV | CHAPTER IV: METHODS | wording or formatting only |
| Chapter IV | 4.1 Overview | old content changed |
| Chapter IV | 4.2.1 The Strategy Interface | old content changed |
| Chapter IV | 4.2.2 Random-Walk Embeddings | old content changed |
| Chapter IV | 4.2.3 Spectral Embeddings and the Null-Space Defect | old content changed |
| Chapter IV | 4.2.4 Dimensions | old content changed |
| Chapter IV | 4.3 The Leakage Guard | wording or formatting only |
| Chapter IV | 4.4 Pair Features | old content changed |
| Chapter IV | 4.5 The Classifier and Its Negatives | old content changed |
| Chapter IV | 4.6 Leave-One-Out Evaluation | wording or formatting only |
| Chapter IV | 4.6.1 The Frozen Trial Set | wording or formatting only |
| Chapter IV | 4.6.2 A Single Trial | wording or formatting only |
| Chapter IV | 4.6.3 Adjusted Rank | wording or formatting only |
| Chapter IV | 4.6.4 Within-Category Rank | new text added, old text kept |
| Chapter IV | 4.7 Evaluation Controls | old content changed |
| Chapter IV | 4.7.1 The Degree-Preserving Null | old content changed |
| Chapter IV | 4.7.2 The Seed Control | new text added, old text kept |
| Chapter IV | 4.7.3 The Popularity Baseline | wording or formatting only |
| Chapter IV | 4.7.4 Site Dependence | wording or formatting only |
| Chapter IV | 4.8 KSEA | old content changed |
| Chapter IV | 4.9 Predict-All Inference | old content changed |
| Chapter IV | 4.9.1 Chunking the Scoring | old content changed |
| Chapter IV | 4.11.1 Test 1: Kinase Activity by RokaiXplorer | old content changed |
| Chapter IV | 4.13 Metrics and Statistics | old content changed |
| Chapter IV | 4.14 Summary | old content changed |
| Chapter V | CHAPTER V: RESULTS | old content changed |
| Chapter V | 5.3 The Degree-Preserving Null | new text added, old text kept |
| Chapter V | 5.5 The Popularity Baseline | new text added, old text kept |
| Chapter V | 5.6 The Mechanism: The Ranking Is Graph Degree | old content changed |
| Chapter V | 5.7 Negative Sampling | old content changed |
| Chapter V | 5.8 KSEA and the Rankings | old content changed |
| Chapter V | 5.9 Summary of Experiment 1 | old content changed |
| Chapter V | 5.17 Test 1: Kinase Activity by RokaiXplorer | old content changed |
| Chapter V | 5.20 Differential Phosphosites | old content changed |
| Chapter V | 5.24 Summary of Results | old content changed |
| Chapter VI | CHAPTER VI: DISCUSSION | wording or formatting only |
| Chapter VI | 6.1 What the Controls Revealed | old content changed |
| Chapter VI | 6.1.1 The One Positive Methodological Result | old content changed |
| Chapter VI | 6.2 Why Context Entered Through Degree | old content changed |
| Chapter VI | 6.2.3 The Clique Expansion Itself | old content changed |
| Chapter VI | 6.4.1 CDKL5, SQSTM1 and What the Literature Supports | new text added, old text kept |
| Chapter VI | 6.5 Limitations | old content changed |
| Chapter VI | 6.5.1 Known Defects Left in Place | old content changed |
| Chapter VI | 6.6 Threats to Validity | old content changed |
| Chapter VI | 6.7 Summary | old content changed |
| Chapter VII | CHAPTER VII: CONCLUSION AND FUTURE WORK | wording or formatting only |
| Chapter VII | 7.1 Conclusions Against the Research Questions | old content changed |
| Chapter VII | 7.1.1 What Was Contributed | old content changed |
| Chapter VII | 7.1.2 Claims the Controls Do Not Support | new text added, old text kept |
| Chapter VII | 7.2 Methodological Recommendations | old content changed |
| Chapter VII | 7.3.1 Rerun the Experiment 1 Comparison on a Repaired Pipeline | old content changed |
| Chapter VII | 7.4 Closing | old content changed |
| Appendices | A.1 Environment | old content changed |
| Appendices | A.3 Audit | old content changed |
| Appendices | A.4 The Experiment 1 Validation Suite | old content changed |
| Appendices | A.6 Regenerating the Candidate List | old content changed |
| Appendices | APPENDIX C: THE DIFFERENTIAL PHOSPHOSITE DELIVERABLE | old content changed |
| Appendices | APPENDIX D: CODE LISTINGS | wording or formatting only |
| Appendices | D.1 The Spectral Null-Space Repair | old content changed |
| Appendices | D.2 Embedding Features | wording or formatting only |
| Appendices | D.4 The Negative Sampler | old content changed |
| Appendices | D.5 The Degree-Preserving Null | wording or formatting only |
| Appendices | E.1 Hardware | old content changed |
| Appendices | E.2 Measured Runtimes | old content changed |
| Appendices | APPENDIX F: SUPPORTING TABLES FOR EXPERIMENT 1 | old content changed |
| Appendices | G.1 Figures | old content changed |
| Appendices | G.2 Tables | old content changed |
| Appendices | G.3 Raw Inputs | old content changed |
| Front and back matter | TITLE PAGE | new text added, old text kept |
| Front and back matter | COMMITTEE PAGE | new text added, old text kept |
| Front and back matter | ACKNOWLEDGMENTS | old content changed |
| Front and back matter | VITA | old content changed |
| References | REFERENCES | new text added, old text kept |

## 5. Detail of every section that changed beyond wording


### Abstract: ABSTRACT
Changed: prose: 8 sentence(s) removed, 10 added.
- removed, `18, 18` -> (gone): "Proteins and phosphosites are represented as nodes of a heterogeneous graph that combines curated kinase-substrate, phosphatase, pathway and protein interaction evidence with co-phosphorylation edges from 18 hepatocellular carcino"
- removed, `420, 6,909` -> (gone): "Node embeddings feed a classifier that ranks candidate kinases for each site, evaluated by leave-one-out over 420 kinases and 6,909 trials and stratified by how well studied each kinase is."
- removed, `1, 13,317` -> (gone): "In Experiment 1, a curated network of 13,317 nodes and three liver-context variants appeared to improve rankings, including an apparent necroptosis kinase cluster."
- removed, `2, 19,480` -> (gone): "Experiment 2 rebuilt it as two graphs of 19,480 nodes differing only in co-phosphorylation."
- removed claim: "Curated databases also concentrate on a small set of well-studied kinases, a bias known as the streetlight effect, so prediction methods trained on them perform worst where knowledge is most needed."
- removed claim: "Because kinase activity depends on tissue and disease state, this thesis asks whether adding liver cancer phosphoproteomics to a curated network improves kinase-substrate prediction, and builds the controls needed to answer that q"
- removed claim: "Three tests of kinase activity, liver expression and rank shift nominate SQSTM1 T269 and S272 for validation."
- removed claim: "The main contribution is a reproducible pipeline and a validation framework that separates real context effects from structural artifacts."
- added: "Because kinase activity depends on tissue and disease state, this thesis asks whether liver cancer co-phosphorylation, added to a heterogeneous graph of curated kinase-substrate, phosphatase, pathway and protein interaction eviden"
- added: "A classifier over node embeddings ranks candidate kinases at each site."
- added `1, 18, 18, 420, 6,909`: "In Experiment 1, a curated network and three liver-context variants built from 18 tumor and 18 adjacent samples were evaluated by leave-one-out over 420 kinases and 6,909 trials."
- added: "Their apparent improvements, including a necroptosis kinase cluster, were reproduced by a degree-preserving null, and the ranking was traced to node degree through pathway cliques and a spectral embedding defect, since repaired."
- added `2, 32,523, 165, 165`: "Experiment 2 built two graphs of 32,523 nodes from the 165 tumor and 165 normal samples of the CoPheeMap hepatocellular carcinoma cohort, identical except for their co-phosphorylation edges."
- added `99.3%`: "A decomposition of the classifier's score showed that features depending only on the kinase carried 99.3% of the variance across kinases at a site, so the final model uses only pair features, the cosine similarity of kinase and si"
- added `261, 299, 10, 25, 299`: "It places 261 of the 299 detected kinases in some site's top 10 and ranks known kinase-site pairs at a median of 25 of 299."
- added `50, 23, 1, 5`: "Against 50 degree-preserving nulls, 23 kinases shift between the healthy and the cancer graph beyond every null, by margins of 1 to 5 ranks, and comparing three feature designs shows that such lists depend on the design."
- added `1.58`: "At SQSTM1 S272, up 1.58 log2 units in tumor, CDKL5 ranks third and shows the highest inferred kinase activity."
- added `1,854`: "The contributions are a validation framework that exposes degree and fixed-ordering artifacts, a repaired spectral embedding, a site-specific pair-only model with its candidate kinases and 1,854 differential phosphosites."

### Chapter I: 1.2 The Annotation Gap and Its Bias
Changed: 1 sentence(s) with changed numbers.
- `(none)` -> `1, 108, 2, 299, 94, 97`. Old: "A kinase is **poor** if PhosphoSitePlus records five or fewer substrates for it, **average** at six to twenty and **rich** above twenty, which divides the 420 candidate kinases into 166, 133 and 121." New: "A kinase is **poor** if PhosphoSitePlus records five or fewer substrates for it, **average** at six to twenty and **rich** above twenty, which divides the 420 candidate kinases of Experiment 1 into 166, 133 and"

### Chapter I: 1.3 Why Context Should Help
Changed: 1 sentence(s) with changed numbers.
- `(none)` -> `1, 165, 165, 2`. Old: "It is a common and lethal cancer, its signaling biology is actively studied, and a phosphoproteomic dataset of eighteen tumor and eighteen adjacent non-tumor tissue samples was available for this work." New: "It is a common and lethal cancer, its signaling biology is actively studied, and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor and eighteen adjacent non-tumor samples,"

### Chapter I: 1.4 Research Questions
Changed: prose: 0 sentence(s) removed, 1 added.
- added `2, 23, 299`: "In Experiment 2, where both graphs share one node set and the features carry no per-kinase constant, the change is site-specific, and 23 of 299 kinases shift by more than every one of fifty degree-preserving rewirings, by small ma"

### Chapter I: 1.5 Contributions
Changed: 4 sentence(s) with changed numbers; prose: 5 sentence(s) removed, 6 added.
- `19,480` -> `165, 165, 2, 32,523`. Old: "**A reproducible two-graph construction on one shared node set.** Both the healthy and the disease graph are built in one pass over 19,480 nodes and share every edge except co-phosphorylation, which removes the" New: "**A two-graph construction on one shared node set, at cohort scale.** For Experiment 2 the healthy and the cancer graph are built in one pass over 32,523 nodes from 165 normal and 165 tumor samples and share ev"
- `(none)` -> `2`. Old: "Three structural defects in Experiment 1 were found by audit and fixed, including 1,133 proteins referenced by edges but never declared as nodes." New: "Three structural defects in Experiment 1 were found by audit, including 1,133 proteins referenced by edges but never declared as nodes, and none is present in the Experiment 2 build."
- `423, 432` -> `2`. Old: "The repair raises the per-dimension across-seed correlation from a median of 0.0009 to 1.0000 with all thirty-two dimensions reproducible, and takes a pipeline-level seed control from 423 of 432 kinases flagged" New: "The repair raises the per-dimension across-seed correlation from a median of 0.0009 to 1.0000 with all thirty-two dimensions reproducible, and the seed control is zero for every Experiment 2 model."
- `(none)` -> `-0.9995, 1`. Old: "Applied to the original design, the rewiring reproduces 95.8 to 96.2% of trial ranks exactly, seed noise exceeds the context effect, the baseline reaches a median adjusted rank of 25.0 against the model's 74.0," New: "Applied to Experiment 1, the rewiring reproduces 95.8 to 96.2% of trial ranks exactly, seed noise exceeds the context effect, the baseline reaches a median adjusted rank of 25.0 against the model's 74.0, and ki"
- removed, `14,596` -> (gone): "All 14,596 known kinase-substrate labels are retained, the referential-integrity audit returns zero on all four of its conditions, and repeated builds are byte-identical."
- removed, `95.5%, -0.9995` -> (gone): "The framework also supplies the mechanism behind those numbers: graph degree is 95.5% pathway clique membership, the undiscarded null space promotes degree into the embedding, and the ranking is degree-ordered at Spearman -0.9995."
- removed, `+3.1, +4.0` -> (gone): "**Two deliverables that do not depend on the graph or the model.** A candidate phosphosite pair, SQSTM1 T269 and S272, elevated in tumor by about +3.1 to +4.0 on a log2 scale under four independent estimators, reported with its th"
- removed, `1,548, 0.05, 659` -> (gone): "And 1,548 differential phosphosites at a false discovery rate below 0.05 under a batch-aware linear model, of which 659 are shortlisted, computed from the liver measurements alone."
- removed claim: "Eight claims do not survive this evidence and are listed in Section 7.1.2."
- added `85,157,775, 98, 14,596`: "Correlations over all 85,157,775 pairs of measured sites are computed block-wise, the 98th percentile rule is chosen from a comparison of eight edge rules, measured sites are placed on UniProt canonical positions by their sequence"
- added `2, 99.3%`: "Applied to Experiment 2, a decomposition of the classifier's score shows that a feature depending only on the kinase carries 99.3% of the score variance across kinases at a site, which gives every site the same ranking."
- added `261, 299, 10, 27, 25, 299, 63`: "A model with only pair features, the cosine similarity of the kinase and site embeddings and the Kinase Library motif percentile, removes it: 261 of 299 kinases reach a top 10 somewhere, against 27, and known kinase-site pairs rea"
- added `23, 299, 1, 5`: "**Candidates and a deliverable that does not depend on the graph.** Against fifty degree-preserving nulls, 23 of the 299 kinases detected in the cohort shift between the healthy and the cancer graph by more than every null and pas"
- added: "At the site level the model recovers known pairs at sites followed by the research group, among them CDKL5 at SQSTM1 S272, where the network rank, an independent activity estimate and the site's own rise in tumor agree."
- added `1,854`: "Separately, 1,854 differential phosphosites are computed from the measurements alone."

### Chapter I: 1.7 Thesis Structure
Changed: 1 sentence(s) with changed numbers; prose: 1 sentence(s) removed, 1 added.
- `(none)` -> `2`. Old: "**Chapter IV** describes the methods: the embeddings and the null-space repair, the leakage guard, the pair features, the classifier and its negative sampler, the two evaluation regimes, the four controls and t" New: "**Chapter IV** describes the methods: the embeddings and the null-space repair, the leakage guard, the pair features, the classifier and its negative sampler, the two evaluation regimes, the controls, the featu"
- removed, `1, 2` -> (gone): "**Chapter V** reports the results in four parts: the validation framework applied to Experiment 1, the Experiment 2 graphs and the verified repair, the three tests, and the candidate."
- added `1, 2`: "**Chapter V** reports the results: the validation framework applied to Experiment 1, then for Experiment 2 the site specificity of three feature designs, the candidate kinases against fifty nulls, the focus sites, the supporting a"

### Chapter II: 2.4.1 Sequence-Based Methods
Changed: prose: 0 sentence(s) removed, 5 added.
- added `2023`: "The Kinase Library (Johnson et al., 2023;"
- added `2024`: "Yaron-Barir et al., 2024) removes the second limitation for most of the kinome."
- added: "It measures the intrinsic substrate preference of each human serine/threonine and tyrosine kinase on synthetic peptide libraries, independently of any curated substrate list, and scores a site sequence by where it falls in the dis"
- added: "A motif score of this kind says which kinases could phosphorylate a site and is silent about which do in a given tissue, which is the part a context network is meant to supply."
- added `2`: "Experiment 2 uses it as a feature."

### Chapter II: 2.5.3 Degree Bias as a Known Failure Mode
Changed: prose: 0 sentence(s) removed, 3 added.
- added: "Degree bias can also be addressed in the embedding itself."
- added: "Residual2Vec (Kojaku et al., 2021) learns an embedding of the structure a graph has in excess of a random graph null, such as the configuration model that preserves the degree sequence, so that the embedding does not simply reprod"
- added `2`: "It has a matrix factorization form and a stochastic form trained on random walks, and both are tested in Experiment 2."

### Chapter II: 2.6 Context-Specific Biological Networks
Changed: prose: 0 sentence(s) removed, 2 added.
- added `2, 165, 165`: "Experiment 2 uses the CoPheeMap release of the data of the same study (Shi, 2024), which distributes phosphosite, protein and RNA-seq measurements for 165 tumor and 165 adjacent normal samples;"
- added: "Section 3.3.2 describes it."

### Chapter II: 2.7 Inferring Kinase Activity from Phosphoproteomics
Changed: prose: 0 sentence(s) removed, 1 added.
- added `1`: "**Table 2.1.** Overlap between the kinases significant under two-tailed KSEA and the kinases ranked highest by the Experiment 1 predict-all pass."

### Chapter II: 2.9 Summary and the Gap Addressed
Changed: 1 sentence(s) with changed numbers; prose: 0 sentence(s) removed, 1 added.
- `(none)` -> `1`. Old: "The context effect does not survive the null, the models do not beat the baseline, and the mechanism connecting those two outcomes is traced to pathway clique expansion by way of a defect in the spectral embedd" New: "In Experiment 1 the context effect does not survive the null and the models do not beat the baseline, and the mechanism connecting those two outcomes is traced to pathway clique expansion by way of a defect in "
- added `2`: "In Experiment 2, with the defect repaired, one shared node set and features that carry no per-kinase constant, the rankings become site-specific and a small set of kinases shifts between the healthy and the cancer graph by more th"

### Chapter III: 3.1 Overview
Changed: 1 sentence(s) with changed numbers; prose: 7 sentence(s) removed, 8 added.
- `2` -> `(none)`. Old: "**Experiment 2** rebuilt the construction around one shared node set, because the Experiment 1 networks differed in their node sets as well as in their edges, so any difference measured between them confounded " New: "The shared node set addresses a confound in Experiment 1, whose networks differed in their node sets as well as in their edges, so that any difference measured between them mixed the effect of context with the "
- removed, `1` -> (gone): "**Experiment 1** built a curated network, Generic, and extended it with liver cancer phosphoproteomics into Control, Cancer and Liver FC."
- removed, `2` -> (gone): "Experiment 2 removes that confound by deriving one node set first and giving both of its graphs all of it."
- removed, `2` -> (gone): "Section 3.5 gives the Experiment 2 node set, Section 3.6 its edge relations and Section 3.7 identifier handling."
- removed, `1, 2` -> (gone): "Section 3.8 states the three audit defects of Experiment 1 that Experiment 2 was built to fix, which is also the argument for why a rebuild was necessary instead of a patch."
- removed claim: "This chapter covers two constructions."
- removed claim: "Those four networks carry every result in Part A of Chapter V, and Section 3.3 describes them."
- removed claim: "Section 3.4 describes the raw inputs, which both experiments draw on."
- added: "Two experiments use two constructions of it."
- added `1`: "**Experiment 1** built a curated network, Generic, and extended it with liver cancer phosphoproteomics from a workbook of eighteen tumor and eighteen adjacent non-tumor samples into three further networks, Control, Cancer and Live"
- added: "Section 3.2 describes those four networks, and Chapter V reports their results."
- added `2, 165, 165`: "**Experiment 2** builds a pair of graphs from the CoPheeMap release of a hepatocellular carcinoma cohort of 165 tumor and 165 adjacent normal samples."
- added: "Section 3.3 describes the raw inputs of both experiments, including the CoPheeMap cohort and the mapping of its sites onto UniProt positions."
- added `2`: "Section 3.4 gives the Experiment 2 node set and Section 3.5 its edges, with the rule that selects co-phosphorylation edges."
- added: "Section 3.6 covers identifier handling."
- added `1, 2`: "Section 3.7 states the audit defects of Experiment 1 and how Experiment 2 avoids them."

### Chapter III: 3.2 Experiment 1: The Original Heterogeneous Network
Changed: 1 sentence(s) with changed numbers.
- `(none)` -> `1`. Old: "It yielded the four networks that carry every result in Part A of Chapter V." New: "It yielded the four networks that carry every Experiment 1 result in Chapter V."

### Chapter III: 3.3 Raw Sources
Changed: 2 sentence(s) with changed numbers; table rows: 0 removed, 3 added; prose: 1 sentence(s) removed, 2 added.
- `30,793` -> `(none)`. Old: "| PTMcode2 | not enabled | site-site co-evolution, 30,793 edges available |" New: "| PTMcode2 | not enabled | site-site co-evolution |"
- `(none)` -> `1`. Old: "| Liver proteomics | 444 + 6,571 | the node set, co-phosphorylation edges |" New: "| Liver proteomics workbook | 444 + 6,571 | Experiment 1: node set, co-phosphorylation edges |"
- removed claim: "Six curated resources and one proteomics workbook supply the graphs."
- added: "Six curated resources, two proteomics datasets and two sequence resources supply the graphs and the features."
- added `57,919, 11,175, 17,733, 2`: "| CoPheeMap HCC | 57,919 + 11,175 + 17,733 | Experiment 2: node set, co-phosphorylation edges, expression |"
- added `2026, 20,652, 2`: "| UniProt reference proteome, release 2026_03 | 20,652 | Experiment 2: canonical site positions |"
- added `1.8, 404, 2`: "| Kinase Library, version 1.8.0 | 404 matrices | Experiment 2: motif percentiles (Section 4.4.3) |"
- added: "Section 3.9 reports an audit of how the file is read."

### Chapter III: 3.3.1 The Liver Proteomics Workbook
Changed: 2 sentence(s) with changed numbers; prose: 7 sentence(s) removed, 0 added.
- `(none)` -> `1`. Old: "The workbook provides protein expression and phosphorylation measurements for eighteen tumor and eighteen adjacent non-tumor tissue samples of hepatocellular carcinoma." New: "The Experiment 1 workbook provides protein expression and phosphorylation measurements for eighteen tumor and eighteen adjacent non-tumor tissue samples of hepatocellular carcinoma."
- `(none)` -> `1`. Old: "Every result in this thesis is computed over the 36 channels the workbook holds, and none is generalized to the published cohort." New: "Every Experiment 1 result is computed over the 36 channels the workbook holds."
- removed, `6.13, 2.62` -> (gone): "Per-channel medians span a factor of 6.13, which is 2.62 on a log2 scale, so any analysis comparing channels directly requires centering first."
- removed claim: "The sample columns are identified by name, those ending in `Control` and those ending in `Sample`."
- removed claim: "Their numbering falls into six consecutive blocks of three controls followed by three tumors, which is the layout of a six-batch multiplexed acquisition with three of each condition per batch."
- removed claim: "That grouping is an inference from the numbering and not a statement the file makes."
- removed claim: "The two sheets number their channels differently, so a given channel label denotes a different physical channel in each sheet."
- removed claim: "The workbook does not record which control channel is paired with which tumor channel, so no paired analysis is possible on it."
- removed claim: "The phosphorylation sheet is not normalized."

### Chapter III: 3.4 Experiment 2: The Shared Node Set
Changed: 5 sentence(s) with changed numbers; table rows: 7 removed, 1 added; prose: 13 sentence(s) removed, 4 added.
- `(none)` -> `2`. Old: "**Table 3.5.** Composition of the union node set, from the node table itself." New: "**Table 3.6.** Composition of the Experiment 2 node set, from the node table."
- `14,930` -> `13,051`. Old: "| phosphosite | 14,930 |" New: "| phosphosite, measured | 13,051 |"
- `4,001` -> `9,529`. Old: "| protein, no kinase or phosphatase role | 4,001 |" New: "| protein, no kinase or phosphatase role | 9,529 |"
- `19,480` -> `32,523`. Old: "| **total** | **19,480** |" New: "| **total** | **32,523** |"
- `269` -> `272`. Old: "Node identifiers follow the project convention, `PROTEIN:GENESYMBOL` for proteins and `SITE:GENESYMBOL-RESIDUEPOSITION` for sites, so `SITE:SQSTM1-T269` denotes threonine 269 of SQSTM1." New: "Node identifiers follow one convention throughout the thesis, `PROTEIN:GENESYMBOL` for proteins and `SITE:GENESYMBOL-RESIDUEPOSITION` for sites, so `SITE:SQSTM1-S272` denotes serine 272 of SQSTM1."
- removed, `923, 14,596, 6.3%, 503, 5,126` -> (gone): "The strict variant retains only **923 of the 14,596** known kinase-site labels, which is 6.3%, and only 503 of its 5,126 sites carry any known kinase at all."
- removed, `923, 40, 275` -> (gone): "A graph with 923 positive labels cannot support the evaluation in Chapter IV: it leaves 40 kinases with five or more labels, against 275 in the union variant."
- removed, `7,859, 19,480` -> (gone): "| nodes | 7,859 | **19,480** |"
- removed, `5,126, 14,930` -> (gone): "| sites | 5,126 | **14,930** |"
- removed, `2,733, 4,550` -> (gone): "| proteins | 2,733 | **4,550** |"
- removed, `923, 14,596` -> (gone): "| known kinase-site labels | 923 | **14,596** |"
- removed, `503, 10,146` -> (gone): "| sites carrying at least one label | 503 | 10,146 |"
- removed, `40, 275` -> (gone): "| kinases with five or more labels | 40 | 275 |"
- removed, `923, 14,596` -> (gone): "Restricting the nodes to liver-detected sites gives the strict variant, which retains 923 of the 14,596 kinase-site labels."
- removed, `14,596` -> (gone): "The union variant closes the gap between the two graphs by adding to the smaller graph instead of cutting the larger one, and so keeps all 14,596 labels."
- removed claim: "Two variants were built and both are retained."
- removed claim: "The **strict** variant takes only what the liver data observes, namely every phosphosite identified in the phosphorylation sheet with multi-site peptides expanded, the protein each of those sites resides on, all human kinases name"
- removed claim: "The **union** variant adds the PhosphoSitePlus substrate sites and their parent proteins."
- removed claim: "Union was chosen, and the reason is a measurement and not a preference."
- removed claim: "The union variant also closes the coverage gap between the two graphs by adding to the smaller graph instead of by cutting the larger one."
- removed claim: "**Table 3.4.** The two node-set variants compared."
- removed claim: "Union is used throughout this thesis; strict is retained for reference."
- removed claim: "| | strict | union |"
- removed claim: "Keeping the PhosphoSitePlus sites is a design decision, and the reason is the label count above."
- removed claim: "Both variants are built, so the alternative can be inspected."
- added: "It contains every measured phosphosite and protein that passes the coverage filter, every human kinase named in PhosphoSitePlus together with the substrate sites it names and their proteins, and every phosphatase named in DEPOD wi"
- added `1,560, 14,596`: "Keeping the PhosphoSitePlus substrate sites that the cohort does not measure is a design decision with a measured reason: restricting the nodes to measured sites would keep only the known kinase-site pairs that fall on measured si"
- added: "Unmeasured sites are present in both graphs alike and are never ranked."
- added `9,394`: "| phosphosite, PhosphoSitePlus or DEPOD only | 9,394 |"
- added `10,078, 8,315`: "Of the 10,078 protein nodes, 8,315 are measured in the protein table."

### Chapter III: 3.5 Edge Construction
Changed: 13 sentence(s) with changed numbers.
- `(none)` -> `2`. Old: "**Table 3.6.** Relation counts in the union build." New: "**Table 3.7.** Relation counts of the Experiment 2 build."
- `1,297,328` -> `1,922,579`. Old: "| `protein_same_pathway` | 1,297,328 | yes | yes |" New: "| `protein_same_pathway` | 1,922,579 | yes | yes |"
- `50,500` -> `146,338`. Old: "| `ppi_high_confidence` | 50,500 | yes | yes |" New: "| `ppi_high_confidence` | 146,338 | yes | yes |"
- `18,459` -> `20,001`. Old: "| `site_same_pathway` | 18,459 | yes | yes |" New: "| `site_same_pathway` | 20,001 | yes | yes |"
- `14,930` -> `22,445`. Old: "| `has_site` | 14,930 | yes | yes |" New: "| `has_site` | 22,445 | yes | yes |"
- `1,396,759` -> `2,126,905`. Old: "| shared subtotal | **1,396,759** | | |" New: "| shared subtotal | **2,126,905** | | |"
- `1,421,408` -> `849,090`. Old: "| `site_corr_ctrl_pos` | 1,421,408 | yes | no |" New: "| `site_corr_ctrl_pos` | 849,090 | yes | no |"
- `252,943` -> `854,066`. Old: "| `site_corr_ctrl_neg` | 252,943 | yes | no |" New: "| `site_corr_ctrl_neg` | 854,066 | yes | no |"
- `1,329,541` -> `841,756`. Old: "| `site_corr_cancer_pos` | 1,329,541 | no | yes |" New: "| `site_corr_cancer_pos` | 841,756 | no | yes |"
- `503,225` -> `861,401`. Old: "| `site_corr_cancer_neg` | 503,225 | no | yes |" New: "| `site_corr_cancer_neg` | 861,401 | no | yes |"
- `4,903,876` -> `5,533,218`. Old: "| **file total** | **4,903,876** | | |" New: "| **file total** | **5,533,218** | | |"
- `3,071,110` -> `3,830,061`. Old: "| **healthy graph** | | **3,071,110** | |" New: "| **healthy graph** | | **3,830,061** | |"
- `3,229,525` -> `3,830,062`. Old: "| **cancer graph** | | | **3,229,525** |" New: "| **cancer graph** | | | **3,830,062** |"

### Chapter III: 3.5.1 Co-Phosphorylation Edges
Changed: 1 sentence(s) with changed numbers; table rows: 5 removed, 9 added; figure caption changed; prose: 16 sentence(s) removed, 19 added.
- `(none)` -> `165, 165`. Old: "The two correlation sets are built identically and differ only in which eighteen channels they read." New: "The two correlation sets are built identically and differ only in which samples they read, the 165 normal samples for the healthy graph and the 165 tumor samples for the cancer graph."
- removed, `80` -> (gone): "Edges are emitted for the pairs whose absolute correlation falls above the **80th percentile** of the pooled distribution, signed into a positive and a negative relation."
- removed, `0.9` -> (gone): "A correlation of 0.9 computed from six channels competes on the same scale as one computed from eighteen, and no significance control is applied anywhere."
- removed, `3,507,117` -> (gone): "Measured over all 3,507,117 stored correlation edges of this build, the sample count behind an edge has its mode at the minimum of six."
- removed, `6, 575,318, 16.4%, 0.868` -> (gone): "| 6 | 575,318 | 16.4% | 0.868 |"
- removed, `7, 11, 1,482,199, 42.3%` -> (gone): "| 7 to 11 | 1,482,199 | 42.3% | |"
- removed, `12, 17, 1,116,641, 31.8%` -> (gone): "| 12 to 17 | 1,116,641 | 31.8% | |"
- removed, `18, 332,959, 9.5%, 0.898` -> (gone): "| 18 | 332,959 | 9.5% | 0.898 |"
- removed, `0.857, 0.898` -> (gone): "Mean absolute correlation varies only between 0.857 and 0.898 across the whole range, so the filter does not preferentially admit low-count pairs, which was a concern raised earlier in this work and is not supported."
- removed, `618, 4.9` -> (gone): "In all, **618** edges were removed on this ground, against 4.9 million retained, so the concern was real but the magnitude is negligible."
- removed claim: "For each condition the phosphorylation sheet is reduced to an abundance matrix over the sites of the node set, with multi-site peptides expanded so that a peptide carrying three localised sites contributes a row for each."
- removed claim: "A site is retained when at least six of its eighteen channels are measured."
- removed claim: "Pearson correlation is then computed between every retained pair of sites using pairwise complete observations, so each pair uses only the channels where both of its sites were quantified, subject to a minimum of six channels in c"
- removed claim: "Two properties of this construction matter for Chapter VI and are stated here and not there."
- removed claim: "First, the threshold is a percentile of the pooled distribution and takes no account of how many channels each correlation rests on."
- removed claim: "| Channels in common | Edges | Share | Mean absolute r |"
- removed claim: "What it does do is treat a correlation from six observations as equally trustworthy as one from eighteen."
- removed claim: "Figure 3.2 gives the full distribution."
- removed claim: "**Figure 3.2.** Distribution of the number of channels in common behind each stored co-phosphorylation edge, over six to eighteen, with the mean absolute correlation per bucket overlaid on a second axis."
- removed claim: "The mean is flat while the mass sits at the low end."
- removed claim: "Second, expanding multi-site peptides assigns one measurement to several sites, which forces those sites to correlate perfectly for a reason that is about the measurement and not about the biology."
- removed claim: "Such pairs are suppressed explicitly when the two sites rest on exactly the same peptide measurements."
- added `13,051, 85,157,775`: "For every pair of the 13,051 measured sites, 85,157,775 pairs, the Pearson correlation is computed over the samples in which both sites are measured, with a minimum of six shared samples; every pair meets that minimum in both cond"
- added: "The matrix of all pairs is never held in memory: correlations and shared-sample counts are computed by matrix products over blocks of sites, in one pass that finds the cutoffs and a second that emits the edges."
- added: "The rule is a percentile per sign and per condition."
- added `98, 2`: "A positive edge is kept when its correlation is at or above the 98th percentile of the positive correlations of that condition, and a negative edge when it is at or below the 2nd percentile of the negative correlations."
- added `13,051`: "Table 3.8 compares this rule with seven alternatives, counted over the 13,051 measured sites."
- added `100`: "**Table 3.8.** Co-phosphorylation edge rules considered. pXX keeps positive edges at or above the XXth percentile of positive r and negative edges at or below the (100 minus XX)th percentile of negative r; topK keeps an edge when "
- added: "Shared edges are the same site pair in both graphs."
- added: "The cutoffs of the chosen rule are given in the text."
- added: "| Rule | Normal edges | Normal sites with an edge | Tumor edges | Tumor sites with an edge | Shared | Jaccard |"
- added `4,257,893, 13,038, 4,257,890, 13,049, 1,119,148, 0.151`: "| p95 | 4,257,893 | 13,038 | 4,257,890 | 13,049 | 1,119,148 | 0.151 |"
- added `2,554,734, 12,997, 2,554,734, 13,032, 623,093, 0.139`: "| p97 | 2,554,734 | 12,997 | 2,554,734 | 13,032 | 623,093 | 0.139 |"
- added `1,703,156, 12,834, 1,703,157, 12,968, 395,623, 0.131`: "| **p98** | **1,703,156** | **12,834** | **1,703,157** | **12,968** | **395,623** | **0.131** |"
- added `851,579, 12,058, 851,580, 12,600, 185,313, 0.122`: "| p99 | 851,579 | 12,058 | 851,580 | 12,600 | 185,313 | 0.122 |"
- added `425,791, 10,543, 425,791, 11,647, 88,228, 0.116`: "| p99.5 | 425,791 | 10,543 | 425,791 | 11,647 | 88,228 | 0.116 |"
- added `283,502, 13,051, 275,440, 13,051, 31,976, 0.061`: "| top25 | 283,502 | 13,051 | 275,440 | 13,051 | 31,976 | 0.061 |"
- added `554,576, 13,051, 542,129, 13,051, 72,400, 0.071`: "| top50 | 554,576 | 13,051 | 542,129 | 13,051 | 72,400 | 0.071 |"
- added `1,076,988, 13,051, 1,059,016, 13,051, 162,257, 0.082`: "| top100 | 1,076,988 | 13,051 | 1,059,016 | 13,051 | 162,257 | 0.082 |"
- added `98`: "The 98th percentile was chosen."
- added `1.7, 961,364, 1,015,615, 1, 12,834, 12,968`: "It gives each graph about 1.7 million correlation edges, the same order as the 961,364 to 1,015,615 correlation edges of the Experiment 1 liver networks, while 12,834 normal and 12,968 tumor sites keep at least one correlation edg"
- added `99`: "One step stricter, at the 99th percentile, about a thousand sites lose every correlation edge in the healthy graph."
- added `80, 1, 17.0`: "The 80th percentile used in Experiment 1 would keep about 17.0 million edges per graph."
- added `395,623, 0.131`: "The healthy and cancer edge sets overlap in 395,623 site pairs, a Jaccard index of 0.131, so the two graphs differ in most of their correlation edges."
- added `85,157,775, 98, 80`: "**Figure 3.2.** Distribution of the Pearson correlation over all 85,157,775 site pairs, for normal and for tumor samples, with the 98th percentile cutoffs used for the graphs and the 80th percentile cutoffs marked for comparison."
- added: "The tumor distribution is narrower, so the same percentile gives lower cutoffs."
- added `0.428, -0.372, 0.476, -0.414`: "The tumor distribution is narrower than the normal one (Figure 3.2), so the same percentile corresponds to a lower absolute correlation in tumor: r at or above 0.428 or at or below -0.372, against 0.476 and -0.414 in normal."
- added: "Using a percentile per condition, and not one absolute cutoff, gives the two graphs the same number of correlation edges, so a difference between them is a difference in which sites are connected and not in how many edges each gra"
- added `98, 217, 83`: "At the 98th percentile, 217 measured sites have no healthy correlation edge and 83 no cancer one; all of them keep their `has_site` edge."
- added `1`: "The rule carries no significance test and no multiple-testing correction, as in Experiment 1."

### Chapter III: 3.5.2 Pathway Cliques and Their Size Limits
Changed: 1 sentence(s) with changed numbers; prose: 2 sentence(s) removed, 1 added.
- `(none)` -> `100, 50`. Old: "Two caps apply, `MAX_SITE_CLIQUE = 50` for PTMsigDB and `MAX_PROTEIN_CLIQUE = 100` for MSigDB, and a row whose membership exceeds its cap is dropped whole and not truncated." New: "Two caps apply, 50 members for a PTMsigDB set and 100 for an MSigDB set, and a row whose membership exceeds its cap is dropped whole and not truncated."
- removed, `113, 3, 703, 932` -> (gone): "This was observed directly: enabling the phosphatase multi-site expansion of Section 3.8 adds 113 sites and 3 proteins to the node set, and `site_same_pathway` falls by 703 edges while `protein_same_pathway` falls by 932, because "
- removed claim: "The three proteins responsible are HIST1H3A, RHO and SLC9A3R1."
- added: "Section 4.12.1 reports an alternative that replaces the cliques by pathway nodes."

### Chapter III: 3.5.3 Relations Not Enabled
Changed: 1 sentence(s) with changed numbers; prose: 2 sentence(s) removed, 1 added.
- `30,793` -> `(none)`. Old: "PTMcode2 site-site co-evolution (Minguez et al., 2015) is read and its edge count is reported, 30,793 edges available in the union node set, but it is not enabled in the builds used in this thesis." New: "PTMcode2 site-site co-evolution (Minguez et al., 2015) is read but is not enabled in the builds used in this thesis."
- removed claim: "The relation remains available for a later study."
- removed claim: "Protein co-expression edges are not built at all, for the reason in Section 3.3.1."
- added: "Protein co-expression edges are not built: the healthy and cancer graphs differ by design in their site correlations alone."

### Chapter III: 3.6.1 The Identifier Map
Changed: 2 sentence(s) with changed numbers; prose: 2 sentence(s) removed, 0 added.
- `(none)` -> `1`. Old: "The map was previously a spreadsheet export, which was **silently truncated at 1,048,576 lines**, exactly the row limit of the spreadsheet application that produced it." New: "The map used in Experiment 1 was a spreadsheet export, which was **silently truncated at 1,048,576 lines**, exactly the row limit of the spreadsheet application that produced it."
- `(none)` -> `2`. Old: "That file is replaced by STRING's own distribution files for release 12.5, a protein information file with 19,699 human proteins and an alias file with 3,889,207 rows." New: "Experiment 2 replaces that file with STRING's own distribution files for release 12.5, a protein information file with 19,699 human proteins and an alias file with 3,889,207 rows."
- removed, `955, 49,545, 50,500` -> (gone): "Replacing the map recovered **955** interaction edges, raising `ppi_high_confidence` from 49,545 to 50,500."
- removed claim: "These are edges between proteins that were already declared as nodes and whose identifiers the truncated file could not resolve."

### Chapter III: 3.6.2 Symbol Normalization
Changed: table rows: 8 removed, 0 added; prose: 10 sentence(s) removed, 3 added.
- removed, `19,699` -> (gone): "| STRING proteins | 19,699 |"
- removed, `19,399` -> (gone): "| with at least one UniProt accession | 19,399 |"
- removed, `3,124` -> (gone): "| PhosphoSitePlus accessions available | 3,124 |"
- removed, `2,685` -> (gone): "| liver accessions available | 2,685 |"
- removed, `4,707` -> (gone): "| symbols confirmed unchanged by an accession lookup | 4,707 |"
- removed, `53` -> (gone): "| **symbols renamed** | **53** |"
- removed, `1` -> (gone): "| ambiguous, left unchanged | 1 |"
- removed, `53, 29, 24` -> (gone): "Of the 53 renames, 29 resolve to a PhosphoSitePlus symbol and 24 to a liver symbol."
- removed, `261, 221, 36, 4` -> (gone): "Where the spreadsheet map and the STRING file disagree on a symbol, 261 cases, 221 resolve to the STRING symbol, 36 to the spreadsheet symbol and 4 to a third symbol that neither file proposes."
- removed, `6, 221, 215` -> (gone): "Only 6 of the 221 are confirmed by an accession lookup; the remaining 215 keep STRING's symbol by default because no PhosphoSitePlus or liver accession reaches them, which is to say they are proteins this work has no opinion about"
- removed, `53, 0, 0` -> (gone): "Of the 53 renames, 0 have a PhosphoSitePlus kinase as their source and 0 have a PhosphoSitePlus labeled substrate as their source."
- removed claim: "**Table 3.7.** Symbol resolution over the STRING protein set."
- removed claim: "| | Count |"
- removed claim: "Three kinases were affected, and all three land on the symbol PhosphoSitePlus uses, which is the symbol the graph already used, so their interaction edges now attach to the existing kinase nodes instead of to a near-miss variant."
- removed claim: "`ENSP00000337194` resolves from `PRP4K` to `PRPF4B`, `ENSP00000349458` from `ICK` to `CILK1`, and `ENSP00000483989` keeps `CSNK2B-2`."
- removed claim: "That last one is a loose end and not a success: it is a separate STRING protein whose only accession is not carried by PhosphoSitePlus, so it cannot be merged onto `CSNK2B` without guessing, and as an undeclared node its interacti"
- removed claim: "The single ambiguous case is `UBA52`, which resolves to both `UBA52` and `UBA52-RPS27A-UBB-UBC`, the second being a merged gene-symbol cell in the liver data of the kind that arises when a peptide is shared between ubiquitin genes"
- removed claim: "A rename only ever moves a STRING endpoint onto an existing node identifier; it never moves a node identifier off itself."
- added: "CoPheeMap labels its rows with STRING gene symbols, so every one of its symbols passes through this resolution."
- added `2, 153, 147`: "On the Experiment 2 build, 153 STRING symbols are renamed, which changes the name of 147 site rows; one symbol is ambiguous and left as it is; and three site names merge with another site of the same name after renaming."
- added `14,596`: "All 14,596 kinase-site labels are present in the built graph."

### Chapter III: 3.7 What Experiment 2 Fixes (was: 3.7 Experiment 2: What the Rebuild Fixed)
Changed: 4 sentence(s) with changed numbers; prose: 7 sentence(s) removed, 6 added.
- `33, 4,550, 525` -> `10,078, 258, 305`. Old: "| proteins at degree 1 or below | 1,133 of 3,195, median degree 1 | 33 of 4,550, median degree 525 |" New: "| proteins at degree 1 or below | 1,133 of 3,195, median degree 1 | 258 of 10,078, median degree 305 |"
- `21, 24, 70` -> `113, 15, 15`. Old: "| components, embedding graph | 122 with correlation edges, 998 base only | 21 healthy, 24 cancer, 70 base only |" New: "| components, embedding graph | 122 with correlation edges, 998 base only | 15 healthy, 15 cancer, 113 base only |"
- `19,423, 19,476, 99.7%` -> `32,348, 32,384, 99.9%`. Old: "| largest component | 17,463 of 17,731, 98.5% | 19,423 of 19,476, 99.7% |" New: "| largest component | 17,463 of 17,731, 98.5% | 32,348 of 32,384, 99.9% |"
- `21` -> `15`. Old: "The spectral embedding of Section 4.2.3 fails in proportion to the number of connected components, so a graph with 122 components and a graph with 21 are not merely cosmetically different; the first makes the e" New: "The spectral embedding of Section 4.2.3 has one null dimension per connected component, so a graph with 122 components and a graph with 15 are not merely cosmetically different."
- removed, `1` -> (gone): "Section 3.3 describes the Experiment 1 networks and reports their results in their own right."
- removed, `2` -> (gone): "This section states the three defects an audit of them found, each of which Experiment 2 was built to fix."
- removed, `1, 2` -> (gone): "The Experiment 1 column is the audit of the Liver FC network; the Experiment 2 column is the same audit rerun against the union build."
- removed, `2, 1` -> (gone): "Experiment 2 was written as a new module instead of as a patch, because fixing the first defect requires deriving the protein node set after the site parents are known, which reverses the order the Experiment 1 builder is organize"
- removed claim: "All three are structural rather than marginal."
- removed claim: "**Table 3.8.** The three defects before and after."
- removed claim: "Wiring the previously undeclared proteins into pathway and interaction edges is what collapsed the fragmentation."
- added `1`: "An audit of the Experiment 1 networks found three structural defects."
- added `1, 2`: "They are reported here because each is a finding about the Experiment 1 results, and because the Experiment 2 construction was organized to avoid them."
- added `2`: "The CoPheeMap tables are site-level, one row per site, so this defect cannot arise in Experiment 2."
- added `2`: "Experiment 2 derives the protein node set after the site parents are known, so every site's protein is declared before any edge is built, and its audit finds no nan-like identifier."
- added `2`: "Table 3.9 sets the audit of the Liver FC network beside the same audit of the Experiment 2 build."
- added `1, 2`: "**Table 3.9.** The Experiment 1 defects and the same checks on the Experiment 2 build."

### Chapter III: 3.8 The Phosphatase Source: A Correction and an Expansion
Changed: 1 sentence(s) with changed numbers; prose: 1 sentence(s) removed, 0 added.
- `4.9` -> `5.5`. Old: "Two changes were made to the DEPOD input, both of which affect a relation that is 946 of 4.9 million edges and neither of which can change any measured result." New: "Two changes were made to the DEPOD input, both of which affect a relation of 946 edges among 5.5 million and neither of which can change any measured result."
- removed, `500, 500` -> (gone): "The builder diff confirms this: 500 edges before and 500 after, with exactly four changes, all of them the swapped row."

### Chapter III: 3.10.1 Referential Integrity (was: 3.9.1 Referential Integrity)
Changed: 1 sentence(s) with changed numbers; prose: 0 sentence(s) removed, 1 added.
- `(none)` -> `1, 2`. Old: "The audit that found the defects in Section 3.7 was rerun against the rebuilt graph." New: "The audit that found the Experiment 1 defects was run against the Experiment 2 build."
- added `2`: "**Table 3.10.** Referential integrity of the Experiment 2 build."

### Chapter III: 3.10.2 Component Counts (was: 3.9.2 Component Counts)
Changed: 4 sentence(s) with changed numbers; prose: 1 sentence(s) removed, 5 added.
- `19,271, 70` -> `113, 2,112,309, 32,023`. Old: "| base relations only | 70 | 19,271 |" New: "| shared relations only | 2,112,309 | 113 | 32,023 |"
- `19,423, 21` -> `15, 3,815,465, 32,348`. Old: "| base plus control correlation, the healthy graph | 21 | 19,423 |" New: "| shared plus normal correlation, the healthy graph | 3,815,465 | 15 | 32,348 |"
- `19,417, 24` -> `15, 3,815,466, 32,348`. Old: "| base plus cancer correlation, the cancer graph | 24 | 19,417 |" New: "| shared plus tumor correlation, the cancer graph | 3,815,466 | 15 | 32,348 |"
- `(none)` -> `2`. Old: "**Figure 3.3.** Component-size distribution of the three embedding graphs, on log axes, showing the giant component and the small remainder." New: "**Figure 3.3.** Component sizes of the three Experiment 2 embedding graphs, largest first, on log axes, showing the giant component and the small remainder."
- removed, `19,476` -> (gone): "Component counts are reported on the 19,476 nodes carrying at least one edge; four nodes carry none."
- added `32,384`: "Component counts follow the embedding-graph convention of Section 3.2.4 and cover the 32,384 nodes that carry at least one edge once `phosphorylates` is removed."
- added `139`: "The other 139 declared nodes have no edge besides `phosphorylates` and are outside both embedding graphs."
- added `2`: "**Table 3.11.** Components of the Experiment 2 embedding graphs."
- added: "The fourteen components outside the giant one are small, two to four nodes each, with the same sizes in both graphs."
- added `113, 15`: "The correlation edges reduce the 113 components of the shared block to 15."

### Chapter III: 3.10.3 Reproducibility (was: 3.9.3 Reproducibility)
Changed: prose: 6 sentence(s) removed, 2 added.
- removed claim: "The union graph was built twice from the same inputs."
- removed claim: "Every relation count is identical, and the check is stronger than counts: the two builds are **byte-identical once decompressed**, with md5 `ba81c5282503a4b317f6d20a5b3dc450` for the node file and `75a91dbbbc9ecda7650a0adbfba9f257"
- removed claim: "That record identifies the code behind a given graph, but it cannot on its own establish that two graphs are identical, because the build writes the metadata file as it runs."
- removed claim: "The file hashes above are the reproducibility evidence."
- removed claim: "The build also records a read audit, a list of every file it opened, which confirms that no cached intermediate is consulted and that the graph is a function of the raw sources and the liver workbook alone."
- removed claim: "The audit is clean in both builds."
- added `1, 80, 2, 11`: "The block-wise correlation computation of Section 3.5.1 was verified against the pairwise implementation used before it, on the Experiment 1 workbook at the 80th percentile: it reproduces that implementation's correlation edges ex"
- added: "The build is a function of the raw sources of Table 3.3 alone, and Appendix A lists the commands that regenerate it."

### Chapter III: 3.11 Summary (was: 3.10 Summary)
Changed: 1 sentence(s) with changed numbers; prose: 4 sentence(s) removed, 3 added.
- `1,396,759, 1,674,351, 1,832,766, 19,480` -> `1,703,156, 1,703,157, 13.1%, 165, 165, 2, 2,126,905, 32,523, 98`. Old: "The two graphs used in this thesis share 19,480 nodes and 1,396,759 edges and differ only in which eighteen samples their co-phosphorylation edges are computed from, 1,674,351 edges for the healthy graph agains" New: "The Experiment 2 graphs share 32,523 nodes and 2,126,905 edges and differ only in which samples their co-phosphorylation edges are computed from, 1,703,156 edges from 165 normal samples for the healthy graph an"
- removed, `14,596` -> (gone): "All 14,596 known kinase-site labels are retained."
- removed, `1` -> (gone): "The three structural defects found in Experiment 1 are fixed and verified at zero, the identifier map is no longer truncated, the interaction source is identified and the phosphatase source is corrected."
- removed claim: "The build is byte-reproducible and records what it read."
- removed claim: "The provenance of the liver dataset is unresolved and nothing in the thesis cites it."
- added `13,051, 14,596, 1`: "The 13,051 measured sites are placed on UniProt canonical positions by their sequence windows, all 14,596 known kinase-site labels are retained, and the structural defects found in Experiment 1 are absent from the build."
- added `15, 32,348, 32,384`: "Each graph has 15 components with a giant component of 32,348 of 32,384 nodes."
- added: "The pairing of the CoPheeMap samples is inferred from their numbering."

### Chapter IV: 4.1 Overview
Changed: 2 sentence(s) with changed numbers; prose: 1 sentence(s) removed, 2 added.
- `(none)` -> `1`. Old: "**Leave-one-out** holds out one known edge at a time and asks where the held-out kinase lands among its competitors, which measures recovery of known biology." New: "**Leave-one-out** holds out one known edge at a time and asks where the held-out kinase lands among its competitors, which measures recovery of known biology; it is the regime of Experiment 1."
- `(none)` -> `2`. Old: "**Predict-all** fits one model per graph and scores every pair without holding anything out, which produces a complete rank matrix and is what the healthy-versus-cancer comparison requires." New: "**Predict-all** fits one model per graph and scores every pair without holding anything out, which produces a complete rank matrix and is what a comparison between two graphs requires; it is the regime of Exper"
- removed, `1` -> (gone): "Section 4.8 describes the four controls that test that claim, and Chapter V reports that two of them failed on Experiment 1."
- added `1, 2`: "Section 4.7 describes the controls that test that claim in Experiment 1, and Section 4.10 the controls and the selection rule of Experiment 2."
- added `2`: "Section 4.4 describes the change of feature design that Experiment 2 required, which is the main methodological step between the two experiments."

### Chapter IV: 4.2.1 The Strategy Interface
Changed: 1 sentence(s) with changed numbers.
- `(none)` -> `2`. Old: "Three strategies are used in this thesis and a fourth is retained but not used." New: "Three strategies are used in this thesis, and a fourth, Residual2Vec, was tested in Experiment 2 and not adopted (Section 4.12.2)."

### Chapter IV: 4.2.2 Random-Walk Embeddings
Changed: prose: 1 sentence(s) removed, 0 added.
- removed claim: "One null run was quarantined for exactly this reason."

### Chapter IV: 4.2.3 Spectral Embeddings and the Null-Space Defect
Changed: table rows: 5 removed, 0 added; figure caption changed; prose: 12 sentence(s) removed, 1 added.
- removed, `60` -> (gone): "**Figure 4.2.** The eigenvalue spectrum of the normalized Laplacian for the rebuilt healthy graph, the lowest 60 eigenvalues on a log scale, with the C-dimensional null space shaded and the first genuinely non-zero eigenvalue mark"
- removed, `19,358, 29, 1, 0.0009, 2, 32` -> (gone): "| earlier, 19,358 edge-bearing, C = 29 | `k = 33`, drop 1 (original) | 0.0009 | 2 of 32 |"
- removed, `19,358, 29, 1, 1.0000, 21, 32` -> (gone): "| earlier, 19,358 edge-bearing, C = 29 | `k = C + 33`, drop 1 | 1.0000 | 21 of 32 |"
- removed, `19,358, 29, 1.0000, 32, 32` -> (gone): "| earlier, 19,358 edge-bearing, C = 29 | `k = C + 33`, drop all C (the repair) | **1.0000** | **32 of 32** |"
- removed, `19,476, 21, 1, 1.0000, 25, 32` -> (gone): "| current, 19,476 edge-bearing, C = 21 | `k = 33`, drop 1 (original) | 1.0000 | 25 of 32 |"
- removed, `19,476, 21, 1.0000, 32, 32` -> (gone): "| current, 19,476 edge-bearing, C = 21 | `k = C + 33`, drop all C (the repair) | **1.0000** | **32 of 32** |"
- removed, `3` -> (gone): "All Test 3 runs in this thesis have it on."
- removed, `-0.9995, -0.4362` -> (gone): "Section 5.6 reports its ranking correlating with graph degree at Spearman -0.9995, against node2vec's -0.4362."
- removed claim: "**The defect.** The normalized Laplacian of a graph with C connected components has a C-dimensional null space, and the original implementation requested exactly `dimensions + 1` eigenvectors and discarded one."
- removed claim: "**The repair** has two halves, and both are necessary."
- removed claim: "**Table 4.1.** The repair measured on two builds of the healthy graph."
- removed claim: "The solver is asked for `dimensions + 1 = 33` vectors regardless of C, so the number left over above the null space is `33 - C`: four on the earlier build and twelve on the current one."
- removed claim: "Two things follow."
- removed claim: "The repair is opt-in, controlled by a `drop_null_space` flag that defaults to false, so every result produced before it reproduces unchanged."
- removed claim: "Section 5.9 reports its verification."
- removed claim: "Two properties that a spectral embedding might be expected to have do not hold on this graph, where they are inverted."
- removed claim: "And the spectral embedding does share node2vec's hub bias here:"
- added `2`: "It is the embedding of every Experiment 2 result."

### Chapter IV: 4.2.4 Dimensions (was: 4.2.5 Dimensions)
Changed: 1 sentence(s) with changed numbers.
- `64` -> `(none)`. Old: "All embeddings in this thesis use 32 dimensions per sub-embedding, giving 64 for the concatenated variant, and the feature counts that follow in Section 4.4 are those of a 32-dimensional sub-embedding." New: "All embeddings in this thesis use 32 dimensions, and the feature counts that follow in Section 4.4 are those of a 32-dimensional embedding."

### Chapter IV: 4.4 Pair Features
Changed: prose: 8 sentence(s) removed, 0 added.
- removed claim: "A kinase embedding K and a site embedding S are combined into one feature vector by horizontal concatenation of four blocks,"
- removed claim: "$$x(K, S) = [\,K,\;"
- removed claim: "S,\; |K - S|,\;"
- removed claim: "K \odot S\,]$$"
- removed claim: "where the absolute difference and the Hadamard product are taken element-wise."
- removed claim: "That is a property of the embeddings and not of the feature layout, and Section 5.6 gives the mechanism."
- removed claim: "A feature layout dropping the K and S blocks and keeping only the relational ones was proposed as a diagnostic."
- removed claim: "**No such run exists.** It is listed in Section 7.3 as future work and no result in this thesis depends on it."

### Chapter IV: 4.5 The Classifier and Its Negatives
Changed: 2 sentence(s) with changed numbers; prose: 0 sentence(s) removed, 1 added.
- `(none)` -> `1`. Old: "Measured on the frozen trial set, only **55 of 420** candidate kinases are ever used as a negative and **361 of the 415 scored kinases, 87.0%**, never are." New: "Measured on the frozen trial set of Experiment 1, only **55 of 420** candidate kinases are ever used as a negative and **361 of the 415 scored kinases, 87.0%**, never are."
- `(none)` -> `1`. Old: "Every run reported in Chapter V uses it except those explicitly labeled random-negative, and the reason for not adopting the fix is comparability with the frozen trial set and not a judgement that the defect do" New: "Every Experiment 1 run reported in Chapter V uses it except those explicitly labeled random-negative, and the reason for not adopting the fix is comparability with the frozen trial set and not a judgement that "
- added `2, 435, 511,744, 2`: "In Experiment 2 the classifier is trained on every known pair whose kinase and site both have an embedding, with negatives drawn by the same rule from all 435 candidate kinases, which gives **511,744 training pairs**; the training"

### Chapter IV: 4.6.4 Within-Category Rank
Changed: prose: 0 sentence(s) removed, 1 added.
- added `2`: "Experiment 2 uses the same three categories, counted over the distinct substrate sites of each kinase in its graph, to stratify its results."

### Chapter IV: 4.7 Evaluation Controls (was: 4.8 Evaluation Controls)
Changed: 1 sentence(s) with changed numbers.
- `(none)` -> `1`. Old: "Four controls are used." New: "Four controls are used in Experiment 1."

### Chapter IV: 4.7.1 The Degree-Preserving Null (was: 4.8.1 The Degree-Preserving Null)
Changed: prose: 2 sentence(s) removed, 1 added.
- removed, `3, 150` -> (gone): "Test 3 therefore uses twenty draws at 150 sites and reads a margin against the distribution, which Section 4.9.3 describes."
- removed claim: "At all sites the sweep that exists is five draws, so every all-sites figure in Chapter V rests on five."
- added `2`: "A selection rule therefore needs many draws, and Experiment 2 uses fifty (Section 4.10.3)."

### Chapter IV: 4.7.2 The Seed Control (was: 4.8.2 The Seed Control)
Changed: prose: 0 sentence(s) removed, 1 added.
- added: "For a stochastic embedding it measures the noise floor that a real difference has to exceed, which is how it is used in Section 4.12.2."

### Chapter IV: 4.8 KSEA (was: 4.9.5 KSEA)
Changed: prose: 1 sentence(s) removed, 1 added.
- removed claim: "Section 5.15 shows a case where the two differ by three log2 units."
- added `1`: "Kinase-substrate enrichment analysis is used in Experiment 1."

### Chapter IV: 4.9 Predict-All Inference (was: 4.7 Predict-All Inference)
Changed: prose: 5 sentence(s) removed, 4 added.
- removed, `3` -> (gone): "Test 3 passes it **off**, deliberately: the specification asked for no cross validation and for the trained data itself to be ranked, because the quantity of interest is the shift between two graphs and not held-out accuracy."
- removed claim: "Leakage is handled in two tiers."
- removed claim: "A pair that is a known positive is scored by a model trained with only that one edge masked."
- removed claim: "This masking is controlled by a flag."
- removed claim: "Section 4.9.3 states that choice as a limitation."
- added `2`: "The Experiment 2 comparison runs with the masking off."
- added: "The quantity of interest is the shift of every kinase between two graphs, not held-out accuracy, so every pair, known pairs included, is scored by one global model per graph."
- added `2`: "Both arms are scored the same way, so the masking choice cannot create a difference between them; it does mean that the recovery of known pairs reported for Experiment 2 is measured on training labels."
- added `1,407, 299`: "Held-out accuracy is measured separately by five-fold cross-validation over the 1,407 known pairs whose site is measured and whose kinase is in the strict set, split by pair with a fixed seed: each fold's pairs are removed from th"

### Chapter IV: 4.9.1 Chunking the Scoring (was: 4.7.1 Chunking the Scoring Cache)
Changed: prose: 4 sentence(s) removed, 2 added.
- removed, `14,930, 432, 6,449,760, 128, 6.2, 256, 12.3, 15.9, 1.05` -> (gone): "At 14,930 sites and 432 candidate kinases there are 6,449,760 pairs, which at 128 features is 6.2 GiB for a spectral run and at 256 features is 12.3 GiB for a concatenated one, on a machine with 15.9 GiB that also has to hold the "
- removed, `3.27, 150, 3.26, 2,000, 3.32, 6,000` -> (gone): "Measured peaks are flat in the site count, 3.27 GiB at 150 sites, 3.26 at 2,000 and 3.32 at 6,000, because the peak is set by loading the graph."
- removed, `3.41, 3.72` -> (gone): "All-sites runs peaked at 3.41 to 3.72 GB."
- removed claim: "The feature matrix for all pairs does not fit in memory."
- added `2, 299, 13,051, 3,902,249, 128, 4, 15.9`: "In Experiment 2 each graph scores 299 kinases at 13,051 sites, 3,902,249 pairs, and the embedding-feature model's 128 features would otherwise hold about 4 GB at once on a machine with 15.9 GiB that also holds the graph, the embed"
- added `3.3, 5.1, 2.03`: "Each pair-only run, two embeddings, two fits and the scoring of both graphs, took 3.3 to 5.1 minutes and peaked at 2.03 GiB."

### Chapter IV: 4.11.1 Test 1: Kinase Activity by RokaiXplorer (was: 4.9.1 Test 1: Kinase Activity by RokaiXplorer)
Changed: prose: 3 sentence(s) removed, 7 added.
- removed, `0.1` -> (gone): "UniProt human as the reference proteome, PhosphoSitePlus and Signor as annotation sources, kinase-substrate, protein interaction, structural distance and co-evolution as the network components, a minimum of three substrates, false"
- removed claim: "RokaiXplorer is run on the liver phosphoproteomics to infer kinase activity independently of the graph."
- removed claim: "Settings are recorded with the result:"
- added: "It infers kinase activity from the phosphoproteomics alone, independently of the graph."
- added `165, 165`: "Its input is the CoPheeMap phosphosite table on UniProt canonical positions (Section 3.3.3), with the 165 normal samples as controls and the 165 tumor samples as cases, phosphorylation data only and UniProt human as the reference."
- added: "The application takes the log2 of its input itself, so the values are written back as intensities."
- added `2, 1, 0.1`: "The minimum number of substrates per kinase is set to 2 and, in a second run, to 1, with the analysis threshold and the table threshold set alike, and the false discovery cutoff is 0.1."
- added `148, 162, 0.1`: "At a minimum of two substrates, 148 of the 162 scored kinases are significant at FDR 0.1, so significance does not discriminate and kinases are read by their z score."
- added: "A kinase's RokaiXplorer direction **agrees** with its tumor shift when it gains predicted relevance in tumor and its activity is up, or loses relevance and its activity is down."
- added: "A kinase RokaiXplorer cannot score carries no evidence either way."

### Chapter IV: 4.13 Metrics and Statistics (was: 4.10 Metrics and Statistics)
Changed: 2 sentence(s) with changed numbers; prose: 2 sentence(s) removed, 2 added.
- `(none)` -> `1`. Old: "Ranking is reported as the median adjusted rank and as Hit@10 and Hit@20, the fraction of trials whose adjusted rank is at most 10 or 20." New: "Experiment 1 ranking is reported as the median adjusted rank and as Hit@10 and Hit@20, the fraction of trials whose adjusted rank is at most 10 or 20."
- `20, 206, 432` -> `299, 50, 59`. Old: "At N = 20 and n = 432 that is 206 kinases for q = 0.10." New: "At N = 50 and n = 299 that is 59 kinases for q = 0.10."
- removed claim: "These are absolute cutoffs, not percentiles."
- removed claim: "This is arithmetic rather than evidence, and it is stated so that a zero count from the empirical test is not read as a finding."
- added `2, 299, 10, 20, 10`: "Experiment 2 recovery of known pairs is reported as the median rank of the known kinase at its site among the 299, and the number of known pairs ranked within the top 10 and the top 20; site specificity is reported as the number o"
- added: "This is arithmetic rather than evidence, and it is why the candidate rule of Section 4.10.3 combines beating every null with a z test and does not rest on an empirical p."

### Chapter IV: 4.14 Summary (was: 4.11 Summary)
Changed: 2 sentence(s) with changed numbers; prose: 3 sentence(s) removed, 3 added.
- `(none)` -> `1, 2`. Old: "Two evaluation regimes serve two purposes, recovery of known biology by leave-one-out and a complete rank matrix by predict-all." New: "Two evaluation regimes serve two purposes, recovery of known biology by leave-one-out in Experiment 1 and a complete rank matrix by predict-all in Experiment 2."
- `(none)` -> `2`. Old: "The spectral embedding shipped the Laplacian null space as between a third and a half of its dimensions until it was repaired, and the repair is what makes a reproducible between-graph comparison possible." New: "The spectral embedding shipped the Laplacian null space as between a third and a half of its dimensions until it was repaired, and the repair is what makes a reproducible comparison between two graphs possible;"
- removed, `1` -> (gone): "Two of them failed on Experiment 1."
- removed claim: "And the feature layout gives the classifier a per-kinase constant that the context embeddings leave almost nothing else to work with."
- removed claim: "Four controls are defined, and they are reported in Chapter V whether they passed or failed."
- added `2, 99.3%`: "And a feature that depends only on the kinase gives every site the same ranking: in Experiment 2 such a term carried 99.3% of the within-site score variance, which is why the final model keeps only the cosine, motif and motif-miss"
- added `2, 299`: "Experiment 2 measures context as the paired per-site rank shift of each of 299 kinases between the healthy and the cancer graph, and selects a kinase only when its shift beats all fifty degree-preserving nulls and passes a Holm co"
- added: "Pathway nodes and Residual2Vec were tested as alternatives and not adopted."

### Chapter V: CHAPTER V: RESULTS
Changed: prose: 8 sentence(s) removed, 3 added.
- removed, `1` -> (gone): "Part A evaluates Experiment 1 and reports the controls it failed, which stands as a validation study in its own right."
- removed, `2` -> (gone): "Part B reports the Experiment 2 graphs and the reproducibility work that made a sound comparison possible."
- removed claim: "Supersedes `chapter_05_experiments_and_results.md`, which it > absorbs and reorganizes into four parts."
- removed claim: "Every number carries the artifact it > came from in an HTML comment."
- removed claim: "Where a figure does not yet exist it is marked > and its data source is named."
- removed claim: "This chapter has four parts."
- removed claim: "Part C reports the three validation tests."
- removed claim: "Part D reports the single candidate the pipeline nominates and what that candidate rests on."
- added `1, 2`: "This chapter reports Experiment 1 in Sections 5.1 to 5.9 and Experiment 2 in Sections 5.10 to 5.24."
- added `1, 1`: "The Experiment 1 sections apply the controls of Section 4.7 to the four Experiment 1 networks of Section 3.2, in which the curated Generic network is compared with the three liver-derived networks built from the control samples, t"
- added: "Appendix F holds the detailed tables behind each measurement."

### Chapter V: 5.3 The Degree-Preserving Null
Changed: prose: 0 sentence(s) removed, 1 added.
- added `6,894`: "**Table 5.1.** Generic against Liver FC and against the degree-preserving null, spectral embedding, over the 6,894 rankable trials."

### Chapter V: 5.5 The Popularity Baseline
Changed: prose: 0 sentence(s) removed, 1 added.
- added `6,894`: "**Table 5.2.** The popularity baseline and the models over the 6,894 rankable trials."

### Chapter V: 5.6 The Mechanism: The Ranking Is Graph Degree
Changed: 1 sentence(s) with changed numbers; prose: 0 sentence(s) removed, 1 added.
- `(none)` -> `95.5%`. Old: "Of the edges touching a candidate kinase, excluding the prediction target:" New: "Of the edges touching a candidate kinase, excluding the prediction target, 95.5% are pathway edges (Table 5.3)."
- added: "**Table 5.3.** Edges touching a candidate kinase, by relation, excluding the prediction target."

### Chapter V: 5.7 Negative Sampling
Changed: 1 sentence(s) with changed numbers.
- `(none)` -> `1`. Old: "The sampler defect is real and it is not the explanation for anything in Part A." New: "The sampler defect is real and it is not the explanation for anything in Experiment 1."

### Chapter V: 5.8 KSEA and the Rankings (was: 5.18 KSEA and the Rankings)
Changed: prose: 1 sentence(s) removed, 1 added.
- removed claim: "Two corrections to the KSEA results as previously reported."
- added `1`: "Two points about the KSEA results on the Experiment 1 workbook."

### Chapter V: 5.9 Summary of Experiment 1 (was: 5.8 Part A Summary)
Changed: prose: 2 sentence(s) removed, 3 added.
- removed claim: "Both halves of that mechanism are addressable."
- removed claim: "Part B reports the repair of the embedding defect and the rebuilt graphs that make a clean comparison possible, and Section 7.2 carries the magnitude threshold of Section 5.6.1 forward as the change the geometry says to make next."
- added `1`: "**Table 5.4.** The Experiment 1 controls and the outcome of each."
- added `2`: "Experiment 2 addresses each part of that mechanism."
- added: "It repairs the embedding, builds two graphs on one shared node set and, as Section 5.11 reports, removes the per-kinase constant from the features."

### Chapter V: 5.17 Test 1: Kinase Activity by RokaiXplorer (was: 5.12 Test 1: Kinase Activity by RokaiXplorer)
Changed: table rows: 5 removed, 0 added; prose: 5 sentence(s) removed, 11 added.
- removed, `0.1` -> (gone): "RokaiXplorer was run locally on the liver phosphoproteomics with UniProt human as the reference proteome, PhosphoSitePlus and Signor annotations, kinase-substrate, protein interaction, structural distance and co-evolution network "
- removed, `96` -> (gone): "| kinases scored | 96 |"
- removed, `55` -> (gone): "| kinases significant | 55 |"
- removed, `533` -> (gone): "| unique target sites | 533 |"
- removed, `126` -> (gone): "| target sites significant | 126 |"
- removed, `-0.430, -11.754, 67, +0.597, 4.764, 3` -> (gone): "The most strongly down-regulated kinase is PRKACA, activity -0.430 at a z of -11.754 over 67 substrates, and the most strongly up-regulated is CDKL5, activity +0.597 at a z of 4.764 over 3 substrates."
- removed, `6,571, 8,149, 5,157` -> (gone): "Of 6,571 phosphopeptide rows none lack an accession and three carry no parseable site, giving 8,149 site rows and 5,157 distinct sites once duplicate measurements are averaged."
- removed claim: "| Quantity | Count |"
- removed claim: "That asymmetry in substrate count is relevant to Part D."
- removed claim: "Site coverage of the input is essentially complete, because both liver sheets carry UniProt accessions directly and no mapping through gene symbols is required."
- added `162, 234`: "RokaiXplorer scores 162 kinases at a minimum of two substrates and 234 at a minimum of one."
- added `148, 162, 0.1`: "At two substrates 148 of the 162 are significant at FDR 0.1, so kinases are read by their z score."
- added `64.05, 63.94, 42.67, -29.67, -28.44, -27.33`: "The largest z scores are CDK2 at 64.05, CDK1 at 63.94 and CDC7 at 42.67, all up in tumor, and the most negative are CAMK2G at -29.67, PRKCZ at -28.44 and PRKG2 at -27.33."
- added `+0.448, 24.15`: "CDKL5 has the highest activity of any kinase, +0.448, at a z score of 24.15."
- added: "The export at a minimum of one substrate lists RET twice, under its canonical accession and under an isoform, and the row with more substrates is kept."
- added `23, 6, 12`: "Of the 23 pair-only candidates, RokaiXplorer scores 6 at a minimum of two substrates and 12 at a minimum of one."
- added `2, 6, 4`: "At two substrates 2 of the 6 agree in direction with the tumor shift, CDKL5 and HCK, and 4 disagree, CDK16, PRKACB, ROCK1 and EIF2AK2."
- added `5, 12`: "At one substrate 5 of the 12 agree, RIPK2, FGR, CDKL5, HCK and MAP3K1."
- added: "Agreement is therefore no better than an even split, which is expected when the two tests measure different things:"
- added `299`: "RokaiXplorer reads a kinase's activity from the abundance of its substrates, while the tumor shift reads where the co-phosphorylation network places the kinase among 299 at each site."
- added: "CDKL5 is the one candidate scored strongly by both, and Section 5.21 examines it."

### Chapter V: 5.20 Differential Phosphosites (was: 5.19 Differential Phosphosites)
Changed: prose: 8 sentence(s) removed, 5 added.
- removed, `6.13, 2.62` -> (gone): "The phosphorylation sheet is not normalized: per-channel medians span a factor of 6.13, which is 2.62 on a log2 scale, so per-channel median centering is applied first."
- removed, `2,973, 1,548, 0.05, 801, 747, 659` -> (gone): "Of 2,973 testable sites, **1,548 are significant** at a Benjamini-Hochberg FDR below 0.05 under a batch-aware linear model, 801 up and 747 down, and 659 reach the shortlist."
- removed, `939, 643, 21.6%` -> (gone): "A Welch test without the batch term gives 939, so **643 sites, 21.6%, change significance** when batch is modelled."
- removed, `91.7%, 0, 659` -> (gone): "The protein expression sheet is 91.7% empty with two rows having six or more measurements in both groups, and **0 of the 659 shortlist sites** have usable protein data, so no change reported here is protein-corrected."
- removed, `0, 114, 114` -> (gone): "And presence-and-absence sites are filter artifacts but not batch artifacts: 0 of 114 are confined to one batch and all 114 had the opposite group covered."
- removed claim: "An analysis independent of the graph and the model was run to supply the collaborator deliverable, and it is reported here because it is the only analysis in this thesis whose conclusions do not depend on any embedding."
- removed claim: "Three limitations are recorded with the result."
- removed claim: "The dataset does not record which control channel is paired with which tumor channel, so no paired test is possible."
- added: "An analysis independent of the graph and the model was run on the phosphosites themselves (Section 4.11.4)."
- added `13,051, 10,663, 0.05, 1,854, 1, 742, 1,112`: "Of the 13,051 measured sites, 10,663 differ between tumor and normal at a Benjamini-Hochberg adjusted p below 0.05, and **1,854** also have an absolute log2 fold change of at least 1, 742 up in tumor and 1,112 down."
- added `165, 1,850, 1,849, 5, 1, 1`: "The paired t test over the 165 inferred pairs gives 1,850 differential sites; 1,849 are differential under both tests, 5 under the Welch test only, whose paired fold change falls just below 1, and 1 under the paired test only, and"
- added: "Pairing therefore does not change the differential set."
- added: "Appendix C describes the deliverable file."

### Chapter V: 5.24 Summary of Results (was: 5.20 Summary of Results)
Changed: 6 sentence(s) with changed numbers; table rows: 5 removed, 5 added.
- `(none)` -> `1`. Old: "| degree-preserving null | original, LOO | failed, 95.8 to 96.2% identical ranks |" New: "| degree-preserving null | Experiment 1, leave-one-out | failed, 95.8 to 96.2% identical ranks |"
- `(none)` -> `1`. Old: "| seed control | node2vec | failed, noise 0.373 against effect 0.249 |" New: "| seed control | Experiment 1, node2vec | failed, noise 0.373 against effect 0.249 |"
- `423, 432` -> `2, 299, 299`. Old: "| seed control | spectral, unrepaired | failed, 423 of 432 kinases flagged |" New: "| seed control | Experiment 2, Residual2Vec | failed, 299 of 299 flagged |"
- `432` -> `2, 299`. Old: "| seed control | spectral, repaired | **passed, 0 of 432** |" New: "| seed control | Experiment 2, spectral, all three models | **passed, 0 of 299** |"
- `(none)` -> `1`. Old: "| popularity baseline | all models | model loses, 25.0 against 74.0 |" New: "| popularity baseline | Experiment 1, all models | model loses, 25.0 against 74.0 |"
- `(none)` -> `1`. Old: "| site dependence | spectral on context | effect removed, eta squared 0.9997 |" New: "| site dependence | Experiment 1, spectral on context | effect removed, eta squared 0.9997 |"
- removed, `3, 6.5, 06` -> (gone): "| degree-preserving null | rebuilt, Test 3 | failed, real shift sits **below** the null at p = 6.5e-06 |"
- removed, `429, 432` -> (gone): "| seed control | concat | failed, 429 of 432 flagged |"
- removed, `419, 432, 150, 432` -> (gone): "| Does adding liver co-phosphorylation change the predicted ranking? | Yes, measurably and reproducibly after the spectral repair. 419 of 432 kinases shift significantly at 150 sites and the shift replicates across site sets in di"
- removed, `1, 96%, 100%, 2` -> (gone): "| Does any such change survive a degree-preserving null? | **No.** In Experiment 1 the null reproduces 96% of ranks and 100% of the one coherent cluster. In Experiment 2 the real shift is significantly **smaller** than the null's."
- removed claim: "| Can the pipeline nominate validation candidates? | One, with its caveats measured. SQSTM1 T269/S272 and CDKL5, resting on two measurements, one acquisition batch and four annotated kinases of which none is detected in the liver "
- added `2, 261, 299, 10`: "| site specificity | Experiment 2, pair-only | **passed**, 261 of 299 kinases reach a top 10; no kinase moves uniformly |"
- added `2, 32, 299, 50, 23, 1, 5`: "| degree-preserving null, per kinase | Experiment 2, pair-only | 32 of 299 beat all 50 nulls; 23 candidates, margins 1 to 5 ranks |"
- added `2, 12`: "| Does adding liver co-phosphorylation change the predicted ranking? | Yes. Between the Experiment 2 healthy and cancer graphs a kinase's rank at a site changes by a median of 12 ranks under the pair-only model, against a seed con"
- added `1, 96%, 2, 23, 299, 50, 1, 5`: "| Does any such change survive the controls? | In Experiment 1, no: the null reproduces 96% of ranks and the ranking is graph degree. In Experiment 2, for a minority of kinases: 23 of 299 beat all 50 degree-preserving nulls and pa"
- added `23, 1,854`: "| Can the pipeline nominate validation candidates? | Yes, at two levels. 23 kinases with small, consistent tumor shifts, and site-level predictions that recover known pairs, CDKL5 at SQSTM1 S272 with RokaiXplorer and the site's ow"

### Chapter VI: 6.1 What the Controls Revealed
Changed: 1 sentence(s) with changed numbers.
- `(none)` -> `2`. Old: "Four controls established that, and each identified a specific part of the pipeline as the source, which is what made the rebuild in Part B possible." New: "Four controls established that, and each identified a specific part of the pipeline as the source, which is what Experiment 2 was built around."

### Chapter VI: 6.1.1 The One Positive Methodological Result
Changed: 1 sentence(s) with changed numbers; prose: 1 sentence(s) removed, 1 added.
- `(none)` -> `2`. Old: "It is also what makes the Part C comparison interpretable at all: before the repair, that comparison could not distinguish a real shift from a change of starting vector." New: "It is also what makes the Experiment 2 comparison interpretable at all: before the repair, that comparison could not distinguish a real shift from a change of starting vector."
- removed, `423, 432, 0` -> (gone): "Verified end to end, the seed control that previously flagged 423 of 432 kinases now flags **0**, with every rank difference and every Kolmogorov-Smirnov statistic exactly zero."
- added `1, 423, 432, 0, 2`: "Verified end to end on a shared-node graph built from the Experiment 1 workbook, the seed control flagged 423 of 432 kinases before the repair and **0** after, and on the Experiment 2 graphs it is zero for every model."

### Chapter VI: 6.2 Why Context Entered Through Degree
Changed: 1 sentence(s) with changed numbers.
- `(none)` -> `1`. Old: "Every finding in Part A follows from that chain." New: "Every Experiment 1 finding follows from that chain."

### Chapter VI: 6.2.3 The Clique Expansion Itself
Changed: prose: 2 sentence(s) removed, 2 added.
- removed claim: "A construction that encoded pathway membership as a typed node with one edge per member, or that weighted clique edges by the inverse of the pathway size, would carry the same information without letting annotation breadth dominat"
- removed claim: "That was not tested here."
- added `2, 3`: "Encoding pathway membership as a typed node with one edge per member was tested in Experiment 2 and made the rankings less site-specific, with the same phosphoinositide 3-kinase and MAP kinase hubs at the head of every focus site "
- added: "Weighting clique edges by the inverse of the pathway size remains untested."

### Chapter VI: 6.4.1 CDKL5, SQSTM1 and What the Literature Supports (was: 6.3.1 What the Literature Does and Does Not Support)
Changed: prose: 0 sentence(s) removed, 4 added.
- added `299, 1.58`: "At SQSTM1 S272 the pair-only model ranks CDKL5 third of 299 in tumor and fifth in normal, the site rises 1.58 log2 units in tumor, RokaiXplorer gives CDKL5 the highest activity of any kinase, and CDKL5 is a candidate that gains pr"
- added `222`: "The four agree, and the embedding-feature model, which ranked CDKL5 at 222 at the site and as a kinase that loses relevance in tumor, did not."
- added: "The agreement is less than four independent observations: the RokaiXplorer score rests on five substrate sites of which S272 and T269 are two, so the site's rise and the activity call share data."
- added `91.4, 73.6, 68`: "What the network contributes independently is the site-level rank, which uses no abundance at all, and the motif percentile behind it, 91.4 at S272 against 73.6 at T269, where CDKL5 ranks 68."

### Chapter VI: 6.5 Limitations (was: 6.4 Limitations)
Changed: 1 sentence(s) with changed numbers; prose: 15 sentence(s) removed, 17 added.
- `(none)` -> `2`. Old: "Six limitations constrain what any of the results above can mean." New: "Seven limitations constrain what the Experiment 2 results can mean."
- removed, `18, 18, 159` -> (gone): "**The cohort is a subset of a larger published one.** The liver workbook is a processed subset of 18 tumor and 18 matched adjacent non-tumor samples from the 159-patient cohort of Gao et al."
- removed, `2019` -> (gone): "(2019), selected and preprocessed by Dr."
- removed, `91.7%, 659` -> (gone): "**No change is protein-corrected.** The protein expression sheet is 91.7% empty, two of its rows have six or more measurements in both groups, and zero of the 659 shortlisted differential sites have usable protein data."
- removed, `3, 0.048` -> (gone): "**The margins are upper bounds, though a tested one.** The Test 3 margins rest on twenty rewirings at both site sets, an empirical p no finer than 0.048, which passes no kinase, so the margin rule selects instead."
- removed, `29, 432` -> (gone): "A maximum over further draws can only rise, so the counts stay upper bounds, but going from five to twenty draws lifted the maximum for 29 of 432 kinases by at most three ranks and changed no count, though twelve of the sixty-two "
- removed, `429, 432` -> (gone): "**The concatenated embedding could not be evaluated.** Its seed control reproduces 429 of 432 kinases, so the design cannot be assessed in either direction with the tools available."
- removed, `2, 435` -> (gone): "**Test 2 is not satisfiable in its stricter form.** Requiring a candidate kinase to appear in the protein expression sheet and survive its identification rule leaves two kinases of 435."
- removed, `444, 108` -> (gone): "This is a property of a 444-row sheet and not of the filter, and the weaker form, requiring the kinase to be phospho-detected, keeps 108."
- removed claim: "Marzieh Ayati before this work began."
- removed claim: "Staging, treatment history and the processing applied between the published tables and this workbook are outside the scope of what is described here, which bounds every biological interpretation in this chapter."
- removed claim: "**There is no patient pairing.** The design is consistent with eighteen matched pairs and the file does not record which control channel belongs to which tumor channel."
- removed claim: "Every comparison in this thesis is therefore unpaired, which costs power and, more importantly, means within-patient variation cannot be separated from between-patient variation."
- removed claim: "Every phosphosite change reported here, the candidate included, is uncorrected for the abundance of its protein."
- removed claim: "Every run used one workstation, and the cluster runs written for an earlier plan were incomplete and are excluded."
- removed claim: "Averaging over three seeds with Procrustes alignment did not fix it and did not identify the remaining cause."
- added `1, 5`: "**The effects are small.** The candidate margins are 1 to 5 ranks over the strongest of fifty nulls, and they are upper bounds at that count."
- added: "More nulls can only remove candidates, and the eight at a margin of one rank are the most exposed."
- added `25`: "**Held-out accuracy is measured by pair, not by site or kinase.** The predict-all regime scores every pair with a model trained on all known pairs, so the median rank of 25 for known pairs is recovery."
- added `24, 25`: "Five-fold cross-validation by pair gives the same held-out median, 24 in the healthy graph and 25 in the cancer graph (Section 5.12.1), so the recovery figures are not inflated by memorization."
- added `23, 102, 69`: "The folds hide single pairs, however, while the other known kinases of the same site and the other substrates of the same kinase stay in training, and the 23 held-out pairs of poorly annotated kinases rank at a median of 102 and 6"
- added: "**One embedding carries every result.** Residual2Vec, the natural second embedding, could not be used because its seed control was far from zero, so no second embedding confirms the spectral list."
- added `2`: "And the spectral solver itself returns only seven of the fifteen null vectors of the Experiment 2 graphs, so the repair drops eight informative low-frequency vectors as well."
- added: "All three models share that embedding, so the limitation does not bear on the comparison between them, but it does bear on what the network contributes."
- added `56, 299, 37.8%`: "**The motif feature covers only part of the kinome.** 56 of the 299 ranked kinases have no Kinase Library matrix and 37.8% of ranked pairs have no percentile."
- added: "The missing flag carries a negative weight, so a kinase without a matrix is demoted at every site whatever its network position."
- added: "That is appropriate for the many metabolic and non-catalytic entries among them and unfair to the protein kinases the library does not cover."
- added `11,175, 19%`: "**No change is protein-corrected.** The CoPheeMap protein table covers 11,175 genes with 19% of cells missing, so a correction is possible, but no site change reported here was expressed relative to its protein's abundance."
- added `165, 1,850, 1,854`: "**The pairing is inferred.** The 165 normal and tumor samples pair one to one by their numbering, and a paired test gives the same differential set as the unpaired one, 1,850 against 1,854 sites."
- added: "The files do not state the pairing, and the correlations, computed within one condition, do not use it."
- added: "**The cohort is one study.** Both experiments draw on the cohort of Gao et al."
- added `2019, 1, 18, 18, 2`: "(2019), Experiment 1 on a processed subset of 18 tumor and 18 adjacent samples and Experiment 2 on the full CoPheeMap release."
- added: "No result here is replicated in a second cohort."

### Chapter VI: 6.5.1 Known Defects Left in Place (was: 6.4.1 Known Defects Left in Place)
Changed: 2 sentence(s) with changed numbers; prose: 1 sentence(s) removed, 2 added.
- `420, 55` -> `1`. Old: "The negative sampler is a head slice over 55 of 420 kinases whose global effect was measured and found real but not explanatory." New: "The negative sampler is a head slice over a fixed candidate order, whose global effect was measured in Experiment 1 and found real but not explanatory;"
- `(none)` -> `1`. Old: "And the previously truncated identifier map cost 1.5% of candidate interaction rows in every result produced before the rebuild." New: "And the truncated identifier map cost 1.5% of candidate interaction rows in every Experiment 1 result."
- removed claim: "Three implementation defects are documented and were not fixed, because fixing them would break comparability with the frozen trial set every result is computed over."
- added: "Three implementation defects are documented and were not fixed."
- added `2`: "Experiment 2 uses the same sampler for all three models, so their comparison is not affected by it."

### Chapter VI: 6.6 Threats to Validity (was: 6.5 Threats to Validity)
Changed: 3 sentence(s) with changed numbers; prose: 2 sentence(s) removed, 4 added.
- `96%` -> `1`. Old: "The defense is that the measured mechanism is not merely degree-correlated but degree-determined at Spearman -0.9995, with the causal chain traced through the embedding's null space, and that a result indisting" New: "For Experiment 1 the defense is that the measured mechanism is not merely degree-correlated but degree-determined at Spearman -0.9995, with the causal chain traced through the embedding's null space."
- `(none)` -> `1`. Old: "If the spectral repair changes the ranking as well as its reproducibility, Part A's conclusions are about a defective embedding and not about spectral embeddings." New: "If the spectral repair changes the ranking as well as its reproducibility, the Experiment 1 conclusions are about a defective embedding and not about spectral embeddings."
- `(none)` -> `1`. Old: "Part A should be read as an evaluation of the pipeline as it existed, which is what it is labeled, and the rerun that would settle it is Section 7.3's first item." New: "Experiment 1 should be read as an evaluation of the pipeline as it existed, and the rerun that would settle it is the first item of Section 7.3."
- removed claim: "If the F46-F48 acquisition batch is a technical artifact, the candidate's magnitude falls by about one log2 unit and the candidate survives; if that batch is the only place the biology occurs, the candidate is a single-batch obser"
- removed claim: "Nothing in the file distinguishes these, and the first validation step in Section 7.3 is designed to."
- added `2`: "For Experiment 2 the same property makes the candidate list conservative: a kinase whose tumor shift is real but carried by degree is not selected."
- added: "If the selection of a kinase depends on details of the design that are not biological, the candidate list does not describe the tumor."
- added `60, 5, 23`: "Section 5.14 shows that this is a real risk, since three feature designs gave lists of 60, 5 and 23 kinases with almost no overlap."
- added: "The defense of the pair-only list is that it is the only one of the three whose rankings vary by site, whose seed control is zero and whose shifts are not a uniform move of a fixed ordering, but a second embedding or a second coho"

### Chapter VI: 6.7 Summary (was: 6.6 Summary)
Changed: 2 sentence(s) with changed numbers; prose: 2 sentence(s) removed, 3 added.
- `(none)` -> `1`. Old: "The mechanism is traced in full, from pathway clique expansion to graph degree to the Laplacian null space to a degree-ordered, site-invariant ranking, which is what turns a result that cannot be used into a di" New: "In Experiment 1 the apparent support is explained by node degree, and the mechanism is traced in full, from pathway clique expansion to graph degree to the Laplacian null space to a degree-ordered, site-invaria"
- `(none)` -> `1,854`. Old: "And a set of differential phosphosites computed from the measurements alone, independent of the graph and the model." New: "And 1,854 differential phosphosites computed from the measurements alone, independent of the graph and the model."
- removed claim: "Both ends of that chain were then acted on: the embedding defect was repaired and verified, and the graphs were rebuilt on one shared node set so that a comparison between them measures the co-phosphorylation edges and nothing els"
- removed claim: "A phosphosite pair nominated for experimental follow-up with its weaknesses quantified and not asserted."
- added `2`: "In Experiment 2 both ends of that chain were acted on: the embedding was repaired, the two graphs share one node set, and a decomposition of the classifier's score located the last part of the problem in features that depend only "
- added: "Without them the rankings become site-specific, known pairs are recovered better and a small set of kinases shifts between the healthy and the cancer graph by more than fifty degree-preserving rewirings, by margins of a few ranks."
- added `23`: "A set of 23 candidate kinases and a site-level case, CDKL5 at SQSTM1 S272, with their weaknesses quantified."

### Chapter VII: 7.1 Conclusions Against the Research Questions
Changed: 1 sentence(s) with changed numbers; prose: 10 sentence(s) removed, 11 added.
- `99.97%` -> `(none)`. Old: "Graph degree is 95.5% MSigDB pathway clique membership, the undiscarded Laplacian null space ships the square root of degree as a third to a half of the spectral embedding, and the resulting ranking is degree-o" New: "The mechanism is identified rather than inferred: graph degree is 95.5% pathway clique membership, the undiscarded Laplacian null space ships the square root of degree as a third to a half of the spectral embed"
- removed, `419, 432, 150, 432, 150` -> (gone): "On the rebuilt graphs 419 of 432 kinases shift significantly between the healthy and the cancer graph at 150 sites, and the direction of every one of the 432 agrees between the 150-site and the all-sites run."
- removed, `1, 95.8, 96.2%, 100%, 0.9944` -> (gone): "In Experiment 1 the null reproduces 95.8 to 96.2% of trial ranks exactly, reproduces the generic-to-liver improvement to three decimal places, and reproduces 100% of the one biologically coherent cluster identified earlier in this"
- removed, `6.5, 06, 41.0%, 50` -> (gone): "On the rebuilt graphs the measurement is sharper: the real healthy-to-cancer shift is significantly **smaller** than the null's, at a paired Wilcoxon p of 6.5e-06, and 41.0% of kinases exceed their own null where chance alone give"
- removed, `+3.1, +4.0` -> (gone): "SQSTM1 T269 and S272 are elevated in tumor by about +3.1 to +4.0 on a log2 scale under four independent estimators, and the pair carries the three highest-scoring kinases in the entire KSEA table."
- removed, `1,548, 0.05, 659` -> (gone): "A separate analysis, independent of the graph and the model entirely, produced 1,548 differential phosphosites at a false discovery rate below 0.05 under a batch-aware model, of which 659 are shortlisted, and that is the deliverab"
- removed claim: "Does any such change survive a degree-preserving null?** The change is carried by the degree sequence and not by the pairing, and establishing that is the principal finding."
- removed claim: "A rewiring that preserves degree and destroys the pairing is therefore the control this comparison turns on, and any future version of it has to report one."
- removed claim: "The mechanism is identified rather than inferred."
- removed claim: "The correlation edges changed the degree sequence, and the degree sequence is what the model used."
- removed claim: "The nomination is thin in three measured ways: one acquisition batch supplies most of the magnitude while another opposes it in sign, SQSTM1 is absent from the protein expression sheet so the obvious confound cannot be excluded, a"
- added `2, 12, 13,051`: "In Experiment 2, where the healthy and the cancer graph share one node set and differ only in their co-phosphorylation edges, a kinase's rank at a site changes by a median of 12 ranks between the two graphs under the pair-only mod"
- added `1`: "Does any such change survive the controls?** In Experiment 1 it does not, and establishing that is the principal finding of that experiment."
- added `95.8, 96.2%, 100%, 99.97%`: "The degree-preserving null reproduces 95.8 to 96.2% of trial ranks exactly and 100% of the one biologically coherent cluster, the popularity baseline beats every model, and kinase identity explains 99.97% of rank variance."
- added `2`: "In Experiment 2 the answer is yes for a minority of kinases."
- added `23, 299`: "With the embedding repaired, one shared node set and features that carry no per-kinase constant, 23 of the 299 kinases detected in the cohort shift between the healthy and the cancer graph by more than every one of fifty degree-pr"
- added `1, 5`: "The margins are 1 to 5 ranks, and most kinases move less between the two real graphs than between the healthy graph and a rewiring."
- added `60, 5`: "The list also depends on the feature design: models that kept the kinase embedding as a feature gave 60 and 5 candidates, with almost no overlap, because their rankings were a fixed ordering of kinases."
- added `23`: "At the kinase level, 23 candidates with small, consistent tumor shifts, from all three annotation strata."
- added: "At the site level, rankings that recover known pairs at the sites the research group follows, CDK2 and CDK1 first and second at NPM1 S70 and CSNK2A1 second at MCM2 S139, and one case where the network, an independent activity esti"
- added `299, 1.58`: "CDKL5 at SQSTM1 S272, ranked third of 299 in tumor, with the highest RokaiXplorer activity of any kinase and the site up 1.58 log2 units."
- added `1,854`: "Separately, 1,854 differential phosphosites, computed from the measurements alone and unchanged by pairing, are the deliverable least dependent on any modeling choice."

### Chapter VII: 7.1.1 What Was Contributed
Changed: 1 sentence(s) with changed numbers; prose: 3 sentence(s) removed, 3 added.
- `0, 423, 432, 432` -> `2, 2`. Old: "A diagnosis and repair of the spectral embedding's null-space defect, verified twice: per-dimension across-seed correlation from 0.0009 to 1.0000 with 32 of 32 dimensions reproducible, and a seed control from 4" New: "A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32 dimensions reproducible, a seed control of zero on ever"
- removed, `14,596` -> (gone): "A reproducible two-graph construction on one shared node set, which removes the coverage confound in the earlier design, retains all 14,596 known kinase-substrate labels, passes its referential-integrity audit at zero on all four "
- removed, `1,548` -> (gone): "A candidate phosphosite pair with a designed first experiment, and a graph-independent set of 1,548 differential phosphosites."
- removed claim: "A validation framework consisting of a degree-preserving null, a seed control, a parity-corrected annotation-count baseline and a site-dependence decomposition, applied to a complete pipeline and not to a toy, together with the tr"
- added `32,523, 330, 85,157,775, 98, 14,596`: "A two-graph construction on one shared node set at cohort scale: 32,523 nodes from 330 samples, correlations over 85,157,775 site pairs computed block-wise, a 98th percentile rule chosen from a comparison of eight, sites placed on"
- added `1, 2`: "A validation framework of a degree-preserving null, a seed control, a parity-corrected annotation-count baseline and a site-dependence decomposition, with the mechanism it traced in Experiment 1 and, in Experiment 2, a within-site"
- added `1,854`: "Candidate kinases and a site-level case with their weaknesses quantified, and a graph-independent set of 1,854 differential phosphosites."

### Chapter VII: 7.1.2 Claims the Controls Do Not Support
Changed: prose: 0 sentence(s) removed, 1 added.
- added `2`: "Two Experiment 2 statements are not made either: that the candidate lists of the embedding-feature or motif-augmented models describe tumor-specific kinases, since their rankings are a fixed ordering, and that Residual2Vec replica"

### Chapter VII: 7.2 Methodological Recommendations
Changed: 3 sentence(s) with changed numbers; prose: 2 sentence(s) removed, 4 added.
- `0.1` -> `(none)`. Old: "The cost of the repair is one call to count connected components and a slightly larger eigensolver request, 0.1 minutes per embedding, and it is the difference between an embedding that is reproducible across s" New: "The cost of the repair is one count of connected components and a slightly larger eigensolver request, and it is the difference between an embedding that is reproducible across seeds and one that is not."
- `(none)` -> `1`. Old: "**Report a degree baseline beside every result.** Node degree, with no embedding and no model, predicted the ranking at Spearman -0.9995 here." New: "**Report a degree baseline beside every result.** Node degree, with no embedding and no model, predicted the Experiment 1 ranking at Spearman -0.9995."
- `(none)` -> `1`. Old: "**Threshold correlation edges by magnitude and not by sample count or false discovery rate.** Measured on the site-embedding collapse, taking the top quarter by absolute correlation moves the common-magnitude s" New: "**Threshold correlation edges by magnitude and not by sample count or false discovery rate.** Measured on the Experiment 1 site-embedding collapse, taking the top quarter by absolute correlation moves the commo"
- removed claim: "Encoding the pathway as a typed node, or weighting clique edges by the inverse of the pathway size, would carry the same information without letting annotation breadth dominate every degree-sensitive quantity."
- removed claim: "This was not tested here."
- added: "Check, as well, that the solver returns as many zero eigenvalues as there are components."
- added `2, 99.3%`: "**Decompose the score within a site before reading a ranking.** A feature that depends only on the kinase gives every site the same ranking, and in Experiment 2 such a term carried 99.3% of the within-site score variance while the"
- added: "Splitting the logit into its kinase-only and pair parts takes minutes and shows at once whether a per-site ranking is per-site."
- added `2`: "Replacing the cliques by pathway nodes was tested in Experiment 2 and made rankings less site-specific, so the remedy is not obvious; weighting clique edges by the inverse of the pathway size remains untested."

### Chapter VII: 7.3.1 Rerun the Experiment 1 Comparison on a Repaired Pipeline (was: 7.3.1 Rerun the Comparison on a Repaired Pipeline)
Changed: 1 sentence(s) with changed numbers; prose: 5 sentence(s) removed, 0 added.
- `(none)` -> `1, 1`. Old: "Every result in Part A was produced by the unrepaired spectral embedding, so Part A evaluates the pipeline as it existed and not the method as such." New: "Every Experiment 1 result was produced by the unrepaired spectral embedding and by features that carry a per-kinase constant, so Experiment 1 evaluates the pipeline as it existed and not the method as such."
- removed claim: "The highest-value next experiment is also the cheapest."
- removed claim: "Two further runs belong with it."
- removed claim: "The magnitude-thresholded graph at the top quarter by absolute correlation should be built and evaluated on held-out ranks, since the recommendation in Section 7.2 currently rests on embedding geometry alone."
- removed claim: "And a feature layout dropping the per-kinase constant blocks, keeping only the absolute difference and the product, would test directly whether the classifier's reliance on a per-kinase base rate is removable."
- removed claim: "No such run exists and nothing in this thesis depends on one."

### Chapter VII: 7.4 Closing
Changed: 1 sentence(s) with changed numbers; prose: 2 sentence(s) removed, 1 added.
- `(none)` -> `1`. Old: "Through the construction used here it does not, and the reason is now known in full: the graph encodes pathway annotation breadth as degree, a defective spectral embedding promoted degree to a third of its dime" New: "In Experiment 1 it did not, and the reason is known in full: the graph encoded pathway annotation breadth as degree, a defective spectral embedding promoted degree to a third of its dimensions, and the model ra"
- removed claim: "Knowing that is what makes the next attempt cheaper than this one was, because each link in the chain is measured and each has a stated remedy."
- removed claim: "The framework is the part most likely to be reused: the comparison this thesis set out to make is still worth making, and Section 7.3.1 sets out how to make it on the repaired pipeline, with the controls reported beside it from th"
- added `2, 23`: "In Experiment 2 each link of that chain was addressed, the embedding repaired, the two graphs built on one node set and the per-kinase constant removed from the features, and what remains is a site-specific ranking that recovers k"

### Appendices: A.1 Environment
Changed: table rows: 0 removed, 2 added; prose: 2 sentence(s) removed, 4 added.
- removed claim: "Running it locally matters for reproducibility: the version is pinned to a checkout and not to whatever a public deployment serves on a given day."
- removed claim: "Their release is recorded in Section 3.3."
- added: "**Table A.1.** The computing environment."
- added `3.12, 1.8`: "| Kinase Library environment | separate virtual environment, CPython 3.12.10, `kinase-library` 1.8.0 |"
- added `3.12, 0.0, 2.15, 1.15, 0.68`: "| Residual2Vec environment | separate virtual environment, CPython 3.12, `residual2vec` 0.0.10 from its source repository, torch 2.15 CPU, faiss-cpu 1.15, numba 0.68 |"
- added: "The two separate environments keep those packages' dependencies out of the main one."
- added: "Running it locally pins the version to a checkout."
- added: "Their releases are recorded in Section 3.3 and Appendix G.3."

### Appendices: A.3 Audit
Changed: 1 sentence(s) with changed numbers; table rows: 1 removed, 1 added; prose: 0 sentence(s) removed, 1 added.
- `(none)` -> `1`. Old: "| audit of the rebuilt graph, Section 3.9.1 | `python -m thesis.analysis.graph_protein_audit --out thesis/analysis/out/graph_protein_audit_rebuild.txt` |" New: "| audit of the Experiment 1 networks, Section 3.7 | `python -m thesis.analysis.graph_protein_audit` |"
- removed, `1` -> (gone): "| audit of the Experiment 1 networks, Section 3.7 | the same script, output `graph_protein_audit.txt` |"
- added: "**Table A.3.** Audit commands."
- added `2`: "| audit of the Experiment 2 build, Tables 3.9 to 3.11 and Figure 3.3 | `python -m thesis.analysis.copheemap_audit` |"

### Appendices: A.4 The Experiment 1 Validation Suite (was: A.4 The Validation Suite of Part A)
Changed: 3 sentence(s) with changed numbers; table rows: 3 removed, 0 added; prose: 0 sentence(s) removed, 1 added.
- `5.6` -> `4.2`. Old: "| the repair measured | 5.6.1 | `python -m thesis.analysis.spectral_fix` |" New: "| the repair measured, Table 4.1 | 4.2.3 | `python -m thesis.analysis.spectral_fix` |"
- `5.18` -> `5.8`. Old: "| KSEA two-tailed | 5.18 | `python -m thesis.analysis.ksea_twotailed` |" New: "| KSEA two-tailed | 5.8 | `python -m thesis.analysis.ksea_twotailed` |"
- `5.18` -> `5.8`. Old: "| KSEA against ranking overlap | 5.18 | `python -m thesis.analysis.ksea_ranking_overlap` |" New: "| KSEA against ranking overlap | 5.8 | `python -m thesis.analysis.ksea_ranking_overlap` |"
- removed, `5.19` -> (gone): "| differential phosphosites | 5.19 | `python -m thesis.analysis.differential_sites` |"
- removed, `5.19` -> (gone): "| normalization check | 5.19 | `python -m thesis.analysis.check_normalization` |"
- removed, `5.19` -> (gone): "| differential limitations | 5.19 | `python -m thesis.analysis.diffsites_limitations` |"
- added `1`: "**Table A.4.** Commands of the Experiment 1 validation suite."

### Appendices: A.6 Regenerating the Candidate List
Changed: prose: 3 sentence(s) removed, 2 added.
- removed claim: "`thesis/analysis/test3_candidates.py` holds no state and starts no runs, so it is the script to rerun when an input changes."
- removed claim: "Rerun it when more nulls finish, when RokaiXplorer is rerun, or when the KSEA or filter tables are rebuilt."
- removed claim: "A null sweep writing into the directory while the script runs is handled and not fatal: an unreadable file is skipped and named in a warning, and the null count in the header will be lower than expected."
- added: "`scripts/copheemap/after_v5.py` reads the saved per-site ranks of the real comparison, the seed control and every finished null, applies the candidate rule of Section 4.10.3 and writes the kinase report; it starts no run."
- added: "`thesis/analysis/v5_tables.py` then writes the candidate and focus-site tables of Chapter V and Appendix B from that report."

### Appendices: APPENDIX C: THE DIFFERENTIAL PHOSPHOSITE DELIVERABLE
Changed: 6 sentence(s) with changed numbers; table rows: 2 removed, 3 added; prose: 1 sentence(s) removed, 2 added.
- `2,973` -> `13,051`. Old: "| sites tested | 2,973 |" New: "| sites tested | 13,051 |"
- `1,548` -> `10,663`. Old: "| significant at BH-FDR below 0.05 | **1,548** |" New: "| significant at BH below 0.05, Welch | 10,663 |"
- `801` -> `742`. Old: "| up in tumor | 801 |" New: "| up in tumor | 742 |"
- `747` -> `1,112`. Old: "| down in tumor | 747 |" New: "| down in tumor | 1,112 |"
- `659` -> `1,850`. Old: "| on the shortlist | 659 |" New: "| differential under the paired test | 1,850 |"
- `0, 6.13, 659` -> `(none)`. Old: "Three limitations apply to every row and are restated here because the file will be read on its own: the dataset records no channel-to-patient pairing so no test is paired, 0 of the 659 sites have usable protei" New: "Two limitations apply to every row and are restated here because the file will be read on its own: the pairing used by the paired check is inferred from the sample numbering, and no change is corrected for the "
- removed, `939` -> (gone): "| significant under Welch without a batch term | 939 |"
- removed, `643, 21.6%` -> (gone): "| sites whose significance depends on modeling batch | **643, 21.6%** |"
- removed, `659` -> (gone): "The shortlist is `thesis/advisor_package/differential_shortlist.csv`, 659 rows, with a one-page summary in the same directory."
- added: "**Table C.1.** The differential phosphosite analysis."
- added `1, 1,854`: "| significant and absolute log2FC of at least 1 | **1,854** |"
- added `1,849`: "| differential under both tests | 1,849 |"
- added `0`: "| sites changing direction between the two tests | 0 |"
- added: "The file is `outputs_v3/diffsites/diffsites_all.csv`, one row per measured site, with the site identifier, the log2 fold change, the Welch p value and its Benjamini-Hochberg adjustment."

### Appendices: D.1 The Spectral Null-Space Repair
Changed: prose: 2 sentence(s) removed, 2 added.
- removed, `1, 6` -> (gone): "`n_null` is counted on the graph rather than taken from an eigenvalue threshold, because the solver does not resolve the degenerate eigenvalues to better than about 1e-6 even with the buffer."
- removed claim: "Discussed in Section 4.2.3 and verified in Section 5.10."
- added: "Discussed in Section 4.2.3."
- added `2`: "On the Experiment 2 graphs the solver returns seven of the fifteen null vectors, so the slice also removes eight informative ones (Section 4.2.3)."

### Appendices: D.4 The Negative Sampler (was: D.3 The Negative Sampler)
Changed: 1 sentence(s) with changed numbers.
- `(none)` -> `1`. Old: "The slice is a head slice of an ordered list, not a sample, which is why 55 of 420 kinases supply every negative." New: "The slice is a head slice of an ordered list, not a sample, which is why 55 of 420 kinases supply every Experiment 1 negative."

### Appendices: E.1 Hardware
Changed: prose: 2 sentence(s) removed, 0 added.
- removed claim: "Cluster submission scripts exist in `scripts/cluster/` and were written for an earlier plan; the runs they produced were incomplete, timed out, and are excluded."
- removed claim: "No cluster run is reported as a result anywhere in this thesis."

### Appendices: E.2 Measured Runtimes
Changed: 1 sentence(s) with changed numbers; table rows: 3 removed, 5 added; prose: 1 sentence(s) removed, 2 added.
- `(none)` -> `1`. Old: "| predict-all sweep, 12 combinations | about 30 min in total |" New: "| Experiment 1 predict-all sweep, 12 combinations | about 30 min in total |"
- removed, `3, 150, 43.5` -> (gone): "| Test 3 at 150 sites, six runs | 43.5 min |"
- removed, `3, 20, 150, 93.7` -> (gone): "| Test 3, 20 nulls at 150 sites | 93.7 min |"
- removed, `3, 14,930, 55` -> (gone): "| Test 3 at all 14,930 sites, seven runs | 55 min |"
- removed, `3, 150, 0.5` -> (gone): "The Test 3 cost is the opposite: the site count is nearly free, since scoring 150 sites takes 0.5 seconds, and the work is the fixed cost of loading the graph, fitting the embedding and fitting the model."
- added: "**Table E.1.** Measured runtimes."
- added `2, 2.6`: "| Experiment 2 graph build | 2.6 min |"
- added `50, 12.2`: "| embedding-feature model, real, seed control and 50 nulls with the Residual2Vec runs | 12.2 h |"
- added `52, 6.0`: "| motif-augmented model, 52 runs | 6.0 h |"
- added `52, 3.85, 3.3, 5.1`: "| pair-only model, 52 runs | 3.85 h, 3.3 to 5.1 min per run |"
- added `143, 191`: "| Residual2Vec matrix factorization, one embedding | 143 to 191 s |"
- added `2, 7, 90`: "The Experiment 2 cost is set by the two embeddings and two fits per run: the pair-only model trains on its three features in about 7 seconds per graph, against 90 seconds or more with embedding features."

### Appendices: APPENDIX F: SUPPORTING TABLES FOR EXPERIMENT 1 (was: APPENDIX F: SUPPORTING TABLES FOR CHAPTER V PART A)
Changed: 1 sentence(s) with changed numbers.
- `(none)` -> `1`. Old: "The detailed tables behind the four controls." New: "The detailed tables behind the four Experiment 1 controls."

### Appendices: G.1 Figures
Changed: table rows: 0 removed, 1 added; prose: 2 sentence(s) removed, 3 added.
- removed, `300` -> (gone): "All twelve figures are produced by one script, `thesis/figures/make_figures.py`, which writes both the PNG at 300 dpi and a CSV of the plotted values beside it."
- removed claim: "The figure can therefore be checked against its own numbers without rerunning the analysis."
- added `1, 2`: "The Experiment 1 figures are produced by `thesis/figures/make_figures.py` and the Experiment 2 figures by `thesis/figures/make_figures_exp2.py`, which the first calls for those figure numbers."
- added: "Each writes the PNG and, where the figure is drawn from data, a CSV of the plotted values beside it."
- added: "**Table G.1.** Sources of the figures."
- added `5.7`: "| 5.7 | `outputs_v3/figures/activity_v1_v2.png` | `scripts/copheemap/activity_figure_v3.py` |"

### Appendices: G.2 Tables
Changed: 7 sentence(s) with changed numbers; table rows: 1 removed, 12 added; prose: 0 sentence(s) removed, 1 added.
- `3.1` -> `3.3`. Old: "| 3.1 | the seven files of `data/raw/` and the liver workbook, as supplied | counted directly |" New: "| 3.3 | the files of `data/raw/`, the liver workbook, the CoPheeMap archive, the UniProt proteome | counted directly |"
- `(none)` -> `3.1`. Old: "| 3.2 | `outputs/rebuild_strict_meta.json`, `outputs/rebuild_union_meta.json` | `src/graph/rebuild_network.py` |" New: "| 3.1, 3.2 | `outputs/{nodes,edges}.csv.gz`, `outputs/Liver_network_edges.csv.gz` | `thesis/analysis/graph_protein_audit.py` |"
- `3.3` -> `3.7`. Old: "| 3.3 | `outputs/rebuild_union_nodes.csv.gz` | `src/graph/rebuild_network.py` |" New: "| 3.7 | `outputs_v3/graph/copheemap_meta.json` | `src/graph/build_copheemap_network.py` |"
- `3.6` -> `3.8`. Old: "| 3.6 | `thesis/analysis/out/graph_protein_audit.txt` and `graph_protein_audit_rebuild.txt` | `thesis/analysis/graph_protein_audit.py` |" New: "| 3.8 | `outputs_v3/edge_rules/edge_rule_table.csv` | `scripts/copheemap/edge_rule_table.py` |"
- `(none)` -> `4.3`. Old: "| 4.2 | none; the control definitions of Section 4.8 | written in place |" New: "| 4.2, 4.3 | none; the designs of Chapter IV | written in place |"
- `(none)` -> `1, 5.4`. Old: "| 5.1 | the four control outputs named in Appendix A.4 | see Appendix A.4 |" New: "| 5.1 to 5.4 | the Experiment 1 outputs of Appendix A.4 | see Appendix A.4 |"
- `5.2` -> `5.13, 5.14`. Old: "| 5.2 | Chapter V Parts A to D, as cited in each row | see Appendix A.4 and A.5 |" New: "| 5.13, 5.14 | the tables above, as cited in each row | see Appendix A.4 and A.5 |"
- removed, `4.1` -> (gone): "| 4.1 | `thesis/figures/fig_4_3_seedcorr.csv`, and the earlier build measured in place | `make_figures.py`, `fig_4_3_seedcorr` |"
- added: "**Table G.2.** Sources of the tables."
- added `3.6, 3.9, 3.11`: "| 3.6, 3.9 to 3.11 | `thesis/analysis/out/copheemap_audit.txt` | `thesis/analysis/copheemap_audit.py` |"
- added `4.1`: "| 4.1 | `thesis/figures/fig_4_2_seedcorr.csv` | `make_figures.py` |"
- added `5.5`: "| 5.5 | `outputs_v3/strict50/`, `outputs_v4/after_rank_shift_v3graph/after_v4.txt`, `outputs_v5/after_v5/after_v5.txt` | `after_v4.py`, `after_v5.py` |"
- added `5.6`: "| 5.6, B.3 | `thesis/analysis/out/heldout_cv_summary.csv` | `thesis/analysis/heldout_cv.py` |"
- added `5.7`: "| 5.7, B.1 | `thesis/analysis/out/v5_candidates.csv` | `thesis/analysis/v5_tables.py` |"
- added `5.8`: "| 5.8 | `outputs_v3/paired/report.txt`, `outputs_v4/after_rank_shift_v3graph/after_v4.txt`, `outputs_v5/after_v5/after_v5.txt` | `paired_v3.py`, `after_v4.py`, `after_v5.py` |"
- added `5.9`: "| 5.9 | the same three reports and `after_v4_extra.txt` | as above |"
- added `5.10`: "| 5.10, B.2 | `thesis/analysis/out/v5_focus_sites.csv` | `thesis/analysis/v5_tables.py` |"
- added `5.11`: "| 5.11 | `outputs_v4/smoke/smoke_report.txt` | `scripts/copheemap/smoke_v4.py` |"
- added `5.12`: "| 5.12 | `outputs_v3/after_v3b/after_v3b.txt`, `outputs_v3/r2v_mf/r2v_mf_audit.txt` | `after_v3b.py`, `run_rank_shift --embedding r2v_mf` |"
- added: "| C.1 | `outputs_v3/diffsites/diffsites_report.txt`, `outputs_v3/diffsites/paired_report.txt` | `diffsites_v3.py`, `paired_check_v3.py` |"
- added: "| E.1 | the run logs in `outputs_v3/logs/`, `outputs_v4/logs/`, `outputs_v5/logs/` | the overnight scripts |"

### Appendices: G.3 Raw Inputs
Changed: table rows: 0 removed, 3 added; prose: 4 sentence(s) removed, 2 added.
- removed claim: "The two STRING files are excluded from version control for their size, as Appendix A.1 notes."
- removed claim: "All nine sit in `data/raw/`, except the liver workbook, which sits in `data/liver/`."
- removed claim: "The build reads nothing else: its own read audit, reported in Section 3.9.3, lists every file opened."
- removed claim: "The tables in Appendices B, C and F.1 to F.7 name their own source in the regeneration commands of Appendix A, which also give the commit each artifact was produced at."
- added: "**Table G.3.** Raw inputs."
- added `10.5281`: "| CoPheeMap HCC | `copheemap_hcc.tar.gz` | Zenodo record 10.5281/zenodo.14553766, md5 `6b67ac84db568b9fc6b77950d7f06a70` |"
- added `2026, 2026`: "| UniProt reference proteome | UP000005640, canonical sequences and Ensembl mapping | release 2026_03; domain table release 2026_04 |"
- added `1.8`: "| Kinase Library | the `kinase-library` package | 1.8.0 |"
- added: "The curated sources sit in `data/raw/`, the workbook in `data/liver/` and the CoPheeMap and UniProt files in `data/processed/copheemap/`."

### Front and back matter: TITLE PAGE
Changed: prose: 0 sentence(s) removed, 1 added.
- added: "CANCER PHOSPHOPROTEOMICS"

### Front and back matter: COMMITTEE PAGE
Changed: prose: 0 sentence(s) removed, 1 added.
- added: "CANCER PHOSPHOPROTEOMICS"

### Front and back matter: ACKNOWLEDGMENTS
Changed: 1 sentence(s) with changed numbers.
- `(none)` -> `05, 2`. Old: "This project is supported by a Pilot Project funded through the NIH Research Centers in Minority Institutions (RCMI) program at UTRGV, funded by NIMHD award number U54MD019970." New: "This project is supported by a Pilot Project funded through the NIH Research Centers in Minority Institutions (RCMI) program at UTRGV, funded by NIMHD award number U54MD019970, and by NIH award 2R01LM012980-05A"

### Front and back matter: VITA
Changed: 1 sentence(s) with changed numbers; prose: 1 sentence(s) removed, 0 added.
- `(none)` -> `2026`. Old: "Salvador Leon Lopez received his Bachelor of Science in Computer Engineering, with a concentration in Software, from The University of Texas Rio Grande Valley in May 2021." New: "Salvador Leon Lopez received his Bachelor of Science in Computer Engineering, with a concentration in Software, from The University of Texas Rio Grande Valley in May 2021, and his Master of Science in Computer "
- removed, `2026` -> (gone): "He is a candidate for the Master of Science in Computer Science at The University of Texas Rio Grande Valley, expected December 2026."

### References: REFERENCES
Changed: prose: 0 sentence(s) removed, 45 added.
- added: "Johnson, J."
- added: "L., Yaron, T."
- added: "M., Huntsman, E."
- added: "M., Kerelsky, A., Song, J., Regev, A., Lin, T.-Y., Liberatore, K., Cizin, D."
- added: "M., Cohen, B."
- added: "M., Vasan, N., Ma, Y., Krismer, K., Robles, J."
- added: "T., van de Kooij, B., van Vlimmeren, A."
- added: "E., Andrée-Busch, N., Käufer, N."
- added: "F., Dorovkov, M."
- added: "V., ..."
- added: "Cantley, L."
- added: "C."
- added `2023`: "(2023)."
- added: "An atlas of substrate specificities for the human serine/threonine kinome."
- added `613, 7945, 759, 766, 10.1038, 022, 05575, 3`: "*Nature, 613*(7945), 759-766. https://doi.org/10.1038/s41586-022-05575-3"
- added: "Kojaku, S., Yoon, J., Constantino, I., & Ahn, Y.-Y."
- added `2021`: "(2021)."
- added: "Residual2Vec:"
- added: "Debiasing graph embedding with random graphs."
- added `34, 10.48550`: "In *Advances in Neural Information Processing Systems 34*. https://doi.org/10.48550/arXiv.2110.07654"
- added: "Shi, Z."
- added `2024`: "(2024)."
- added: "*HCC multiomics data* [Data set]."
- added `10.5281`: "Zenodo. https://doi.org/10.5281/zenodo.14553766"
- added: "UniProt Consortium."
- added `2025`: "(2025)."
- added: "UniProt:"
- added `2025`: "The Universal Protein Knowledgebase in 2025."
- added `53, 10.1093`: "*Nucleic Acids Research, 53*(D1), D609-D617. https://doi.org/10.1093/nar/gkae1010"
- added: "Yaron-Barir, T."
- added: "M., Joughin, B."
- added: "A., Huntsman, E."
- added: "M., Kerelsky, A., Cizin, D."
- added: "M., Cohen, B."
- added: "M., Regev, A., Song, J., Vasan, N., Lin, T.-Y., Orozco, J."
- added: "M., Schoenherr, C., Sagum, C., Bedford, M."
- added: "T., Wynn, R."
- added: "M., Tso, S.-C., Chuang, D."
- added: "T., Li, L., Li, S."
- added: "S.-C., ..."
- and 5 further added sentences or rows.

## 6. Sections removed from the old version

| Part | Old section | Words |
|---|---|---:|
| Chapter IV | 4.2.4 Concatenation, and Why It Is Not Used | 118 |
| Chapter IV | 4.9 The Three Validation Tests | 32 |
| Chapter IV | 4.9.2 Test 2: Presence in the Liver Data | 122 |
| Chapter IV | 4.9.3 Test 3: The Healthy-Versus-Cancer Rank Shift | 626 |
| Chapter IV | 4.9.4 Cross-Referencing the Three Tests | 135 |
| Chapter V | PART A. EVALUATION OF EXPERIMENT 1 | 137 |
| Chapter V | PART B. REBUILD AND REPRODUCIBILITY | 0 |
| Chapter V | 5.9 The Rebuilt Graphs | 187 |
| Chapter V | 5.10 The Spectral Repair Verified | 373 |
| Chapter V | 5.11 Concat Fails Its Seed Control | 228 |
| Chapter V | PART C. THE THREE VALIDATION TESTS | 0 |
| Chapter V | 5.13 Test 2: Presence in the Liver Data | 196 |
| Chapter V | 5.14 Test 3: The Healthy-Versus-Cancer Rank Shift | 0 |
| Chapter V | 5.14.1 Runs Completed | 132 |
| Chapter V | 5.14.2 The Single-Null Result | 261 |
| Chapter V | 5.14.3 Twenty Nulls at 150 Sites | 207 |
| Chapter V | 5.14.4 All Sites | 354 |
| Chapter V | 5.14.5 The Selection Rule | 301 |
| Chapter V | 5.14.6 The Candidates | 212 |
| Chapter V | 5.14.7 Cross-Referencing the Three Tests | 183 |
| Chapter V | PART D. THE CANDIDATE | 23 |
| Chapter V | 5.15 SQSTM1 T269 and S272 | 38 |
| Chapter V | 5.15.1 Four Estimators of One Change | 137 |
| Chapter V | 5.15.2 One Batch Carries the Magnitude and Another Opposes It | 82 |
| Chapter V | 5.15.3 The F46-F48 Controls Are Not at the Detection Floor | 74 |
| Chapter V | 5.15.4 The Protein Level Cannot Be Checked | 51 |
| Chapter V | 5.15.5 How KSEA Reaches Its Value | 47 |
| Chapter V | 5.16 The Four Kinases Annotated to the Pair | 253 |
| Chapter V | 5.17 What the Agreements Rest On | 326 |
| Chapter VI | 6.3 The Candidate and Its Caveats | 460 |
| Chapter VII | 7.3.2 Extend the Test 3 Null Sweep | 84 |
| Chapter VII | 7.3.3 Validate SQSTM1 T269/S272 | 224 |
| Chapter VII | 7.3.4 Resolve the Dataset and the Pairing | 57 |
| Chapter VII | 7.3.5 Protein-Corrected Differential Sites | 48 |
| Appendices | APPENDICES | 97 |
| Appendices | A.2 Graph Construction | 168 |
| Appendices | A.5 The Three Tests | 221 |
| Appendices | APPENDIX B: THE FULL CANDIDATE SHORTLIST | 1850 |
| Appendices | B.2 Suppressed by the Real Pairing | 93 |
| Appendices | D.5 The Selection Rule | 146 |
| Appendices | E.3 Memory, and Why the Scoring Cache Is Chunked | 119 |

## 7. New sections and what each reports

| Part | New section | Words | What it reports, and from what |
|---|---|---:|---|
| Chapter III | 3.3.2 The CoPheeMap HCC Cohort | 348 | Describes the CoPheeMap tables and the coverage filter. `scripts/copheemap/preprocess_copheemap.py`, `coverage_report.txt`. |
| Chapter III | 3.3.3 Site Mapping to UniProt Canonical Positions | 261 | Mapping of sites to UniProt canonical positions. `scripts/copheemap/map_sites_uniprot.py`, `site_mapping_report.txt`. |
| Chapter III | 3.9 The PhosphoSitePlus Audit | 209 | Audit of how PhosphoSitePlus is read. `scripts/copheemap/psp_audit_v3.py`, `outputs_v3/psp_audit/psp_audit.txt`. |
| Chapter IV | The defect. | 196 | Restructure of the old Section 4.2.3 into a run-in heading; the Experiment 1 null-space defect. |
| Chapter IV | The repair. | 480 | Same origin; the repair, with Table 4.1. Build B from `fig_4_2_seedcorr.csv`, build A from a code comment only. |
| Chapter IV | A remaining limitation. | 235 | New: the solver returns 7 of 15 null vectors on the CoPheeMap graph. `outputs_v4/smoke/smoke_report.txt`. |
| Chapter IV | 4.4.1 Embedding Features | 151 | Embedding feature layout (old Section 4.4, rewritten). Code: `src_prediction/data_prep/pair_features.py`. |
| Chapter IV | 4.4.2 From Embedding Features to Pair Features | 541 | The three feature designs and the variance decomposition. `outputs_v5/smoke/smoke_report.txt`. |
| Chapter IV | 4.4.3 The Kinase Library Motif Percentile | 295 | Kinase Library motif percentiles. `scripts/copheemap/kinlib_score_v4.py`, `outputs_v4/kinlib/`. |
| Chapter IV | 4.10 Experiment 2: The Tumor Shift | 0 | Heading only. |
| Chapter IV | 4.10.1 The Strict Set and Test 2 | 168 | Strict set and Test 2. `outputs_v3/kinase_filters/`. |
| Chapter IV | 4.10.2 The Paired Per-Site Shift | 219 | Paired per-site shift. `scripts/copheemap/paired_v3.py`. |
| Chapter IV | 4.10.3 The Null and the Candidate Rule | 286 | 50 nulls and the candidate rule. `scripts/copheemap/after_v5.py`. |
| Chapter IV | 4.10.4 The Seed Control | 66 | Seed control. `outputs_v5/rank_shift/*seedcontrol*`. |
| Chapter IV | 4.10.5 Top-K Gain | 97 | Top-K gain. `after_v5.py`. |
| Chapter IV | 4.10.6 The Catalytic Flag | 172 | Catalytic flag. `scripts/copheemap/catalytic_v3.py`. |
| Chapter IV | 4.11 Experiment 2: Supporting Analyses | 0 | Heading only. |
| Chapter IV | 4.11.2 Activity from Known and Motif-Predicted Substrates | 130 | Activity v1 and v2. `scripts/copheemap/activity_figure_v3.py`, `kinase_report_v3.py`. |
| Chapter IV | 4.11.3 Kinase Expression | 82 | Kinase expression. `scripts/copheemap/kinase_expression_v3.py`. |
| Chapter IV | 4.11.4 Differential Phosphosites | 101 | Differential phosphosites. `scripts/copheemap/diffsites_v3.py`. |
| Chapter IV | 4.12 Alternatives Tested and Not Adopted | 19 | Heading only. |
| Chapter IV | 4.12.1 Pathway Nodes | 137 | Pathway nodes. `outputs_v3/estimates/pathway_nodes.txt`, `outputs_v4/graph/copheemap_pw_meta.json`. |
| Chapter IV | 4.12.2 Residual2Vec | 250 | Residual2Vec. `outputs_v3/r2v/`, `outputs_v3/r2v_mf/r2v_mf_audit.txt`. |
| Chapter V | 5.10 The Experiment 2 Graphs and the Seed Control | 206 | CoPheeMap graphs and seed control. `copheemap_meta.json`, `outputs_v5/rank_shift/`. |
| Chapter V | 5.11 Site Specificity: From Embedding Features to Pair Feature | 533 | Site specificity of three models. `after_v5.txt`, `after_v4.txt`. |
| Chapter V | 5.12 Recovery of Known Pairs | 145 | Recovery of known pairs. `after_v5.txt`. |
| Chapter V | 5.12.1 Held-Out Evaluation | 449 | Five-fold held-out CV. `thesis/analysis/heldout_cv.py`, `heldout_cv_summary.csv`. |
| Chapter V | 5.13 The Tumor Shift Against Fifty Nulls | 816 | Tumor shift against 50 nulls, 23 candidates. `outputs_v5/kinase_report.csv`. |
| Chapter V | 5.14 Candidates Depend on Model Design | 401 | Candidates under three models. `kinase_report.csv`, `after_v4.txt`. |
| Chapter V | 5.15 Top-K Gain | 337 | Top-K gain. `after_v5.txt`. |
| Chapter V | 5.16 Focus Sites | 519 | Focus sites. `v5_focus_sites.csv`. |
| Chapter V | 5.18 Activity from Known and Motif-Predicted Substrates | 201 | Activity v1 and v2. `kinase_report.csv`. |
| Chapter V | 5.19 Kinase Expression | 160 | Kinase expression. `kinase_expression_report.txt`. |
| Chapter V | 5.21 Case Study: CDKL5 at SQSTM1 S272 | 360 | CDKL5 at SQSTM1 S272. Several outputs and Thinwa et al. (2024). |
| Chapter V | 5.22 Non-Catalytic Kinases | 114 | Non-catalytic kinases. `catalytic_report.txt`. |
| Chapter V | 5.23 Alternatives Not Adopted | 447 | Pathway nodes and Residual2Vec. `smoke_report.txt`, `r2v_mf_audit.txt`, `after_v3b.txt`. |
| Chapter VI | 6.3 From a Fixed Ordering to Site-Specific Rankings | 527 | Interpretation of the move to pair features. No new analysis. |
| Chapter VI | 6.4 What the Candidates Are | 394 | Interpretation of the candidates. No new analysis. |
| Chapter VII | 7.3.2 Site-Level and Kinase-Level Held-Out Evaluation | 75 | Future work. |
| Chapter VII | 7.3.3 A Stable, Site-Specific Debiased Embedding | 100 | Future work. |
| Chapter VII | 7.3.4 Experimental Validation of the Top Pairs | 112 | Future work. |
| Chapter VII | 7.3.5 Protein-Corrected Differential Sites and the Pairing | 54 | Future work. |
| Appendices | A.2 Experiment 2 Graph Construction | 130 | Commands for the Experiment 2 graphs. |
| Appendices | A.5 Experiment 2: Models, Controls and Supporting Analyses | 443 | Commands for Experiment 2 models and controls. |
| Appendices | APPENDIX B: CANDIDATE AND FOCUS-SITE TABLES | 0 | Heading. |
| Appendices | B.1 Supporting Evidence for the 23 Candidates | 720 | Evidence table for the 23 candidates. `v5_candidates.csv`. |
| Appendices | B.2 Focus Sites Under the Three Models | 338 | Focus sites, all models. `v5_focus_sites.csv`. |
| Appendices | B.3 Candidates of the Ablations | 154 | Candidate lists of the two ablations. `kinase_report.csv`. |
| Appendices | B.4 Held-Out Evaluation by Annotation Stratum | 346 | Held-out CV by stratum. `heldout_cv_summary.csv`. |
| Appendices | D.3 Pair-Only Features | 110 | Code listing. |
| Appendices | D.6 The Candidate Rule | 94 | Code listing. |
| Appendices | E.3 Memory | 78 | Memory notes. Run logs. |
