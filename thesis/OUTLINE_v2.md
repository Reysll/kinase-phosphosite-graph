# Thesis outline, version 2

Restructured 2026-11-03 for the final story. Supersedes the chapter plan
implied by `thesis/chapters/chapter_05_results_draft_outline.md`, which was
written around the four-network design and the June phase numbering.

Defense target is the third week of November 2026. Analysis is frozen with one
exception, the 20-null all-sites Test 3 sweep now running, whose numbers enter
as `[TODO: 20-null all-sites run]` placeholders wherever a margin or a
candidate count depends on them.

Target length is 60 to 80 numbered pages, excluding front matter, references
and appendices. The allocation below sums to 76.

| Chapter | Pages | State |
|---|---|---|
| I Introduction | 8 | to draft |
| II Background and related work | 11 | reuse `chapter_02_background.md`, update |
| III Data and graph construction | 11 | rewrite around the rebuild |
| IV Methods | 13 | rewrite, absorbing `chapter_04_prediction_methodology.md` |
| V Results | 20 | restructure from `chapter_05_experiments_and_results.md` plus new |
| VI Discussion | 9 | to draft |
| VII Conclusion and future work | 4 | to draft |

## What changed in the story, and why the structure changes with it

Three things happened after the October drafts were written, and each one moves
material between chapters.

The October validation round retracted the headline. The context effect does
not survive a degree-preserving null, the predicted ranking is graph degree at
Spearman -0.9995, and a popularity baseline beats every model. That work is no
longer a set of caveats attached to a positive result. It is the result, and it
belongs in Chapter V as a validation study in its own right, which is what
section V.A is.

The network was rebuilt on one shared node set, so the comparison the thesis
makes is now between two graphs differing only in co-phosphorylation rather
than between four networks with unequal site coverage. The old graph's defects
become the motivation for Chapter III rather than an audit appendix.

The spectral embedding's null-space defect was diagnosed and repaired, which
is what made a reproducible comparison possible at all. The repair is a methods
contribution and sits in Chapter IV, and its verification, a seed control that
flags 0 of 432 kinases where the unrepaired version flagged 423, is a Chapter V
result.

## Chapter I. Introduction (8 pages)

| Section | Pages | Content | Numbers from |
|---|---|---|---|
| 1.1 Phosphorylation and the prediction problem | 1.5 | what a kinase-substrate association is, why assigning kinases to sites matters clinically | `thesis/references.md` (Deznabi et al., 2020; Needham et al., 2019) |
| 1.2 The annotation gap and its bias | 1.5 | over 95% of reported human phosphosites have no known kinase; about 80% of annotated sites belong to 20% of kinases; roughly 150 kinases have no known substrate | `thesis/references.md`, verified quotes |
| 1.3 Why context should help, and the hypothesis | 1.5 | tissue-specific co-phosphorylation as evidence a generic resource cannot carry; the hypothesis the project set out to test | prose, no numbers |
| 1.4 Research questions | 1 | RQ1 does adding liver co-phosphorylation change which kinases are predicted; RQ2 does any such change survive a degree-preserving null; RQ3 can the pipeline nominate validation candidates a collaborator can test | prose |
| 1.5 Contributions | 1.5 | (i) a reproducible two-graph construction on one shared node set; (ii) a diagnosis of the spectral null-space defect and its repair; (iii) an evaluation suite that falsified the project's own headline; (iv) a candidate nomination with its caveats measured | section cross-references |
| 1.6 Thesis structure | 1 | chapter map | none |

Chapter I is written last, after V and VI are fixed, because its contribution
list has to match what Chapter V actually shows.

## Chapter II. Background and related work (11 pages)

Reuse `thesis/chapters/chapter_02_background.md`, 2,397 words, sections 2.1 to
2.9 as they stand. Four updates are needed where the story changed.

| Section | Pages | Change | Numbers from |
|---|---|---|---|
| 2.1 to 2.4 | 5 | no change; sequence, structure and network methods | `chapter_02_background.md`, citations in `thesis/references.md` |
| 2.5.2 Spectral embeddings | 1.5 | **rewrite.** The current text repeats the claim that spectral embeddings do not share node2vec's hub bias. That claim is inverted on this data. State the normalized Laplacian's properties correctly, including the C-dimensional null space, and forward-reference IV.2.3 | `src_prediction/embeddings/embedding_strategy.py`, `thesis/analysis/out/relational_only/spectral_nullspace.txt`, STATE.md retraction 12 |
| 2.5.3 Degree bias as a known failure mode | 1 | keep, strengthen; this section now anticipates the main result | same |
| 2.6 Context-specific biological networks | 1.5 | keep | `chapter_02_background.md` |
| 2.7 Inferring kinase activity | 1.5 | keep, including the corrected statement that KSEA and ranking nominate few kinases in common but no more rarely than chance | `thesis/analysis/out/ksea_ranking_overlap.txt` |
| 2.8 Evaluation practice and its pitfalls | 1 | keep; add the popularity-baseline literature as the precedent for V.A.5 | `chapter_02_background.md` |
| 2.9 Summary and the gap addressed | 0.5 | rewrite to match the revised contribution list | none |

## Chapter III. Data and graph construction (11 pages)

The rebuilt network is the subject. The previous graph is described only as the
motivation, in III.6.

| Section | Pages | Content | Numbers from |
|---|---|---|---|
| 3.1 Overview and design principle | 0.5 | two graphs, one shared node set, one difference | `src/graph/rebuild_network.py` docstring |
| 3.2 Raw sources | 2 | the seven inputs with row counts, the STRING provenance resolution, the liver workbook described without attribution | `data/raw/`, `thesis/RESEARCH_LOG.md` 2026-11-02 and 2026-11-03, `thesis/analysis/out/graph_protein_audit_rebuild.txt` §5 |
| 3.3 The shared node set | 1.5 | union and strict variants; why union was chosen; node composition | `outputs/rebuild_union_meta.json`, `outputs/rebuild_strict_meta.json`, `outputs/rebuild_union_nodes.csv.gz` |
| 3.4 Edge construction | 2 | the seven relations, the co-phosphorylation construction, the clique caps | `outputs/rebuild_union_meta.json`, `src/config.py`, `src/graph/liver_network.py` |
| 3.5 Identifier handling | 1.5 | the STRING file swap, symbol normalization by accession, the 53 renames, the one ambiguity | `src/core/gene_symbols.py`, `thesis/RESEARCH_LOG.md` 2026-11-03 later |
| 3.6 What the rebuild fixed, and why it was needed | 1.5 | the three defects of the previous builder as motivation, with the before and after table | `thesis/analysis/out/graph_protein_audit.txt`, `graph_protein_audit_rebuild.txt` |
| 3.7 The DEPOD correction and expansion | 1 | the reversed row, the appended newPairs file contributing nothing, the multi-site expansion 329 to 946 | `thesis/RESEARCH_LOG.md` 2026-11-02, `src/builders/ppase_substrate.py` |
| 3.8 Audit and reproducibility | 1 | the four audit conditions at 0, byte-identical rebuilds, component counts, the provenance flaw | `graph_protein_audit_rebuild.txt`, `outputs/rebuild_union_meta.json` |

Figures and tables: Table 3.1 sources; Table 3.2 node composition; Table 3.3
relation counts with the healthy and cancer totals; Table 3.4 defects before
and after; Table 3.5 symbol resolution; Figure 3.1 schema diagram; Figure 3.2
correlation sample-size distribution.

## Chapter IV. Methods (13 pages)

| Section | Pages | Content | Numbers from |
|---|---|---|---|
| 4.1 Overview and notation | 0.5 | the pipeline in one figure | none |
| 4.2 Node embeddings | 3.5 | the strategy interface; node2vec; the normalized Laplacian; **the null-space defect and its repair**; concatenation and why it was dropped | `src_prediction/embeddings/embedding_strategy.py`, `thesis/analysis/out/relational_only/spectral_{spectrum,nullspace,fix}.txt`, `thesis/EMBEDDING_DEFECT.md` |
| 4.3 The leakage guard | 0.5 | `phosphorylates` stripped before embedding | `src_prediction/engine/leave_one_out.py` |
| 4.4 Pair features | 1 | `[K, S, abs(K-S), K*S]`; the per-kinase constant blocks | `src_prediction/data_prep/pair_features.py`, `out/relational_only/embedding_geometry.txt` |
| 4.5 The classifier and its negatives | 1.5 | liblinear logistic regression, balanced weights; **the head-slice negative sampler and the random-negative rerun** | `src_prediction/engine/inference_all.py`, `src_prediction/data_prep/negative_sampling.py`, `out/negative_sampling_audit.txt`, `out/random_negatives/` |
| 4.6 Leave-one-out evaluation | 1.5 | the frozen trial set, a single trial, adjusted rank, within-category rank | `src_prediction/engine/leave_one_out.py`, `src_prediction/data_prep/{trial_sampling,kinase_categories}.py` |
| 4.7 Predict-all inference | 1 | one model per graph, two-tier masking, the chunked scoring cache | `src_prediction/engine/inference_all.py` |
| 4.8 Evaluation controls | 2.5 | the degree-preserving null; the seed control; the popularity baseline; site dependence | `src_prediction/runners/run_rank_shift.py`, `thesis/analysis/{null_compare,popularity_baseline,site_dependence,seedvar_compare}.py` |
| 4.9 The three validation tests | 1.5 | Test 1 RokaiXplorer; Test 2 filters; Test 3 rank shift with the selection rule | `scripts/rokai/`, `src_prediction/runners/run_kinase_filters.py`, `thesis/analysis/{test3_candidates,test3_substrate_overlap,test2_lookup}.py` |
| 4.10 Metrics and statistics | 0.5 | median adjusted rank, Hit@10/20, KS, Holm, BH, the add-one empirical p | `thesis/analysis/stat_tests.py`, `test3_null_fdr.py` |

Figures and tables: Figure 4.1 pipeline; Figure 4.2 eigenvalue spectrum with
the null space marked; Table 4.1 the repair measured across seeds; Table 4.2
feature layout; Table 4.3 the controls and what each one rules out; Table 4.4
the three tests.

## Chapter V. Results (20 pages)

Four parts. A is the validation study on the original pipeline, B is the
rebuild, C is the three tests, D is the candidate.

### V.A Evaluation of the original pipeline (8 pages)

The October findings, retained as a validation study rather than discarded.
Every number has a file in `thesis/analysis/out/`.

| Section | Pages | Content | Numbers from |
|---|---|---|---|
| 5.1 The four-network comparison | 1.5 | trial-level significance at n = 6,894; kinase-level non-significance | `out/stat_tests.txt`, `stat_tests_{trial,kinase}_level.csv` |
| 5.2 Seed variance exceeds the effect | 1 | seed noise +0.373 against context +0.249; six runs, six top-1 hubs | `out/seedvar_compare.txt`, `seed_averaged.txt`, `seed_averaged_top1.csv` |
| 5.3 The degree-preserving null | 1.5 | 95.8 to 96.2% identical ranks over 3 seeds; 100% of the necroptosis shift reproduced; within-category ranking does not escape | `out/null_compare.txt`, `null_casestudy.txt`, `withincat_null.txt` |
| 5.4 Site invariance | 1 | eta squared 0.9997; median per-kinase rank SD about 1 over 3,228 sites | `out/site_dependence.txt`, `site_dependence.csv` |
| 5.5 The popularity baseline | 1.5 | median 25.0 against 74.0, Hit@20 45.1% against 22.1%; models win for poor kinases on global rank | `out/popularity_baseline.txt`, `popularity_parity_stratified.csv` |
| 5.6 The mechanism: the ranking is graph degree | 1.5 | rho -0.9995 / -0.9973 / -0.9387; 12 to 17 of 32 spectral dimensions are sqrt(degree); kinase degree is 95.5% MSigDB cliques | `out/relational_only/{degree_rank,spectral_nullspace,degree_composition}.*` |
| 5.7 Negative sampling, and what the rerun settled | 1 | 55 of 420 kinases ever negative; the global effect is real, the direction does not rescue ranking | `out/negative_sampling_audit.txt`, `out/random_negatives/randneg_compare.txt` |

### V.B Rebuild and reproducibility (3 pages)

| Section | Pages | Content | Numbers from |
|---|---|---|---|
| 5.8 The rebuilt graphs | 1 | node and edge counts, components 70 / 21 / 24, audit at 0, byte-identical runs | `outputs/rebuild_union_meta.json`, `out/graph_protein_audit_rebuild.txt` |
| 5.9 The spectral repair verified | 1.5 | per-dimension correlation across seeds 0.0009 to 1.0000; the seed control at 0 of 432 against 423 before | `src_prediction/embeddings/embedding_strategy.py` comment block, `out/test3_shortlist.txt`, `outputs_prediction/rank_shift/` |
| 5.10 Concat is not reproducible | 0.5 | seed control flags 429 of 432, median abs delta 50.5 against 56.75 for the real comparison; saturated KS at 0.99 | `out/test3_rule_concat.csv`, `thesis/RESEARCH_LOG.md` 2026-11-03 |

### V.C The three tests (6 pages)

| Section | Pages | Content | Numbers from |
|---|---|---|---|
| 5.11 Test 1, RokaiXplorer | 1.5 | 96 kinases scored, 55 significant; 533 unique target sites, 126 significant; settings recorded | `scripts/rokai/data/rokaixplorer_{kinases,targets}.csv.csv`, `outputs_prediction/rokai/rokai_prep_summary.txt` |
| 5.12 Test 2, the two filters | 1 | 20 of 420 kinases in ProteinExpression, 2 surviving identification, 106 phospho-detected; the sheet is 444 rows | `outputs_prediction/kinase_filters/kinase_filters_report.txt`, `kinases_all.csv` |
| 5.13 Test 3, the rank shift | 2.5 | 150-site and all-sites runs; the seed control at 0; **the single-null result that the real shift sits below its own null**; the 20-null analysis; the selection rule and its counts | `out/test3_shortlist.txt`, `test3_null_fdr{,_allsites}.txt`, `test3_candidates.txt`, `[TODO: 20-null all-sites run]` |
| 5.14 What the rule selects | 1 | 62 candidates at a 20-rank margin, 93 at 10, 21 at 40; 51 of 62 were discarded by the z test; 120 suppressed by real pairing; the three-way agreement counts | `out/test3_candidates.{txt,csv}`, `test3_candidates_shortlist.csv`, `[TODO: 20-null all-sites run]` |

### V.D The candidate (3 pages)

| Section | Pages | Content | Numbers from |
|---|---|---|---|
| 5.15 SQSTM1 T269 and S272 | 1.5 | four estimators of the same change; the per-plex table; the F46-F48 controls at the 90th to 92nd percentile; SQSTM1 absent from the protein sheet | `out/sqstm1_lead_site.txt`, `thesis/CANDIDATES.md` |
| 5.16 The four kinases on it | 1 | CDKL5, MAPK12, MAPK13, CDK1; Test 3, KSEA and RokaiXplorer side by side; none detected in the liver data | `out/test2_lookup.txt`, `out/test3_candidates_shortlist.csv`, `data/raw/Kinase_Substrate_Dataset.tsv` |
| 5.17 What the agreements rest on | 0.5 | BAD S118 carries 5 of 7, BAD S75 carries 4; removing the two SQSTM1 sites unscores three of the four kinases | `out/test3_substrate_overlap.{txt,csv}` |

## Chapter VI. Discussion (9 pages)

| Section | Pages | Content | Numbers from |
|---|---|---|---|
| 6.1 What the controls revealed | 2 | each control and the claim it removed; why a seed control and a degree null are not optional | V.A, V.B |
| 6.2 Why context entered through degree | 2.5 | the chain from MSigDB cliques to degree to null-space dimensions to rank; correlation edges collapse the site embeddings; the magnitude threshold result | `out/relational_only/{degree_composition,embedding_geometry,corr_edge_variants}.*` |
| 6.3 The candidate and its caveats | 2 | what SQSTM1 T269/S272 is and is not evidence for; the estimator difference; the shared-substrate problem | V.D, `thesis/CANDIDATES.md`, `thesis/references.md` |
| 6.4 Limitations | 2 | dataset provenance unresolved; no patient pairing; no protein-level correction; 5 nulls at all sites; concat not evaluable; Test 2 not satisfiable as written | STATE.md open decisions 5, 10, 12; `out/diffsites/diffsites_limitations.txt` |
| 6.5 Threats to validity | 0.5 | what would overturn the conclusions | prose |

## Chapter VII. Conclusion and future work (4 pages)

| Section | Pages | Content | Numbers from |
|---|---|---|---|
| 7.1 Conclusions against the research questions | 1.5 | RQ1 yes and measurably, RQ2 no, RQ3 one candidate with a named experiment | Chapter V |
| 7.2 Methodological recommendations | 1 | discard the whole Laplacian null space; report a degree baseline; threshold correlation edges by magnitude; never ship a context comparison without a degree null | `thesis/EMBEDDING_DEFECT.md`, STATE.md open decision 13 |
| 7.3 Future work | 1.5 | the magnitude-thresholded graph at the 95th percentile; the relational-only feature layout; the wet-lab validation of T269/S272; protein-corrected differential sites | STATE.md open decisions 9, 12, 13; `thesis/CANDIDATES.md` |

## Appendices, unnumbered

| Appendix | Content | Source |
|---|---|---|
| A | Reproduction commands, one per result | `CLAUDE.md` key commands, `thesis/STATE.md` findings table |
| B | The full 62-candidate shortlist | `out/test3_candidates_shortlist.csv` |
| C | Differential phosphosite shortlist, 659 sites | `thesis/advisor_package/differential_shortlist.csv` |
| D | Graph construction walkthrough for a biologist | `thesis/GRAPH_WALKTHROUGH.md` |

## Material deliberately not in the thesis

Recorded so a reader of the repository does not look for it.

- The June phase numbering and the four-network tables. Superseded by the
  rebuild; the numbers are in `CLAUDE.md` and are single-seed.
- Every retracted claim in `thesis/STATE.md`, in particular the node2vec
  single-seed comparisons, the top-1 hub-monopoly tables, the necroptosis
  cluster as liver-specific and TTK as an exception to the null.
- The context-conditioned kinase feature, the 15.2% against 60% gate, the
  relational-only baseline results, the drop-K diagnostic and the lbfgs flag.
  None has a source in the repository and no run exists.
- `outputs_prediction/.../allsites_spectral_summary.txt` and the quarantined
  `out/null/_INVALID_batch_words4/`.

## Drafting order and what each chapter waits on

| Order | Chapter | Waits on |
|---|---|---|
| 1 | III | nothing, written 2026-11-03 |
| 2 | IV | nothing, written 2026-11-03 |
| 3 | V.A, V.B | nothing |
| 4 | V.C, V.D | the 20-null all-sites sweep for its margins |
| 5 | VI | V complete |
| 6 | II update | V complete, for the forward references |
| 7 | I, VII | V and VI fixed |
| 8 | docx build, equation rendering decision | all chapters |

The equation rendering decision is still open and affects numbering, so it has
to be settled before the build rather than at it. See `thesis/STATE.md` open
decision 7.
