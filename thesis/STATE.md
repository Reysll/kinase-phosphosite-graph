# Thesis state

Last updated 2026-11-28, after both phases of the restructure in
`thesis/RESTRUCTURE_PLAN.md`, the final cleanup that closed it and the
review fixes that followed.
Project path `L:\Projects\Kinase_Substrate_HGN`.
Paths are relative to the repository root. Interpreter: `.venv312/Scripts/python`.
The pre-rebuild recovery point that this file used to hold, the 2026-10-26
findings table for Experiment 1, is in git history and is superseded by
Chapters V and VI of the thesis.

## What the thesis argues

The hypothesis is that tissue-specific co-phosphorylation, added to a
heterogeneous graph of curated kinase-substrate, phosphatase, pathway and
protein interaction evidence, should improve the assignment of kinases to
phosphosites in that tissue, most of all for understudied kinases. The thesis
tests that hypothesis twice under controls. In Experiment 1 the apparent
support is explained by node degree, and the mechanism is traced in full. In
Experiment 2 each link of that mechanism is addressed and a small, measured,
site-specific effect survives. The central contribution is therefore
methodological: a validation framework, a repaired spectral embedding and a
feature design whose rankings actually depend on the site.

## Experiment 1 against Experiment 2

| | Experiment 1 | Experiment 2 |
|---|---|---|
| Graphs | Generic, Control, Cancer, Liver FC. Node sets differ, so coverage and context are confounded | one healthy and one cancer graph on a shared node set, differing only in co-phosphorylation |
| Data | workbook of 18 tumor and 18 adjacent samples | CoPheeMap release, 165 tumor and 165 normal samples |
| Scale | Generic 13,317 nodes, 1,095,541 edges; liver networks 16,605 declared nodes | 32,523 nodes, 2,126,905 shared edges, 1,703,156 normal and 1,703,157 tumor correlation edges |
| Edge rule | pooled 80th percentile, no significance control | 98th percentile per sign and per condition, Jaccard 0.131 |
| Embedding | node2vec and spectral, null space not discarded | spectral with the null-space repair |
| Regime | leave-one-out, 6,909 trials over 2,459 sites, n = 6,894 | predict-all, 299 detected kinases at 13,051 measured sites |
| Outcome | the effect does not survive the controls | a site-specific effect survives for 23 of 299 kinases |

## The final model

The pair-only model. One spectral embedding per graph, 32 dimensions, fitted
with the `phosphorylates` edges removed. Three standardized features per
kinase and site pair: the cosine of the two embeddings, the Kinase Library
motif percentile, and an indicator for a missing percentile. Logistic
regression, trained on every known pair with negatives capped at 50 per site,
511,744 training pairs, identical for both graphs. Ranking is among the 299
kinases detected in the cohort. The two ablations that preceded it, the
embedding-feature model and the motif-augmented model, are reported as
ablations because a feature depending only on the kinase carried 99.3% of the
within-site score variance in a 500-site sample of the cancer graph.

## Key numbers

| | Value |
|---|---|
| Experiment 1, median adjusted rank, node2vec Generic to Liver FC | 188.0 to 165.0 |
| Experiment 1, median adjusted rank, spectral | 79.0 Generic, 74.0 on all three context networks |
| Degree-preserving null, identical trial ranks | 95.8 to 96.2% |
| Seed noise against the context effect, node2vec | 0.373 against 0.249 |
| Popularity baseline against the best model | median 25.0 against 74.0, Hit@20 45.1% against 22.0% |
| Kinase identity as a share of within-site rank variance | 99.97% over 3,228 sites |
| Rank against embedding-graph degree, spectral | Spearman -0.9995 |
| Kinase degree that is pathway co-membership | 95.5% |
| Spectral repair, across-seed per-dimension correlation | 0.0009 to 1.0000, 32 of 32 dimensions |
| Experiment 2 seed control | 0 of 299 kinases, all three models |
| Pair-only, distinct kinases in some top 10 | 261 of 299 cancer, 267 healthy, against 27 for the embedding-feature model |
| Pair-only, known pairs of 1,407, median rank of 299 | 25 cancer, 24 healthy, held out the same |
| Pair-only, known pairs in the held-out top 10 | 342 cancer (24.3%), 379 healthy (26.9%), against 3.3% for a random order |
| Candidates against 50 degree-preserving nulls | 23 of 299, margins 1 to 5 ranks, strata 8 of 108 poor, 10 of 94 average, 5 of 97 rich |
| Candidates under the three feature designs | 60, 5 and 23, almost no overlap |
| CDKL5 at SQSTM1 S272 | rank 5 healthy and 3 cancer, site up 1.58 log2 units, inferred activity +0.448 at z 24.15 |
| Differential phosphosites | 1,854 of 13,051, 742 up and 1,112 down |
| Popularity baseline, Experiment 2 held out | median 13.0 against 25.0 overall; model ahead by 179 and 81 ranks for poor and average kinases |
| Distinct kinases in some top 10, baseline against model | 10 against 261 cancer and 267 healthy |
| Candidate pairs | 11,876 screened, 321 shortlisted by direction, 102 direction-specific and not protein-explained |
| Protein-explained shortlist pairs | 192 of the 278 with a measured protein |
| SQSTM1 protein against its S272 site | protein 1.16, site 1.58, difference 0.42, so protein-explained |

## The document

`thesis/build/thesis.pdf`, rebuilt 2026-11-28 by `thesis/build/rebuild.sh`.
193 pages with text, 56 tables, 16 figures, 8 appendices, and the abstract
prints that same 193. All 25 UTRGV format rules pass
(`thesis/build/FORMAT_CHECK.md`) and every cross-reference resolves
(`thesis/build/xref_check.py`, new). The three algorithm boxes, Figures 4.4 to
4.6, are rendered pseudocode, so each carries alt text in the .docx that says
what its algorithm does; the data figures carry their reading in the caption
instead.

`thesis/build/thesis.docx` is the file the PDF is converted from and the file
the committee receives. It opens without the "fields that may refer to other
files" prompt: `w:updateFields` was a leftover from when the table of contents
was a Word field, and the contents and the two lists are now literal text from
`page_index.json`. The document carries no field but the page number in each
footer, every one of its 26 images is embedded, and no relationship points
outside the package. Word lays it out as 198 pages, matching the PDF exactly,
193 of them with text.

Every page in the ledger was refreshed against the built PDF by
`thesis/audit/refresh_pages.py` and every pairing of printed page to physical
page verified. `thesis/audit/recheck_claims.py` then re-read every source file
and, with `--relabel`, wrote the outcome back to the status column, because the
old MATCH total of 3,084 folded three outcomes into one label. The ledger now
stands at **2,822 MATCH, 197 UNCONFIRMED, 35 REMOVED, 32 SOURCE NOT TEXT and
24 NO SOURCE of 3,110**, and no row is a MISMATCH. REMOVED is a row whose
sentence the summary removal deleted: the row is kept as the record of what was
claimed, is not rechecked and keeps the page it had, and every one of its values
was confirmed to appear elsewhere in the thesis. No row names a source that is gone: the
one that did, claim 640, now names the two files whose intersection gives its
12,907 measured sites with a motif window, counted from both on 2026-11-28 and
carried in `CONFIRMED_BY_HAND` so `--relabel` does not overwrite a human
verification with its own weaker result. UNCONFIRMED means the source was read
and a text search did not locate the value, which is a statement about that
second,
cruder read and not a retraction of the first: every row was verified against
its source when it was written, by the script its how_checked field names. The
four kinds that account for those rows, and the four kinds of SOURCE NOT TEXT,
are set out in `thesis/audit/RECHECK_RESTRUCTURE.md`. Chapter
sources in the build are `chapter_01_introduction.md`,
`chapter_02_background.md`, `chapter_03_data_and_graph_v2.md`,
`chapter_04_methods_v2.md`, `chapter_05_results_v2.md`,
`chapter_06_discussion.md` and `chapter_07_conclusion.md`. The non-`v2`
variants of Chapters III, IV and V in the same directory are not built.

## Open TODOs

1. **Committee feedback, 2026-11-27.** The computer science sections need to be
   clearer and the research questions need to be answered explicitly. See
   `thesis/COMMITTEE_FEEDBACK.md` and the plan in
   `thesis/RESTRUCTURE_PLAN.md`. This is the active task. Phase one is done:
   plan tasks 1, 2, 3, 8 and 12 and the approved new analyses. Every Chapter V
   section now names the question it serves, Section 7.1 is one answer per
   question with Section 7.2 on why the work matters, and Table 1.1 is the
   roadmap. Awaiting approval before plan task 4 (the notation table and the
   script-K renaming), task 5 (Algorithms 2, 3 and 5, captioned as figures by
   amendment 8) and task 7 (the running example). The Appendix H moves and the
   Chapter II, III and VI trims are not started and are not to be started
   without instruction. Phase two is done as well: tasks 4, 5, 7, 9, 11, 14
   and 15. The body is 40,592 words against the 33,826 the plan measured, and
   the document is 195 pages against 173, because the approved additions are
   larger than the approved cuts. The length was then accepted as it stands:
   the Chapter II and Chapter III moves and the remaining Chapter IV moves are
   closed and are not to be done. What followed was cleanup only, the abstract
   page count, the ledger statuses and the algorithm alt text, then the review
   fixes: Chapter V renumbered to close the gap the Appendix H move left at
   5.22, so the chapter now runs 5.1 to 5.25, Table 1.1's section lists
   corrected, and every description of the 102 candidate pairs made direction
   aware, since the down group was cut on healthy rank and 43 of the 321
   shortlisted pairs have no protein measurement. Last, five redundant chapter
   summaries went: Sections 3.11, 4.14 and 6.7 deleted, Section 2.9 reduced to
   the gap it names and Section 5.25 to the controls table, with Table 5.16's
   restatement of the research-question answers dropped because Section 7.1
   gives them. Section 5.9 was kept and retitled, since it is the Experiment 1
   verdict and the specification it set rather than a summary, and Section 1.5
   gained a significance paragraph previewing Section 7.2.
2. **One amendment was not followed as written, pending review.** It asked the
   new Section 5.24 to state that the Experiment 1 popularity baseline won in
   every group. Section 5.5 and
   `thesis/analysis/out/popularity_parity_stratified.csv` show it lost to every
   model on poorly annotated kinases at a rank-biserial of 0.48 to 0.81, so
   Section 5.24 says that instead. Confirm the wording.
3. **CoPheeMap has no publication citation of its own.** The data are cited as
   the Zenodo record of Z. Shi (2024). Replace when a CoPheeMap paper is known.
4. **Acknowledgments wording.** The agency of NIH award 2R01LM012980-05A1 is
   not named because it was not verified. Awaiting the advisor.
5. **Abstract page count convention.** The abstract prints 193 pp., which is
   `index_pages`' count of pages carrying text: the three unnumbered front
   pages, the 16 roman front-matter pages and the 174 arabic body pages,
   excluding the 5 blank separators. It is generated from the build, so it
   moves with the document. The convention is stated in the docstring of
   `_abstract_details` in `thesis/build/build_docx.py`. The two other readings
   are 198 for every PDF page and 174 for the last arabic page. Confirm with
   the Graduate College which they want.
6. **Sample correspondence.** The 165 normal and 165 tumor columns are matched
   by their label numbering, which the files do not document. Confirm with the
   data provider before any paired analysis is reported as paired.
7. **Byte-identical rebuild of the Experiment 2 graph is not claimed.** Two
   builds compared by checksum would settle it.
8. **RokaiXplorer network settings** for the CoPheeMap runs were not recorded,
   so they are not stated.
9. **Open research items** are Sections 7.4.1 to 7.4.5: rerun the Experiment 1
   comparison on the repaired pipeline, fold by site and by kinase, find a
   stable debiased embedding, validate the top pairs experimentally and
   protein-correct the differential sites.

## Last commits

```
5af74c0 Remove the redundant chapter summaries, and the ledger REMOVED status
b7b01eb Remove the redundant chapter summaries, and add significance to Chapter I
dfb8d05 STATE.md: record the review-fix commit hash
a64d1ef Review fixes: close the Chapter V numbering gap, Table 1.1 and the pair wording
a212a2e Two fixes: Figure 4.5's alt text and the source of claim 640
872521e Final cleanup: the abstract page count, honest ledger statuses and alt text
3e9e300 Tasks 14 and 15: cross-reference sweep, page refresh and the full claim recheck
73c0e30 Chapter VI: trim the repeated figures and the doubled causal chain
```

Branch `research/context-model`, pushed to `origin`. The working tree carries
untracked output directories under `outputs_v3/`, `outputs_v4/`, `outputs_v5/`
and `outputs_prediction/` and the rendered defense deck. No tracked file is
modified.
