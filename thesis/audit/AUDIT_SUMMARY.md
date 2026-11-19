# Thesis audit summary

> **Errata, 2026-11-18.** This summary is the original audit and three of its findings were wrong. The eigenvalue sentence was marked as matching at "13 to 18 of the 33 computed", but the source reports 72 computed. The Experiment 1 runtimes were reported as having no logs, but logs exist in `thesis/analysis/out/logs/` and `thesis/analysis/out/null/run_spectral.log`. Build A was reported as no longer existing, but it is saved as `outputs/rebuild_edges.csv.gz`. See `RECHECK_TIER1.md` and `RECHECK_TIER2.md`.

Read-only audit of `thesis/build/thesis.pdf` (172 pages, built 2026-11-13) and its chapter sources at HEAD `5406d8e`, against the baseline `b5f9306` (2026-11-04, 143 pages). No thesis file, output or script was changed, and no pipeline or analysis script was run. Counts and medians were read or computed from the saved files by read-only code kept outside the repository. DOIs were looked up in public registries (doi.org, Crossref, DataCite, Europe PMC, Zenodo). Everything written is in `thesis/audit/`.

## Bottom line

- **2,538 numeric claims** checked: **2,467 MATCH, 13 MISMATCH, 58 NO SOURCE.**
- The Experiment 2 result tables hold up. All 694 cells checked one by one against keyed output tables match, including the candidate, focus-site, held-out and edge-rule tables.
- The Experiment 1 results were carried over without a changed number. Sections 5.1 to 5.8 lost no number between the two versions.
- **The mismatches are few and real, and four of them are in text a committee will read:** Figure 3.1 prints the edge counts of a graph that no longer exists; "six different top kinases" is five, in three places; the pre-repair seed control is 423 of 430, not 432; the local negative-sampling test is 54 against 361, not 55 against 360.
- **Table 4.1 build A has no saved output.** Its numbers, including the headline 0.0009, exist only in a code comment, and the thesis repeats them in Chapters I, IV, VI and VII.
- **One unresolved contradiction in the data description:** the thesis says CoPheeMap is the Gao et al. cohort, published as 159 patients, and also reads its columns as 165 patient pairs.
- All 31 references resolve. Two need attention for what they are cited for, and one is not verifiable from its abstract.

## 1. Counts

| Status | Claims |
|---|---:|
| MATCH | 2,467 |
| MISMATCH | 13 |
| NO SOURCE | 58 |
| **Total** | **2,538** |

How the MATCH rows were established, strongest first:

| Method | Claims |
|---|---:|
| exact cell of a keyed output table | 694 |
| read or computed by hand from the named file | 606 |
| automatic: several numbers of the sentence or row on one source line | 469 |
| automatic: value on a labeled line of a report | 372 |
| recomputed from the output or data file | 304 |
| automatic: parameter found in a script | 19 |
| other automatic | 3 |

NO SOURCE by type: unsourced 42, literature or external 16.

**What MATCH means.** The number equals the value at the named place in an output, data file, log or script. It does not mean the analysis behind that file is correct. Narrative documents (`DECISIONS_LOG.md`, `MASTER_RUN_REPORT.md`, `RESULTS_SUMMARY.md` and other `.md` files) were not accepted as sources.

**Limits of this ledger.**

- The automatic tiers are weaker than the others. I read a random sample of 40 automatic prose matches: 37 pointed to the right line. In the other 3 the number was right but the file named was a coincidence. Use `how_checked` in `CLAIMS.csv` to filter them.
- `data/liver/LiverCancer_ProtExp_Phospho_casecntrl.xlsx` was not opened, in line with the standing instruction not to touch it. Workbook counts are traced to outputs made from it (`graph_protein_audit.txt`, `scripts/rokai/data/`).
- 161 numeric tokens are not claims and are left out of the ledger: section, table or figure identifier column (110); equation (10); count of the thesis's own items (9); metric definition (6); count of rows in the thesis's own table (5); caption definition (4); definition (3); illustrative statement (3); parameter of a definition (3); equation or formula in prose (3); caption, seeds named elsewhere (2); definition of DeepWalk special case (1); mathematical statement (1); table note on rounding (1).
- Spelled-out numbers below five are not extracted. Numbers inside Appendix D code listings are excluded.

## 2. Every mismatch

| ID | Page | Claim in the thesis | Value | Source | Value in source | Why it matters |
|---:|---:|---|---|---|---|---|
| 268 | 29 | Values are log2 intensities, ranging from 12.5 to 38.6 in the phosphosite table, and not ratios. | **12.5** | `data/processed/copheemap/extracted/copheemap_hcc/HCC_phospho_site_abun` | supplied tables: min 7.15, max 38.61. After the coverage filter: min 12.45 | the sentence describes the table 'as supplied'; 12.5 is the minimum only after the 70% coverage filter |
| 323 | 32 | Figure 3.1, text inside the image: Shared by both graphs: 1,396,759 edges. Healthy adds 1,674,351, cancer adds 1,832,766. (Shared by both graphs) | **1,396,759** | `outputs_v3/graph/copheemap_edges.csv.gz; thesis/figures/make_figures.p` | 2,126,905 shared edges | hard-coded in fig_3_1_schema from the replaced 19,480-node build; the figure was not regenerated |
| 324 | 32 | Figure 3.1, text inside the image: Shared by both graphs: 1,396,759 edges. Healthy adds 1,674,351, cancer adds 1,832,766. (Healthy adds) | **1,674,351** | `outputs_v3/graph/copheemap_edges.csv.gz; thesis/figures/make_figures.p` | 1,703,156 normal co-phosphorylation edges | hard-coded in fig_3_1_schema from the replaced 19,480-node build; the figure was not regenerated |
| 325 | 32 | Figure 3.1, text inside the image: Shared by both graphs: 1,396,759 edges. Healthy adds 1,674,351, cancer adds 1,832,766. (cancer adds) | **1,832,766** | `outputs_v3/graph/copheemap_edges.csv.gz; thesis/figures/make_figures.p` | 1,703,157 tumor co-phosphorylation edges | hard-coded in fig_3_1_schema from the replaced 19,480-node build; the figure was not regenerated |
| 652 | 53 | A local test asks whether the 55 ever-negative kinases are pushed down relative to the other 360, and it detects nothing, with p between 0.060 and 0.840 across six tests. | **55** | `thesis/analysis/out/negative_sampling_audit.csv` | n_ever_negative 54 among the scored kinases | 55 of the 420-kinase list were ever negatives, but only 54 of them are among the 415 scored kinases that this test compares |
| 653 | 53 | A local test asks whether the 55 ever-negative kinases are pushed down relative to the other 360, and it detects nothing, with p between 0.060 and 0.840 across six tests. | **360** | `thesis/analysis/out/negative_sampling_audit.csv` | n_never_negative 361 | the test compares 54 against 361; Section 5.7 itself uses 87.0% = 361 of 415 |
| 786 | 65 | On the healthy graph, 32,384 nodes and 3,757,943 edges, that matrix has 528 million nonzeros, about half of all entries, and the reference implementation stores it as a sparse matrix that needs a single array of 3.93 GiB and runs out of mem | **3,757,943** | `outputs_v3/r2v_mf/r2v_mf_audit.txt` | 32,384 nodes, 3,757,936 edges | 3,757,943 is the inference-all count; the Residual2Vec input graph, which this sentence describes, has 3,757,936 |
| 846 | 69 | Across the three seeds that network's median adjusted rank spans 40 ranks, 188 to 148, and six runs produced six different top-ranked kinases, each taking the top position in the large majority of its own trials. | **6** | `thesis/analysis/out/seed_averaged_top1.csv` | top-1 kinases: ULK1, YES1, WNK4, ULK1, WEE1, ZAP70 = 5 distinct | six runs is right, six different kinases is not: ULK1 tops both seed-42 runs |
| 976 | 77 | A rerun with uniform random negatives, six runs and 10.4 hours of compute, settles what that costs. | **10.4** | `thesis/analysis/out/random_negatives/logs/` | 6 LOO logs sum to 423.7 min = 7.06 h; all 9 logs sum to 594.8 min = 9.91 h | no log or output gives 10.4 h |
| 1009 | 78 | Table 5.4 \| seed control, node2vec \| Outcome: failed. Seed noise of 0.373 exceeds the context effect of 0.249; six runs give six different top kinases | **6** | `thesis/analysis/out/seed_averaged_top1.csv` | top-1 kinases: ULK1, YES1, WNK4, ULK1, WEE1, ZAP70 = 5 distinct | six runs is right, six different kinases is not: ULK1 tops both seed-42 runs |
| 1679 | 96 | Six runs produced six different most-predicted kinases, each dominating the large majority of trials. | **6** | `thesis/analysis/out/seed_averaged_top1.csv` | top-1 kinases: ULK1, YES1, WNK4, ULK1, WEE1, ZAP70 = 5 distinct | six runs is right, six different kinases is not: ULK1 tops both seed-42 runs |
| 1709 | 98 | Verified end to end on a shared-node graph built from the Experiment 1 workbook, the seed control flagged 423 of 432 kinases before the repair and 0 after, and on the Experiment 2 graphs it is zero for every model. | **432** | `outputs_prediction/rank_shift/rank_shift_summary_seedcontrol.txt:12` | kinases tested: 430; significant (Holm): 423 | the denominator in the file is 430. The 432 belongs to the repaired run (rank_shift_summary_seedcontrol_spectral.txt) |
| 2341 | 139 | The Experiment 2 cost is set by the two embeddings and two fits per run: the pair-only model trains on its three features in about 7 seconds per graph, against 90 seconds or more with embedding features. | **90** | `outputs_v3/logs/healthy_vs_cancer_20261105_020724.log; outputs_v4/logs` | embedding-feature fit 19.3 s; motif-augmented 49.1 to 96.5 s | the embedding-feature model fits in about 19 s |

## 3. Every claim with no source

| ID | Page | Type | Value | Claim | Why there is no source |
|---:|---:|---|---|---|---|
| 1 | iii | literature or external | 95% | Protein kinases control cell signaling by phosphorylating specific sites on their substrates, yet more than 95% of known human phosphosites have no assigned kinase, and curated databases concentrate on a small set of wel | literature: Deznabi et al. (2020) abstract, confirmed in CITATIONS.csv |
| 21 | 1 | literature or external | 500 | The human genome encodes roughly five hundred protein kinases, and the sites they act on number in the hundreds of thousands. | general literature statement, no citation attached in this sentence |
| 22 | 2 | literature or external | 95% | More than 95% of reported human phosphosites have no known kinase (Deznabi et al., 2020). | literature: quoted from Deznabi et al. (2020) abstract, confirmed in CITATIONS.csv |
| 23 | 2 | literature or external | 80% | Approximately 80% of annotated phosphosites are attributed to just 20% of kinases, and roughly one hundred and fifty human kinases have no known substrate at all (Maier et al., 2025; | literature: Maier et al. (2025); Needham et al. (2019) abstract says almost 90% to the top 20%, see CITATIONS.csv |
| 24 | 2 | literature or external | 20% | Approximately 80% of annotated phosphosites are attributed to just 20% of kinases, and roughly one hundred and fifty human kinases have no known substrate at all (Maier et al., 2025; | literature: Maier et al. (2025); Needham et al. (2019) abstract says almost 90% to the top 20%, see CITATIONS.csv |
| 25 | 2 | literature or external | 150 | Approximately 80% of annotated phosphosites are attributed to just 20% of kinases, and roughly one hundred and fifty human kinases have no known substrate at all (Maier et al., 2025; | literature: Maier et al. (2025); Needham et al. (2019) abstract says almost 90% to the top 20%, see CITATIONS.csv |
| 53 | 5 | unsourced | 0.0009 | The repair raises the per-dimension across-seed correlation from a median of 0.0009 to 1.0000 with all thirty-two dimensions reproducible, and the seed control is zero for every Experiment 2 model. | only in a code comment (embedding_strategy.py:156-158); no saved output |
| 54 | 5 | unsourced | 1.0000 | The repair raises the per-dimension across-seed correlation from a median of 0.0009 to 1.0000 with all thirty-two dimensions reproducible, and the seed control is zero for every Experiment 2 model. | only in a code comment (embedding_strategy.py:156-158); no saved output |
| 78 | 8 | literature or external | 500 | The set of human protein kinases, collectively the kinome, comprises roughly 500 enzymes. | general literature statement, no citation attached in this sentence |
| 79 | 9 | literature or external | 95% | (2020) state that "more than 95% of the reported human phosphosites have no known kinases". | literature: quoted from Deznabi et al. (2020) abstract, confirmed in CITATIONS.csv |
| 80 | 9 | literature or external | 150 | (2025) report that approximately 150 kinases have no known substrates at all, and that roughly 80% of annotated phosphosites are attributed to just 20% of kinases. | literature: Maier et al. (2025); Needham et al. (2019) abstract says almost 90% to the top 20%, see CITATIONS.csv |
| 81 | 9 | literature or external | 80% | (2025) report that approximately 150 kinases have no known substrates at all, and that roughly 80% of annotated phosphosites are attributed to just 20% of kinases. | literature: Maier et al. (2025); Needham et al. (2019) abstract says almost 90% to the top 20%, see CITATIONS.csv |
| 82 | 9 | literature or external | 20% | (2025) report that approximately 150 kinases have no known substrates at all, and that roughly 80% of annotated phosphosites are attributed to just 20% of kinases. | literature: Maier et al. (2025); Needham et al. (2019) abstract says almost 90% to the top 20%, see CITATIONS.csv |
| 90 | 16 | literature or external | 159 | Marzieh Ayati before this work began, from a published cohort of 159 patients. | literature: Gao et al. (2019) abstract, 159 patients. Conflicts with 165 inferred pairs in CoPheeMap, see AUDIT_SUMMARY |
| 221 | 26 | literature or external | 2019 | The file is the phosphatase to protein-substrate table of the 2019 release, version 201903. | external DEPOD release; the file name carries 201903 only |
| 222 | 26 | literature or external | 201903 | The file is the phosphatase to protein-substrate table of the 2019 release, version 201903. | external DEPOD release; the file name carries 201903 only |
| 231 | 27 | literature or external | 4,722 | The set count does not fix the release, since 4,762 matches no published total for that collection, the nearest being 4,722 at release 4.0. | external MSigDB release history; nothing in the repository records it |
| 232 | 27 | literature or external | 4.0 | The set count does not fix the release, since 4,762 matches no published total for that collection, the nearest being 4,722 at release 4.0. | external MSigDB release history; nothing in the repository records it |
| 469 | 39 | unsourced | 250 | An earlier count of 250 phosphatases, reported by a previous student, is not reproducible from this file. | attributed to a previous student; nothing in the repository records it |
| 499 | 41 | unsourced | 2e-11 | The block-wise correlation computation of Section 3.5.1 was verified against the pairwise implementation used before it, on the Experiment 1 workbook at the 80th percentile: it reproduces that implementation's correlatio | scripts/copheemap/verify_blockwise_corr.py only prints; no saved output |
| 528 | 46 | unsourced | 1.7e-08 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of the 33 computed eigenvalues were numerically zero at about 1.7e-08, and the shipped null dimensions regressed on the sq | not in any output. thesis/analysis/out/relational_only/spectral_spectrum.txt lists smallest eigenvalues between -2.8e-09 and 1.6e-08 |
| 534 | 46 | unsourced | 19,358 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 535 | 46 | unsourced | 29 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 536 | 46 | unsourced | 33 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Configuration: 33 vectors, drop 1 (original) | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 537 | 46 | unsourced | 1 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Configuration: 33 vectors, drop 1 (original) | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 538 | 46 | unsourced | 0.0009 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Median correlation: 0.0009 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 539 | 46 | unsourced | 2 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 2 of 32 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 540 | 46 | unsourced | 32 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 2 of 32 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 541 | 46 | unsourced | 19,358 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 542 | 46 | unsourced | 29 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 543 | 46 | unsourced | 33 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Configuration: C + 33 vectors, drop 1 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 544 | 46 | unsourced | 1 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Configuration: C + 33 vectors, drop 1 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 545 | 46 | unsourced | 1.0000 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Median correlation: 1.0000 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 546 | 46 | unsourced | 21 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 21 of 32 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 547 | 46 | unsourced | 32 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 21 of 32 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 548 | 46 | unsourced | 19,358 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 549 | 46 | unsourced | 29 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 550 | 46 | unsourced | 33 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Configuration: C + 33 vectors, drop all C (the repair) | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 551 | 46 | unsourced | 1.0000 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Median correlation: 1.0000 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 552 | 46 | unsourced | 32 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 32 of 32 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 553 | 46 | unsourced | 32 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 32 of 32 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not saved |
| 570 | 47 | unsourced | 0.0009 | With four the solver has almost no room and returns a different basis for each starting vector, which is the 0.0009. | only in a code comment (embedding_strategy.py:156); no saved output |
| 714 | 59 | unsourced | 150 | A 150-site run at a chunk size of 40, four chunks instead of one, reproduces the unchunked run bit for bit: | the chunking comparison left no saved output |
| 715 | 59 | unsourced | 40 | A 150-site run at a chunk size of 40, four chunks instead of one, reproduces the unchunked run bit for bit: | the chunking comparison left no saved output |
| 716 | 59 | unsourced | 64,800 | 64,800 rows each, scores exactly equal with a maximum absolute difference of zero, ranks equal on every row and the row order unchanged. | the chunking comparison left no saved output |
| 944 | 75 | unsourced | 1.7e-08 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected components of size two or more, so 13, 18 and 17 of the  | not in any output. thesis/analysis/out/relational_only/spectral_spectrum.txt lists smallest eigenvalues between -2.8e-09 and 1.6e-08 |
| 1702 | 98 | unsourced | 0.0009 | Requesting a buffer of eigenvectors above the null space raises the median across-seed per-dimension correlation from 0.0009 to 1.0000 but leaves only 21 of 32 dimensions reproducible; discarding one vector per component | only in a code comment (embedding_strategy.py:156-158); no saved output |
| 1703 | 98 | unsourced | 1.0000 | Requesting a buffer of eigenvectors above the null space raises the median across-seed per-dimension correlation from 0.0009 to 1.0000 but leaves only 21 of 32 dimensions reproducible; discarding one vector per component | only in a code comment (embedding_strategy.py:156-158); no saved output |
| 1704 | 98 | unsourced | 21 | Requesting a buffer of eigenvectors above the null space raises the median across-seed per-dimension correlation from 0.0009 to 1.0000 but leaves only 21 of 32 dimensions reproducible; discarding one vector per component | only in a code comment (embedding_strategy.py:157); no saved output |
| 1833 | 110 | unsourced | 0.0009 | A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32 dimensions reproducible, a seed control of zero on every Experime | only in a code comment (embedding_strategy.py:156-158); no saved output |
| 1834 | 110 | unsourced | 1.0000 | A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32 dimensions reproducible, a seed control of zero on every Experime | only in a code comment (embedding_strategy.py:156-158); no saved output |
| 1851 | 113 | unsourced | 62 | Measured runtimes put a spectral leave-one-out run at about 62 minutes, so the full set is under a day of compute. | only in a comment of thesis/analysis/run_overnight.ps1; no log of these runs exists |
| 2321 | 139 | unsourced | 62 | Table E.1 \| spectral leave-one-out, 6,909 trials \| Time: about 62 min per run | only in a comment of thesis/analysis/run_overnight.ps1; no log of these runs exists |
| 2323 | 139 | unsourced | 357 | Table E.1 \| node2vec leave-one-out, 6,909 trials \| Time: 357 to 378 min per run, 3.1 to 3.3 s per trial | only in a comment of thesis/analysis/run_overnight.ps1; no log of these runs exists |
| 2324 | 139 | unsourced | 378 | Table E.1 \| node2vec leave-one-out, 6,909 trials \| Time: 357 to 378 min per run, 3.1 to 3.3 s per trial | only in a comment of thesis/analysis/run_overnight.ps1; no log of these runs exists |
| 2325 | 139 | unsourced | 3.1 | Table E.1 \| node2vec leave-one-out, 6,909 trials \| Time: 357 to 378 min per run, 3.1 to 3.3 s per trial | only in a comment of thesis/analysis/run_overnight.ps1; no log of these runs exists |
| 2326 | 139 | unsourced | 3.3 | Table E.1 \| node2vec leave-one-out, 6,909 trials \| Time: 357 to 378 min per run, 3.1 to 3.3 s per trial | only in a comment of thesis/analysis/run_overnight.ps1; no log of these runs exists |
| 2328 | 139 | unsourced | 30 | Table E.1 \| Experiment 1 predict-all sweep, 12 combinations \| Time: about 30 min in total | no log of the sweep exists |

## 4. Old sections that changed beyond wording

110 sections of the old version were edited: 74 changed old content, 14 only added text, 10 are wording only, 12 formatting only. `CHANGES.md` section 5 quotes every changed number old -> new. What matters:

- **The Experiment 2 described in the old thesis is gone.** The old graphs (19,480 nodes, 14,930 sites, 18 + 18 samples, pooled 80th percentile, 1,396,759 shared edges) became 32,523 nodes, 165 + 165 samples, a per-sign 98th percentile and 2,126,905 shared edges. Sections 3.4, 3.5, 3.5.1, 3.7, 3.10 and 3.11.
- **The answer to the research question changed.** Old Table 5.2 and Section 7.1: no change survives the null, and the real shift is significantly smaller than the null (p = 6.5e-06). New Table 5.14 and Section 7.1: for a minority of kinases, 23 of 299. The old p value is gone.
- **The nominated candidate changed.** Old: SQSTM1 T269/S272, elevated by +3.1 to +4.0 under four estimators, with batch caveats. New: 23 kinases and CDKL5 at SQSTM1 S272, +1.58. The batch and F46-F48 analysis was removed, along with old Sections 5.15 to 5.17.
- **The differential-site deliverable changed.** 1,548 sites of 2,973 (659 shortlisted, batch-aware model) became 1,854 of 13,051 (Welch test). Section 5.20 and Appendix C.
- **A reproducibility claim was withdrawn.** Old Section 3.9.3 said two builds were byte-identical, with md5 sums. New Section 3.10.3 no longer claims this and offers a block-wise check whose output was not saved.
- **Test 2 and the old limitations were rewritten.** Old Section 6.4 limitations on the concatenated embedding, the empty protein sheet and the missing pairing were replaced by seven new ones.
- **Section 4.2.3 was split into three run-in parts**, with most of its text moved. Table 4.1's builds were relabeled from earlier/current to A/B and are now described as shared-node graphs built from the Experiment 1 workbook, and a new part reports that the solver returns only 7 of the 15 null vectors on the Experiment 2 graphs.
- **Literature support was re-aimed.** Section 6.3.1 became 6.4.1, moving from T269/S272 as a candidate pair to CDKL5 at S272.
- **Experiment 1 results did not change.** Sections 5.1 to 5.8 gained captions and cross-references, and Table 5.3 replaced a list, but no reported number was removed or altered.

## 5. Reads like a result, no analysis behind it

- **Table 4.1, build A, and its 0.0009.** No file holds it. The source is a comment at `src_prediction/embeddings/embedding_strategy.py:154-158`, and build A no longer exists. It is the headline number for the repair in Sections 1.5, 4.2.3, 6.1.1 and 7.1.1.
- **"Reproduces the unchunked run bit for bit" (Section 4.9.1).** The 150-site chunking comparison and its 64,800 rows left no output.
- **"Weights within 2e-11" (Section 3.10.3).** `scripts/copheemap/verify_blockwise_corr.py` prints to the screen and writes nothing.
- **Experiment 1 runtimes (Table E.1, Section 7.3.1).** 62 min and 357 to 378 min appear only in a comment in `run_overnight.ps1`. The 30-minute sweep has no record at all.
- **"About 1.7e-08" for the zero eigenvalues (Sections 4.2.3 and 5.6).** Not in any output. `spectral_spectrum.txt` shows values between -2.8e-09 and 1.6e-08.
- **"Most of them are metabolic kinases or proteins without a protein kinase domain" (Section 5.22, about the 56 kinases without a motif matrix).** No analysis classifies them. By the thesis's own catalytic flag 30 of the 56 are catalytic and 26 are not, and the list includes ARAF and CASK.
- **The 99.3% figure.** It comes from a smoke test on 500 of the 13,051 sites of the cancer graph. Section 4.4.2 says so; the abstract, Sections 1.5, 5.11, 6.3 and 7.2 state it without the 500-site scope.
- **"The workbook is a subset of Gao et al." (Sections 2.6, 3.3.1, 6.5).** Stated as fact. `thesis/references.md:187` records it as the advisor's word, and the old Chapter III said the provenance was unresolved.
- **"An earlier count of 250 phosphatases" (Section 3.8).** Attributed to a previous student with no record.

## 6. Other problems found

- **165 pairs against 159 patients.** Sections 3.3.1 and 2.6 give the Gao cohort as 159 patients. Section 3.3.2 says CoPheeMap distributes that cohort and that its columns read as one patient per pair, giving 165. Section 6.5 says both experiments draw on this cohort. Either the pairing inference or the attribution needs qualifying.
- **Section 3.8 "names 115 distinct phosphatases".** The corrected file has 114. The 115th is ERBB2, which appears only through the reversed row of the supplementary file that the same section says was corrected. The number is reproducible, but it counts a row the thesis calls an error.
- **Table 3.4 RNA rows.** The table gives 17,733. The Normal file has 17,734 rows and the Tumor file 17,733.
- **Table 5.12 against Table 5.8.** The embedding-feature model's healthy-versus-cancer shift is 15 in one and 12 in the other. Both are right, one unpaired and one paired, but the thesis does not say so.
- **Printed page 137** (PDF 161) is empty apart from its number.
- **Stale generator code.** `make_figures.py` still holds the functions for the replaced figures. Its Figure 4.2 function reads `outputs/rebuild_union_edges.csv.gz`, an untracked file from the replaced build, so that figure cannot be regenerated from tracked inputs.

## 7. Figures

Every embedded image in `thesis.docx` is byte-identical to the file named below. Checks read saved files only.

| Figure | Script | Data | Result of the check |
|---|---|---|---|
| 3.1 | `thesis/figures/make_figures.py, fig_3_1_schema` | `none, hard-coded text` | **FAILS.** The image prints 1,396,759 / 1,674,351 / 1,832,766, the counts of the replaced 19,480-node build. Current: 2,126,905 / 1,703,156 / 1,703,157. Dated 2026-11-04, never regenerated. Table G.1 says it is drawn from Table 3.7; it is not |
| 3.2 | `scripts/copheemap/cophos_distribution_v3.py, copied by make_figures_exp2.py` | `outputs_v3/figures/cophos_distribution_bins.csv; CoPheeMap filtered tables` | PNG identical to outputs_v3/figures/cophos_distribution.png: True |
| 3.3 | `thesis/analysis/copheemap_audit.py` | `outputs_v3/graph/copheemap_{nodes,edges}.csv.gz` | csv: giant base relations only 32,023, cancer graph 32,348, healthy graph 32,348; equal to copheemap_audit.txt |
| 4.1 | `make_figures.py, fig_4_1_pipeline` | `none, a diagram` | no data; drawn 2026-11-04, before the pair-only model. Check by eye that it still describes the pipeline |
| 4.2 | `make_figures.py, fig_4_3_seedcorr (writes fig_4_2_seedcorr)` | `outputs/rebuild_union_edges.csv.gz, untracked replaced build, via thesis/figures/fig_4_2_seedcorr.csv` | plots build B only, 2 of the 5 rows of Table 4.1, though the caption says the configurations of Table 4.1. Build A cannot be plotted: nothing was saved |
| 4.3 | `thesis/figures/make_figures_exp2.py, fig_4_3_spectrum` | `outputs_v4/smoke/smoke_stats.json` | csv equals smoke_stats.json eigenvalues: True |
| 5.1 | `make_figures.py, fig_5_1_null_vs_real` | `outputs_prediction/liver_multi_kinase_spectral/results.csv.gz; thesis/analysis/out/null/null_spectral_seed1_results.csv.gz` | recomputed identical fraction 0.9575, csv 0.9575, n 6,894 |
| 5.2 | `make_figures.py, fig_5_2_rank_sd` | `thesis/analysis/out/relational_only/degree_rank_{network}_{embedding}.csv` | 6 of 6 rows recomputed exactly |
| 5.3 | `make_figures.py, fig_5_3_popularity` | `thesis/analysis/out/popularity_baseline_trials.csv.gz; outputs_prediction/*/results.csv.gz` | baseline median 26.0 vs csv 26.0; Hit@20 0.4447 vs 0.4447. It plots the pre-parity baseline (26.0), not the 25.0 quoted in the text |
| 5.4 | `make_figures.py, fig_5_4_degree_rank` | `thesis/analysis/out/relational_only/degree_rank_{network}_{embedding}.csv` | 6 of 6 Spearman values recomputed |
| 5.5 | `make_figures_exp2.py, fig_5_5_pct_improved` | `outputs_v3/paired/paired_kinases.csv; outputs_v5/kinase_report.csv` | pair-only series equals kinase_report: True; n 897 |
| 5.6 | `make_figures_exp2.py, fig_5_6_margins` | `outputs_v5/kinase_report.csv` | null_max equals kinase_report: True; candidates 23 |
| 5.7 | `scripts/copheemap/activity_figure_v3.py, copied by make_figures_exp2.py` | `outputs_v3/kinase_report.csv (act_v1_z, act_v2_z)` | PNG identical to outputs_v3/figures/activity_v1_v2.png: True. Appendix G lists the PNG; the data behind it is the v3 report |

## 8. Citations

31 references. **31 resolve.** Claim check at title and abstract level: CONSISTENT 25, PARTLY VERIFIED 3, CONFLICT TO RESOLVE 2, NOT VERIFIED 1. Full table in `CITATIONS.csv`.

- **Gao, Q., Zhu, H., Dong, L., Shi, W., Chen, R. (2019), CONFLICT TO RESOLVE.** HBV-related HCC, paired tissue from 159 patients (abstract). The thesis attributes CoPheeMap to this cohort and reads its 165 column pairs as 165 patients. 165 pairs cannot be 159 patients as stated. The Zenodo record does name this study (PMID 31585088). The attribution of the 18-sample workbook rests on the advisor's word (thesis/references.md:187); nothing in the data confirms it.
- **Linares, J. F., Amanchy, R., Greis, K., Diaz- (2011), PARTLY VERIFIED.** The abstract confirms CDK1 phosphorylates p62 at T269 and S272. The further claim that the pair accounts for most of p62's CDK1 phosphorylation in mitosis is not in the abstract.
- **Linares, J. F., Duran, A., Reina-Campos, M.,  (2015), PARTLY VERIFIED.** The abstract places p38delta in a MEK3/6 cascade that phosphorylates p62 and links it to mTORC1. The part of the abstract retrieved does not name T269/S272 or say direct; the thesis says both. Needs the full text.
- **Maier, B. D., Petursson, B., Lussana, A., & P (2025), NOT VERIFIED.** The title fits. The abstract says more than 90% of phosphosites lack a known kinase and about 30% of kinases have no known target. The figures attributed to it, about 150 kinases and 80% of sites on 20% of kinases, are not in the abstract. Needs the full text.
- **Needham, E. J., Parker, B. L., Burykin, T., J (2019), CONFLICT TO RESOLVE.** Cited with Maier for roughly 80% of sites on 20% of kinases. This paper's abstract says almost 90% of sites are assigned to the top 20% of kinases.
- **Shi, Z. (2024), PARTLY VERIFIED.** The Zenodo record exists, its md5 equals the local archive, and it says the data come from the Gao et al. study (PMID 31585088) processed by CPTAC pipelines (PMID 37582339). The record is titled HCC multiomics data and never says CoPheeMap, so the thesis has no citation for what CoPheeMap is (open TODO in DECISIONS_LOG.md).

Metadata differences: Hornbeck 2012: registry year 2011, entry 2012; Milacic 2024: registry year 2023, entry 2024; Minguez 2015: registry year 2014, entry 2015; Szklarczyk 2023: registry year 2022, entry 2023; UniProt Consortium. (2025). UniProt: The Universal Protein Knowledgebase in 2025. *Nucleic Acids Research 2025: registry year 2024, entry 2025. Year differences are online-first dates and are not errors.
In-text citations with no reference entry: none found.

## Files

- `CHANGES.md`: commits, word counts, page breakdown, every edited section, every new section.
- `CLAIMS.csv`: one row per numeric claim.
- `CITATIONS.csv`: one row per reference.
