# Recheck after Tier 2: before and after

| Status | Before | After |
|---|---:|---:|
| MATCH | 2507 | 2521 |
| MISMATCH | 3 | 0 |
| NO SOURCE | 56 | 45 |
| Total | 2566 | 2566 |

25 rows left the ledger because their sentence changed, 25 entered with the new wording, and 6 kept their sentence and changed status. All other rows are unchanged.

## Rows removed (old wording)

| ID | Page | Status | Value | Sentence |
|---:|---:|---|---|---|
| 323 | 32 | MISMATCH | 1,396,759 | Figure 3.1, text inside the image: Shared by both graphs: 1,396,759 edges. Healthy adds 1,674,351, cancer adds 1,832,766. (Shared by both graphs) |
| 324 | 32 | MISMATCH | 1,674,351 | Figure 3.1, text inside the image: Shared by both graphs: 1,396,759 edges. Healthy adds 1,674,351, cancer adds 1,832,766. (Healthy adds) |
| 325 | 32 | MISMATCH | 1,832,766 | Figure 3.1, text inside the image: Shared by both graphs: 1,396,759 edges. Healthy adds 1,674,351, cancer adds 1,832,766. (cancer adds) |
| 522 | 46 | MATCH | 34 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of the 33 computed eigenvalues were numerically zero at about 1.7e-08, and the shipped null  |
| 523 | 46 | MATCH | 116 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of the 33 computed eigenvalues were numerically zero at about 1.7e-08, and the shipped null  |
| 524 | 46 | MATCH | 122 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of the 33 computed eigenvalues were numerically zero at about 1.7e-08, and the shipped null  |
| 525 | 46 | MATCH | 13 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of the 33 computed eigenvalues were numerically zero at about 1.7e-08, and the shipped null  |
| 526 | 46 | MATCH | 18 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of the 33 computed eigenvalues were numerically zero at about 1.7e-08, and the shipped null  |
| 527 | 46 | MATCH | 33 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of the 33 computed eigenvalues were numerically zero at about 1.7e-08, and the shipped null  |
| 528 | 46 | NO SOURCE | 1.7e-08 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of the 33 computed eigenvalues were numerically zero at about 1.7e-08, and the shipped null  |
| 529 | 46 | MATCH | 1.0000 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of the 33 computed eigenvalues were numerically zero at about 1.7e-08, and the shipped null  |
| 530 | 46 | MATCH | 0.0011 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of the 33 computed eigenvalues were numerically zero at about 1.7e-08, and the shipped null  |
| 714 | 59 | NO SOURCE | 150 | A 150-site run at a chunk size of 40, four chunks instead of one, reproduces the unchunked run bit for bit: |
| 715 | 59 | NO SOURCE | 40 | A 150-site run at a chunk size of 40, four chunks instead of one, reproduces the unchunked run bit for bit: |
| 716 | 59 | NO SOURCE | 64,800 | 64,800 rows each, scores exactly equal with a maximum absolute difference of zero, ranks equal on every row and the row order unchanged. |
| 936 | 76 | MATCH | 33 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected components of size two or  |
| 937 | 76 | MATCH | 34 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected components of size two or  |
| 938 | 76 | MATCH | 116 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected components of size two or  |
| 939 | 76 | MATCH | 122 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected components of size two or  |
| 940 | 76 | MATCH | 13 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected components of size two or  |
| 941 | 76 | MATCH | 18 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected components of size two or  |
| 942 | 76 | MATCH | 17 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected components of size two or  |
| 943 | 76 | MATCH | 33 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected components of size two or  |
| 944 | 76 | NO SOURCE | 1.7e-08 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected components of size two or  |
| 2328 | 139 | NO SOURCE | 30 | Table E.1 \| Experiment 1 predict-all sweep, 12 combinations \| Time: about 30 min in total |

## Rows added (new wording)

| ID | Page | Status | Value | Sentence | Source | Value in source |
|---:|---:|---|---|---|---|---|
| 2614 | 32 | MATCH | 2,126,905 | Figure 3.1, text inside the image: Shared by both graphs: 2,126,905 edges. Healthy adds 1,703,156, cancer adds 1,703,157. (Shared by both graphs) | `outputs_v3/graph/copheemap_edges.csv.gz` | 2,126,905 |
| 2615 | 32 | MATCH | 1,703,156 | Figure 3.1, text inside the image: Shared by both graphs: 2,126,905 edges. Healthy adds 1,703,156, cancer adds 1,703,157. (Healthy adds) | `outputs_v3/graph/copheemap_edges.csv.gz` | 1,703,156 |
| 2616 | 32 | MATCH | 1,703,157 | Figure 3.1, text inside the image: Shared by both graphs: 2,126,905 edges. Healthy adds 1,703,156, cancer adds 1,703,157. (cancer adds) | `outputs_v3/graph/copheemap_edges.csv.gz` | 1,703,157 |
| 2617 | 46 | MATCH | 34 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of 72 computed eigenvalues were numerically zero, below 1e-6, and the sh | `thesis/analysis/out/graph_protein_audit.txt; thesis/analysis` | generic 34 components; 13 zero eigenvalues |
| 2618 | 46 | MATCH | 116 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of 72 computed eigenvalues were numerically zero, below 1e-6, and the sh | `thesis/analysis/out/graph_protein_audit.txt` | generic 34, ctrl 116, fc 122 components |
| 2619 | 46 | MATCH | 122 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of 72 computed eigenvalues were numerically zero, below 1e-6, and the sh | `thesis/analysis/out/graph_protein_audit.txt` | generic 34, ctrl 116, fc 122 components |
| 2620 | 46 | MATCH | 13 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of 72 computed eigenvalues were numerically zero, below 1e-6, and the sh | `thesis/analysis/out/relational_only/spectral_fix.txt:11` | zero eigenvalues 13 of 72 computed; first non-zero 3.531e-02 |
| 2621 | 46 | MATCH | 18 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of 72 computed eigenvalues were numerically zero, below 1e-6, and the sh | `thesis/analysis/out/relational_only/spectral_fix.txt:19` | zero eigenvalues 18 of 72 computed; first non-zero 3.651e-03 |
| 2622 | 46 | MATCH | 72 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of 72 computed eigenvalues were numerically zero, below 1e-6, and the sh | `thesis/analysis/out/relational_only/spectral_fix.txt:11` | zero eigenvalues 13 of 72 computed; first non-zero 3.531e-02 |
| 2623 | 46 | MATCH | 1e-6 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of 72 computed eigenvalues were numerically zero, below 1e-6, and the sh | `outputs_v4/smoke/smoke_report.txt:5` | v3 spectrum: 15 components, so the repair drops the 15 smallest of the returned  |
| 2624 | 46 | MATCH | 1.0000 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of 72 computed eigenvalues were numerically zero, below 1e-6, and the sh | `thesis/analysis/out/relational_only/spectral_nullspace.txt` | null dims R^2 median 1.0000 |
| 2625 | 46 | MATCH | 0.0011 | On the Experiment 1 networks, which have 34, 116 and 122 components of size two or more, 13 to 18 of 72 computed eigenvalues were numerically zero, below 1e-6, and the sh | `thesis/analysis/out/relational_only/degree_rank.txt:12` | generic node2vec -0.3206 0.1070 -0.0285 0.0003 10.20 |
| 2626 | 59 | MATCH | 150 | A 150-site run of the pair-only model at a chunk size of 40, four chunks instead of one, reproduces the unchunked run bit for bit in both graphs: | `thesis/analysis/out/chunk_check/chunk_check.txt` | 150 sites; chunk 40; rows 44,850 in each graph; IDENTICAL |
| 2627 | 59 | MATCH | 40 | A 150-site run of the pair-only model at a chunk size of 40, four chunks instead of one, reproduces the unchunked run bit for bit in both graphs: | `thesis/analysis/out/chunk_check/chunk_check.txt` | 150 sites; chunk 40; rows 44,850 in each graph; IDENTICAL |
| 2628 | 59 | MATCH | 44,850 | 44,850 rows each, scores exactly equal with a maximum absolute difference of zero, ranks equal on every row and the row order unchanged. | `thesis/analysis/out/chunk_check/chunk_check.txt` | rows 44,850 and 44,850 |
| 2629 | 76 | MATCH | 33 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected compon | `thesis/analysis/out/relational_only/spectral_fix.txt:4` | Shipped: eigsh(k=33), drop 1, keep 32. Correct for a connected graph. |
| 2630 | 76 | MATCH | 34 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected compon | `thesis/analysis/out/graph_protein_audit.txt; thesis/analysis` | generic 34 components; 13 zero eigenvalues |
| 2631 | 76 | MATCH | 116 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected compon | `thesis/analysis/out/graph_protein_audit.txt:66` | liver, base plus ctrl 17,731 nodes 116 components largest 17,473 |
| 2632 | 76 | MATCH | 122 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected compon | `thesis/analysis/out/graph_protein_audit.txt:67` | liver, base plus fc 17,731 nodes 122 components largest 17,463 |
| 2633 | 76 | MATCH | 72 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected compon | `thesis/analysis/out/relational_only/spectral_fix.txt:11` | zero eigenvalues 13 of 72 computed; first non-zero 3.531e-02 |
| 2634 | 76 | MATCH | 13 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected compon | `thesis/analysis/out/relational_only/spectral_fix.txt:11` | zero eigenvalues 13 of 72 computed; first non-zero 3.531e-02 |
| 2635 | 76 | MATCH | 18 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected compon | `thesis/analysis/out/relational_only/spectral_fix.txt:19` | zero eigenvalues 18 of 72 computed; first non-zero 3.651e-03 |
| 2636 | 76 | MATCH | 17 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected compon | `thesis/analysis/out/relational_only/spectral_fix.txt:27` | zero eigenvalues 17 of 72 computed; first non-zero 3.678e-03 |
| 2637 | 76 | MATCH | 1e-6 | The implementation requested 33 eigenvectors and discarded one, which is correct only for a connected graph, and the embedding graphs had 34, 116 and 122 connected compon | `outputs_v4/smoke/smoke_report.txt:5` | v3 spectrum: 15 components, so the repair drops the 15 smallest of the returned  |
| 2638 | 139 | NO SOURCE | 30 | Table E.1 \| Experiment 1 predict-all sweep, 12 combinations \| Time: roughly 30 min in total, approximate, from a development run | `` |  |

## Same sentence, new status

| ID | Page | Value | Before | After | Sentence |
|---:|---:|---|---|---|---|
| 1851 | 114 | 62 | NO SOURCE | MATCH | Measured runtimes put a spectral leave-one-out run at about 62 minutes, so the full set is under a day of compute. |
| 2321 | 139 | 62 | NO SOURCE | MATCH | Table E.1 \| spectral leave-one-out, 6,909 trials \| Time: about 62 min per run |
| 2323 | 139 | 357 | NO SOURCE | MATCH | Table E.1 \| node2vec leave-one-out, 6,909 trials \| Time: 357 to 378 min per run, 3.1 to 3.3 s per trial |
| 2324 | 139 | 378 | NO SOURCE | MATCH | Table E.1 \| node2vec leave-one-out, 6,909 trials \| Time: 357 to 378 min per run, 3.1 to 3.3 s per trial |
| 2325 | 139 | 3.1 | NO SOURCE | MATCH | Table E.1 \| node2vec leave-one-out, 6,909 trials \| Time: 357 to 378 min per run, 3.1 to 3.3 s per trial |
| 2326 | 139 | 3.3 | NO SOURCE | MATCH | Table E.1 \| node2vec leave-one-out, 6,909 trials \| Time: 357 to 378 min per run, 3.1 to 3.3 s per trial |

## Remaining MISMATCH

| ID | Page | Value | Sentence | Value in source |
|---:|---:|---|---|---|

## Remaining NO SOURCE

| ID | Page | Type | Value | Sentence | Why |
|---:|---:|---|---|---|---|
| 1 | iii | literature or external | 95% | Protein kinases control cell signaling by phosphorylating specific sites on their substrates, yet more than 95% of known human phosphosites have no as | literature: Deznabi et al. (2020) abstract, confirmed in CITATIONS.csv |
| 21 | 1 | literature or external | 500 | The human genome encodes roughly five hundred protein kinases, and the sites they act on number in the hundreds of thousands. | general literature statement, no citation attached in this sentence |
| 22 | 2 | literature or external | 95% | More than 95% of reported human phosphosites have no known kinase (Deznabi et al., 2020). | literature: quoted from Deznabi et al. (2020) abstract, confirmed in CITATIONS.csv |
| 2543 | 2 | literature or external | 150 | Almost 90% of the phosphosites with an assigned kinase are assigned to the top 20% of kinases (Needham et al., 2019), and roughly one hundred and fift | literature: attributed to Maier et al. (2025); not in its abstract, TODO left in the source |
| 53 | 5 | unsourced | 0.0009 | The repair raises the per-dimension across-seed correlation from a median of 0.0009 to 1.0000 with all thirty-two dimensions reproducible, and the see | only in a code comment (embedding_strategy.py:156-158); no saved output |
| 54 | 5 | unsourced | 1.0000 | The repair raises the per-dimension across-seed correlation from a median of 0.0009 to 1.0000 with all thirty-two dimensions reproducible, and the see | only in a code comment (embedding_strategy.py:156-158); no saved output |
| 78 | 8 | literature or external | 500 | The set of human protein kinases, collectively the kinome, comprises roughly 500 enzymes. | general literature statement, no citation attached in this sentence |
| 79 | 9 | literature or external | 95% | (2020) state that "more than 95% of the reported human phosphosites have no known kinases". | literature: quoted from Deznabi et al. (2020) abstract, confirmed in CITATIONS.csv |
| 80 | 9 | literature or external | 150 | (2025) report that approximately 150 kinases have no known substrates at all, and that roughly 80% of annotated phosphosites are attributed to just 20 | literature: Maier et al. (2025); Needham et al. (2019) abstract says almost 90% to the top 20%, see CITATIONS.csv |
| 81 | 9 | literature or external | 80% | (2025) report that approximately 150 kinases have no known substrates at all, and that roughly 80% of annotated phosphosites are attributed to just 20 | literature: Maier et al. (2025); Needham et al. (2019) abstract says almost 90% to the top 20%, see CITATIONS.csv |
| 82 | 9 | literature or external | 20% | (2025) report that approximately 150 kinases have no known substrates at all, and that roughly 80% of annotated phosphosites are attributed to just 20 | literature: Maier et al. (2025); Needham et al. (2019) abstract says almost 90% to the top 20%, see CITATIONS.csv |
| 90 | 16 | literature or external | 159 | Marzieh Ayati before this work began, from a published cohort of 159 patients. | literature: Gao et al. (2019) abstract, 159 patients. Conflicts with 165 inferred pairs in CoPheeMap, see AUDIT_SUMMARY |
| 221 | 26 | literature or external | 2019 | The file is the phosphatase to protein-substrate table of the 2019 release, version 201903. | external DEPOD release; the file name carries 201903 only |
| 222 | 26 | literature or external | 201903 | The file is the phosphatase to protein-substrate table of the 2019 release, version 201903. | external DEPOD release; the file name carries 201903 only |
| 231 | 27 | literature or external | 4,722 | The set count does not fix the release, since 4,762 matches no published total for that collection, the nearest being 4,722 at release 4.0. | external MSigDB release history; nothing in the repository records it |
| 232 | 27 | literature or external | 4.0 | The set count does not fix the release, since 4,762 matches no published total for that collection, the nearest being 4,722 at release 4.0. | external MSigDB release history; nothing in the repository records it |
| 469 | 39 | unsourced | 250 | An earlier count of 250 phosphatases, reported by a previous student, is not reproducible from this file. | attributed to a previous student; nothing in the repository records it |
| 499 | 41 | unsourced | 2e-11 | The block-wise correlation computation of Section 3.5.1 was verified against the pairwise implementation used before it, on the Experiment 1 workbook  | scripts/copheemap/verify_blockwise_corr.py only prints; no saved output |
| 534 | 46 | unsourced | 19,358 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 535 | 46 | unsourced | 29 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 536 | 46 | unsourced | 33 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Configuration: 33 vectors, drop 1 (original) | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 537 | 46 | unsourced | 1 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Configuration: 33 vectors, drop 1 (original) | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 538 | 46 | unsourced | 0.0009 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Median correlation: 0.0009 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 539 | 46 | unsourced | 2 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 2 of 32 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 540 | 46 | unsourced | 32 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 2 of 32 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 541 | 46 | unsourced | 19,358 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 542 | 46 | unsourced | 29 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 543 | 46 | unsourced | 33 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Configuration: C + 33 vectors, drop 1 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 544 | 46 | unsourced | 1 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Configuration: C + 33 vectors, drop 1 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 545 | 46 | unsourced | 1.0000 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Median correlation: 1.0000 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 546 | 46 | unsourced | 21 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 21 of 32 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 547 | 46 | unsourced | 32 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 21 of 32 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 548 | 46 | unsourced | 19,358 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 549 | 46 | unsourced | 29 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 550 | 46 | unsourced | 33 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Configuration: C + 33 vectors, drop all C (the repair) | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 551 | 46 | unsourced | 1.0000 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Median correlation: 1.0000 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 552 | 46 | unsourced | 32 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 32 of 32 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 553 | 46 | unsourced | 32 | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 32 of 32 | only in a code comment (src_prediction/embeddings/embedding_strategy.py:154-158); build A and its measurement were not s |
| 570 | 47 | unsourced | 0.0009 | With four the solver has almost no room and returns a different basis for each starting vector, which is the 0.0009. | only in a code comment (embedding_strategy.py:156); no saved output |
| 1702 | 99 | unsourced | 0.0009 | Requesting a buffer of eigenvectors above the null space raises the median across-seed per-dimension correlation from 0.0009 to 1.0000 but leaves only | only in a code comment (embedding_strategy.py:156-158); no saved output |
| 1703 | 99 | unsourced | 1.0000 | Requesting a buffer of eigenvectors above the null space raises the median across-seed per-dimension correlation from 0.0009 to 1.0000 but leaves only | only in a code comment (embedding_strategy.py:156-158); no saved output |
| 1704 | 99 | unsourced | 21 | Requesting a buffer of eigenvectors above the null space raises the median across-seed per-dimension correlation from 0.0009 to 1.0000 but leaves only | only in a code comment (embedding_strategy.py:157); no saved output |
| 1833 | 111 | unsourced | 0.0009 | A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 o | only in a code comment (embedding_strategy.py:156-158); no saved output |
| 1834 | 111 | unsourced | 1.0000 | A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 o | only in a code comment (embedding_strategy.py:156-158); no saved output |
| 2638 | 139 | unsourced | 30 | Table E.1 \| Experiment 1 predict-all sweep, 12 combinations \| Time: roughly 30 min in total, approximate, from a development run | stated as approximate from a development run; no log of the sweep exists |
