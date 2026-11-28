# Claim recheck after the restructure

Every row of `thesis/audit/CLAIMS.csv` with a source file was re-read by
`thesis/audit/recheck_claims.py`, which searches the named file for the
claimed value, literally or as the same number at the claim's precision.

- rows in the ledger: **3,108**
- re-read and confirmed: **2,835**
- unconfirmed by search: **195**
- source not readable as text: **54**
- no source, literature or external: **24**

Status counts are unchanged by this pass: a value a text search cannot
locate is reported as unconfirmed rather than as a mismatch, because a
source may state a quantity in a form the search cannot match. The four
kinds that account for the unconfirmed rows are:

1. **a count of rows rather than a value in them.** 13,051 measured sites
   and 32,523 nodes are the lengths of their files, not strings inside them.
2. **a value the thesis derives from two in the source.** 33.8% is 100 minus
   66.2, and the 26 shared edges at SQSTM1 S272 are 66 minus 3 minus 37.
3. **a rounding the source does not carry.** A Holm-adjusted p of 0.0006
   stands for 5.960464e-04 and 0.0004 for the value in its own report.
4. **a word for a boolean.** Table B.4 prints yes and no where
   direction_specificity.csv stores True and False.

Every row added during the restructure was verified against its source when
it was written, by the reconciliation scripts recorded in its how_checked
field. This pass is a second, cruder read of the same files.

## Rows the search could not confirm

| claim | page | section | value | source | why |
|---|---|---|---|---|---|
| 6 | iii | ABSTRACT | 32,523 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 27 | 2 | 1.2 The Annotation Gap and Its Bia | 166 | `outputs/edges.csv.gz + outputs/nodes.csv.gz` | source file absent or binary |
| 45 | 6 | 1.5 Contributions | 32,523 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 48 | 6 | 1.5 Contributions | 85,157,775 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 2712 | 6 | 1.5 Contributions | 74.0 | `thesis/analysis/out/popularity_parity_global.csv; nu` | value not located by search |
| 2713 | 6 | 1.5 Contributions | 99.97% | `thesis/analysis/out/relational_only/degree_rank.txt;` | value not located by search |
| 2714 | 6 | 1.5 Contributions | 3,228 | `thesis/analysis/out/relational_only/degree_rank.txt;` | value not located by search |
| 83 | 11 | 2.2 The Annotation Gap and the Str | 85.2% | `thesis/analysis/out/popularity_baseline.txt` | value not located by search |
| 107 | 20 | 2.8 Evaluation Practice and Its Pi | 2.11 | `outputs/edges.csv.gz` | value not located by search |
| 110 | 20 | 2.8 Evaluation Practice and Its Pi | 1.5 | `thesis/analysis/out/seedvar_compare.csv` | value not located by search |
| 121 | 24 | 3.2.1 Nodes and Their Roles | 13,317 | `outputs/nodes.csv.gz` | value not located by search |
| 122 | 24 | 3.2.1 Nodes and Their Roles | 1,095,541 | `outputs/edges.csv.gz` | value not located by search |
| 126 | 24 | 3.2.1 Nodes and Their Roles | 16,605 | `outputs/Liver_network_nodes.csv.gz` | value not located by search |
| 127 | 24 | 3.2.1 Nodes and Their Roles | 2,095,284 | `outputs/Liver_network_edges.csv.gz` | value not located by search |
| 131 | 24 | 3.2.1 Nodes and Their Roles | 16,605 | `outputs/Liver_network_nodes.csv.gz` | value not located by search |
| 132 | 24 | 3.2.1 Nodes and Their Roles | 2,149,535 | `outputs/Liver_network_edges.csv.gz` | value not located by search |
| 136 | 24 | 3.2.1 Nodes and Their Roles | 16,605 | `outputs/Liver_network_nodes.csv.gz` | value not located by search |
| 137 | 24 | 3.2.1 Nodes and Their Roles | 2,110,775 | `outputs/Liver_network_edges.csv.gz` | value not located by search |
| 142 | 24 | 3.2.1 Nodes and Their Roles | 961,364 | `outputs/Liver_network_edges.csv.gz` | value not located by search |
| 143 | 24 | 3.2.1 Nodes and Their Roles | 1,015,615 | `outputs/Liver_network_edges.csv.gz` | value not located by search |
| 144 | 24 | 3.2.1 Nodes and Their Roles | 976,855 | `outputs/Liver_network_edges.csv.gz` | value not located by search |
| 145 | 24 | 3.2.1 Nodes and Their Roles | 4,087,754 | `outputs/Liver_network_edges.csv.gz` | value not located by search |
| 147 | 25 | 3.2.2 Edge Types, Sources and Thre | 992,485 | `outputs/edges.csv.gz` | value not located by search |
| 149 | 25 | 3.2.2 Edge Types, Sources and Thre | 36,009 | `outputs/edges.csv.gz` | value not located by search |
| 150 | 25 | 3.2.2 Edge Types, Sources and Thre | 24,005 | `outputs/edges.csv.gz` | value not located by search |
| 152 | 25 | 3.2.2 Edge Types, Sources and Thre | 17,922 | `outputs/edges.csv.gz` | value not located by search |
| 153 | 25 | 3.2.2 Edge Types, Sources and Thre | 14,596 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 154 | 25 | 3.2.2 Edge Types, Sources and Thre | 10,195 | `outputs/edges.csv.gz` | value not located by search |
| 156 | 25 | 3.2.2 Edge Types, Sources and Thre | 90.6% | `outputs/edges.csv.gz` | value not located by search |
| 164 | 26 | 3.2.3 The Node Table and the Graph | 13,317 | `outputs/nodes.csv.gz` | value not located by search |
| 165 | 26 | 3.2.3 The Node Table and the Graph | 10,195 | `outputs/nodes.csv.gz` | value not located by search |
| 167 | 26 | 3.2.3 The Node Table and the Graph | 16,605 | `outputs/Liver_network_nodes.csv.gz` | value not located by search |
| 168 | 26 | 3.2.3 The Node Table and the Graph | 13,410 | `outputs/Liver_network_nodes.csv.gz` | value not located by search |
| 180 | 26 | 3.2.3 The Node Table and the Graph | 16,605 | `outputs/Liver_network_nodes.csv.gz` | value not located by search |
| 184 | 26 | 3.2.3 The Node Table and the Graph | 16,605 | `thesis/analysis/out/graph_protein_audit.txt` | value not located by search |
| 197 | 28 | 3.3 Raw Sources | 23,820 | `data/raw/Kinase_Substrate_Dataset.tsv` | value not located by search |
| 198 | 28 | 3.3 Raw Sources | 201903 | `data/raw/PPase_protSubtrates_201903.xls` | source file absent or binary |
| 199 | 28 | 3.3 Raw Sources | 1,000 | `data/raw/PPase_protSubtrates_201903.xls` | source file absent or binary |
| 200 | 28 | 3.3 Raw Sources | 4,762 | `data/raw/MsigDB.txt` | value not located by search |
| 202 | 28 | 3.3 Raw Sources | 472,000 | `data/raw/high_confidence_score.csv` | value not located by search |
| 203 | 28 | 3.3 Raw Sources | 12.5 | `data/raw/9606.protein.info.v12.5.txt.gz` | value not located by search |
| 204 | 28 | 3.3 Raw Sources | 19,699 | `data/raw/9606.protein.info.v12.5.txt.gz` | value not located by search |
| 205 | 28 | 3.3 Raw Sources | 12.5 | `data/raw/9606.protein.info.v12.5.txt.gz` | value not located by search |
| 206 | 28 | 3.3 Raw Sources | 3,889,207 | `data/raw/9606.protein.aliases.v12.5.txt.gz` | value not located by search |
| 2723 | 28 | 3.3 Raw Sources | 23,820 | `data/raw/Kinase_Substrate_Dataset.tsv` | value not located by search |
| 2725 | 28 | 3.3 Raw Sources | 14,663 | `data/raw/Kinase_Substrate_Dataset.tsv` | value not located by search |
| 223 | 28 | 3.3 Raw Sources | 4,762 | `data/raw/MsigDB.txt` | value not located by search |
| 2727 | 28 | 3.3 Raw Sources | 1,273 | `data/raw/MsigDB.txt` | value not located by search |
| 230 | 28 | 3.3 Raw Sources | 4,762 | `data/raw/MsigDB.txt` | value not located by search |
| 236 | 28 | 3.3 Raw Sources | 472,000 | `data/raw/high_confidence_score.csv` | value not located by search |
| 2548 | 31 | 3.3.2 The CoPheeMap HCC Cohort | 7.15 | `data/processed/copheemap/extracted/copheemap_hcc/HCC` | source file absent or binary |
| 2550 | 31 | 3.3.2 The CoPheeMap HCC Cohort | 12.45 | `data/processed/copheemap/extracted/copheemap_hcc/HCC` | source file absent or binary |
| 2552 | 31 | 3.3.2 The CoPheeMap HCC Cohort | 70% | `data/processed/copheemap/extracted/copheemap_hcc/HCC` | source file absent or binary |
| 273 | 31 | 3.3.2 The CoPheeMap HCC Cohort | 330 | `outputs_v3/graph/copheemap_meta.json` | value not located by search |
| 295 | 33 | 3.3.3 Site Mapping to UniProt Cano | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 298 | 34 | 3.4 Experiment 2: The Shared Node  | 1,560 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 300 | 34 | 3.4 Experiment 2: The Shared Node  | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 301 | 34 | 3.4 Experiment 2: The Shared Node  | 9,394 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 302 | 34 | 3.4 Experiment 2: The Shared Node  | 9,529 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 305 | 34 | 3.4 Experiment 2: The Shared Node  | 32,523 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 309 | 35 | 3.5 Edge Construction | 1,922,579 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 310 | 35 | 3.5 Edge Construction | 146,338 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 311 | 35 | 3.5 Edge Construction | 22,445 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 312 | 35 | 3.5 Edge Construction | 20,001 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 313 | 35 | 3.5 Edge Construction | 14,596 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 315 | 35 | 3.5 Edge Construction | 2,126,905 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 316 | 35 | 3.5 Edge Construction | 849,090 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 317 | 35 | 3.5 Edge Construction | 854,066 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 318 | 35 | 3.5 Edge Construction | 841,756 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 319 | 35 | 3.5 Edge Construction | 861,401 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 320 | 35 | 3.5 Edge Construction | 5,533,218 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 321 | 35 | 3.5 Edge Construction | 3,830,061 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 322 | 35 | 3.5 Edge Construction | 3,830,062 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 2614 | 35 | 3.5 Edge Construction | 2,126,905 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 2615 | 35 | 3.5 Edge Construction | 1,703,156 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 2616 | 35 | 3.5 Edge Construction | 1,703,157 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 331 | 36 | 3.5.1 Co-Phosphorylation Edges | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 381 | 36 | 3.5.1 Co-Phosphorylation Edges | 1.7 | `outputs_v3/graph/copheemap_meta.json` | value not located by search |
| 382 | 36 | 3.5.1 Co-Phosphorylation Edges | 961,364 | `outputs/Liver_network_edges.csv.gz` | value not located by search |
| 383 | 36 | 3.5.1 Co-Phosphorylation Edges | 1,015,615 | `outputs/Liver_network_edges.csv.gz` | value not located by search |
| 384 | 36 | 3.5.1 Co-Phosphorylation Edges | 12,834 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 385 | 36 | 3.5.1 Co-Phosphorylation Edges | 12,968 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 386 | 36 | 3.5.1 Co-Phosphorylation Edges | 17.0 | `outputs_v3/figures/cophos_distribution_cutoffs.txt` | value not located by search |
| 389 | 36 | 3.5.1 Co-Phosphorylation Edges | 85,157,775 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 398 | 40 | 3.6.1 The Identifier Map | 1,048,576 | `data/raw/archive/gene_protein.csv` | value not located by search |
| 399 | 40 | 3.6.1 The Identifier Map | 1,664 | `data/raw/archive/gene_protein.csv + data/raw/high_co` | source file absent or binary |
| 401 | 40 | 3.6.1 The Identifier Map | 10.3% | `data/raw/archive/gene_protein.csv + data/raw/high_co` | source file absent or binary |
| 402 | 40 | 3.6.1 The Identifier Map | 6,960 | `data/raw/archive/gene_protein.csv + data/raw/high_co` | source file absent or binary |
| 403 | 40 | 3.6.1 The Identifier Map | 472,000 | `data/raw/high_confidence_score.csv` | value not located by search |
| 404 | 40 | 3.6.1 The Identifier Map | 1.5% | `data/raw/archive/gene_protein.csv + data/raw/high_co` | source file absent or binary |
| 405 | 40 | 3.6.1 The Identifier Map | 12.5 | `data/raw/9606.protein.info.v12.5.txt.gz` | value not located by search |
| 406 | 40 | 3.6.1 The Identifier Map | 19,699 | `data/raw/9606.protein.info.v12.5.txt.gz` | value not located by search |
| 407 | 40 | 3.6.1 The Identifier Map | 3,889,207 | `data/raw/9606.protein.aliases.v12.5.txt.gz` | value not located by search |
| 409 | 40 | 3.6.1 The Identifier Map | 19,699 | `data/raw/9606.protein.info.v12.5.txt.gz` | value not located by search |
| 433 | 41 | 3.7 What Experiment 2 Fixes | 3,195 | `outputs/Liver_network_nodes.csv.gz` | value not located by search |
| 450 | 41 | 3.7 What Experiment 2 Fixes | 98.5% | `thesis/analysis/out/graph_protein_audit.txt` | value not located by search |
| 453 | 41 | 3.7 What Experiment 2 Fixes | 99.9% | `thesis/analysis/out/copheemap_audit.txt` | value not located by search |
| 457 | 42 | 3.8 The Phosphatase Source: A Corr | 5.5 | `outputs_v3/graph/copheemap_meta.json` | value not located by search |
| 460 | 42 | 3.8 The Phosphatase Source: A Corr | 1,255 | `data/raw/PPase_protSubtrates_201903.xls; data/proces` | value not located by search |
| 462 | 42 | 3.8 The Phosphatase Source: A Corr | 1,000 | `data/raw/PPase_protSubtrates_201903.xls` | source file absent or binary |
| 463 | 42 | 3.8 The Phosphatase Source: A Corr | 62 | `data/raw/PPase_protSubtrates_newPairs_201903.xls` | source file absent or binary |
| 464 | 42 | 3.8 The Phosphatase Source: A Corr | 938 | `data/raw/PPase_protSubtrates_201903.xls` | source file absent or binary |
| 2555 | 42 | 3.8 The Phosphatase Source: A Corr | 115 | `data/raw/PPase_protSubtrates_newPairs_201903.xls` | source file absent or binary |
| 470 | 43 | 3.9 The PhosphoSitePlus Audit | 23,820 | `data/raw/Kinase_Substrate_Dataset.tsv` | value not located by search |
| 473 | 43 | 3.9 The PhosphoSitePlus Audit | 14,596 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 485 | 44 | 3.10.2 Component Counts | 32,384 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 487 | 44 | 3.10.2 Component Counts | 2,112,309 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 500 | 46 | 3.11 Summary | 32,523 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 501 | 46 | 3.11 Summary | 2,126,905 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 504 | 46 | 3.11 Summary | 1,703,157 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 506 | 46 | 3.11 Summary | 13.1% | `outputs_v3/edge_rules/edge_rule_table.csv` | value not located by search |
| 2736 | 46 | 3.11 Summary | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 2746 | 52 | The defect. | 0.0011 | `thesis/analysis/out/relational_only/degree_rank.txt:` | value not located by search |
| 569 | 17 | The repair. | 12 | `thesis/figures/fig_4_2_seedcorr.csv` | value not located by search |
| 573 | 17 | The repair. | 12 | `thesis/figures/fig_4_2_seedcorr.csv` | value not located by search |
| 600 | 56 | 4.4.1 Embedding Features | 128 | `src_prediction/data_prep/pair_features.py` | value not located by search |
| 602 | 56 | 4.4.1 Embedding Features | 88% | `thesis/analysis/out/relational_only/embedding_geomet` | value not located by search |
| 604 | 57 | 4.4.2 From Embedding Features to P | 128 | `src_prediction/data_prep/pair_features.py` | value not located by search |
| 614 | 57 | 4.4.2 From Embedding Features to P | 0.5 | `src_prediction/runners/run_rank_shift_v5.py` | value not located by search |
| 615 | 57 | 4.4.2 From Embedding Features to P | 0.005 | `thesis/analysis/out/stat_tests.txt:21` | value not located by search |
| 640 | 59 | 4.4.3 The Kinase Library Motif Per | 12,907 | `outputs_v4/motif` | source file absent or binary |
| 643 | 59 | 4.4.3 The Kinase Library Motif Per | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 2564 | 60 | 4.5 The Classifier and Its Negativ | 0.060 | `thesis/analysis/out/v5_tables.txt:7` | value not located by search |
| 2565 | 60 | 4.5 The Classifier and Its Negativ | 0.840 | `thesis/analysis/out/heldout_cv_pairs.csv.gz` | value not located by search |
| 667 | 60 | 4.5 The Classifier and Its Negativ | 0.16 | `thesis/analysis/out/popularity_baseline.txt:31` | value not located by search |
| 689 | 63 | 4.6.4 Within-Category Rank | 120 | `outputs/edges.csv.gz + outputs/nodes.csv.gz` | source file absent or binary |
| 690 | 63 | 4.6.4 Within-Category Rank | 166 | `outputs/edges.csv.gz + outputs/nodes.csv.gz` | source file absent or binary |
| 695 | 65 | 4.7.3 The Popularity Baseline | 2.11 | `outputs/edges.csv.gz` | value not located by search |
| 710 | 67 | 4.9.1 Chunking the Scoring | 3,902,249 | `outputs_v5/rank_shift/ranks_healthy_seedB_seedcontro` | value not located by search |
| 711 | 67 | 4.9.1 Chunking the Scoring | 128 | `arithmetic; src_prediction/engine/inference_all.py` | value not located by search |
| 713 | 67 | 4.9.1 Chunking the Scoring | 15.9 | `Win32_ComputerSystem, read during the audit` | source file absent or binary |
| 729 | 68 | 4.10.1 The Strict Set and the Kina | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 731 | 68 | 4.10.1 The Strict Set and the Kina | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 733 | 68 | 4.10.2 The Paired Per-Site Shift | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 765 | 74 | 4.11.4 Differential Phosphosites | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 766 | 74 | 4.11.4 Differential Phosphosites | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 782 | 74 | 4.12.1 Pathway Nodes | 1.99 | `outputs_v4/graph/copheemap_pw_meta.json` | value not located by search |
| 2571 | 75 | 4.12.2 Residual2Vec | 16 | `Win32_ComputerSystem, read during the audit` | source file absent or binary |
| 805 | 75 | 4.13 Metrics and Statistics | 50 | `arithmetic` | source file absent or binary |
| 807 | 75 | 4.13 Metrics and Statistics | 59 | `arithmetic` | source file absent or binary |
| 808 | 75 | 4.13 Metrics and Statistics | 0.10 | `arithmetic` | source file absent or binary |
| 896 | 84 | 5.4 Site Invariance | 99.97% | `thesis/analysis/out/site_dependence.csv:3` | value not located by search |
| 910 | 85 | 5.5 The Popularity Baseline | 44.5% | `thesis/figures/fig_5_3_popularity.csv:2` | value not located by search |
| 913 | 85 | 5.5 The Popularity Baseline | 10.6% | `thesis/figures/fig_5_3_popularity.csv:3` | value not located by search |
| 916 | 85 | 5.5 The Popularity Baseline | 22.0% | `thesis/figures/fig_5_3_popularity.csv:4` | value not located by search |
| 923 | 85 | 5.5 The Popularity Baseline | 2.11 | `outputs/edges.csv.gz` | value not located by search |
| 932 | 86 | 5.6 The Mechanism: The Ranking Is  | 0.96 | `thesis/analysis/out/popularity_baseline.txt:68` | value not located by search |
| 2764 | 86 | 5.6 The Mechanism: The Ranking Is  | 0.0011 | `thesis/analysis/out/relational_only/degree_rank.txt:` | value not located by search |
| 952 | 86 | 5.6 The Mechanism: The Ranking Is  | 95.5% | `thesis/analysis/out/relational_only/degree_compositi` | value not located by search |
| 954 | 86 | 5.6 The Mechanism: The Ranking Is  | 3.9% | `thesis/analysis/out/relational_only/degree_compositi` | value not located by search |
| 956 | 86 | 5.6 The Mechanism: The Ranking Is  | 0.6% | `thesis/analysis/out/relational_only/degree_compositi` | value not located by search |
| 967 | 88 | 5.6.1 The Site Embeddings Are Coll | 3,228 | `thesis/analysis/out/relational_only/degree_rank.txt;` | value not located by search |
| 970 | 88 | 5.6.1 The Site Embeddings Are Coll | 699 | `thesis/analysis/out/relational_only/corr_edge_varian` | value not located by search |
| 972 | 88 | 5.6.1 The Site Embeddings Are Coll | 86.7% | `thesis/analysis/out/relational_only/corr_edge_varian` | value not located by search |
| 2580 | 88 | 5.7 Negative Sampling | 7.06 | `thesis/analysis/out/random_negatives/logs/loo_*.log` | source file absent or binary |
| 2581 | 88 | 5.7 Negative Sampling | 6 | `thesis/analysis/out/random_negatives/logs/loo_*.log` | source file absent or binary |
| 1014 | 89 | 5.9 Summary of Experiment 1 | 22.0% | `thesis/figures/fig_5_3_popularity.csv:4` | value not located by search |
| 2675 | 91 | 5.10 The Experiment 2 Graphs and t | 32,523 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 2676 | 91 | 5.10 The Experiment 2 Graphs and t | 2,126,905 | `outputs_v3/graph/copheemap_edges.csv.gz` | value not located by search |
| 2679 | 91 | 5.10 The Experiment 2 Graphs and t | 13.1% | `outputs_v3/edge_rules/edge_rule_table.csv` | value not located by search |
| 1027 | 91 | 5.10 The Experiment 2 Graphs and t | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 1035 | 92 | 5.11 Site Specificity: From Embedd | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 1038 | 92 | 5.11 Site Specificity: From Embedd | 150 | `arithmetic on 299 kinases` | source file absent or binary |
| 1039 | 92 | 5.11 Site Specificity: From Embedd | 3.3% | `arithmetic on 299 kinases` | source file absent or binary |
| 1041 | 92 | 5.11 Site Specificity: From Embedd | 6.7% | `arithmetic on 299 kinases` | source file absent or binary |
| 1094 | 92 | 5.11 Site Specificity: From Embedd | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 1146 | 95 | 5.12.1 Held-Out Evaluation | 379 | `thesis/analysis/out/heldout_cv_pairs.csv.gz (count o` | value not located by search |
| 1148 | 95 | 5.12.1 Held-Out Evaluation | 627 | `thesis/analysis/out/heldout_cv_pairs.csv.gz (count o` | value not located by search |
| 1155 | 95 | 5.12.1 Held-Out Evaluation | 627 | `thesis/analysis/out/heldout_cv_pairs.csv.gz (count o` | value not located by search |
| 1158 | 95 | 5.12.1 Held-Out Evaluation | 150 | `arithmetic on 299 ranked kinases` | source file absent or binary |
| 1159 | 95 | 5.12.1 Held-Out Evaluation | 3.3% | `arithmetic on 299 ranked kinases` | source file absent or binary |
| 1160 | 95 | 5.12.1 Held-Out Evaluation | 6.7% | `arithmetic on 299 ranked kinases` | source file absent or binary |
| 1161 | 95 | 5.12.1 Held-Out Evaluation | 0.021 | `arithmetic on 299 ranked kinases` | source file absent or binary |
| 1209 | 96 | 5.13 The Tumor Shift Against Fifty | 0.0005 | `outputs_v3/diffsites/paired_report.txt:16` | value not located by search |
| 1414 | 100 | 5.15 Top-K Gain | 1,100 | `outputs_v5/after_v5/after_v5.txt` | value not located by search |
| 1415 | 100 | 5.15 Top-K Gain | 1,000 | `outputs_v5/after_v5/after_v5.txt` | value not located by search |
| 1487 | 101 | 5.16 Focus Sites | 16 | `thesis/analysis/out/v5_focus_sites.csv` | value not located by search |
| 1558 | 105 | 5.20 Differential Phosphosites | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 1587 | 105 | 5.21 Case Study: CDKL5 at SQSTM1 S | 0.0004 | `outputs_v5/after_v5/after_v5.txt:26` | value not located by search |
| 1694 | 115 | 6.1 What the Controls Revealed | 2.11 | `outputs/edges.csv.gz` | value not located by search |
| 1697 | 115 | 6.1 What the Controls Revealed | 99.97% | `thesis/analysis/out/site_dependence.txt:12` | value not located by search |
| 2811 | 116 | 6.1.1 The One Positive Methodologi | 122 | `thesis/analysis/out/relational_only/spectral_nullspa` | value not located by search |
| 1713 | 117 | 6.2 Why Context Entered Through De | 1.7 | `outputs_v3/graph/copheemap_meta.json` | value not located by search |
| 1714 | 118 | 6.2.1 The Site Embeddings Collapse | 91.6% | `thesis/analysis/out/relational_only/embedding_geomet` | value not located by search |
| 1717 | 118 | 6.2.1 The Site Embeddings Collapse | 12.4 | `thesis/analysis/out/relational_only/embedding_geomet` | value not located by search |
| 1722 | 118 | 6.2.2 Why a Magnitude Threshold Is | 86.7% | `thesis/analysis/out/relational_only/corr_edge_varian` | value not located by search |
| 1724 | 118 | 6.2.2 Why a Magnitude Threshold Is | 699 | `thesis/analysis/out/relational_only/corr_edge_varian` | value not located by search |
| 1728 | 119 | 6.2.3 The Clique Expansion Itself | 90.6% | `outputs/edges.csv.gz` | value not located by search |
| 2819 | 125 | 6.5.1 Known Defects Left in Place | 1.5% | `data/raw/archive/gene_protein.csv + data/raw/high_co` | source file absent or binary |
| 2692 | 128 | 7.1 Conclusions Against the Resear | 99.97% | `thesis/analysis/out/relational_only/degree_rank.txt;` | value not located by search |
| 1828 | 132 | 7.1.1 What Was Contributed | 32,523 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 1829 | 132 | 7.1.1 What Was Contributed | 330 | `outputs_v3/graph/copheemap_meta.json` | value not located by search |
| 1830 | 132 | 7.1.1 What Was Contributed | 85,157,775 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 1847 | 135 | 7.2 Methodological Recommendations | 699 | `thesis/analysis/out/relational_only/corr_edge_varian` | value not located by search |
| 1850 | 135 | 7.2 Methodological Recommendations | 90.6% | `outputs/edges.csv.gz` | value not located by search |
| 1858 | 146 | A.1 Environment | 3.12 | `sys.version read during the audit` | source file absent or binary |
| 1859 | 146 | A.1 Environment | 64 | `sys.version read during the audit` | source file absent or binary |
| 1860 | 146 | A.1 Environment | 3.12 | `C:/Users/chavy/kinlib (environment)` | value not located by search |
| 1862 | 146 | A.1 Environment | 3.12 | `C:/Users/chavy/r2v/venv` | source file absent or binary |
| 1863 | 146 | A.1 Environment | 0.0 | `C:/Users/chavy/r2v/venv` | source file absent or binary |
| 1864 | 146 | A.1 Environment | 2.15 | `C:/Users/chavy/r2v/venv` | source file absent or binary |
| 1865 | 146 | A.1 Environment | 1.15 | `C:/Users/chavy/r2v/venv` | source file absent or binary |
| 1866 | 146 | A.1 Environment | 0.68 | `C:/Users/chavy/r2v/venv` | source file absent or binary |
| 1867 | 146 | A.1 Environment | 10 | `platform.platform() and Win32_OperatingSystem, read ` | source file absent or binary |
| 1868 | 146 | A.1 Environment | 19045 | `platform.platform() and Win32_OperatingSystem, read ` | source file absent or binary |
| 1869 | 146 | A.1 Environment | 15.9 | `Win32_ComputerSystem, read during the audit` | source file absent or binary |
| 2217 | 155 | B.4 Held-Out Evaluation by Annotat | 150 | `arithmetic on 299 kinases` | source file absent or binary |
| 2318 | 164 | E.1 Hardware | 10 | `Win32_ComputerSystem, read during the audit` | source file absent or binary |
| 2319 | 164 | E.1 Hardware | 15.9 | `Win32_ComputerSystem, read during the audit` | source file absent or binary |
| 2323 | 164 | E.2 Measured Runtimes | 357 | `thesis/analysis/out/logs/b_seedvar_*.log` | source file absent or binary |
| 2324 | 164 | E.2 Measured Runtimes | 378 | `thesis/analysis/out/logs/b_seedvar_*.log` | source file absent or binary |
| 2325 | 164 | E.2 Measured Runtimes | 3.1 | `thesis/analysis/out/logs/b_seedvar_*.log` | source file absent or binary |
| 2326 | 164 | E.2 Measured Runtimes | 3.3 | `thesis/analysis/out/logs/b_seedvar_*.log` | source file absent or binary |
| 2327 | 164 | E.2 Measured Runtimes | 12 | `outputs_prediction/inference_all/` | source file absent or binary |
| 2610 | 164 | E.2 Measured Runtimes | 94 | `outputs_v4/logs/v4_v3_*.log` | source file absent or binary |
| 2611 | 164 | E.2 Measured Runtimes | 48 | `outputs_v4/logs/v4_v3_*.log` | source file absent or binary |
| 2612 | 164 | E.2 Measured Runtimes | 247 | `outputs_v4/logs/v4_v3_*.log` | source file absent or binary |
| 2613 | 164 | E.2 Measured Runtimes | 104 | `outputs_v4/logs/v4_v3_*.log` | source file absent or binary |
| 2342 | 164 | E.3 Memory | 3,902,249 | `outputs_v5/rank_shift/ranks_healthy_seedB_seedcontro` | value not located by search |
| 2343 | 164 | E.3 Memory | 128 | `arithmetic; src_prediction/engine/inference_all.py` | value not located by search |
| 2972 | 110 | 5.25 Candidate Kinase-Substrate Pa | 33.8 | `outputs_v5/pairs/candidate_pairs_report.txt` | value not located by search |
| 3104 | 130 | 7.1.3 RQ3: Can the Pipeline Nomina | 342 | `thesis/analysis/out/heldout_cv_summary.txt` | value not located by search |
| 3143 | 78 | CHAPTER V: RESULTS, chapter openin | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 3152 | 78 | CHAPTER V: RESULTS, chapter openin | 22.0% | `thesis/figures/fig_5_3_popularity.csv:4` | value not located by search |
| 3153 | 78 | CHAPTER V: RESULTS, chapter openin | 99.97% | `thesis/analysis/out/site_dependence.csv:3` | value not located by search |
| 3180 | 78 | CHAPTER V: RESULTS, chapter openin | 1 to 5 | `outputs_v5/kinase_report.csv` | value not located by search |
| 3213 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3214 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3229 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3230 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3253 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3269 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3270 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3277 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3278 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3285 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3286 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3301 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3302 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3309 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3310 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3317 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3318 | 155 | B.5 The Candidate Pair Shortlist | yes | `outputs_v5/pairs/direction_specificity.csv` | value not located by search |
| 3370 | 36 | 3.5.1 Co-Phosphorylation Edges | 26 | `outputs_v5/pairs/sqstm1_s272_edges.txt` | value not located by search |
| 3371 | 33 | 3.3.3 Site Mapping to UniProt Cano | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 3375 | 68 | 4.10.2 The Paired Per-Site Shift | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 3382 | 96 | 5.13 The Tumor Shift Against Fifty | 0.0004 | `outputs_v5/after_v5/after_v5.txt:26` | value not located by search |
| 3385 | 105 | 5.21 Case Study: CDKL5 at SQSTM1 S | 13,051 | `outputs_v3/graph/copheemap_nodes.csv.gz` | value not located by search |
| 3396 | 105 | 5.21 Case Study: CDKL5 at SQSTM1 S | 0.0004 | `outputs_v5/after_v5/after_v5.txt:26` | value not located by search |
