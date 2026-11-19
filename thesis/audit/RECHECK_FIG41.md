# Recheck after Figure 4.1 and the Table G.2 checksum

| Status | Before | After |
|---|---:|---:|
| MATCH | 2554 | 2557 |
| MISMATCH | 0 | 0 |
| NO SOURCE | 17 | 17 |
| Total | 2571 | 2574 |

0 rows left the ledger because their sentence changed, 3 entered with the new wording, and 0 kept their sentence and changed status. All other rows are unchanged.

## Rows removed (old wording)

| ID | Page | Status | Value | Sentence |
|---:|---:|---|---|---|

## Rows added (new wording)

| ID | Page | Status | Value | Sentence | Source | Value in source |
|---:|---:|---|---|---|---|---|
| 2700 | 44 | MATCH | 165 | Two graphs are built from 165 normal and 165 tumor samples on one shared node set. | `data/processed/copheemap/extracted/copheemap_hcc/HCC_phospho` | CoPheeMap phospho normal samples tumor samples |
| 2701 | 44 | MATCH | 165 | Two graphs are built from 165 normal and 165 tumor samples on one shared node set. | `data/processed/copheemap/extracted/copheemap_hcc/HCC_phospho` | CoPheeMap phospho normal samples tumor samples |
| 2702 | 44 | MATCH | 50 | Spectral embedding, pair-only features and logistic regression run on each graph, and the rankings go to held-out evaluation and to the tumor shift against 50 degree-pres | `outputs_v5/rank_shift/nulls/` | 50 ks_nullseed*.csv files, seeds 01 to 50 |

## Remaining MISMATCH

| ID | Page | Value | Sentence | Value in source |
|---:|---:|---|---|---|

## Remaining NO SOURCE

| ID | Page | Type | Value | Sentence | Why |
|---:|---:|---|---|---|---|
| 1 | iii | literature or external | 95% | Protein kinases control cell signaling by phosphorylating specific sites on their substrates, yet more than 95% of known human phosphosites have no as | literature: Deznabi et al. (2020) abstract, confirmed in CITATIONS.csv |
| 21 | 1 | literature or external | 500 | The human genome encodes roughly five hundred protein kinases, and the sites they act on number in the hundreds of thousands. | general literature statement, no citation attached in this sentence |
| 22 | 2 | literature or external | 95% | More than 95% of reported human phosphosites have no known kinase (Deznabi et al., 2020). | literature: quoted from Deznabi et al. (2020) abstract, confirmed in CITATIONS.csv |
| 2639 | 2 | literature or external | 80% | About 80% of annotated phosphosites are attributed to just 20% of kinases, and about 150 kinases have no known substrate (Maier et al., 2025). | literature: Maier et al. (2025), introduction, full text confirmed by the author |
| 2640 | 2 | literature or external | 20% | About 80% of annotated phosphosites are attributed to just 20% of kinases, and about 150 kinases have no known substrate (Maier et al., 2025). | literature: Maier et al. (2025), introduction, full text confirmed by the author |
| 2641 | 2 | literature or external | 150 | About 80% of annotated phosphosites are attributed to just 20% of kinases, and about 150 kinases have no known substrate (Maier et al., 2025). | literature: Maier et al. (2025), introduction, full text confirmed by the author |
| 78 | 8 | literature or external | 500 | The set of human protein kinases, collectively the kinome, comprises roughly 500 enzymes. | general literature statement, no citation attached in this sentence |
| 79 | 9 | literature or external | 95% | (2020) state that "more than 95% of the reported human phosphosites have no known kinases". | literature: quoted from Deznabi et al. (2020) abstract, confirmed in CITATIONS.csv |
| 2646 | 9 | literature or external | 80% | (2025) report that about 80% of annotated phosphosites are attributed to just 20% of kinases and that about 150 kinases have no known substrate. | literature: Maier et al. (2025), introduction, full text confirmed by the author |
| 2647 | 9 | literature or external | 20% | (2025) report that about 80% of annotated phosphosites are attributed to just 20% of kinases and that about 150 kinases have no known substrate. | literature: Maier et al. (2025), introduction, full text confirmed by the author |
| 2648 | 9 | literature or external | 150 | (2025) report that about 80% of annotated phosphosites are attributed to just 20% of kinases and that about 150 kinases have no known substrate. | literature: Maier et al. (2025), introduction, full text confirmed by the author |
| 2651 | 16 | literature or external | 159 | (2019), an integrated proteogenomic characterization of HBV-related hepatocellular carcinoma that comprises 159 patients. | literature: patient count of Gao et al. (2019) |
| 221 | 26 | literature or external | 2019 | The file is the phosphatase to protein-substrate table of the 2019 release, version 201903. | external DEPOD release; the file name carries 201903 only |
| 222 | 26 | literature or external | 201903 | The file is the phosphatase to protein-substrate table of the 2019 release, version 201903. | external DEPOD release; the file name carries 201903 only |
| 231 | 27 | literature or external | 4,722 | The set count does not fix the release, since 4,762 matches no published total for that collection, the nearest being 4,722 at release 4.0. | external MSigDB release history; nothing in the repository records it |
| 232 | 27 | literature or external | 4.0 | The set count does not fix the release, since 4,762 matches no published total for that collection, the nearest being 4,722 at release 4.0. | external MSigDB release history; nothing in the repository records it |
| 2638 | 140 | unsourced | 30 | Table E.1 \| Experiment 1 predict-all sweep, 12 combinations \| Time: roughly 30 min in total, approximate, from a development run | stated as approximate from a development run; no log of the sweep exists |
