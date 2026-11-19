# Claim recheck after the remaining decisions

| Status | Before | After |
|---|---:|---:|
| MATCH | 2557 | 2562 |
| MISMATCH | 0 | 0 |
| NO SOURCE | 17 | 24 |
| Total | 2574 | 2586 |

11 rows left the ledger because their sentence changed, 23 entered with the new wording, and 0 kept their sentence and changed status. All other rows are unchanged.

## Rows removed (old wording)

| ID | Page | Status | Value | Sentence |
|---:|---:|---|---|---|
| 697 | 59 | MATCH | 17 | The published figure of 17 of 64 scoreable kinases at adjusted p below 0.05 uses a one-tailed test applied to the absolute score. |
| 698 | 59 | MATCH | 64 | The published figure of 17 of 64 scoreable kinases at adjusted p below 0.05 uses a one-tailed test applied to the absolute score. |
| 699 | 59 | MATCH | 0.05 | The published figure of 17 of 64 scoreable kinases at adjusted p below 0.05 uses a one-tailed test applied to the absolute score. |
| 1420 | 89 | MATCH | 8 | Eight sites followed by the research group were examined individually: |
| 2704 | 3 | MATCH | 165 | It is a common and lethal cancer, its signaling biology is actively studied and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor and eighteen adjacent |
| 2705 | 3 | MATCH | 165 | It is a common and lethal cancer, its signaling biology is actively studied and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor and eighteen adjacent |
| 2706 | 3 | MATCH | 18 | It is a common and lethal cancer, its signaling biology is actively studied and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor and eighteen adjacent |
| 2707 | 3 | MATCH | 18 | It is a common and lethal cancer, its signaling biology is actively studied and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor and eighteen adjacent |
| 2718 | 17 | MATCH | 165 | Shi, 2024), which its record attributes to the same study and which distributes phosphosite and protein measurements for 165 tumor and 165 normal samples and RNA-seq measurements for 159 of  |
| 2719 | 17 | MATCH | 165 | Shi, 2024), which its record attributes to the same study and which distributes phosphosite and protein measurements for 165 tumor and 165 normal samples and RNA-seq measurements for 159 of  |
| 2720 | 17 | MATCH | 159 | Shi, 2024), which its record attributes to the same study and which distributes phosphosite and protein measurements for 165 tumor and 165 normal samples and RNA-seq measurements for 159 of  |

## Rows added (new wording)

| ID | Page | Status | Value | Sentence | Source | Value in source |
|---:|---:|---|---|---|---|---|
| 2855 | 3 | MATCH | 165 | It is a common and lethal cancer, its signaling biology is actively studied and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor a | `data/processed/copheemap/extracted/copheemap_hcc/HCC_phospho` | CoPheeMap phospho normal samples tumor samples |
| 2856 | 3 | MATCH | 165 | It is a common and lethal cancer, its signaling biology is actively studied and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor a | `data/processed/copheemap/extracted/copheemap_hcc/HCC_phospho` | CoPheeMap phospho normal samples tumor samples |
| 2857 | 3 | MATCH | 18 | It is a common and lethal cancer, its signaling biology is actively studied and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor a | `scripts/rokai/data/phospho_metadata.csv` | 18 Control_* columns of 36 sample columns |
| 2858 | 3 | MATCH | 18 | It is a common and lethal cancer, its signaling biology is actively studied and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor a | `scripts/rokai/data/phospho_metadata.csv` | 18 Control_* columns of 36 sample columns |
| 2859 | 6 | MATCH | 8 | At the site level the model recovers known pairs at eight focus sites selected for this thesis, among them CDKL5 at SQSTM1 S272, where the network rank, an independent ac | `outputs_v5/after_v5/after_v5.txt; thesis/analysis/out/v5_foc` | section 5 lists 8 focus sites with the top 5 of each model |
| 2860 | 13 | NO SOURCE | 26,280 | Jiang et al. trained a machine learning model on phosphoproteomic data from eleven cancer types, hepatocellular carcinoma among them, to predict which phosphosite pairs a | `` |  |
| 2861 | 13 | NO SOURCE | 11 | Jiang et al. trained a machine learning model on phosphoproteomic data from eleven cancer types, hepatocellular carcinoma among them, to predict which phosphosite pairs a | `` |  |
| 2862 | 13 | NO SOURCE | 24,015 | A second model, CoPheeKSA, predicts 24,015 associations between 9,399 phosphosites and 104 serine/threonine kinases. | `` |  |
| 2863 | 13 | NO SOURCE | 9,399 | A second model, CoPheeKSA, predicts 24,015 associations between 9,399 phosphosites and 104 serine/threonine kinases. | `` |  |
| 2864 | 13 | NO SOURCE | 104 | A second model, CoPheeKSA, predicts 24,015 associations between 9,399 phosphosites and 104 serine/threonine kinases. | `` |  |
| 2865 | 14 | MATCH | 299 | It ranks 299 kinases, tyrosine kinases among them, where CoPheeKSA covers 104 serine/threonine kinases. | `outputs_v5/kinase_report.csv` | 299 rows |
| 2866 | 14 | NO SOURCE | 104 | It ranks 299 kinases, tyrosine kinases among them, where CoPheeKSA covers 104 serine/threonine kinases. | `` |  |
| 2867 | 18 | MATCH | 165 | The release distributes phosphosite and protein measurements for 165 tumor and 165 normal samples and RNA-seq measurements for 159 of each; | `data/processed/copheemap/extracted/copheemap_hcc/HCC_proteom` | CoPheeMap protein normal samples tumor samples |
| 2868 | 18 | MATCH | 165 | The release distributes phosphosite and protein measurements for 165 tumor and 165 normal samples and RNA-seq measurements for 159 of each; | `data/processed/copheemap/extracted/copheemap_hcc/HCC_proteom` | CoPheeMap protein normal samples tumor samples |
| 2869 | 18 | MATCH | 159 | The release distributes phosphosite and protein measurements for 165 tumor and 165 normal samples and RNA-seq measurements for 159 of each; | `data/processed/copheemap/extracted/copheemap_hcc/HCC_RNAseq_` | CoPheeMap rna normal samples tumor samples |
| 2870 | 29 | NO SOURCE | 11 | (2025) built by machine learning from the phosphoproteomes of eleven cancer types, hepatocellular carcinoma among them, and the study gives its processed hepatocellular c | `` |  |
| 2871 | 59 | MATCH | 17 | The one-tailed count of 17 of 64 scoreable kinases at adjusted p below 0.05 uses a one-tailed test applied to the absolute score. | `thesis/analysis/out/ksea_ranking_overlap.txt` | significant two-tailed 12; one-tailed 17 |
| 2872 | 59 | MATCH | 64 | The one-tailed count of 17 of 64 scoreable kinases at adjusted p below 0.05 uses a one-tailed test applied to the absolute score. | `thesis/analysis/out/ksea_ranking_overlap.txt:6` | scoreable kinases : 64 |
| 2873 | 59 | MATCH | 0.05 | The one-tailed count of 17 of 64 scoreable kinases at adjusted p below 0.05 uses a one-tailed test applied to the absolute score. | `scripts/rokai/data_v3/rokaixplorer_kinases_minsubs2.csv` | CDKL5 highest activity z score five substrate sites |
| 2874 | 80 | MATCH | 17 | Eight conclusions that the Experiment 1 rankings and analyses might appear to support do not survive this evidence: a network difference read from single-seed node2vec co | `thesis/analysis/out/ksea_ranking_overlap.txt:8` | significant, one-tailed : 17 (the figure in older project docs) |
| 2875 | 80 | MATCH | 64 | Eight conclusions that the Experiment 1 rankings and analyses might appear to support do not survive this evidence: a network difference read from single-seed node2vec co | `scripts/rokai/data_v3/rokaixplorer_kinases_minsubs2.csv` | RokaiXplorer z scores CDK2 CDK1 CDC7 most negative CAMK2G PRKCZ PRKG2 |
| 2876 | 89 | MATCH | 8 | Eight focus sites selected for this thesis were examined individually: | `outputs_v5/after_v5/after_v5.txt; thesis/analysis/out/v5_foc` | section 5 lists 8 focus sites with the top 5 of each model |
| 2877 | 113 | MATCH | 8 | At the site level it gives rankings that recover known pairs at the eight focus sites of Section 5.16, CDK2 and CDK1 first and second at NPM1 S70 and CSNK2A1 second at MC | `outputs_v5/after_v5/after_v5.txt:42` | PSP: CDC7 not Test 2, CDK1 14 (35, 18), CDK2 8 (26, 20), CDK6 17 (13, 57), MAP3K |

## Remaining MISMATCH

| ID | Page | Value | Sentence | Value in source |
|---:|---:|---|---|---|

## Remaining NO SOURCE

| ID | Page | Type | Value | Sentence | Why |
|---:|---:|---|---|---|---|
| 1 | iii | literature or external | 95% | Protein kinases control cell signaling by phosphorylating specific sites on their substrates, yet more than 95% of known human phosphosites have no as | literature: Deznabi et al. (2020) abstract, confirmed in CITATIONS.csv |
| 2703 | 1 | literature or external | 500 | The human genome encodes roughly five hundred protein kinases (Manning et al., 2002), and the sites they act on number in the hundreds of thousands. | literature: Manning et al. (2002), 518 protein kinases, verified in Crossref |
| 22 | 2 | literature or external | 95% | More than 95% of reported human phosphosites have no known kinase (Deznabi et al., 2020). | literature: quoted from Deznabi et al. (2020) abstract, confirmed in CITATIONS.csv |
| 2639 | 2 | literature or external | 80% | About 80% of annotated phosphosites are attributed to just 20% of kinases, and about 150 kinases have no known substrate (Maier et al., 2025). | literature: Maier et al. (2025), introduction, full text confirmed by the author |
| 2640 | 2 | literature or external | 20% | About 80% of annotated phosphosites are attributed to just 20% of kinases, and about 150 kinases have no known substrate (Maier et al., 2025). | literature: Maier et al. (2025), introduction, full text confirmed by the author |
| 2641 | 2 | literature or external | 150 | About 80% of annotated phosphosites are attributed to just 20% of kinases, and about 150 kinases have no known substrate (Maier et al., 2025). | literature: Maier et al. (2025), introduction, full text confirmed by the author |
| 2716 | 9 | literature or external | 500 | The set of human protein kinases, collectively the kinome, comprises roughly 500 enzymes (Manning et al., 2002). | literature: Manning et al. (2002), 518 protein kinases, verified in Crossref |
| 2717 | 10 | literature or external | 95% | (2020) state that "more than 95% of the reported human phosphosites have no known kinases" (p. | literature: quoted from Deznabi et al. (2020) abstract, confirmed in CITATIONS.csv |
| 2646 | 10 | literature or external | 80% | (2025) report that about 80% of annotated phosphosites are attributed to just 20% of kinases and that about 150 kinases have no known substrate. | literature: Maier et al. (2025), introduction, full text confirmed by the author |
| 2647 | 10 | literature or external | 20% | (2025) report that about 80% of annotated phosphosites are attributed to just 20% of kinases and that about 150 kinases have no known substrate. | literature: Maier et al. (2025), introduction, full text confirmed by the author |
| 2648 | 10 | literature or external | 150 | (2025) report that about 80% of annotated phosphosites are attributed to just 20% of kinases and that about 150 kinases have no known substrate. | literature: Maier et al. (2025), introduction, full text confirmed by the author |
| 2860 | 13 | literature or external | 26,280 | Jiang et al. trained a machine learning model on phosphoproteomic data from eleven cancer types, hepatocellular carcinoma among them, to predict which | literature: Jiang et al. (2025) abstract, 11 cancer types, 26,280 phosphosites, 24,015 associations, 9399 phosphosites,  |
| 2861 | 13 | literature or external | 11 | Jiang et al. trained a machine learning model on phosphoproteomic data from eleven cancer types, hepatocellular carcinoma among them, to predict which | literature: Jiang et al. (2025) abstract, 11 cancer types, 26,280 phosphosites, 24,015 associations, 9399 phosphosites,  |
| 2862 | 13 | literature or external | 24,015 | A second model, CoPheeKSA, predicts 24,015 associations between 9,399 phosphosites and 104 serine/threonine kinases. | literature: Jiang et al. (2025) abstract, 11 cancer types, 26,280 phosphosites, 24,015 associations, 9399 phosphosites,  |
| 2863 | 13 | literature or external | 9,399 | A second model, CoPheeKSA, predicts 24,015 associations between 9,399 phosphosites and 104 serine/threonine kinases. | literature: Jiang et al. (2025) abstract, 11 cancer types, 26,280 phosphosites, 24,015 associations, 9399 phosphosites,  |
| 2864 | 13 | literature or external | 104 | A second model, CoPheeKSA, predicts 24,015 associations between 9,399 phosphosites and 104 serine/threonine kinases. | literature: Jiang et al. (2025) abstract, 11 cancer types, 26,280 phosphosites, 24,015 associations, 9399 phosphosites,  |
| 2866 | 14 | literature or external | 104 | It ranks 299 kinases, tyrosine kinases among them, where CoPheeKSA covers 104 serine/threonine kinases. | literature: Jiang et al. (2025) abstract, 11 cancer types, 26,280 phosphosites, 24,015 associations, 9399 phosphosites,  |
| 2651 | 18 | literature or external | 159 | (2019), an integrated proteogenomic characterization of HBV-related hepatocellular carcinoma that comprises 159 patients. | literature: patient count of Gao et al. (2019) |
| 221 | 27 | literature or external | 2019 | The file is the phosphatase to protein-substrate table of the 2019 release, version 201903. | external DEPOD release; the file name carries 201903 only |
| 222 | 27 | literature or external | 201903 | The file is the phosphatase to protein-substrate table of the 2019 release, version 201903. | external DEPOD release; the file name carries 201903 only |
| 231 | 28 | literature or external | 4,722 | The set count does not fix the release, since 4,762 matches no published total for that collection, the nearest being 4,722 at release 4.0. | external MSigDB release history; nothing in the repository records it |
| 232 | 28 | literature or external | 4.0 | The set count does not fix the release, since 4,762 matches no published total for that collection, the nearest being 4,722 at release 4.0. | external MSigDB release history; nothing in the repository records it |
| 2870 | 29 | literature or external | 11 | (2025) built by machine learning from the phosphoproteomes of eleven cancer types, hepatocellular carcinoma among them, and the study gives its proces | literature: Jiang et al. (2025) abstract, 11 cancer types, 26,280 phosphosites, 24,015 associations, 9399 phosphosites,  |
| 2638 | 140 | unsourced | 30 | Table E.1 \| Experiment 1 predict-all sweep, 12 combinations \| Time: roughly 30 min in total, approximate, from a development run | stated as approximate from a development run; no log of the sweep exists |
