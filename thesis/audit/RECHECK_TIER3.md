# Recheck after the Tier 3 decisions

| Status | Before | After |
|---|---:|---:|
| MATCH | 2521 | 2554 |
| MISMATCH | 0 | 0 |
| NO SOURCE | 45 | 17 |
| Total | 2566 | 2571 |

56 rows left the ledger because their sentence changed, 61 entered with the new wording, and 26 kept their sentence and changed status. All other rows are unchanged.

## Rows removed (old wording)

| ID | Page | Status | Value | Sentence |
|---:|---:|---|---|---|
| 38 | 3 | MATCH | 165 | It is a common and lethal cancer, its signaling biology is actively studied, and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor and eighteen adjacen |
| 39 | 3 | MATCH | 165 | It is a common and lethal cancer, its signaling biology is actively studied, and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor and eighteen adjacen |
| 40 | 3 | MATCH | 18 | It is a common and lethal cancer, its signaling biology is actively studied, and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor and eighteen adjacen |
| 41 | 3 | MATCH | 18 | It is a common and lethal cancer, its signaling biology is actively studied, and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor and eighteen adjacen |
| 80 | 9 | NO SOURCE | 150 | (2025) report that approximately 150 kinases have no known substrates at all, and that roughly 80% of annotated phosphosites are attributed to just 20% of kinases. |
| 81 | 9 | NO SOURCE | 80% | (2025) report that approximately 150 kinases have no known substrates at all, and that roughly 80% of annotated phosphosites are attributed to just 20% of kinases. |
| 82 | 9 | NO SOURCE | 20% | (2025) report that approximately 150 kinases have no known substrates at all, and that roughly 80% of annotated phosphosites are attributed to just 20% of kinases. |
| 88 | 16 | MATCH | 18 | The dataset is a processed subset of 18 tumor and 18 matched adjacent non-tumor samples from the integrated proteogenomic characterization of HBV-related hepatocellular carcinoma reported by |
| 89 | 16 | MATCH | 18 | The dataset is a processed subset of 18 tumor and 18 matched adjacent non-tumor samples from the integrated proteogenomic characterization of HBV-related hepatocellular carcinoma reported by |
| 90 | 16 | NO SOURCE | 159 | Marzieh Ayati before this work began, from a published cohort of 159 patients. |
| 91 | 16 | MATCH | 165 | Experiment 2 uses the CoPheeMap release of the data of the same study (Shi, 2024), which distributes phosphosite, protein and RNA-seq measurements for 165 tumor and 165 adjacent normal sampl |
| 92 | 16 | MATCH | 165 | Experiment 2 uses the CoPheeMap release of the data of the same study (Shi, 2024), which distributes phosphosite, protein and RNA-seq measurements for 165 tumor and 165 adjacent normal sampl |
| 115 | 21 | MATCH | 165 | Experiment 2 builds a pair of graphs from the CoPheeMap release of a hepatocellular carcinoma cohort of 165 tumor and 165 adjacent normal samples. |
| 116 | 21 | MATCH | 165 | Experiment 2 builds a pair of graphs from the CoPheeMap release of a hepatocellular carcinoma cohort of 165 tumor and 165 adjacent normal samples. |
| 252 | 28 | MATCH | 18 | The dataset is a processed subset of 18 tumor and 18 matched adjacent non-tumor samples from Gao et al. |
| 253 | 28 | MATCH | 18 | The dataset is a processed subset of 18 tumor and 18 matched adjacent non-tumor samples from Gao et al. |
| 254 | 28 | MATCH | 159 | The published cohort is 159 patients, so the eighteen pairs here are a subset of it and not the whole study. |
| 255 | 28 | MATCH | 18 | The published cohort is 159 patients, so the eighteen pairs here are a subset of it and not the whole study. |
| 281 | 29 | MATCH | 111 | Pairing. Normal and tumor sample labels never coincide, but column *i* of the normal table and column *i* of the tumor table differ by exactly one in every case, for example 111 and 112, and |
| 282 | 29 | MATCH | 112 | Pairing. Normal and tumor sample labels never coincide, but column *i* of the normal table and column *i* of the tumor table differ by exactly one in every case, for example 111 and 112, and |
| 283 | 29 | MATCH | 165 | This reads as one patient per pair, giving 165 pairs. |
| 469 | 39 | NO SOURCE | 250 | An earlier count of 250 phosphatases, reported by a previous student, is not reproducible from this file. |
| 499 | 41 | NO SOURCE | 2e-11 | The block-wise correlation computation of Section 3.5.1 was verified against the pairwise implementation used before it, on the Experiment 1 workbook at the 80th percentile: it reproduces th |
| 579 | 47 | MATCH | 32 | Figure 4.2. Per-dimension correlation between seeds 42 and 7 under the configurations of Table 4.1, as overlaid strips of 32 points. |
| 704 | 58 | MATCH | 1,407 | Held-out accuracy is measured separately by five-fold cross-validation over the 1,407 known pairs whose site is measured and whose kinase is in the strict set, split by pair with a fixed see |
| 705 | 58 | MATCH | 299 | Held-out accuracy is measured separately by five-fold cross-validation over the 1,407 known pairs whose site is measured and whose kinase is in the strict set, split by pair with a fixed see |
| 706 | 58 | MATCH | 5 | Held-out accuracy is measured separately by five-fold cross-validation over the 1,407 known pairs whose site is measured and whose kinase is in the strict set, split by pair with a fixed see |
| 770 | 65 | MATCH | 165 | A paired t test over the 165 inferred pairs (Section 3.3.2) is run on the same sites as a check on the unpaired result. |
| 1018 | 79 | MATCH | 32,523 | 32,523 nodes shared by both, 2,126,905 shared edges, and 1,703,156 normal and 1,703,157 tumor co-phosphorylation edges, overlapping in 13.1% of their site pairs. |
| 1019 | 79 | MATCH | 2,126,905 | 32,523 nodes shared by both, 2,126,905 shared edges, and 1,703,156 normal and 1,703,157 tumor co-phosphorylation edges, overlapping in 13.1% of their site pairs. |
| 1020 | 79 | MATCH | 1,703,156 | 32,523 nodes shared by both, 2,126,905 shared edges, and 1,703,156 normal and 1,703,157 tumor co-phosphorylation edges, overlapping in 13.1% of their site pairs. |
| 1021 | 79 | MATCH | 1,703,157 | 32,523 nodes shared by both, 2,126,905 shared edges, and 1,703,156 normal and 1,703,157 tumor co-phosphorylation edges, overlapping in 13.1% of their site pairs. |
| 1022 | 79 | MATCH | 13.1% | 32,523 nodes shared by both, 2,126,905 shared edges, and 1,703,156 normal and 1,703,157 tumor co-phosphorylation edges, overlapping in 13.1% of their site pairs. |
| 1565 | 92 | MATCH | 165 | The paired t test over the 165 inferred pairs gives 1,850 differential sites; |
| 1566 | 92 | MATCH | 1,850 | The paired t test over the 165 inferred pairs gives 1,850 differential sites; |
| 1768 | 105 | MATCH | 299 | At SQSTM1 S272 the pair-only model ranks CDKL5 third of 299 in tumor and fifth in normal, the site rises 1.58 log2 units in tumor, RokaiXplorer gives CDKL5 the highest activity of any kinase |
| 1769 | 105 | MATCH | 1.58 | At SQSTM1 S272 the pair-only model ranks CDKL5 third of 299 in tumor and fifth in normal, the site rises 1.58 log2 units in tumor, RokaiXplorer gives CDKL5 the highest activity of any kinase |
| 1794 | 107 | MATCH | 165 | The pairing is inferred. The 165 normal and tumor samples pair one to one by their numbering, and a paired test gives the same differential set as the unpaired one, 1,850 against 1,854 sites |
| 1795 | 107 | MATCH | 1,850 | The pairing is inferred. The 165 normal and tumor samples pair one to one by their numbering, and a paired test gives the same differential set as the unpaired one, 1,850 against 1,854 sites |
| 1796 | 107 | MATCH | 1,854 | The pairing is inferred. The 165 normal and tumor samples pair one to one by their numbering, and a paired test gives the same differential set as the unpaired one, 1,850 against 1,854 sites |
| 1797 | 107 | MATCH | 18 | (2019), Experiment 1 on a processed subset of 18 tumor and 18 adjacent samples and Experiment 2 on the full CoPheeMap release. |
| 1798 | 107 | MATCH | 18 | (2019), Experiment 1 on a processed subset of 18 tumor and 18 adjacent samples and Experiment 2 on the full CoPheeMap release. |
| 1811 | 110 | MATCH | 95.8 | The degree-preserving null reproduces 95.8 to 96.2% of trial ranks exactly and 100% of the one biologically coherent cluster, the popularity baseline beats every model, and kinase identity e |
| 1812 | 110 | MATCH | 96.2% | The degree-preserving null reproduces 95.8 to 96.2% of trial ranks exactly and 100% of the one biologically coherent cluster, the popularity baseline beats every model, and kinase identity e |
| 1813 | 110 | MATCH | 100% | The degree-preserving null reproduces 95.8 to 96.2% of trial ranks exactly and 100% of the one biologically coherent cluster, the popularity baseline beats every model, and kinase identity e |
| 1814 | 110 | MATCH | 99.97% | The degree-preserving null reproduces 95.8 to 96.2% of trial ranks exactly and 100% of the one biologically coherent cluster, the popularity baseline beats every model, and kinase identity e |
| 1827 | 111 | MATCH | 1,854 | Separately, 1,854 differential phosphosites, computed from the measurements alone and unchanged by pairing, are the deliverable least dependent on any modeling choice. |
| 1833 | 111 | NO SOURCE | 0.0009 | A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32 dimensions reproducible, a seed con |
| 1834 | 111 | NO SOURCE | 1.0000 | A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32 dimensions reproducible, a seed con |
| 1835 | 111 | MATCH | 32 | A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32 dimensions reproducible, a seed con |
| 1836 | 111 | MATCH | 32 | A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32 dimensions reproducible, a seed con |
| 1837 | 111 | MATCH | 7 | A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32 dimensions reproducible, a seed con |
| 1838 | 111 | MATCH | 15 | A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32 dimensions reproducible, a seed con |
| 2541 | 2 | MATCH | 90% | Almost 90% of the phosphosites with an assigned kinase are assigned to the top 20% of kinases (Needham et al., 2019), and roughly one hundred and fifty human kinases have no known substrate  |
| 2542 | 2 | MATCH | 20% | Almost 90% of the phosphosites with an assigned kinase are assigned to the top 20% of kinases (Needham et al., 2019), and roughly one hundred and fifty human kinases have no known substrate  |
| 2543 | 2 | NO SOURCE | 150 | Almost 90% of the phosphosites with an assigned kinase are assigned to the top 20% of kinases (Needham et al., 2019), and roughly one hundred and fifty human kinases have no known substrate  |

## Rows added (new wording)

| ID | Page | Status | Value | Sentence | Source | Value in source |
|---:|---:|---|---|---|---|---|
| 2639 | 2 | NO SOURCE | 80% | About 80% of annotated phosphosites are attributed to just 20% of kinases, and about 150 kinases have no known substrate (Maier et al., 2025). | `` |  |
| 2640 | 2 | NO SOURCE | 20% | About 80% of annotated phosphosites are attributed to just 20% of kinases, and about 150 kinases have no known substrate (Maier et al., 2025). | `` |  |
| 2641 | 2 | NO SOURCE | 150 | About 80% of annotated phosphosites are attributed to just 20% of kinases, and about 150 kinases have no known substrate (Maier et al., 2025). | `` |  |
| 2642 | 3 | MATCH | 165 | It is a common and lethal cancer, its signaling biology is actively studied and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor a | `data/processed/copheemap/extracted/copheemap_hcc/HCC_phospho` | CoPheeMap phospho normal samples tumor samples |
| 2643 | 3 | MATCH | 165 | It is a common and lethal cancer, its signaling biology is actively studied and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor a | `data/processed/copheemap/extracted/copheemap_hcc/HCC_phospho` | CoPheeMap phospho normal samples tumor samples |
| 2644 | 3 | MATCH | 18 | It is a common and lethal cancer, its signaling biology is actively studied and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor a | `scripts/rokai/data/phospho_metadata.csv` | 18 Control_* columns of 36 sample columns |
| 2645 | 3 | MATCH | 18 | It is a common and lethal cancer, its signaling biology is actively studied and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor a | `scripts/rokai/data/phospho_metadata.csv` | 18 Control_* columns of 36 sample columns |
| 2646 | 9 | NO SOURCE | 80% | (2025) report that about 80% of annotated phosphosites are attributed to just 20% of kinases and that about 150 kinases have no known substrate. | `` |  |
| 2647 | 9 | NO SOURCE | 20% | (2025) report that about 80% of annotated phosphosites are attributed to just 20% of kinases and that about 150 kinases have no known substrate. | `` |  |
| 2648 | 9 | NO SOURCE | 150 | (2025) report that about 80% of annotated phosphosites are attributed to just 20% of kinases and that about 150 kinases have no known substrate. | `` |  |
| 2649 | 16 | MATCH | 18 | The liver cancer measurements of Experiment 1 provide protein and phosphoprotein abundance for 18 tumor and 18 adjacent non-tumor samples of hepatocellular carcinoma. | `scripts/rokai/data/phospho_metadata.csv` | 18 Control_* columns of 36 sample columns |
| 2650 | 16 | MATCH | 18 | The liver cancer measurements of Experiment 1 provide protein and phosphoprotein abundance for 18 tumor and 18 adjacent non-tumor samples of hepatocellular carcinoma. | `scripts/rokai/data/phospho_metadata.csv` | 18 Control_* columns of 36 sample columns |
| 2651 | 16 | NO SOURCE | 159 | (2019), an integrated proteogenomic characterization of HBV-related hepatocellular carcinoma that comprises 159 patients. | `` |  |
| 2652 | 16 | MATCH | 165 | Experiment 2 uses the CoPheeMap release (Shi, 2024), which its record attributes to the same study and which distributes phosphosite and protein measurements for 165 tumo | `data/processed/copheemap/extracted/copheemap_hcc/HCC_proteom` | CoPheeMap protein normal samples tumor samples |
| 2653 | 16 | MATCH | 165 | Experiment 2 uses the CoPheeMap release (Shi, 2024), which its record attributes to the same study and which distributes phosphosite and protein measurements for 165 tumo | `data/processed/copheemap/extracted/copheemap_hcc/HCC_proteom` | CoPheeMap protein normal samples tumor samples |
| 2654 | 16 | MATCH | 159 | Experiment 2 uses the CoPheeMap release (Shi, 2024), which its record attributes to the same study and which distributes phosphosite and protein measurements for 165 tumo | `data/processed/copheemap/extracted/copheemap_hcc/HCC_RNAseq_` | CoPheeMap rna normal samples tumor samples |
| 2655 | 21 | MATCH | 165 | Experiment 2 builds a pair of graphs from the CoPheeMap release of a hepatocellular carcinoma cohort of 165 tumor and 165 normal samples. | `data/processed/copheemap/extracted/copheemap_hcc/HCC_phospho` | CoPheeMap phospho normal samples tumor samples |
| 2656 | 21 | MATCH | 165 | Experiment 2 builds a pair of graphs from the CoPheeMap release of a hepatocellular carcinoma cohort of 165 tumor and 165 normal samples. | `data/processed/copheemap/extracted/copheemap_hcc/HCC_phospho` | CoPheeMap phospho normal samples tumor samples |
| 2657 | 28 | MATCH | 18 | Marzieh Ayati, who selected and preprocessed the data before this work began and identified it as a subset of 18 tumor and 18 adjacent non-tumor samples from Gao et al. | `scripts/rokai/data/phospho_metadata.csv` | 18 Control_* columns of 36 sample columns |
| 2658 | 28 | MATCH | 18 | Marzieh Ayati, who selected and preprocessed the data before this work began and identified it as a subset of 18 tumor and 18 adjacent non-tumor samples from Gao et al. | `scripts/rokai/data/phospho_metadata.csv` | 18 Control_* columns of 36 sample columns |
| 2659 | 28 | MATCH | 165 | The phosphosite and protein tables each hold 165 tumor and 165 normal samples, as separate Normal and Tumor tables. | `data/processed/copheemap/extracted/copheemap_hcc/HCC_proteom` | CoPheeMap protein normal samples tumor samples |
| 2660 | 28 | MATCH | 165 | The phosphosite and protein tables each hold 165 tumor and 165 normal samples, as separate Normal and Tumor tables. | `data/processed/copheemap/extracted/copheemap_hcc/HCC_proteom` | CoPheeMap protein normal samples tumor samples |
| 2661 | 28 | MATCH | 159 | The RNA-seq tables hold 159 samples per condition, the patient count published by Gao et al. | `data/processed/copheemap/extracted/copheemap_hcc/HCC_RNAseq_` | CoPheeMap rna normal samples tumor samples |
| 2662 | 28 | MATCH | 159 | (2019), and all 159 labels are among the 165; the files do not explain the difference. | `thesis/analysis/out/copheemap_sample_labels.txt` | RNA-seq labels among them 159 of 159; 165 phosphosite and protein labels per con |
| 2663 | 28 | MATCH | 165 | (2019), and all 159 labels are among the 165; the files do not explain the difference. | `thesis/analysis/out/copheemap_sample_labels.txt` | RNA-seq labels among them 159 of 159; 165 phosphosite and protein labels per con |
| 2664 | 29 | MATCH | 111 | Column *i* of the normal table and column *i* of the tumor table carry labels that differ by one, for example 111 and 112, in the phosphosite, protein and RNA-seq tables. | `data/processed/copheemap/extracted/copheemap_hcc/HCC_phospho` | first Normal column 111, first Tumor column 112 |
| 2665 | 29 | MATCH | 112 | Column *i* of the normal table and column *i* of the tumor table carry labels that differ by one, for example 111 and 112, in the phosphosite, protein and RNA-seq tables. | `data/processed/copheemap/extracted/copheemap_hcc/HCC_phospho` | first Normal column 111, first Tumor column 112 |
| 2666 | 41 | MATCH | 2e-11 | The block-wise correlation computation of Section 3.5.1 was verified against the pairwise implementation used before it, on the Experiment 1 workbook at the 80th percenti | `thesis/analysis/out/verify_blockwise_corr.txt` | max \|dw\| 3.05e-13 and 1.79e-11 |
| 2667 | 41 | MATCH | 1.79e-11 | The block-wise correlation computation of Section 3.5.1 was verified against the pairwise implementation used before it, on the Experiment 1 workbook at the 80th percenti | `thesis/analysis/out/verify_blockwise_corr.txt` | max \|dw\| 3.05e-13 and 1.79e-11 |
| 2668 | 46 | MATCH | 42 | The statistic is the per-dimension absolute correlation between the embeddings produced under seeds 42 and 7, so 1.0 means the dimension is reproducible. | `thesis/analysis/out/spectral_repair_build_a.txt:6` | Statistic: per-dimension \|corr\| between seeds 42 and 7 |
| 2669 | 46 | MATCH | 7 | The statistic is the per-dimension absolute correlation between the embeddings produced under seeds 42 and 7, so 1.0 means the dimension is reproducible. | `thesis/analysis/out/spectral_repair_build_a.txt:6` | Statistic: per-dimension \|corr\| between seeds 42 and 7 |
| 2670 | 47 | MATCH | 42 | Figure 4.2. Per-dimension correlation between seeds 42 and 7 under the five configurations of Table 4.1, one row of 32 cells per configuration. | `thesis/analysis/out/spectral_repair_build_a.txt:6` | Statistic: per-dimension \|corr\| between seeds 42 and 7 |
| 2671 | 47 | MATCH | 32 | Figure 4.2. Per-dimension correlation between seeds 42 and 7 under the five configurations of Table 4.1, one row of 32 cells per configuration. | `thesis/figures/fig_4_2_seedcorr.csv` | Table 4.1 build B repair median correlation dimensions above 0.9 |
| 2672 | 58 | MATCH | 1,407 | Held-out accuracy is measured separately by five-fold cross-validation over the 1,407 known pairs whose site is measured and whose kinase is in the strict set, split by p | `thesis/analysis/out/heldout_cv_summary.txt:1` | 5-fold CV by pair, seed 20261112; 1,407 PSP pairs (measured site, strict kinase) |
| 2673 | 58 | MATCH | 299 | Held-out accuracy is measured separately by five-fold cross-validation over the 1,407 known pairs whose site is measured and whose kinase is in the strict set, split by p | `outputs_v5/kinase_report.csv` | 299 rows |
| 2674 | 58 | MATCH | 5 | Held-out accuracy is measured separately by five-fold cross-validation over the 1,407 known pairs whose site is measured and whose kinase is in the strict set, split by p | `thesis/analysis/heldout_cv.py` | KFold n_splits=5 |
| 2675 | 79 | MATCH | 32,523 | 32,523 nodes shared by both, 2,126,905 shared edges and 1,703,156 normal and 1,703,157 tumor co-phosphorylation edges, overlapping in 13.1% of their site pairs. | `outputs_v3/graph/copheemap_nodes.csv.gz` | Experiment 2 nodes total shared node set |
| 2676 | 79 | MATCH | 2,126,905 | 32,523 nodes shared by both, 2,126,905 shared edges and 1,703,156 normal and 1,703,157 tumor co-phosphorylation edges, overlapping in 13.1% of their site pairs. | `outputs_v3/graph/copheemap_edges.csv.gz` | shared subtotal edges shared by both graphs |
| 2677 | 79 | MATCH | 1,703,156 | 32,523 nodes shared by both, 2,126,905 shared edges and 1,703,156 normal and 1,703,157 tumor co-phosphorylation edges, overlapping in 13.1% of their site pairs. | `outputs_v3/graph/copheemap_meta.json:28` | "edges": 1703156 |
| 2678 | 79 | MATCH | 1,703,157 | 32,523 nodes shared by both, 2,126,905 shared edges and 1,703,156 normal and 1,703,157 tumor co-phosphorylation edges, overlapping in 13.1% of their site pairs. | `outputs_v3/graph/copheemap_meta.json:32` | "edges": 1703157 |
| 2679 | 79 | MATCH | 13.1% | 32,523 nodes shared by both, 2,126,905 shared edges and 1,703,156 normal and 1,703,157 tumor co-phosphorylation edges, overlapping in 13.1% of their site pairs. | `outputs_v3/edge_rules/edge_rule_table.csv` | p98 shared 395,623; jaccard 0.1310 |
| 2680 | 92 | MATCH | 1,850 | The paired t test that matches columns by position gives 1,850 differential sites; | `outputs_v3/diffsites/paired_report.txt:13` | differential (BH < 0.05, \|log2FC\| >= 1): Welch 1,854, paired 1,850 |
| 2681 | 105 | MATCH | 299 | At SQSTM1 S272 the pair-only model ranks CDKL5 third of 299 in tumor and fifth in normal, the site rises 1.58 log2 units in tumor, RokaiXplorer gives CDKL5 the highest ac | `outputs_v3/kinase_expression/kinase_expression_report.txt:1` | Kinase expression, Tumor vs Normal (Welch, BH), 299 Test 2 kinases |
| 2682 | 105 | MATCH | 1.58 | At SQSTM1 S272 the pair-only model ranks CDKL5 third of 299 in tumor and fifth in normal, the site rises 1.58 log2 units in tumor, RokaiXplorer gives CDKL5 the highest ac | `outputs_v3/diffsites/diffsites_all.csv` | SQSTM1 S272 up log2 units adjusted p |
| 2683 | 107 | MATCH | 165 | The sample correspondence is not documented. The 165 normal and 165 tumor samples can be matched by the numbering of their labels, and a test using that match gives nearl | `data/processed/copheemap/extracted/copheemap_hcc/HCC_phospho` | CoPheeMap phospho normal samples tumor samples |
| 2684 | 107 | MATCH | 165 | The sample correspondence is not documented. The 165 normal and 165 tumor samples can be matched by the numbering of their labels, and a test using that match gives nearl | `data/processed/copheemap/extracted/copheemap_hcc/HCC_phospho` | CoPheeMap phospho normal samples tumor samples |
| 2685 | 107 | MATCH | 1,850 | The sample correspondence is not documented. The 165 normal and 165 tumor samples can be matched by the numbering of their labels, and a test using that match gives nearl | `outputs_v3/diffsites/paired_report.txt:13` | differential (BH < 0.05, \|log2FC\| >= 1): Welch 1,854, paired 1,850 |
| 2686 | 107 | MATCH | 1,854 | The sample correspondence is not documented. The 165 normal and 165 tumor samples can be matched by the numbering of their labels, and a test using that match gives nearl | `outputs_v3/diffsites/paired_report.txt:13` | differential (BH < 0.05, \|log2FC\| >= 1): Welch 1,854, paired 1,850 |
| 2687 | 107 | MATCH | 18 | The data come from one study. Experiment 1 uses a workbook of 18 tumor and 18 adjacent non-tumor samples provided by Dr. | `scripts/rokai/data/phospho_metadata.csv` | 18 Control_* columns of 36 sample columns |
| 2688 | 107 | MATCH | 18 | The data come from one study. Experiment 1 uses a workbook of 18 tumor and 18 adjacent non-tumor samples provided by Dr. | `scripts/rokai/data/phospho_metadata.csv` | 18 Control_* columns of 36 sample columns |
| 2689 | 110 | MATCH | 95.8 | The degree-preserving null reproduces 95.8 to 96.2% of trial ranks exactly and 100% of the one biologically coherent cluster, the popularity baseline beats every model an | `thesis/analysis/out/null_compare.csv` | identical ranks null reproduces trial ranks |
| 2690 | 110 | MATCH | 96.2% | The degree-preserving null reproduces 95.8 to 96.2% of trial ranks exactly and 100% of the one biologically coherent cluster, the popularity baseline beats every model an | `thesis/analysis/out/null_compare.csv` | identical ranks null reproduces trial ranks |
| 2691 | 110 | MATCH | 100% | The degree-preserving null reproduces 95.8 to 96.2% of trial ranks exactly and 100% of the one biologically coherent cluster, the popularity baseline beats every model an | `thesis/analysis/out/null_casestudy.txt` | null_reproduces_pct 100.0 for IRAK4, MLKL, RIPK1, RIPK3, TRPM7 |
| 2692 | 110 | MATCH | 99.97% | The degree-preserving null reproduces 95.8 to 96.2% of trial ranks exactly and 100% of the one biologically coherent cluster, the popularity baseline beats every model an | `thesis/analysis/out/relational_only/degree_rank.txt; popular` | parity baseline median 25.0; Spearman -0.9995; eta squared 0.9997; n_sites 3228 |
| 2693 | 111 | MATCH | 1,854 | Separately, 1,854 differential phosphosites, computed from the measurements alone and almost unchanged by matching columns, are the deliverable least dependent on any mod | `outputs_v3/diffsites/paired_report.txt:13` | differential (BH < 0.05, \|log2FC\| >= 1): Welch 1,854, paired 1,850 |
| 2694 | 111 | MATCH | 0.0009 | A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32 dimensions repr | `thesis/analysis/out/spectral_repair_build_a.txt:8` | 33 vectors, drop 1 (original): median 0.0009; 2 of 32 above 0.9 |
| 2695 | 111 | MATCH | 1.0000 | A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32 dimensions repr | `thesis/analysis/out/spectral_repair_build_a.txt:8` | 33 vectors, drop 1 (original): median 0.0009; 2 of 32 above 0.9 |
| 2696 | 111 | MATCH | 32 | A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32 dimensions repr | `thesis/analysis/out/spectral_repair_build_a.txt:8` | 33 vectors, drop 1 (original): median 0.0009; 2 of 32 above 0.9 |
| 2697 | 111 | MATCH | 32 | A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32 dimensions repr | `thesis/analysis/out/spectral_repair_build_a.txt:8` | 33 vectors, drop 1 (original): median 0.0009; 2 of 32 above 0.9 |
| 2698 | 111 | MATCH | 7 | A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32 dimensions repr | `outputs_v4/smoke/smoke_report.txt:5` | v3 spectrum: 15 components, so the repair drops the 15 smallest of the returned  |
| 2699 | 111 | MATCH | 15 | A diagnosis and repair of the spectral embedding's null-space defect, with per-dimension across-seed correlation raised from 0.0009 to 1.0000 and 32 of 32 dimensions repr | `outputs_v4/smoke/smoke_report.txt:5` | v3 spectrum: 15 components, so the repair drops the 15 smallest of the returned  |

## Same sentence, new status

| ID | Page | Value | Before | After | Sentence |
|---:|---:|---|---|---|---|
| 53 | 5 | 0.0009 | NO SOURCE | MATCH | The repair raises the per-dimension across-seed correlation from a median of 0.0009 to 1.0000 with all thirty-two dimensions reproducible, and the seed control is zero fo |
| 54 | 5 | 1.0000 | NO SOURCE | MATCH | The repair raises the per-dimension across-seed correlation from a median of 0.0009 to 1.0000 with all thirty-two dimensions reproducible, and the seed control is zero fo |
| 534 | 46 | 19,358 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 |
| 535 | 46 | 29 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 |
| 536 | 46 | 33 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Configuration: 33 vectors, drop 1 (original) |
| 537 | 46 | 1 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Configuration: 33 vectors, drop 1 (original) |
| 538 | 46 | 0.0009 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Median correlation: 0.0009 |
| 539 | 46 | 2 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 2 of 32 |
| 540 | 46 | 32 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 2 of 32 |
| 541 | 46 | 19,358 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 |
| 542 | 46 | 29 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 |
| 543 | 46 | 33 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Configuration: C + 33 vectors, drop 1 |
| 544 | 46 | 1 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Configuration: C + 33 vectors, drop 1 |
| 545 | 46 | 1.0000 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Median correlation: 1.0000 |
| 546 | 46 | 21 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 21 of 32 |
| 547 | 46 | 32 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 21 of 32 |
| 548 | 46 | 19,358 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 |
| 549 | 46 | 29 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Build: A, 19,358 edge-bearing nodes, C = 29 |
| 550 | 46 | 33 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Configuration: C + 33 vectors, drop all C (the repair) |
| 551 | 46 | 1.0000 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Median correlation: 1.0000 |
| 552 | 46 | 32 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 32 of 32 |
| 553 | 46 | 32 | NO SOURCE | MATCH | Table 4.1 \| A, 19,358 edge-bearing nodes, C = 29 \| Dimensions above 0.9: 32 of 32 |
| 570 | 47 | 0.0009 | NO SOURCE | MATCH | With four the solver has almost no room and returns a different basis for each starting vector, which is the 0.0009. |
| 1702 | 99 | 0.0009 | NO SOURCE | MATCH | Requesting a buffer of eigenvectors above the null space raises the median across-seed per-dimension correlation from 0.0009 to 1.0000 but leaves only 21 of 32 dimensions |
| 1703 | 99 | 1.0000 | NO SOURCE | MATCH | Requesting a buffer of eigenvectors above the null space raises the median across-seed per-dimension correlation from 0.0009 to 1.0000 but leaves only 21 of 32 dimensions |
| 1704 | 99 | 21 | NO SOURCE | MATCH | Requesting a buffer of eigenvectors above the null space raises the median across-seed per-dimension correlation from 0.0009 to 1.0000 but leaves only 21 of 32 dimensions |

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
