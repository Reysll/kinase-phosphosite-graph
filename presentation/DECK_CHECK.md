# Defense deck check against the thesis

Every number and named result on the slides and in the speaker notes, checked against the built thesis (HEAD 050f1a5, `thesis/build/thesis.pdf`) and `thesis/audit/CLAIMS.csv`. Page is the printed thesis page of the matching sentence (negative numbers are front-matter pages). The CLAIMS.csv column gives the ledger status of that value on that page; "no ledger row" means the value sits in a table or in prose the ledger does not record as a number.

This is the check of the deck as it stood before the fixes (commit 1f13aec). Every DIFFERENT row is fixed with the thesis value or wording; in none of them is the deck value the correct one. NOT IN THESIS rows are either arithmetic on thesis values, values verified in `outputs_v5/kinase_report.csv`, or values the thesis does not state, which are removed.

| Status | Rows |
|---|---:|
| MATCH | 241 |
| DIFFERENT | 4 |
| NOT IN THESIS | 13 |
| Total | 258 |

| Slide | Deck value | Thesis value | Page | Status | Note |
|---:|---|---|---:|---|---|
| 1 | December 2026 | degree date December 2026 (Vita) | 149 | no ledger row | NOT IN THESIS | defense date, not a thesis result |
| 1 | 30 minutes |  |  |  | NOT IN THESIS | talk length, not a result |
| 3 | roughly five hundred kinases | roughly five hundred protein kinases | 1 | no ledger row | MATCH |  |
| 3 | hundreds of thousands of sites | hundreds of thousands | 1 | no ledger row | MATCH |  |
| 3 | NPM1 S70 as an example name | focus site NPM1 S70 | 90 | no ledger row | MATCH |  |
| 3 | position 70 of NPM1 | S70 | 90 | no ledger row | MATCH | 70 |
| 4 | 908 of 13,051 sites have a known kinase | 908 of 13,051 | 31 | MATCH | MATCH |  |
| 4 | 7.0% of sites |  |  |  | NOT IN THESIS | arithmetic: 908 / 13,051 = 6.96% |
| 4 | doughnut 908 / 12,143 | 908 of 13,051 | 31 | MATCH | MATCH | chart values |
| 4 | histogram 5 / 103 / 94 / 40 / 31 / 26 |  |  |  | NOT IN THESIS | verified in outputs_v5/kinase_report.csv (n_psp_substrates) |
| 4 | 299 ranked kinases | 299 | 63 | MATCH | MATCH |  |
| 4 | 108 / 94 / 97 by group | 108 poor, 94 average, 97 rich | 63 | MATCH | MATCH |  |
| 4 | poor 5 or fewer, average 6 to 20, rich over 20 | five or fewer / six to twenty / above twenty | 56 | no ledger row | MATCH |  |
| 4 | half have 10 or fewer known sites |  |  |  | NOT IN THESIS | verified in outputs_v5/kinase_report.csv: median 10, 157 of 299 at 10 or fewer |
| 4 | CDK1 has 693 known sites |  |  |  | NOT IN THESIS | verified in outputs_v5/kinase_report.csv: CDK1 693 |
| 4 | histogram bins 0, 1-5, 6-20, 21-50, 51-100, over 100 |  |  |  | NOT IN THESIS | bin edges of the histogram above, outputs_v5/kinase_report.csv; 12143 = 13051 - 908 |
| 5 | 330 samples | 330 samples | 30 | MATCH | MATCH |  |
| 5 | 165 tumor and 165 normal samples | 165 tumor and 165 normal | 3 | MATCH | MATCH |  |
| 5 | 57,919 phosphosites measured | 57,919 rows | 30 | MATCH | MATCH |  |
| 5 | 63% of cells missing | 63% missing | 30 | MATCH | MATCH |  |
| 5 | protein table 11,175 genes | 11,175 genes | 30 | MATCH | MATCH |  |
| 5 | RNA table 17,733 genes | 17,733 (17,734 normal, 17,733 tumor) | 27 | MATCH | MATCH | Table 3.4 gives 17,734 normal and 17,733 tumor |
| 6 | 165 tumor and 165 normal samples | 165 / 165 | 3 | MATCH | MATCH |  |
| 6 | 14,596 kinase-site pairs | 14,596 | 5 | MATCH | MATCH |  |
| 6 | 435 kinases | 435 | 53 | MATCH | MATCH |  |
| 6 | STRING confidence above 700 | above 700 | 28 | MATCH | MATCH |  |
| 7 | 57,919 rows | 57,919 | 30 | MATCH | MATCH |  |
| 7 | 13,132 kept | 13,132 | 31 | MATCH | MATCH |  |
| 7 | measured in at least 70% of samples | 70% of 330 | 30 | MATCH | MATCH |  |
| 7 | 330 samples | 330 | 30 | MATCH | MATCH |  |
| 7 | other rules change it by at most 15 sites | at most 15 sites | 30 | MATCH | MATCH |  |
| 7 | 13,051 placed sites | 13,051 | 31 | MATCH | MATCH |  |
| 7 | 908 with a known kinase | 908 | 31 | MATCH | MATCH |  |
| 7 | 435 named in PhosphoSitePlus, all used for training | 435 | 61 | MATCH | MATCH |  |
| 7 | 299 ranked | 299 | 61 | MATCH | MATCH |  |
| 8 | 32,523 nodes | 32,523 | 81 | MATCH | MATCH |  |
| 8 | 22,445 sites | 22,445 | 54 | MATCH | MATCH |  |
| 8 | 10,078 proteins | 10,078 | 32 | MATCH | MATCH |  |
| 8 | about 2.1 million shared edges | 2,126,905 | 81 | MATCH | MATCH | rounded |
| 8 | about 1.7 million co-phosphorylation edges | about 1.7 million | 34 | MATCH | MATCH |  |
| 9 | 165 normal / 165 tumor samples | 165 / 165 | 34 | MATCH | MATCH |  |
| 9 | 1.7 million edges per graph | about 1.7 million | 34 | MATCH | MATCH |  |
| 9 | 85 million site pairs | 85,157,775 | 5 | MATCH | MATCH | rounded |
| 9 | 98th percentile | 98th percentile per sign | 43 | no ledger row | MATCH |  |
| 9 | strongest 2% in each direction | 98th percentile per sign | 43 | no ledger row | MATCH |  |
| 9 | at the 99th, about 1,000 sites lose every edge | about a thousand sites | 34 | no ledger row | MATCH |  |
| 9 | 13.1% of co-phosphorylation edges shared | 13.1% | 43 | no ledger row | MATCH |  |
| 9 | same order as in the first experiment | same order as Experiment 1 | 34 | no ledger row | MATCH | wording: Experiment 1 is used before it is defined |
| 9 | 13% shared | 13.1% | 43 | no ledger row | MATCH | 13 |
| 10 | 18 tumor and 18 adjacent samples (36) | 18 tumor and 18 adjacent | 18 | MATCH | MATCH |  |
| 10 | Experiment 1 baseline median 25 vs model 74 | 25.0 against 74.0 | 100 | MATCH | MATCH |  |
| 10 | Experiment 1: 420 kinases | 420 | -17 | not in ledger (front matter) | MATCH |  |
| 10 | 415 scored | 415 | 54 | MATCH | MATCH |  |
| 10 | 6,894 trials | 6,894 | 72 | MATCH | MATCH |  |
| 10 | about 96% of rankings unchanged | 95.8 to 96.2% | 99 | MATCH | MATCH | rounded |
| 10 | Experiment 1's 25 set beside Experiment 2 ranks |  |  |  | DIFFERENT | flag: Experiment 1 popularity result compared with Experiment 2 ranks |
| 10 | Experiment 2 ranks among 299 | 299 | 61 | MATCH | MATCH |  |
| 12 | 330 samples | 330 | 113 | MATCH | MATCH |  |
| 12 | 32,523 nodes | 32,523 | 81 | MATCH | MATCH |  |
| 12 | 299 kinases ranked | 299 | 6 | MATCH | MATCH |  |
| 12 | known pairs at median rank 25 of 299 | 25 of 299 | -16 | not in ledger (front matter) | MATCH |  |
| 12 | 50 random networks | 50 | -16 | not in ledger (front matter) | MATCH |  |
| 12 | 23 kinases | 23 | -16 | not in ledger (front matter) | MATCH |  |
| 12 | three-feature model | three features | 53 | no ledger row | MATCH |  |
| 12 | full thesis abstract in the notes | abstract | -17 | not in ledger (front matter) | MATCH | copied from abstract.md |
| 13 | 32 numbers per node | 32 dimensions | 114 | MATCH | MATCH |  |
| 13 | 0 of 299 kinases change median rank (seed control) | 0 flagged of 299 | 97 | MATCH | MATCH |  |
| 13 | one site of 13,051 changes | one site of 13,051 | 112 | MATCH | MATCH |  |
| 14 | cosine weight +0.35 | 0.35 | 53 | MATCH | MATCH |  |
| 14 | motif weight +0.67 | 0.67 | 53 | MATCH | MATCH |  |
| 14 | flag weight -1.41 | -1.41 | 53 | MATCH | MATCH |  |
| 14 | ranking 1 to 299 | 1 to 299 | 61 | MATCH | MATCH |  |
| 15 | 99.3% kinase-only variance | 99.3% | 52 | MATCH | MATCH |  |
| 15 | pair part 0.4% | 0.4% | 52 | MATCH | MATCH |  |
| 15 | covariance 0.3% | 0.3% | 52 | MATCH | MATCH |  |
| 15 | 500-site sample of the cancer graph | 500-site sample | 6 | MATCH | MATCH |  |
| 15 | kinases in any top 10: 27 / 90 / 261 (cancer) | 27 / 90 / 261 | 82 | MATCH | MATCH | Table 5.5, cancer graph |
| 15 | 261 kinases reach some top 10 | 261 | 82 | MATCH | MATCH |  |
| 15 | known-pair median rank 63 / 32 / 25 (cancer) | 63 / 32 / 25 | 82 | MATCH | MATCH | Table 5.5, cancer graph |
| 15 | 1,407 known pairs | 1,407 | 81 | MATCH | MATCH |  |
| 15 | 13,051 sites | 13,051 | 82 | MATCH | MATCH |  |
| 15 | of 299 | 299 | 61 | MATCH | MATCH |  |
| 16 | 1,407 known pairs | 1,407 | 60 | MATCH | MATCH |  |
| 16 | five folds | five folds | 84 | no ledger row | MATCH |  |
| 16 | random median 150 | 150 | 82 | MATCH | MATCH |  |
| 16 | random top 10 3.3% | 3.3% | 82 | MATCH | MATCH |  |
| 16 | random top 20 6.7% | 6.7% | 82 | MATCH | MATCH |  |
| 16 | random MRR 0.021 | 0.021 | 84 | MATCH | MATCH |  |
| 16 | NPM1 S70 cancer top five CDK2, CDK1, CDK6, MTOR, CDK18 | same five | 90 | no ledger row | MATCH |  |
| 16 | 299 | 299 | 61 | MATCH | MATCH |  |
| 16 | 5 groups | five | 84 | no ledger row | MATCH |  |
| 16 | example: median 25 | 25 | 83 | MATCH | MATCH |  |
| 17 | CDKL5 at S272: normal 5, tumor 3 | 3 tumor, 5 normal | 106 | MATCH | MATCH |  |
| 17 | shift -2 at S272 |  |  |  | NOT IN THESIS | arithmetic: 3 - 5 |
| 17 | CDKL5 median shift -5 | -5 | 87 | MATCH | MATCH |  |
| 17 | 50 random networks | 50 | 62 | MATCH | MATCH |  |
| 17 | Holm-corrected z test | Holm | 62 | no ledger row | MATCH |  |
| 17 | seed control 0 of 299 | 0 of 299 | 97 | MATCH | MATCH |  |
| 17 | tumor vs normal median move 12 | 12 | 81 | MATCH | MATCH |  |
| 17 | 13,051 sites | 13,051 | 89 | MATCH | MATCH |  |
| 18 | held-out medians healthy 68 / 29 / 24 | 68 / 29 / 24 | 84 | MATCH | MATCH | Table 5.6 |
| 18 | held-out medians cancer 62 / 32 / 25 | 62 / 32 / 25 | 84 | MATCH | MATCH | Table 5.6 |
| 18 | random 150 | 150 | 83 | MATCH | MATCH |  |
| 18 | pair-only held-out top 10 26.9% / 24.3% | 26.9% / 24.3% | 84 | MATCH | MATCH |  |
| 18 | 45% in the top 20 | 44.6% (held out, both graphs) | 84 | MATCH | DIFFERENT | rounded in the deck; use 44.6% |
| 18 | groups healthy 102 / 44 / 22 | 102 / 44 / 22 | 85 | MATCH | MATCH |  |
| 18 | groups cancer 69 / 52 / 23 | 69 / 52 / 23 | 85 | MATCH | MATCH |  |
| 18 | rich 22 to 23 | 22 / 23 | 85 | MATCH | MATCH |  |
| 18 | held-out median equals training median | within one rank | 84 | no ledger row | MATCH |  |
| 18 | group sizes 23 / 119 / 1,265 | 23 / 119 / 1,265 | 85 | MATCH | MATCH |  |
| 18 | random 3.3% | 3.3% | 82 | MATCH | MATCH |  |
| 18 | 24 / 25 held out | 24 / 25 | 108 | MATCH | MATCH |  |
| 19 | 23 median shifts (chart) | Table 5.7, all 23 rows | 87 | MATCH | MATCH | checked row by row |
| 19 | 23 of 299 pass | 23 | 85 | MATCH | MATCH |  |
| 19 | 9 up in tumor, 14 down | 9 / 14 | 86 | MATCH | MATCH |  |
| 19 | margins 1 to 5 ranks | 1 to 5 | 6 | MATCH | MATCH |  |
| 19 | 8 of 108 poor, 10 of 94 average, 5 of 97 rich | 8 / 10 / 5 | 88 | MATCH | MATCH |  |
| 19 | 7.4% / 10.6% / 5.2% | 7.4 / 10.6 / 5.2% | 106 | MATCH | MATCH |  |
| 19 | other designs gave 60 and 5 candidates | 60 and 5 | 113 | MATCH | MATCH |  |
| 19 | 'the two earlier designs' |  |  |  | DIFFERENT | flag: 'earlier'; thesis says models that kept the kinase embedding as a feature |
| 19 | GAK median shift -9 | -9 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | MAP3K3 median shift +9 | +9 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | CDK16 median shift +8 | +8 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | TNIK median shift -9 | -9 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | FLT1 median shift +7 | +7 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | AAK1 median shift -6 | -6 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | FAM20C median shift -5 | -5 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | CSF1R median shift +17 | +17 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | PRKACB median shift +7 | +7 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | MAP4K5 median shift +6 | +6 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | AXL median shift +5 | +5 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | CSK median shift +5 | +5 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | ROCK1 median shift -4 | -4 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | RIPK2 median shift -3 | -3 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | EIF2AK2 median shift +3 | +3 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | PIK3C2A median shift +11 | +11 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | MAP3K11 median shift -6 | -6 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | FGR median shift +6 | +6 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | CDKL5 median shift -5 | -5 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | HCK median shift +5 | +5 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | PDK4 median shift +4 | +4 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | MAP3K1 median shift -3 | -3 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | DAPK3 median shift +2 | +2 (Table 5.7) | 87 | MATCH | MATCH |  |
| 19 | 50 nulls | 50 | 62 | MATCH | MATCH |  |
| 20 | CDK2, CDK1 first and second at NPM1 S70 | 1 and 2 | 90 | MATCH | MATCH |  |
| 20 | CSNK2A1 second at MCM2 S139 | 2 | 90 | MATCH | MATCH |  |
| 20 | first model: 17, 18 and 45 | 17, 18, 45 (embedding-feature, cancer) | 90 | MATCH | MATCH | Table 5.10 |
| 20 | S272 up 1.58 log2 | 1.58 | 94 | MATCH | MATCH |  |
| 20 | about three times as much |  |  |  | NOT IN THESIS | arithmetic: 2^1.58 |
| 20 | CDKL5 third in tumor, fifth in normal | 3 / 5 | 106 | MATCH | MATCH |  |
| 20 | highest RokaiXplorer activity +0.448 | +0.448 | 91 | MATCH | MATCH |  |
| 20 | 2024 study: CDKL5 phosphorylates p62 | T269 and S272 | 95 | no ledger row | MATCH |  |
| 20 | share two of five sites | two of five | 95 | no ledger row | MATCH |  |
| 20 | z 64.05 (CDK2), 63.94 (CDK1) | 64.05 / 63.94 | 91 | MATCH | MATCH |  |
| 20 | CSNK2A1 z 39.57 |  |  |  | NOT IN THESIS | not stated in the thesis |
| 20 | CDK1 protein up 1.43 log2 |  |  |  | NOT IN THESIS | not stated in the thesis |
| 20 | CDK1 RNA up 3.44 log2 |  |  |  | NOT IN THESIS | not stated in the thesis |
| 20 | dot plot of 9 known pairs | Table 5.10 ranks | 90 | no ledger row | MATCH | checked point by point |
| 20 | of 299 | 299 | 106 | MATCH | MATCH |  |
| 20 | CDKL5 one of 23 candidates | candidate | 87 | no ledger row | MATCH | 23 |
| 21 | about 96% of ranks kept | 95.8 to 96.2% | 99 | MATCH | MATCH | rounded |
| 21 | Experiment 1 data | 18 + 18 | 18 | MATCH | MATCH |  |
| 21 | four networks | four networks | -17 | not in ledger (front matter) | MATCH |  |
| 21 | 27 of 299 in any top 10 | 27 | 82 | MATCH | MATCH |  |
| 21 | Residual2Vec seed shift 65 against 80 | 65 / 80 | 97 | MATCH | MATCH |  |
| 21 | pathway nodes less site-specific | less site-specific | 96 | no ledger row | MATCH |  |
| 21 | 36 samples | 18 + 18 | 18 | MATCH | MATCH | 36 |
| 22 | margins 1 to 5 | 1 to 5 | 108 | MATCH | MATCH |  |
| 22 | no motif matrix for 56 of 299 | 56 | 96 | MATCH | MATCH |  |
| 22 | 'tumor-normal pairing ... inferred from numbering' | sample correspondence not documented | 109 | no ledger row | DIFFERENT | flag: 'paired'; thesis wording is that the correspondence is not documented |
| 23 | 32,523 nodes | 32,523 | 113 | MATCH | MATCH |  |
| 23 | median rank 25 of 299 | 25 of 299 | -16 | not in ledger (front matter) | MATCH |  |
| 23 | 23 candidate kinases | 23 | 85 | MATCH | MATCH |  |
| 23 | 1,854 differential sites | 1,854 | 6 | MATCH | MATCH | dropped in Part 2: no main slide introduces it |
| 24 | random median 150 | 150 | 82 | MATCH | MATCH |  |
| 24 | random 3.3% / 6.7% | 3.3 / 6.7% | 82 | MATCH | MATCH |  |
| 24 | random MRR 0.021 | 0.021 | 84 | MATCH | MATCH |  |
| 24 | 13,051 sites | 13,051 | 89 | MATCH | MATCH |  |
| 24 | 50 random networks | 50 | 62 | MATCH | MATCH |  |
| 24 | 299 | 299 | 61 | MATCH | MATCH |  |
| 24 | rank 1 = best; uniform 1 to 299; d below 0; 10 or 20 or better | 1 = best | 90 | MATCH | MATCH | 1 0 10 20 |
| 25 | seeds 1 to 50 | 1 to 50 | 62 | MATCH | MATCH |  |
| 25 | 32 beat all, 3 degenerate, 6 fail Holm, 23 candidates | 32 / 3 / 6 / 23 | 85 | MATCH | MATCH |  |
| 25 | Holm p below 0.05 | 0.05 | 62 | MATCH | MATCH |  |
| 25 | median /shift/ 3, null maximum 12 | 3 / 12 | 88 | MATCH | MATCH |  |
| 25 | one swap per edge | swaps = edge count | 57 | no ledger row | MATCH |  |
| 25 | 299 kinases | 299 | 6 | MATCH | MATCH |  |
| 26 | Table of 23 candidates | Table 5.7 | 87 | no ledger row | MATCH | all 23 rows checked |
| 26 | 0.000 means below 0.0005 | 0.0005 | 87 | MATCH | MATCH |  |
| 26 | margins 1 to 5 | 1 to 5 | 6 | MATCH | MATCH |  |
| 26 | 9 gain, 14 lose | 9 / 14 | 86 | MATCH | MATCH |  |
| 26 | GAK -9 60.3% margin 5 Holm 0.000 poor | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | MAP3K3 +9 36.3% margin 5 Holm 0.000 average | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | CDK16 +8 33.5% margin 5 Holm 0.000 poor | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | TNIK -9 57.0% margin 4 Holm 0.000 poor | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | FLT1 +7 35.2% margin 4 Holm 0.000 average | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | AAK1 -6 58.5% margin 4 Holm 0.000 poor | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | FAM20C -5 59.1% margin 4 Holm 0.000 average | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | CSF1R +17 39.9% margin 3 Holm 0.000 poor | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | PRKACB +7 35.8% margin 3 Holm 0.044 average | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | MAP4K5 +6 34.4% margin 3 Holm 0.000 poor | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | AXL +5 37.3% margin 3 Holm 0.000 average | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | CSK +5 41.0% margin 2 Holm 0.000 average | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | ROCK1 -4 56.4% margin 2 Holm 0.000 rich | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | RIPK2 -3 55.8% margin 2 Holm 0.000 average | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | EIF2AK2 +3 35.7% margin 2 Holm 0.000 rich | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | PIK3C2A +11 40.4% margin 1 Holm 0.027 poor | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | MAP3K11 -6 57.4% margin 1 Holm 0.000 average | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | FGR +6 36.9% margin 1 Holm 0.001 average | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | CDKL5 -5 56.0% margin 1 Holm 0.000 rich | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | HCK +5 37.1% margin 1 Holm 0.000 rich | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | PDK4 +4 36.4% margin 1 Holm 0.000 poor | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | MAP3K1 -3 55.8% margin 1 Holm 0.038 average | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 26 | DAPK3 +2 39.3% margin 1 Holm 0.000 rich | same (Table 5.7) | 87 | no ledger row | MATCH |  |
| 27 | Table 5.6 rows | Table 5.6 | 84 | no ledger row | MATCH | all rows checked |
| 27 | group table | Table B group medians | 85 | no ledger row | MATCH |  |
| 27 | 84% / 77% keep training rank, none moves more than 4 | 84 / 77 / 4 | 84 | MATCH | MATCH |  |
| 27 | fold seed 20261112 |  |  |  | NOT IN THESIS | the thesis says 'a fixed seed' without the value |
| 27 | 1,407 pairs | 1,407 | 60 | MATCH | MATCH |  |
| 27 | Embedding-feature healthy: 69 / 68 / 4.2% / 11.3% / 0.028 | same (Table 5.6) | 84 | no ledger row | MATCH |  |
| 27 | Embedding-feature cancer: 63 / 62 / 3.9% / 12.4% / 0.029 | same (Table 5.6) | 84 | no ledger row | MATCH |  |
| 27 | Motif-augmented healthy: 29 / 29 / 17.8% / 36.8% / 0.054 | same (Table 5.6) | 84 | no ledger row | MATCH |  |
| 27 | Motif-augmented cancer: 32 / 32 / 16.6% / 31.6% / 0.056 | same (Table 5.6) | 84 | no ledger row | MATCH |  |
| 27 | Pair-only healthy: 24 / 24 / 26.9% / 44.6% / 0.110 | same (Table 5.6) | 84 | no ledger row | MATCH |  |
| 27 | Pair-only cancer: 25 / 25 / 24.3% / 44.6% / 0.097 | same (Table 5.6) | 84 | no ledger row | MATCH |  |
| 27 | random 150 / 3.3% / 6.7% / 0.021 | same | 84 | no ledger row | MATCH |  |
| 27 | embedding-feature by group 207/191, 146/139, 61/56 | Table B.3 group medians | 133 | no ledger row | MATCH | Appendix B |
| 27 | motif-augmented by group 157/134, 105/93, 27/31 | Appendix B | 133 | no ledger row | MATCH |  |
| 27 | pair-only by group 102/69, 44/52, 22/23 (pairs 23 / 119 / 1,265) | same | 85 | no ledger row | MATCH |  |
| 28 | 13,130 / 13,117 | 13,130 / 13,117 | 30 | MATCH | MATCH |  |
| 28 | 13,062 / 6 / 64 | 13,062 / 6 / 64 | 31 | MATCH | MATCH |  |
| 28 | 13,132 | 13,132 | 31 | MATCH | MATCH |  |
| 28 | 85,157,775 pairs | 85,157,775 | 5 | MATCH | MATCH |  |
| 28 | at least six shared samples | six | 34 | no ledger row | MATCH |  |
| 28 | cutoffs 0.476 / -0.414 / 0.428 / -0.372 | same | 35 | no ledger row | MATCH |  |
| 28 | 1,703,156 / 1,703,157, 13.1% | same | 81 | no ledger row | MATCH |  |
| 28 | 15 components, 32,348 of 32,384 | same | 43 | no ledger row | MATCH |  |
| 28 | 511,744 training pairs | 511,744 | 55 | MATCH | MATCH |  |
| 28 | up to 50 negatives per site |  |  |  | MATCH | Section 4.5: capped at 50 per site (split across a PDF line) |
| 28 | 908 | 908 | 31 | MATCH | MATCH |  |
| 28 | 70% of 330 samples | 70% of 330 | 30 | MATCH | MATCH |  |
| 28 | 13,051 measured sites, 908 known | same | 31 | no ledger row | MATCH |  |
| 28 | 98th percentile cutoffs | 98th | 35 | no ledger row | MATCH |  |
| 29 | 6,909 trials, 420 kinases, 18 + 18 samples | same | -17 | not in ledger (front matter) | MATCH |  |
| 29 | 95.8 to 96.2% | same | 98 | no ledger row | MATCH |  |
| 29 | 0.373 against 0.249 | same | 98 | no ledger row | MATCH |  |
| 29 | 25.0 against 74.0 (Experiment 1) | same | 98 | no ledger row | MATCH |  |
| 29 | eta squared 0.9997 | 0.9997 | 80 | MATCH | MATCH |  |
| 29 | 261 of 299 | 261 | -16 | not in ledger (front matter) | MATCH |  |
| 29 | Residual2Vec 299 of 299 flagged | 299 / 299 | 97 | MATCH | MATCH |  |
| 29 | about 96% | 95.8 to 96.2% | 6 | MATCH | MATCH | rounded |
| 29 | Experiment 2 seed control 0 of 299 | 0 of 299 | 97 | MATCH | MATCH |  |
| 29 | 23 candidates, margins 1 to 5 | 23, 1 to 5 | 6 | MATCH | MATCH |  |
| 30 | 162 kinases at two substrates | 162 | 91 | MATCH | MATCH |  |
| 30 | CDK2 64.05, CDK1 63.94, CDC7 42.67 | same | 91 | no ledger row | MATCH |  |
| 30 | 6 candidates scored, 2 agree (CDKL5, HCK) | same | 91 | no ledger row | MATCH |  |
| 30 | protein 18 of 19, RNA 19 of 23 | same | 94 | no ledger row | MATCH |  |
| 30 | 41 of 108 change direction, 39 weak | same | 92 | no ledger row | MATCH |  |

## Wording the thesis has replaced

| Slide | Flag | Context |
|---:|---|---|
| 4 | 'not X but Y' turn | a man searching for his keys under a streetlight, not because he lost them there but because that is where the  |
| 6 | 'not X but Y' turn | ses remove the phosphate from which sites. UniProt, not shown, gives the standard position numbering, so a site  |
| 10 | 'earlier' | redict them. We measured this in Experiment 1, an earlier version of the project on a smaller 36-sample dat |
| 11 | sentence-initial And/So | So the goal is to predict which kinase acts at each s |
| 15 | sentence-initial And/So |  the same famous places first whatever you ordered. So the same few kinases topped every site: in the can |
| 18 | sentence-initial And/So | dden pairs of poorly studied kinases at 102 and 69. So the streetlight effect is reduced, not removed: po |
| 18 | 'not X but Y' turn | nases at 102 and 69. So the streetlight effect is reduced, not removed: poorly studied kinases are still ranked well abo |
| 19 | 'earlier' | arned that the list depends on the model: the two earlier designs gave 60 and 5 candidates with almost no o |
| 19 | sentence-initial And/So | etworks, and those margins are small, 1 to 5 ranks. So these are consistent but modest tendencies spread  |
| 19 | 'not X but Y' turn | t modest tendencies spread over thousands of sites, not large jumps at a few. On the right, the candidates come from every anno |
| 22 | 'paired' | amount of the protein itself and the tumor-normal pairing of samples is inferred from their numbering. The nex |
