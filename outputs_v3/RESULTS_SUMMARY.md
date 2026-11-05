# CoPheeMap Test 3 results, 2026-11-05

The graph is the CoPheeMap HCC build at the 98th percentile (32,523 nodes, 22,445 sites). The healthy graph uses Normal samples and the cancer graph Tumor samples. The embedding is spectral, and every graph site is ranked. The overnight run (`outputs_v3/logs/run_overnight_20261105_020724.log`) took 3.46 h, with a peak of 3.98 GiB.

Regenerate everything below with:

```
.venv312/Scripts/python -m scripts.copheemap.run_test3_v3
```

That command runs `thesis.analysis.test3_null_fdr` and `thesis.analysis.test3_candidates` unchanged, pointed at `outputs_v3/`. It writes to `outputs_v3/test3/`. Two inputs differ from the old run:

- Test 2 comes from `outputs_v3/kinase_filters/`.
- KSEA is left empty. The only KSEA table is from the old liver workbook, so no kinase is compared against it.

RokaiXplorer columns stay blank until the app exports exist.

## 1. Seed control

| | seed control | healthy vs cancer |
|---|---|---|
| kinases tested | 432 | 432 |
| Holm significant (KS) | **0** | **428** |
| kinases with a nonzero median rank shift | 0 | 405 |
| kinases with KS statistic > 0 | 0 | 431 |

The two seeds give identical ranks for every kinase. The spectral pipeline does not depend on the seed, so this rules out seed noise, but it gives no variance floor. The degree-preserving nulls in section 2 are the control that constrains the result. The old all-sites seed control was also 0 of 432.

## 2. Null comparison, 20 degree-preserving nulls

The real |delta| is compared with |delta| from 20 rewirings of the cancer co-phosphorylation edges. The margin is real |delta| minus the null maximum, in ranks.

| | count |
|---|---|
| beat every null | **128** of 432 |
| median margin of those 128 | **20.5 ranks** |
| margin of at least 20 ranks (candidates) | 66 |
| z test family (null SD > 0) | 405; 27 nulls are degenerate |
| z test, BH-FDR < 0.05 (the old script's correction) | 125 |
| z test, Holm < 0.05 | 119 |
| empirical add-one p, BH-FDR < 0.10 | 0 (floor 1/21) |

The old z-test script corrects with Benjamini-Hochberg, not Holm. Holm is added here as asked. The only Holm correction in the old pipeline is on the per-kinase KS test.

Against the seed control, the count goes from 0 kinases to 128 that beat every null. Because the seed control is 0 by construction, the nulls are the comparison that carries information.

The old all-sites run on the liver workbook had 174 kinases beating every null and 51 at z BH-FDR < 0.10. That run used a different graph and different data, so it is context, not a replication.

## 3. Candidates

The rule is the same as before: a kinase beats every null and its margin over the null maximum is at least 20 ranks.

- There is one site set (all 22,445 sites), so the 150-site direction clause is always true.
- This gives 66 candidates: 35 gained relevance under cancer and 31 lost it.
- At a margin of 10 or more ranks there are 85; at 40 or more there are 29.

Candidates are kinases. Test 3 has no kinase-site candidate list.

| # | kinase | delta | null max | margin | Holm p | stratum | Test 2 |
|---|---|---|---|---|---|---|---|
| 1 | MAP3K20 | +376 | 158 | 218 | 0 | average | both |
| 2 | GAK | +197 | 28 | 169 | 0 | poor | both |
| 3 | TAOK1 | +176 | 29 | 147 | 0 | average | both |
| 4 | TAOK2 | +201 | 60 | 141 | 0 | poor | both |
| 5 | MYLK | -190 | 56 | 134 | 0 | poor | both |
| 6 | PRKAG2 | -158 | 40 | 118 | 0 | average | both |
| 7 | MAP3K11 | +115 | 12 | 103 | 0 | average | both |
| 8 | ABL2 | +116 | 19 | 97 | 0 | rich | both |
| 9 | GRK2 | +150 | 55 | 95 | 0 | rich | both |
| 10 | BMP2K | -131 | 44 | 87 | 0 | poor | both |
| 11 | DCLK1 | -90 | 3 | 87 | 0 | poor | both |
| 12 | PIM1 | -108 | 26 | 82 | 0 | rich | none |
| 13 | CLK1 | -89 | 8 | 81 | 0 | average | phospho |
| 14 | STK39 | -104 | 23 | 81 | 0 | average | both |
| 15 | SIK3 | -96 | 28 | 68 | 0 | poor | phospho |

Reading the table:

- **delta:** cancer median rank minus healthy median rank. A negative value means the kinase gained relevance under cancer.
- **Holm p:** the per-kinase KS test over 22,445 sites. It underflows to 0 for every candidate, so it does not separate them.
- **Test 2:** the kinase's evidence in the CoPheeMap data. "both" means protein expression and a measured phosphosite. Across all 66 candidates the labels are: both 39, phospho 12, none 10, protein 5.

**Kinases asked about:**

| kinase | delta | margin | status | Test 2 |
|---|---|---|---|---|
| CDKL5 | +86 (lost relevance) | +46 | **candidate #27** | phospho |
| MAPK13 | -13 | -68 | not a candidate | protein |
| CDK1 | +4 | -17 | not a candidate | protein |
| MAPK12 | -10 | -51 | not a candidate | none |

On the old data KSEA scored CDKL5 as up in tumour. Here Test 3 has it losing predicted relevance. KSEA has not been run on CoPheeMap, so the two cannot yet be compared.

**SQSTM1 T269 and S272** are sites, so they cannot be Test 3 candidates. Both are measured sites in the graph. PhosphoSitePlus lists CDK1, CDKL5, MAPK12 and MAPK13 as their kinases. Each kinase's rank at the two sites, healthy then cancer:

| kinase | T269 | S272 |
|---|---|---|
| CDK1 | 18, 18 | 18, 18 |
| MAPK12 | 47, 69 | 50, 69 |
| MAPK13 | 216, 187 | 217, 185 |
| CDKL5 | 307, 339 | 313, 340 |

These per-site shifts have no null of their own, because the null runs keep only per-kinase tables.

## 4. Annotation strata

Strata use distinct PhosphoSitePlus substrate sites per kinase in the graph:

- poor: 5 or fewer;
- average: 6 to 20;
- rich: more than 20.

These are the thresholds in `src_prediction/data_prep/kinase_categories.py`.

| set | poor | average | rich | total |
|---|---|---|---|---|
| tested | 179 | 132 | 121 | 432 |
| beat every null | 56 | 45 | 27 | 128 |
| candidates (margin of at least 20) | 29 | 22 | 15 | 66 |
| z test Holm < 0.05 | 54 | 39 | 26 | 119 |

The share of each stratum that becomes a candidate:

- poor: 29 of 179 (16.2%);
- average: 22 of 132 (16.7%);
- rich: 15 of 121 (12.4%).

Poorly annotated kinases are not under-represented among candidates. Six of the top 15 are poor, including SIK3 with no PhosphoSitePlus substrate in the graph.

## Files

- `outputs_v3/test3/test3_null_fdr.{txt,csv}`
- `outputs_v3/test3/test3_candidates.{txt,csv}` and `test3_candidates_shortlist.csv`
- `outputs_v3/test3/test3_v3_additions.txt` and `test3_v3_kinases.csv`: strata, Holm, Test 2 labels and the SQSTM1 ranks
