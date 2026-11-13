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

| # | kinase | delta | null max | margin | Holm p | stratum | Test 2 | catalytic |
|---|---|---|---|---|---|---|---|---|
| 1 | MAP3K20 | +376 | 158 | 218 | 0 | average | both | yes |
| 2 | GAK | +197 | 28 | 169 | 0 | poor | both | yes |
| 3 | TAOK1 | +176 | 29 | 147 | 0 | average | both | yes |
| 4 | TAOK2 | +201 | 60 | 141 | 0 | poor | both | yes |
| 5 | MYLK | -190 | 56 | 134 | 0 | poor | both | yes |
| 6 | PRKAG2 | -158 | 40 | 118 | 0 | average | both | no |
| 7 | MAP3K11 | +115 | 12 | 103 | 0 | average | both | yes |
| 8 | ABL2 | +116 | 19 | 97 | 0 | rich | both | yes |
| 9 | GRK2 | +150 | 55 | 95 | 0 | rich | both | yes |
| 10 | BMP2K | -131 | 44 | 87 | 0 | poor | both | yes |
| 11 | DCLK1 | -90 | 3 | 87 | 0 | poor | both | yes |
| 12 | PIM1 | -108 | 26 | 82 | 0 | rich | none | yes |
| 13 | CLK1 | -89 | 8 | 81 | 0 | average | phospho | yes |
| 14 | STK39 | -104 | 23 | 81 | 0 | average | both | yes |
| 15 | SIK3 | -96 | 28 | 68 | 0 | poor | phospho | yes |

Reading the table:

- **delta:** cancer median rank minus healthy median rank. A negative value means the kinase gained relevance under cancer.
- **Holm p:** the per-kinase KS test over 22,445 sites. It underflows to 0 for every candidate, so it does not separate them.
- **Test 2:** the kinase's evidence in the CoPheeMap data. "both" means protein expression and a measured phosphosite. Across all 66 candidates the labels are: both 39, phospho 12, none 10, protein 5.

**Kinases asked about:**

| kinase | delta | margin | status | Test 2 | catalytic |
|---|---|---|---|---|---|
| CDKL5 | +86 (lost relevance) | +46 | **candidate #27** | phospho | yes |
| MAPK13 | -13 | -68 | not a candidate | protein | yes |
| CDK1 | +4 | -17 | not a candidate | protein | yes |
| MAPK12 | -10 | -51 | not a candidate | none | yes |

On the old data KSEA scored CDKL5 as up in tumour. Here Test 3 has it losing predicted relevance. KSEA has not been run on CoPheeMap, so the two cannot yet be compared.

**SQSTM1 T269 and S272** are sites, so they cannot be Test 3 candidates. Both are measured sites in the graph. PhosphoSitePlus lists CDK1, CDKL5, MAPK12 and MAPK13 as their kinases. Each kinase's rank at the two sites, healthy then cancer:

| kinase | T269 | S272 |
|---|---|---|
| CDK1 | 18, 18 | 18, 18 |
| MAPK12 | 47, 69 | 50, 69 |
| MAPK13 | 216, 187 | 217, 185 |
| CDKL5 | 307, 339 | 313, 340 |

Section 10 compares these per-site shifts with the 20 nulls. (An earlier version of this file said the null runs kept only per-kinase tables. That was wrong: they saved full per-site ranks.)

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

## 5. RokaiXplorer on CoPheeMap

The input was built by Patch E (`scripts/rokai/data_v3/`): Uniprot Human, phospho only, with 165 Control and 165 Case samples. The kinase tables were exported at minimum substrates 2 (162 kinases) and 1 (234 kinases).

- The minsubs 1 export lists RET twice: P07949 and the isoform "Ret iso3", Q15300. The row with more substrates is kept.
- At minsubs 2, 148 of 162 kinases are significant at FDR 0.1, so `isSignificant` does not discriminate. Kinases are read by ZScore and Activity instead.
- "Agree" means a Test 3 gain in relevance with activity up in tumor, or a loss with activity down.

| | minsubs 2 | minsubs 1 |
|---|---|---|
| Test 3 candidates scored by RokaiXplorer | **25** of 66 | **40** of 66 |
| up in tumor / down | 21 / 4 | 33 / 7 |
| poor kinases among them | **4** | **9** |
| direction agrees with Test 3 | 12 | 18 |

The largest |ZScore| at minsubs 2:

| kinase | ZScore | direction | Test 3 delta | catalytic |
|---|---|---|---|---|
| CDK6 | 26.67 | up | -44 | yes |
| CDKL5 | 24.15 | up | +86 | yes |
| RPS6KA2 | 21.30 | up | -97 | yes |
| PRKAG2 | 12.81 | up | -158 | no |
| GTF2F1 | 12.46 | up | -60 | no |
| MARK3 | -11.81 | down | -54 | yes |
| CLK1 | 11.21 | up | -89 | yes |

At minsubs 1, BRSK1 (23.32, up), DAPK1 (-12.28, down) and MAP3K2 (-10.93, down) are added. The four poor kinases at minsubs 2 are GTF2F1, MAP2K2, HIPK1 and PKN3. At minsubs 1 they are joined by BCR, MAP3K2, TAF1, MARK4 and FLT4. The full lists are in `outputs_v3/test3/test3_v3_additions.txt`.

## 6. Differential phosphorylation, unpaired

Each measured site gets a Welch t-test on log2 values, Tumor against Normal. BH correction runs across all 13,051 measured graph sites. log2FC is the Tumor mean minus the Normal mean. The site nodes are built exactly as in the graph builder, and the site set matches the graph's measured flag exactly. The p values match `scipy.stats.ttest_ind` to within 1e-12.

| | sites |
|---|---|
| tested | 13,051 |
| BH < 0.05 | 10,663 |
| **BH < 0.05 and \|log2FC\| >= 1** | **1,854** (742 up, 1,112 down) |

With about 155 samples per group, most sites reach BH < 0.05. The fold-change cutoff is what selects. The output is `outputs_v3/diffsites/diffsites_all.csv`.

## 7. Site-level candidates

**Kinases used:** Test 3 candidates that RokaiXplorer scores at minsubs 1 and that have a Test 2 label other than none. That is 32 kinases.

**Pairs:**

1. For each kinase, take its 10 measured sites with the largest rank gain in cancer (healthy rank minus cancer rank). Only measured sites have a differential result, so the selection is made among them. Ties are broken by |log2FC|. This gives 320 pairs.
2. 74 of those pairs are at a differential site.
3. 36 pairs remain where the site's direction agrees with the kinase's RokaiXplorer activity. They cover 18 kinases.
4. The kept pairs are ordered by rank gain, then |log2FC|, then |ZScore|.

| # | kinase | site | healthy | cancer | log2FC | BH | ZScore | dir | Test 2 | stratum | catalytic |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | PKN1 | PAICS-S27 | 418 | 79 | 1.71 | 4.6e-39 | 4.00 | up | both | average | yes |
| 2 | PRKAG2 | GRIPAP1-S241 | 396 | 69 | 1.20 | 3.6e-18 | 12.81 | up | both | average | no |
| 3 | PRKAG2 | ATXN2L-S339 | 384 | 57 | 1.08 | 4.6e-51 | 12.81 | up | both | average | no |
| 4 | BCR | IL32-S88 | 379 | 73 | 1.33 | 4.7e-09 | 8.96 | up | both | poor | no |
| 5 | BCR | ANAPC1-S731 | 379 | 76 | 1.12 | 3.3e-35 | 8.96 | up | both | poor | no |
| 6 | BCR | GZF1-S265 | 377 | 75 | 1.26 | 4.9e-35 | 8.96 | up | both | poor | no |
| 7 | CSNK1D | CAP2-S257 | 399 | 99 | 3.15 | 7.1e-75 | 11.13 | up | both | rich | yes |
| 8 | CSNK1D | MKI67-S308 | 384 | 84 | 1.07 | 1.5e-32 | 11.13 | up | both | rich | yes |
| 9 | PRKAA2 | PDZK1-T517 | 361 | 63 | 1.24 | 8.6e-12 | 6.07 | up | both | rich | yes |
| 10 | CSNK1D | GTF2I-T558 | 375 | 80 | 1.52 | 6.2e-45 | 11.13 | up | both | rich | yes |
| 11 | CSNK1D | RANBP2-S3207 | 371 | 87 | 1.45 | 1.1e-40 | 11.13 | up | both | rich | yes |
| 12 | LATS1 | CKAP4-S17 | 424 | 149 | 1.85 | 1.5e-48 | 6.08 | up | phospho | rich | yes |
| 13 | ILK | ACACB-S1408 | 380 | 116 | -1.82 | 2.0e-38 | -0.43 | down | both | average | yes |
| 14 | DAPK1 | ACSL1-S410 | 377 | 129 | -2.26 | 3.1e-46 | -12.28 | down | phospho | rich | yes |
| 15 | PBK | ARID3A-S101 | 390 | 143 | 1.89 | 2.2e-20 | 8.38 | up | protein | average | yes |

Caveats:

- **No known pairs.** None of the 36 kept pairs is a known PhosphoSitePlus pair, so all are predictions.
- **Cancer ranks are mid-list.** The large gains move a kinase from near the bottom (about 360 to 424 of 435) only to ranks 57 to 149 in cancer.
- **Per-site null.** Section 10 compares each pair's rank gain with the 20 nulls at the same site; 35 of the 36 kept pairs beat all of them.
- **Non-catalytic kinases.** 5 of the 36 kept pairs, all in the top 15, belong to kinases without a kinase domain: PRKAG2 (2) and BCR (3). See section 9.
- **ILK's activity is weak.** Its |ZScore| is 0.43, and it is kept on direction alone.

The outputs are in `outputs_v3/site_candidates/`.

## 8. CDKL5: RokaiXplorer up, Test 3 down

- **Test 3:** median rank goes from 277 in healthy to 363 in cancer, a delta of +86, so CDKL5 loses relevance. The null maximum is 40, giving a margin of +46. It is candidate #27.
- **RokaiXplorer, minsubs 2:** it is the top kinase, with Activity +0.448 and ZScore 24.15 from 5 substrates.

All five of its RokaiXplorer targets are up in tumor, and all five are known CDKL5 sites in PhosphoSitePlus:

| target | log2FC | BH | CDKL5 rank, healthy | CDKL5 rank, cancer |
|---|---|---|---|---|
| RBMX S261 | 0.41 | 5.9e-09 | 211 | 304 |
| **SQSTM1 T269** | **1.94** | **3.1e-37** | 307 | 339 |
| **SQSTM1 S272** | **1.58** | **2.9e-30** | 313 | 340 |
| ELOA S285 | 0.20 | 1.1e-02 | 306 | 374 |
| MPLKIP S40 | 0.60 | 5.7e-18 | 342 | 291 |

The two tests measure different things:

- **RokaiXplorer** reads CDKL5's activity from its substrates' abundance, which rises.
- **Test 3** reads where the cancer co-phosphorylation network places CDKL5 among 435 kinases at each site, and that position worsens at four of the five targets.

Even in the healthy graph, the model ranks CDKL5 at about 211 to 342 for its own known substrates. The site-level model does not favour it at these sites in either graph.

## 9. Non-catalytic kinases

A candidate kinase is catalytic when its reviewed UniProt entry (release 2026_04) has one of the following:

- Pfam PF00069 or PF07714;
- the keyword Kinase together with a kinase domain feature. That is a DOMAIN note containing "kinase", or "PI3K/PI4K catalytic" or "PIPK".

The last two are included because they are the catalytic domains of ATM, ATR, MTOR, PRKDC, SMG1, the PI3Ks and PIP4K2A. Without them those kinases would read as non-catalytic. The downloaded reference proteome has no domain or Pfam data, so a domain table was downloaded from UniProt. The source and command are in `scripts/copheemap/catalytic_v3.py`.

Gene names were matched to UniProt as follows:

- **Lookup order:** primary gene name, then synonym, then the reference proteome's ID mapping. PRPF4B is matched only through the ID mapping, to Q13523.
- **Fusions:** BCR/ABL and NPM/ALK are catalytic through their ABL1 and ALK partners.

| | count |
|---|---|
| candidate kinases | 435 |
| catalytic yes | 407 |
| catalytic no | **28** |

The 28 marked no:

- **No Kinase keyword, no kinase domain (14):** BLVRA, BRD4, CERT1, CSNK2B, ENPP3, GTF2F1, HSPA5, JMJD6, PHKA1, PIK3R1, PRKAB1, PRKAG2, STK19, TGM2.
- **Kinase keyword but no kinase domain feature (14):**
  - metabolic kinases: AK2, KHK, NME1, NME2, PCK1, PFKFB3, PFKP, PGK1, PKM, PMVK;
  - proteins with reported protein kinase activity and no recognised kinase domain: BAZ1B, BCR, DCAF1, FAM20C.

Several of these flags are open to question:

- **FAM20C** is a genuine secreted-pathway protein kinase. The rule marks it no only because UniProt annotates no domain for it.
- **ILK** passes through Pfam PF07714, although it is often described as a pseudokinase.
- **CKB** passes through its "Phosphagen kinase" domain, although it is a creatine kinase, not a protein kinase.

Where the non-catalytic kinases fall:

| set | non-catalytic |
|---|---|
| Test 3 candidates (66) | **6**: BCR, BLVRA, GTF2F1, PFKFB3, PFKP, PRKAG2 |
| top 15 Test 3 candidates | 1: PRKAG2 (#6) |
| kept site pairs (36) | 5 |
| top 15 site pairs | **5**: PRKAG2 at GRIPAP1-S241 and ATXN2L-S339, BCR at IL32-S88, ANAPC1-S731 and GZF1-S265 |

The table is `outputs_v3/catalytic/kinases_catalytic.csv`. A `catalytic` column has been added to `test3_v3_kinases.csv`, `site_candidates.csv` and the tables above.

## 10. Per-site null

For each kinase-site pair:

- the real gain is the healthy rank minus the cancer rank;
- the null gain is the same quantity with the cancer graph replaced by each of the 20 degree-preserving rewirings;
- the margin is the real gain minus the largest null gain at that site.

The null runs of 2026-11-05 already saved full per-site ranks (`outputs_v3/rank_shift/nulls/ranks_*_nullseedNN.csv.gz`), so no new run was needed. The real gains recomputed from those files match `top10_per_kinase.csv` for all 320 pairs.

| pairs | n | beat all 20 nulls | median margin |
|---|---|---|---|
| top 10 per kinase | 320 | 306 | 76 |
| kept (differential, direction agrees) | 36 | **35** | **99.5** |

The one kept pair that fails is ARAF at U2SURP-T919: gain 98, null max 104. ARAF's other two kept pairs clear the null maximum by only 10 and 2 ranks.

The largest margins among kept pairs:

| kinase | site | gain | null max | margin |
|---|---|---|---|---|
| PBK | IGF2BP2-T550 | 246 | -5 | +251 |
| PBK | ARID3A-S101 | 247 | 28 | +219 |
| PRKAG2 | GRIPAP1-S241 | 327 | 122 | +205 |
| CLK1 | RRBP1-T225 | 213 | 21 | +192 |
| CLK1 | DDX20-S714 | 218 | 48 | +170 |

Of the previous top 5 site pairs:

- PKN1 at PAICS-S27 has a margin of +109.
- BCR at IL32-S88 has +50.
- CSNK1D at CAP2-S257 has +33.

**Selection caveat.** Each pair was chosen because its real gain is among that kinase's 10 largest. The null gain at the same site was not selected that way, so the comparison favours the real side. A stricter test would compare each kinase's 10th-largest real gain with the 10th-largest gain within each null.

**Watched pairs at SQSTM1** (gain, then null range):

| kinase | T269 | S272 |
|---|---|---|
| CDK1 | 0 (nulls -20 to -18) | 0 (nulls -20 to -18) |
| MAPK12 | -22 (nulls 7 to 8) | -19 (nulls 11 to 12) |
| MAPK13 | +29 (nulls 173 to 176) | +32 (nulls 175 to 178) |
| CDKL5 | -32 (nulls 39 to 63) | -27 (nulls 45 to 62) |

At both SQSTM1 sites, every null raises CDKL5's rank by 39 to 63, while the real cancer graph lowers it by 27 and 32. Its loss there therefore lies outside the null range. CDKL5's other RokaiXplorer targets are in `site_null_report.txt`.

The output is `outputs_v3/site_null/`. `scripts/copheemap/run_overnight_sitenull.ps1` would rerun the real comparison and the 20 nulls and save smaller per-kinase rank files. Its results would be the same, because the spectral pipeline is deterministic.

## 11. Selection-adjusted per-site null, CDKL5 in ranks, catalytic top 15

### Selection-adjusted null

Section 10 compared a selected real gain with an unselected null gain at the same site. Here each null makes the same selection the real data did:

- For each kinase, take that null's own top 10 sites by rank gain, among the same 13,051 measured sites.
- Record the 10th-best gain and the best gain.

A real pair passes the 10th-best test if its gain is above the null's 10th-best gain in all 20 nulls. It passes the best test if its gain is above the null's best gain in all 20.

| pairs | n | per-site null (section 10) | 10th-best test | best test |
|---|---|---|---|---|
| top 10 per kinase | 320 | 306 | 281 | 206 |
| kept (differential, direction agrees) | 36 | 35 | **33** | **23** |
| kept, catalytic kinases only | 31 | 30 | 28 | 21 |

Three kept pairs fail the 10th-best test:

| kinase | site | real gain | nulls beaten | null 10th-best, max over nulls |
|---|---|---|---|---|
| LATS1 | CKAP4-S17 | 275 | 0 of 20 | 304 |
| MARK4 | POLDIP3-S368 | 132 | 0 of 20 | 161 |
| MARK4 | NPM1-T219 | 157 | 17 of 20 | 161 |

ARAF at U2SURP-T919, the one pair that failed the section 10 null, passes the 10th-best test. Its gain of 98 is above every null's 10th-best gain, which is at most 91. All three ARAF pairs beat the null's best gain in only 1 of 20 nulls.

LATS1's gain at CKAP4-S17 (275) is large. But every null produces a top 10 for LATS1 whose 10th entry is still larger, so a gain of that size is ordinary for this kinase.

### CDKL5 at SQSTM1, in ranks

Rank 1 is the best of 435 kinases. A higher rank number is therefore worse, and a negative "gain" means the rank number went up.

| site | real healthy | real cancer | null cancer (20 nulls) | null healthy |
|---|---|---|---|---|
| SQSTM1-T269 | 307 | 339 | 244 to 268 | 307 in all |
| SQSTM1-S272 | 313 | 340 | 251 to 268 | 313 in all |

In plain terms:

- In the real cancer graph, CDKL5 moves down the list at both sites: 307 to 339 and 313 to 340.
- In every rewired graph it moves up instead, to between 244 and 268.
- So the real drop is not what a degree-matched random graph produces. It is a real loss of predicted relevance at SQSTM1 under cancer, in the opposite direction to RokaiXplorer's CDKL5 activity.
- CDKL5 stays in the bottom half of 435 kinases at these sites in every graph.

### Top 15 site pairs, catalytic kinases only

Non-catalytic kinases (section 9) are removed: PRKAG2 and BCR among the kept pairs. The order is the one in section 7 (rank gain, then |log2FC|, then |ZScore|). "10th" and "best" are the number of the 20 nulls beaten in each test.

| # | kinase | site | healthy | cancer | log2FC | BH | ZScore | dir | 10th | best | note |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | PKN1 | PAICS-S27 | 418 | 79 | 1.71 | 4.6e-39 | 4.00 | up | 20 | 20 | |
| 2 | CSNK1D | CAP2-S257 | 399 | 99 | 3.15 | 7.1e-75 | 11.13 | up | 20 | 20 | |
| 3 | CSNK1D | MKI67-S308 | 384 | 84 | 1.07 | 1.5e-32 | 11.13 | up | 20 | 20 | |
| 4 | PRKAA2 | PDZK1-T517 | 361 | 63 | 1.24 | 8.6e-12 | 6.07 | up | 20 | 20 | |
| 5 | CSNK1D | GTF2I-T558 | 375 | 80 | 1.52 | 6.2e-45 | 11.13 | up | 20 | 20 | |
| 6 | CSNK1D | RANBP2-S3207 | 371 | 87 | 1.45 | 1.1e-40 | 11.13 | up | 20 | 20 | |
| 7 | LATS1 | CKAP4-S17 | 424 | 149 | 1.85 | 1.5e-48 | 6.08 | up | **0** | **0** | |
| 8 | ILK | ACACB-S1408 | 380 | 116 | -1.82 | 2.0e-38 | -0.43 | down | 20 | 20 | pseudokinase |
| 9 | DAPK1 | ACSL1-S410 | 377 | 129 | -2.26 | 3.1e-46 | -12.28 | down | 20 | 20 | |
| 10 | PBK | ARID3A-S101 | 390 | 143 | 1.89 | 2.2e-20 | 8.38 | up | 20 | 20 | |
| 11 | PBK | IGF2BP2-T550 | 389 | 143 | 1.10 | 3.6e-17 | 8.38 | up | 20 | 20 | |
| 12 | MARK3 | FYB2-S224 | 350 | 109 | -1.21 | 1.2e-40 | -11.81 | down | 20 | 20 | |
| 13 | CLK1 | BCL9-T315 | 413 | 191 | 1.29 | 2.3e-32 | 11.21 | up | 20 | 20 | |
| 14 | CLK1 | NUP35-T273 | 401 | 180 | 1.01 | 3.1e-50 | 11.21 | up | 20 | 20 | |
| 15 | CLK1 | NPM1-T219 | 405 | 186 | 2.66 | 1.4e-51 | 11.21 | up | 20 | 20 | |

- **Passing both tests in all 20 nulls:** 14 of the 15.
- **LATS1 at CKAP4-S17** fails both.
- **ILK** keeps its Pfam PF07714 domain but is marked as a pseudokinase. Its RokaiXplorer ZScore is also weak (-0.43).

## 12. Strict version: Test 2 kinases, measured sites

Nothing was rerun. The saved rank files (real comparison, seed control and 20 nulls) were filtered:

- only the 299 Test 2 kinases are kept, re-ranked 1 to 299 within each site in their existing order;
- only the 13,051 measured sites are kept.

The same analysis scripts then ran on the result, in `outputs_v3/strict/`. The re-ranking was checked at SQSTM1-T269: the ranks run 1 to 299 in the original order.

The margin cut-off of 20 ranks was set on a 435-kinase scale. Scaled to 299 kinases it is 14 (20 × 299/435 = 13.7). The third column repeats the site-level steps with kinase candidates at a margin of at least 14.

| | current | strict | strict, site steps at margin >= 14 |
|---|---|---|---|
| kinases tested | 432 | 299 | |
| beat every null | 128 | 80 | |
| median margin of those | 20.5 | 17.5 | |
| candidates, margin >= 20 | 66 | 37 | |
| candidates, margin >= 14 | 75 | 46 | |
| gained / lost (margin >= 20) | 35 / 31 | 16 / 21 | |
| non-catalytic candidates | 6 | 5 (BCR, BLVRA, CERT1, KHK, PCK1) | |
| z test Holm < 0.05 | 119 | 74 | |
| poor: candidates / tested | 29/179 (16.2%) | 19/108 (17.6%) | |
| average | 22/132 (16.7%) | 12/94 (12.8%) | |
| rich | 15/121 (12.4%) | 6/97 (6.2%) | |
| kept site pairs | 36 | 14 | 23 |
| kept, catalytic, pass 10th-best null | 28 | 10 | 19 |
| of those, pass best null | 21 | 3 | 8 |

**Top 10 kinase candidates** (delta, margin):

| # | current | strict |
|---|---|---|
| 1 | MAP3K20 (+376, 218) | GAK (+204, 192) |
| 2 | GAK (+197, 169) | MAP3K11 (+179, 167) |
| 3 | TAOK1 (+176, 147) | MYLK (-127, 115) |
| 4 | TAOK2 (+201, 141) | EEF2K (+130, 109) |
| 5 | MYLK (-190, 134) | ABL2 (+104, 100) |
| 6 | PRKAG2 (-158, 118) | TAOK2 (+134, 96) |
| 7 | MAP3K11 (+115, 103) | TAOK1 (+134, 81) |
| 8 | ABL2 (+116, 97) | LATS1 (+144, 79) |
| 9 | GRK2 (+150, 95) | BMP2K (-92, 78) |
| 10 | BMP2K (-131, 87) | KHK (-100, 75), non-catalytic |

**Top 10 site pairs** (kept, catalytic, passing the 10th-best null). An asterisk marks pairs that do not beat the best null gain in all 20.

| # | current | strict | strict, margin >= 14 |
|---|---|---|---|
| 1 | PKN1 PAICS-S27 (418 to 79) | EEF2K HEPACAM-S368 (291 to 56)* | EEF2K HEPACAM-S368 (291 to 56)* |
| 2 | CSNK1D CAP2-S257 (399 to 99) | PRKAA1 PPP1R11-S77 (272 to 60)* | PKN1 PAICS-S27 (290 to 62)* |
| 3 | CSNK1D MKI67-S308 (384 to 84) | PRKAA1 SRRM2-S2030 (270 to 63)* | PKN1 CUL4B-T49 (293 to 67)* |
| 4 | PRKAA2 PDZK1-T517 (361 to 63) | RPS6KA4 PCM1-S1776 (277 to 100) | PKN1 EML4-S138 (287 to 64)* |
| 5 | CSNK1D GTF2I-T558 (375 to 80) | WNK1 OPLAH-T151 (294 to 120) | PRKAA1 PPP1R11-S77 (272 to 60)* |
| 6 | CSNK1D RANBP2-S3207 (371 to 87) | ILK ACACB-S1408 (263 to 92) | CSNK1G1 STBD1-S210 (264 to 57)* |
| 7 | ILK ACACB-S1408 (380 to 116) | ARAF ZNF451-S1027 (174 to 94)* | PRKAA1 SRRM2-S2030 (270 to 63)* |
| 8 | DAPK1 ACSL1-S410 (377 to 129) | ARAF U2SURP-T919 (172 to 95)* | CSNK1D CAP2-S257 (279 to 76) |
| 9 | PBK ARID3A-S101 (390 to 143) | ARAF SRRM2-S780 (168 to 95)* | CSNK1D GTF2I-T558 (259 to 60) |
| 10 | PBK IGF2BP2-T550 (389 to 143) | ARAF TUT4-S209 (158 to 88)* | CSNK1D MKI67-S308 (265 to 66) |

Strict ranks are out of 299, current ranks out of 435.

**SQSTM1, strict ranks out of 299** (healthy, cancer, range over the 20 nulls in cancer):

| kinase | Test 2 | T269 | S272 |
|---|---|---|---|
| CDKL5 | phospho | 211, 221 (nulls 169 to 186) | 215, 222 (nulls 174 to 186) |
| CDK1 | protein | 14, 14 (nulls 29 to 30) | 14, 14 (nulls 29 to 30) |
| MAPK13 | protein | 149, 129 (nulls 30 to 34) | 150, 128 (nulls 30 to 33) |
| MAPK12 | none | removed | removed |

CDKL5 stays in the strict set. Its strict median-rank shift is +18 (lost relevance), which beats every null, but its margin is only 5, so it is not a candidate.

**What survives**

- **Kinase level:**
  - 23 of the 66 current candidates remain candidates, all with the same direction. 14 strict candidates are new.
  - Of the current top 10, GAK, TAOK1, TAOK2, MYLK, MAP3K11, ABL2 and BMP2K survive.
  - MAP3K20, PRKAG2 and GRK2 do not.
  - Fewer kinases beat every null (80 against 128, out of fewer tested).
  - Poorly annotated kinases still become candidates at the same rate (17.6%), while the rich rate halves.
- **Site level, cut-off 20:**
  - Only 10 pairs pass, and 3 pass the best test.
  - Most current top pairs drop out because their kinase falls just below the cut-off. The strict margins are PKN1 17, CSNK1D 19, DAPK1 16, PRKAA2 13 and CLK1 11. PBK no longer beats the nulls at all.
  - Only ILK ACACB-S1408 and the three ARAF pairs are shared with the current list.
- **Site level, cut-off 14:**
  - 19 pairs pass, 10 of them shared with the current list. The shared pairs are PKN1 PAICS-S27, CSNK1D CAP2-S257, GTF2I-T558 and MKI67-S308, DAPK1 ACSL1-S410, ILK ACACB-S1408, SMG1 RRBP1-T225 and the three ARAF pairs.
  - Only 8 pass the best test.
- **CDKL5 disagreement:** it persists. CDKL5 still loses relevance at SQSTM1 in cancer, while every null improves its rank there.

## 13. Advisor follow-up, 2026-11-06

The advisor accepted the strict version as the main result and p98 as the edge rule.

### Co-phosphorylation distribution

`outputs_v3/figures/cophos_distribution.png` shows all 85,157,775 site pairs, for Normal and for Tumor. The r values use the same matrices and the same pairwise-complete Pearson r (at least 6 shared samples) as the builder. Counts are accumulated per block in bins of width 0.001, and the bin counts are saved as `cophos_distribution_bins.csv`.

| | p98 (graph) | p98 recomputed from bins | p80 (old rule) |
|---|---|---|---|
| Normal | r >= 0.476, r <= -0.414 | 0.477 / -0.414 | 0.247 / -0.229 |
| Tumor | r >= 0.428, r <= -0.372 | 0.429 / -0.371 | 0.220 / -0.206 |

The Tumor distribution is narrower than the Normal one, so the same percentile gives lower |r| cut-offs in Tumor.

### Candidate rule without a margin cut-off (strict version)

A kinase is a candidate when it beats all 20 nulls and its null z test has Holm < 0.05. The margin is reported only as an effect size.

- **Candidates:** 73 of 299 (41 gained relevance, 32 lost).
  - Their margins range from 1 to 192 ranks, with a median of 19.
  - 8 are non-catalytic: BCR, BLVRA, CERT1, KHK, PCK1, PFKP, PIK3R1 and PRKAG2.
- **Strata:**

  | stratum | candidates / tested | share |
  |---|---|---|
  | poor | 31 / 108 | 28.7% |
  | average | 24 / 94 | 25.5% |
  | rich | 18 / 97 | 18.6% |

- **Against the previous rule:** 45 of the previous 46 candidates (margin >= 14) are kept, and 28 are new.
- **Small margins:** several candidates beat the null maximum by only 1 to 3 ranks: TEC, SRC, RPS6KA2, CLK3, DYRK1A, PRKCI, MET and MERTK. Holm on the z test does not exclude them, because the nulls vary little.

Top 15 by margin:

| # | kinase | margin | | # | kinase | margin |
|---|---|---|---|---|---|---|
| 1 | GAK | 192 | | 9 | BMP2K | 78 |
| 2 | MAP3K11 | 167 | | 10 | KHK | 75 |
| 3 | MYLK | 115 | | 11 | RPS6KA4 | 73 |
| 4 | EEF2K | 109 | | 12 | BCR | 72 |
| 5 | ABL2 | 100 | | 13 | CERT1 | 71 |
| 6 | TAOK2 | 96 | | 14 | PCK1 | 67 |
| 7 | TAOK1 | 81 | | 15 | STK39 | 54 |
| 8 | LATS1 | 79 | | | | |

KHK, BCR, CERT1 and PCK1 are non-catalytic.

**Site level** with this kinase list, using the same rules as before:

- 37 kept pairs from 19 kinases;
- **33 catalytic pairs pass the 10th-best null**, and 18 of those also pass the best null.

The two leading pairs come from kinases with tiny margins: SRC at HSPB6-S16 (margin 1) and PTK2 at SYNPO2-S363. PKN1, CSNK1D, CLK1, DAPK1, ILK and PRKAA1/2 pairs follow. The table is in `outputs_v3/strict/holm/holm_report.txt`.

### PhosphoSitePlus cleaning audit (`outputs_v3/psp_audit/psp_audit.txt`)

- **a. Organism filter.** The file is not pre-filtered: it has 23,820 rows, including mouse, rat and others.
  - The builder keeps rows whose organism fields contain "human". That gives the same 14,676 rows as the exact match `== "human"`.
  - Parsed as the builder does, both give 14,596 kinase-site pairs, which equals the graph's 14,596 phosphorylates edges. **No edge would change.**
- **b. Columns.** Node IDs come from `GENE` (kinase, column 0), `SUB_GENE` (substrate, column 7) and `SUB_MOD_RSD` (site).
  - Iso suffixes appear only in `SUBSTRATE` (907 rows) and `KINASE` (87).
  - Greek names appear only in `SUBSTRATE` (484 rows).
  - `SUB_GENE` and `GENE` have none.
- **c. Cleaning.**
  - The iso fix, and any Greek-name fix, would change **0 node IDs and 0 edges**, since the builder does not read `SUBSTRATE`.
  - If `SUBSTRATE` were used instead, 197 distinct names would lose an iso suffix (for example PTPRA iso6 to PTPRA, Tau iso8 to Tau). 135 of those cleaned names equal `SUB_GENE` and are existing protein nodes, so they would merge into them.
  - The advisor's `clean_substrate` is not needed. The audit shows it would change 0 node IDs and 0 edges, because the builder reads `GENE` and `SUB_GENE`, which hold no iso suffix or Greek name (decided 2026-11-06).

### Residual2Vec feasibility (`outputs_v3/r2v/`)

- **Install.** Installed in a separate venv (`C:\Users\chavy\r2v\venv`, Python 3.12) from the GitHub source, commit 51d180c. Versions: torch 2.15 CPU, faiss-cpu 1.15, numba 0.68, numpy 2.5 and scipy 1.18. There were no install errors, only setuptools licence warnings. `.venv312` is unchanged.
- **Matrix factorization, configuration-model null** (the paper's r2v-config):
  - smoke tests took 34 s and 0.63 GiB at 3,000 nodes, and 89 s and 1.12 GiB at 8,000 nodes;
  - **on the full healthy graph it fails** (32,384 nodes, 3,757,943 edges, phosphorylates removed). After 4.3 min it needs a single 3.93 GiB array, because the truncated residual matrix has 528 million nonzeros, and runs out of memory. It is not feasible on this 16 GB machine.
- **SGD version, configuration-model negative sampling** (package defaults: 5 walks of length 40, window 10):
  - the full graph runs in 3.8 min with a peak of 2.17 GiB;
  - scoring 1,000 sampled sites with the Test 3 model took 5.1 min in total.
- **Hub bias.** Spearman of each kinase's median rank with its degree in the embedding graph (rank 1 is best, so -1 means hubs always rank first):

  | embedding | rho | median within-kinase rank SD |
  |---|---|---|
  | Residual2Vec SGD | **-0.30** | 31.3 |
  | spectral, same sites | -0.36 | 53.4 |
  | spectral, all sites | -0.36 | |

  The -0.9995 quoted earlier is from Experiment 1: the old liver graph with the unrepaired spectral embedding (thesis Section 5.6). It is not comparable and was not reproduced.

  Residual2Vec lowers the degree correlation slightly. But its ranks vary less between sites than spectral's.

No nulls were run with Residual2Vec.

### Pairing (`outputs_v3/diffsites/paired_report.txt`)

- **The numbering pairs every sample one to one.** With the patient key (number + 1) // 2, all 165 Tumor samples have exactly one Normal partner, and each pair differs by 1 (for example 111 with 112, 114 with 113).
  - RNA-seq uses the same scheme (P1014 / T1013).
  - No file states the patient, so this is inferred.
- **Paired t-test, BH:**
  - 1,850 differential sites, against 1,854 for Welch;
  - 1,849 are in both, 5 are Welch only (their paired |log2FC| falls just below 1) and 1 is paired only;
  - no direction changes.

  Pairing does not change the differential-site result.

## 14. Strict result with 50 nulls, and Residual2Vec, 2026-11-07

Source: `outputs_v3/after_v3b/after_v3b.txt`, from `scripts/copheemap/after_v3b.py` after `run_overnight_v3b.ps1` (log `outputs_v3/logs/run_overnight_v3b_20261106_224118.log`, 12.2 h, no failures). Rule as in section 13: beat every null AND z test Holm < 0.05.

### Spectral, strict, 50 nulls (`outputs_v3/strict50/`)

- **All 73 candidates from 20 nulls survive.** One is added, giving 74:
  - MAST3 (poor, catalytic) has delta +200 and margin 24;
  - its null is wide (max 176), and its Holm z went from 0.30 with 20 nulls to 0.005 with 50;
  - treat it as the least secure candidate.
- **No small-margin candidate drops out.** With 50 nulls, RPS6KA2, SRC and TEC keep a margin of 1, CLK3, DYRK1A and PTK2 have 2, and MERTK, PRKCI and MET have 3. All have Holm z ≤ 0.004, but margins this small are fragile.
- **Strata:** poor 32 of 108 (29.6%), average 24 of 94 (25.5%), rich 18 of 97 (18.6%).
- **The top 15 by margin are unchanged:** GAK, MAP3K11, MYLK, EEF2K, ABL2, TAOK2, LATS1, TAOK1, BMP2K, KHK, RPS6KA4, BCR, PCK1, CERT1 and STK39. KHK, BCR, PCK1 and CERT1 are non-catalytic.
- **Site pairs (catalytic, kept, beat the 10th-best null gain in all 50 nulls):**
  - the same 33 as with 20 nulls, none lost or added;
  - 14 also beat the best null gain in every null, against 18 with 20 nulls;
  - the top 10 are SRC HSPB6-S16, PTK2 SYNPO2-S363, SRC SCLY-S66, PTK2 NEXN-S365, EEF2K HEPACAM-S368, PKN1 PAICS-S27, PKN1 CUL4B-T49, PKN1 EML4-S138, PRKAA1 PPP1R11-S77 and ERBB2 CYB561-S247.

### Residual2Vec SGD (`outputs_v3/r2v/strict/`)

- **The seed noise is as large as the signal.** Running the same healthy graph twice (seeds 42 and 7):

  | measure | spectral | Residual2Vec |
  |---|---|---|
  | seed control, kinases Holm-significant | 0 of 299 | **299 of 299** |
  | seed control, median \|shift\| | 0 | **65** |
  | healthy vs cancer, median \|shift\| | 15 | 80 |

  Over all 432 kinases on all sites, the Residual2Vec seed control median is 102 against 110 for healthy vs cancer. The SGD embedding changes so much between random seeds that a healthy vs cancer shift cannot be told apart from rerunning the same graph. **The Residual2Vec results are unreliable and should not be used as a replication.**
- **Strict rule, 20 nulls:**
  - 14 kinases beat every null, but none passes Holm (all have Holm z ≥ 0.26), so there are **0 candidates**;
  - overlap with spectral is therefore 0 and Jaccard is 0, and the strata and top 15 are empty.
- **Looser comparison.** 5 of the 14 that beat every null are also spectral candidates: MYLK, PIK3CA, PIP4K2A, STK4 and WNK1, with 4 of the 5 in the same direction (WNK1 is opposite). That gives a Jaccard of 0.06. Given the seed noise, this overlap should not be read as support for the spectral list.

## Files

- `outputs_v3/test3/test3_null_fdr.{txt,csv}`
- `outputs_v3/test3/test3_candidates.{txt,csv}` and `test3_candidates_shortlist.csv`
- `outputs_v3/test3/test3_v3_additions.txt` and `test3_v3_kinases.csv`: strata, Holm, Test 2 labels and the SQSTM1 ranks
- `outputs_v3/diffsites/diffsites_all.csv` and `diffsites_report.txt`: section 6, from `.venv312/Scripts/python -m scripts.copheemap.diffsites_v3`
- `outputs_v3/site_candidates/site_candidates.{txt,csv}` and `top10_per_kinase.csv`: sections 7 and 8, from `.venv312/Scripts/python -m scripts.copheemap.site_candidates_v3`, run after the other two
- `outputs_v3/catalytic/kinases_catalytic.csv` and `catalytic_report.txt`: section 9, from `.venv312/Scripts/python -I scripts/copheemap/catalytic_v3.py`, run before `run_test3_v3`
- `outputs_v3/site_null/site_null_pairs.csv`, `site_null_report.txt` and `site_candidates_catalytic_top15.csv`: sections 10 and 11, from `.venv312/Scripts/python -m scripts.copheemap.site_null_v3 --real outputs_v3/rank_shift --nulls outputs_v3/rank_shift/nulls` (with no flags it reads `outputs_v3/rank_shift_sitenull/`)
- `outputs_v3/strict/`: section 12, from `.venv312/Scripts/python -m scripts.copheemap.strict_v3` (filters the saved rank files, then reruns `run_test3_v3`, `site_candidates_v3` and `site_null_v3` on them; `compare.txt` is the side-by-side table)
- section 14: `.venv312/Scripts/python -m scripts.copheemap.after_v3b` (`outputs_v3/strict50/`, `outputs_v3/r2v/strict/`, `outputs_v3/after_v3b/`), then `.venv312/Scripts/python -m scripts.copheemap.sheets_v3b` for the workbook sheets
- section 13: `scripts/copheemap/cophos_distribution_v3.py` (`outputs_v3/figures/`), `strict_holm_v3.py` (`outputs_v3/strict/holm/`), `psp_audit_v3.py` (`outputs_v3/psp_audit/`), `r2v_feasibility_v3.py` with `r2v_embed.py` (`outputs_v3/r2v/`, needs the r2v venv) and `paired_check_v3.py` (`outputs_v3/diffsites/`)

## 15. v4: Kinase Library motif feature on the CoPheeMap p98 graph, 2026-11-10

Run: `scripts/copheemap/run_overnight_v4.ps1 -Graph v3` (6.0 h, log `outputs_v4/logs/run_overnight_v4_20261109_175906.log`). Features are [site, kinase, cosine, motif percentile, motif missing], standardised; the graph has no pathway nodes, because pathway nodes alone made the smoke test worse. Strict set (299 kinases x 13,051 measured sites), seed control and 50 nulls. Analysis: `after_v4.py --root outputs_v4/rank_shift_v3graph`, then `after_v4_extra.py` with the same root.

- **Seed control:** 0 of 299 kinases have a median shift other than 0. The largest |d| at any pair is 1 rank.
- **Site specificity improved** over all measured sites:

  | | distinct kinases in a top 10 | median rank of known PSP pairs | known pairs in top 10 | in top 20 |
  |---|---|---|---|---|
  | v3 healthy | 26 | 69 | 59 | 154 |
  | v4 healthy | 113 | 29 | 252 | 519 |
  | v3 cancer | 27 | 63 | 55 | 176 |
  | v4 cancer | 90 | 32 | 231 | 444 |

  The strict set holds 1,407 known pairs.
- **Paired candidates fall from 60 to 5:** MKNK1, MLKL, TGM2, PHKA1 and CDK1, of which 3 are catalytic. The two gained in tumor are TGM2 and PHKA1, both non-catalytic.
  - Strata: poor 3 of 108, average 1 of 94, rich 1 of 97.
  - The median null maximum of |median d| rose from 32 to 111 ranks. The shifts are larger, but the nulls move as much.
  - The shifts are still uniform per kinase: % of sites improved is 0 or 100 for every kinase near the cutoff. Each kinase moves up or down by the same amount at nearly every site.
- **No overlap with v3.** None of the 60 v3 candidates is a v4 candidate or beats every v4 null, though 43 of the 60 keep the same sign. The top v3 candidates are lost: MYLK (v3 −116, v4 −17), EEF2K and GAK (both reverse sign), BMP2K, MAP3K11 and TAOK2.
- **Focus sites, cancer top 5:** TRPM7, MAP3K20, CDK13 and NEK3 lead almost every site. They replace v3's TRPM7, CHEK2, LRRK2, MLKL and CHEK1. Known kinases are mixed, for example:
  - better: CDK6 at NPM1-T199 (v4 13, v3 57), CSNK2A1 at MCM2-S139 (4 vs 45), MAPK13 at SQSTM1-S272 (17 vs 128) and CDKL5 at SQSTM1-S272 (33 vs 222) and CDK1 at TPX2-S738 (31 vs 49);
  - worse: CDK1 at SQSTM1-T269 (110 vs 14) and CDK2 at MCM2-S139 (88 vs 17).
- **TopK gain now has data:** kinases that reach any top 5 go from 7 to 68, any top 10 from 32 to 139, any top 20 from 61 to 205.
  - TopK candidates at K = 5, 10 and 20 are 6, 9 and 13 (v3: 0, 5 and 5). None is a paired candidate.
  - They all gain in tumor and are led by MARK3, CDK13, PDK4, HIPK2 and CSNK1D. These are top-10 hubs whose healthy-to-cancer swap moves thousands of sites at once.

Files: `outputs_v4/kinase_report.csv` (the v3 report plus `v4_` columns), `outputs_v4/after_rank_shift_v3graph/{after_v4.txt, after_v4_extra.txt, focus_sites_v4.csv}`.

## 16. v5: pair-only features [cosine, motif percentile, motif missing], 2026-11-10

Why: in v4 the kinase-only embedding term explained 99.3% of the within-site variance of the score (cosine and motif 0.4%), so every site got nearly the same top 5 and each kinase shifted the same way at almost every site (`outputs_v5/smoke/smoke_report.txt`). v5 drops the site and kinase embedding columns. Run: `scripts/copheemap/run_overnight_v5.ps1` (3.85 h, log `outputs_v5/logs/run_overnight_v5_20261110_033357.log`), CoPheeMap p98 graph, strict set, seed control and 50 nulls. Analysis: `.venv312/Scripts/python -m scripts.copheemap.after_v5`.

- **Seed control:** 0 of 299 kinases have a median shift other than 0. Only one site of 13,051 has any pair moving (largest move 101 ranks); every other pair is identical. The real healthy vs cancer |d| has median 12 and 90th percentile 57.
- **Shifts now vary by site:** the 10th, 50th and 90th percentiles of % sites improved over kinases are 37, 48 and 57, and no kinase is at ≤5% or ≥95% (v4: 227). Median |median d| is 3 ranks against a median null maximum of 12.
- **23 paired candidates** (32 beat every null; 8 kinases have degenerate nulls and are held out). 22 are catalytic, and 9 gain in tumor. Strata: poor 8 of 108 (7.4%), average 10 of 94 (10.6%), rich 5 of 97 (5.2%).
  - Top 15 by margin, as median d and % sites improved: GAK −9 (60%), CDK16 +8 (34%), MAP3K3 +9 (36%), FAM20C −5 (59%), FLT1 +7 (35%), AAK1 −6 (59%), TNIK −9 (57%), CSF1R +17 (40%), AXL +5 (37%), PRKACB +7 (36%), MAP4K5 +6 (34%), CSK +5 (41%), ROCK1 −4 (56%), RIPK2 −3 (56%) and EIF2AK2 +3 (36%).
  - The shifts are small: margins over the null maximum are 2 to 5 ranks for these 15, and 1 to 5 over all 23 candidates (`thesis/analysis/out/v5_candidates.csv`, from `thesis/analysis/v5_tables.py`).
- **Overlap:** 3 of the 60 v3 candidates (CSF1R, GAK, MAP3K11), none in the same direction; 8 of the 60 beat every v5 null. 0 of the 5 v4 candidates.
- **Site specificity**, all measured sites, 1,407 known PSP pairs:

  | | distinct kinases in a top 10 | known median rank | in top 10 | in top 20 |
  |---|---|---|---|---|
  | v3 cancer | 27 | 63 | 55 | 176 |
  | v4 cancer | 90 | 32 | 231 | 444 |
  | v5 cancer | 261 | 25 | 345 | 626 |
  | v5 healthy | 267 | 24 | 381 | 630 |

- **Focus sites:** the cancer top 5 now differs by site. Cancer ranks below are v5, with v4 and v3 in brackets.
  - Better: CDK2 1 and CDK1 2 at NPM1-S70 (17, 17 and 23, 18), CDK2 8 at NPM1-T199 (26, 20), CDKL5 3 and MAPK13 12 at SQSTM1-S272 (33, 222 and 17, 128), CSNK2A1 2 at MCM2-S139 (4, 45), CDK1 17 at TPX2-S738 (31, 49).
  - Worse: CDK1 139 at SQSTM1-T269 (110, 14), CDK2 108 and CDK7 150 at MCM2-S139 (88, 17 and 109, 55).
- **TopK gain is informative now**, in the sense that 264 to 286 kinases reach some top K (v4 68 to 205). Candidates at K = 5, 10 and 20 are 38, 39 and 38, of which 3, 6 and 9 are also paired candidates. The largest gains in tumor are LATS1, MAP3K20, OXSR1 and GAK; the largest losses are CDK12, PKN1, PKN2 and CDK14. Because top-K counts react to small shifts near the cutoff, they should be read next to the paired shift, not instead of it.

Files: `outputs_v5/kinase_report.csv` (the v4 report plus `v5_` columns), `outputs_v5/after_v5/{after_v5.txt, focus_sites_v5.csv}`.

## 17. Held-out evaluation of v3, v4 and v5 by 5-fold cross-validation, 2026-11-13

Why: the known-pair numbers of sections 15 and 16 rank pairs that were training labels. Run: `.venv312/Scripts/python -m thesis.analysis.heldout_cv` (22 min, commit `b01e290`). The 1,407 PSP pairs whose site is measured and whose kinase is in the strict set are split into 5 folds by pair (KFold, shuffle, seed 20261112; 865 sites). For each fold, each feature set is retrained with that fold's pairs removed from the positives, and the 299 strict kinases are ranked at the fold's sites. One spectral embedding per graph (32 dimensions, seed 42, null-space repair), fitted with the phosphorylates edges removed, is shared by every fold. Negatives are those of the runs, the first 50 candidates per site that are not known kinases of it; "known" uses the full PSP table, so a held-out pair is hidden and never relabelled as a negative. Rank = among all 299, no other kinase removed, as in sections 15 and 16. The training columns are recomputed in the same script and reproduce sections 15 and 16 exactly (v3 69/63, v4 29/32, v5 24/25; v5 healthy top 10 381).

| model | graph | median, training | median, held out | top 10, held out | top 20, held out | MRR, held out |
|---|---|---|---|---|---|---|
| v3 | healthy | 69 | 68 | 59 (4.2%) | 159 (11.3%) | 0.0281 |
| v3 | cancer | 63 | 62 | 55 (3.9%) | 175 (12.4%) | 0.0286 |
| v4 | healthy | 29 | 29 | 250 (17.8%) | 518 (36.8%) | 0.0540 |
| v4 | cancer | 32 | 32 | 233 (16.6%) | 445 (31.6%) | 0.0563 |
| v5 | healthy | 24 | 24 | 379 (26.9%) | 627 (44.6%) | 0.1102 |
| v5 | cancer | 25 | 25 | 342 (24.3%) | 627 (44.6%) | 0.0972 |
| random | | | 150 | 3.3% | 6.7% | 0.0210 |

Training MRR: v3 0.0280/0.0286, v4 0.0541/0.0564, v5 0.1107/0.0980 (healthy/cancer).

- **Held out equals training** to within one rank of median for every model. Under v5, 84.3% (healthy) and 76.5% (cancer) of pairs keep exactly their training rank and no pair moves more than 4 ranks (v3: up to 56 and 91; v4: up to 11 and 174). Each fold removes about 281 of 14,596 positive labels, and the pairs never enter the embedding.
- **By stratum** (pairs: poor 23, average 119, rich 1,265), held-out median rank, healthy/cancer:

  | model | poor | average | rich |
  |---|---|---|---|
  | v3 | 207 / 191 | 146 / 139 | 61 / 56 |
  | v4 | 157 / 134 | 105 / 93 | 27 / 31 |
  | v5 | 102 / 69 | 44 / 52 | 22 / 23 |

  v5 leads on median rank in every stratum; top 10 for poor cancer ties v4 (8.7%, 2 of 23).
- Limitation: the folds hide pairs, not sites or kinases, so other kinases of the same site and other substrates of the same kinase stay in training.

Files: `thesis/analysis/out/heldout_cv_summary.{csv,txt}`, `thesis/analysis/out/heldout_cv_pairs.csv.gz` (per pair, not committed), log `thesis/analysis/out/heldout_cv.log`.
