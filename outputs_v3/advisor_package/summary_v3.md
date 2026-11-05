# CoPheeMap HCC: Test 3 results, 2026-11-05

**Data.** CoPheeMap HCC (Zenodo 10.5281/zenodo.14553766), with 165 Normal and 165 Tumor samples. A phosphosite or protein is kept when it is measured in at least 70% of all 330 samples pooled. That leaves 13,132 sites and 8,369 proteins.

**Edge rule: 98th percentile (p98).** A co-phosphorylation edge joins two sites when their correlation is in the top 2% of positive values or the bottom 2% of negative values. Normal samples give the healthy graph and Tumor samples the cancer graph. p98 was chosen from a table of rules (p95 to p99.5, and top-k):

- the old 80th percentile rule would give about 17 million edges per graph;
- p98 gives 1.70 million, the same order as the old liver graphs (about 1 million);
- p98 still gives almost every measured site at least one edge (12,834 Normal and 12,968 Tumor of 13,051);
- at p99, about 1,000 Normal sites would have none.

**Graph.**

| | count |
|---|---|
| nodes | 32,523 |
| sites | 22,445 (13,051 measured) |
| proteins | 10,078 |
| edges | 5,533,218 |
| co-phosphorylation edges | 1,703,156 healthy, 1,703,157 cancer |
| known kinase-site pairs (PhosphoSitePlus) | 14,596 |

**Test 3, kinase level.**

- Each of the 435 candidate kinases is ranked at every site in both graphs, and the median ranks are compared.
- Each kinase's shift is compared with 20 random graphs that keep every site's number of edges.
- **128 of 432 kinases shift more than in all 20 random graphs.** The median margin is 20.5 ranks.
- 66 beat the largest random shift by at least 20 ranks: 35 gain relevance in cancer and 31 lose it.
- Running the healthy graph twice with different seeds gives identical ranks, so the result does not depend on the seed.

**Strata.** Kinases are grouped by known PhosphoSitePlus substrates: poor (5 or fewer), average (6 to 20) and rich (more than 20).

- Candidates by stratum: 29 poor, 22 average and 15 rich.
- That is 16% of poor, 17% of average and 12% of rich kinases, so understudied kinases are not under-represented.

**RokaiXplorer** (kinase activity from substrate phosphorylation).

- Almost every kinase is significant at FDR 0.1, so kinases are read by ZScore instead.
- It scores 25 of the 66 candidates at minimum substrates 2, and 40 at 1.
- Only 12 and 18 of them move in the same direction as in Test 3.

**Differential sites.** Each site gets a Welch t-test, Tumor against Normal, unpaired.

- 1,854 of 13,051 sites have BH < 0.05 and a fold change of at least 2 (742 up, 1,112 down).
- 10,663 pass BH < 0.05 alone, because there are about 155 samples per group.

**Site-level candidates.** These are kinase-site pairs where:

- the kinase is a Test 3 candidate scored by RokaiXplorer and detected in the data;
- the site is among the kinase's 10 largest rank gains in cancer;
- the site is differential;
- the site's direction matches RokaiXplorer's.

That gives 36 pairs. Because they were chosen as each kinase's top 10, each random graph is made to pick its own top 10 the same way:

- 33 of 36 beat the random graphs' 10th-best gain in all 20;
- **28 of those come from catalytic kinases**, and 21 also beat the random graphs' best gain.

The leading pairs:

| kinase | site | rank, healthy to cancer |
|---|---|---|
| PKN1 | PAICS-S27 | 418 to 79 |
| CSNK1D | CAP2-S257 and MKI67-S308 | |
| PRKAA2 | PDZK1-T517 | |

CLK1, PBK and DYRK1A also have several pairs. None of these pairs is in PhosphoSitePlus, and the cancer ranks are only 63 to 215 of 435, so they are predictions to check, not findings.

**CDKL5 disagreement.**

- RokaiXplorer puts CDKL5 among the most active kinases in tumor (ZScore 24.2, 5 substrates, including SQSTM1 T269 and S272, which rise 3.8 and 3.0 fold).
- Test 3 says CDKL5 loses relevance in cancer: its median rank goes from 277 to 363.
- At SQSTM1 T269 its rank goes from 307 to 339 (higher is worse), while every random graph moves it up, to 244 to 268. S272 behaves the same way.
- The two methods measure different things. RokaiXplorer reads substrate abundance; Test 3 reads where the network places the kinase.

**Non-catalytic kinases.** 28 of the 435 candidate kinases have no kinase domain in UniProt or Pfam.

- Examples are PRKAG2 (an AMPK regulatory subunit), GTF2F1 (a transcription factor), PIK3R1 and some metabolic kinases.
- 6 of the 66 Test 3 candidates are non-catalytic, and 5 of the previous top 15 site pairs were (PRKAG2 and BCR). They are excluded from the site list above.
- ILK is kept but marked as a pseudokinase.

**Decisions taken without your approval:**

1. The p98 edge rule.
2. Ranking all 22,445 graph sites, including the 9,394 that are not measured.
3. Using Test 2 (the kinase is detected as a protein or phosphosite; 299 of 435) as a label only, not as a filter on the ranking.
4. No patient pairing: Normal and Tumor are treated as independent groups, in the correlations and in the t-test.

Tables: `candidates_v3.xlsx` (Test 3 kinases, site pairs, SQSTM1). Details: `outputs_v3/RESULTS_SUMMARY.md`.
