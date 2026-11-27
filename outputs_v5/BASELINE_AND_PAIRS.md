# Experiment 2: popularity baseline and candidate pairs

Two analyses added 2026-11-27. Scripts:
`scripts/copheemap/popularity_baseline_v5.py` and
`scripts/copheemap/candidate_pairs_v5.py`. Nothing earlier was changed.
Full reports: `outputs_v5/baseline/baseline_report.txt` and
`outputs_v5/pairs/candidate_pairs_report.txt`.

## B. Popularity baseline

Rank the 299 strict kinases by substrate count, counted on each fold's
training positives only, ordered by count descending then kinase node id
ascending, which is the tie-break of `inference_v5.score`. Evaluated on the
1,407 PhosphoSitePlus pairs at 865 measured sites in the five folds of
`thesis/analysis/heldout_cv.py` (KFold, shuffle, seed 20261112, folds 282,
282, 281, 281 and 281). The fold assignment is rebuilt and asserted against
`thesis/analysis/out/heldout_cv_pairs.csv.gz`. The baseline uses no graph, so
one ordering serves the healthy and the cancer condition alike.

**Rank rule.** The pair-only held-out rank is the held-out kinase among all
299 at its site with no other kinase removed, so the requested rule that
removes the site's other known kinases is not what the pair-only numbers use.
Both are reported. `baseline_rank` follows the pair-only rule and carries the
paired tests; `baseline_rank_adjusted` follows the requested rule.

| model | n | median | Hit@10 | Hit@20 | MRR |
|---|---|---|---|---|---|
| baseline | 1,407 | 13.0 | 652 (46.3%) | 838 (59.6%) | 0.1729 |
| baseline, other known kinases removed | 1,407 | 12.0 | 659 (46.8%) | 847 (60.2%) | 0.1760 |
| pair-only, healthy | 1,407 | 24.0 | 379 (26.9%) | 627 (44.6%) | 0.1102 |
| pair-only, cancer | 1,407 | 25.0 | 342 (24.3%) | 627 (44.6%) | 0.0972 |
| random order, expected | 299 | 150.0 | 10 (3.3%) | 20 (6.7%) | 0.0210 |

Per stratum, median rank, baseline against pair-only healthy and cancer:

| stratum | n | baseline | healthy | cancer |
|---|---|---|---|---|
| poor | 23 | 238.0 | 102.0 | 69.0 |
| average | 119 | 144.0 | 44.0 | 52.0 |
| rich | 1,265 | 10.0 | 22.0 | 23.0 |

Wilcoxon signed rank on the same pairs, Holm across the eight tests, all
eight significant at 0.05:

| graph | group | median difference | rank-biserial | p Holm | favours |
|---|---|---|---|---|---|
| healthy | all | -6.0 | -0.225 | 2.1e-12 | baseline |
| healthy | poor | 150.0 | 0.804 | 6.0e-04 | pair-only |
| healthy | average | 83.0 | 0.748 | 5.7e-12 | pair-only |
| healthy | rich | -8.0 | -0.392 | 4.6e-32 | baseline |
| cancer | all | -8.0 | -0.249 | 7.1e-15 | baseline |
| cancer | poor | 179.0 | 0.841 | 6.0e-04 | pair-only |
| cancer | average | 81.0 | 0.699 | 1.1e-10 | pair-only |
| cancer | rich | -9.0 | -0.422 | 5.6e-37 | baseline |

The evaluated pairs are 1,265 rich, 119 average and 23 poor, so the overall
row is a rich-kinase number. A kinase's stratum is cut on its
PhosphoSitePlus substrate count, which is the quantity the baseline ranks by,
so the per-stratum split is not independent of the baseline.

**Distinct kinases reaching a top 10 at any of the 13,051 measured sites,
counts from all 14,596 known associations.** Baseline 10, one fixed set
(CDK1, PRKACA, SRC, CSNK2A1, PRKCA, MAPK1, CDK2, MAPK3, GSK3B and AKT1);
15 when each site's known kinases are removed first; pair-only 261 cancer and
267 healthy.

**Ties.** 344 of the 1,407 pairs have a kinase that shares its substrate count
with another kinase, so the node id decides the order there. The count at the
rank-10 boundary is unique in all five folds.

**Sanity check.** The random-order figure reproduces: 10/299 is 3.3% at top 10
and 20/299 is 6.7% at top 20, and 200 random draws of 1,407 ranks give 3.3%,
6.7%, median 150.6 and MRR 0.0209.

## C. Candidate kinase-substrate pairs

From the pair-only cancer ranks, 299 kinases at 13,051 measured sites.

| filter | pairs left |
|---|---|
| scored pairs | 3,902,249 |
| 1. not one of the 14,596 known associations | 3,900,842 |
| 2. at one of the 1,854 differential sites | 554,144 |
| 3. Kinase Library percentile present and at least 90 | 42,854 |
| 4. cancer rank 10 or better | 11,876 |

11,876 pairs: 234 kinases at 1,780 sites on 1,091 proteins, of which 1,088
pairs belong to one of the 23 candidate kinases. 4,616 sites are up in tumor
and 7,260 down. Strata: 4,639 rich, 3,991 average and 3,246 poor. A site keeps
at most 10 pairs, so the 1,780 listed sites admit at most 17,800 pairs and
11,876 pass. The list is a screen, not a shortlist.

Sorted by cancer rank, then motif percentile. Full list in
`outputs_v5/pairs/candidate_pairs.csv`, with kinase, site, protein, stratum,
Kinase Library library, cancer and healthy rank, rank change, motif
percentile, site log2FC, site BH adjusted p, direction and candidate flag.

**Checks.** No kinase dominates: the most frequent is CLK2 with 187 of 11,876
pairs (1.6%) and the top three hold 4.6%. No protein dominates: the most
frequent is SRRM2 with 145 pairs (1.2%). 56 of the 299 kinases have no Kinase
Library matrix, so filter 3 can never pass for them, and one of the 23
candidates is among those 56 (PIK3C2A). 27 of the 1,854 differential sites are
absent from the matrix. 1,043 pairs sit exactly at rank 10 and 9 sit exactly at
percentile 90, so they leave on any tightening. No listed site has the same
score at rank 10 and rank 11, so the node-id tie-break never decides
membership.

The repository holds no kinome group classification, so the group reported is
the annotation stratum, with the Kinase Library serine/threonine against
tyrosine split beside it.
