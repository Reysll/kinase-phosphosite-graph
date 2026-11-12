# Thesis update plan: Experiment 2 on CoPheeMap

Prepared 2026-11-07. No chapter has been edited. This file is a working plan
and is not part of the PDF, so file paths appear here freely; they must not
appear in chapter prose (WRITING_RULES.md), only in Appendix A and G.


## V5. Final model decision (2026-11-12), overrides sections 0 to 14 where they differ

The final Experiment 2 model is **v5**, the pair-only model. The v3 plan below
(unpaired KS shift, 74 candidates, 33 site pairs, Holm rule on the unpaired
shift) is no longer the result; v3 and v4 become ablations. Sources: RS §15,
§16, `outputs_v5/after_v5/after_v5.txt`, `outputs_v5/smoke/smoke_report.txt`,
`thesis/analysis/out/v5_tables.txt`, `thesis/analysis/out/copheemap_audit.txt`.

### V5.1 Model and test

- Graph: CoPheeMap p98 (pathway cliques; pathway nodes tested and not adopted).
- Embedding: spectral, 32 dimensions, null-space repair; known kinase-site edges removed.
- Features: [cosine(kinase, site), Kinase Library motif percentile / 100 (missing filled 0.5), motif missing], standardized; logistic regression (liblinear, balanced), 511,744 training pairs from all 435 candidates.
- Ranking: the strict set, 299 Test 2 kinases at 13,051 measured sites, healthy and cancer graphs.
- Shift: paired per site, d = cancer rank minus healthy rank; per kinase median d and % sites improved.
- Rule: |median d| beats all 50 degree-preserving nulls AND one-sided z test against the nulls, Holm < 0.05; kinases with a degenerate null (SD 0) are held out (8 in v5).

### V5.2 Canonical numbers (Experiment 2)

| Quantity | Value | Source |
|---|---|---|
| variance diagnosis | kinase-only term 99.3% of within-site score variance, pair terms 0.4% (model with kinase and site embeddings plus motif, 500 sites) | RS §16, smoke_v5 |
| site specificity, cancer | distinct top-10 kinases 27 (v3), 90 (v4), 261 (v5); healthy 26, 113, 267 | RS §15, §16 |
| known pairs (1,407) median rank | v3 63/69, v4 32/29, v5 25/24 (cancer/healthy) | RS §15, §16 |
| known pairs in top 10 / 20, v5 | healthy 381 / 630; cancer 345 / 626 | RS §16 |
| seed control v5 | 0 of 299; one site of 13,051 has any change | RS §16 |
| per-pair shift v5 | median abs. d 12, 90th percentile 57 | RS §16 |
| % sites improved, v5 | 10th/50th/90th percentile 37, 48, 57; none at <= 5% or >= 95% (v4: 227) | RS §16 |
| candidates v5 | 23 (32 beat all nulls, 8 degenerate); 9 gained, 14 lost; 22 catalytic (FAM20C flagged); margins 1 to 5 | RS §16, v5_tables |
| strata v5 | poor 8/108 (7.4%), average 10/94 (10.6%), rich 5/97 (5.2%) | RS §16 |
| Test 2 labels of the 23 | both 11, protein 8, phospho 4 | v5_tables |
| ablation candidates | v3 paired 60 (34 gained), v4 5 | outputs_v3/paired/report.txt, RS §15 |
| overlap | v5 with v3: 3 (CSF1R, GAK, MAP3K11), none same direction; with v4: 0 | RS §16 |
| TopK v5 | candidates 38, 39, 38 at K 5, 10, 20; 3, 6, 9 also paired | RS §16 |
| RokaiXplorer vs v5 | minsubs 2: 6 scored, 2 agree; minsubs 1: 12 scored, 5 agree | v5_tables |
| expression of the 23 | protein 19 measured, 18 BH < 0.05; RNA 23, 19 | v5_tables |
| activity v1 vs v2 | v1 118 kinases scored, v2 243, both 108; 41 flip, 39 with abs. v1 z < 1.96 | kinase_report |
| CDKL5 | v5 candidate, median d -5, 56% improved; SQSTM1 S272 rank 5 to 3; RokaiXplorer top (z 24.15, 5 substrates); site log2FC 1.58 | RS §8, §16, focus_sites_v5 |
| solver limitation | 15 components, 7 numerically zero eigenvalues returned; repair drops 15, so 8 informative vectors (0.007 to 0.209) | outputs_v4/smoke/smoke_report.txt |
| pathway nodes (500-site smoke) | alone: distinct top-10 11 vs 18, median known rank 59.5 vs 55; with motif: 38 vs 63, 26 vs 23 | outputs_v4/smoke/smoke_report.txt |
| Residual2Vec | SGD seed control 299 of 299, median 65 vs 80 real; MF 432 of 432, median 42; MF on the package matrix infeasible (528M nonzeros) | RS §13, §14, r2v_mf audit |
| audit (CoPheeMap) | 0 undeclared, 0 missing parents, 0 sites without has_site, 0 nan-like; 258 of 10,078 proteins at degree <= 1, median 305; components base 113, healthy 15, cancer 15, giant 32,348 | copheemap_audit.txt |
| runtimes v5 | 3.3 to 5.1 min per run, peak 2.03 GiB, 52 runs in 3.85 h | outputs_v5/logs |

### V5.3 What changes against sections 1 to 14

- Chapter IV: features section carries the v3 to v5 progression and the variance argument; new Kinase Library section; Test 3 becomes the paired shift with the Holm rule over 50 nulls; TopK gain; activity v1 vs v2; RokaiXplorer at minsubs 2 and 1; differential sites; pathway nodes and Residual2Vec as tested alternatives; the 7 of 15 solver limitation. Concat is removed. Site-level selection-adjusted nulls (v3 site pairs) are not part of the v5 result and are dropped.
- Chapter V: Experiment 1 sections unchanged in substance, no "Parts"; Experiment 2 reports v5 with v3 and v4 as ablations; no 74-candidate list, no 33 site pairs; CDKL5 at SQSTM1 S272 is the case study (rank 3, RokaiXplorer top kinase, site up 1.58 log2).
- Appendices: v5 tables (23 candidates, focus sites) replace the 74-row and 33-row tables.
- Figures: 3.2 co-phosphorylation distribution, 3.3 CoPheeMap components, 4.2 CoPheeMap spectrum (saved eigenvalues), Experiment 2 result figures in Chapter V; 5.6 (SQSTM1 by batch) removed.
- Headings: Level 1 two-digit, Level 2 three-digit; no Level 3 without a Level 2.

The sections below are the v3 plan and are kept for their Experiment 1 notes
and their removal lists, which still apply.

## 0. Scope

- **Experiment 1 stays as written.** That covers the Generic, Control, Cancer
  and Liver FC networks, the 36-sample workbook, LOO, the four controls,
  strata over 420 kinases, KSEA, the necroptosis observation and -0.9995.
- **Experiment 2 is replaced.** The rebuilt shared-node network on the
  36-sample workbook (19,480 nodes, 80th percentile, 150-site and all-sites
  sweeps, SQSTM1 as the candidate) goes. In its place goes the CoPheeMap HCC
  graph, used as the strict version with 50 nulls.
- **Sources of truth:** `outputs_v3/RESULTS_SUMMARY.md` (cited below as RS §n),
  `REDO_PLAN.md` (RP §n) and `outputs_v3/advisor_package/`
  (`candidates_v3.xlsx`, `summary_v3.md`).
- **Newly computed figures.** A few figures below were computed for this plan
  from saved files and are marked **[new]**. They must be added to
  RESULTS_SUMMARY before a chapter cites them (see section 11).

## 1. Canonical numbers for Experiment 2

Every chapter, the abstract and the appendices must use these exact values.

| Quantity | Value | Source |
|---|---|---|
| data | CoPheeMap HCC, Zenodo 10.5281/zenodo.14553766, 165 Normal and 165 Tumor samples | RP §1, §2 |
| raw tables | phospho 57,919 sites, protein 11,175 genes, RNA-seq 17,733 genes | RP §2 |
| coverage filter | measured in at least 70% of the 330 pooled samples: 13,132 sites, 8,369 proteins | RP §1 |
| UniProt window mapping | 13,062 exact, 6 by position only, 64 unmapped; 13,051 distinct measured site nodes | RP §3 |
| graph | 32,523 nodes; 22,445 sites (13,051 measured); 10,078 proteins (8,315 measured); 5,533,218 edge rows | RP §4 |
| co-phosphorylation rule | p98: healthy r >= 0.476 or <= -0.414 (1,703,156 edges); cancer r >= 0.428 or <= -0.372 (1,703,157 edges) | RP §4, §5 |
| healthy vs cancer edge overlap | 395,623 shared pairs, Jaccard 0.131 | RP §5 |
| site pairs scanned | 85,157,775, all with at least 6 shared samples | RP §4, RS §13 |
| p80 for comparison | Normal 0.247 / -0.229, Tumor 0.220 / -0.206; about 17.0 million edges per graph | RS §13, RP §5 |
| embedding graph | 32,384 nodes, 15 components, giant component 32,348 | RP §4 |
| PhosphoSitePlus labels | 14,596; audit shows 0 changes from any cleaning | RP §4, RS §13 |
| candidate kinases | 435 defined; 432 scored | RS §1 |
| Test 2 | protein 262, phospho 206, both 169, **protein OR phospho 299 of 435** | RP §4 |
| strict version | 299 Test 2 kinases re-ranked 1 to 299 within each site; 13,051 measured sites | RS §12 |
| seed control (spectral) | 0 kinases flagged, every shift exactly 0 | RS §1, RS §14 |
| real comparison, strict | 297 of 299 kinases KS Holm-significant **[new]** | `outputs_v3/strict50/rank_shift/ks_healthy_vs_cancer.csv` |
| aggregate vs null, strict | median abs. shift 15 real against 29 null; 86 of 299 beat a single null (binomial p = 1.4e-13); Wilcoxon real vs per-kinase null median p = 2.4e-11 **[new]** | `outputs_v3/strict50/rank_shift/` |
| nulls | 50 degree-preserving rewirings of the cancer co-phosphorylation edges | RS §14 |
| beat all 50 nulls | 77 of 299 | `outputs_v3/strict50/holm/test3/test3_v3_kinases.csv` **[new count]** |
| z test Holm < 0.05 | 75; 20 kinases have a degenerate null (SD 0) and no z | same file **[new]** |
| **candidates** (beat all nulls AND Holm z < 0.05) | **74**: 41 gained, 33 lost; margin median 19, range 1 to 191; 36 at margin >= 20, 17 at >= 40 | RS §14 + same file |
| beat all nulls but not candidates | ULK3 (Holm z 1.0); STK38L and MAPK6 (degenerate null, no z) | same file **[new]** |
| suppressed by real pairing | 133 kinases with real shift at least 20 ranks below the null maximum | same file **[new]** |
| non-catalytic candidates | 8: BCR, BLVRA, CERT1, KHK, PCK1, PFKP, PIK3R1, PRKAG2 | RS §13, same file |
| catalytic flag | 407 of 435 catalytic, 28 not | RS §9 |
| strata, candidates / tested | poor 32/108 (29.6%), average 24/94 (25.5%), rich 18/97 (18.6%) | RS §14 |
| small margins | RPS6KA2, SRC, TEC 1; CLK3, DYRK1A, PTK2 2; MERTK, PRKCI, MET 3; MAST3 least secure (null max 176) | RS §14 |
| top 15 by margin | GAK 191, MAP3K11 166, MYLK 114, EEF2K 109, ABL2 99, TAOK2 96, LATS1 77, TAOK1 77, BMP2K 76, KHK 75, RPS6KA4 72, BCR 72, PCK1 67, CERT1 60, STK39 54 | RS §14, `outputs_v3/after_v3b/after_v3b.txt` |
| Test 2 labels of the 74 | both 51, phospho 12, protein 11 | same file **[new]** |
| RokaiXplorer runs | minsubs 2: 162 kinases, 148 significant at FDR 0.1; minsubs 1: 234 kinases | RS §5 |
| RokaiXplorer vs the 74 | minsubs 2: 25 scored, 9 agree in direction; minsubs 1: 39 scored, 16 agree | same file **[new]** |
| site pairs | 33 catalytic kept pairs from 17 kinases pass the 10th-best selection-adjusted null in all 50 nulls; 14 also pass the best-gain test; 0 are known PhosphoSitePlus pairs; strict cancer ranks 13 to 140 of 299 | RS §14 **[kinase count, known-pair count new]** |
| top 10 site pairs | SRC HSPB6-S16, PTK2 SYNPO2-S363, SRC SCLY-S66, PTK2 NEXN-S365, EEF2K HEPACAM-S368, PKN1 PAICS-S27, PKN1 CUL4B-T49, PKN1 EML4-S138, PRKAA1 PPP1R11-S77, ERBB2 CYB561-S247 | RS §14 |
| CDKL5 | strict candidate: shift +18 (lost), null max 13, margin 5, Holm z 3.1e-7. RokaiXplorer top kinase at minsubs 2 (z 24.15, up). At SQSTM1 its strict rank worsens (T269 211 to 221, S272 215 to 222); in every null it improves (169 to 188) | RS §8, §12, `outputs_v3/strict50/site_null/site_null_report.txt` |
| differential sites, Welch | 13,051 tested; 10,663 at BH < 0.05; **1,854** at BH < 0.05 and abs. log2FC >= 1 (742 up, 1,112 down) | RS §6 |
| paired check | numbering gives 165 complete pairs (inferred); paired t-test 1,850, 1,849 shared, 5 Welch only, 1 paired only, no direction changes | RS §13 |
| SQSTM1 in CoPheeMap | T269 log2FC 1.94, BH 3.1e-37; S272 1.58, BH 2.9e-30 | RS §8 |
| Residual2Vec | matrix factorization infeasible (528 million nonzeros, 3.93 GiB array); SGD 4.8 min and 2.2 GiB per embedding; hub rho -0.30 (spectral -0.36); seed control 299 of 299 flagged, median seed shift 65 vs 80 real (strict), 102 vs 110 (all sites); 14 beat all 20 nulls; 0 candidates | RS §13, §14 |
| runtimes | first sweep 3.46 h, peak 3.98 GiB; second sweep 12.24 h; spectral null 10.1 to 10.8 min; Residual2Vec run 17.8 to 22 min; peak about 4.0 GiB | RS header, `outputs_v3/logs/run_overnight_v3b_20261106_224118.log` |

## 2. Abstract

| Sentence | Now | Must say | Source |
|---|---|---|---|
| data sentence | co-phosphorylation from 18 HCC and 18 adjacent samples | Experiment 1: 18 + 18 workbook. Experiment 2: CoPheeMap, 165 tumor and 165 normal | §1 |
| evaluation sentence | LOO over 420 kinases and 6,909 trials | keep for Experiment 1 and add the Experiment 2 design in one clause: healthy vs cancer rank shift against 50 degree-preserving nulls | RS §14 |
| Experiment 2 sentence | two graphs of 19,480 nodes | two graphs of 32,523 nodes that differ only in co-phosphorylation (98th percentile) | RP §4 |
| result sentence | the three tests nominate SQSTM1 T269 and S272 | in aggregate the real shift is smaller than the null's (15 vs 29 ranks), yet 74 of 299 liver-detected kinases beat all 50 nulls and pass Holm, poorly annotated kinases at the highest rate (29.6% vs 18.6% rich), with 33 kinase-site pairs passing a selection-adjusted null | §1 |
| **remove** | SQSTM1 as the nominated candidate | | |

Length is unchanged: one paragraph of the same size.

## 3. Chapter I: Introduction

| Section | Now | Must say | Source |
|---|---|---|---|
| 1.2 strata paragraph | 420 kinases split 166 / 133 / 121 | keep for Experiment 1; add that Experiment 2 tests the 299 detected kinases, 108 / 94 / 97 | RS §14 |
| 1.3 data paragraph | 18 tumor and 18 non-tumor samples were available | the 36-sample workbook (Experiment 1) and the 330-sample CoPheeMap HCC cohort (Experiment 2) | RP §2 |
| 1.3 p62 sentence | Umemura et al. is "directly relevant to the candidate reported in Chapter V" | **remove** the link to a candidate. Keep or drop the p62 sentence; it no longer motivates anything | |
| 1.4 RQ answer paragraph | the change acted through degree; the framework is a result | add that on CoPheeMap the aggregate shift is still below the null, but a per-kinase rule against 50 nulls leaves 74 candidates | §1 |
| 1.5 contribution 1 | 19,480 nodes; byte-identical; 1,133 undeclared proteins fixed | 32,523 nodes, 85 million pairs computed blockwise, p98 chosen from a table of eight rules, all 14,596 labels kept. Keep the audit defects (they are Experiment 1 findings). Byte-identity only after it is rechecked (section 11) | RP §4 to §6 |
| 1.5 contribution 2 | spectral repair numbers | unchanged; "0 of 432" now also holds on CoPheeMap | RS §1 |
| 1.5 contribution 3 | framework applied to the original design | unchanged; add the selection-adjusted per-site null and the Holm rule as part of the framework | RS §11, §13 |
| 1.5 contribution 4 | SQSTM1 pair +3.1 to +4.0 log2; 1,548 differential sites under a batch-aware model, 659 shortlisted | 74 kinase candidates and 33 kinase-site pairs; 1,854 differential sites (Welch, confirmed by a paired check at 1,850) | §1 |
| 1.7 structure | Chapter V Part D is "the candidate" | Part D is "the candidates": kinase list, site pairs and the CDKL5 disagreement | |
| header note | "Draft 2026-11-03..." block quote | **remove** (project history; WRITING_RULES) | |

## 4. Chapter II: Background

| Section | Now | Must say | Source |
|---|---|---|---|
| 2.6, data paragraph (lines 265 to 270) | describes only the 18 + 18 Gao et al. subset | add CoPheeMap HCC (Zenodo record; the publication must be verified before citing, section 12) | RP §1 |
| 2.5.3 degree bias | no mention of Residual2Vec | add one paragraph: Residual2Vec debiases walk embeddings against a random-graph null (Kojaku et al., 2021; verify DOI before adding) | RS §13 |
| 2.8 evaluation pitfalls | selection effects not covered | optional: one paragraph on selection when a top-k list is tested against nulls (motivates the selection-adjusted null) | RS §11 |

## 5. Chapter III: Data and Graph Construction

The chapter keeps all of its Experiment 1 material. The Experiment 2
material is rewritten around CoPheeMap. Fix the section cross-references
while editing: the overview cites 3.4 to 3.10 for content that sits under
other numbers.

| Section / table | Now | Must say | Source |
|---|---|---|---|
| header note | "Draft 2026-11-03 ... Supersedes" | **remove** | |
| 3.1 overview | "the eighteen non-tumor ... the eighteen tumor samples" | Experiment 2 reads 165 Normal and 165 Tumor CoPheeMap samples; the shared-node rationale stays | RP §1 |
| 3.2 Experiment 1 | as written | unchanged | |
| 3.3 Table 3.3 raw sources | liver proteomics row 444 + 6,571 | split into two rows: the workbook (Experiment 1) and CoPheeMap (57,919 phospho rows, 11,175 protein rows, Experiment 2) | RP §2 |
| 3.3.1 workbook | batch layout, no pairing, Gao et al. subset, unnormalized | keep, framed as Experiment 1 data. **Remove** the batch-layout and pairing sentences that only served SQSTM1 and the differential analysis | |
| **new 3.3.2** CoPheeMap HCC | none | Zenodo record and checksum; log2 intensities; `-inf` as missing; 70% coverage filter (13,132 / 8,369); variant counts; the inferred pairing (column i of Normal and Tumor differ by one, 165 pairs) | RP §1, §2 |
| **new 3.3.3** site mapping | none | 15-residue window mapping to UniProt canonical: 13,062 / 6 / 64; 343 positions shift; 13,051 distinct site nodes; 905 with a known kinase | RP §3 |
| 3.4 node set, Tables 3.4 and 3.5 | strict vs union variant, 19,480 nodes | **remove the strict/union comparison.** New node set: every measured site and protein plus PhosphoSitePlus kinases and substrate sites plus DEPOD. New composition table: 32,523 / 22,445 / 10,078, with measured counts and kinase and phosphatase counts (count roles from the node table) | RP §4 |
| 3.5 Table 3.6 relations | union counts, 4,903,876 rows | CoPheeMap counts: protein_same_pathway 1,922,579; ctrl pos/neg 849,090 / 854,066; cancer pos/neg 841,756 / 861,401; PPI 146,338; has_site 22,445; site_same_pathway 20,001; phosphorylates 14,596; dephosphorylates 946; total 5,533,218. Recompute the shared subtotal and per-graph totals from the meta file | RP §4, `outputs_v3/graph/copheemap_meta.json` |
| 3.5.1 co-phosphorylation | 80th percentile of the pooled abs. r, at least 6 of 18 channels; n_common table; 618 same-peptide edges | p98 per sign, pairwise-complete Pearson with at least 6 shared samples, computed blockwise without holding the pair list. **New table:** the eight edge rules (p95 to p99.5, top25 to top100) with edges, cut-offs, sites kept and Jaccard. State why p98 was chosen (same order as Experiment 1, 12,834 / 12,968 sites keep an edge, about 1,000 lose all edges at p99). **Remove** the n_common table, its paragraph and the same-peptide paragraph (CoPheeMap is site-level) | RP §5, §6, `outputs_v3/edge_rules/edge_rule_table.csv` |
| Figure 3.2 | n_common distribution of the union build | **replace** with the co-phosphorylation distribution (Normal and Tumor, p98 and p80 marked) | `outputs_v3/figures/cophos_distribution.png`, `_bins.csv` |
| 3.5.2 clique caps | HIST1H3A / RHO / SLC9A3R1 example from the union build | keep the non-monotonicity point; the example stays only if it is rechecked on CoPheeMap, otherwise state it without numbers | |
| 3.5.3 relations not enabled | PTMcode2 30,793 in union | recount on the CoPheeMap node set or drop the number | |
| 3.6 identifier handling, Table 3.7 | STRING map; 53 renames | add the CoPheeMap symbol resolution: 153 STRING symbols renamed, 147 site rows renamed, 1 ambiguous, 3 site names merge. Keep the truncated-map story (Experiment 1 finding) | RP §4 |
| 3.7, Table 3.8 | Experiment 2 column from the union audit | Experiment 2 column from the CoPheeMap audit (**to run**, section 11). Component row: 15 components, giant 32,348 of 32,384 | RP §4 |
| 3.8 phosphatase source | 946 edges | unchanged; 946 is the same in CoPheeMap | RP §4 |
| 3.9.1 referential integrity | union audit, 4 zeros | CoPheeMap audit (**to run**) | |
| 3.9.2 components | 70 / 21 / 24 on 19,476 nodes | 15 healthy, 15 cancer, giant 32,348 of 32,384; 139 nodes carry only phosphorylates. Base-only count to compute | RP §4 |
| Figure 3.3 | union component sizes | **recompute** on the CoPheeMap embedding graphs | |
| 3.9.3 reproducibility | byte-identical union md5s | recheck on CoPheeMap (build twice, about 3 min each) and report the md5s, or drop the claim | |
| **new 3.9.4** PhosphoSitePlus audit | none | organism filter, columns read, 0 node and 0 edge changes from iso or Greek-name cleaning | RS §13 |
| 3.10 summary | 19,480 nodes, 1,396,759 shared, 1,674,351 / 1,832,766 | 32,523 nodes, 1,703,156 / 1,703,157 co-phosphorylation edges, Jaccard 0.131. The open provenance sentence now concerns only the Experiment 1 workbook | RP §4, §5 |

## 6. Chapter IV: Methods

| Section | Now | Must say | Source |
|---|---|---|---|
| header note | "Draft ... Supersedes" | **remove** | |
| 4.2.4 concat | concatenation "is not used" with a pointer to 5.11 | decide (section 12): keep one sentence or remove. Its only measurement is on the replaced graph | |
| **new 4.2.5** Residual2Vec | none | the r2v-config null, why matrix factorization is infeasible at this size (528 million nonzeros), the SGD variant used (configuration-model negative sampling, 32 dimensions, window 10) and that it is stochastic, so it needs the seed control | RS §13 |
| 4.7.1 chunking | 14,930 sites x 432 = 6,449,760 pairs; peaks 3.27 to 3.72 | 22,445 sites x 432 kinases (count pairs from the run log); peak about 4.0 GiB | run logs |
| 4.8.1 null | twenty draws at 150 sites, five at all sites | 50 draws on all 22,445 sites; the per-site null and the selection-adjusted null use the same 50 | RS §10, §11, §14 |
| 4.8.2 seed control | expected zero for a deterministic embedding | add: for a stochastic embedding (Residual2Vec) it sets the noise floor | RS §14 |
| 4.9 intro | "three tests were specified" | drop "specified" (WRITING_RULES); describe the tests as they are | |
| 4.9.1 Test 1 settings | workbook input; minimum of three substrates | CoPheeMap input (165 Control, 165 Case, values written as 2^x because the tool takes log2 itself); minimum substrates 2 and 1, both sliders set alike; kinases read by z score because 148 of 162 are significant at FDR 0.1 | RP §7, RS §5 |
| 4.9.2 Test 2 | Filter A (protein sheet) and Filter B (phospho), neither applied | one rule: protein OR at least one phosphosite after the coverage filter (299 of 435). It defines the strict version. Explain why kinases are re-ranked among the 299 after scoring, not filtered before | RP §1, RS §12 |
| **new 4.9.3a** catalytic flag | none | UniProt and Pfam rule (PF00069, PF07714, kinase-domain features), 407 / 28, open cases FAM20C, ILK, CKB | RS §9 |
| 4.9.3 Test 3 | 150-site and all-sites runs; KS caveat; margin rule over both site sets with a direction clause | all 22,445 sites scored, then the strict filter (299 x 13,051). **New rule:** beat all 50 nulls AND null z test Holm < 0.05; margin reported only as effect size. **Rewrite the argument against standardizing**: the new rule does use z, so state that kinases with a degenerate null cannot pass (2 of the 77 that beat all nulls are lost this way) and why that is accepted. **Remove** the direction clause and the two-site-set language | RS §13, §14 |
| **new 4.9.3b** site-level candidates | none | per kinase, its top 10 measured sites by rank gain; keep a pair when the site is differential and agrees with the kinase's RokaiXplorer direction (minsubs 1); catalytic only; the per-site null and the selection-adjusted null (10th-best and best gain of each null's own top 10) | RS §7, §10, §11 |
| 4.9.3 limitations paragraph | margins upper bounds at twenty draws; 5 to 20 changed nothing | upper bounds at 50 draws; going from 20 to 50 kept all 73 candidates and added MAST3 | RS §14 |
| 4.9.4 cross-reference | Test 3 against KSEA and RokaiXplorer | RokaiXplorer only, at minsubs 2 and 1. KSEA was not run on CoPheeMap and stays an Experiment 1 analysis. Drop the companion substrate-overlap analysis (it served SQSTM1) | RS header, §5 |
| 4.9.5 KSEA | method plus SQSTM1 fold-change note | keep as an Experiment 1 method. **Remove** the "Section 5.15 shows a case" sentence | |
| **new 4.9.6** differential sites | none (method only in 5.19) | Welch t-test on log2 values, BH over 13,051 measured sites, cut-off abs. log2FC >= 1; paired t-test as a check on the inferred pairs | RS §6, §13 |
| 4.10 empirical p arithmetic | N = 20, n = 432, 206 kinases | recompute for N = 50, n = 299 (floor 1/51) | |
| 4.11 summary | two controls failed on Experiment 1 | add the Experiment 2 controls and their outcome in one sentence | |

## 7. Chapter V: Results

Parts A to D stay. Part A is unchanged. Parts B to D are rewritten.

| Section | Now | Must say | Source |
|---|---|---|---|
| header note and intro | "Draft ... Supersedes"; Part D "the single candidate" | **remove** the note; Part D reports "the candidates" | |
| 5.18 KSEA and the rankings | inside Part D | **move to Part A** (an Experiment 1 analysis), text unchanged | |
| 5.9 the rebuilt graphs | 19,480 nodes; strict variant not used | CoPheeMap graph counts; audit zeros (**to run**); 15 components; byte identity if rechecked. **Remove** the strict/union paragraph | §1 |
| 5.10 repair verified | per-dimension seed correlation on the union builds; table 419 / 0 / 424 at 150 sites | recompute the per-dimension correlation on the CoPheeMap healthy graph (**to run**, minutes). Table: real 428 of 432 KS Holm (all sites) and 297 of 299 (strict); seed control 0; one null's count from a null KS file | RS §1, **[new]** |
| 5.11 concat fails its seed control | concat 429 of 432 | **replace** with "Residual2Vec fails its seed control": 299 of 299 flagged, median seed shift 65 vs 80 real; 14 beat all nulls, 0 candidates; overlap with spectral 0 under the rule (5 of the 14 also spectral candidates, Jaccard 0.06, WNK1 opposite). Concat: per the 4.2.4 decision | RS §14 |
| 5.12 Test 1 | workbook run: 96 kinases, 55 significant, CDKL5 z 4.764 over 3 substrates | CoPheeMap runs: 162 / 234 kinases, 148 significant at minsubs 2; top z scores CDK6 26.67, CDKL5 24.15, RPS6KA2 21.30; the RET duplicate | RS §5 |
| 5.13 Test 2 | Filter A 21 / 2, Filter B 108, both 3 | protein 262, phospho 206, both 169, OR 299. **Remove** the old counts and the "not satisfiable" paragraph | RP §4 |
| 5.14.1 runs | 150-site and all-sites sweeps, 205 min | real comparison, seed control and 50 nulls on all 22,445 sites; then the strict filter; runtimes | §1 |
| 5.14.2 single-null result | 177 of 432 (41.0%), p = 2.0e-04; Wilcoxon 6.5e-06 | strict: 86 of 299 beat one null, p = 1.4e-13; median 15 vs 29; Wilcoxon p = 2.4e-11. The same direction as before: in aggregate the real edges move kinases less than a rewiring | **[new]** |
| 5.14.3 twenty nulls at 150 sites | 150-site table | **remove** (no 150-site set in Experiment 2) | |
| 5.14.4 all sites | 20 draws, 302 degenerate, replication across site sets | **replace** with "Fifty nulls": 77 beat all; 75 Holm z; 20 degenerate; 133 suppressed | §1 |
| 5.14.5 selection rule | margin >= 20 in both sets: 62; 38 discarded by the z rule | candidates 74 (41 / 33), margin median 19; the three that beat all nulls but fail; 36 at margin >= 20 and 17 at >= 40 as effect-size bands; 20 to 50 nulls kept all 73 | RS §13, §14 |
| **new 5.14.6** strata | none in Part C | poor 29.6%, average 25.5%, rich 18.6%; new strata figure | RS §14 |
| 5.14.6 candidates table, Figure 5.5 | GSK3A ... AKT2 from the old all-sites run | top 15 by margin with shift, null max, margin, stratum, Test 2 label and catalytic flag. Small-margin note (nine at 1 to 3 ranks, MAST3). Figure 5.5 redrawn from strict50 | RS §14, `outputs_v3/strict50/holm/test3/test3_v3_kinases.csv` |
| 5.14.7 cross-reference | KSEA and RokaiXplorer table, 7 agree in all three, BAD cluster | RokaiXplorer only: 25 scored and 9 agree at minsubs 2, 39 scored and 16 agree at minsubs 1. **Remove** the KSEA column and the seven-kinase list | **[new]** |
| Part D title and intro | "The candidate", one phosphosite pair | "The candidates": site-level pairs and one disagreement | |
| 5.15 to 5.15.5 SQSTM1 | four estimators, batches, F46-F48, protein level, KSEA crediting; Figure 5.6 | **remove entirely**, Figure 5.6 included | |
| **new 5.15** site-level pairs | none | 33 pairs from 17 kinases pass the 10th-best selection-adjusted null in all 50 nulls; 14 also pass the best-gain test; top 10 table (strict ranks); 0 known pairs; cancer ranks 13 to 140 of 299; non-catalytic kinases excluded; ILK flagged as a pseudokinase | RS §11, §14, **[new]** |
| 5.16 four kinases on the pair | table of CDKL5, MAPK12, MAPK13, CDK1 with KSEA and Test 2 "not detected" | **replace** with "CDKL5: activity up, predicted relevance down": strict candidate with margin 5; RokaiXplorer z 24.15; at SQSTM1 its rank worsens in the real cancer graph and improves in every null; SQSTM1 sites up (log2FC 1.94 and 1.58). MAPK12 is not in the strict set; CDK1 and MAPK13 are | RS §8, §12, **[new]** |
| 5.17 what the agreements rest on | KSEA substrate overlap, BAD cluster, SQSTM1 dominates KSEA | **remove** (KSEA is not run on CoPheeMap) | |
| 5.19 differential sites | 2,973 tested, 1,548 batch-aware, 659 shortlisted, 643 change with batch; unpaired; protein 91.7% empty | 13,051 tested; 10,663 BH; 1,854 with fold change (742 up, 1,112 down); paired check 1,850, 1,849 shared. **Remove** batch, centering and the 91.7%-empty protein sentences | RS §6, §13 |
| 5.20 Table 5.1 controls | rebuilt Test 3 row: real below null, p = 6.5e-06; concat row | CoPheeMap rows: null in aggregate, failed (15 vs 29, p = 2.4e-11); null per kinase, 77 beat all 50; seed control spectral passed (0); Residual2Vec failed (299 of 299). **Remove** the concat row unless kept | §1 |
| 5.20 Table 5.2 RQ answers | 419 of 432 at 150 sites; real smaller than null; one candidate (SQSTM1) | RQ1: 297 of 299 shift (strict), seed control 0. RQ2: aggregate no (real below null), per kinase 74 candidates against 50 nulls. RQ3: 74 kinases and 33 site pairs, none known, all predictions to test | §1 |

## 8. Chapter VI: Discussion

| Section | Now | Must say | Source |
|---|---|---|---|
| header note | "Draft ..." | **remove** | |
| 6.1, 6.2 | Experiment 1 mechanism | unchanged. One sentence in 6.2: on CoPheeMap at p98 the aggregate result still sits below the null | **[new]** |
| 6.1.1 positive result | repair verified, 0 of 432 | unchanged; add that it holds on CoPheeMap | RS §1 |
| 6.3 the candidate | SQSTM1 magnitude, batches, four kinases, agreement counted twice | **rewrite** as "What the candidates are": 74 kinases selected per kinase against 50 nulls although the aggregate fails; poor kinases at the highest rate; small margins; 8 non-catalytic; site pairs are predictions with mid-list cancer ranks and none known; CDKL5 shows that Test 1 and Test 3 measure different things | §1 |
| 6.3.1 literature | p62 and the four SQSTM1 kinases | **remove**, or shrink to the CDKL5 note if 5.16 keeps SQSTM1. A short literature check of the top candidates (GAK, MAP3K11, MYLK, EEF2K, ABL2) is optional and would need verified citations | |
| 6.4 cohort | Gao et al. subset of 18 + 18 | Experiment 2 uses the full CoPheeMap HCC set; keep one sentence on the Experiment 1 subset | RP §1 |
| 6.4 pairing | no pairing possible | pairing inferred from sample numbering (165 pairs); a paired test gives the same differential set (1,850 vs 1,854); correlations remain unpaired | RS §13 |
| 6.4 protein correction | protein sheet 91.7% empty, 0 of 659 | CoPheeMap has a protein table (11,175 genes, 19% missing), but no site change was protein-corrected | RP §2 |
| 6.4 margins | twenty rewirings; twelve of sixty-two within three ranks | 50 rewirings; nine candidates within three ranks; the z rule cannot pass degenerate nulls | RS §14, **[new]** |
| 6.4 concat | 429 of 432 | Residual2Vec: seed noise as large as the signal, so no second embedding confirms the spectral list | RS §14 |
| 6.4 Test 2 unsatisfiable | 2 of 435 | **remove**; Test 2 now defines the strict version (299) | |
| 6.4.1 known defects | Experiment 1 defects | unchanged | |
| 6.5 threats | null too strong; repair changes ranks; F46-F48 batch | keep the first two; **replace** F46-F48 with the selection effect at the site level (addressed by the selection-adjusted null) and the single-embedding dependence (Residual2Vec unusable) | RS §11, §14 |
| 6.6 summary | a phosphosite pair nominated | a kinase list, 33 site pairs and a differential set from 330 samples | §1 |

## 9. Chapter VII: Conclusion

| Section | Now | Must say | Source |
|---|---|---|---|
| header note | "Draft 2026-11-03." | **remove** | |
| 7.1 RQ1 | 419 of 432 at 150 sites, direction agrees across site sets | 297 of 299 (strict); seed control 0 | **[new]** |
| 7.1 RQ2 | real smaller than the null (6.5e-06; 41.0%) | the aggregate result holds on CoPheeMap (15 vs 29; p = 2.4e-11), and per kinase 77 beat all 50 nulls, 74 pass Holm | §1 |
| 7.1 RQ3 | SQSTM1 with three weaknesses; 1,548 / 659 differential sites | 74 kinases (8 non-catalytic, nine at margins of 3 or less); 33 site pairs; 1,854 differential sites | §1 |
| 7.1.1 contributions | two-graph construction; SQSTM1; 1,548 | CoPheeMap construction at scale (blockwise r over 85 million pairs); candidate list and site pairs; 1,854 differential sites | §1 |
| 7.1.2 claims not supported | eight Experiment 1 claims | keep. Optionally add Residual2Vec as a replication: not supported (seed noise) | RS §14 |
| 7.2 recommendations | five | keep. Optionally add a sixth: test top-k selections against nulls that make the same selection | RS §11 |
| 7.3.2 extend the null sweep | beyond twenty | **done** (50). Replace with "test the small-margin candidates against more nulls or a weaker null" | RS §14 |
| 7.3.3 validate SQSTM1 | immunoblot plan by batch, knockdowns | **rewrite**: validate the strongest site pairs passing both null tests (for example PTK2 SYNPO2-S363, SRC HSPB6-S16, CLK1 pairs) by kinase knockdown or inhibition with a phospho readout. Batch language goes | RS §14 |
| 7.3.4 dataset and pairing | obtain the source study; recover pairing | **remove** for Experiment 2 (the data are public and the pairing is inferred); confirming the pairing from the data provider can stay as one sentence | RP §2 |
| 7.3.5 protein correction | no protein data | protein data now exist; protein-corrected differential sites are the next step | RP §2 |
| **new 7.3.x** second embedding | none | a stable debiased embedding (for example Residual2Vec matrix factorization on a larger machine, or seed-averaged SGD) to confirm the spectral list | RS §13, §14 |
| 7.4 closing | "two deliverables that do not depend on the graph" | candidate list, site pairs and differential sites | |

## 10. Appendices and front matter

| Appendix | Now | Must say | Source |
|---|---|---|---|
| intro | seven appendices | adjust if B gains a part | |
| A.1 environment | HEAD `3326851` | current HEAD at writing; add the separate Residual2Vec venv (torch 2.15 CPU, faiss 1.15, numba 0.68, commit 51d180c of the package) | RS §13 |
| A.2 graph | `rebuild_network` union and strict at `58ec4be` | `src.graph.build_copheemap_network` at `eefa029`; `preprocess_copheemap.py`, `map_sites_uniprot.py`, `edge_rule_table.py`, `verify_blockwise_corr.py`; byte-identity row only after the recheck | RP §7, §10 |
| A.3 audit | union audit | CoPheeMap audit command (**to run**); `psp_audit_v3.py` | RS §13 |
| A.5 tests | old Test 1 to 3 commands and commits | `run_rokai_prep --source copheemap` and the two exports; `run_kinase_filters --source copheemap`; `run_overnight.ps1` and `run_overnight_v3b.ps1`; `strict_v3`, `strict_holm_v3`, `after_v3b`, `sheets_v3b`; `site_candidates_v3`, `site_null_v3`, `catalytic_v3`, `diffsites_v3`, `paired_check_v3`, `cophos_distribution_v3`; `r2v_embed.py`, `r2v_feasibility_v3.py`. **Remove** `test3_substrate_overlap` and `sqstm1_lead_site` | RS Files |
| A.6 regenerating the list | `test3_candidates.py` | `strict_holm_v3` and `after_v3b`; they count null files in their header | |
| B the shortlist | 62 rows, KSEA and Rokai columns, landscape | 74 rows from `candidates_v3.xlsx` sheet `strict_test3_kinases_50nulls`: shift, null max, margin, Holm z, stratum, Test 2, catalytic, RokaiXplorer z at minsubs 2 and 1 | `outputs_v3/advisor_package/candidates_v3.xlsx` |
| **new B.2** site pairs | none | 33 rows from sheet `strict_site_pairs_50nulls` | same |
| B.2 suppressed | 120 kinases | 133 kinases; recompute the five smallest | **[new]** |
| C differential deliverable | 2,973 / 1,548 / 659 / 643, batch, centering | 13,051 / 10,663 / 1,854 (742 / 1,112); paired check; file `outputs_v3/diffsites/diffsites_all.csv`. **Remove** the batch and centering rows and limitations | RS §6, §13 |
| D.4 null listing | unchanged | unchanged | |
| D.5 selection rule | margin code over two site sets | the Holm rule code (`strict_holm_v3.py`: `beats_all_nulls_all & (holm_z < 0.05)`) | |
| **new D.6** selection-adjusted null | none | the per-null top-10 comparison from `site_null_v3.py` | RS §11 |
| E.1 hardware | unchanged | unchanged | |
| E.2 runtimes | Test 3 150-site and all-sites rows | CoPheeMap: graph build 2.6 min; first sweep 3.46 h; second sweep 12.24 h; spectral null 10.1 to 10.8 min; Residual2Vec run 17.8 to 22 min | §1 |
| E.3 memory | 6,449,760 pairs, peaks 3.41 to 3.72 | CoPheeMap pair count and peak about 4.0 GiB; Residual2Vec 2.2 GiB in its own process; matrix factorization out of memory | RS §13, logs |
| F | Experiment 1 tables | unchanged | |
| G.1 figures | union and workbook sources | new sources for 3.2, 3.3, 4.2, 4.3, 5.5, the strata figure and the optional site-pair figure; 5.6 removed | |
| G.2 tables | union meta files | CoPheeMap meta file, edge-rule table, strict50 outputs | |
| G.3 raw inputs | nine sources | add the CoPheeMap archive (Zenodo record, md5 `6b67ac84db568b9fc6b77950d7f06a70`) and the UniProt files (reference proteome 2026_03, domain table 2026_04) | RP §1, §3, RS §9 |
| front matter | lists of figures and tables | regenerate after the figure changes | |
| references | no CoPheeMap, no Residual2Vec | add both once verified (section 12) | |

## 11. Figures and computations needed

**New or redrawn figures**

| Figure | Content | Data |
|---|---|---|
| 3.2 (replaces n_common) | co-phosphorylation r distribution, Normal and Tumor, p98 and p80 lines | exists: `outputs_v3/figures/cophos_distribution.png` and `_bins.csv` |
| 3.3 | component sizes of the CoPheeMap embedding graphs | to draw from `outputs_v3/graph/` |
| 4.2, 4.3 | eigenvalue spectrum and per-dimension seed correlation on the CoPheeMap healthy graph | to compute (minutes; `make_figures.py` pointed at the new graph) |
| 5.5 | candidate margins: real abs. shift against null max over 50 nulls, 74 candidates marked, 133 suppressed marked, degenerate nulls distinguished | `outputs_v3/strict50/holm/test3/test3_v3_kinases.csv` |
| new 5.x | strata shares: candidates / tested for poor, average and rich (bars with counts) | same file |
| optional new 5.y | site pairs: real gain against the highest null 10th-best gain, 14 best-test passers marked | `outputs_v3/strict50/holm/site_null/site_null_pairs.csv` |
| optional | CDKL5 at SQSTM1: real healthy and cancer rank against the 50 null cancer ranks | `outputs_v3/strict50/rank_shift/` |
| removed | 5.6 (SQSTM1 by batch) | |

**Short computations (no long run)**

1. Add the **[new]** numbers of section 1 to RESULTS_SUMMARY as section 15,
   with the script that produces them.
2. Run the referential-integrity audit on the CoPheeMap graph (Tables 3.8 and
   3.9.1).
3. Build the CoPheeMap graph a second time and compare md5s (two builds of
   about 3 minutes each).
4. Run the spectrum and per-dimension seed correlation on the CoPheeMap
   healthy graph (Figures 4.2 and 4.3, Section 5.10).
5. Count the components of the base-only CoPheeMap graph and recount PTMcode2
   and the clique-cap example, or drop those numbers.
6. Fix the stale "of 435 kinases" label in the strict site-null report (the
   strict scale is 299) before quoting it.

## 12. Open decisions

1. **Concat:** remove 5.11 and 4.2.4's pointer entirely, or keep one
   sentence. Its only measurement is on the replaced graph. Recommended:
   remove it and let Residual2Vec carry the "second embedding" role.
2. **CoPheeMap citation:** the Zenodo record is known. The publication behind
   it, and the original cohort it reprocesses, must be verified before Chapter
   II and III cite them. Residual2Vec also needs a verified reference.
3. **The z rule and degenerate nulls:** Chapter IV argued against
   standardizing. The Holm rule uses z, so STK38L and MAPK6 (beat all nulls,
   degenerate) are excluded. Say so in 4.9.3, or treat a degenerate null that
   is beaten as passing.
4. **CDKL5 section:** keep it as the one case study (recommended, since it
   links Test 1 and Test 3), or reduce it to a line in 5.14.7.
5. **Strata in Part C:** the shares rose under the Holm rule (poor 17.6% to
   29.6%). Report the Holm figures as primary and the margin-20 figures (19,
   12 and 6) only as a sensitivity line.

## 13. Removed material, collected

- SQSTM1 T269/S272 as the main candidate: abstract, 1.3, 1.5, 5.15 to 5.17,
  6.3, 6.3.1, 7.1 RQ3, 7.3.3, Figure 5.6, A.5 `sqstm1_lead_site`.
- The 36-sample batch caveats: the six-batch layout in 3.3.1, F22-F24 and
  F46-F48, the batch-aware differential model, the 643 batch-dependent sites,
  per-channel centering, 6.5's batch threat and the batch steps of 7.3.3.
- The old Test 2 counts (Filter A 21 and 2, Filter B 108, 3 in both) and the
  "not satisfiable" argument: 4.9.2, 5.13, 5.14.7, 5.16, 6.4. No count of 22
  appears in the built chapters; the nearest is Filter A's 21.
- The union and strict node-set variants (19,480 and 7,859 nodes) and
  Tables 3.4 and 3.5 as they stand.
- The n_common table, Figure 3.2 as it stands and the 618 same-peptide edges.
- The 150-site sweep, the single-null analysis at 150 sites, the
  two-site-set candidate rule and its direction clause, the 62 candidates and
  the 120 suppressed kinases.
- The KSEA cross-reference in Test 3, the seven kinases agreeing in all
  three tests, and the BAD S75/S118 overlap. KSEA itself stays in Experiment 1.
- The 1,548 / 659 differential sites and the "no pairing possible" and
  "protein sheet 91.7% empty" limitations.
- Concat results (pending decision 1).
- All "Draft 2026-11-0x ... Supersedes" header notes (WRITING_RULES).

## 14. Page estimate

The PDF is 143 pages now.

| Part | Removed | Added | Net |
|---|---|---|---|
| abstract, Chapter I | 0.5 | 0.5 | 0 |
| Chapter II | 0 | 0.5 to 1 | +0.5 to +1 |
| Chapter III | 3 (variants, n_common, same-peptide) | 4 (CoPheeMap data, mapping, edge-rule table, PSP audit) | +1 |
| Chapter IV | 1 (two-site rule, KSEA cross-reference) | 3 (Residual2Vec, Test 2, catalytic, site null, differential) | +2 |
| Chapter V | 9 (5.14.2 to 5.14.4, 5.15 to 5.17, Figure 5.6) | 6.5 (aggregate, 50 nulls, strata figure, site pairs, CDKL5) | -2.5 |
| Chapter VI | 2.5 (6.3, 6.3.1) | 1.5 | -1 |
| Chapter VII | 1.5 | 1 | -0.5 |
| appendices | 3.5 (62-row table, old commands) | 5 (74-row and 33-row tables, new commands) | +1.5 |
| **total** | about 21 | about 22 to 23 | **+0.5 to +2** |

Expect about 143 to 145 pages. About 20 pages are rewritten in place. The
range is plus or minus 3 pages, depending mainly on decisions 1, 4 and 5 and
on whether the optional figures go in.
