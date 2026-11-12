# Slides report: CWRU_results_2026-11-13.pptx

13 slides, 16:9, built by `presentation/build_slides.py` in the style of
"Advisor meeting - project status.pptx", rendered to `presentation/render/`
with `presentation/render_slides.ps1` and checked by eye (no overflow, no
shape outside the slide). Speaker notes: 3 to 5 sentences each.

1. Title: talk title, Salvador Leon Lopez, advisor Dr. Marzieh Ayati, UTRGV, CWRU audience and date.
2. Problem: 908 of 13,051 measured sites (7.0%) have a known kinase; 108 of 299 kinases have 5 or fewer known sites; context dependence; the question.
3. Data: CoPheeMap HCC (165 tumor, 165 normal, pairing inferred), 70% filter (13,132 sites, 8,369 proteins), UniProt window mapping (13,051 site nodes), PhosphoSitePlus human-only (14,596) and DEPOD (946).
4. Graph: 32,523 nodes, p98 cutoffs per condition, about 1.70 million correlation edges each, 15 components, with the co-phosphorylation distribution figure.
5. Model: four-step flow (spectral embedding, pair features, logistic regression, ranking 299 kinases at 13,051 sites); Kinase Library with 243 of 299 matrices; 511,744 training pairs.
6. Why pair-only: 99.3% kinase-only variance (measured with kinase embeddings as features) and the table 27/90/261 distinct top-10 kinases, 63/32/25 known-pair median rank.
7. Performance: 1,407 known pairs, median rank 24 healthy and 25 cancer, top 10 27.1% and 24.5%, top 20 44.8% and 44.5%, random baseline, training-label caveat.
8. Tumor context: diagram of the paired per-site shift, 50 degree-preserving nulls and the candidate rule; seed control 0 of 299.
9. Kinase results: 23 candidates, the 11 with margin of at least 3 (shift, % sites improved, null max, margin, stratum), strata 7.4/10.6/5.2%, margins 1 to 5 ranks.
10. Focus sites: NPM1 S70 (CDK2 1, CDK1 2), NPM1 T199, SQSTM1 S272 (CDKL5 3, log2FC 1.58, RokaiXplorer z 24.15), SQSTM1 T269, MCM2 S139 (CSNK2A1 2), TPX2 S738, with embedding-only ranks and the pairs that rank poorly.
11. Supporting evidence: RokaiXplorer (6 and 12 candidates scored, 2 and 5 agree), candidate expression (18 of 19 protein, 19 of 23 RNA at BH < 0.05), activity v1 vs v2 figure (41 of 108, 39).
12. Limitations and alternatives: effect size, design dependence (60/5/23, overlap 3 and 0), training-label recovery, 56 kinases without a matrix, solver 7 of 15 zero eigenvalues; pathway nodes and Residual2Vec with their numbers.
13. Next steps and questions: seed-stable debiased embeddings, held-out evaluation, validation of CDKL5 SQSTM1 S272, CDK2/CDK1 NPM1 S70, CSNK2A1 MCM2 S139; four questions for collaborators.
