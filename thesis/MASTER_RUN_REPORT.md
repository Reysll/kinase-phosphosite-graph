# Master run report, 2026-11-12

All four stages done, no long run started, nothing under outputs_v3/4/5 changed except one sourced line in RESULTS_SUMMARY.md (section 16: margins are 1 to 5 over all 23 candidates).

| Stage | Status | Commits |
|---|---|---|
| 1 Slides | done: 13 slides, notes 3 to 5 sentences, rendered and checked, `presentation/SLIDES_REPORT.md` | ee16847 (slide 2 and 10 fixes in 54cc5c8, 91801ef) |
| 2 Chapters III and IV | done: CoPheeMap data, mapping, p98 table and figure, audit, components; v3 to v5 progression with the 99.3% diagnosis, Kinase Library, strict set, paired shift, 50 nulls, Holm rule, seed control, TopK, RokaiXplorer, activity, differential sites, alternatives, 7-of-15 solver limitation | 1e71b7a (plan), 54cc5c8 |
| 3 Chapters V to VII, abstract, appendices | done: no Parts; Experiment 1 unchanged in substance; v5 results with v3/v4 ablations; CDKL5 at SQSTM1 S272 case study; Chapters I and II aligned | 91801ef |
| 4 UTRGV formatting | done: 25 of 25 rules pass in `thesis/build/FORMAT_CHECK.md`; 0 banned terms | b1f1296 |

**PDF:** 171 pages (6 blank), roman iii to xvii, arabic 1 to 147; abstract 2 pages, 347 words plus the details paragraph (165 pp., 47 tables, 13 figures, 31 references). It was 143 pages.

**Numbers that changed in the thesis:** Experiment 2 graph 19,480 to 32,523 nodes (165 + 165 samples); candidates 74 (v3 plan) to 23 (pair-only); known-pair median rank 25 of 299, 261 kinases in some top 10; the SQSTM1 pair as candidate and the 1,548/659 differential sites removed, replaced by CDKL5 at S272 (rank 3) and 1,854 sites; measured sites with a known kinase 908 (slide 2 was 905).

**Needs the student or advisor (DECISIONS_LOG.md):**
1. CoPheeMap has no publication citation; the Zenodo record (Shi, 2024) is cited. Replace when known.
2. Acknowledgments: "and by NIH award 2R01LM012980-05A1" added; agency and final wording pending the advisor.
3. Abstract "pp." counts pages with text (165); confirm the Graduate College's counting rule.
4. Byte-identical rebuild of the CoPheeMap graph is not claimed (no build allowed); rerun two builds if wanted.
5. RokaiXplorer network settings for the CoPheeMap runs were not recorded, so they are not stated.
6. The 99.3% figure was measured on the motif-augmented model (v4), not v3; the text says so.
7. RESULTS_SUMMARY section 5's z-score table covers v3 candidates only; overall extremes (CDK2, CDK1, CDC7) come from the export.
8. Sample pairing is inferred from numbering; confirm with the data provider.
