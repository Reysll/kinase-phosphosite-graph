# Decisions log

One line per decision taken without asking, with the reason. Items marked
NEEDS are for the student or the advisor.

## Stage 1 (slides), 2026-11-12

- The 99.3% kinase-only variance figure was measured on the model with kinase and site embeddings plus the motif feature (v4), not on v3; slides and thesis attribute it to "the model with kinase embeddings as features" (RESULTS_SUMMARY section 16, outputs_v5/smoke/smoke_report.txt).
- Candidate margins: across all 23 v5 candidates the margin over the null maximum is 1 to 5 ranks; RESULTS_SUMMARY section 16's "2 to 5" describes its top 15. The 1 to 5 range is used everywhere and a clarifying line was added to section 16 with its source.
- Candidate order: margin, then |median shift| (ties in margin are common); slide 9 shows the 11 candidates with margin of at least 3 instead of an arbitrary top 10.
- Known-pair recovery (median rank 24/25) is reported as recovery of training labels, not held-out accuracy, because the v5 model is trained on all PhosphoSitePlus pairs.
- Slide 3 calls the normal samples "adjacent normal, paired one to one by sample number"; the pairing is inferred from the numbering (RESULTS_SUMMARY section 13).
- Template: the project deck "Advisor meeting - project status.pptx" (its slides removed, theme, colors and logo kept).
- Residual2Vec citation: NeurIPS 2021 (Advances in Neural Information Processing Systems, Vol. 34), verified on arXiv and the NeurIPS proceedings page; Crossref has no DOI for the proceedings paper, so the arXiv DOI 10.48550/arXiv.2110.07654 is cited. No page range is shown on the proceedings page.
- NEEDS (TODO): CoPheeMap has no known paper citation; the data are cited as Shi, Z. (2024), HCC multiomics data [Data set], Zenodo, https://doi.org/10.5281/zenodo.14553766 (creator and date from the Zenodo record). Replace with the CoPheeMap publication when known.
- Slide 13 says "Thesis completion, December 2026" because no defense date is recorded.

## Stage 2 (Chapters III and IV), 2026-11-12

- Model names in the thesis body: embedding-feature model (v3), motif-augmented model (v4), pair-only model (v5); "v3/v4/v5" are not used in prose.
- Measured sites with a known kinase: 908 of 13,051 in the built graph (REDO_PLAN's 905 is the pre-build projection); slide 2 corrected to 908 (7.0%).
- Byte-identity of the Experiment 2 build is not claimed: the earlier md5 check was on the replaced shared-node build and no graph build was allowed in this run. Chapter III cites the block-wise verification and the provenance record instead. NEEDS: build the CoPheeMap graph twice and compare md5s if the claim is wanted.
- Table 4.1 and Figure 4.2 (repair verification) are kept, described as two builds of a shared-node graph from the Experiment 1 workbook; recomputing them on CoPheeMap would need new embeddings. Figure 4.3 is the CoPheeMap spectrum from saved eigenvalues (v4 smoke test), and the figures were renumbered so they appear in order.
- The concatenated embedding section was removed (its only measurement was on the replaced graph); Residual2Vec takes the "second embedding" role.
- RokaiXplorer network settings (annotation sources, network components) are not stated for the CoPheeMap runs because they were not recorded; only reference proteome, phospho only, sample groups, minimum substrates 2 and 1 and FDR 0.1 are stated.
- Table 3.8 drops the per-rule cutoff columns (they wrapped mid-value); the p98 cutoffs are in the text and every rule's cutoffs are in REDO_PLAN section 5.
- New computations from saved files, no build: thesis/analysis/copheemap_audit.py (integrity, composition, components, Figure 3.3) and the Kinase Library coverage of the strict set (37.8% of pairs without a percentile).

## Stage 3 (Chapters V to VII, abstract, appendices), 2026-11-12

- Chapter V has no Parts: Experiment 1 is Sections 5.1 to 5.9 (KSEA moved to 5.8, summary 5.9), Experiment 2 is Sections 5.10 to 5.24. Experiment 1 text is unchanged in substance; its three uncaptioned tables gained captions (Tables 5.1 to 5.3).
- RokaiXplorer: RESULTS_SUMMARY section 5's "largest |ZScore|" table lists only the v3 candidates. The overall extremes come from the export itself (scripts/rokai/data_v3/rokaixplorer_kinases_minsubs2.csv): CDK2 64.05, CDK1 63.94, CDC7 42.67 up; CAMK2G, PRKCZ, PRKG2 down. CDKL5 has the highest activity (+0.448) and the 10th-largest z. Slide 10 was corrected from "top kinase (z)" to "highest activity".
- Focus-site tally under pair-only vs embedding-feature (cancer): 11 known pairs better, 5 worse.
- The SQSTM1 candidate material, the batch caveats (F22-F24, F46-F48), the 1,548/659 differential sites, the 62-candidate shortlist, the 150-site sweeps and the concat results are removed. The SQSTM1 literature is kept for the CDKL5 case study (Section 6.4.1).
- Chapters I and II were updated for consistency (contributions, strata, data paragraph, Kinase Library and Residual2Vec paragraphs) and their draft header notes removed, although the task named only Chapters III to VII.
- Appendix B uses the pair-only tables (23 candidates, focus sites); the v3 74-row and 33-row tables of the old plan are not used. The v3 and v4 candidate lists are given as text in B.3. Listings D.3 and D.6 are condensed from the source and say so.
- Abstract trimmed to 347 words (one page).
- NEEDS (advisor): acknowledgments now read "...NIMHD award number U54MD019970, and by NIH award 2R01LM012980-05A1." The agency of the R01 is not named because it was not verified; the advisor's final wording is pending.

## Stage 4 (UTRGV formatting, ProQuest Rev 1), 2026-11-12

- Title page: "last two lines single spaced" read as the university and the date, single spaced at the bottom margin; the title's three lines are double spaced. The two flexible gaps (after the title and after the name) are equal and computed so the date ends at the bottom one-inch margin (measured 718 pt against 720).
- Committee page: "name block" read as "A Thesis / by / NAME", set single spaced; each committee member's name and role single spaced with a blank line between members.
- Abstract details: "pp." counts the pages of the PDF that carry text (165; blank pages excluded), tables and figures count the captions (47 and 13, appendices included), references count the reference-list entries (31). NEEDS: confirm with the Graduate College whether pp. should include blank or unnumbered pages.
- The table of contents is now generated by the build from the previous pass's PDF (not a Word field), to meet the "Page" label, no self-entry, hanging-indent and right-margin rules; it lists Level 1 and Level 2 headings, references, the appendix titles and the vita.
- Level 3 headings did not exist; three run-in Level 3 headings were introduced under Section 4.2.3 (The defect., The repair., A remaining limitation.).
- Captions are 12 pt and single spaced for both tables and figures; table bodies stay at 10 pt.
- Tables broken by Word are split at the break and continued under "Table X continued"; a table that would break within its first three rows (Table 3.3) is moved whole to the next page, and the move is kept sticky across passes.
- Appendix title pages carry a page number (arabic, continuing); the rules did not say to suppress it.
- Two Appendix A tables and one Chapter II table had no title; they were given titles (Tables A.1 to A.5, 2.1) so every table is titled and listed.

## Held-out evaluation, 2026-11-13

- Negatives for each fold use the full PhosphoSitePlus table to decide "known", so a held-out pair is hidden rather than turned into a negative; this keeps the negatives identical to the runs.
- Held-out rank is among all 299 kinases with no other known kinase removed, matching the training-recovery definition of Table 5.5 rather than Experiment 1's adjusted rank.
- Strata are taken from outputs_v5/kinase_report.csv (the same column as the candidate tables).
- New Table 5.6 inserted; former Tables 5.6 to 5.13 renumbered to 5.7 to 5.14. The stratum split went to Appendix B.4 (Table B.3) to keep Chapter V short.
- Chapter VI ("Known-pair recovery is measured on training labels") and Chapter VII 7.3.2 ("A Held-Out Evaluation of the Pair-Only Model") were rewritten because the held-out result made them false; 7.3.2 now proposes site-level and kinase-level folds. Slide 13's next-steps bullet changed for the same reason.
