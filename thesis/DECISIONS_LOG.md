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
