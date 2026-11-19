# APA 7 citation and reference review

Read-only review of `thesis/chapters/references_list.md`, the in-text citations in every chapter and appendix, the formatting in `thesis/build/thesis.docx` and the printed PDF. Public records were consulted for bibliographic details: Crossref for 27 entries, Zenodo for the dataset and PubMed for one author list. Nothing was edited.

## Counts

| Item | Count |
|---|---:|
| Reference entries | 30 |
| Entries never cited | 0 |
| In-text works with no entry | 0 |
| Definite corrections | 9 |
| Corrections needing your source | 1 |
| Judgment calls | 4 |
| Citing sentences to check in full text | 24 |

## Findings

| Type | Where | Issue | Fix |
|---|---|---|---|
| Certain | Szklarczyk et al. (2023) | The title is cut short. | Add "for any sequenced genome of interest" at the end of the title. Crossref confirms the full title. |
| Certain | Zhang et al. (2018) | The title says p38delta. The published title uses the Greek letter. | Change p38delta to p38δ in the title. |
| Certain | Gao 2019, Johnson 2023, Milacic 2024, Umemura 2016, Yaron-Barir 2024 | The ellipsis is written `...`. APA 7 uses spaced periods. The counts are right: Crossref lists 27, 40, 24, 21 and 36 authors, and the first 19 and the last author all match. | Write `, . . . Last, F.` in all five. |
| Certain | 21 entries with page ranges | Ranges use a hyphen. APA 7 uses an en dash. | Change for example `3652-3661` to `3652–3661`. DOIs stay unchanged. |
| Certain | Damle 2019, Maier 2025, Thinwa 2024, Yılmaz 2021, Yılmaz 2024, Zhang 2018, Zhang 2022 | Article numbers lack the word Article. | For example `*24*(8), Article 100994`. |
| Certain | Yılmaz et al. (2021) | The issue is missing. Crossref gives issue 1. | `*Nature Communications, 12*(1), Article 1177`. |
| Certain | Shi, J., & Malik (2000) and Shi, Z. (2024) | Two first authors share a surname, so APA 7 requires initials in every in-text citation. | `(J. Shi & Malik, 2000)` on page 13 and `(Z. Shi, 2024)` on pages 3, 16 and 28. |
| Certain | Deznabi et al. (2020), page 9 | A direct quotation has no page number. | Add the page after confirming it in the article. The quotation is in the abstract, and the article starts on page 3652. |
| Certain | Quotations on pages 9 and 28 | The closing period falls outside the quotation mark. | American APA style places it inside: `kinases."` and `tissues."`. |
| Needs your source | Kojaku et al. (2021) | The entry names the NeurIPS proceedings but gives the arXiv DOI and no pages. I could not confirm the pages: the bibliographic service I tried refused automated access. | Take volume and pages from the NeurIPS proceedings page and use its URL, or cite the arXiv preprint as a preprint. |
| Judgment | Kojaku 2021 and Ng 2002 | The two NeurIPS entries use different forms. Ng follows the edited-book form, which is valid. | Use one form for both once the Kojaku details are confirmed. |
| Judgment | Taniguchi et al. (2016) | The published title has an em dash after SQSTM1. The entry uses a colon, which fits the no-em-dash rule but changes the title's punctuation. | Your choice. APA keeps a title's wording, and a colon is a common substitution. |
| Judgment | Milacic 2024, UniProt 2025 | "Pathway Knowledgebase" and "Universal Protein Knowledgebase" are capitalized. This is right only if you treat them as proper names. | Keep them as proper names, or use sentence case. Note that "Molecular signatures database" is lower case. |
| Judgment | Szklarczyk 2023, Deznabi 2020 | Published titles use an en dash in protein–protein and kinase–phosphosite. The entries use hyphens. | Optional. |

## Checks that passed

- "et al." always has its period, and it is used only for works with three or more authors.
- Two-author works use an ampersand inside parentheses. No narrative citation of a two-author work occurs, so the "and" form is never needed.
- Years are placed correctly in narrative and parenthetical citations.
- All three multiple-work citation strings are alphabetical and separated by semicolons.
- The list is alphabetical. `von Luxburg` is filed under V, which agrees with its in-text form.
- The format check confirms the hanging indent at 0.5 inch.
- In all 30 entries of `thesis.docx`, the journal or container title is italic, the volume is italic when present and the issue is not.
- All DOIs use `https://doi.org/`, and there are no retrieval dates. Ng et al. (2002) has a URL because it has no DOI.
- Shi, Z. (2024) has the right dataset form. The Zenodo record is a dataset by Shi, Zhiao, dated 2024, with no version to report.
- The two KDD papers have the right proceedings form, with pages and publisher.
- Author lists match Crossref. Crossref omits K. Greis from Linares et al. (2011), but PubMed lists Greis, so the entry is right.
- Every entry is cited at least once and every in-text citation has an entry.

## Claims to confirm in the full text

Earlier checks used abstracts. Each row gives the exact sentence and what to look for.

| Page | Work | Sentence | What to confirm |
|---|---|---|---|
| 105 | Linares et al. (2011) | Linares et al. (2011) report that CDK1 phosphorylates p62 at T269 and S272. | Check that the paper shows CDK1 phosphorylating p62 at both T269 and S272. |
| 105 | Linares et al. (2015) | Linares et al. (2015) place p38delta, the product of MAPK13, in a MEK3/6 cascade that phosphorylates p62 and links it to mTORC1 signaling, and Zhang et al. (2018) report the same kinase acting on SQSTM1 under proteasomal stress instead. | Check p38delta as the MAPK13 product, the MEK3/6 cascade, phosphorylation of p62 and the link to mTORC1. Check also whether the sites are T269/S272, because the lead sentence of this paragraph counts p38delta as having published support at the pair. |
| 105 | Zhang et al. (2018) | Linares et al. (2015) place p38delta, the product of MAPK13, in a MEK3/6 cascade that phosphorylates p62 and links it to mTORC1 signaling, and Zhang et al. (2018) report the same kinase acting on SQSTM1 under proteasomal stress instead. | Check that p38delta phosphorylates SQSTM1 under proteasomal stress and which residues are shown. |
| 93 | Thinwa et al. (2024) | Thinwa et al. (2024) report that CDKL5 binds p62 directly and phosphorylates it at T269 and S272, in antiviral autophagy in neurons. | Abstract supports this. Confirm the wording on direct binding, T269/S272 and neurons. |
| 105 | Thinwa et al. (2024) | Thinwa et al. (2024) report that CDKL5 binds p62 directly and phosphorylates it at T269/S272, in antiviral autophagy in neurons. | Abstract supports this. Confirm the wording on direct binding, T269/S272 and neurons. |
| 106 | Zhang et al., 2022 | Phosphorylation at the pair inhibits p62's autophagic receptor activity (Zhang et al., 2022), which is a mechanism that could matter in a disease where autophagy is dysregulated, but the inference from that to liver cancer is unsupported by anything cited here. | Abstract supports this. Confirm the direction of the effect on autophagic receptor activity. |
| 3 | Umemura et al. | The disease also supplies a relevant precedent: p62, the product of the SQSTM1 gene, is necessary and sufficient for liver tumor induction in mice and its abundance in non-tumor liver predicts recurrence (Umemura et al., 2016), and one of its phosphosites is the subject of the case study in Chapter V. | The abstract supports necessary and sufficient and recurrence after ablation. Confirm "acting through NRF2 and mTORC1" and "upregulated". |
| 94 | Umemura et al. | And the site change is not corrected for the abundance of p62 protein, which is upregulated in the development of hepatocellular carcinoma (Umemura et al., 2016). | The abstract supports necessary and sufficient and recurrence after ablation. Confirm "acting through NRF2 and mTORC1" and "upregulated". |
| 105 | Umemura et al. | Umemura et al. (2016) show p62 is necessary and sufficient for tumor induction in mice and that high p62 in non-tumor liver predicts faster recurrence after ablation, acting through NRF2 and mTORC1, and Taniguchi et al. (2016) review the same protein's dual role in protecting against oxidative stress while promoting liver cancer. | The abstract supports necessary and sufficient and recurrence after ablation. Confirm "acting through NRF2 and mTORC1" and "upregulated". |
| 105 | Taniguchi et al. (2016) | Umemura et al. (2016) show p62 is necessary and sufficient for tumor induction in mice and that high p62 in non-tumor liver predicts faster recurrence after ablation, acting through NRF2 and mTORC1, and Taniguchi et al. (2016) review the same protein's dual role in protecting against oxidative stress while promoting liver cancer. | Review article. Confirm that it supports the dual role as worded. |
| 2 | Maier et al. | About 80% of annotated phosphosites are attributed to just 20% of kinases, and about 150 kinases have no known substrate (Maier et al., 2025). | You confirmed this in the full text. |
| 9 | Maier et al. | Maier et al. (2025) report that about 80% of annotated phosphosites are attributed to just 20% of kinases and that about 150 kinases have no known substrate. | You confirmed this in the full text. |
| 15 | Kojaku et al., 2021 | Residual2Vec (Kojaku et al., 2021) learns an embedding of the structure a graph has in excess of a random graph null, such as the configuration model that preserves the degree sequence, so that the embedding does not simply reproduce degree. | Confirm the description of the configuration-model null. |
| 66 | Kojaku et al., 2021 | Residual2Vec (Kojaku et al., 2021) debiases a graph embedding against a random graph null, so that the embedding reflects the structure that the graph has in excess of what its degree sequence implies. | Confirm the description of the configuration-model null. |
| 10 | Milacic et al., 2024 | The MSigDB export used here is a curated collection whose largest contributors are Reactome, BioCarta, the Pathway Interaction Database and KEGG; the Reactome sets are the single largest block (Milacic et al., 2024). | This reference supports Reactome as a resource. It cannot support a statement about the composition of the local MSigDB export. |
| 27 | Milacic et al., 2024 | Of these, 1,273 carry the name of a source pathway database, 674 from Reactome (Milacic et al., 2024), 217 from BioCarta, 196 from the Pathway Interaction Database and 186 from KEGG, and the remaining 3,489 are expression-derived sets named after their first author. | This reference supports Reactome as a resource. It cannot support a statement about the composition of the local MSigDB export. |
| 3 | Shi, 2024 | It is a common and lethal cancer, its signaling biology is actively studied and two phosphoproteomic datasets were available for this work: a workbook of eighteen tumor and eighteen adjacent non-tumor samples, used in Experiment 1, and the CoPheeMap release of 165 tumor and 165 normal samples (Shi, 2024), used in Experiment 2. | The Zenodo record supports the data origin. It does not use the name CoPheeMap. |
| 16 | Shi, 2024 | Experiment 2 uses the CoPheeMap release (Shi, 2024), which its record attributes to the same study and which distributes phosphosite and protein measurements for 165 tumor and 165 normal samples and RNA-seq measurements for 159 of each; Section 3.3.2 describes it. | The Zenodo record supports the data origin. It does not use the name CoPheeMap. |
| 28 | Shi, 2024 | Experiment 2 uses the hepatocellular carcinoma release of CoPheeMap (Shi, 2024). | The Zenodo record supports the data origin. It does not use the name CoPheeMap. |
| 16 | Gao et al. (2019) | They were provided by Dr. Marzieh Ayati, who selected and preprocessed them before this work began and identified them as a subset of the cohort of Gao et al. (2019), an integrated proteogenomic characterization of HBV-related hepatocellular carcinoma that comprises 159 patients. | Confirm the study description and the count of 159 patients. Any link to the 18-sample workbook rests on Dr. Ayati's identification, as the thesis states. |
| 28 | Gao et al. (2019) | The workbook was provided by Dr. Marzieh Ayati, who selected and preprocessed the data before this work began and identified it as a subset of 18 tumor and 18 adjacent non-tumor samples from Gao et al. (2019), an integrated proteogenomic characterization of HBV-related hepatocellular carcinoma. | Confirm the study description and the count of 159 patients. Any link to the 18-sample workbook rests on Dr. Ayati's identification, as the thesis states. |
| 28 | Gao et al. (2019) | Its record states that the data come from the proteogenomic study of Gao et al. (2019) and were processed by the CPTAC pipelines. | Confirm the study description and the count of 159 patients. Any link to the 18-sample workbook rests on Dr. Ayati's identification, as the thesis states. |
| 28 | Gao et al. (2019) | The RNA-seq tables hold 159 samples per condition, the patient count published by Gao et al. (2019), and all 159 labels are among the 165; the files do not explain the difference. | Confirm the study description and the count of 159 patients. Any link to the 18-sample workbook rests on Dr. Ayati's identification, as the thesis states. |
| 107 | Gao et al. (2019) | Experiment 1 uses a workbook of 18 tumor and 18 adjacent non-tumor samples provided by Dr. Marzieh Ayati, who identified it as a subset of Gao et al. (2019). | Confirm the study description and the count of 159 patients. Any link to the 18-sample workbook rests on Dr. Ayati's identification, as the thesis states. |

## Related gaps outside APA format

- Pages 1 and 8 state that there are roughly 500 human kinases with no citation.
- Statistical methods such as Holm, Benjamini-Hochberg, Welch and Spearman are named without citations. APA does not require citations for common statistics, so this is your choice.
- No cited source describes CoPheeMap under that name.

## Citation map

| Reference | Citing sentences | Pages |
|---|---:|---|
| Damle | 2 | 10, 26 |
| Deznabi | 3 | 2, 9, 12 |
| Gao | 6 | 16, 28, 107, 148 |
| Grover | 2 | 12, 44 |
| Hornbeck | 3 | 2, 9, 26 |
| Johnson | 2 | 11, 52 |
| Kojaku | 2 | 15, 66 |
| Krug | 2 | 10, 26 |
| Liberzon | 2 | 10, 26 |
| Linares 2011 | 1 | 105 |
| Linares 2015 | 1 | 105 |
| Maier | 2 | 2, 9 |
| Milacic | 2 | 10, 27 |
| Minguez | 2 | 10, 35 |
| Ng | 1 | 13 |
| Perozzi | 2 | 12, 44 |
| Shi & Malik | 1 | 13 |
| Shi 2024 | 3 | 3, 16, 28 |
| Szklarczyk | 2 | 10, 27 |
| Taniguchi | 1 | 105 |
| Thinwa | 2 | 93, 105 |
| Umemura | 3 | 3, 94, 105 |
| UniProt | 1 | 30 |
| von Luxburg | 1 | 13 |
| Wiredja | 2 | 17, 58 |
| Yaron-Barir | 2 | 11, 52 |
| Yılmaz 2021 | 1 | 63 |
| Yılmaz 2024 | 1 | 63 |
| Zhang 2018 | 1 | 105 |
| Zhang 2022 | 1 | 106 |
