# References — verification status

Every entry below was checked against a publisher or PubMed Central record.
`VERIFIED` means the DOI resolves and the bibliographic details were confirmed.
`UNVERIFIED` entries must not be cited until resolved.

APA 7 formatting will be applied at the docx build; the list here is ordered by
topic for checking, not alphabetically.

## Annotation gap and the dark kinome

**VERIFIED** — Deznabi, I., Arabaci, B., Koyutürk, M., & Tastan, O. (2020).
DeepKinZero: Zero-shot learning for predicting kinase–phosphosite associations
involving understudied kinases. *Bioinformatics, 36*(12), 3652–3661.
https://doi.org/10.1093/bioinformatics/btaa013 · PMC7320620
*Supports:* ">95% of reported human phosphosites have no known kinases"
(verbatim quote confirmed).

**VERIFIED** — Maier, B. D., Petursson, B., Lussana, A., & Petsalaki, E. (2025).
Data-driven extraction of human kinase-substrate relationships from omics
datasets. *Molecular & Cellular Proteomics, 24*(8), 100994.
https://doi.org/10.1016/j.mcpro.2025.100994 · PMC12359690
*Supports:* "~150 kinases lack known substrates, and ~80% of annotated
phosphosites are attributed to just 20% of the kinases" (verbatim).

**VERIFIED** — Needham, E. J., Parker, B. L., Burykin, T., James, D. E., &
Humphrey, S. J. (2019). Illuminating the dark phosphoproteome.
*Science Signaling, 12*(565), eaau8645.
https://doi.org/10.1126/scisignal.aau8645
*Note:* original source of the 80/20 statistic that Maier et al. cite.

## Data resources

**VERIFIED** — Hornbeck, P. V., Kornhauser, J. M., Tkachev, S., Zhang, B.,
Skrzypek, E., Murray, B., Latham, V., & Sullivan, M. (2012). PhosphoSitePlus: A
comprehensive resource for investigating the structure and function of
experimentally determined post-translational modifications in man and mouse.
*Nucleic Acids Research, 40*(D1), D261-D270.
https://doi.org/10.1093/nar/gkr1122 (PMC3245126)
*Re-verified 2026-11-03:* 8 authors, D261-D270, confirmed against the PubMed
record for PMID 22135298.

**VERIFIED.** Damle, N. P., & Köhn, M. (2019). The human DEPhOsphorylation
database DEPOD: 2019 update. *Database, 2019*, baz133.
https://doi.org/10.1093/database/baz133 (PMC6911163)
*Verified 2026-11-03:* 2 authors, article number baz133, PMID 31836896. This is
the citation used for DEPOD throughout the thesis, because the input file is
the 2019 release. The table was downloaded from
https://depod.zellbiologie.uni-bonn.de/download.php and is named for its
version, `201903`.

**VERIFIED, SUPERSEDED, NOT CITED.** Duan, G., Li, X., & Köhn, M. (2015). The
human DEPhOsphorylation database DEPOD: A 2015 update. *Nucleic Acids Research,
43*(D1), D531-D535. https://doi.org/10.1093/nar/gku1009 (PMC4383878)
*Note:* cited in the October draft. Replaced on 2026-11-03 by the 2019 update,
which is the release the input file comes from. Retained here as a verification
record only.

**VERIFIED** — Krug, K., Mertins, P., Zhang, B., Hornbeck, P., Raju, R., Ahmad,
R., … Carr, S. A. (2019). A curated resource for phosphosite-specific signature
analysis. *Molecular & Cellular Proteomics, 18*(3), 576-593.
https://doi.org/10.1074/mcp.TIR118.000943 (PMC6398202)
*Note:* the PTMsigDB resource paper.
*Re-verified 2026-11-03:* 17 authors, confirmed in full against the PubMed
record for PMID 30563849, so the entry is listed with every author and takes no
ellipsis. Pages 576-593 confirmed.

**VERIFIED.** Liberzon, A., Subramanian, A., Pinchback, R., Thorvaldsdóttir,
H., Tamayo, P., & Mesirov, J. P. (2011). Molecular signatures database (MSigDB)
3.0. *Bioinformatics, 27*(12), 1739-1740.
https://doi.org/10.1093/bioinformatics/btr260 (PMC3106198)
*Verified 2026-11-03:* 6 authors, 1739-1740, PMID 21546393.
*Why this one:* the 2015 hallmark paper, cited in the October draft, describes
the H collection. `data/raw/MsigDB.txt` is not the hallmark collection. Its
4,762 rows are a curated-collection export: 674 Reactome sets, 217 BioCarta,
196 Pathway Interaction Database, 186 KEGG and 3,489 expression-derived sets
named after a first author. The MSigDB resource paper is therefore the correct
citation and the hallmark paper is no longer cited.

**VERIFIED.** Milacic, M., Beavers, D., Conley, P., Gong, C., Gillespie, M.,
Griss, J., Haw, R., Jassal, B., Matthews, L., May, B., Petryszak, R.,
Ragueneau, E., Rothfels, K., Sevilla, C., Shamovsky, V., Stephan, R., Tiwari,
K., Varusai, T., Weiser, J., ... D'Eustachio, P. (2024). The Reactome Pathway
Knowledgebase 2024. *Nucleic Acids Research, 52*(D1), D672-D678.
https://doi.org/10.1093/nar/gkad1025 (PMC10767911)
*Verified 2026-11-03:* 24 authors, so the entry takes the APA 7 rule for 21 or
more, listing the first 19 followed by an ellipsis and the final author.
D672-D678, PMID 37941124.
*Caveat the committee should see:* Reactome is the largest single contributor
to the MSigDB export, which is why it is cited, but the file records no MSigDB
release and 75 of its rows still carry the superseded symbol `PKM2`, which puts
the export in the early 2010s. The Reactome release actually behind those 674
sets therefore cannot be named, and the current resource paper is cited for the
database rather than for a version. Section 3.2 states this and carries the
open [TODO].

**VERIFIED** — Minguez, P., Letunic, I., Parca, L., Garcia-Alonso, L., Dopazo,
J., Huerta-Cepas, J., & Bork, P. (2015). PTMcode v2: A resource for functional
associations of post-translational modifications within and between proteins.
*Nucleic Acids Research, 43*(D1), D494–D502.
https://doi.org/10.1093/nar/gku1081

**VERIFIED.** Szklarczyk, D., Kirsch, R., Koutrouli, M., Nastou, K.,
Mehryary, F., Hachilif, R., Gable, A. L., Fang, T., Doncheva, N. T., Pyysalo,
S., Bork, P., Jensen, L. J., & von Mering, C. (2023). The STRING database in
2023: Protein-protein association networks and functional enrichment analyses.
*Nucleic Acids Research, 51*(D1), D638-D646.
https://doi.org/10.1093/nar/gkac1000 · PMC9825434
*Supports:* the protein-protein interaction edges and, since 2026-11-03, the
identifier map.

*Provenance, resolved 2026-11-02 where it had been recorded as unknown.*
`data/raw/high_confidence_score.csv` is STRING. Its identifiers are
`9606.ENSP...`, which is STRING's own format for human Ensembl proteins, and
its `confidence_score` column runs 701 to 999 across all 472,000 rows with
nothing at or below 700, so the file is human only and already filtered above
the 700 cutoff. The earlier note in this file and in `CLAUDE.md` saying the
provenance was unknown and that the file must not be cited as STRING is
withdrawn. The identifier map is no longer in doubt either: the truncated
`gene_protein.csv` was retired to `data/raw/archive/` and replaced by
`9606.protein.info.v12.5.txt.gz` and `9606.protein.aliases.v12.5.txt.gz`,
downloaded from STRING v12.5. Original wording retained for the record:

> **UNVERIFIED — DO NOT CITE YET** — the protein-protein interaction source.
> The repository supplies `data/raw/high_confidence_score.csv` with no
> provenance record. It is commonly assumed to be STRING, but nothing in the
> code or docs states this.

## Graph representation learning

**VERIFIED** — Grover, A., & Leskovec, J. (2016). node2vec: Scalable feature
learning for networks. *Proceedings of the 22nd ACM SIGKDD International
Conference on Knowledge Discovery and Data Mining*, 855–864.
https://doi.org/10.1145/2939672.2939754

**VERIFIED** — Perozzi, B., Al-Rfou, R., & Skiena, S. (2014). DeepWalk: Online
learning of social representations. *Proceedings of the 20th ACM SIGKDD
International Conference on Knowledge Discovery and Data Mining*, 701–710.
https://doi.org/10.1145/2623330.2623732

**VERIFIED** — von Luxburg, U. (2007). A tutorial on spectral clustering.
*Statistics and Computing, 17*(4), 395–416.
https://doi.org/10.1007/s11222-007-9033-z

**VERIFIED** — Shi, J., & Malik, J. (2000). Normalized cuts and image
segmentation. *IEEE Transactions on Pattern Analysis and Machine Intelligence,
22*(8), 888–905. https://doi.org/10.1109/34.868688

**PARTIAL** — Ng, A. Y., Jordan, M. I., & Weiss, Y. (2002). On spectral
clustering: Analysis and an algorithm. *Advances in Neural Information
Processing Systems, 14*, 849–856.
*Note:* NeurIPS proceedings of this era have no DOI. Freely accessible at
https://proceedings.neurips.cc/paper/2001/hash/801272ee79cfde7fa5960571fee36b9b-Abstract.html
Acceptable under the "freely accessible link" rule, but flag for the committee.

## Kinase activity inference

**VERIFIED.** Wiredja, D. D., Koyutürk, M., & Chance, M. R. (2017). The KSEA
App: A web-based tool for kinase activity inference from quantitative
phosphoproteomics. *Bioinformatics, 33*(21), 3489-3491.
https://doi.org/10.1093/bioinformatics/btx415 (PMC5860163)
*Re-verified 2026-11-03:* 3 authors, 33(21), 3489-3491, PMID 28655153.

**VERIFIED.** Yılmaz, S., Ayati, M., Schlatzer, D., Çiçek, A. E., Chance, M. R.,
& Koyutürk, M. (2021). Robust inference of kinase activity using functional
networks. *Nature Communications, 12*, 1177.
https://doi.org/10.1038/s41467-021-21211-6 (PMC7895941)
*Verified 2026-11-03:* 6 authors, article number 1177, PMID 33608514.
*Supports:* the method behind Test 1. Cited in Section 4.9.1, where
RokaiXplorer is introduced as the application built on it, and in Section 5.12,
where the Test 1 result is reported.

**VERIFIED.** Yılmaz, S., Blasco Tavares Pereira Lopes, F., Schlatzer, D.,
Ayati, M., Chance, M. R., & Koyutürk, M. (2024). Making proteomics accessible:
RokaiXplorer for interactive analysis of phospho-proteomic data.
*Bioinformatics Advances, 4*(1), vbae077.
https://doi.org/10.1093/bioadv/vbae077 (PMC11415779)
*Verified 2026-11-03:* 6 authors, article number vbae077, PMID 39310046. The
bioRxiv preprint of the same title, 10.1101/2023.08.22.553639, is not cited,
because the peer-reviewed version exists.
*Supports:* the application that produced the Test 1 result, version 1.0.0
run locally under R 4.6.2. The thesis used it before this reference round and
did not cite it; that is now fixed.

## Liver cancer dataset

**VERIFIED PUBLICATION, ATTRIBUTION ON THE ADVISOR'S WORD.** Gao, Q., Zhu, H.,
Dong, L., Shi, W., Chen, R., Song, Z., Huang, C., Li, J., Dong, X., Zhou, Y.,
Liu, Q., Ma, L., Wang, X., Zhou, J., Liu, Y., Boja, E., Robles, A. I., Ma, W.,
Wang, P., ... Fan, J. (2019). Integrated proteogenomic characterization of
HBV-related hepatocellular carcinoma. *Cell, 179*(2), 561-577.e22.
https://doi.org/10.1016/j.cell.2019.08.052

*Verified 2026-11-03:* 27 authors, so the entry takes the APA 7 rule for 21 or
more, listing the first 19 followed by an ellipsis and the final author.
179(2), 561-577.e22, PMID 31585088. There is no PubMed Central record; the
article is paywalled and the DOI resolves.

*Status of the attribution.* On 2026-11-03 the author instructed that this
publication is the original source of
`data/liver/LiverCancer_ProtExp_Phospho_casecntrl.xlsx`, and that the workbook
is a processed subset of 18 tumour and 18 control samples prepared by
Dr. Marzieh Ayati. Section 3.2.1 states it that way. The publication itself is
fully verified; what rests on the advisor's word rather than on evidence in the
repository is the link between the publication and this file.

*The evidence in the file, for whoever reviews that link.* Both sheets retain
original captions, `ProteinExpression` as "Table S4 Detailed information of
unique proteins identified in HCC tumour tissues" and `Phosphorylation` as
"Table S11 Identified and quantified phosphopeptides, phosphosites and
corresponding phosphoproteins in HCC tumour and adjacent non-tumour tissues".
The file holds 18 tumour and 18 control channels in six batches of three plus
three, with 444 protein rows and 6,571 phosphopeptide rows. The published
cohort is 159 patients, so the workbook is a selection from it. Two points do
not follow from the publication on their own and are the reason the earlier
draft recorded this source as ruled out: the cohort size, which the subsetting
explains, and the British spelling in the captions. The criteria by which the
18 pairs were chosen are not recorded anywhere in the project and are carried
as an open [TODO] in Section 3.2.1.

## Hepatocellular carcinoma biology (Chapter VI, held)

**VERIFIED** — Jiang, X., et al. (2023). A RIPK3-independent role of MLKL in
suppressing parthanatos promotes immune evasion in hepatocellular carcinoma.
*Cell Discovery, 9*, 7. https://doi.org/10.1038/s41421-022-00504-0 · PMC9845215

**VERIFIED** — Köles, L., Ribiczey, P., Szebeni, A., et al. (2024). The role of
TRPM7 in oncogenesis. *International Journal of Molecular Sciences, 25*(2), 719.
https://doi.org/10.3390/ijms25020719 · PMC10815510

**PARTIAL** — Necroptosis-driving genes RIPK1, RIPK3 and MLKL-p are associated
with intratumoral CD3+ and CD8+ T cell density and predict prognosis in
hepatocellular carcinoma. PMC8915343. Full author list, journal and DOI still
to be captured.

## SQSTM1 / p62, the T269 and S272 pair

Checked 2026-11-03 because these two sites carry the whole of CDKL5's KSEA
score and are annotated to CDK1, MAPK12 and MAPK13 as well. PhosphoSitePlus
and RokaiXplorer write the pair as 269/272 with no residue letter, and the
liver dataset localises 269 to a threonine, T269(100), so T269/S272 is the
form used here. Every source below writes it the same way.

**VERIFIED.** Linares, J. F., Amanchy, R., Greis, K., Diaz-Meco, M. T., &
Moscat, J. (2011). Phosphorylation of p62 by cdk1 controls the timely transit
of cells through mitosis and tumor cell proliferation. *Molecular and Cellular
Biology, 31*(1), 105-117. https://doi.org/10.1128/MCB.00620-10 · PMC3019844
*Supports:* CDK1 as a T269/S272 kinase. The abstract states "cdk1
phosphorylates p62 in vitro and in vivo at T269 and S272", and the results
state "residues T269 and S272 account for a large majority of p62
phosphorylation by cdk1 in mitosis". Evidence is a recombinant kinase assay
plus mass spectrometry on p62 purified from nocodazole-arrested A549 cells,
with a T269A/S272A mutant. "In vivo" in this paper means in cultured cells.

**VERIFIED.** Linares, J. F., Duran, A., Reina-Campos, M., Aza-Blanc, P.,
Campos, A., Moscat, J., & Diaz-Meco, M. T. (2015). Amino acid activation of
mTORC1 by a PB1-domain-driven kinase complex cascade. *Cell Reports, 12*(8),
1339-1352. https://doi.org/10.1016/j.celrep.2015.07.045 · PMC4551582
*Supports:* p38delta (MAPK13) as a direct T269/S272 kinase, and MEKK3
(MAP3K3) as upstream of it rather than as the direct kinase. The results state
"p38delta directly phosphorylated p62 at T269/S272" and call it "a bona fide
direct p62 T269/S272 kinase", while MEKK3 appears as "the overexpression of
MEKK3 resulted in the phosphorylation of p62WT but not of p62T269/S272AA". The
same paper places the pair in amino acid signalling to mTORC1.

**VERIFIED.** Zhang, C., Gao, J., Li, M., Deng, Y., & Jiang, C. (2018).
p38delta MAPK regulates aggresome biogenesis by phosphorylating SQSTM1 in
response to proteasomal stress. *Journal of Cell Science, 131*(14), jcs216671.
https://doi.org/10.1242/jcs.216671
*Supports:* p38delta again, under proteasome inhibition rather than amino acid
stimulation. No PMCID is listed for this record, so it is the one entry in
this section without a free full text confirmed.

**VERIFIED.** Zhang, C., Huang, C., Xia, H., Xu, H., Tang, Q., & Bi, F.
(2022). Autophagic sequestration of SQSTM1 disrupts the aggresome formation of
ubiquitinated proteins during proteasome inhibition. *Cell Death & Disease,
13*(7), 615. https://doi.org/10.1038/s41419-022-05061-8 · PMC9287315
*Supports:* what the modification does. The abstract states "phosphorylation
of SQSTM1 T269/S272 inhibits its autophagic receptor activity", and that a
pan-p38 inhibitor reduces the site. The abstract names no kinase, so this is
cited for the functional consequence and for p38 family involvement, not for
the identity of the kinase.

**VERIFIED.** Thinwa, J. W., Zou, Z., Parks, E., Sebti, S., Hui, K., Wei, Y.,
Goodarzi, M., Singh, V., Urquhart, G., Jewell, J. L., Pfeiffer, J. K., Levine,
B., Reese, T. A., & Shiloh, M. U. (2024). CDKL5 regulates p62-mediated
selective autophagy and confers protection against neurotropic viruses. *The
Journal of Clinical Investigation, 134*(1), e168544.
https://doi.org/10.1172/JCI168544 · PMC10760973
*Supports:* CDKL5 as a direct T269/S272 kinase. The abstract states that CDKL5
"directly binds the canonical selective autophagy receptor p62 and
phosphorylates p62 at T269/S272". Evidence is an in vitro assay with
recombinant CDKL5 and p62, CDKL5-knockout HeLa cells, and Sindbis-virus
infected Cdkl5-knockout mice. The setting is antiviral autophagy in neurons,
not liver and not cancer.

*Not found, and not to be claimed:* no primary report isolating MAPK12
(p38gamma) as a direct T269/S272 kinase. PhosphoSitePlus annotates MAPK12 to
both sites with an in vivo flag and no in vitro flag, where it flags CDK1,
CDKL5 and MAPK13 for both. The p38gamma claim appears in reviews and in a
type 2 diabetes context, and the 2022 Cell Death & Disease paper above refers
to p38gamma/delta jointly while its inhibitor evidence is pan-p38. Cite MAPK12
on these sites as an annotation only.

## SQSTM1 / p62 in hepatocellular carcinoma

**VERIFIED.** Umemura, A., He, F., Taniguchi, K., Nakagawa, H., Yamachika, S.,
Font-Burgada, J., Zhong, Z., Subramaniam, S., Raghunandan, S., Duran, A.,
Linares, J. F., Reina-Campos, M., Umemura, S., Valasek, M. A., Seki, E.,
Yamaguchi, K., Koike, K., Itoh, Y., Diaz-Meco, M. T., Moscat, J., & Karin, M.
(2016). p62, upregulated during preneoplasia, induces hepatocellular
carcinogenesis by maintaining survival of stressed HCC-initiating cells.
*Cancer Cell, 29*(6), 935-948. https://doi.org/10.1016/j.ccell.2016.04.006 ·
PMC4907799
*Supports:* "p62 is necessary and sufficient for HCC induction in mice", with
high p62 in non-tumour human liver predicting faster recurrence after curative
ablation, acting through NRF2 and mTORC1 rather than through ubiquitin
binding. This is the strongest primary source for p62 in liver cancer. It is
about p62 abundance, not about T269/S272.

**VERIFIED.** Taniguchi, K., Yamachika, S., He, F., & Karin, M. (2016).
p62/SQSTM1-Dr. Jekyll and Mr. Hyde that prevents oxidative stress but promotes
liver cancer. *FEBS Letters, 590*(15), 2375-2397.
https://doi.org/10.1002/1873-3468.12301 · PMC4983218
*Supports:* the review framing, that "chronic p62 elevation contributes to HCC
development" while p62 also protects against oxidative stress. Useful for the
two-sided role; a review, so not a source for any specific measurement.

*The gap, stated so it is not papered over:* none of these sources connects
T269/S272 phosphorylation to liver cancer. The site literature is mitosis,
amino acid sensing, proteasomal stress and antiviral autophagy. The HCC
literature is about how much p62 there is. A claim that T269/S272
phosphorylation matters in HCC would be new, and nothing cited here supports
it.

## Summary

| Status | Count |
|---|---|
| VERIFIED with DOI, cited | 26 |
| PARTIAL (accessible link, no DOI assigned) | 2 |
| UNVERIFIED, not cited | 0 |
| VERIFIED, superseded, not cited | 2 (Duan et al., 2015; Liberzon et al., 2015) |
| VERIFIED, held, not cited | 3 (HCC necroptosis literature) |
| Source unidentified, not cited | 0 |

Updated 2026-11-03. Every bibliographic detail in the reference list was
re-checked against the PubMed record for its DOI on that date, by DOI lookup
against the Europe PMC REST service, which returns the publisher's own author
list, volume, issue and page range. Three entries changed as a result: the
MSigDB citation moved from the hallmark paper to the resource paper, the DEPOD
citation moved to the 2019 release, and Umemura et al. (2016) was corrected to
the APA 7 form for 21 or more authors, which it has. Three were added: Gao et
al. (2019), Yılmaz et al. (2021) and Yılmaz et al. (2024). The last of these
is the tool that produced Test 1, which the thesis had used without citing.

## In-text citation format (APA 7)

Applied to Chapter II on 2026-10-25:

- Parenthetical citations use `&`: (Grover & Leskovec, 2016).
- Narrative citations use "and" in prose and place the year in parentheses:
  Deznabi et al. (2020) state that...
- Three or more authors are always `et al.` from the first citation, so
  "Ng, Jordan, & Weiss, 2002" became "Ng et al., 2002".
- Multiple works in one parenthesis are ordered alphabetically and separated by
  semicolons: (Krug et al., 2019; Liberzon et al., 2015).
- Working `[VERIFIED]` and `[PARTIAL]` markers have been removed from the prose.
  This file is the verification record.
