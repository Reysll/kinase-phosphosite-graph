# Review list

For Salvador, before submission. Three parts: the placeholders that remain, the
claims to verify personally, and the decisions that are mine rather than yours
and should be overruled if you disagree.

**Document:** `thesis/build/thesis.pdf`, 147 pages, of which **125 are numbered
body pages**, 16 are roman front matter and 6 are unnumbered. Rebuilt
2026-11-03 with the formatting fixes and the reference round. Formatting is
checked rule by rule in `FORMAT_CHECK.md` against `UTRGV_FORMAT_GUIDE.md`. No
rule fails and nothing is left unverifiable.

---

## 1. Placeholders. 4 markers, down from 20

Everything that was waiting on you or on a run has been resolved. What remains
is four genuine gaps, none of them blocking.

| Where | What is missing | Who resolves it |
|---|---|---|
| Section 3.2 | **the MSigDB release version.** `data/raw/MsigDB.txt` records none, and 75 of its rows still carry the superseded symbol `PKM2`, which dates the export to the early 2010s. The consequence is that the Reactome release behind its 674 Reactome sets cannot be named, so Reactome is cited by its current resource paper rather than by a version | the file's supplier |
| Section 3.2.1 | **the criteria by which the 18 tumour and 18 control pairs were selected** from the 159-patient cohort of Gao et al. (2019) | Dr. Ayati |
| Section 3.8.3 | whether to untrack the build's metadata files or exclude them from the dirty test, so that `git describe` stops reporting `-dirty` from a clean checkout | you |
| Section 4.11 | a note, not a gap. The eigenvalue spectrum in Figure 4.2 **is** the rebuilt graph. The marker refers to the component counts quoted in the Section 4.2.3 prose, 34, 116 and 122, which are the earlier graphs' and are correct for the pipeline Part A evaluates. Left as a reminder | you, if you want the prose to carry both |

### Resolved in this round

- **Committee page.** Dr. Marzieh Ayati as chair, Dr. Hateng Tang and
  Dr. Sergei Chuprov. The two unnamed members and Dr. Paul Tan are gone from
  the document; a search of the rendered PDF returns no occurrence of any of
  them.
- **Dedication.** Omitted, with neither the page nor its blank present.
- **Acknowledgments.** Your text, verbatim, including the RCMI pilot project
  and NIMHD award U54MD019970.
- **Vita.** Your text, verbatim.
- **The seven markers waiting on the 20-null all-sites sweep.** Test 3 now
  states N = 5 plainly wherever the number appears, with its consequence: five
  draws resolve an empirical p no finer than 0.167, which cannot reach any
  conventional false discovery threshold over 432 kinases, so the margin rule
  is used instead and every candidate count is an upper bound. Section 7.3.2
  still recommends the larger sweep as future work, which is where that
  belongs.
- **The dataset's provenance.** Attributed to Gao et al. (2019). See §2 below,
  because this one is worth your attention.

---

## 2. Claims to verify personally

**The dataset attribution rests on your word, not on evidence in the
repository.** You instructed on 2026-11-03 that Gao et al. (2019) is the source
of `LiverCancer_ProtExp_Phospho_casecntrl.xlsx` and that the workbook is a
processed subset prepared by Dr. Ayati. The publication itself verifies
cleanly: 27 authors, *Cell* 179(2), 561-577.e22, PMID 31585088. What does not
follow from the file alone is the link between the two. The October draft had
recorded this exact paper as ruled out, on cohort size, which the subsetting
now explains. One point still does not have an explanation: the sheet captions
use British spelling, "tumour", which a *Cell* paper would not. That may be
nothing, and it may mean the tables passed through another hand before reaching
the project. `thesis/references.md` records the whole chain under "Liver cancer
dataset". Worth one confirmation with Dr. Ayati, because Chapter III now states
the attribution as fact.

**Two numbers I corrected earlier, after the figures exposed them.** Both are
now right, but you should confirm you agree with the fix.

1. The spectral repair table. I had reported median across-seed correlation
   0.0009 with 2 of 32 dimensions reproducible. That is the **earlier** union
   build, which had 29 components. On the current build, which has 21, the
   unrepaired code gives 1.0000 with 25 of 32. Table 4.1 carries both rows and
   Section 5.10 explains why they differ: the solver is asked for 33 vectors
   whatever C is, so the room above the null space is 33 minus C.
2. The popularity baseline. `popularity_baseline_trials.csv.gz` holds the
   **pre-parity** variant, median 26.0, not the parity-corrected 25.0 quoted in
   the text. The text is right and comes from the report; the per-trial ranks
   behind the parity version were never saved, so Figure 5.3 can only plot the
   older one and is labelled accordingly.

**Numbers worth spot-checking against their files.** Every number in the
document carries its source in an HTML comment in the markdown, which does not
render in the PDF. The ones that carry the most weight:

| Claim | File |
|---|---|
| 95.8 to 96.2 per cent identical ranks under the null | `out/null_compare.txt` |
| popularity baseline median 25.0 against 74.0 | `out/popularity_baseline.txt` |
| eta squared 0.9997, median per-kinase rank SD 1.05 | `out/site_dependence.csv` |
| degree against rank, Spearman -0.9995 | `out/relational_only/degree_rank.txt` |
| degree is 95.5 per cent pathway cliques | `out/relational_only/degree_composition.csv` |
| seed control 0 of 432, and 423 before the repair | `out/test3_shortlist.txt` |
| 62 candidates, 51 of them discarded by the old rule | `out/test3_candidates.txt` |
| SQSTM1 four estimators, +6.94 to +2.67 | `out/sqstm1_lead_site.txt` |
| 14,596 labels reconciling to the edge count | `data/raw/Kinase_Substrate_Dataset.tsv` |

**One claim I could not fully source and have flagged in place.** The seed
control figure of "423 of 432 flagged before the repair" comes from a pre-repair
Test 3 pass, and I did not establish which build that pass ran on. It is
reported in Sections 4.2.3, 5.10 and 7.1.1. If it was the earlier build, it is
consistent with the C = 29 column of Table 4.1 and the text is fine as written.
Worth one check.

**Two things I deliberately did not write about**, per your standing
instruction, and which therefore do not appear anywhere: the
context-conditioned kinase feature, the 15.2 against 60 per cent gate, the
relational-only baseline results, the drop-K diagnostic and the lbfgs flag.
The relational-only **proposal** appears once, in Section 4.4 and again in
7.3.1, explicitly as a run that does not exist.

**One slip in a commit message, not in the document.** The commit that added
the abstract says it is 313 words. It was 334 at that point and is 215 now
after trimming it to one page. The file was always correct; only the message is
wrong, and I did not rewrite history to fix it.

---

## 3. What the reference round changed

Every bibliographic detail in the reference list was re-checked on 2026-11-03
against the publisher's record, by DOI lookup through the Europe PMC service,
which returns the author list, volume, issue and page range as the publisher
filed them. The list is now 26 entries, each with a DOI and, where one exists,
a PubMed Central identifier.

**Three citations were wrong and are fixed.**

1. **MSigDB** was cited as Liberzon et al. (2015), the hallmark gene set paper.
   `MsigDB.txt` is not the hallmark collection. Its 4,762 rows are a curated
   export: 674 Reactome sets, 217 BioCarta, 196 Pathway Interaction Database,
   186 KEGG and 3,489 expression-derived sets named after a first author. It is
   now cited as Liberzon et al. (2011), the resource paper, with Reactome cited
   alongside it as the largest contributor.
2. **DEPOD** was cited as Duan et al. (2015). The input file is
   `PPase_protSubtrates_201903.xls`, the 2019 release, so the citation is now
   Damle and Köhn (2019). Chapter III records the download URL and the version.
3. **Umemura et al. (2016)** has 21 authors and was listed with all of them.
   APA 7 takes the first 19, an ellipsis and the last at 21 or more, which it
   now does. Gao et al. (2019) at 27 and Milacic et al. (2024) at 24 follow the
   same rule.

**Three sources were added**, one of which is the one that matters:
**RokaiXplorer was used to produce Test 1 and was never cited.** It now is,
as Yılmaz et al. (2024), together with the RoKAI method paper it implements,
Yılmaz et al. (2021). Gao et al. (2019) is the third.

**PTMcode2** stays, because Chapter III Section 3.2 and Chapter II Section 2.3
both describe it, even though it is read and not enabled in the final graph.

**The HPC cluster appears nowhere as a result.** Appendix E.1 states that every
result came from one Windows workstation and that the cluster runs were
incomplete and are excluded, and Chapter VI carries one sentence to the same
effect in the limitations. That is the whole of it.

---

## 4. Decisions I made that are yours to overrule

**Chapters III and IV are `_v2` files.** The October drafts are still in
`thesis/chapters/` under their original names, because they are the only record
of the retired four-network design and of the pipeline before the spectral
repair. Chapter II was updated **in place**. If you want the v2 files renamed
over the originals, that is one `git mv` each.

**Code listings are Times New Roman 10 pt**, per your instruction, with
indentation held by tab stops at quarter-inch intervals rather than by a
monospaced face. I checked the rendered listings in Appendix D and the block
structure still reads. This closes the only single-font departure in the
previous build.

**Bold emphasis in the body is rendered as italic**, because the rules permit
bold only on headings. Roughly 300 places. See note B of `FORMAT_CHECK.md`.

**The guide's Tables and Figures back sections are absent.** Your page order
lists a Tables section and a Figures section between the last chapter and the
references. This thesis sets tables in the text and collects each chapter's
figures at the end of that chapter, and both lists resolve correctly to those
pages. Moving everything to the back is a real change to how the thesis reads,
so I reported it under rule 23 instead of doing it. Say the word and it is a
build change, not a rewrite.

**Blank pages consume a page number without printing one.** That is why the
printed roman numerals run iii, v, vii to xiii, xv, xvii with gaps. The
alternative, not counting them at all, would make the abstract iii and the
acknowledgments iv, which conflicts with nothing in your rules but is less
standard. If the Graduate College wants the other reading, it is a one-line
change.

**Figures are collected at the end of each chapter** rather than placed beside
the text that discusses them, because that is where the markdown puts the
captions. Self-consistent and the list of figures resolves, but you may prefer
them inline.

**The six per-chapter reference blocks are still there.** Chapters I, II, III,
IV and VI each end with a list that duplicates entries also in the main
reference list. That costs pages and a committee may read it as redundant. I
left them because removing them was not asked for, but it is the cheapest cut
available if the length has to come down.

**The length is 125 numbered pages, against the 60 to 80 the outline
targeted.** The outline's estimate assumed single spacing. Nothing is padded.
If it must come down, Part A of Chapter V is 8 pages on a superseded pipeline,
the appendices are 11, and the per-chapter reference blocks are above.

**The union node set is stated as the design choice** with the strict variant
reported as the alternative, 923 against 14,596 labels, per your decision.

**Concat is reported as dropped for failing its seed control**, per your
decision, in Sections 4.2.4 and 5.11. Section 4.2.4 also records that this
departs from the design Dr. Ayati specified and that she should be told rather
than shown spectral numbers only.

---

## 5. What is in the repository that is not in the thesis

So a reader of the repo does not go looking for it.

- The eight retracted claims, listed in Section 7.1.2 and in `thesis/STATE.md`.
- The hepatocellular carcinoma necroptosis references, three entries, not cited
  because the finding they supported is retracted.
- Duan et al. (2015) and Liberzon et al. (2015), both verified, both superseded
  by the citations that replaced them, both kept in `thesis/references.md` as a
  record.
- The cluster runs, excluded as incomplete.
- `outputs_prediction/.../allsites_spectral_summary.txt` and the quarantined
  `out/null/_INVALID_batch_words4/`.
- The October chapter drafts for III, IV and V, superseded but retained.
