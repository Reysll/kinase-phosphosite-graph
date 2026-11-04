# Review list

For Salvador, before draft submission. What remains open, what to verify
personally, and the decisions that are mine rather than yours.

**Document:** `thesis/build/thesis.pdf`, 139 pages, of which **119 are
numbered body pages**, 14 are roman front matter and 6 are unnumbered. Rebuilt
2026-11-03 with the draft-submission revision. Formatting is checked rule by
rule in `FORMAT_CHECK.md` against `UTRGV_FORMAT_GUIDE.md`: 27 rules, none
failed, none unverifiable.

---

## 1. Open items. Two, neither blocking

No `[TODO]` marker appears anywhere in the document. Two facts could not be
established from the repository, and both are now stated as facts in the text
and listed together in Appendix A.7.

| Open item | Where | What it would change |
|---|---|---|
| the MSigDB release the pathway export came from | Section 3.2 | which Reactome release the 674 Reactome sets belong to, and therefore which Reactome paper is the exact citation. The file has no header, no version row and no download record; 75 of its rows still carry the superseded symbol `PKM2`, which dates it to the early 2010s |
| the criteria by which the 18 tumor and 18 control pairs were selected from the published 159-patient cohort | Section 3.2.1 | whether the cohort is representative, which bounds the biological reading in Chapter VI but no measurement in Chapter V |

The two markers that were resolvable are gone. The dirty-marker note asked for
a repository decision that does not belong in a thesis and now just explains
how to read the marker. The Section 4.11 note disappeared with the chapter-end
figure section it lived in; the component counts it referred to, 34, 116 and
122, are correct for the pipeline Part A evaluates, and Figure 4.2 is the
rebuilt graph.

---

## 2. What changed in this revision

**Format.** The final page is headed VITA. Blank pages, page order and the
rotated page number on the two landscape pages are all implemented and
checked. Code listings are Times New Roman 10 pt with tab-stop indentation.
Every figure sits immediately after the paragraph that first discusses it,
with captions below figures and above tables.

**The five per-chapter reference blocks are gone.** Checking every in-text
citation against the main list afterwards found five entries those blocks had
been carrying alone: the four reports behind the kinases annotated to SQSTM1
T269/S272 and the p62 review. Section 6.3.1 described that literature without
citing it and now attributes each strand. Every citation in the body resolves
to an entry in REFERENCES and every entry is cited.

**File names and paths are out of the body, tables and captions.** Appendix G
now records, for every figure and every numbered table, the file its numbers
come from and the script that produced them, and G.3 names the raw input
behind each row of Table 3.1 with its release. Table 3.1 keeps every number
and loses only its file-name column.

**Chapter V Part A is 28% shorter** and seven of its tables are in Appendix F.
Three subsections folded into their parents, and every cross-reference to a
renumbered subsection was found and updated.

**Figures.** Figure 5.1 took its axis limit over the whole merged frame,
including trial_index, so both axes ran to about 6,900 and the data sat in a
corner; it now runs 0 to 415. Five legends that covered their own data moved
outside the axes, and Figure 4.2's annotations no longer collide with its
title.

**Reframing.** Same facts, same numbers, every caveat kept. The abstract leads
on the two graphs, the verified repair, the validation framework and the
candidate, with the original pipeline in two sentences. Sections 1.4, 1.5,
1.6, 6.1, 6.6, 7.1 and 7.4 answer in terms of what the work establishes. The
candidate is still not claimed as validated, context is still not claimed to
improve prediction, and the eight retracted claims are still listed together
in Section 7.1.2.

**American spelling and APA percentages**, 79 spellings and 57 percentages,
with the reference list and the two verbatim sheet captions excluded. Five
sentences no longer start with a numeral.

---

## 3. The page count

**119 numbered pages against the 90 to 100 you asked for.** Six came off this
round. `FORMAT_CHECK.md` has the arithmetic and the three places that could
give the remaining 19, with the cost of each. The short version: the material
you protected, Chapters III, IV, VI and Parts B to D of V, is 65 of the 119
pages, so reaching 100 means removing 40% of everything else. I did not do
that on my own judgment. Say which of the three you want and it is a short
job.

---

## 4. Claims to verify personally

**The dataset attribution rests on your word, not on evidence in the
repository.** Gao et al. (2019) verifies cleanly as a publication: 27 authors,
*Cell* 179(2), 561-577.e22, PMID 31585088. What does not follow from the file
alone is the link between it and this workbook. The October draft had recorded
this exact paper as ruled out on cohort size, which the subsetting now
explains, but the sheet captions use British spelling, which a *Cell* paper
would not. `thesis/references.md` records the chain. Worth one confirmation
with Dr. Ayati, because Chapter III states the attribution as fact.

**Two numbers I corrected in an earlier round**, both now right, both worth
your agreement:

1. The spectral repair table. The median across-seed correlation of 0.0009
   with 2 of 32 dimensions reproducible is the **earlier** union build, which
   had 29 components. On the current build, which has 21, the unrepaired code
   gives 1.0000 with 25 of 32. Table 4.1 carries both rows.
2. The popularity baseline. The saved per-trial ranks are the **pre-parity**
   variant, median 26.0, not the parity-corrected 25.0 quoted in the text. The
   text is right; Figure 5.3 can only plot the older one and is labeled so.

**Numbers worth spot-checking against their files.** Every number carries its
source in an HTML comment in the markdown, which does not render, and Appendix
G now gives the same mapping for every figure and table in the document. The
ones that carry the most weight:

| Claim | File |
|---|---|
| 95.8 to 96.2% identical ranks under the null | `out/null_compare.txt` |
| popularity baseline median 25.0 against 74.0 | `out/popularity_baseline.txt` |
| eta squared 0.9997, median per-kinase rank SD 1.05 | `out/site_dependence.csv` |
| degree against rank, Spearman -0.9995 | `out/relational_only/degree_rank.txt` |
| degree is 95.5% pathway cliques | `out/relational_only/degree_composition.csv` |
| seed control 0 of 432, and 423 before the repair | `out/test3_shortlist.txt` |
| 62 candidates, 51 of them discarded by the old rule | `out/test3_candidates.txt` |
| SQSTM1 four estimators, +6.94 to +2.67 | `out/sqstm1_lead_site.txt` |
| 14,596 labels reconciling to the edge count | `data/raw/Kinase_Substrate_Dataset.tsv` |

**One claim I could not fully source and have flagged in place.** The seed
control figure of "423 of 432 flagged before the repair" comes from a
pre-repair Test 3 pass and I did not establish which build it ran on. It is
reported in Sections 4.2.3, 5.10 and 7.1.1, and in the abstract. If it was the
earlier build it is consistent with the C = 29 column of Table 4.1 and the
text is fine as written. Worth one check.

**Two things I deliberately did not write about**, per your standing
instruction: the context-conditioned kinase feature, the 15.2 against 60%
gate, the relational-only baseline results, the drop-K diagnostic and the
lbfgs flag. The relational-only **proposal** appears twice, in Sections 4.4
and 7.3.1, explicitly as a run that does not exist.

---

## 5. Decisions I made that are yours to overrule

**The guide's separate Tables and Figures back sections are absent.** Your
page order lists them between the last chapter and the references. This round
also asked for every figure beside the paragraph that cites it, and the two
cannot both hold. I kept the figures in the text and recorded the departure
under rule 23.

**Blank pages consume a page number without printing one**, which is why the
roman numerals run iii, v, vii to xiii, xv with gaps.

**Bold emphasis in the body renders as italic**, because the rules permit bold
only on headings. Roughly 300 places.

**The Part A tables went to Appendix F rather than being deleted.** Moving
them keeps every number in the document and costs about two pages against
deleting them outright.

**Appendix E lost one more paragraph than you named.** You asked for E.3's
second paragraph; the PowerShell material was in its third. I removed the
third, which is the one your sentence described, and kept the measured peak
working set, which is a result. The one fact in E.4 that a reader reproducing
this work needs, that the two STRING inputs are too large for version control,
moved to Appendix A.1 rather than being lost.

**Chapters III and IV are still `_v2` files.** The October drafts remain in
`thesis/chapters/` under their original names, as the only record of the
retired four-network design and of the pipeline before the repair. If you want
the v2 files renamed over the originals, that is one `git mv` each.

**Concat is reported as dropped for failing its seed control**, per your
decision, in Sections 4.2.4 and 5.11, where it is also recorded that this
departs from the design Dr. Ayati specified.

---

## 6. What is in the repository that is not in the thesis

- The eight retracted claims, listed in Section 7.1.2 and in `thesis/STATE.md`.
- The hepatocellular carcinoma necroptosis references, three entries, not
  cited because the finding they supported is retracted.
- Duan et al. (2015) and Liberzon et al. (2015), verified, superseded by the
  citations that replaced them, kept in `thesis/references.md` as a record.
- The cluster runs, excluded as incomplete. Appendix E.1 says so in one
  sentence and Chapter VI's limitations in one more.
- The October chapter drafts for III, IV and V, superseded but retained.
