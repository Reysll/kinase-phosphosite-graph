# Review list

For Salvador, before submission. Three parts: the placeholders that must be
filled, the claims to verify personally, and the decisions that are mine rather
than yours and should be overruled if you disagree.

**Document:** `thesis/build/thesis.pdf`, 139 pages, of which **123 are
numbered body pages** and 13 are roman front matter. Built 2026-11-03.
Formatting is checked rule by rule in `FORMAT_CHECK.md`; no rule failed and two
could not be verified because the UTRGV guide itself is not in the repository.

---

## 1. Placeholders. 20 markers, in 7 files

### Must be filled before submission, 12 markers

| Where | What is missing |
|---|---|
| committee page | **Dr. Sergey, surname** |
| committee page | **Dr. Gauteng, surname** |
| dedication | the whole page, your own words |
| acknowledgments | the whole section. I listed the six factual items it should cover rather than drafting prose for you |
| acknowledgments | the collaborator's name and institution |
| acknowledgments | who supplied the liver workbook |
| acknowledgments | the grant number and its required wording. The NIH renewal is mentioned in the project notes but no number is recorded |
| acknowledgments | whether to acknowledge computing resources, which depends on whether any final run moves to the cluster |
| biographical sketch | the whole page. The guide wants birthplace and date, degrees with institutions and dates, professional experience and a permanent address. None of it is in this repository and I invented none of it |
| Section 3.2.1 | the liver dataset's source study, still unidentified |
| Section 3.8.3 | whether to untrack the build's metadata files or exclude them from the dirty test |
| Appendix E.1 | cluster allocation, if any final run moves there |

### Will clear themselves when the run lands, 7 markers

All seven are the same thing: the 20-null all-sites sweep. They appear in
Sections 4.8.1, 4.9.3 twice, 5.14.4, 6.4, 7.3.2 and Appendix B. When the sweep
finishes, run

```
.venv312/Scripts/python -m thesis.analysis.test3_candidates
```

then rebuild. The script prints the null count it used in its header, so the
document will state what it was computed from. **The candidate counts can only
fall**, never rise, because the margin is taken against the null maximum and a
maximum over more draws can only increase.

### One marker I could clear and did not, 1 marker

Section 4.11 asks for the eigenvalue spectrum to be recomputed on the rebuilt
graph. I did recompute it, and Figure 4.2 is the rebuilt graph's spectrum. The
`[TODO]` refers to the **numbers quoted in the Section 4.2.3 prose**, which are
still the earlier graphs' at 34, 116 and 122 components. Those numbers are
correct for the pipeline Part A evaluates, which is what that passage is
about, so I left them and the marker stands as a reminder rather than a defect.

---

## 2. Claims to verify personally

These are the places where I would want a second pair of eyes before the
document goes to a committee.

**The two numbers I corrected after the figures exposed them.** Both were
wrong in chapters I had already committed, and both are now right, but you
should confirm you agree with the fix.

1. The spectral repair table. I had reported median across-seed correlation
   0.0009 with 2 of 32 dimensions reproducible. That is the **earlier** union
   build, which had 29 components. On the current build, which has 21, the
   unrepaired code gives 1.0000 with 25 of 32. Table 4.1 now carries both rows
   and Section 5.10 explains why they differ. The explanation is that the
   solver is asked for 33 vectors whatever C is, so the room above the null
   space is 33 minus C.
2. The popularity baseline. `popularity_baseline_trials.csv.gz` holds the
   **pre-parity** variant, median 26.0, not the parity-corrected 25.0 quoted
   in the text. The text is right and comes from the report; the per-trial
   ranks behind the parity version were never saved, so Figure 5.3 can only
   plot the older one and is labelled accordingly.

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
after trimming it to one page. The file was always correct; only the message
is wrong, and I did not rewrite history to fix it.

---

## 3. Decisions I made that are yours to overrule

**Chapters III and IV are `_v2` files.** The October drafts are still in
`thesis/chapters/` under their original names, because they are the only record
of the retired four-network design and of the pipeline before the spectral
repair. Chapter II was updated **in place**, because unlike those two it is
superseded in the same role. If you want the v2 files renamed over the
originals, that is one `git mv` each.

**Bold emphasis in the body was rendered as italic**, because the rules permit
bold only on headings. Roughly 300 places. See note B of `FORMAT_CHECK.md`.

**Code listings use Courier New**, not Times New Roman, because a proportional
font destroys the alignment that makes a listing readable. The only
single-font departure in the document.

**No blank pages were inserted.** The guide is not in the repository and a
blank page in the wrong place is a formatting error, so I omitted rather than
guessed. Check the guide's page order against note E of `FORMAT_CHECK.md`.

**Figures are collected at the end of each chapter** rather than placed beside
the text that discusses them, because that is where the markdown puts the
captions. Self-consistent and the list of figures resolves, but you may prefer
them inline.

**The length is 123 numbered pages, against the 60 to 80 the outline
targeted.** The outline's estimate assumed single spacing. Nothing is padded.
If it must come down, Part A of Chapter V is 8 pages on a superseded pipeline
and the appendices are 17.

**The union node set is stated as the design choice** with the strict variant
reported as the alternative, 923 against 14,596 labels, per your decision. The
`[TODO]` asking the advisor to confirm it is removed.

**Concat is reported as dropped for failing its seed control**, per your
decision, in Sections 4.2.4 and 5.11. Section 4.2.4 also records that this
departs from the design Dr. Ayati specified and that she should be told rather
than shown spectral numbers only.

---

## 4. What is in the repository that is not in the thesis

So a reader of the repo does not go looking for it.

- The eight retracted claims, listed in Section 7.1.2 and in `thesis/STATE.md`.
- The hepatocellular carcinoma necroptosis references, three entries, not
  cited because the finding they supported is retracted.
- The cluster runs, excluded as incomplete.
- `outputs_prediction/.../allsites_spectral_summary.txt` and the quarantined
  `out/null/_INVALID_batch_words4/`.
- The October chapter drafts for III, IV and V, superseded but retained.
