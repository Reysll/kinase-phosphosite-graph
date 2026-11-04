# Review list

For Salvador, before draft submission. What remains open, what to verify
personally, and the decisions that are mine rather than yours.

**Document:** `thesis/build/thesis.pdf`, 139 pages, of which **119 are
numbered body pages**, 14 are roman front matter and 6 are unnumbered. Rebuilt
2026-11-04 after the Test 3 null sweep finished, after Test 1 was corrected to
a local run, and after a writing-rules pass over every chapter. Formatting is
checked rule by rule in `FORMAT_CHECK.md` against `UTRGV_FORMAT_GUIDE.md`: 29
rules, none failed, none unverifiable.

---

## 1. Open items. None left as placeholders

No `[TODO]` marker appears anywhere in the document, and Appendix A.7, which
had listed two facts as pending, is gone. Both are now plain statements.

The **liver dataset** takes your wording, in Chapter II, Chapter III and
Appendix G.3: a processed subset of 18 tumor and 18 matched adjacent non-tumor
samples from Gao et al. (2019), selected and preprocessed by Dr. Marzieh Ayati
before this work began. The separate statement that the workbook does not
record which control channel pairs with which tumor channel stays where it is:
that is a property of the file rather than of the cohort, and Chapters V and
VI depend on it.

The **MSigDB** sentence is adapted rather than used verbatim, because the file
contradicts the wording supplied. The export is not the Reactome canonical
pathway collection. It is MSigDB's curated collection: of 4,762 sets, 674 are
Reactome, 217 BioCarta, 196 the Pathway Interaction Database and 186 KEGG,
with 3,489 author-named expression sets. Section 3.2 now says that, says the
collection was identified from the file's own naming, and says the release was
not recorded. It also says what the file cannot settle, which is the point you
asked about: 4,762 matches no published total for that collection, the nearest
being 4,722 at release 4.0, so only the gene symbols date the export, to the
early 2010s. **If you would rather the thesis said "the Reactome canonical
pathway collection", that sentence would not match the file, and this is the
one place I did not follow the wording as given.**

---

## 2. The Test 3 null sweep finished, and the candidate list held

The all-sites sweep reached its full twenty draws on 2026-11-04. Recomputing
the selection against all twenty changes **no count**: 173 of 432 kinases beat
every null, and 93, 62 and 21 clear the maximum by 10, 20 and 40 ranks. The
shortlist is the same 62 kinases and the seven agreeing across all three tests
all survive. Two margins fell by one rank, PIK3CD 38 to 37 and MAP3K4 33 to 32.

This is worth a moment because it was not the expected outcome. The margins
were reported as upper bounds on the argument that a maximum can only rise.
It can, but it barely did: the null maximum moved at all for 29 of 432 kinases
and never by more than three ranks, because 302 of the 432 return an identical
shift on all twenty rewirings. The caveat survives in a smaller form, and the
thesis now states it that way: twelve of the sixty-two sit within three ranks
of the cutoff, with TTBK2 exactly on it, and those twelve are what a further
draw could move.

The companion z test gained resolution rather than candidates. Its degenerate
count fell from 359 to 302 of 432, so its family grew from 73 kinases to 130
and its passes from 27 to 51. Chapter V's Section 5.14.4 table, its
replication paragraph and Section 5.14.5 carry the new numbers, and the count
of candidates the z test cannot reach fell from 51 to 38 of the 62. **None of
this changes a candidate, a direction or the nominated site.**

One sentence in Chapter VII changed status rather than content: Section 7.3.2
was "Finish the Test 3 Null Sweep" and is now "Extend" it, since finishing it
is done.

---

## 3. Test 1 was corrected to a local run

The thesis had said the Test 1 result came from a hosted RokaiXplorer
deployment and that an attempt to run it locally had been abandoned. Both were
wrong. RokaiXplorer v1.0.0 was run **locally**, cloned from its public
repository, its dependencies installed by the `install_dependencies.R` it
ships, and launched with `shiny::runApp` under R 4.6.2 on this workstation,
served on the loopback address. Its inputs were `phospho.csv` and
`phospho_metadata.csv` with UniProt human as the reference proteome.

Corrected in Section 4.9.1, which had also described RokaiXplorer as "the
hosted interface to RoKAI" and now describes it as an interactive application
for phosphoproteomic analysis built on RoKAI, in Section 5.12, in the Appendix
A.5 run table, in `TEST_STATUS.md` and in `references.md`. The local run
details are recorded in Appendix A.1 beside the Python environment, which is
where someone reproducing the work would look. The advisor package needed no
change: it carries RokaiXplorer's numbers but never described how it was run.

**One sentence was kept rather than deleted, in the form you allowed.** There
is a real record of a redone conversion, in `scripts/rokai/data/mapping_report.txt`:
the first version mapped gene symbols through PhosphoSitePlus and reported
48.4% site coverage, and because both liver sheets carry UniProt accessions
directly, that step was dropped and coverage is essentially complete, 5,157
distinct sites from 6,571 rows with three rejected for an unparseable site.
Section 5.12 now says that and marks 48.4% as superseded. **The 48.4% figure
was live in the thesis until this round**, which is the substantive part of
this correction rather than the hosted-versus-local wording.

**Two stale references were fixed in passing**, both in the Appendix A.5 run
table, because this correction pointed straight at them. Test 1 input
preparation was listed as `python -m scripts.rokai.prepare_rokai_input`, which
does not exist; the script is `src_prediction.runners.run_rokai_prep`, and it
writes `mapping_report.txt` rather than the `rokai_prep_summary.txt` the table
cited, which is the superseded report. The all-sites Test 3 row still read
`-Nulls 5` and now reads `-Nulls 20`.

---

## 4. The writing rules, and what they changed

`thesis/WRITING_RULES.md` now states the rules the chapter sources follow:
the thesis addresses a reader and not the author or the build, it carries no
project history and no debugging history of helper scripts, software internals
belong to the appendix and the code listings, and the reference list is the
heading and the entries alone.

Applying them changed 61 passages across the abstract, all seven chapters, the
appendices, the front matter and the reference list. The full list is in the
commit message. The four largest groups:

**Project history left the body.** Chapter II's two "October draft" sentences,
Chapter III's "since 2026-11-03", its STRING "instruction is withdrawn"
passage, its union node-set paragraph and the symbol resolver's first-version
defect, Chapter IV's replacement date for the selection rule and its "earlier
project documentation" on metric labels, and the "earlier versions of this
work" framing in Chapters I, V and VII. Where a design was tried and dropped,
the text now says what was measured. Concat is "evaluated and dropped" in
Sections 4.2.4, 5.11 and 6.4, with its seed control flagging 429 of 432
kinases as the reason.

**Debugging history left the body**, in the four places the rules name as not
scientific findings: the symbol resolver reading the wrong column, the Holm
helper computing Benjamini-Hochberg under the Holm name, the significance gate
on the informative flag, and the input conversion that mapped gene symbols for
48.4% coverage. The four defects the rules keep are untouched, and all four
are still reported in full: the spectral null space, the negative sampler
truncation, the popularity-baseline parity requirement and the graph builder's
audit defects.

**Software internals left the body.** Section 3.8.3 no longer explains the
`-dirty` marker, Section 4.1 no longer names the worker and batch-size
defaults, and the appendix keeps both facts where the rules allow them.

**Section 7.1.2 is now "Claims the Controls Do Not Support"**, and all eight
claims are still listed there, with the two spectral-embedding statements
after them. Nothing was dropped from that section; only its framing changed.

**"Rather than" went from 114 occurrences in the chapter sources to 21**, of
which 19 render, at most three in any chapter. Two of the remainder sit in the
Appendix D.1 code listing.

**One number was made consistent.** The abstract said the two graphs hold
19,476 nodes and Chapters III and V say 19,480; the abstract now says 19,480.
The two figures are both correct and measure different things, 19,480 nodes in
the graph and 19,476 carrying at least one edge, so the three places that
labeled 19,476 as the node count, Table 4.1 and one sentence in Section 5.10,
now say "edge-bearing". No number changed.

---

## 5. What changed in the final draft fixes

**White space.** Every page of Chapters I to VII was measured. Four exceed one
third blank and all four are chapter ends, which you said is fine. Three
pages ended early because a figure would not fit below them, and the paragraph
that followed Figure 4.1, Figure 4.3 and Figure 5.2 now sits above it so the
text fills the page. Two more end early before Table 3.2 and Table 3.6, at
1.52 and 1.91 inches, and I left those: in both, the paragraph after the table
interprets it, so moving it up would put the reading before the evidence. Say
the word and it is two paragraph moves.

Fixing Figure 4.1 uncovered a defect I had introduced in the previous round:
its caption had been running into the paragraph after it as one block of 10 pt
text. It is now a caption of its own, and the other eleven were checked.

**Tables.** No row splits across a page. Tables under ten body rows are held
together, so Word moves the whole table to the next page rather than breaking
it. The six tables long enough to break repeat their header row, and every
continuation page in the PDF was checked for it. This costs one page, 119 to
120.

**Wording.** Three references to the advisor's direction are gone from the
body. The within-category metric is "adopted as the primary metric for this
comparison" in Sections 4.6 and 5.3, and the open choice between the Test 2
filters in Section 5.13 is recorded as open on its own terms. Seventeen
project-diary phrasings are now impersonal. Section 2.5.3's "the negative
result reported here" is "the findings reported here".

Section 2.9 also said "The work answers both, and the answers are negative",
one section after the phrase you flagged and the same problem, so I changed it
too; the paragraph states both outcomes in its own words immediately after.

---

## 6. The page count

**119 numbered pages.** The table pagination rules had taken it to 120;
correcting Test 1 returned the page, because the account of the input
conversion is shorter than the account of an abandoned run that it replaced.
Accepted per your instruction; no content was cut.

## 7. Claims to verify personally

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
| 62 candidates, 38 of them outside the z test's reach | `out/test3_candidates.txt` |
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

## 8. Decisions I made that are yours to overrule

**The MSigDB sentence is not the one you supplied.** Section 1 above gives the
reason: the file is not the Reactome canonical pathway collection. This is the
only place in this round where I did not use your wording as written.

**Two table gaps were left in place.** Arabic 24 and 32 end 1.52 and 1.91
inches short, before Tables 3.2 and 3.6. Both are well under the third you set
as the reporting threshold, and in both the following paragraph interprets the
table, so moving it above would put the reading before the evidence.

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

## 9. What is in the repository that is not in the thesis

- The eight retracted claims, listed in Section 7.1.2 and in `thesis/STATE.md`.
- The hepatocellular carcinoma necroptosis references, three entries, not
  cited because the finding they supported is retracted.
- Duan et al. (2015) and Liberzon et al. (2015), verified, superseded by the
  citations that replaced them, kept in `thesis/references.md` as a record.
- The cluster runs, excluded as incomplete. Appendix E.1 says so in one
  sentence and Chapter VI's limitations in one more.
- The October chapter drafts for III, IV and V, superseded but retained.
