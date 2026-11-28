# Restructure plan

Written 2026-11-27 against `thesis/build/thesis.pdf` (built 2026-11-19, 173
pages) and the seven chapter sources the build uses. It answers
`thesis/COMMITTEE_FEEDBACK.md`: the computer science sections should be
clearer, and the research questions should be answered explicitly.

No number in this plan is new. Every figure quoted below already appears in
the thesis or in `thesis/audit/CLAIMS.csv`. Word counts are measured on the
markdown sources, table markup included, so they are a budget and not a page
count.

Nothing in `thesis/chapters/` has been changed yet. This file is the proposal.

---

## 1. The research questions, exactly as Section 1.4 states them

> The work is organized around three questions. They are stated in the order
> they must be answered, because an answer to RQ1 is often taken as an answer
> to RQ2.
>
> **RQ1.** Does adding tissue-specific co-phosphorylation evidence to a
> heterogeneous graph of curated kinase-substrate associations change which
> kinases the model predicts for a phosphosite, and if so by how much?
>
> **RQ2.** Does any such change survive controls designed to distinguish
> biological signal from structural artifact, specifically a degree-preserving
> rewiring of the added evidence, a change of random seed, a baseline that uses
> annotation counts alone and a test of whether the predictions depend on the
> site at all?
>
> **RQ3.** Can the resulting pipeline nominate kinases, substrates or
> kinase-substrate pairs that an experimental collaborator can test, with the
> strength of each nomination quantified and not asserted?

### 1.1 Where each question is answered now

**RQ1.** Evidence appears in Section 3.5.1 (the edges that differ between the
two graphs, Jaccard 0.131), Section 4.10.2 (the definition of the paired
per-site shift), Section 5.1 (Experiment 1, median adjusted rank 188.0 to
165.0 under node2vec and 79.0 to 74.0 under spectral), Section 5.10
(Experiment 2, median absolute rank change of 12 ranks against a seed control
of zero), Section 5.11 (the structure of the shift) and Section 5.13 (median
absolute median shift of 3 ranks). It is answered explicitly in Section 7.1,
first paragraph, and in row 1 of Table 5.14.

**RQ2.** Evidence appears in Section 4.7 with Table 4.3 and Sections 4.7.1 to
4.7.4 (the four controls), Sections 5.2 to 5.7 (each control applied to
Experiment 1), Section 5.9 with Table 5.4 (the Experiment 1 verdicts),
Sections 4.10.3 and 4.10.4 (the fifty nulls and the Experiment 2 seed
control), Sections 5.10, 5.11, 5.13 and 5.14 (the Experiment 2 verdicts),
Section 5.24 with Table 5.13 (both experiments in one table) and Sections 6.1,
6.2, 6.3 and 6.6. It is answered explicitly in Section 7.1, second and third
paragraphs, and in row 2 of Table 5.14.

**RQ3.** Evidence appears in Sections 4.10.3, 4.10.6 and 4.11.1 to 4.11.4 (the
selection rule and the supporting analyses), Section 5.13 with Table 5.7 (the
23 candidates), Sections 5.15 to 5.22 (top-K gain, the eight focus sites, the
activity checks, expression, the differential sites, the case study and the
catalytic flag), Sections 6.4 and 6.4.1, Appendix B, Appendix C and Section
7.3.4 (the validation design). It is answered explicitly in Section 7.1,
fourth paragraph, and in row 3 of Table 5.14.

### 1.2 Questions answered only implicitly, and the gaps

Each item below is a place where the evidence exists and the answer is left
for the reader to assemble.

1. **No chapter names the question it answers.** Chapter V's opening maps its
   sections to experiments and to controls, never to RQ1, RQ2 or RQ3. A reader
   arriving at Section 5.3 cannot tell which question it serves. This is the
   single largest cause of the committee's "a lot of information without a
   clear path".
2. **RQ1's "by how much" has two answers and no single place holds both.**
   Section 5.1 gives the Experiment 1 figure and Section 5.10 the Experiment 2
   figure. Table 5.14 reports only the Experiment 2 figure of 12 ranks. The
   reader has to notice that the Experiment 1 number is withdrawn by RQ2 and
   not by RQ1.
3. **RQ2 names four controls and Experiment 2 runs two of them.** The
   degree-preserving rewiring and the seed control are run on both experiments.
   The popularity baseline and the site-dependence decomposition are
   Experiment 1 only. Experiment 2 adds a fifth control that RQ2 does not name,
   the within-site variance decomposition of Section 4.4.2, and that control is
   the one that produced the final model. RQ2's wording and the work no longer
   match, and nothing in the thesis says so.
4. **The "substrates" half of RQ3 is answered only by implication.** The
   nomination of substrates rests on the 1,854 differential phosphosites of
   Section 5.20, which are computed from the measurements alone and are not
   model output. Section 7.1 lists them under RQ3 without stating that they
   answer the substrate clause while the model answers the kinase clause.
5. **The kinase-substrate pair half of RQ3 has no nominated list.** The most
   testable output is a ranked set of pairs. The body gives the eight focus
   sites of Table 5.10, all of which are known pairs, and one case study. No
   section presents candidate pairs as a deliverable, although Section 7.3.4
   designs the experiment for them.
6. **Section 2.9 restates the research question in different words.** It frames
   the gap as two questions about connectivity and about the annotation prior.
   Those are good framings of RQ1 and RQ2 but they are a third vocabulary, next
   to Section 1.4 and Table 5.14.
7. **The abstract neither states the questions nor answers them in order.** It
   is a narrative of what happened. A committee reading the abstract alone
   cannot extract three answers.
8. **Section 1.4's own answer paragraph pre-empts Chapter VII.** The last
   paragraph of Section 1.4 already gives compressed answers. That is useful
   signposting, but it means the reader meets the answers before the questions
   have been motivated and never meets them a second time in a form that
   carries the evidence.

---

## 2. The proposed spine

Problem, then questions, then one chain per question, then significance.

```
Problem            1.1 to 1.3   phosphorylation, the annotation gap, why context should help
Questions          1.4          RQ1, RQ2, RQ3, unchanged in wording
Roadmap            1.4.1 new    Table 1.1, question by method by experiment by result by section
Background         II           what is known, what the open question is
  per RQ chain:
    method         III and IV   how the quantity in the question is produced and measured
    experiment     IV           which graphs, which regime, which control
    result         V            the measurement, with its control verdict beside it
    answer         VII 7.1      one paragraph per RQ: answer, evidence, caveat
Significance       VII 7.2 new  why it matters, three to four points
```

The chain is the point. Each of Chapters III to V gains a one-line marker
naming the question its section serves, and Chapter VII is the only place that
states an answer. Section 1.4's closing paragraph shrinks to a signpost that
points at 7.1 instead of answering.

### 2.1 Draft roadmap table

Proposed as **Table 1.1**, placed in a new Section 1.4.1 directly after the
three questions. Every number in it is already in the thesis.

| RQ | Method | Experiment | Key result | Answered in |
|---|---|---|---|---|
| RQ1 | leave-one-out ranking of 415 kinases, median adjusted rank | Experiment 1, four networks, 6,909 trials over 2,459 sites | 188.0 to 165.0 under node2vec, 79.0 to 74.0 under spectral | 5.1, answered 7.1 |
| RQ1 | paired per-site rank shift of 299 kinases over 13,051 sites | Experiment 2, two graphs on one shared node set | median absolute change of 12 ranks, 90th percentile 57 | 5.10, answered 7.1 |
| RQ2 | degree-preserving rewiring of the added edges | Experiment 1, spectral | 95.8 to 96.2% of trial ranks identical, 100% of the one coherent cluster | 5.3, answered 7.1 |
| RQ2 | seed control, same graph twice | Experiment 1, node2vec | noise 0.373 against an effect of 0.249 | 5.2, answered 7.1 |
| RQ2 | annotation-count baseline at parity | Experiment 1, all models | baseline median 25.0 against 74.0, Hit@20 45.1% against 22.0% | 5.5, answered 7.1 |
| RQ2 | variance decomposition of rank across sites | Experiment 1, spectral on a context network | kinase identity carries 99.97% over 3,228 sites | 5.4, answered 7.1 |
| RQ2 | mechanism: rank against embedding-graph degree | Experiment 1, both embeddings | Spearman -0.9995, and 95.5% of kinase degree is pathway co-membership | 5.6, answered 7.1 |
| RQ2 | within-site decomposition of the classifier logit | Experiment 2, three feature designs | a kinase-only term carries 99.3% of within-site variance in a 500-site sample | 5.11, answered 7.1 |
| RQ2 | seed control, same graph twice | Experiment 2, spectral, all three models | 0 of 299 kinases move | 5.10, answered 7.1 |
| RQ2 | fifty degree-preserving rewirings with a Holm-corrected z test | Experiment 2, pair-only | 32 of 299 beat every null, 23 are candidates, margins 1 to 5 ranks | 5.13, answered 7.1 |
| RQ3 | candidate rule over the fifty nulls | Experiment 2, pair-only | 23 kinases, 8 of 108 poor, 10 of 94 average, 5 of 97 rich | 5.13, answered 7.1 |
| RQ3 | site-level ranking, recovery of known pairs | Experiment 2, pair-only | known pairs at a median rank of 25 of 299, 261 kinases reach a top 10 | 5.12, 5.16, answered 7.1 |
| RQ3 | agreement of network rank, inferred activity and site change | Experiment 2, pair-only | CDKL5 at SQSTM1 S272, rank 3 of 299 in tumor, site up 1.58 log2 units, activity +0.448 | 5.21, answered 7.1 |
| RQ3 | Welch test per site on the measurements alone | Experiment 2, no graph and no model | 1,854 differential sites of 13,051, 742 up and 1,112 down | 5.20, answered 7.1 |

---

## 3. Chapter by chapter, with word budgets

Current body total, Chapters I to VII: **33,826 words**. Proposed total:
**32,300 words**. The body does not grow. The appendices take the detail and
grow from 5,750 to roughly 7,500 words.

| Chapter | Now | Target | Change |
|---|---:|---:|---:|
| I Introduction | 2,034 | 2,100 | +66 |
| II Background | 3,476 | 3,200 | -276 |
| III Data and graph | 6,446 | 5,700 | -746 |
| IV Methods | 7,515 | 7,100 | -415 |
| V Results | 8,367 | 7,900 | -467 |
| VI Discussion | 4,013 | 3,700 | -313 |
| VII Conclusion | 1,975 | 2,600 | +625 |
| **body** | **33,826** | **32,300** | **-1,526** |
| Appendices | 5,750 | ~7,500 | +1,750 |

### Chapter I, 2,034 to 2,100

- **Add** Section 1.4.1 with Table 1.1, the roadmap of Section 2.1 above.
  About 90 words of lead-in text plus the table.
- **Cut** the closing paragraph of Section 1.4, which currently answers all
  three questions in compressed form, down to a signpost sentence naming
  Section 7.1 as the place the answers are stated. Saves about 110 words.
- **Cut** Section 1.5 Contributions by about 250 words. It currently repeats
  the Chapter V numbers for the null, the baseline, the site-dependence check
  and the feature decomposition. Keep the four contribution headings and one
  sentence each, and let the chapters carry the figures.
- **Add** a one-sentence statement at the end of Section 1.2 that the three
  annotation strata are the axis on which "does it help where help is needed"
  is answered. About 30 words. The strata are already defined there.
- **Keep** Sections 1.1, 1.3, 1.6 and 1.7 as they are.

### Chapter II, 3,476 to 3,200

- **Move** Table 2.1 and the KSEA overlap discussion in Section 2.7, about 150
  words plus the table, to Section 5.8, which is where the result belongs. The
  background keeps the definition of KSEA and the statement that the two
  methods answer different questions.
- **Move** the baseline-parity figures in Section 2.8, the 2.11-fold advantage
  and the 415 against 420 candidate sets, to Section 4.7.3, which already
  states both. Saves about 100 words and removes a duplicate.
- **Shorten** Section 2.5.2 by about 120 words. Its null-space derivation is
  correct and useful, and Section 4.2.3 derives it again. Keep the background
  version at the level of "the multiplicity is C, so C vectors must be
  discarded" and let 4.2.3 do the measurement.
- **Add** nothing. Section 2.9 is rewritten rather than extended, so that its
  two framing questions are stated as RQ1 and RQ2 in the vocabulary of Section
  1.4. Net neutral.

### Chapter III, 6,446 to 5,700

- **Move** most of Section 3.2, the Experiment 1 network, to a new **Appendix
  H**. That is Sections 3.2.1 to 3.2.4 with Tables 3.1 and 3.2, about 1,033
  words. Keep a 250-word summary in the body: two node types, the seven
  curated relations, pathway co-membership at 90.6% of edges, the four
  networks, the node sets that differ, and a pointer to Appendix H. Saves
  about 780 words.
- **Move** Section 3.9, the PhosphoSitePlus audit, 209 words, to Appendix H.
  Keep two sentences: the file is not pre-filtered by organism, and reading
  the gene columns rather than the free-text name columns is what keeps the
  labels clean, at 0 changed node identifiers and 0 changed edges.
- **Move** the second half of Section 3.8, the phosphatase correction and the
  multi-site expansion, about 180 words, to Appendix H. Keep the correction in
  three sentences and the resulting count of 946 edges.
- **Add** Algorithm 1, graph construction, at the end of Section 3.5, about 130
  words in pseudocode plus 40 of caption. See Section 4.3 of this plan.
- **Add** the first appearance of the running example at the end of Section
  3.3.3, about 120 words. See Section 4.5 of this plan.
- **Add** two sentences at the end of Section 3.5.1 locating the running
  example's site in both correlation sets, about 40 words.
- **Keep** Sections 3.3, 3.4, 3.5.2, 3.5.3, 3.6, 3.7, 3.10 and 3.11.

### Chapter IV, 7,515 to 7,100

- **Add** Section 4.1.1, the formal problem statement, about 230 words plus
  three display lines. See Section 4.1 of this plan.
- **Add** Section 4.1.2, the notation table, about 60 words plus Table 4.1.
  Existing Tables 4.1 to 4.3 renumber to 4.2 to 4.4. See Section 4.2 of this
  plan.
- **Add** Algorithm 2 in Section 4.2.3, Algorithm 3 in Section 4.4.2,
  Algorithm 4 in Section 4.6 and Algorithm 5 in Section 4.10.3. About 440
  words of pseudocode and 120 of captions in total.
- **Add** two running-example paragraphs, at the end of Section 4.4.3 and of
  Section 4.10.2, about 150 words.
- **Move** the build A against build B diagnosis in Section 4.2.3, "The
  repair." and its two closing paragraphs, about 260 words, to the discussion
  under Listing D.1. The body keeps the repair itself, Table 4.2 and the two
  conclusions, that the severity is a property of the graph and that the repair
  is worth applying at any C.
- **Move** Section 4.8 KSEA, 213 words plus its equation, to Appendix H. Keep
  three sentences in the body: what KSEA scores, that the root of m belongs in
  the numerator, and that this thesis uses the two-tailed count of 12 of 64.
- **Move** Section 4.9.1 chunking, 214 words, to Appendix E, which already
  holds the run notes. Keep one sentence that scoring is chunked by site and
  that chunked and unchunked scoring are bit-identical.
- **Move** the empirical p-value derivation at the end of Section 4.13, about
  130 words, to Appendix H. Keep the conclusion, that an empirical p against
  fifty draws has a floor the candidate rule does not rely on.
- **Move** the detail of Sections 4.12.1 and 4.12.2, about 290 of their 406
  words, to Appendix H. Keep what each alternative is, in two sentences each,
  and why it was not adopted.
- **Keep** Sections 4.3, 4.4.1, 4.5, 4.6.1 to 4.6.4, 4.7, 4.10.1, 4.10.3 to
  4.10.6, 4.11 and 4.14.

### Chapter V, 8,367 to 7,900

- **Add** a one-line question marker under each section heading in the form
  "Question: RQ2, the degree-preserving rewiring." About 25 markers at 8 words
  each, 200 words. This is the cheapest change in the plan and the one that
  most directly answers the committee.
- **Add** two running-example callbacks, in Section 5.11 and Section 5.13,
  about 60 words, and a small table in Section 5.21 collecting the example end
  to end, about 40 words of caption. The numbers are the ones already in 5.21,
  5.13 and 6.4.1.
- **Add** two sentences to Section 5.9 saying which RQ each failed control
  bears on, about 50 words.
- **Move** Section 5.23, alternatives not adopted, 481 words with Tables 5.11
  and 5.12, to Appendix H, keeping about 130 words in the body: pathway nodes
  made rankings less site-specific, Residual2Vec failed its seed control at 299
  of 299 kinases, so one embedding carries every result. Saves about 350 words.
- **Move** Section 5.19, kinase expression, 160 words, to Appendix H. Keep two
  sentences: 219 of 262 measured kinases differ, so expression separates little
  and is a condition and not evidence.
- **Move** Section 5.22, non-catalytic kinases, 111 words, to Appendix H. Keep
  one sentence: among the 23 candidates only FAM20C is flagged, and the flag is
  a missing domain annotation.
- **Trim** Section 5.15 top-K gain from 337 to about 180 words. Keep Table 5.9,
  the statement that 38 to 39 kinases pass at each K and the warning that top-K
  reacts to one-rank moves near the cutoff. The list of largest gainers moves
  to Appendix B.
- **Keep** every other section. No result table leaves the body.

### Chapter VI, 4,013 to 3,700

- **Cut** about 210 words of repeated figures from Section 6.1. It restates
  every number of Sections 5.2 to 5.6. Keep one number per control as the
  anchor and keep the whole of the interpretation, which is the part Chapter V
  does not carry.
- **Cut** about 100 words from Section 6.2, whose chain from pathway cliques to
  degree to the null space to the ranking is stated twice, once as a list of
  steps and once as a list of consequences. One pass is enough.
- **Keep** Sections 6.1.1, 6.2.1, 6.2.2, 6.2.3, 6.3, 6.4, 6.4.1, 6.5, 6.5.1,
  6.6 and 6.7 as they are. Chapter VI is the most tightly written chapter and
  should not be the one that funds the additions.

### Chapter VII, 1,975 to 2,600

- **Rewrite** Section 7.1 as three subsections, 7.1.1 to 7.1.3, one per
  question, each with the three-part shape of Section 5 of this plan: direct
  answer, evidence with numbers already in the thesis, caveat. About 520 words
  against the current 400.
- **Add** Section 7.2, "Why This Work Matters", about 420 words. Four points,
  drafted in Section 6 of this plan. The existing Section 7.2 Methodological
  Recommendations becomes 7.3 and Future Work becomes 7.4, with their
  subsections renumbering.
- **Cut** the present Section 7.1.1 "What Was Contributed", 230 words, to about
  80. It repeats Section 1.5 almost sentence for sentence. The four
  contributions are named and the figures stay in Section 1.5 and in the
  chapters.
- **Keep** Section 7.1.2, the eight unsupported claims, which the committee
  will value, and renumber it under the new scheme.
- **Keep** the recommendations and the future work unchanged in content.

### Abstract, 366 words, unchanged in length

Reorder so that the three answers appear in the order of the questions. One
sentence per answer, drawn from the new Section 7.1. No new number. The
abstract stays at one page, which the format check requires.

---

## 4. Computer science clarity

Five additions and one renaming. Together they are the "CS sections should be
clearer" half of the feedback.

### 4.1 A formal problem statement

**Where.** New Section 4.1.1, immediately after Section 4.1 Overview, before
the embeddings. About 230 words.

**Draft.**

Let G = (V, E, R) be a heterogeneous graph whose node set V is the disjoint
union of a protein set P and a phosphosite set S, whose relation set is R and
whose edge set is E, a set of triples (u, v, r) with u and v in V and r in R.
Let the candidate kinases be a distinguished subset of the proteins, and let
the known kinase-substrate associations be the edges of the relation
`phosphorylates`, written Y, a subset of the candidate kinases crossed with S.
Let G minus Y denote the embedding graph, G with every `phosphorylates` edge
removed.

A model is a pair of maps. An embedding assigns to each node of the embedding
graph a vector of d real coordinates, and a scorer assigns to each kinase and
site pair a value in the unit interval computed from their two vectors and
from features of the pair. For a site s the scorer induces a permutation of the
candidate kinases by descending score, and the rank of a kinase k at s is its
position in that permutation.

The prediction task is to produce that permutation at every site, given the
embedding graph and Y. Two instances of it are used. The leave-one-out
instance removes one element of Y, refits the scorer and reports the rank of
the removed kinase. The predict-all instance fits one scorer per graph and
reports the full matrix of ranks.

The context question is a comparison of two instances. Given two graphs on one
shared node set that differ in exactly one relation, let the shift of a kinase
at a site be its rank in the second graph minus its rank in the first. The
question is whether the distribution of that shift over sites, summarized per
kinase, exceeds what a degree-preserving rewiring of the differing relation
produces.

### 4.2 A notation table

**Where.** New Section 4.1.2, directly after the problem statement, as the new
**Table 4.1**. Existing Tables 4.1, 4.2 and 4.3 renumber to 4.2, 4.3 and 4.4,
and the cross-references in Sections 4.2.3, 4.4.2, 4.7, 5.6, 5.11 and Appendix
G move with them.

**Draft.**

| Symbol | Meaning | First used |
|---|---|---|
| G, V, E, R | graph, nodes, edges, relations | 3.1 |
| P, S | protein nodes, phosphosite nodes | 3.2.1 |
| 𝒦 | the candidate kinases, a subset of P. 435 in Experiment 2, of which 299 are ranked | 3.4 |
| Y | the known kinase-substrate associations, 14,596 | 3.3 |
| G minus Y | the embedding graph, `phosphorylates` removed | 4.3 |
| C | connected components of the embedding graph, counted at size two and above | 3.2.4 |
| A, D, L | adjacency, degree and symmetric normalized Laplacian | 4.2.3 |
| d | embedding dimensions, 32 throughout | 4.2.4 |
| u(k), v(s) | the embedding vector of kinase k and of site s | 4.4.1 |
| x(k, s) | the feature vector of the pair | 4.4.1 |
| m(k, s) | the Kinase Library percentile of the pair, divided by 100 | 4.4.2 |
| miss(k, s) | 1 when no percentile exists for the pair | 4.4.2 |
| r_H(k, s), r_C(k, s) | rank of k at s in the healthy and in the cancer graph, 1 to 299 | 4.10.2 |
| D(k, s) | the shift, r_C minus r_H. Negative means a better rank in tumor | 4.10.2 |
| N | degree-preserving rewirings drawn, 50 in Experiment 2 | 4.10.3 |
| eta squared | share of rank variance carried by kinase identity | 4.7.4 |
| rho | Spearman rank correlation | 4.13 |

**One renaming is required.** Section 4.4.1 currently writes the feature
vector as x(K, S) = [K, S, |K − S|, K ⊙ S], where K is a matrix of kinase
embeddings. The same letter is the natural name for the candidate kinase set.
Use the script 𝒦 for the set and u(k) and v(s) for the two vectors throughout.
The files to touch are `chapter_04_methods_v2.md` Sections 4.4.1 and 4.4.2,
`chapter_05_results_v2.md` Section 5.11, `chapter_06_discussion.md` Section
6.2 and Listings D.2 and D.3 in `appendices.md`. The code listings keep their
real variable names, with a sentence saying so.

### 4.3 Pseudocode boxes

Five boxes. Each is 12 to 25 lines, set in the same monospace block style as
the Appendix D listings, numbered as algorithms and listed in the List of
Tables under the UTRGV rules only if the Graduate College requires it. Check
rule 18 of `thesis/build/FORMAT_CHECK.md` before the first build: the current
check expects every captioned block to be a table or a figure, so an
`Algorithm N` caption needs the checker extended or the boxes captioned as
figures.

| Box | Content | Where | Lines |
|---|---|---|---|
| Algorithm 1 | Graph construction. Derive the shared node set from measured sites, their parent proteins, the PhosphoSitePlus kinases with their substrate sites and the DEPOD phosphatases. Build the six shared relations. For each condition, compute block-wise correlations over the measured site pairs, take the percentile per sign, emit the two correlation sets. Return the two graphs. | end of Section 3.5, after Table 3.7 | 22 |
| Algorithm 2 | Spectral embedding with null-space repair. Symmetrize and binarize, build L, count C on the undirected embedding graph, request C + d + 1 vectors, sort the eigenvalues, slice from index C to C + d. Note the solver returning fewer zero eigenvalues than C. | Section 4.2.3, replacing the prose of "The repair." | 12 |
| Algorithm 3 | Pair features and logistic regression. Build positives from Y, negatives per site from the candidates not known at that site capped at 50, assemble x(k, s) for the chosen feature design, standardize on the training matrix, fit, then score every candidate at every site and rank within the site. | Section 4.4.2, after the three-model table | 18 |
| Algorithm 4 | Held-out evaluation. Branch one, a leave-one-out trial: mask the row of the held-out edge, refit, score, remove the site's other known kinases, report the rank. Branch two, five-fold cross-validation by pair: split Y restricted to measured sites and ranked kinases, remove the fold's pairs from the positives, refit with the same negatives, rank at the fold's sites. | Section 4.6, with branch two cross-referenced from Section 4.9 | 20 |
| Algorithm 5 | Null-model shift test. Compute the real shift per kinase and site and summarize by its median over sites. For each of N rewirings, rewire the differing relation preserving every degree, rerun embedding, fitting, scoring and ranking, and summarize the same way. Select a kinase when its absolute real summary exceeds all N null summaries and a one-sided z test against the null mean and standard deviation has a Holm-adjusted p below 0.05. Hold out a kinase whose null summaries have zero spread. | Section 4.10.3, after the candidate rule | 16 |

Each box replaces prose rather than adding to it, which is how Chapter IV
stays inside its budget while gaining four of the five.

### 4.4 Figure 4.1 needs one revision

Figure 4.1 is captioned as the final pipeline and was drawn before the
pair-only model. Appendix G already flags that it should be checked by eye.
Redraw it so that the three feature designs appear as a branch and the
pair-only branch is marked as the final model, and so that the five algorithm
boxes can be referenced from it. No number changes.

### 4.5 One running example, CDKL5 at SQSTM1 S272

The example is already the Chapter V case study. Threading it earlier turns
the method chapters into a narrative with a destination. Each appearance is
short and uses only numbers already in the thesis.

| Where | What it says | Numbers used |
|---|---|---|
| 3.3.3, after Table 3.5 | The example site. `SITE:SQSTM1-S272` is one of the 13,051 measured site nodes, placed on the UniProt canonical position by its 15-residue window, and it is one of the 908 measured sites that carry a known kinase. Its neighbor T269 is the second site of the pair. | 13,051, 908 |
| 3.5.1, after the cutoff paragraph | The example in both graphs. State the site's correlation-edge count in the healthy and in the cancer graph, read from the edge file. **Do not assert a count until it is read.** The surrounding sentence already gives the context, that 217 measured sites have no healthy correlation edge and 83 no cancer one. | 217, 83, plus two counts to be read from `outputs_v3/graph/copheemap_edges.csv.gz` |
| 4.4.3, after the coverage paragraph | The example's motif feature. CDKL5's Kinase Library percentile is 91.4 at S272 against 73.6 at T269, so the motif term separates the two neighboring sites that the network alone would treat alike. | 91.4, 73.6 |
| 4.10.2, after the definition of the shift | The example's shift. D(CDKL5, SQSTM1 S272) is the kinase's rank in the cancer graph minus its rank in the healthy graph at that one site, and the kinase-level statistic is the median of that quantity over the 13,051 measured sites. | 13,051 |
| 5.11, one sentence | The example under the three designs. CDKL5 at S272 ranks 222 under the embedding-feature model, 33 under the motif-augmented model and 3 under the pair-only model in the cancer graph. | 222, 33, 3 |
| 5.13, one sentence | The example as a candidate. Median shift -5 ranks, better in tumor at 56.0% of sites, null maximum 4, margin 1 rank. | -5, 56.0%, 4, 1 |
| 5.21, the existing case study, with a new summary table | The example end to end: site mapping, motif percentile, rank in each graph under each model, kinase-level shift and margin, inferred activity, the site's own change and the literature. | every number above plus 1.58, 2.9e-30, +0.448, 24.15, 0.0004 |

The example also carries the honest part of the story. Section 6.4.1 already
says that the RokaiXplorer score and the site's own rise share two of five
substrate sites, that no site change is protein-corrected and that no source
connects these two sites to liver cancer. Keep all three qualifications in the
summary table's note.

---

## 5. Experiment 1 as a story step

Experiment 1 currently reads as a failed experiment reported at length.
Reframed, it is the measurement that forced every design choice in Experiment
2. Four short insertions, no number changed.

**Section 1.3, added after the hypothesis paragraph.**

> The thesis tests that hypothesis twice. The first test built a curated
> network and three liver-context variants of it and evaluated them by
> leave-one-out. Its apparent support did not survive the controls, and the
> reason was traceable: the context edges acted through how many edges each
> node received and not through which sites they connected. That result is
> what specified the second test. Each part of the traced mechanism became a
> design requirement, one shared node set so that coverage and context are not
> confounded, a repaired embedding so that two runs of the same graph agree,
> and features that carry no per-kinase constant so that a ranking can differ
> from site to site.

**Section 3.1, replacing the second sentence of the Experiment 1 paragraph.**

> Experiment 1 is reported in full because its three structural defects and
> its measured mechanism are the specification Experiment 2 was built to meet,
> and because a reader cannot judge the second construction without seeing what
> the first one got wrong.

**Chapter V opening, added to the second paragraph.**

> The Experiment 1 sections are ordered so that the mechanism becomes legible
> rather than so that the controls appear in the order they were run. Each one
> removes a candidate explanation, and Section 5.6 names the single cause that
> remains. Section 5.9 then states which part of that cause each Experiment 2
> design choice addresses, and Sections 5.10 onward report what happened when
> it was addressed.

**Section 5.9, added before the final paragraph.**

> Read forward, the four verdicts are a specification. The null failing says
> build two graphs whose only difference is the relation under test. The seed
> control failing says use a deterministic embedding and prove it is
> deterministic. The baseline winning says report the annotation prior beside
> every result. The site-dependence check failing says decompose the score
> within a site before reading a ranking as a per-site prediction. Experiment 2
> meets all four.

---

## 6. Draft Chapter VII material

### 6.1 Section 7.1.1, RQ1

**Answer.** Yes, and the size of the change depends on which comparison is
made. Between the Experiment 2 healthy and cancer graphs, which share one node
set and differ only in their co-phosphorylation edges, a kinase's rank at a
site changes by a median of 12 ranks with a 90th percentile of 57, while the
seed control that embeds the same graph twice leaves every kinase's median
shift at zero and moves ranks at one site of 13,051. Summarized per kinase the
change is smaller, a median absolute median shift of 3 ranks over the 13,051
measured sites. In Experiment 1 the same question returned a larger apparent
change, a median adjusted rank improving from 188.0 to 165.0 under node2vec
and from 79.0 to 74.0 under the spectral embedding, and Section 7.1.2 explains
why that figure is not an answer to this question.

**Caveat.** The measured change is a change in a ranking and not a measured
change in biology. Two graphs built from different samples of the same tissue
will differ in their rankings for any reason that changes the graph, which is
exactly what RQ2 exists to test.

### 6.2 Section 7.1.2, RQ2

**Answer.** In Experiment 1, no, and establishing that is its principal
result. In Experiment 2, yes for a minority of kinases.

**Evidence, Experiment 1.** The degree-preserving rewiring left 95.8 to 96.2%
of trial ranks identical and reproduced 100% of the one biologically coherent
cluster. The seed control moved the median adjusted rank by 17 ranks against
the context effect's 7, a rank-biserial of 0.373 against 0.249. The
annotation-count baseline, built at parity, reached a median adjusted rank of
25.0 against the best model's 74.0 and a Hit@20 of 45.1% against 22.0%. Kinase
identity accounted for 99.97% of the variance in within-site rank over 3,228
sites. The mechanism is identified and not inferred: the ranking is
degree-ordered at Spearman -0.9995, 95.5% of a candidate kinase's degree is
pathway co-membership and the undiscarded Laplacian null space placed the
square root of degree as a third to a half of the embedding at an R squared of
1.0000.

**Evidence, Experiment 2.** With the embedding repaired, one shared node set
and features carrying no per-kinase constant, the seed control is zero for all
299 kinases under all three models, 261 of 299 kinases reach a top 10
somewhere and no kinase moves uniformly between the two graphs. Against fifty
degree-preserving rewirings, 32 of 299 kinases beat every null and 23 also
pass a Holm-corrected z test.

**Caveat.** The 23 margins are 1 to 5 ranks and are upper bounds at fifty
draws, so more nulls can only remove candidates. The list also depends on the
feature design: the three designs gave 60, 5 and 23 candidates with almost no
overlap, and the defense of the pair-only list is that it is the only one whose
rankings vary by site and whose seed control is zero.

### 6.3 Section 7.1.3, RQ3

**Answer.** Yes, at two levels, with the strength of each nomination measured
rather than asserted, and with the substrate half of the question answered by
an analysis that uses no graph and no model.

**Evidence.** At the kinase level the pipeline nominates 23 candidates drawn
from all three annotation strata, 8 of 108 poor, 10 of 94 average and 5 of 97
rich, each with its median shift, its share of sites improved, its null
maximum, its margin and its Holm-adjusted p reported in Table 5.7. At the site
level the rankings recover known pairs, 345 of 1,407 in the top 10 of the
cancer graph at a median rank of 25 of 299, and at the eight focus sites CDK2
and CDK1 rank first and second at NPM1 S70 and CSNK2A1 second at MCM2 S139.
One case has independent lines of evidence in agreement: CDKL5 at SQSTM1 S272,
ranked third of 299 in tumor and fifth in normal, at a site up 1.58 log2 units
in tumor, with the highest inferred kinase activity of any kinase at +0.448.
For substrates, 1,854 of the 13,051 measured sites are differential at an
adjusted p below 0.05 and an absolute log2 fold change of at least 1, 742 up
and 1,112 down, computed from the measurements alone.

**Caveat.** The kinase-level support from an independent activity estimate is
weak: RokaiXplorer scores only 6 to 12 of the 23 candidates and agrees in
direction with 2 to 5, no better than an even split. The CDKL5 agreement is
less than four independent observations, since the activity score and the
site's own rise share two of five substrate sites, and no site change in this
thesis is corrected for the abundance of its protein.

### 6.4 Section 7.2, Why This Work Matters

Four points, about 420 words. Each is already supported in the thesis.

**1. A plausible result was produced by a mechanism unrelated to the
hypothesis, and the controls that caught it are cheap.** Experiment 1 produced
significant, internally consistent and biologically readable findings,
including a necroptosis kinase cluster, by ranking kinases on pathway
annotation breadth re-encoded as graph degree. One rewiring and one rerun cost
the same as the result they test and returned 95.8 to 96.2% identical ranks.
Any study that adds context edges to a biological graph and reports an
improvement is exposed to the same failure, and the four controls of Section
4.7 are a checklist for it.

**2. A defect in a widely used embedding is diagnosed and repaired.** The
normalized Laplacian of a graph with C components has a C-dimensional null
space, and discarding one eigenvector is correct only when C is one.
Biological graphs assembled from heterogeneous sources are routinely
disconnected. The repair raises the across-seed per-dimension correlation from
0.0009 to 1.0000 with 32 of 32 dimensions reproducible, and it removes the
degree channel completely. The defect is a property of the implementation and
not of the method, so the diagnosis transfers.

**3. A ranking metric can look good while the model answers a different
question, and one decomposition exposes it.** Kinase identity carried 99.97%
of within-site rank variance in Experiment 1, and in Experiment 2 a
kinase-only feature term carried 99.3% of the within-site score variance in a
500-site sample while the recovery of known pairs looked reasonable. Splitting
the score into its kinase-only and pair parts takes minutes and is the
difference between a per-site prediction and one global ordering applied
everywhere. The repaired, pair-only model moves the count of kinases reaching
a top 10 somewhere from 27 to 261 of 299 and improves the median rank of known
pairs from 63 to 25.

**4. The outputs a collaborator can act on are separated by how much they
depend on the model.** Three deliverables are offered with their dependence
stated: 1,854 differential phosphosites that depend on no graph and no model,
site-level rankings whose held-out accuracy equals their training recovery at a
median rank of 25 of 299, and 23 candidate kinases whose margins of 1 to 5
ranks are reported as small. A collaborator deciding where to spend an
experiment can read that ordering directly, which is the practical form of
"quantified and not asserted".

---

## 7. Effort and order

Hours are for drafting and self-review, not for a build or a claim recheck.
Add one hour for a build and `format_check.py` pass and two hours for a claim
recheck at the end.

| # | Task | Hours | Depends on |
|---|---|---:|---|
| 1 | Chapter V question markers, one line per section | 2 | none |
| 2 | Chapter VII: rewrite 7.1 as 7.1.1 to 7.1.3, add 7.2, trim the contributions, renumber | 5 | 1 |
| 3 | Chapter I: Section 1.4.1 and Table 1.1, trim 1.4's closing paragraph and 1.5 | 3 | 2 |
| 4 | Chapter IV: Sections 4.1.1 and 4.1.2, the notation table, the 𝒦 and u, v renaming across five files, table renumbering | 6 | 3 |
| 5 | Algorithms 2 to 5 in Chapter IV, with the matching prose cuts | 6 | 4 |
| 6 | Algorithm 1 and the Chapter III moves to Appendix H | 5 | 5 |
| 7 | The running example, six insertions plus the Section 5.21 summary table. Read the two correlation-edge counts first | 4 | 6 |
| 8 | Experiment 1 reframing, the four insertions of Section 5 above | 2 | 2 |
| 9 | Chapter V moves to Appendix H and the top-K trim | 3 | 6 |
| 10 | Chapter II cuts and the Section 2.9 rewrite in RQ vocabulary | 3 | 2 |
| 11 | Chapter VI trims | 2 | 10 |
| 12 | Abstract reorder | 1 | 2 |
| 13 | Figure 4.1 redraw | 2 | 5 |
| 14 | Appendix H assembly, front matter lists, cross-reference sweep | 4 | 6, 9, 10 |
| 15 | Build, format check, claim recheck | 3 | all |
| | **total** | **51** | |

**Order.** Do 1 and 2 first. They are the direct answer to the feedback and
they fix the spine, so everything else lands in a structure that already works.
Then 3, which makes the roadmap consistent with the new 7.1. Then the computer
science block, 4 to 7, in that order, because the notation and the renaming
must settle before any pseudocode or example is written. Then 8 to 11, the
cuts that pay for the additions. Then 12 and 13. Then 14 and 15.

Checkpoints worth stopping at: after 2, send Section 7.1 and 7.2 to the
advisor alone, since those two sections are what the feedback asked for and
confirming them is cheap. After 7, build once and read Chapters III to V end
to end to check that the running example survives the moves. After 15, rerun
the claim recheck and confirm that the counts in
`thesis/audit/RECHECK_DECISIONS.md` have not regressed.

**One risk to flag before starting.** The format checker has 25 rules and rule
18 requires every captioned block to be a table or a figure. Five algorithm
boxes either need the checker extended or need to be captioned as figures,
which would move the figure count from 13 to 18 and change the List of
Figures. Decide which before task 5, because it is cheap then and expensive at
task 14.
