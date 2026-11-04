# Test status, Tests 1 to 3

Last updated 2026-11-04. Written for Dr. Ayati, who asked for three tests on
the reconstructed graph in the 2026-10-29 meeting summary.

All three tests have now run, and every run they call for is complete.
Nothing in this file is a conclusion about biology. What remains is a set of
decisions rather than a set of runs, and each is marked as one.

## Summary table

| | Test 1, RokaiXplorer | Test 2, kinase filter | Test 3, rank shift |
|---|---|---|---|
| **what she asked for** | run RoKAI Explorer locally in R on the liver phospho data | filter for kinases expressed in the protein expression data, to avoid false positives | no cross validation; embed, train on concatenated embeddings, predict every phosphosite, compare healthy vs cancer with a KS test |
| **status** | **run**, locally in R, phospho only. 96 kinases scored, 55 significant at the FDR cutoff of 0.1 | both filters prepared, neither applied | **run at all 14,930 sites** with **20 nulls at both scales**. Spectral kept, concat dropped |
| **headline** | 47 of the 55 are down in cancer and 8 are up. CDKL5 carries the largest activity estimate of any kinase scored | the filter as written keeps 2 of 435 kinases; the alternative keeps 108 | 62 candidates clear the null maximum by 20 ranks or more in both site sets; **7 of them agree with both other tests** |
| **what exists** | `scripts/rokai/data/rokaixplorer_kinases.csv.csv` and `rokaixplorer_targets.csv`, 1,088 target rows | `outputs_prediction/kinase_filters/` with three CSVs and a report | `outputs_prediction/rank_shift/` and `rank_shift_allsites/`, and the 62-kinase shortlist as CSV and as `thesis/advisor_package/test3_candidates_shortlist.xlsx` |
| **what remains open** | nothing to run. The phospho-and-protein combined mode is unavailable, because the two sheets cannot be sample-matched | **her decision**: which filter | nothing to run. The all-sites sweep finished at its full 20 draws and no candidate count moved |
| **decision for Dr. Ayati** | none outstanding | protein-expressed or phospho-detected | whether 20 ranks is the margin she wants, and which of the 62 candidates to pursue |

---

## Test 1, RokaiXplorer: run

Run locally, as she asked. RokaiXplorer v1.0.0 was cloned from its public
repository, its dependencies installed by the `install_dependencies.R` it
ships, and the Shiny application launched under R 4.6.2 on this workstation,
served on the local loopback address. Its inputs were the prepared
`phospho.csv` and `phospho_metadata.csv`, with UniProt human as the reference
proteome.

The input conversion was redone once before the run. The first version mapped
gene symbols through PhosphoSitePlus and reported 48.4% coverage; the liver
sheets carry UniProt accessions directly, so that step was dropped and
coverage is essentially complete, 5,157 distinct sites from 6,571 rows with
three rejected for an unparseable site. The 48.4% figure is superseded.

**Settings.** UniProt human; PSP and Signor as the annotation sources; kinase
substrate, protein interaction, structure distance and co-evolution as the
network; minimum 3 substrates; FDR on with a cutoff of 0.1; phospho only.

**Result.** 96 kinases scored, **55 significant at FDR below 0.1** and 52 at
0.05. Of the 55, **47 are down in cancer and 8 are up**, which is the
direction most of Test 3's candidates also take.

| kinase | activity | z | FDR | substrates |
|---|---|---|---|---|
| CDKL5 | **+0.597** | 4.764 | 9.6e-06 | 3 |
| CSNK2B | +0.343 | 2.560 | 2.1e-02 | 5 |
| MAPK12 | +0.337 | **5.271** | 8.1e-07 | 5 |
| CDC7 | +0.299 | 3.923 | 2.9e-04 | 4 |
| MAPK13 | +0.252 | 3.881 | 3.2e-04 | 5 |

**On "CDKL5 is top", precisely.** CDKL5 has the largest activity estimate of
the 96, +0.597, and the largest in absolute value in either direction. By
z-score it is **second**, behind MAPK12 at 5.271. Both statements are worth
keeping straight, because CDKL5's estimate rests on three substrate sites and
MAPK12's on five, and two of each set are the same two sites.

**The caveat that matters.** CDKL5's activity rests on SQSTM1 S272 at log2FC
3.49 and T269 at 2.67; its third site, MPLKIP S40, is not significant. The
same two SQSTM1 sites also drive MAPK12, MAPK13 and CDK1. Removing them drops
all three MAPK-family kinases below the three-substrate threshold, so they
stop being scoreable at all. Test 1 and KSEA are therefore not independent
observations of these kinases: they are two statistics over the same two
measurements.

**What was not possible.** The Phosphorylation sheet labels its fractions F1
to F48 and ProteinExpression labels its own F26 to F61, with nothing linking
phospho sample *i* to protein sample *i*, so the combined
phospho-plus-expression mode could not be set up. Phospho only is what ran.

---

## Test 2, the candidate-kinase filter: built, awaiting her choice

Both filters built, neither applied to any run.

| filter | kinases kept of 435 |
|---|---|
| in ProteinExpression, unfiltered | 21 (4.8%) |
| in ProteinExpression, identified in at least 6 samples | **2** (0.5%), SMG1 and TTK |
| the kinase is itself phospho-detected, at least 6 samples | 108 (24.8%) |

**Why it is a decision and not a fix.** Her filter read literally leaves two
kinases, which is not a population a ranking can say anything about. The cause
is the data, not the filter: the whole ProteinExpression sheet is 444 proteins
and only 96 of its rows pass the identification threshold, which is also why
protein co-expression edges were disabled long ago. The phospho-detected
alternative keeps 108 and still excludes any kinase with no evidence of being
present in liver tissue.

Applied to the 62 candidates, the strict filter keeps **none** of them and the
phospho-detected filter keeps **23**.

**Decision needed from Dr. Ayati.** Which filter. Both lists are written and
ready to apply.

---

## Test 3, kinase rank shift: run

Run at 150 sites and then at all 14,930 sites. The spectral reproducibility
defect is fixed and the fix holds at both scales.

**Why the first attempt was discarded.** The 150-site pass reported 428 of 430
kinases as significantly shifted. Its own seed control, the healthy graph
scored against itself under two embedding seeds, reported 423, with identical
KS statistics and p-values and the same kinases at the top. The result was
indistinguishable from re-running one graph with a different random number.

**The cause, measured.** A graph with C connected components has a
C-dimensional Laplacian null space, and any basis of it is equally valid. The
embedding asked the eigensolver for 33 vectors while the healthy graph had
C = 29, leaving no room to converge, so it returned a different arbitrary
basis every run.

| setting | reproducibility across seeds | usable dimensions |
|---|---|---|
| as shipped | median absolute correlation 0.0009 | 2 of 32 |
| with a solver buffer | 1.0000 | 21 of 32 |
| buffer plus discarding all 29 null vectors | 1.0000 | 32 of 32 |

The repair is `SpectralEmbeddingStrategy.drop_null_space`, opt-in so no earlier
result moves, and every Test 3 run uses it.

**The seed control, the cleanest result.** Spectral flags **0 of 432** kinases
against itself at 150 sites and **0 of 432 at all sites**, every delta and
every KS statistic exactly 0, where before the repair it flagged 423. Kinase
rank shifts are reproducible, and that is the claim the rest rests on.

**Concat was dropped, 2026-11-03.** Its seed control flags 429 of 432 kinases,
median absolute rank delta 50.5 against 56.75 for the real comparison, so its
healthy-versus-cancer result is mostly a restatement of which random seed
node2vec drew. Averaging three seeds after a Procrustes alignment did not fix
it. Its KS statistics are also saturated, median 0.99 in all three modes. The
code and the completed runs stay in place; concat is simply not the embedding
any conclusion rests on. **This departs from the instruction, which named
concatenated embeddings specifically, so it needs saying rather than showing
as spectral numbers only.**

**The selection rule.** A kinase is a candidate when its real absolute rank
shift beats every null, clears the null MAXIMUM by at least 20 ranks, and
moves the same way at 150 sites and at all sites.

| threshold | candidates |
|---|---|
| excess >= 10 ranks | 93 |
| excess >= 20 ranks | **62** |
| excess >= 40 ranks | 21 |

173 of 432 kinases beat every null; 62 do so by 20 ranks or more in both site
sets. Regenerated by `thesis.analysis.test3_candidates`, which takes the
threshold as `--excess-min` and prints the null count it read in its header.

**Why the previous rule was replaced.** The z test divided by the standard
deviation of the null's shifts, so it had to discard every kinase whose nulls
came out identical: 205 of 432 at 150 sites and 302 of 432 at all sites. Those
were not the weak cases. A rewiring that returns the same shift on all 20
seeds, against a real shift 100 ranks away, is strong evidence that was thrown
out for having no variance to divide by. **38 of the 62 candidates are kinases
the z test discards.** The z and empirical columns are kept for reference
and select nothing.

### The seven that agree across all three tests

Agreement means a kinase gaining predicted relevance scores up, or losing
predicted relevance scores down, in both cross-references.

| kinase | excess | direction | KSEA | KSEA adj p | Rokai z | Rokai FDR |
|---|---|---|---|---|---|---|
| AKT3 | 120 | lost | -1.06 | 0.243 | -1.56 | 1.8e-01 |
| PRKCE | 81 | lost | -2.22 | 0.050 | -4.86 | 6.6e-06 |
| AKT2 | 66 | lost | -1.14 | 0.232 | -2.63 | 1.8e-02 |
| PRKCQ | 43 | lost | -1.11 | 0.235 | -4.01 | 2.3e-04 |
| CDKL5 | 29 | **gained** | +5.45 | 5.2e-07 | +4.76 | 9.6e-06 |
| PAK1 | 21 | lost | -3.18 | 0.006 | -8.27 | 1.1e-14 |
| PRKCI | 21 | lost | -1.02 | 0.254 | -2.94 | 7.4e-03 |

Of the 62, 7 agree in all three, 5 disagree, and 50 are incomplete, almost
always because KSEA cannot score the kinase. Agreement is not significance:
only PRKCE, PAK1 and CDKL5 have both cross-references significant at 0.05.
CDKL5 is the only one of the seven that gains relevance under cancer, and the
only one outside the BAD-centred substrate cluster described in the thesis.

The largest margins are a different set: GSK3A, MAP2K2, PRKCZ, AKT3, GAK,
PIK3CA, PRKCE, MAP3K8, PRKCB and AKT2, all clearing the null maximum by 66
ranks or more.

### What Test 3 does not settle

The direction clause selects nothing. All 432 kinases move the same way at 150
sites and at all sites. Read one way that is reassuring: the small sample was
representative. Read strictly it is the hub-bias pattern recorded elsewhere, a
shift that does not depend on which sites are scored being a property of the
kinase's own embedding rather than of the sites.

Most kinases shift LESS than their null, not more. The median z is negative at
both scales, -17.66 at 150 sites and -12.05 at all sites, and 120 kinases sit
at least 20 ranks below their null maximum in both. That coexists with 173
beating every null rather than contradicting it, since the two statements
describe different parts of one distribution. Those 120 are reported
separately as suppressed by real pairing.

**The sweep is complete, and the count held.** The all-sites sweep now
holds its full **20 null draws**, the last 15 having run overnight on
2026-11-04, and both scales are at 20. Recomputing the margins against all
20 changes no count: 173 of 432 kinases beat every null, and 93, 62 and 21
clear the maximum by 10, 20 and 40 ranks. Shortlist membership is identical.

The extra draws moved little. The null maximum rose at all for 29 of 432
kinases and never by more than 3 ranks, and only two candidate margins
changed, PIK3CD from 38 to 37 and MAP3K4 from 33 to 32. That the maximum is
this stable is itself the reason the five-draw figures were not misleading:
302 of 432 kinases return an identical shift on all 20 rewirings, so for
most of the population more draws add nothing to the maximum.

One caveat survives, smaller than before. A maximum can still only rise with
further draws, so the margins remain upper bounds in principle, and 12 of
the 62 now sit within 3 ranks of the 20-rank cutoff, with TTBK2 exactly on
it. Those 12 are the ones a 21st draw could move.

**Decision needed from Dr. Ayati.** Whether 20 ranks is the margin she wants,
with 10 and 40 reported so the effect of the choice is visible, and which of
the 62 candidates to pursue. The 7 agreeing across all three tests are the
obvious place to start, with the caveat above that Test 1 and KSEA are not
independent of each other for the CDKL5 and MAPK group.

---

## Also open, not part of the three tests

| item | status | waits on |
|---|---|---|
| node set, union or strict | both built and reported; strict keeps 923 of 14,596 kinase-site labels. Union is used throughout the thesis and strict is reported as the alternative | **Dr. Ayati**, to confirm |
| which of the 62 candidates to pursue experimentally | shortlist delivered as CSV and Excel | **Dr. Ayati** |
| which Test 2 filter applies | both built | **Dr. Ayati** |
