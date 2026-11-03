# Test status, Tests 1 to 3

Last updated 2026-11-03 (Test 3 ran at all sites; selection rule replaced). Written for Dr. Ayati, who asked for three tests on
the reconstructed graph in the 2026-10-29 meeting summary.

Nothing in this file is a result. Where a run has not happened, it says so.

## Summary table

| | Test 1, RokaiXplorer | Test 2, kinase filter | Test 3, rank shift |
|---|---|---|---|
| **what she asked for** | run RoKAI Explorer locally in R on the liver phospho data | filter for kinases expressed in the protein expression data, to avoid false positives | no cross validation; embed, train on concatenated embeddings, predict every phosphosite, compare healthy vs cancer with a KS test |
| **status** | inputs ready, not run | both filters prepared, neither applied | **run at all 14,930 sites**, 2026-11-03, with 20 nulls at 150 sites and 5 at all sites. Spectral kept, concat dropped |
| **what exists** | `scripts/rokai/data/` with the converted CSVs, `scripts/rokai/README.md` with the exact install and launch commands | `outputs_prediction/kinase_filters/` with three CSVs and a report | `outputs_prediction/rank_shift/` and `rank_shift_allsites/` with every run, and `thesis/analysis/out/test3_candidates_shortlist.csv`, a 62-kinase shortlist |
| **blocker** | the install has to be run by hand; the sandbox declines to execute `Rscript` against a script that installs from the network | the filter as written keeps 2 of 435 kinases | none that stops the test. 52 of the 62 candidates are not KSEA-scoreable, so most of the shortlist has no second line of evidence yet |
| **second blocker** | the phospho and protein samples cannot be paired, so the combined mode is unavailable | none | resolved: `_build_scoring_cache` is chunked over sites, verified bit-identical, and an all-sites run peaks at 3.7 GB |
| **waits on which decision** | **hers**: is phospho-only acceptable, or does the sample correspondence need chasing with whoever produced the data | **hers**: which filter, protein-expressed or phospho-detected | **hers**: whether 20 ranks is the margin she wants, and which of the 62 candidates to pursue |

## Test 1, RokaiXplorer

Ready to run. R 4.6.2 is installed per-user. `scripts/rokai/README.md` carries
the clone, dependency install and launch commands verbatim.

Converted inputs, in `scripts/rokai/data/`:

| file | contents |
|---|---|
| `phospho.csv` | `Protein`, `Position`, 18 `Control_F*` and 18 `Case_F*` intensity columns, 5,157 sites |
| `phospho_metadata.csv` | `Group` row, Control or Case per sample |
| `protein.csv` | `Protein` plus the same 36 columns, 444 proteins |
| `protein_metadata.csv` | the same shape for the protein samples |
| `site_residues.csv` | not an input; keeps residue and gene recoverable, since RokaiXplorer keys on position alone |

Identifiers are UniProt accession plus integer position, and both liver sheets
already carry accessions, so no gene-symbol mapping is involved: 0 of 6,571
phospho rows rejected for a missing accession, 3 for an unparseable site.

**Blockers.** The install is a manual step. And the Phosphorylation sheet labels
its fractions F1 to F48 while ProteinExpression labels its own F26 to F61, with
nothing linking phospho sample *i* to protein sample *i*, so the combined
phospho-plus-expression mode cannot be set up. The well-defined run today is
`phospho.csv` with `phospho_metadata.csv` alone.

**Decision needed from Dr. Ayati.** Accept phospho-only, or treat the sample
correspondence as something to obtain from whoever generated the dataset.

## Test 2, the candidate-kinase filter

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
protein co-expression edges were disabled in this project long ago. The
phospho-detected alternative keeps 108 and still excludes any kinase with no
evidence of being present in liver tissue.

**Decision needed from Dr. Ayati.** Which filter. Both lists are written and
ready to apply.

## Test 3, kinase rank shift

Run at 150 sites and then at all 14,930 sites on 2026-11-03. The spectral
reproducibility defect is fixed and the fix holds at both scales. Kinase rank
shifts are reproducible and 173 of 432 exceed every degree-preserving null;
the rule below selects 62 candidates from them.

This is no longer a negative result, but it is not a clean one either, and the
limits are set out under "what this does not settle" rather than left to the
reader.

**Why the first attempt was discarded.** The 150-site pass reported 428 of 430
kinases as significantly shifted. Its own seed control, the healthy graph
scored against itself under two embedding seeds, reported 423, with identical
KS statistics and p-values and the same kinases at the top. The result was
indistinguishable from re-running one graph with a different random number.

**The cause, measured.** A graph with C connected components has a
C-dimensional Laplacian null space, and any basis of it is equally valid. The
embedding asked the eigensolver for 33 vectors while the healthy graph has
C = 29, leaving no room to converge, so it returned a different arbitrary basis
every run:

| setting | reproducibility across seeds | usable dimensions |
|---|---|---|
| as shipped | median absolute correlation 0.0009 | 2 of 32 |
| with a solver buffer | 1.0000 | 21 of 32 |
| buffer plus discarding all 29 null vectors | 1.0000 | 32 of 32 |

The repair is `SpectralEmbeddingStrategy.drop_null_space`, opt-in so no earlier
result moves, and every Test 3 run uses it.

**What ran.** Three sweeps on the rebuilt union graph, spectral only.

| sweep | sites | runs | time |
|---|---|---|---|
| the original six | 150 | 2 embeddings x 3 modes | 43.5 min |
| nulls, seeds 1 to 20 | 150 | 20 | 93.7 min |
| all sites | 14,930 | comparison, seed control, 5 nulls | 55 min |

A 20-null sweep at all sites is in progress. It can only shrink the candidate
list below, never grow it, for the reason given under "what this does not
settle".

**Concat is dropped from further runs, decision of 2026-11-03.** Its seed
control flags **429 of 432** kinases, median absolute rank delta 50.5 against
56.75 for the real comparison, so its healthy-versus-cancer result is mostly a
restatement of which random seed node2vec drew. Averaging three seeds after a
Procrustes alignment did not fix it, which rules out the rotation of the basis
as the whole explanation but does not identify what remains. Its KS statistics
are also saturated, median 0.99 in all three modes, leaving no headroom to
separate a real shift from noise. The code and the completed runs stay in
place; concat is simply not the embedding any conclusion rests on. This
departs from Dr. Ayati's instruction, which named concatenated embeddings
specifically, so it needs saying to her and not just showing as spectral
numbers. See RESEARCH_LOG.md.

**The seed control, the cleanest result.** Spectral flags **0 of 432** kinases
against itself at 150 sites and **0 of 432 at all sites**, every delta and
every KS statistic exactly 0, where before the repair it flagged 423. Kinase
rank shifts are reproducible. This is the claim the rest rests on and it holds
at both scales.

**Healthy versus cancer, all sites.** 426 of 432 kinases reach Holm
significance and all 426 are site-specific. That number on its own is not
evidence, which is what the two controls are for.

**The selection rule, replaced 2026-11-03.** A kinase is a candidate when its
real absolute rank shift beats every null, clears the null MAXIMUM by at least
20 ranks, and moves the same way at 150 sites and at all sites.

| threshold | candidates |
|---|---|
| excess >= 10 ranks | 93 |
| excess >= 20 ranks | **62** |
| excess >= 40 ranks | 21 |

173 of 432 kinases beat every null. 62 do so by 20 ranks or more in both site
sets. Driven by `thesis/analysis/test3_candidates.py`, which regenerates the
tables from files and takes the threshold as `--excess-min`.

**Why the previous rule was wrong, and it was wrong in a way that hid results.**
The z test divided by the standard deviation of the null's shifts, so it had to
discard every kinase whose nulls came out identical: 205 of 432 at 150 sites
and 359 of 432 at all sites. Those were not the weak cases. A rewiring that
returns the same shift on all 20 seeds, against a real shift 100 ranks away,
is strong evidence that was thrown out for having no variance to divide by.
**51 of the 62 candidates are kinases the z test had discarded.** The same
denominator inflated z without bound at the other end, which is why 91 of its
92 passers at 150 sites carried a non-normality flag and only 14 cleared 5
ranks of margin. The z and empirical columns are kept for reference and select
nothing.

**The shortlist**, `thesis/analysis/out/test3_candidates_shortlist.csv`, one
row per candidate with the Test 2 filters, the KSEA score and an agreement
column, sorted by agreement then by margin.

| | count |
|---|---|
| Test 3 and KSEA agree | 8 |
| disagree | 2 |
| not KSEA-scoreable | 52 |
| in ProteinExpression | 3 |
| through the strict filter | 0 |
| phospho-detected | 23 |

The eight that agree, agreement being gained relevance with KSEA up or lost
relevance with KSEA down: AKT3, PRKCE, AKT2, PRKCQ, CDKL5, PAK1, PRKCI,
PRKAB1. PRKCE and PAK1 are the two whose KSEA adjusted p is at or under 0.05,
both losing relevance under cancer with KSEA down. PRKCZ and MAPK13 disagree.
The RokaiXplorer column is present and blank until Test 1 runs.

The largest margins, which are not the same kinases: GSK3A, MAP2K2, PRKCZ,
AKT3, GAK, PIK3CA, PRKCE, MAP3K8, PRKCB, AKT2, all clearing the null maximum
by 66 ranks or more.

**What this does not settle.** Three limits, each measured rather than
supposed.

The direction clause selects nothing. All 432 kinases move the same way at 150
sites and at all sites. Read one way that is reassuring, the small sample was
representative. Read strictly it is the hub-bias pattern recorded for Results
1 and 2: a shift that does not depend on which sites are scored is a property
of the kinase's own embedding rather than of the sites.

Most kinases shift LESS than their null, not more. The median z is negative at
both scales, -17.66 at 150 sites and -12.05 at all sites, and 120 kinases sit
at least 20 ranks below their null maximum in both. That coexists with 173
beating every null rather than contradicting it, since the two statements
describe different parts of one distribution. Those 120 are reported
separately as suppressed by real pairing: the real cancer edges move them less
than a degree-preserving rewiring of those same edges does, which is a result
about the pairing.

The candidate count is an upper bound. A maximum over more draws can only
rise, so the 62 were computed against 20 nulls at 150 sites and 5 at all
sites. The sweep now running will lower some margins. Rerun
`thesis.analysis.test3_candidates` when it finishes; it prints the null count
it used in its header.

**Decision needed from Dr. Ayati.** Whether 20 ranks is the margin she wants,
with 10 and 40 reported so the effect of the choice is visible, and which of
the 62 candidates to pursue. The 8 agreeing with KSEA are the obvious place to
start, but 52 of the 62 are not KSEA-scoreable at all, so that filter reflects
KSEA's substrate coverage more than it reflects Test 3.

## Also open, not part of the three tests

| item | status | waits on |
|---|---|---|
| node set, union or strict | both built and reported; strict keeps 923 of 14,596 kinase-site labels | **Dr. Ayati** |
| `gene_protein.csv` truncated at the Excel row limit, costing 5.4% of PPI edges | replaced with STRING protein.info v12.5 and normalised, 2026-11-03. PPI edges 49,545 to 50,500 | nothing, closed |
| `protein_same_pathway` count from the 2026-11-02 build | unreproducible, that build retired | nothing, closed |
