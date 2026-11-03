# Research log

One entry per experiment, newest last. Each entry records the date, the change,
why it was made, what it produced and what was decided. Numbers here are
measured. Anything not yet measured says so.

Branch: `research/context-model`, from `main`. The goal of this branch is a
model that works, not a documented thesis. Earlier negative results are in
`STATE.md` (findings 1 to 37) and `EMBEDDING_DEFECT.md`.

---

## 2026-10-27 | Step 0: fast screening harness

**Change.** Added `thesis/analysis/screen.py`. It runs any model configuration
on a fixed subsample of the frozen leave-one-out trials and scores it against
five pass/fail criteria plus a kinase-centric metric. No project code was
modified.

**Why.** Every configuration measured so far cost between one and six hours, so
only four have ever been run. The binding constraint on finding a working model
is the number of configurations that can be rejected per evening, not the
precision of any single one.

### Design decisions and the measurements that forced them

**The subsample is exact, not approximate.** `run_leave_one_out` uses its
`positive_edges` argument for three separate things: the training matrix, the
site to true kinase map and the trial list. Subsampling that frame would shrink
the training set, which changes the model being screened. The harness instead
monkeypatches `leave_one_out._prepare_trials`, following the precedent in
`null_network.py` and `random_negatives.py`, so `positive_edges` stays the full
6,909 edges for training while only the trial list is cut. Each trial fits its
own model from the same full training matrix and the embedding is fit once
outside the loop, so every retained trial produces the rank it would in a full
run. Verified: 60 of 60 probe trials reproduced the full liver FC run's
`adjusted_held_out_rank` exactly. The same argument holds for the predict-all
pass, which receives `positive_edges` unrestricted exactly as the shipped
runner does, so the global model and every masked model are unchanged and
`target_sites` only decides which sites get scored.

This exactness is what makes the subsample cheap to validate. The current
model's scorecard can be computed by restricting the existing full runs, with
nothing to run.

**The trial subsample had to become two phase.** The frozen set is 85% rich
(5,872 rich, 836 average, 201 poor). A proportional 1,000-trial draw leaves 29
poor trials, which is too few for criterion 1, which tests poor and average
separately. The first design was therefore balanced: all 201 poor, 350 average,
500 rich. That design failed its own validation. The context effect lives almost
entirely in rich kinases, so a balanced draw diluted it from the full run's
rank-biserial 0.380 down to 0.072, and 3 of 12 scorecard verdicts disagreed with
the full run. The fix is two overlapping phases drawn in one pass and covered by
one run: a proportional phase of 1,000 trials that drives every overall test,
and a boost phase that tops the thin strata up to 201 poor and 350 average for
the per-stratum tests. Union 1,401 trials, flagged by `in_prop` in
`out/screen/screen_trials.csv`. After the fix, 12 of 12 verdicts agree with the
full run.

**The site subsample is two sets for one predict-all pass.** 300 FC-valid sites
drawn at random carry criterion 4, because eta-squared is a property of the site
population and must not be measured on a hand-picked set. A random 300-site draw
would leave almost no kinase with 5 known substrates, so the kinase-centric
metric gets its own set: every substrate site of the 29 kinases that have at
least 5 known substrates among the FC-valid sites, which is 337 sites. The union
is 612 sites, scored once. Seed 20261027, saved to `out/screen/screen_sites.csv`.

**Thresholds.** Criteria 1, 2, 3 and 5 are relative, so their thresholds follow
from the design: the model must win with Holm-adjusted p below 0.05, and for
criterion 5 the effect must exceed the measured node2vec seed-noise ceiling of
|r| = 0.373. Criterion 4's two numbers are judgement calls, set just beyond what
node2vec already reaches (eta-squared 0.990 to 0.992, median per-kinase rank SD
8.2 to 10.2), so passing means being more site-aware than any model measured so
far. They are constants at the top of `screen.py` and should be reviewed.

### Reference scorecard: the current model (original spectral)

Computed from the full runs on disk, restricted to the subsample. Full-run
verdicts in brackets where they are reported separately in
`out/screen/reference_scorecard.txt`.

| Criterion | Generic | Liver FC |
|---|---|---|
| 1 beats popularity (overall, poor, average) | FAIL | FAIL |
| 2 beats degree baseline | FAIL | FAIL |
| 3 beats its own degree-preserving null | N/A | PASS |
| 4 site dependence | FAIL | FAIL |
| 5 context effect exceeds seed noise | PASS | PASS |
| 6 kinase-centric AUC above chance (added) | FAIL | PASS |

Criterion 1 fails overall and on average kinases but passes on poor kinases in
both networks (rank-biserial +0.626 generic, +0.480 liver FC), which reproduces
finding 36. Criterion 3 is N/A for Generic because the null randomizes the
correlation edges and Generic has none. Criterion 4 fails by a wide margin,
eta-squared 0.9998 and median per-kinase rank SD 1.02 on the 300 random sites.
Generic covers only 29 of those 300 sites, which is the known 12% coverage of
the small generic graph file and not a new result.

### The kinase-centric metric is the one place the model shows signal

Ranking sites for each kinase, rather than kinases for each site, is the
direction in which the popularity baseline is constant and therefore cannot
compete. Measured on the 337-site pool, 29 kinases with at least 5 substrates
each:

| Network | Median AUC | Mean AUC | Above 0.5 | Median substrate rank |
|---|---|---|---|---|
| Generic | 0.453 | 0.480 | 41% | 64.2% of pool |
| Liver FC | 0.567 | 0.576 | 76% | 42.1% of pool |

Liver FC is above chance (Wilcoxon p = 0.011) and Generic is not (p = 0.80).
Paired across the same 29 kinases, Liver FC beats Generic on 23 of 29, median
AUC difference +0.063, Wilcoxon p = 0.0002. The per-kinase spread is large and
not degenerate: RAF1 0.951, PRKD1 0.875, PAK1 0.802, PRKAA2 0.795, PRKCD 0.775
at the top, against CDK2 0.305, SGK1 0.316, CDK1 0.360 at the bottom. Full table
in `out/screen/reference_kinase_centric_liver_fc.csv`.

Two observations, neither yet a claim. First, several of the high-AUC kinases
(PRKD1, PRKCD, PAK1, PRKG1, RPS6KA1) are among the 12 kinases that KSEA finds
significantly regulated and that never reach top-1, top-5 or top-10 in the
site-centric leave-one-out results. The kinase-centric direction may therefore
be recovering signal that hub bias hides in the site-centric direction. Second,
AUC trends downward with substrate count (Spearman -0.295 on liver FC) but not
significantly (p = 0.12), so the mirror-image-of-hub-bias reading is suggestive
only and is not established on 29 points.

### Runtime

Measured on liver FC, spectral, this machine. The leave-one-out cost is a
two-point fit at 40 and 120 trials, because dividing a single small probe by its
trial count amortizes the fixed setup over too few trials and overestimates a
larger run.

| Component | Cost |
|---|---|
| one-time setup (graph load, embedding fit, training matrix) | 16.3 s |
| marginal cost per trial | 0.551 s |
| one LOO screen, 1,401 trials | 13 min |
| criteria 1, 2, 3, 5 (two networks plus the null) | 41 min |
| criterion 4, `--mode eta` | 0.3 min |
| criterion 6, `--mode infer` | 46 min |

A full screened configuration is therefore about 42 min for criteria 1 to 5 and
another 46 min for criterion 6, against roughly 4 h for the equivalent full
runs. Criterion 6 should be a second stage, run only on configurations that have
already cleared the first five.

**Why criterion 6 stays expensive.** The predict-all pass costs 46 min for 612
sites against 47 min for all 3,228, because its cost is set by the number of
known true edges on the target sites, and the kinase-centric site set is
substrate sites by construction. 662 of the 736 masked own-edge fits land on the
612-site subsample. Subsampling sites does not help here.

**Why criterion 4 does not need that pass.** A masked model is only required for
a pair that was a positive label in training. On the 300-site eta set those are
47 of 124,500 pairs, 0.04%. Measured: eta-squared and the median per-kinase rank
SD are identical to six decimal places whether the true pairs are included or
dropped. `--mode eta` therefore scores criterion 4 from the global model alone
and reproduces the full run exactly (eta-squared 0.999784, median SD 1.0186,
both matching; 124,472 of 124,500 ranks identical) in 18 s rather than 46 min.

### A defect found in the harness, and one it exposes in earlier work

The first version of the predict-all screen passed `positive_edges`
unrestricted, following `thesis/analysis/spectral_fixed_runs.py`. That is wrong.
`src_prediction/runners/run_inference_all.py` restricts `positive_edges` to the
FC-valid site set before passing it (line 145), so the global model trains on
736 positives rather than all 14,596. The screen was therefore not reproducing
the full run: only 65,592 of 253,980 ranks matched, and the median per-kinase
rank SD came out 0.29 against the full run's 1.02 on the same sites. Fixed by
restricting to the same 3,228 FC-valid sites, which `--mode eta` then confirmed
reproduces the original to six decimal places.

**This implicates the spectral null-space validation runs of 2026-10-27.**
`spectral_fixed_runs.run_infer` passes the unrestricted 14,596 positives, so the
two predict-all runs behind finding 35 differ from the originals in TWO ways,
`drop_null_space=True` and a different training positive set, not the one flag
the comparison claimed. Finding 35 reported the median per-kinase rank SD
falling from 1.18 to 0.24 under the fix. The unrestricted positive set alone
moves the same statistic from 1.02 to 0.29 on the eta sites with no embedding
change at all, so most or all of that reported drop is likely the confound
rather than the fix. The leave-one-out half of that validation is unaffected,
because `run_leave_one_out` was passed the frozen trials in both runs. Finding
35's eta-squared and rank-SD numbers need rerunning before they are cited.
Findings 33, 34, 36 and 37 do not depend on the predict-all pass.

**Decision.** The harness stands as the screening tool for this branch. The
reference scorecard is the bar: a configuration is worth a full run only if it
moves criterion 4, which is the criterion the current model fails worst and the
one that the two repaired defects both made worse. The kinase-centric metric is
promoted from a diagnostic to a reported metric on every future screen, because
it is the only direction in which the current model is above chance and the only
one the popularity baseline cannot win. Nothing beyond step 0 was run, and no
configuration other than the current model has been screened. Finding 35 is
flagged as needing a rerun; that rerun is not part of step 0 and has not been
started.

---

## 2026-10-27 | Why the generic and liver graphs report different protein counts

**Change.** Added `thesis/analysis/graph_protein_audit.py`, a read-only audit of
the protein and site populations of both graphs, and of each node table against
its own edge list. Output in `thesis/analysis/out/graph_protein_audit.txt`. No
project code, data or results were modified.

**Why.** Dr. Ayati asked why the two graphs hold different numbers of proteins
when they should be roughly equal.

### Result

The declared counts are already nearly equal, and that is the problem.

| | generic | liver | difference |
|---|---|---|---|
| protein nodes | 3,122 | 3,195 | +73 |
| site nodes | 10,196 | 13,410 | +3,214 |
| kinases | 420 | 420 | 0 |

The generic graph is a strict subset of the liver graph. No generic node is
dropped, which is expected, because the liver builder starts from the generic
node table and appends to it.

The liver edge list refers to **1,133 protein nodes that the liver node table
does not declare**. Every one of them appears as the source of a `has_site`
edge. The generic graph has no such omission, and neither graph has a site
without a parent edge. The true liver protein population is therefore 4,328,
roughly 1,200 more than generic rather than roughly equal to it. The apparent
near-equality of the declared counts is an artifact of the incomplete node
table.

### Cause

`src/graph/liver_network.py` draws the two node kinds from two different
sheets. Protein nodes come from the ProteinExpression sheet alone (line 135).
Site nodes and their `has_site` edges come from the Phosphorylation sheet (line
167), using that sheet's own gene column as the parent. A gene detected only in
phospho data therefore receives sites and a `has_site` edge but never a protein
node.

The asymmetry is large because the two sheets are very different sizes:

| sheet | rows | genes | genes passing `min_identified=6` |
|---|---|---|---|
| ProteinExpression | 444 | 439 | 95 |
| Phosphorylation | 6,571 | 2,310 | 2,226 |

Of the 95 surviving ProteinExpression genes, 22 were already generic protein
nodes, which leaves exactly the 73 observed additions. Of the 2,226 surviving
Phosphorylation genes, 1,313 are absent from the liver node table. 1,132 of
those emit at least one `has_site` edge. The remaining 181 produce no site at
all, because their modification strings do not parse to a single site.

### Consequence, which is structural and not only cosmetic

Lines 595 to 621 derive `protein_ids` from the node table and pass it as
`allowed_protein_ids` and `existing_protein_ids` to the MSigDB and PPI edge
builders. The 1,133 omitted proteins are therefore excluded from all pathway
and interaction wiring. Measured in the liver edge list:

| | median degree | mean | max |
|---|---|---|---|
| omitted proteins (n = 1,133) | 1 | 1.6 | 21 |
| declared proteins (n = 3,195) | 631 | 670.3 | 2,663 |

The only relation that touches them is `has_site`, 1,859 edges in total. So
**1,859 of 13,410 liver sites (13.9%) hang off a degree-1 leaf parent** with no
pathway or interaction context, instead of being wired into the graph through
their protein.

This is visible in the connectivity. With base relations only the liver
embedding graph has 998 connected components against generic's 34, and the
largest holds 15,099 of 17,731 nodes. Adding the FC correlation edges pulls it
down to 122 components, which reproduces the figure already recorded in
`CATCH_UP.md`. The correlation edges are doing the work of holding the graph
together that the missing protein wiring should be doing.

### A second, smaller defect found in passing

One of the 1,133 is the literal node `PROTEIN:nan`, carrying 21 sites named
`SITE:nan-<residue><position>`, which between them hold about 26,900
correlation edges. It comes from 25 phospho rows whose Gene Symbol is missing.
The builder guards with `if not gene`, but the gene has already been through
`str(...)`, so a missing value arrives as the string `"nan"`, which is truthy
and passes the guard. Four of the 21 ids are each fed by two different rows, so
measurements from unrelated proteins are averaged together under one meaningless
identity.

Checked and found sound: duplicate site ids are handled correctly. Across the
filtered phospho sheet 874 of 3,637 distinct site ids (24%) are fed by more than
one row, which is the expected result of a site being measured in several
peptides, and `_prepare_site_fold_change_matrix` collapses them with
`groupby(level=0).mean()` at line 236.

### Effect on existing results

None of the reported numbers are wrong because of this. The node table is read
in only two places in the prediction layer, `evaluation_set.py` lines 20 and 34,
for liver site nodes and for generic kinase nodes. Both populations are
complete, 13,410 sites with no omission and 420 kinases in both graphs. The
embedding graph is built from the edge list by `build_graph_from_edges`, which
creates nodes implicitly, so the 1,133 proteins do carry embeddings and do
participate in every run. What is wrong is the graph structure they participate
with, and the protein count the node table reports.

### A number the planned rebuild will need

The new direction includes restricting candidate kinases to those present in
protein expression. On the current data that filter is not usable:

| candidate kinases | count |
|---|---|
| in the graph | 420 |
| in ProteinExpression, unfiltered | 20 |
| in ProteinExpression, passing `min_identified=6` | 2 |
| phospho-detected, passing `min_identified=6` | 106 |

The 20 are CAMK2A, CHEK2, ENPP3, ERBB2, GSK3A, LIMK2, MAP3K7, MAPK8, MASTL,
MYO3A, NEK6, PIK3C2A, PIK3CB, PLK1, RIPK2, SGK3, SMG1, TAOK2, TTK and ULK3.
Restricting to protein expression as it stands would cut the candidate set from
420 to 20, or to 2 under the current identification filter. This is consistent
with the note in `CLAUDE.md` that protein co-expression edges are disabled
because only 3 rows are usable. Either the filter has to mean phospho-detected,
which gives 106 of 420, or it depends on the larger protein expression table
that is not yet available.

**Decision.** Nothing fixed, because the fix is in `src/graph/liver_network.py`
and project code is not to be modified. Two changes are queued for the rebuild
that Dr. Ayati has asked for: register every `has_site` parent as a protein node
before `protein_ids` is handed to the MSigDB and PPI builders, and reject a
missing gene symbol rather than letting it through as the string `"nan"`. Both
change the graph, so both invalidate every result built on the current one, which
is acceptable only because the rebuild is already planned. The audit script is
read-only and can be rerun on the rebuilt graph as a regression check.

---

## 2026-10-29 | Pending direction from the advisor meeting (not yet actionable)

Recorded so that a session on another machine can pick it up. This is a
provisional transcription of a verbal summary and the details are still to
arrive by email. Do not treat any item as settled until that email is read.

**New data first.** The graph is to be rebuilt and reprocessed once further
information is added to the dataset. That information is not available yet, so
the rebuild cannot start.

**Goal: one kinase or site to hand to the lab.** Pick a single protein or
kinase that satisfies three conditions at once:

1. it comes out of KSEA run on PhosphoSitePlus data,
2. it survives restricting candidates to kinases present in the protein
   expression data,
3. it shows a rank shift, measured over all sites rather than over the
   multi-kinase subset only.

Whatever is selected then goes forward to gene expression, compared on activity
rate, expression rate and rank switch.

**Method changes.** Three methods are to be run on the rebuilt graph. Leave-one
-out is no longer required, but the training data must still be used for
ranking. RoKAI is to be used to visualise and analyse KSEA on the liver data.

**Blocker already measured.** Condition 2 is not satisfiable against the
current protein expression sheet. Of the 420 candidate kinases, 20 appear in
ProteinExpression at all and 2 survive `min_identified=6`, against 106 that are
phospho-detected. See the audit entry above. Either the condition means
phospho-detected, or it depends on the larger expression table that is not yet
available. Worth confirming from the email before any run is designed.

**Interaction with the queued graph fixes.** The two defects in the entry above
are in `src/graph/liver_network.py` and are queued for this rebuild, which is
the only reason they can be fixed at all: both change the graph and so
invalidate every result built on the current one. Rerun
`thesis/analysis/graph_protein_audit.py` on the rebuilt graph as a regression
check. It should report zero `has_site` parents missing from the node table and
no `PROTEIN:nan`.

**Status of the screening harness.** Step 0 is complete and unaffected by any of
the above. It screens configurations against the current graph. If the graph is
rebuilt, the reference scorecard has to be recomputed before it can be used as a
bar, because every number in it is measured on the current graph.

---

## 2026-11-02 | Network rebuild per the advisor meeting, and the DEPOD correction

**Change.** Three things. Corrected and merged the DEPOD phosphatase file.
Added `src/graph/rebuild_network.py`, which rebuilds the healthy and
liver-cancer networks on one shared node set. Added
`src_prediction/runners/run_rank_shift.py` for Test 3, plus a `mask_own_edges`
flag on `run_inference_all`.

**Why.** Dr. Ayati's instructions of 2026-10-29. Rebuild both networks because
the generic one is missing roughly 3,300 nodes relative to the liver one, use
original data from DEPOD, PhosphoSitePlus, SigDB and STRING filtered above 700,
and validate candidate kinases with three tests of which Test 3 is the rank
shift between the two graphs, with no cross validation.

### The DEPOD file

Salvador corrected one row in a copy of `PPase_protSubtrates_201903.xls`,
swapping the phosphatase and substrate entry names on row 913 from ERBB2 to
PTPN11 and PTPN11 to ERBB2. The correction is right and the file itself proves
it: row 883 already carries `Q06124 PTPN11 -> P04626 ERBB2`, and the
dephosphosite on row 913 is Tyr-1023, which cannot be a PTPN11 residue because
PTPN11 is 593 amino acids long. ERBB2 is 1,255. The accession columns were left
pointing the other way, so they were aligned as well. The builder reads entry
names only, so that part changes no edges.

The newPairs file was then appended, giving 1,000 rows. Two findings about it.
It contains the same reversed ERBB2 row, so appending it unmodified would have
reinstated the error, and the same correction was applied. And at the
(phosphatase, substrate, site) level all 62 of its rows were already present in
the 938-row sheet, so it contributes no new pairs at all. The builder diff
confirms this: 500 edges before and 500 after, with exactly four changes.

    REMOVED  PROTEIN:ERBB2  -> SITE:PTPN11-Y1023  dephosphorylates
             PROTEIN:PTPN11 -> SITE:PTPN11-Y1023  has_site
    ADDED    PROTEIN:ERBB2  -> SITE:ERBB2-Y1023   has_site
             PROTEIN:PTPN11 -> SITE:ERBB2-Y1023   dephosphorylates

PhosphoSitePlus already held `ERBB2 phosphorylates SITE:ERBB2-Y1023`, so the
rebuilt graph now states that ERBB2 autophosphorylates Tyr-1023 and PTPN11
removes that phosphate, which is the documented biology. The site existed
already, which is why the generic graph lost exactly one node and one edge
rather than staying level.

### STRING provenance, previously recorded as unresolved

`data/raw/high_confidence_score.csv` is STRING. Identifiers are `9606.ENSP...`,
which is STRING's own format for human Ensembl proteins, and `confidence_score`
runs 701 to 999 across all 472,000 rows with nothing at or below 700. It is
human only and already filtered above 700, which is exactly the filter
Dr. Ayati asked for. The note in `CLAUDE.md` saying the provenance was unknown
and that the file must not be cited as STRING is wrong and should be removed.
That edit is deferred because `CLAUDE.md` on disk is currently an older version
restored by OneDrive, so an edit would not survive.

### The rebuilt networks

Node set, shared by both graphs and identical in both: every phosphosite
identified in the liver data with multi-site peptides expanded, every
PhosphoSitePlus substrate site, the protein each site resides on, all 435 human
kinases named in PhosphoSitePlus and all 114 phosphatases named in DEPOD.
Edges, also shared: PPI, pathway from MSigDB and PTMsigDB, PTMcode2
coevolution, site to its protein, kinase-target and phosphatase-target. The
only difference between the graphs is the co-phosphorylation set, computed
across the 18 healthy samples for one and the 18 tumour samples for the other,
both thresholded at the 80th percentile.

Keeping the PhosphoSitePlus sites was a decision, not a reading of her note.
Taken literally her parenthetical restricts the nodes to liver-detected sites,
which was measured to leave 824 of 14,596 known kinase-site labels, 5.6%, with
only 11.4% of liver sites carrying any known kinase. Since her stated problem
was that the generic graph is MISSING nodes, the gap was closed by adding to the
healthy graph rather than by cutting the liver one, which keeps all 14,596
labels. This should be confirmed with her.

Result: **19,364 nodes** (14,817 sites, 4,547 proteins of which 435 kinases and
114 phosphatases) and 5,168,601 edge rows, giving a healthy graph of 3,335,519
edges and a cancer graph of 3,493,948, sharing 1,660,866.

All three defects from the 2026-10-27 audit are fixed, verified:

| check | old liver graph | rebuilt |
|---|---|---|
| has_site parents missing from the node table | 1,133 | 0 |
| proteins at degree 1 or less | 1,133 (median degree 1) | 45 of 4,547 (median 627) |
| `PROTEIN:nan` and its sites | 1 protein, 21 sites | 0 |
| connected components, embedding graph | 122 FC, 998 base-only | 29 healthy, 31 cancer |
| largest component | 17,463 of 17,731 | 19,279 of 19,358 (99.6%) |
| known kinase-site labels | 14,596 | 14,596 |

Wiring the previously undeclared proteins into pathway and interaction edges is
what collapsed the fragmentation. PPI edges rose from 36,645 to 49,545 and
protein pathway edges from 1,020,921 to 1,532,040.

**This has a bearing on the spectral null-space defect.** That defect is that
the embedding discards one null-space eigenvector where it should discard one
per connected component, so with 122 components 16 of 32 dimensions were the
connection count rescaled. The rebuilt graph has 29 to 31 components rather than
122, so the defect is much smaller but not gone. It still needs the proper fix
before Test 3 output is interpreted.

**The multi-site worry was unfounded.** Expanding multi-site peptides assigns
one peptide measurement to several sites, which forces those sites to correlate
perfectly for a measurement reason. Measured: 637 of 1,674,653 healthy edges and
711 of 1,833,082 cancer edges, 0.04% in both. Negligible.

### Test 3 and two bugs caught in the new code

`run_inference_all` gained `mask_own_edges`, default True so no existing
behaviour moves. Test 3 passes False, because she asked for no cross validation
and for the trained data itself to be ranked: one global model per graph scores
every pair, including the known edges it trained on. That is deliberate, since
the quantity of interest is the shift between graphs rather than held-out
accuracy. The embedding is still fit with `phosphorylates` stripped, which is a
separate matter and the long-standing convention.

Two defects were found in the new code before it ran. The Holm correction was
written as a reverse cumulative minimum, which is Benjamini-Hochberg, and
multiplied the largest p-value by m. It now matches
`thesis/analysis/stat_tests.holm` on random families. That shared helper is
correct, so no earlier result is affected. Second, the `informative` filter from
the earlier KS round was being used to gate significance, and a synthetic case
showed a kinase with a genuine five-rank shift at p = 7e-23 being discarded
because its rank was near-constant across sites. A uniform shift is a real shift
and is what Test 3 asks for, so significance is now the Holm-adjusted p-value
alone and `site_specific` became a descriptive column.

**Decision.** The rebuilt graph replaces the four-network design: there are now
two graphs differing only in co-phosphorylation, so the 12% generic site
coverage that undermined Results 1 and 2 cannot recur. Runs will be smoke-sized
first, 150 sites rather than 6,909 trials, per Salvador. Open: Test 1 needs
RoKAI, and R 4.6.2 is installed per-user but the sandbox refuses to run the
install script because it fetches from GitHub. Test 2 is not satisfiable as
written, since 20 of 420 candidate kinases appear in the protein expression
sheet and 2 survive the identification filter, against 106 that are
phospho-detected.

---

## 2026-11-03 | Corrections to match the instructions, and why Test 3 does not yet work

**Change.** Eight items. Parameterised the rebuild (node set, edge list, raw
data only, same-peptide co-phosphorylation), ran the seed control and traced
the result to a reproducibility defect in the spectral embedding, rewrote the
Test 1 preparation for RokaiXplorer, prepared both Test 2 filters, and
classified the OneDrive drift. Five separate commits.

### Item 5 first, because it changes how everything else is read

The seed control was run before interpreting anything. It scores the healthy
graph against ITSELF under two embedding seeds, so whatever it reports is not
biology.

| | healthy vs cancer | healthy vs itself, seeds 42 and 7 |
|---|---|---|
| kinases tested | 430 | 430 |
| significant after Holm | 428 | 423 |
| site-specific | 424 | 415 |
| gained relevance | 222 | 211 |
| largest negative delta | -304.0 (MAPK13) | -248.5 (PBK) |
| typical KS, p_holm | 1.000, 9.17e-87 | 1.000, 9.17e-87 |

One graph against itself gives 423 significant kinases; the real comparison
gives 428. The KS statistics and p-values are identical and the deltas are the
same size. TTK and MAP3K1 head the gained list in both. **The healthy versus
cancer result is indistinguishable from re-running one graph under a different
random seed.** Nothing from the earlier 150-site pass should be reported.

**Root cause, measured, and it is not seed noise in the ordinary sense.** The
normalized Laplacian of a graph with C connected components has a
C-dimensional null space, and every orthonormal basis of that space is an
equally valid answer. `SpectralEmbeddingStrategy` asks `eigsh` for
`dimensions + 1 = 33` vectors while the rebuilt healthy graph has C = 29, so
29 of the 33 are that degenerate space and the solver has no room to converge.
It returns a different arbitrary basis for every starting vector. Measured on
the rebuilt healthy graph, 19,358 nodes, per-dimension absolute correlation
between seeds 42 and 7:

| setting | median abs corr | dimensions above 0.9 |
|---|---|---|
| k = 33, discard 1 (the shipped default) | 0.0009 | 2 of 32 |
| k = C + 33, discard 1 | 1.0000 | 21 of 32 |
| k = C + 33, discard all C | 1.0000 | 32 of 32 |

So the repair needs both halves: give the solver a buffer beyond the null
space, and discard one null vector per component rather than exactly one. C is
taken from the graph rather than from an eigenvalue threshold, because `eigsh`
does not resolve those eigenvalues below about 1e-6 even with the buffer: a
threshold of 1e-6 counts 13 or 14 of them, not 29.

Added as `SpectralEmbeddingStrategy.drop_null_space`, default False. The
default path keeps k at exactly `dimensions + 1`, because k itself changes the
answer and every earlier result has to keep reproducing. Verified through the
class: default 0.0009 and 2 of 32, repaired 1.0000 and 32 of 32.

This is the same defect recorded in `EMBEDDING_DEFECT.md`, but the earlier
account had it as a null-space leak that put the connection count into 16 of
32 dimensions. The sharper statement is that the embedding was not a function
of the graph at all: it was a function of the graph and the random seed.

**Consequence for the rest of item 5.** The three-variant matrix was not run.
Running concat, spectral and seed-averaged node2vec, each against its own seed
control and against a degree-preserving null, is roughly 11 to 15 scoring
passes at 15 to 20 minutes each. Doing that on an embedding that is provably
not reproducible would measure nothing, and the repair changes what each
variant means, so the matrix waits on a decision rather than being run twice.

### Item 6, Test 1: RokaiXplorer, and a figure that was wrong

The advisor named RokaiXplorer, not the RoKAI library. Its README, `tutorial.md`
and `install_dependencies.R` were read. It is a Shiny app that takes per-sample
INTENSITIES plus a case/control metadata file and performs the differential
analysis itself, so the earlier preparation, which emitted log2 fold changes,
was the wrong shape and has been rewritten.

Formats, from `tutorial.md`: phospho takes `Protein`, `Position` and one column
per sample; protein expression takes `Protein` and one column per sample; the
metadata file puts the group-specifier name in the first column and carries
`Group` with Case/Control in the first row.

**The 48.4% site coverage reported on 2026-11-02 was wrong.** Both liver sheets
already carry UniProt accessions, `Protein Accession` in the Phosphorylation
sheet and `Accession` in ProteinExpression, and 100% of them match the UniProt
accession pattern. The low figure came from mapping gene symbols through
PhosphoSitePlus when the accessions were in the file the whole time. Actual:
5,157 distinct sites from 6,571 rows, none rejected for a missing accession and
3 for an unparseable site, plus 444 proteins with none rejected.

**The phospho and protein samples cannot be paired.** Phosphorylation labels its
fractions F1 to F48, ProteinExpression labels its own F26 to F61. Twelve labels
coincide, which is numbering rather than correspondence: nothing in the file
links phospho sample i to protein sample i. RokaiXplorer's combined mode needs
that pairing, so each input gets its own metadata file and the well-defined run
for now is `phospho.csv` with `phospho_metadata.csv` alone. This needs an answer
from whoever produced the dataset.

Nothing was installed or run. The sandbox declines to execute `Rscript` against
a script that installs from the network, which is a fair thing to gate, so
`scripts/rokai/README.md` carries the exact commands instead.

### Item 7, Test 2: both filters prepared, neither applied

Against all 435 human kinases in PhosphoSitePlus:

| filter | kinases kept |
|---|---|
| in ProteinExpression, unfiltered | 21 of 435 (4.8%) |
| in ProteinExpression, min_identified = 6 | 2 of 435 (0.5%), SMG1 and TTK |
| phospho-detected, min_identified = 6 | 108 of 435 (24.8%) |

Her filter as written leaves too few kinases for a ranking to carry
information. The sheet is 444 proteins and only 96 rows pass the identification
filter, which is also why protein co-expression edges were disabled in this
project long ago. The phospho-detected filter keeps a usable set while still
excluding kinases with no evidence of being present in liver tissue. Both lists
are written, neither is applied.

### Item 8: the drift is real content, not line endings

Every drifted tracked file was compared against HEAD with line endings
normalised. **No file differs only in line endings.** The pattern is almost
entirely deletion:

| file | diff |
|---|---|
| `.gitignore` | 0 added, 15 removed |
| `CLAUDE.md` | 6 added, 43 removed |
| `README.md` | 0 added, 24 removed |
| `current_state_of_project.txt` | 0 added, 21 removed |
| `progress_notes.txt` | 0 added, 19 removed |
| `PROJECT_PIPELINE_EXPLANATION.txt` | 0 added, 19 removed |
| `src_prediction/run_liver_multi_kinase.py` | 0 added, 92 removed |
| `src_prediction/analysis/build_ks_volcano.py` | 1 added, 7 removed |
| 5 files including `check_ttk_*.py` | deleted outright |
| 6 `ks_volcano_*.png` | binary, different renders |

The working tree is an older snapshot restored by OneDrive from
DESKTOP-S4OETBB, which is consistent with the `-DESKTOP-S4OETBB` conflict
copies sitting beside those same files. HEAD is the newer and correct state.
Nothing has been committed or discarded. Restoring from HEAD would fix it, and
that is the user's call.

This is also why the `CLAUDE.md` correction about the PPI file is still not
made: the copy on disk is the reverted one, so an edit would not survive.

### Items 1 to 4: both node-set versions built

Commands, from the project root:

```
.venv312/Scripts/python -m src.graph.rebuild_network --node-set union  --out-prefix rebuild_union
.venv312/Scripts/python -m src.graph.rebuild_network --node-set strict --out-prefix rebuild_strict
```

**Item 1, the two node sets.** Union keeps every node the project already
reasons about: liver phosphosites and their parent proteins, all kinases, all
phosphatases, plus the PhosphoSitePlus substrate sites and proteins and the
base graph's own nodes. Strict is her parenthetical read literally: liver
phosphosites, multi-site peptides expanded, their parent proteins, all kinases,
all phosphatases, and nothing else.

| | union | strict |
|---|---|---|
| nodes | 19,364 | 7,859 |
| sites | 14,817 | 5,126 |
| proteins | 4,547 | 2,733 |
| of which kinases | 435 | 435 |
| of which phosphatases | 114 | 114 |
| other proteins | 3,998 | 2,184 |
| edges written | 4,903,826 | 4,277,362 |
| edges dropped, endpoint not declared | 0 | 23,665 |
| undeclared endpoints remaining | 0 | 0 |
| isolated nodes | 1 | 7 |

Edges by relation:

| relation | union | strict |
|---|---|---|
| site_corr_ctrl_pos | 1,421,408 | 1,421,408 |
| site_corr_cancer_pos | 1,329,541 | 1,329,541 |
| protein_same_pathway | 1,298,260 | 746,072 |
| site_corr_cancer_neg | 503,225 | 503,225 |
| site_corr_ctrl_neg | 252,943 | 252,943 |
| ppi_high_confidence | 49,545 | 15,614 |
| site_same_pathway | 19,162 | 2,482 |
| has_site | 14,817 | 5,126 |
| phosphorylates | 14,596 | **923** |
| dephosphorylates | 329 | 28 |

The co-phosphorylation counts are identical across the two versions, as they
must be: those edges live entirely among the liver sites, which both node sets
contain in full. Everything else shrinks under strict.

Labels and components:

| | union | strict |
|---|---|---|
| kinase-site labels kept | 14,596 on 10,146 sites | 923 on 503 sites |
| kinases with >= 5 labels | 275 | 40 |
| components, shared relations only | 67 (largest 99.0%) | 90 (largest 96.5%) |
| components, healthy graph | 8 (largest 99.9%) | 16 (largest 99.7%) |
| components, cancer graph | 10 (largest 99.9%) | 18 (largest 99.6%) |

Those component counts are over the full declared node set. The number that
matters for the embedding is different, because the embedding graph strips
every `phosphorylates` edge and sees only nodes an edge touches:

| embedding graph | nodes | components healthy | components cancer |
|---|---|---|---|
| union | 19,358 | **29** | **31** |
| strict | 7,852 | **9** | **11** |

So the 29 reported in the seed-control entry above is the union figure and it
reproduces on this build. Strict has fewer components, which makes the spectral
defect milder there, not absent: with `k = 33` and nine null dimensions, eight
of them still land inside the kept coordinates.

**Strict costs 94% of the supervision.** 923 kinase-site labels against 14,596,
and 40 kinases with at least five labels against 275. A ranking over 435
candidate kinases trained on 923 labels is not the same experiment. Union stays
the default, as instructed, and this is the number the choice turns on.

**Item 2, PTMcode2 held out.** Her edge list is PPI, pathway, site-to-protein,
kinase-target and phosphatase-target. PTMcode2 contributes `site_coevolution`,
which is none of those, so `--include-ptmcode2` defaults to off. The edges are
still computed every run so both counts can be reported, and they are additive:
`site_coevolution` is a relation no other builder emits and it is already
restricted to declared sites.

| | without, as built | with `--include-ptmcode2` |
|---|---|---|
| union | 4,903,826 | 4,934,203 (+30,377) |
| strict | 4,277,362 | 4,278,402 (+1,040) |

**Item 3, raw data only.** The audit hook records every path opened. Both builds
report the same seven, all under `data/raw`: `Kinase_Substrate_Dataset.tsv`,
`MsigDB.txt`, `PPase_protSubtrates_201903.xls`,
`PTMcode2_associations_between_proteins.txt.gz`, `PTMsigDB.txt`,
`gene_protein.csv`, `high_confidence_score.csv`, plus the liver workbook. No
file under `data/processed` was read in either run, and `read_audit_clean` is
true in both meta files. The three stale caches that do exist on disk
(`Kinase_Substrate_Dataset_human.tsv`, `ppi_min0.csv.gz`,
`ptmcode2_filtered_66eef5e0ed.tsv.gz`) were therefore not consulted.

**Item 4, same-peptide co-phosphorylation.** 618 edges removed, identical in
both node-set versions:

| | edges before | removed | share |
|---|---|---|---|
| healthy | 1,674,653 | 302 | 0.018% |
| cancer | 1,833,082 | 316 | 0.017% |

All 618 came out of the positive relations and none out of the negative ones,
which is the expected signature: two sites measured on one peptide carry the
same numbers and correlate at exactly 1.0. The effect is small because the
liver data has few multi-site peptides relative to the number of site pairs,
but it was a real source of edges that encoded nothing but shared provenance.

### One figure from the 18:37 build is retracted

Every relation in the new union build reproduces the earlier 2026-11-02 build
exactly, except one. `protein_same_pathway` was reported as 1,532,040 and is now
1,298,260, a difference of 233,780 edges, and the new build's edges are a strict
subset of the old. The node sets of the two builds are identical, member for
member, 19,364 nodes either way. Checked:

- rerunning the MsigDB pass on the current raw file and the current node set
  gives 1,298,260 twice, so the current build is deterministic,
- no clique limit reproduces the old number: 111 gives 1,454,281 and 119 gives
  1,590,591, and 1,532,040 falls between 115 (1,528,293) and 116 (1,545,484),
  so no integer limit lands on it,
- skipping on raw token count instead of kept-protein count gives 420,272, and
  skipping nothing gives 4,558,788, so neither is the old rule,
- `MsigDB.txt` has not been modified since February and `src/builders/msigdb.py`
  and `src/core/config.py` are both clean against HEAD.

**The cause is unidentified.** `__pycache__` holds OneDrive conflict copies of
both `config` and `msigdb` bytecode, so a stale `.pyc` served at 18:37 is a
candidate, but that is a guess and not a finding. What follows from it is not a
guess: the 18:37 build output cannot be reproduced and should not be used.
`outputs/rebuild_edges.csv.gz` and `outputs/rebuild_nodes.csv.gz` are the files
the 150-site Test 3 smoke run and the seed control both read, so both of those
runs have to be repeated against `rebuild_union_edges.csv.gz` before any of
their numbers are quoted anywhere. Their conclusion is unaffected, because both
arms of the seed control came from that same file and the comparison was against
itself.

### Item 2: gene_protein.csv is truncated, and it costs 5.4% of the PPI edges

The file has exactly 1,048,575 rows, which is 2^20 - 1, the row limit of an
Excel worksheet. It is truncated, and the truncation is visible in the data
rather than inferred from the row count alone.

**Who reads it.** `GENE_PROTEIN_MAP` in `src/core/config.py` points at it, and
two builders consume it:

| builder | use | affected |
|---|---|---|
| `src/builders/ppi.py` | maps STRING `9606.ENSP...` ids to gene symbols, both endpoints of every PPI row | **yes, materially** |
| `src/builders/ptmcode2.py` | same map, applied to PTMcode2's `Protein1`/`Protein2` | no |

PTMcode2 is unaffected because its protein columns already carry gene symbols
and the builder falls back to the raw value when the map misses
(`src/builders/ptmcode2.py:152`). It is also off by default now. Three entry
points reach those builders: `src/graph/rebuild_network.py`,
`src/graph/liver_network.py` and `src/runners/main.py`.

**The truncation signature.** The file is a pair table, `protein1, protein2,
gene1, gene2`, with one row per gene alias, so a protein appears on many rows.
`protein1` holds 5,408 distinct ids and `protein2` holds 13,910. In a complete
table those columns would cover the same proteome. The last row's `protein1` is
`9606.ENSP00000315130`, and the cut is right there:

| | count |
|---|---|
| distinct ENSP ids the builder can map | 14,310 |
| distinct ENSP ids in the PPI file | 16,185 |
| of those, unmapped | 1,875 |
| unmapped with an ENSP number above 315130 | **1,867 (99.6%)** |
| unmapped below it | 8 |

So the unmapped ids are not obscure proteins, they are the ids the file never
reached.

**What it costs.**

| | rows | share |
|---|---|---|
| PPI rows in `high_confidence_score.csv` | 472,000 | |
| both endpoints mappable today | 446,382 | 94.57% |
| dropped, no mapping | **25,618** | **5.43%** |
| of those, one endpoint unmapped | 5,794 | |
| of those, both unmapped | 1,166 | |

That 25,618 is the `rows_dropped_no_mapping` figure in every build log. It is a
mapping artifact, not a property of the PPI data.

**Where to get the real file.** STRING's own id-to-name table, one row per
protein, so it cannot be truncated by a spreadsheet. Current release is 12.5:

<https://stringdb-downloads.org/download/protein.info.v12.5/9606.protein.info.v12.5.txt.gz>

reachable from <https://string-db.org/cgi/download> with Homo sapiens selected.
Downloaded and inspected: 1.9 MB, 19,699 proteins, tab separated, columns
`#string_protein_id`, `preferred_name`, `protein_size`, `annotation`. Its first
row is `9606.ENSP00000000233 ARF5`, the same mapping as the first row of
`gene_protein.csv`, so it is the same source in untruncated form. The alias
table is beside it at
<https://stringdb-downloads.org/download/protein.aliases.v12.5/9606.protein.aliases.v12.5.txt.gz>.

Measured against our PPI file:

| | now | with protein.info v12.5 |
|---|---|---|
| ENSP ids resolved | 14,310 of 16,185 | **16,185 of 16,185** |
| PPI rows usable | 446,382 (94.57%) | **472,000 (100%)** |

**One caveat before swapping it in.** Of the 14,310 ids both files map, 261
disagree on the symbol, and the disagreement runs in both directions:
`gene_protein.csv` has the newer HGNC symbol in some cases (BBLN where STRING
says C9orf16) and the older alias in others (PRP4K where STRING says PRPF4B).
Three candidate kinases are involved: PRP4K/PRPF4B, CSNK2B/CSNK2B-2 and
CILK1/ICK. Node ids are `PROTEIN:GENENAME`, so a symbol change silently moves a
node. In 34 of the 261 the current symbol is a declared node and the STRING one
is not, and in 7 it is the other way round. Replacing the file should therefore
be followed by a symbol normalisation pass, not done on its own.

The file was not modified. The inspected copy is at
`C:\Users\chavy\AppData\Local\Temp\claude\c--Users-chavy-OneDrive-python-Kinase-Substrate-HGN\982c14ed-38ee-4e8f-8c51-559d76a04643\stringdb\9606.protein.info.v12.5.txt.gz`.

### Item 3: DEPOD multi-site rows are expanded, matching the liver peptides

`--expand-ppase-multisite`, default on. A DEPOD row naming several
dephosphosites now becomes one `dephosphorylates` edge per site, which is how
the liver multi-site peptides have always been treated. `--no-expand-ppase-multisite`
restores the old behaviour of dropping the row.

DEPOD writes these cells plainly, `Ser-339, Ser-340`, so the parse is
unambiguous. 189 cells carry more than one site: 113 with two, 40 with three,
16 with four, one with five, 11 with ten, three with eleven, three with
fifteen and two with twenty.

| | before | after |
|---|---|---|
| rows kept | 358 | 547 |
| rows expanded | 0 | 189 |
| site observations emitted | 358 | 1,000 |
| `dephosphorylates` edges | 329 | **946** |
| `has_site` edges | 171 | 418 |
| distinct dephosphosites | 171 | 418 |
| distinct substrate proteins | 148 | 200 |
| **phosphatases with at least one edge** | **64** | **81** |

81 of the 114 phosphatases DEPOD names now carry an edge, against 64 before.
The phosphatase side of the graph was the thinnest part of it, 329 edges
against 14,596 kinase-site labels, so recovering 617 edges and 17 phosphatases
is a larger proportional gain than the raw numbers suggest.

**The old 202 bucket was two things.** `rows_dropped_multi_site` counted 202,
but only 189 of those rows are multi-site. The old test returned False both for
"more than one site token" and for "no site token at all", so 13 rows with an
unparseable or non-text site cell were being reported as multi-site. Those 13
now appear under `rows_dropped_site_parse`, where they belong. No row changed
fate, only its label in the log.

**Rows with no dephosphosite: 440.** Count only, as asked. They are rows where
the phosphatase, substrate or dephosphosite cell is empty.

This is not in any built graph file yet. The union rebuild that confirmed the
pathway-edge reproducibility was started before this change, deliberately, so
that it stayed comparable to the earlier build. The graph needs one more union
rebuild to pick the expansion up, and the `dephosphorylates` count in
`rebuild_union_meta.json` will go from 329 to its restricted-to-declared-nodes
equivalent of 946 when it does.

### Item 4: Test 3 overnight, six runs, not started

`thesis/analysis/run_test3.ps1`. Two embeddings crossed with three modes, 150
sites, on the rebuilt union graph, every run with the spectral repair on.

| run | embedding | mode |
|---|---|---|
| 1 | concat, node2vec seeds 42/7/13 | healthy vs cancer |
| 2 | concat | seed control |
| 3 | concat | degree-preserving null |
| 4 | spectral only | healthy vs cancer |
| 5 | spectral only | seed control |
| 6 | spectral only | degree-preserving null |

Each run is two scoring passes, so twelve passes in all. The controls are run
per embedding because each embedding has its own noise floor; a threshold
derived from concat does not apply to a spectral run.

**Start it with**

```
powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'thesis\analysis\run_test3.ps1'"
```

It skips any run whose summary file already exists, so it can be restarted
after an interruption without repeating work, and `-Force` redoes everything.
A failing run is logged with its exit code and the others continue. Every step
is timestamped to `outputs_prediction/rank_shift/logs/run_test3_<stamp>.log`,
with each run's stdout and stderr in its own file beside it.

Both paths were exercised without running the real work: all six summaries
pre-created to confirm the skip path and the roll-up, then a deliberately
invalid nodes file to confirm a failure is captured with its exit code and the
remaining runs still start. The script parses clean under the PowerShell 5.1
parser.

**Three pieces of machinery were needed first.**

`SeedAveragedNode2VecStrategy` in `embedding_strategy.py`. Averaging node2vec
vectors across seeds naively would be wrong: the objective is invariant to
rotation, so each fit lands in its own arbitrary orthogonal basis and a plain
mean cancels structure rather than reinforcing it. Each run is rotated onto the
first seed's basis with an orthogonal Procrustes solution and only then
averaged. This reduces seed variance, it does not remove it: the rotation is
fitted on the nodes the runs share, so a node whose neighbourhood two runs
genuinely disagree about stays disagreed about. Its walk parameters are the
project defaults, walk_length 10 and num_walks 25, not new ones.

`_degree_preserving_null` in `run_rank_shift.py`. Rewires only the cancer-only
co-phosphorylation relations, each separately, with `nx.double_edge_swap`, and
passes every other relation through untouched. So the null differs from the
real cancer graph in which sites are co-phosphorylated with which and in
nothing else. Verified on a synthetic frame: degree sequences identical before
and after, edge counts per relation preserved, about 80% of edges relocated,
other relations byte-identical.

New flags: `--embedding {concat,spectral}`, `--node2vec-seeds`, `--null-model`,
`--tag`, and `--no-drop-null-space` for reproducing the broken runs
deliberately. The default nodes and edges paths now point at
`rebuild_union_*`, since the 18:37 files they used to point at are the
unreproducible ones.

**The decision rule.** A kinase counts as shifted only if its healthy-vs-cancer
shift beats its seed control AND its degree-preserving null, in the same
embedding. The script produces the three per-kinase tables per embedding; it
does not apply the rule, because the comparison across the three tables is the
next step and wants looking at rather than automating blind.

**Runtime estimate, flagged as an estimate.** A single-seed concat pass over
150 sites took 15 to 20 minutes in the 2026-11-02 runs. Seed averaging triples
the node2vec component, but the split between walk generation and the rest of a
pass was never measured, so a three-seed concat pass is 25 to 55 minutes
[TODO: exact per-pass time from the first run of the script]. A spectral-only
pass has no walk generation at all and should be well under that
[TODO: exact value]. Twelve passes therefore come to roughly 3.5 to 7 hours,
dominated by the three concat runs. The script prints real per-run timings and
a total, which supersede this estimate.

Not started, as instructed. One caveat for whoever starts it: the graph it
reads does not yet carry the DEPOD multi-site expansion from item 3. The script
header says so and names the rebuild command.

### Item 1: the drift is stashed, the caches are gone, and the build reproduces

**Backed up, not discarded.** `git stash push -m "onedrive-drift-backup-2026-11-03"`
took the 20 drifted tracked files and nothing untracked. The working tree then
matched HEAD exactly, and the five files OneDrive had deleted were back on
disk. Restored lengths against the drifted ones: `CLAUDE.md` 409 lines against
372, `README.md` 483 against 459, `.gitignore` 242 against 227,
`progress_notes.txt` 424 against 405, `run_liver_multi_kinase.py` 92 against 0.

**Deleted: 14 project `__pycache__` folders** under `src/`, `src_prediction/`
and `thesis/`. The 1,029 cache folders inside `.venv/` and `.venv312/` were
left alone; that is dependency bytecode, and clearing it only forces pandas and
numpy to recompile.

**Deleted: 49 `-DESKTOP-S4OETBB` conflict copies**, 15 source and document
files and 34 `.pyc` inside those cache folders. Every non-bytecode copy was
compared against HEAD with line endings normalised first, and **every one was
identical to HEAD**. So OneDrive had saved the good versions aside under the
conflict name and overwritten the working tree with the older laptop snapshot.
Nothing unique was lost. The single exception was
`.claude/settings.local-DESKTOP-S4OETBB.json`, which carried a shorter
permission allowlist than the live file; the live one was kept.

**The build reproduces.** A union rebuild after the cleanup, written to
`rebuild_union_verify_*`, against the pre-cleanup build:

| relation | pre-cleanup | post-cleanup |
|---|---|---|
| site_corr_ctrl_pos | 1,421,408 | 1,421,408 |
| site_corr_cancer_pos | 1,329,541 | 1,329,541 |
| **protein_same_pathway** | **1,298,260** | **1,298,260** |
| site_corr_cancer_neg | 503,225 | 503,225 |
| site_corr_ctrl_neg | 252,943 | 252,943 |
| ppi_high_confidence | 49,545 | 49,545 |
| site_same_pathway | 19,162 | 19,162 |
| has_site | 14,817 | 14,817 |
| phosphorylates | 14,596 | 14,596 |
| dephosphorylates | 329 | 329 |

Every count identical, 19,364 nodes either way, 0 undeclared endpoints, 14,596
labels on 10,146 sites, 275 kinases with at least five labels, and the read
audit clean again. So `protein_same_pathway = 1,298,260` is reproducible across
two runs and the stale bytecode was not what made it differ from 1,532,040.
That difference stays unexplained, and the 18:37 build stays retired.

---

## 2026-11-03, later | STRING file swap and symbol normalization

### Step 1: the file swap

`data/raw/gene_protein.csv` moved to `data/raw/archive/gene_protein.csv`, not
deleted. `data/raw` now holds `9606.protein.info.v12.5.txt.gz` (1.9 MB, 19,699
proteins) and `9606.protein.aliases.v12.5.txt.gz` (19 MB).

The aliases file was not in the instruction and is here for a reason:
`protein.info` has no accession column, and deciding whether two gene symbols
name the same protein needs one. The aliases file carries `UniProt_AC` for
19,399 of the 19,699 proteins, so symbols can be resolved by protein identity
instead of by string matching. Both files come from the same release and the
same download page.

`src/core/config.py` now points `GENE_PROTEIN_MAP` at `protein.info` and adds
`STRING_ALIASES_FILE`. Both the PPI and the PTMcode2 builder read the new
format through one shared reader, `read_string_protein_info`, and each takes an
optional `symbol_aliases` map. `data/raw` is gitignored, so the data files
themselves are not in any commit.

### Step 2: symbol normalization

The convention, as instructed: the gene symbol PhosphoSitePlus uses for that
protein, and where PSP has no entry, the symbol from the liver data's UniProt
accession. Resolution is by accession, never by matching symbol strings.

`src/core/gene_symbols.py`. Every accession of an ENSP is consulted rather than
the first one to hit, so an id whose accessions disagree surfaces as ambiguous
instead of resolving to whichever the file happened to list first.

| | count |
|---|---|
| STRING proteins | 19,699 |
| with at least one UniProt accession | 19,399 |
| PSP accessions available | 3,124 |
| liver accessions available | 2,685 |
| symbols confirmed unchanged by an accession lookup | 4,707 |
| **symbols renamed** | **53** (29 from PSP, 24 from the liver data) |
| **ambiguous, left unchanged** | **1** |

**The 261 disagreements between the two files resolve:**

| | count |
|---|---|
| to the STRING symbol | 221 |
| to the archived file's symbol | 36 |
| to a third symbol, neither file's | 4 |

Of the 221 that keep STRING's symbol, only 6 were confirmed by an accession
lookup; the other 215 are kept by default because no PSP or liver accession
reaches them. Those 215 are proteins the project has no opinion about, so
STRING's name stands.

**The three kinases:**

| symbol | in PSP's kinase list | renamed to | final node id |
|---|---|---|---|
| PRP4K | no | | `PROTEIN:PRP4K` |
| PRPF4B | **yes** | | **`PROTEIN:PRPF4B`** |
| CSNK2B | **yes** | | **`PROTEIN:CSNK2B`** |
| CSNK2B-2 | no | | `PROTEIN:CSNK2B-2` |
| CILK1 | **yes** | | **`PROTEIN:CILK1`** |
| ICK | no | CILK1 | **`PROTEIN:CILK1`** |

As they appear in the disagreement table:

| ENSP | archived | STRING | final | |
|---|---|---|---|---|
| ENSP00000337194 | PRP4K | PRPF4B | **PRPF4B** | resolves to the STRING symbol |
| ENSP00000349458 | CILK1 | ICK | **CILK1** | resolves to the archived symbol |
| ENSP00000483989 | CSNK2B | CSNK2B-2 | CSNK2B-2 | resolves to the STRING symbol |

All three land on the symbol PhosphoSitePlus uses, which is the symbol the
graph already uses, so PPI edges for these proteins now attach to the existing
kinase nodes instead of to a near-miss variant.

`CSNK2B-2` is a loose end rather than a win. It is a separate STRING protein
whose only accession is `N0E472`, which PSP does not carry, so it cannot be
merged onto `CSNK2B` without guessing, and as an undeclared node its PPI edges
are dropped as they always were. Reported, not forced.

**The one ambiguous case:** `UBA52` resolves to both `UBA52` and
`UBA52-RPS27A-UBB-UBC`. The second is a merged gene-symbol cell in the liver
data, the usual proteomics artefact when a peptide is shared between ubiquitin
genes. Left unchanged.

**No kinase or labeled site moves.** Kinase and labeled-site node ids come from
PhosphoSitePlus directly rather than through the STRING map, so the swap cannot
rename them. Checked rather than asserted: of the 53 renames, **0 have a PSP
kinase as their source** and **0 have a PSP labeled substrate as their source**.
Renames only ever move a STRING endpoint onto an existing node id, never a node
id off itself.

**A bug this check caught, in my own work.** The first version of the resolver
read PSP's `KINASE` column, which holds display names, MEK2 for MAP2K2 and
CK2A1 for CSNK2A1, and renamed 174 kinases away from the symbols the graph
uses. `GENE` is the gene symbol and is what `all_kinases` builds node ids from.
The count of renames whose source is a kinase was 174 and is now 0. This is
exactly what the instruction to confirm nothing changes silently was for.

**A second measurement error, also mine.** The first run of the report counted
6,970 disagreements, not 261. 10,476 of the archived file's ENSP ids carried
more than one gene symbol, so the tie-break decides the winner, and the
retired builder used `Counter.most_common(1)`, which breaks ties by insertion
order. My faster pandas groupby broke them alphabetically. The report now uses
the retired builder's exact iterrows-and-Counter form and reproduces 261.

**Not wired:** `src/runners/main.py` and `src/graph/liver_network.py` also call
these builders. They read the new file correctly, since the format change is
inside the shared reader, but they pass no alias map, so they would use
STRING's raw symbols. Neither is part of Tests 1 to 3 and both are superseded
by `rebuild_network.py`, so they are left alone rather than half-converted.

### Step 3, the rebuild: two runs, byte-identical, and the edge table against the previous build

**Reproducibility.** The union graph was rebuilt twice with
`--expand-ppase-multisite` and the new STRING mapping, the second run writing
to `rebuild_union_check_*`. Every relation count is identical, and the check is
stronger than counts: the two runs are byte-identical once decompressed.

| file | md5 of the decompressed bytes |
|---|---|
| `rebuild_union_nodes.csv.gz` | `ba81c5282503a4b317f6d20a5b3dc450` |
| `rebuild_union_check_nodes.csv.gz` | `ba81c5282503a4b317f6d20a5b3dc450` |
| `rebuild_union_edges.csv.gz` | `75a91dbbbc9ecda7650a0adbfba9f257` |
| `rebuild_union_check_edges.csv.gz` | `75a91dbbbc9ecda7650a0adbfba9f257` |

The two meta files are identical too, which is how the second run came to
overwrite the first's: `rebuild_network.py` derives the meta path from
`--node-set` alone, not from `--out-nodes`, so both runs wrote
`outputs/rebuild_union_meta.json`. Harmless here because the content matches
byte for byte, and run A's copy was kept aside before run B started to confirm
that rather than assume it.

**The edge table against the previous union build.**

| relation | previous | this build | delta |
|---|---|---|---|
| site_corr_ctrl_pos | 1,421,408 | 1,421,408 | 0 |
| site_corr_cancer_pos | 1,329,541 | 1,329,541 | 0 |
| protein_same_pathway | 1,298,260 | 1,297,328 | -932 |
| site_corr_cancer_neg | 503,225 | 503,225 | 0 |
| site_corr_ctrl_neg | 252,943 | 252,943 | 0 |
| ppi_high_confidence | 49,545 | 50,500 | **+955** |
| site_same_pathway | 19,162 | 18,459 | -703 |
| has_site | 14,817 | 14,930 | +113 |
| phosphorylates | 14,596 | 14,596 | 0 |
| dephosphorylates | 329 | 946 | **+617** |
| **total** | **4,903,826** | **4,903,876** | **+50** |

Nodes 19,364 to 19,480, sites 14,817 to 14,930, proteins 4,547 to 4,550.

The two expected rises are there. `ppi_high_confidence` gains 955 edges, which
is the truncated mapping file being replaced: ids the old file could not
resolve now resolve, and the edges between already-declared proteins are
recovered. `dephosphorylates` gains 617, which is the DEPOD multi-site
expansion, matching the builder-level figure of 329 to 946 reported for item 3.

**The two falls are not symbol normalization, and they are not unexplained.**
`protein_same_pathway` and `site_same_pathway` both drop. Symbol normalization
cannot reach them: `build_msigdb_edges` and `build_ptmsigdb_edges` take only
the node set and are passed no alias map, which only `build_ppi_edges` and
`build_ptmcode2_edges` receive. The node set is the one other thing that
changed, and it changed because the DEPOD expansion adds nodes. Tested
directly, rebuilding the node set with the expansion off and on and running
only the two pathway builders against each:

| | expansion off | expansion on | delta |
|---|---|---|---|
| sites in the node set | 14,817 | 14,930 | +113 |
| proteins in the node set | 4,547 | 4,550 | +3 |
| site_same_pathway | 19,162 | 18,459 | -703 |
| protein_same_pathway | 1,298,260 | 1,297,328 | -932 |

With the expansion off, both counts reproduce the previous build exactly. So
the whole of both falls is the node-set growth, and none of it is the mapping
swap.

The mechanism is the clique size limit. A pathway row is dropped whole when
the number of its members present in the node set exceeds the limit, so adding
a member to a nearly-oversized pathway loses every edge that pathway
contributed:

| | expansion off | expansion on |
|---|---|---|
| PTMsigDB site memberships kept | 4,751 | 4,797 |
| PTMsigDB rows skipped, `MAX_SITE_CLIQUE=50` | 12 | 13 |
| MSigDB protein memberships kept | 165,096 | 165,185 |
| MSigDB rows skipped, `MAX_PROTEIN_CLIQUE=100` | 360 | 361 |

One extra row crosses each limit. The three proteins the expansion adds are
`HIST1H3A`, `RHO` and `SLC9A3R1`. This is a known property of the clique cap,
not a defect introduced here, but it does mean pathway edge counts are not
monotone in the node set, which is worth remembering before reading any future
count change as a data change.

**Audit regression check.** `graph_protein_audit.py` rerun against the new
build. Both conditions hold:

| check | result |
|---|---|
| edge-referenced but undeclared nodes | **0** |
| has_site parents missing from the node table | **0** |
| sites with no has_site edge | 0 |
| `PROTEIN:nan` or any nan-like node id | **0**, in the node table and in both edge endpoint columns |

Report at `thesis/analysis/out/graph_protein_audit_rebuild.txt`. The audit of
the old liver graph at `graph_protein_audit.txt` is untouched.

Three fixes to that script, all provoked by running it on a graph where the
defect it was written to measure is absent:

1. section 3 divided by an empty set and raised `ValueError: cannot convert
   float NaN to integer`. It now says the count is 0 and returns.
2. `--out` was accepted and ignored, so the first run overwrote the committed
   audit of the old graph. Restored from HEAD and the flag now honoured.
3. section 4 hard-coded `site_corr_fc_pos/neg`. The rebuilt graph carries ctrl
   and cancer instead, so that row was silently reporting the base graph a
   second time under an FC label. It now emits one row per correlation set the
   file actually carries.

**Component counts, which the spectral repair depends on.** From section 4,
on 19,476 of the 19,480 nodes, the other four carrying no edge at all:

| embedding graph | components |
|---|---|
| base relations only | 70 |
| base plus ctrl, the healthy graph | 21 |
| base plus cancer | 24 |

The healthy graph was C = 29 on the previous build. `drop_null_space` reads C
from the graph it is given rather than from a constant, so the repair follows
the change without an edit, but the figure in the earlier Test 3 write-up is
specific to the retired build.

**Provenance caveat, and a flaw in the provenance itself.** Both runs recorded
`git_commit: 58ec4bec...-dirty`. The dirty marker is accurate and the cause is
known: `thesis/analysis/graph_protein_audit.py` was modified and uncommitted
when the builds ran. The build does not import it, so the graph is the product
of `58ec4be` exactly, but the hash alone does not say so, which is the whole
point of the marker.

The flaw is structural and will recur. `outputs/rebuild_union_meta.json` is a
tracked file that the build itself writes, so a build dirties the working tree
as a side effect of running, and the next build will report `-dirty` even from
a clean checkout. Either the meta files should be untracked, or `_git_commit`
should exclude them from the dirty test. Left as a decision rather than
changed, since untracking a committed file is not mine to do.

## 2026-11-03 | Test 3 ran: the spectral repair holds, the degree-preserving null does not

Six runs, 150 sites, union rebuild, `drop_null_space` on, 43.5 min total.
Log at `outputs_prediction/rank_shift/logs/run_test3_20261103_030034.log`.
Report at `thesis/analysis/out/test3_shortlist.txt`, built by
`thesis/analysis/test3_shortlist.py`.

### The sanity check passes, and it is the one clear result

`seedcontrol_spectral` flags **0 of 432** kinases. Every kinase has
`median_rank_delta` exactly 0 and `ks_statistic` exactly 0. Before the repair
the same control flagged **423**. Spectral is now a function of the graph
alone, as intended, and the defect recorded in the 2026-11-03 entry above is
closed.

Concat is not. `seedcontrol_concat` flags **429 of 432** with a median
`|delta|` of 50.5, against 428 and 56.75 for the real comparison. Averaging
node2vec over seeds 42, 7 and 13 with a Procrustes alignment did not make the
concatenated embedding reproducible. Anything concat reports is still mostly a
restatement of its own seed.

### The three runs side by side

| | healthy vs cancer | seed control | degree null |
|---|---|---|---|
| **concat**, Holm significant | 428 | 429 | 423 |
| median \|delta\| | 56.75 | 50.50 | 53.50 |
| median KS | 0.99 | 0.99 | 0.99 |
| **spectral**, Holm significant | 419 | **0** | 424 |
| median \|delta\| | 27.75 | **0.00** | 36.00 |
| median KS | 0.73 | **0.00** | 0.80 |

### The rule applied

A kinase passes only if it is Holm-significant in the healthy-vs-cancer run
and its `|delta|` there exceeds its `|delta|` in both controls.

| | concat | spectral |
|---|---|---|
| significant | 428 | 419 |
| beats its seed control | 216 | 421 |
| beats its degree null | 220 | 177 |
| **passes** | **139** | **177** |

56 pass in both embeddings. Of those 56, the two embeddings put **33** in the
same direction and **23 in opposite directions**.

### Why that pass count is not a finding

The null is one rewiring, so a kinase carrying no information still beats it
about half the time. Measured:

| | concat | spectral |
|---|---|---|
| real \|delta\| > null \|delta\| | 220 of 432, 50.9% | 177 of 432, 41.0% |
| binomial test against 50% | p = 0.74 | **p = 2.0e-04** |
| median real / null \|delta\| | 56.75 / 53.50 | **27.75 / 36.00** |
| paired Wilcoxon, real vs null | p = 0.24 | **p = 6.5e-06** |

Concat's pass rate is 50.9%, which is the coin flip exactly. Spectral's is
41.0%, and it departs from chance in the **wrong direction**: a
degree-preserving rewiring of the cancer co-phosphorylation edges produces
LARGER rank shifts than the real cancer edges do, significantly so. So the 177
spectral passes are the upper tail of a distribution that sits below its own
null, not a set of kinases responding to cancer-specific co-phosphorylation.

Two further checks agree. Across all 432 kinases the Spearman correlation of
`delta` between the two embeddings is **rho = 0.134** (p = 0.005): the two
embeddings barely agree on which kinases move, let alone by how much. And
23 of the 56 kinases passing in both are pushed in opposite directions, which
is 41%, again near a coin flip.

**Reading.** Under this design, at 150 sites, the healthy-versus-cancer rank
shift does not survive its own degree-preserving null in either embedding. The
seed control is now clean for spectral, which was the blocker, so the
remaining problem is no longer reproducibility. It is that the shift is
explained by the degree sequence of the added correlation edges rather than by
which sites those edges connect.

**What the rule needs before it can select anything.** One null draw gives
each kinase a 50% chance of passing. The rule needs an empirical p per kinase
against N rewirings, not a single comparison, and the number of kinases needs
a multiple-testing correction at that level too. With N = 20 the null cost is
about 1 hour of the current 43.5 min budget per embedding, so this is
affordable at 150 sites and should be done before any site expansion.

### The shortlist

Carried forward as `thesis/analysis/out/test3_shortlist.{txt,csv}`: the 33
kinases passing in both embeddings in the same direction, cross-referenced
against both Test 2 filters and the PhosphoSitePlus-substrate KSEA. It is
presented as the best-filtered set the current design can produce, not as a
set of findings, for the reason above.

Of the 33: **0** pass Dr. Ayati's ProteinExpression filter with the
identification threshold, 3 are in ProteinExpression unfiltered (ERBB2, GSK3A,
LIMK2), 10 are phospho-detected, and only 5 are KSEA-scoreable at all. Exactly
one is KSEA-significant: **MAPK12**, score 5.62, adj p = 3.4e-07, and its
spectral delta is +1.0, meaning essentially no rank movement. The one kinase
with independent activity evidence is therefore the one Test 3 says did not
move.

### Runtime of the same six runs on all 14,930 sites

Decomposed from the per-phase timings in the run logs. Per two-graph run the
site-independent cost is the embedding fit, the training matrix and the model
fit:

| | spectral | concat |
|---|---|---|
| embeddings, both graphs | 42.0 s | 176.1 s |
| training matrix | 14.4 s | 17.5 s |
| global model fit | 36.9 s | 426.8 s |
| **fixed subtotal** | **93.3 s** | **620.4 s** |
| run total at 150 sites | 108 s | 642 s |
| residual, the part that scales with sites | 14.7 s | 21.6 s |

The degree-preserving rewiring adds about 3 min once per null run, from the
difference between each null run and its healthy-vs-cancer counterpart.

Scaling the residual by 14,930 / 150 = 99.5 gives **25.9 min** per spectral
run and **46.2 min** per concat run, so the six runs come to about
**3.7 hours**. That attributes all residual time to the site count, which
over-attributes, since graph loading and the KS computation are in there too,
so treat 3.7 hours as the upper end. The floor, if the per-site work were
free, is 42 min.

**The clock is not the blocker. Memory is.** `_build_scoring_cache` builds the
feature matrix for every target site up front and holds it in one dict.

| | pairs | features | cache |
|---|---|---|---|
| spectral, all sites | 6,449,760 | 128 | **6.2 GiB** |
| concat, all sites | 6,449,760 | 256 | **12.3 GiB** |

This machine has 15.9 GiB. Concat also needs a 1.05 GB training matrix, the
graph, the embeddings and a 6.4M-row result frame, so the concat full pass
will not fit and the spectral one is uncomfortably tight. The cache has to be
chunked over sites before an all-sites run is attempted. Not started.

### Concat is dropped from further runs

Recorded here as a decision rather than a result, so a later reader does not
go looking for concat numbers that stop appearing.

**The reason.** `seedcontrol_concat` flags **429 of 432** kinases, with a
median `|delta|` of 50.5 against 56.75 for the real healthy-versus-cancer
comparison. Scoring the same healthy graph twice under different embedding
seeds therefore reproduces almost the entire result. That is the same failure
the whole 2026-11-03 Test 3 pass was rebuilt to remove, and it survived the
two measures taken against it: averaging node2vec over seeds 42, 7 and 13, and
aligning each run onto seed 42's basis with an orthogonal Procrustes rotation
before averaging. The alignment rules out basis rotation as the whole
explanation. It does not identify what remains, and I have not measured that.

A second reason, independent of reproducibility: concat's KS statistics are
saturated. The median is 0.99 in all three modes, real comparison and both
controls alike, so the statistic has no headroom left to separate a shift from
noise and only `median_rank_delta` carries information. Spectral's medians are
0.73, 0.00 and 0.80, which do separate.

| | concat | spectral |
|---|---|---|
| seed control, kinases flagged | **429 of 432** | **0 of 432** |
| seed control, median \|delta\| | 50.50 | 0.00 |
| real comparison, median \|delta\| | 56.75 | 27.75 |
| median KS, real / seed / null | 0.99 / 0.99 / 0.99 | 0.73 / 0.00 / 0.80 |

**What is kept.** All of the code. `SeedAveragedNode2VecStrategy`,
`ConcatEmbeddingStrategy` and `--embedding concat` are untouched, the three
completed concat runs stay in `outputs_prediction/rank_shift/`, and
`thesis/analysis/out/test3_rule_concat.csv` keeps its per-kinase table. The
drop is a decision about what conclusions rest on, not a deletion. If the
node2vec instability is ever diagnosed and fixed, the comparison can be rerun
without rebuilding anything.

**What this costs.** Dr. Ayati's instruction named concatenated embeddings
specifically, so dropping concat departs from her design and she needs to be
told, not just shown spectral numbers. The honest version of the departure is
that her design cannot be evaluated at present: a comparison whose seed
control reproduces 429 of 432 kinases cannot answer the question she asked of
it, in either direction.

---

## 2026-11-03, Test 3: 20 nulls, all sites, and a rule that stops discarding the clearest cases

Three runs and one rule change. Taking them in the order they happened.

### The 20-null sweep at 150 sites

Twenty degree-preserving nulls, seeds 1 to 20, spectral only, 93.7 min for the
sweep. Driven by `thesis/analysis/run_test3_nulls.ps1`, analysed by
`thesis/analysis/test3_null_fdr.py`.

The z test passed 92 of 432 kinases at BH-FDR < 0.10 and the same 92 at
< 0.05. The empirical add-one p passed 0 at either threshold. The two tests
share no passing kinase, which is the first sign that neither was the right
instrument.

| | value |
|---|---|
| kinases usable | 432 |
| degenerate null, SD = 0 | 205 |
| in the z family | 227 |
| median z | -17.66 |
| z test, FDR < 0.10 | 92 |
| empirical, FDR < 0.10 | 0 |
| kinases beating every null | 175 |
| Shapiro-Wilk p < 0.05 | 222 |
| z passers carrying that flag | 91 of 92 |

The empirical zero is arithmetic, not evidence. Its floor is 1/21 = 0.0476 and
BH adjusts the k-th smallest p to p times n over k, so reaching FDR < 0.10
needs 206 of 432 kinases at the floor simultaneously. 175 were there, 31
short. That bound is a property of N = 20.

### The all-sites run, which the chunking made possible

`_build_scoring_cache` used to build the feature matrix for every target site
before scoring any of them, 6.65 GB for spectral over 14,930 sites and 435
candidate kinases, against 15.9 GB of RAM. It now builds, scores and discards
one chunk of sites at a time.

Verified identical rather than equivalent: a 150-site run at chunk 40, four
chunks instead of one, reproduces the stored unchunked run bit for bit on both
passes. 64,800 rows each, scores exactly equal with max absolute difference 0,
`rank_in_site` equal on every row, and the emission order unchanged. The loop
iterates the chunk list rather than the chunk dict, which is what preserves
the order.

The runtime estimate that had made this look expensive was wrong by a factor
of six. Scoring 150 sites takes 0.5 s, so the cost is almost entirely fixed:
graph load, embedding, model fit. Measured at chunk 500, 2,000 sites in 131 s
and 6,000 in 199 s, so 17 ms per site on about 110 s of fixed cost.

| run | time | peak memory |
|---|---|---|
| healthy_vs_cancer | 5.8 min | 3.46 GB |
| seedcontrol | 5.7 min | 3.41 GB |
| nullseed01 to 05 | 8.7 to 8.8 min each | 3.66 to 3.72 GB |

Seven runs in 55 min against a 58 min estimate. Peak memory came from the
process asking Windows for its own high-water mark through
`GetProcessMemoryInfo`, because PowerShell's `PeakWorkingSet64` reads 0 once
the process has exited and polling from outside misses a short run's peak. The
`argtypes` on that call are load-bearing: without them the HANDLE is marshalled
as a 32-bit int, the call fails on 64-bit Python and returns a silent zero.

**The seed control flags 0 of 432 at all sites**, the same as at 150. The
`drop_null_space` repair is not an artifact of the small site sample.

### A bug of mine, and what it nearly cost

`test3_null_fdr.py` honored `--out` for its report but had both CSV names
hard-coded, so the all-sites run wrote its tables over the 150-site ones while
leaving the report under its own name. Two inconsistent files that look
consistent is the worst shape this bug can take, because nothing about either
file announces the problem.

Caught on a column check rather than by luck: the restored table has 205
degenerate nulls and the all-sites one has 359. The 150-site CSVs were already
committed, so `git checkout --` restored them exactly and nothing was lost.
The names now follow `--out` and the script prints all three paths it writes.

Same bug class as the `graph_protein_audit.py` `--out` defect of 2026-11-02.
Twice in two days from the same cause, a path accepted as an argument and then
ignored for some of the outputs. The check that caught it, reading a column
whose value differs between the two site sets, is cheap and worth repeating
whenever a script is pointed at a second input.

### The rule change

The 150-site result replicates at all sites, and that is the finding the rule
had to be rebuilt around. 23 of the 27 all-sites z passers are among the 92
from 150 sites, all 23 in the same direction, with deltas within about 2 ranks.
173 of the 175 kinases beating every null are the same in both. Every one of
the 432 kinases moves the same way in both site sets.

**Why the z test had to go.** It divides by the SD of the null's |delta|
values, so it has to drop every kinase whose nulls are identical: 205 of 432
at 150 sites and 359 of 432 at all sites. Those are not the weak cases. A null
that returns the same |delta| on all 20 seeds, against a real shift 100 ranks
away, is strong evidence that was discarded for having no variance to divide
by. At the other end the same denominator inflates z without bound as the SD
approaches zero, which is why 91 of its 92 passers carried a non-normality
flag and only 14 cleared 5 ranks of excess over the null mean.

**The replacement**, in `thesis/analysis/test3_candidates.py`:

```
beats_all_nulls   real |delta| > every null |delta|
excess            real |delta| - MAX null |delta|, in ranks
candidate         beats_all_nulls
                  AND excess >= 20 ranks, in BOTH site sets
                  AND the direction agrees between them
```

The margin is against the maximum, not the mean, which is what makes it safe
on a degenerate null: with identical draws the max is the mean, and the kinase
is judged on how far the real shift sits beyond the worst case the rewiring
produced. No kinase is held out for lacking variance. The threshold is
`--excess-min`, and counts at 10, 20 and 40 are always printed.

| threshold | candidates |
|---|---|
| excess >= 10 ranks | 93 |
| excess >= 20 ranks | 62 |
| excess >= 40 ranks | 21 |

**51 of the 62 candidates are kinases the z test had dropped** for SD = 0, and
16 of its 27 all-sites passers are not candidates. The rule change is not
cosmetic. z and the empirical p are kept as reference columns and select
nothing.

### Three things the new rule does not fix, recorded with it

**The direction clause selects nothing.** All 432 kinases move the same way on
150 sites and on 14,930. Read charitably that is reassuring, the 150-site
sample was representative. Read strictly it is the hub-bias pattern again: a
shift that does not depend on which sites are scored is a property of the
kinase's own embedding rather than of the sites. The all-sites run sharpens
the concern rather than relieving it, since 359 of 432 nulls are exactly
degenerate there against 205 at 150 sites. The clause is kept because it costs
nothing and would catch a disagreement if one appeared.

**Most kinases still shift less than their null.** Median z is -17.66 at 150
sites and -12.05 at all sites, both negative. 120 kinases have a real |delta|
at least 20 ranks BELOW their null maximum in both site sets. That coexists
with 173 beating every null and is not cancelled by it: the two statements are
about different parts of the same distribution. The report lists the 120
separately as suppressed by real pairing, because the real cancer edges moving
a kinase LESS than a rewiring of those same edges does is a result about the
pairing and not an absence of one.

**The candidate count is an upper bound.** A maximum over more draws can only
rise, so every excess in the current tables was computed against 20 nulls at
150 sites and only 5 at all sites. The all-sites 20-null sweep will lower some
excesses and can only shrink the list. The script prints the null count it
used in its header for exactly this reason.

### The shortlist

62 rows in `thesis/analysis/out/test3_candidates_shortlist.csv`, sorted by
whether Test 3 and KSEA agree and then by excess. Agreement is three-way
rather than two: a kinase KSEA cannot score carries no evidence either way,
which is a weaker objection than one KSEA scores in the opposite direction, so
it sits between them.

| | count |
|---|---|
| Test 3 and KSEA agree | 8 |
| disagree | 2 |
| not KSEA-scoreable | 52 |
| in ProteinExpression | 3 |
| through the strict filter | 0 |
| phospho-detected | 23 |

The eight that agree: AKT3, PRKCE, AKT2, PRKCQ, CDKL5, PAK1, PRKCI, PRKAB1.
PRKCE and PAK1 are the two with a KSEA adjusted p at or under 0.05, both
losing relevance under cancer with KSEA down. The two that disagree are PRKCZ
and MAPK13.

That 52 of 62 are not KSEA-scoreable is the main limit on this table, and it
is a property of KSEA's substrate requirement rather than of Test 3. The
RokaiXplorer column exists and is blank; it fills from
`outputs_prediction/rokai/rokai_kinase_scores.csv` with no code change once
Test 1 has run.
