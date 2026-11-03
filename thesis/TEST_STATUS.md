# Test status, Tests 1 to 3

Last updated 2026-11-03 (rebuild landed). Written for Dr. Ayati, who asked for three tests on
the reconstructed graph in the 2026-10-29 meeting summary.

Nothing in this file is a result. Where a run has not happened, it says so.

## Summary table

| | Test 1, RokaiXplorer | Test 2, kinase filter | Test 3, rank shift |
|---|---|---|---|
| **what she asked for** | run RoKAI Explorer locally in R on the liver phospho data | filter for kinases expressed in the protein expression data, to avoid false positives | no cross validation; embed, train on concatenated embeddings, predict every phosphosite, compare healthy vs cancer with a KS test |
| **status** | inputs ready, not run | both filters prepared, neither applied | machinery ready, not run |
| **what exists** | `scripts/rokai/data/` with the converted CSVs, `scripts/rokai/README.md` with the exact install and launch commands | `outputs_prediction/kinase_filters/` with three CSVs and a report | `thesis/analysis/run_test3.ps1`, six runs, plus the repaired spectral embedding and the degree-preserving null |
| **blocker** | the install has to be run by hand; the sandbox declines to execute `Rscript` against a script that installs from the network | the filter as written keeps 2 of 435 kinases | needs roughly 3.5 to 7 hours of compute, which is why it is an overnight job |
| **second blocker** | the phospho and protein samples cannot be paired, so the combined mode is unavailable | none | none. The graph was rebuilt on 2026-11-03 with the DEPOD expansion and the new symbol mapping, twice, byte-identically |
| **waits on which decision** | **hers**: is phospho-only acceptable, or does the sample correspondence need chasing with whoever produced the data | **hers**: which filter, protein-expressed or phospho-detected | **Salvador's**: go-ahead to start the overnight run. Then **hers**: whether a kinase surviving both controls is enough |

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

Not run. The machinery is in place and the first attempt was discarded.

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

**What is now ready.** Six runs, two embeddings by three modes, in
`thesis/analysis/run_test3.ps1`: concat with node2vec averaged over seeds 42, 7
and 13, and spectral alone; each as healthy vs cancer, as a seed control, and
against a degree-preserving rewiring of the cancer co-phosphorylation edges.

**The decision rule.** A kinase counts as shifted only if it beats its seed
control and its degree-preserving null, in the same embedding. Two controls
because they fail differently: the seed control catches embedding instability,
the null catches a shift that is really a degree effect.

**Blocker.** Compute, roughly 3.5 to 7 hours, hence overnight. The graph is no
longer a blocker: the union rebuild of 2026-11-03 carries the DEPOD multi-site
expansion and the STRING symbol mapping, and `run_test3.ps1` reads it and
records its build commit in the log header.

**Decisions needed.** Salvador's, to start the run. Then hers, on whether
surviving both controls is the bar she wants, or whether she wants a third.

## Also open, not part of the three tests

| item | status | waits on |
|---|---|---|
| node set, union or strict | both built and reported; strict keeps 923 of 14,596 kinase-site labels | **Dr. Ayati** |
| `gene_protein.csv` truncated at the Excel row limit, costing 5.4% of PPI edges | replaced with STRING protein.info v12.5 and normalised, 2026-11-03. PPI edges 49,545 to 50,500 | nothing, closed |
| `protein_same_pathway` count from the 2026-11-02 build | unreproducible, that build retired | nothing, closed |
