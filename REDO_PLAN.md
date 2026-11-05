# Redo plan: CoPheeMap HCC data

Prepared 2026-11-04, updated 2026-11-05. No thesis file, old workbook or
existing output was changed. New products go to `data/processed/copheemap/`
and `outputs_v3/`.

Status on 2026-11-05: patches B, A, C and D are committed, the two graphs are
built and Test 2 has run. The Test 3 comparison, seed control and 20 nulls
are left to `scripts/copheemap/run_overnight.ps1`, which has not been
started. Patch E (RokaiXplorer) is not done.

## 1. Decisions in force

Decided 2026-11-05 by the student; Dr. Ayati to confirm.

- Data: CoPheeMap HCC, Zenodo 10.5281/zenodo.14553766, `copheemap_hcc.tar.gz`,
  md5 `6b67ac84db568b9fc6b77950d7f06a70` (verified). Normal and Tumor files.
- Coverage filter: variant (a), a row is kept when measured in at least 70%
  of all 330 samples pooled. This keeps **13,132 sites and 8,369 proteins**.
  The tumor-only variant reproduces the advisor's counts exactly (13,130 sites,
  8,370 proteins); variant (b), passing within Normal and within Tumor
  separately, keeps 13,117 and 8,368.
- Graph: every measured phosphosite and protein, plus PhosphoSitePlus kinases
  and substrate sites and DEPOD phosphatases and their sites.
- Co-phosphorylation rule: **98th percentile**. Positive edges at or above the
  98th percentile of positive r, negative edges at or below the 2nd percentile
  of negative r. Normal samples for the healthy graph, Tumor samples for the
  cancer graph.
- Test 2: a kinase passes when it is in the filtered protein expression table
  OR has at least one filtered phosphosite (299 of 435). RNA-seq is not used.
  **Test 2 labels results; it does not restrict the ranking.** Every one of
  the 435 candidate kinases is scored and ranked at every site in Test 3, and
  the KS table carries each kinase's Test 2 result as the column
  `test2_protein_or_phospho`. Restricting would change the ranks themselves,
  since a kinase's rank at a site depends on which other kinases compete;
  labelling leaves the ranking identical and lets the 299 be read off it.
- Test 3 ranks **every graph site** (22,445), measured or not.
- No patient pairing. The Normal/Tumor sample numbering suggests pairs (see
  section 2), but it is not used.

## 2. Data facts that the code depends on

| table | rows | Normal / Tumor samples | missing cells |
|---|---|---|---|
| phospho | 57,919 sites | 165 / 165 | 63% |
| protein | 11,175 genes | 165 / 165 | 19% |
| RNA-seq | 17,733 genes | 159 / 159 | none |

- Values are log2 intensities (phospho range 12.5 to 38.6), not ratios.
- The phospho files hold `-inf` (log2 of a zero intensity) in 510 cells. These
  are read as missing. No filter count changes.
- Normal and Tumor sample labels never coincide, but column i of the Normal
  file and column i of the Tumor file differ by exactly one in every pair
  (111/112, P1014/T1013). That reads as one patient per pair. It is inferred
  from the numbering; the files do not state it.
- A phospho row is keyed `ENSG|ENSP|<residue><position>|<15-residue window>|<n>`.
  The position is on the Ensembl protein the site was measured on.

## 3. Site mapping to UniProt canonical positions

Script: `scripts/copheemap/map_sites_uniprot.py`. Reference: UniProt reference
proteome UP000005640, release 2026_03, one canonical sequence per gene (20,652
sequences), with its Ensembl ID mapping. Each row's candidate entries are the
canonical entries whose Ensembl protein matches the row's ENSP, else whose
Ensembl gene matches its ENSG. The 15-residue window (`_` past a terminus, as
in PhosphoSitePlus) is then searched in those sequences.

| method | rows of 13,132 |
|---|---|
| exact window match | 13,062 |
| position only (no window hit, residue matches at the Ensembl position) | 6 |
| unmapped (51 of them have no candidate UniProt entry) | 64 |

- 343 window-matched rows sit at a different position on the canonical
  sequence than on the Ensembl protein.
- 22 windows occur more than once in the candidate sequence; the first hit is
  used.
- 7 rows have no gene symbol and are dropped from the graph.

Overlap, counted on site node identifiers (`SITE:<SYMBOL>-<residue><position>`):

| | Ensembl positions (before) | UniProt positions (after) |
|---|---|---|
| distinct site nodes | 13,100 | 13,051 |
| in the current graph (14,930 sites) | 3,044 | 3,064 |
| with a known kinase (PhosphoSitePlus, human) | 894 | 905 |

Counted on the window itself, which does not depend on numbering or on gene
symbols, 926 measured sites equal a PhosphoSitePlus human kinase-substrate
window (of 9,943 such windows). The gap of 21 between 905 and 926 is symbol
naming: these site nodes still carry STRING's symbol. The full
PhosphoSitePlus site list (`Phosphorylation_site_dataset`) is not in
`data/raw`, so overlap with all PhosphoSitePlus sites, rather than those with
a known kinase, is not reported.

## 4. The built graphs

Built 2026-11-05 by `src.graph.build_copheemap_network` at commit `eefa029`
in 2.6 min. Files: `outputs_v3/graph/copheemap_{nodes,edges}.csv.gz` and
`copheemap_meta.json`.

The builder resolves every CoPheeMap symbol through `build_symbol_aliases`
(PhosphoSitePlus symbol for the same UniProt accession, else UniProt's gene
name): 153 STRING symbols are renamed, 147 site rows change name, one symbol
is ambiguous and left as is. Three site names merge, so the graph has 3 sites
fewer than the projection of 2026-11-04.

| | count |
|---|---|
| nodes | **32,523** |
| sites (13,051 measured, the rest PhosphoSitePlus or DEPOD) | 22,445 |
| proteins (8,315 measured) | 10,078 |
| edges in the file | 5,533,218 |

| relation | edges |
|---|---|
| protein_same_pathway (MSigDB) | 1,922,579 |
| site_corr_ctrl_pos / neg (healthy) | 849,090 / 854,066 |
| site_corr_cancer_pos / neg (cancer) | 841,756 / 861,401 |
| ppi_high_confidence (STRING) | 146,338 |
| has_site | 22,445 |
| site_same_pathway (PTMsigDB) | 20,001 |
| phosphorylates (PhosphoSitePlus) | 14,596 |
| dephosphorylates (DEPOD) | 946 |

Cut-offs: healthy r >= 0.476 or r <= -0.414; cancer r >= 0.428 or r <= -0.372.
Every one of the 85,157,775 site pairs has at least 6 shared samples in both
conditions.

Connectivity on the embedding-graph convention (`phosphorylates` removed,
undirected, components of two or more nodes):

| graph | nodes | edge rows | components | giant component |
|---|---|---|---|---|
| healthy | 32,384 | 3,815,465 | 15 | 32,348 |
| cancer | 32,384 | 3,815,466 | 15 | 32,348 |

The embedding itself reports 3,757,943 and 3,757,936 edges, because pairs
joined by more than one relation collapse to one edge there. 139 declared
nodes have no edge other than `phosphorylates` and are outside both
embedding graphs.

Test 2 on the graph's node table: protein expression 262, phospho-detected
206, both 169, **protein OR phospho 299** of 435
(`outputs_v3/kinase_filters/`).

## 5. Co-phosphorylation edge rules considered

Script: `scripts/copheemap/edge_rule_table.py`. Table:
`outputs_v3/edge_rules/edge_rule_table.{csv,txt}`. Computed over the 13,051
site nodes before the symbol resolver; the counts are those the build
reproduced at p98. Shared edges are the same site pair in both graphs, sign
not compared.

| rule | Normal edges | Normal cut-off | Normal sites with an edge | Tumor edges | Tumor cut-off | Tumor sites with an edge | shared | Jaccard |
|---|---|---|---|---|---|---|---|---|
| p95 | 4,257,893 | r >= 0.393, r <= -0.350 | 13,038 | 4,257,890 | r >= 0.351, r <= -0.314 | 13,049 | 1,119,148 | 0.151 |
| p97 | 2,554,734 | r >= 0.441, r <= -0.387 | 12,997 | 2,554,734 | r >= 0.395, r <= -0.347 | 13,032 | 623,093 | 0.139 |
| **p98 (chosen)** | 1,703,156 | r >= 0.476, r <= -0.414 | 12,834 | 1,703,157 | r >= 0.428, r <= -0.372 | 12,968 | 395,623 | 0.131 |
| p99 | 851,579 | r >= 0.533, r <= -0.457 | 12,058 | 851,580 | r >= 0.484, r <= -0.411 | 12,600 | 185,313 | 0.122 |
| p99.5 | 425,791 | r >= 0.584, r <= -0.496 | 10,543 | 425,791 | r >= 0.538, r <= -0.446 | 11,647 | 88,228 | 0.116 |
| top25 | 283,502 | \|r\| >= 0.247 (median 25th \|r\| 0.519) | 13,051 | 275,440 | \|r\| >= 0.247 (median 0.473) | 13,051 | 31,976 | 0.061 |
| top50 | 554,576 | \|r\| >= 0.227 (median 50th \|r\| 0.491) | 13,051 | 542,129 | \|r\| >= 0.229 (median 0.444) | 13,051 | 72,400 | 0.071 |
| top100 | 1,076,988 | \|r\| >= 0.214 (median 100th \|r\| 0.459) | 13,051 | 1,059,016 | \|r\| >= 0.210 (median 0.412) | 13,051 | 162,257 | 0.082 |

pXX keeps positive edges at or above the XXth percentile of positive r and
negative edges at or below the (100 - XX)th percentile of negative r, as the
old builder does at 80. topK keeps an edge when it is among the K largest
|r| of either endpoint. The old 80th percentile rule would keep 20% of all
pairs, about 17.0 million edges per graph.

At p98, 217 measured sites have no healthy correlation edge and 83 no cancer
one; all of them keep their `has_site` edge.

## 6. Blockwise correlation edges (patch B)

The old path (`liver_network._build_corr_edges_from_fc_matrix`) cannot run at
13,051 sites: it stacks all 85 million pairs with string labels, beyond 15.9
GB of RAM, and computes `n_common` with one pandas lookup per kept edge.

`src/graph/blockwise_corr.py` computes pairwise-complete Pearson r and the
shared-sample count from five matrix products per block of 512 rows, in two
passes (cut-off, then emission), with a percentile or a top-k rule. No
site-by-site matrix and no per-pair list is held. It keeps the existing
relation names, so `HEALTHY_RELATIONS`, `CANCER_RELATIONS` and every loader
are unchanged.

Verified on the old liver workbook at the 80th percentile
(`scripts/copheemap/verify_blockwise_corr.py`): it reproduces the correlation
edges of `outputs/rebuild_union_edges.csv.gz` exactly, 1,674,351 healthy and
1,832,766 cancer edges with the same ordered pairs and relation names,
weights within 2e-11 and identical `n_common`. The same-peptide filter does
not apply to CoPheeMap, which is site-level.

## 7. Patches

Each is one commit and writes only to new paths.

| patch | what | commit |
|---|---|---|
| B | blockwise correlation edges, verified on the old data | `b98a161` |
| A | `src/graph/build_copheemap_network.py`; `build_symbol_aliases` takes the data's accession-to-symbol map (`accession_symbols`) instead of the workbook, existing calls unchanged | `eefa029` |
| C | `run_kinase_filters --source copheemap`: flags from the graph's node table, adds `protein_or_phospho`, writes `outputs_v3/kinase_filters/` | `20c1be5` |
| D | `run_rank_shift --kinase-filters`: Test 2 as a label column in the KS table; CoPheeMap command in the docstring | `4b82602` |
| E | `run_rokai_prep --source copheemap`: RokaiXplorer input in `scripts/rokai/data_v3/`; the app runs are manual | input built |

Patch D needed no change to site selection: `--all-sites` already scores
every site node in the graph. A 50-site smoke run on the new graph ran end to
end in 1.9 min (embedding 25 s per graph, model fit 17 s, peak working set
3.45 GiB). Its output was deleted.

Patch E, input built 2026-11-05 (12,994 sites, 4,541 proteins, 165 + 165
samples; log2 round trip within 7e-7). The app runs are left to do:
- `run_rokai_prep.py` gains `--source copheemap`: `Protein` is the UniProt
  accession and `Position` the canonical position from the site mapping
  (unmapped rows dropped, duplicates averaged); 165 `Control` columns (Normal)
  and 165 `Case` columns (Tumor). Values are written as 2^x, because
  RokaiXplorer takes log2 of its input itself
  (`server_process_data_bysample.R`, line 15) and CoPheeMap is already log2.
  Output: `scripts/rokai/data_v3/`.
- The cutoff is the app's "Min. number of substrates" slider
  (`kinaselevel_minsubs`, range 1 to 5, default 3; `ui.R` line 103), not code.
  It sits on Kinase > Volcano Plot and removes kinases from the analysis,
  including the BH family behind `FDR`. Kinase > Table has a second slider
  of the same name (`kinase_table_minsubs`, 1 to 10, default 1) that only
  filters the rows shown and exported. Set both to the same value.
  Run once at 2 and once at 1 and export each kinase table to
  `scripts/rokai/data_v3/rokaixplorer_kinases_minsubs{2,1}.csv`.
- `test3_candidates.py --rokai` then points at either export.

## 8. The overnight run

`scripts/copheemap/run_overnight.ps1` runs, in order: the build, Test 2, the
Test 3 comparison on all 22,445 sites, the seed control and 20
degree-preserving nulls, into `outputs_v3/rank_shift/` (nulls in
`nulls/`). Spectral embedding, site chunk 500. It skips any step whose final
output exists (the build's meta file, Test 2's report, a run's summary file),
stops at the first failure, and resumes from there when rerun. Each step
logs to its own timestamped file in `outputs_v3/logs/`.

Start it in PowerShell:

```
powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\Users\chavy\OneDrive\python\Kinase_Substrate_HGN\scripts\copheemap\run_overnight.ps1'"
```

Runtime estimate. The 2026-11-03/04 all-sites runs fit about 110 s fixed plus
17 ms per site, plus 3.3 min of rewiring per null over 1.83 million edges;
the smoke run on the new graph took 113 s at 50 sites, so the fixed cost has
not grown. With the graph and Test 2 already built (both skipped):

| step | estimate |
|---|---|
| Test 3 comparison, 22,445 sites | 113 s + 22,445 x 17 ms, about 8.3 min |
| seed control | about 8.3 min |
| each null | 8.3 min + 3.1 min of rewiring over 1.70M edges, about 11.4 min |
| 20 nulls | about 3.8 h |
| **total** | **about 4.1 h** |

Peak memory: about 4 GiB. The smoke run peaked at 3.45 GiB on this graph,
and the logged all-sites runs grew about 15 MB per 1,000 sites (3.26 GiB at
2,000 sites, 3.46 GiB at 14,930), against 15.9 GiB of RAM.

After it finishes: the z test (`thesis.analysis.test3_null_fdr`) and
`thesis.analysis.test3_candidates`, pointed at `outputs_v3/rank_shift/`.
Both take seconds and are not in the script.

## 9. Open for Dr. Ayati

The decisions in section 1 await her confirmation: the 98th percentile,
ranking all graph sites, Test 2 as a label and no pairing.

## 10. Files

| path | what |
|---|---|
| `scripts/copheemap/preprocess_copheemap.py` | coverage filter and STRING symbol mapping |
| `scripts/copheemap/map_sites_uniprot.py` | window mapping to UniProt canonical |
| `scripts/copheemap/edge_rule_table.py` | edge-rule table |
| `scripts/copheemap/verify_blockwise_corr.py` | patch B check against the old edges |
| `scripts/copheemap/run_overnight.ps1` | the overnight run |
| `src/graph/blockwise_corr.py` | blockwise correlation edges |
| `src/graph/build_copheemap_network.py` | the CoPheeMap graph builder |
| `data/processed/copheemap/` | archive, UniProt files, filtered tables (gitignored) |
| `outputs_v3/edge_rules/` | the edge-rule table |
| `outputs_v3/graph/` | the two graphs and their meta file |
| `outputs_v3/kinase_filters/` | Test 2 |
