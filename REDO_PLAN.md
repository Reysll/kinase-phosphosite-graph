# Redo plan: CoPheeMap HCC data

Prepared 2026-11-04. Nothing in this plan has been built or run beyond the
three scripts in `scripts/copheemap/`, which read the data and write tables.
No thesis file, old workbook or existing output was changed. New products go
to `data/processed/copheemap/` and `outputs_v3/`.

## 1. Decisions in force

- Data: CoPheeMap HCC, Zenodo 10.5281/zenodo.14553766, `copheemap_hcc.tar.gz`,
  md5 `6b67ac84db568b9fc6b77950d7f06a70` (verified). Normal and Tumor files.
- Coverage filter: variant (a), a row is kept when measured in at least 70%
  of all 330 samples pooled. This keeps **13,132 sites and 8,369 proteins**.
  The tumor-only variant reproduces the advisor's counts exactly (13,130 sites,
  8,370 proteins); variant (b), passing within Normal and within Tumor
  separately, keeps 13,117 and 8,368.
- Test 2: a kinase passes when it is in the filtered protein expression table
  OR has at least one filtered phosphosite. RNA-seq is not used.
- Graph: every measured phosphosite and protein, plus PhosphoSitePlus kinases
  and substrate sites and DEPOD phosphatases and their sites.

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
naming: site nodes still carry STRING's symbol, and the builder's symbol
resolver (patch A) applies on top. The full PhosphoSitePlus site list
(`Phosphorylation_site_dataset`) is not in `data/raw`, so overlap with all
PhosphoSitePlus sites, rather than those with a known kinase, is not reported.

## 4. Projected node set

| | count |
|---|---|
| measured sites (UniProt positions) | 13,051 |
| PhosphoSitePlus substrate sites | 10,146 |
| DEPOD sites | 418 |
| **sites, union** | **22,448** |
| proteins: site parents 6,043, measured 8,315, kinases 435, phosphatases 114 | |
| **proteins, union** | **10,085** |
| **nodes** | **32,533** (current graph 19,480) |

Shared (non-correlation) edges on that node set, counted today with the
existing builders: MSigDB `protein_same_pathway` 1,929,730; PTMsigDB
`site_same_pathway` 20,001; STRING PPI 144,970 (before the project symbol
resolver, so approximate); `has_site` 22,448; `phosphorylates` 14,596;
`dephosphorylates` 946. About 2.13 million in total.

Test 2 on the same tables: protein expression 262, phospho-detected 206,
**protein OR phospho 299**, both 169, of 435 candidate kinases.

## 5. Co-phosphorylation edge rules

Script: `scripts/copheemap/edge_rule_table.py`. Table:
`outputs_v3/edge_rules/edge_rule_table.{csv,txt}`. Full Pearson matrix per
condition over the 13,051 site nodes (rows mapping to one node averaged),
pairwise-complete, at least 6 shared samples; computed blockwise and held as
float32 (0.68 GB). It matches pandas `DataFrame.corr(min_periods=6)` in its
missing-pair pattern and to 3e-8 in value (checked on 400 sites). Every one of
the 85,157,775 pairs has at least 6 shared samples in both conditions. Shared
edges are the same site pair in both graphs, sign not compared.

| rule | Normal edges | Normal cut-off | Normal sites with an edge | Tumor edges | Tumor cut-off | Tumor sites with an edge | shared | Jaccard |
|---|---|---|---|---|---|---|---|---|
| p95 | 4,257,893 | r >= 0.393, r <= -0.350 | 13,038 | 4,257,890 | r >= 0.351, r <= -0.314 | 13,049 | 1,119,148 | 0.151 |
| p97 | 2,554,734 | r >= 0.441, r <= -0.387 | 12,997 | 2,554,734 | r >= 0.395, r <= -0.347 | 13,032 | 623,093 | 0.139 |
| p98 | 1,703,156 | r >= 0.476, r <= -0.414 | 12,834 | 1,703,157 | r >= 0.428, r <= -0.372 | 12,968 | 395,623 | 0.131 |
| p99 | 851,579 | r >= 0.533, r <= -0.457 | 12,058 | 851,580 | r >= 0.484, r <= -0.411 | 12,600 | 185,313 | 0.122 |
| p99.5 | 425,791 | r >= 0.584, r <= -0.496 | 10,543 | 425,791 | r >= 0.538, r <= -0.446 | 11,647 | 88,228 | 0.116 |
| top25 | 283,502 | \|r\| >= 0.247 (median 25th \|r\| 0.519) | 13,051 | 275,440 | \|r\| >= 0.247 (median 0.473) | 13,051 | 31,976 | 0.061 |
| top50 | 554,576 | \|r\| >= 0.227 (median 50th \|r\| 0.491) | 13,051 | 542,129 | \|r\| >= 0.229 (median 0.444) | 13,051 | 72,400 | 0.071 |
| top100 | 1,076,988 | \|r\| >= 0.214 (median 100th \|r\| 0.459) | 13,051 | 1,059,016 | \|r\| >= 0.210 (median 0.412) | 13,051 | 162,257 | 0.082 |

pXX keeps positive edges at or above the XXth percentile of positive r and
negative edges at or below the (100 - XX)th percentile of negative r, as the
current builder does at 80. topK keeps an edge when it is among the K largest
|r| of either endpoint. For reference, the current 80th percentile rule keeps
20% of all pairs, about 17.0 million edges per graph.

The rule is not yet chosen. Under every percentile rule the Normal cut-off is
higher than the Tumor one, as it was in the old data. Percentile rules leave
some sites with no correlation edge (from 13 at p95 to 2,508 at p99.5 in
Normal); top-k rules connect every site by construction.

## 6. Builder change: correlation edges built blockwise

The current path (`liver_network._build_corr_edges_from_fc_matrix`, called by
`rebuild_network._cophosphorylation_edges`) cannot run at 13,051 sites:

1. `upper.stack().reset_index()` materialises all 85 million pairs with string
   labels, well beyond 15.9 GB of RAM.
2. `n_common` is computed by one pandas `.loc` pair per selected edge, which at
   millions of edges would take hours.

Replacement, in a new module `src/graph/blockwise_corr.py`:

- `corr_blockwise(x, min_common)`, as in `edge_rule_table.py`: per block of
  512 rows, five matrix products give the pairwise-complete count, sums, sums
  of squares and cross-products, hence r and `n_common` together. Output is a
  float32 matrix (0.68 GB) and nothing per pair.
- thresholds: percentile rules from the upper-triangle values collected row by
  row; top-k from `np.partition` per row.
- `emit_edges(r, cnt, rule)`: walks the blocks again and emits only passing
  pairs as `source, target, relation, weight, n_common`, with the existing
  relation names (`site_corr_ctrl_pos/neg`, `site_corr_cancer_pos/neg`), so
  `HEALTHY_RELATIONS` and `CANCER_RELATIONS` stay valid and every downstream
  loader is unchanged.
- verification: on the old liver workbook at the 80th percentile, the new
  function must return exactly the edge set the current builder wrote to
  `outputs/rebuild_union_edges.csv.gz`, before it is pointed at CoPheeMap.

The same-peptide filter does not apply: CoPheeMap is site-level and carries no
peptide provenance.

## 7. Code changes as separate reviewable patches

Each patch is one commit, writes only to new paths and leaves the old
pipeline reproducible.

**Patch A, graph builder input.** New module
`src/graph/build_copheemap_network.py`, reusing the existing edge builders.
`rebuild_network.py` is left as it is.
- Inputs: `data/processed/copheemap/filtered/{phospho_sites_uniprot,
  protein_ids,phospho_Normal,phospho_Tumor}.tsv.gz` in place of the workbook.
- Node set as in section 4, with a `measured` column (1 for the 13,051 sites
  and 8,315 proteins in the data).
- `has_site` from the site mapping.
- Symbol resolver: `build_symbol_aliases` currently takes its second
  accession-to-symbol source from the old workbook. Add an optional
  `accession_symbols` argument fed from the UniProt accessions of the site
  mapping and the reference proteome's `GN=` names; apply the resulting
  aliases to CoPheeMap symbols as well as to STRING's.
- Correlation edges through patch B with the chosen rule, Normal for the
  healthy graph and Tumor for the cancer graph.
- Output: `outputs_v3/graph/copheemap_{nodes,edges}.csv.gz` and
  `copheemap_meta.json`.

**Patch B, blockwise correlation edges.** Section 6. Lands before A is run.

**Patch C, Test 2 protein OR phospho.** `run_kinase_filters.py` gains
`--source copheemap`, reading `protein_ids.tsv.gz` and
`phospho_sites_uniprot.tsv.gz`. `kinases_all.csv` keeps its existing columns
(`in_protein_expression`, `in_protein_expression_filtered`,
`phospho_detected`) so `test3_candidates.py` reads it unchanged, and gains
`protein_or_phospho`. Output: `outputs_v3/kinase_filters/`. Expected: 299.

**Patch D, Test 3 ranking every measured site.** `run_rank_shift.py --all-sites`
already scores every site node in the graph (14,930 of 14,930 in the logged
run), and `--nodes`, `--edges` and `--out-dir` already exist. Add
`--measured-only`, which restricts the target sites to nodes with
`measured == 1` (13,051), and pass the new graph and `outputs_v3/rank_shift/`
through the `-Nodes`, `-Edges` and `-OutDir` parameters of
`thesis/analysis/run_test3_allsites.ps1`. Whether Test 2's 299 kinases
restrict the ranking or only annotate the shortlist, as now, is open.

**Patch E, RokaiXplorer minimum substrates 2 and 1.**
- `run_rokai_prep.py` gains `--source copheemap`: `Protein` is the UniProt
  accession and `Position` the canonical position from the site mapping
  (unmapped rows dropped, duplicates averaged); 165 `Control` columns (Normal)
  and 165 `Case` columns (Tumor). Values are written as 2^x, because
  RokaiXplorer takes log2 of its input itself
  (`server_process_data_bysample.R`, line 15) and CoPheeMap is already log2.
  Output: `scripts/rokai/data_v3/`.
- The cutoff is the app's "Min. number of substrates" slider
  (`kinaselevel_minsubs`, range 1 to 5, default 3; `ui.R` line 103), not code.
  Run once at 2 and once at 1 and export each kinase table to
  `scripts/rokai/data_v3/rokaixplorer_kinases_minsubs{2,1}.csv`.
- `test3_candidates.py --rokai` then points at either export.

## 8. Runtime estimates

Measured today on this machine: preprocessing 52 s; site mapping 11 s;
edge-rule table about 1 min (15 s correlation plus 16 s rules per condition).
Logged on the current 19,480-node graph: an all-sites Test 3 comparison about
6 min (spectral embedding 18 to 22 s per graph, scoring 51 to 63 s per graph);
each null 8.6 to 10.5 min; the 20 nulls of 2026-11-03/04 about 3.2 h of run
time. `run_test3_allsites.ps1` documents the cost model behind those numbers:
about 110 s fixed plus 17 ms per site, and 3.3 min of edge rewiring per null
over 1.83 million cancer co-phosphorylation edges.

The estimates below extrapolate that model linearly. The fixed 110 s will grow
with the larger embedding, so treat them as lower bounds.

| step | who starts it | estimate |
|---|---|---|
| patches A to E, Test 2, regenerating tables | Claude | minutes each |
| build the two graphs (patch A) | **you, PowerShell** | not logged. Parts measured today: PPI 28 s, MSigDB 3 s, PTMsigDB under 1 s, correlation 30 s per condition. PTMcode2 parsing and writing the edge file are unmeasured. A few minutes expected |
| embedding | inside each Test 3 run | about 20 s per graph logged; larger graph, roughly 30 to 60 s |
| Test 3 comparison, measured sites (13,051) | **you, PowerShell** | 110 s + 13,051 x 17 ms, about 5.5 min |
| Test 3 comparison, every graph site (22,448) | **you, PowerShell** | about 8 min |
| seed control | **you, PowerShell** | same as one comparison |
| 20 nulls, measured sites | **you, PowerShell** | 20 x (5.5 min + rewiring): p99 about 2.3 h, p97 about 3.4 h, p95 about 4.4 h, top50 about 2.2 h |
| RokaiXplorer, minimum 2 and 1 | **you, R Shiny** | interactive; upload of about 13,000 sites x 330 samples |
| `test3_candidates` | Claude | seconds |

Rewiring per null scales with the cancer co-phosphorylation edge count:
p95 7.7 min, p97 4.6, p98 3.1, p99 1.5, p99.5 0.8, top25 0.5, top50 1.0,
top100 1.9. Peak memory of the logged all-sites run was 3.46 GiB at 14,930
sites; at 22,448 sites expect about 5 GiB.

## 9. Open questions for Dr. Ayati

1. Which co-phosphorylation rule replaces the 80th percentile (section 5).
2. Test 3 site set: the 13,051 measured sites, which matches "every identified
   phosphosite", or all 22,448 graph sites.
3. Whether Test 2's 299 kinases restrict the Test 3 ranking or annotate it.
4. Whether to use the Normal/Tumor pairing implied by the sample numbering
   (for example, as a patient row in RokaiXplorer's metadata).

## 10. Files

| path | what |
|---|---|
| `scripts/copheemap/preprocess_copheemap.py` | coverage filter and STRING symbol mapping |
| `scripts/copheemap/map_sites_uniprot.py` | window mapping to UniProt canonical |
| `scripts/copheemap/edge_rule_table.py` | blockwise correlation and edge-rule table |
| `data/processed/copheemap/archive/` | the Zenodo archive (gitignored) |
| `data/processed/copheemap/uniprot/` | UP000005640 FASTA and ID mapping, release 2026_03 (gitignored) |
| `data/processed/copheemap/filtered/` | filtered tables, ID maps, reports (gitignored) |
| `outputs_v3/edge_rules/` | the edge-rule table |
