# Chapter V, results on the REBUILT graph: draft outline

Outline only. No prose, no interpretation, no numbers quoted here. Every
section lists the exact file each of its numbers must be read from, so that
when the prose is written no figure is typed from memory.

Scope note: this is a separate chapter from
`chapter_05_experiments_and_results.md`, which reports the four-network
leave-one-out design on the OLD graph. The rebuilt graph has a different
design (two graphs, healthy versus cancer, no cross validation), so its
results cannot be merged into those sections.

Convention used below:

- **source** means a committed file whose contents are the number.
- **[NO SAVED OUTPUT]** marks a number currently recorded only in prose. Each
  one needs a script before the chapter can cite it. Listed, not papered over.
- **[PENDING]** marks a run that has not finished.

---

## 5.1 The rebuilt graph

### 5.1.1 Why the graph was rebuilt

Three defects in `src/graph/liver_network.py` that `rebuild_network.py` fixes.

- the three defects, stated
  - source: `src/graph/rebuild_network.py` module docstring, items 1 to 3
- undeclared parent proteins in the old graph, and their degree
  - source: `thesis/analysis/out/graph_protein_audit.txt` sections 2 and 3
- `PROTEIN:nan` and its edge count in the old graph
  - source: `src/graph/rebuild_network.py` docstring, defect 2

### 5.1.2 Node set: union and strict

- definitions of the two node sets
  - source: `src/graph/rebuild_network.py` docstring and `--node-set`
- union: nodes, sites, proteins, edges
  - source: `outputs/rebuild_union_meta.json`
- strict: the same four counts
  - source: `outputs/rebuild_strict_meta.json`
- kinase-site labels retained by each
  - source: `kinase_site_labels` and `sites_labelled` in both meta files
- decision status: open, awaiting Dr. Ayati
  - source: `thesis/TEST_STATUS.md`, "Also open" table

### 5.1.3 Edge composition

- the ten relation counts, union build
  - source: `outputs/rebuild_union_meta.json`, `relations`
- healthy and cancer edge totals
  - source: same file, `healthy_edges` and `cancer_edges`
- what distinguishes the two graphs: co-phosphorylation relations only
  - source: `src_prediction/runners/run_rank_shift.py`, `HEALTHY_RELATIONS` /
    `CANCER_RELATIONS` / `CANCER_COPHOS`
- correlation threshold, 80th percentile
  - source: `--percentile` default in `src/graph/rebuild_network.py`
- same-peptide co-phosphorylation edges suppressed
  - source: `same_peptide_edges_removed` in `outputs/rebuild_union_meta.json`

### 5.1.4 The identifier mapping, and what it moved

- `gene_protein.csv` truncated at 1,048,575 rows, the Excel limit
  - source: `thesis/RESEARCH_LOG.md`, the gene_protein.csv section
  - archived input: `data/raw/archive/gene_protein.csv`
- replacement: STRING protein.info v12.5
  - source: `src/core/config.py`, `GENE_PROTEIN_MAP`
- ENSP ids resolved, before and after
  - **[NO SAVED OUTPUT]** currently only in `thesis/RESEARCH_LOG.md`
- symbols renamed and left ambiguous
  - source: `symbols_renamed` and `symbols_ambiguous` in
    `outputs/rebuild_union_meta.json`
- the 261 disagreements and how each resolves; the three kinases
  - **[NO SAVED OUTPUT]** `thesis/analysis/symbol_normalization_report.py`
    prints to stdout and writes no file. Needs an `--out` before citing.
- confirmation that no kinase or labeled site changed node id
  - same gap as above, same script

### 5.1.5 Reproducibility and provenance of the build

- two runs byte-identical, md5 of the decompressed nodes and edges
  - source: `thesis/RESEARCH_LOG.md`, step 3 table (the second copy was
    deleted after the check, so the md5 pair is the record)
- build commit recorded in the meta
  - source: `git_commit` in `outputs/rebuild_union_meta.json`
- the raw-data-only read audit
  - source: `read_audit_clean` in the same file

### 5.1.6 Edge counts against the previous build

- the ten-relation before and after table, with deltas
  - after: `outputs/rebuild_union_meta.json`
  - before: `git show 418a205^:outputs/rebuild_union_meta.json`
- PPI rise attributed to the mapping replacement
  - source: `thesis/RESEARCH_LOG.md`, step 3
- dephosphorylates rise attributed to the DEPOD multi-site expansion
  - source: `expand_ppase_multisite` in the meta; builder stats in
    `src/builders/ppase_substrate.py` stdout
  - **[NO SAVED OUTPUT]** the before and after builder stats (329 to 946,
    phosphatases with an edge 64 to 81) are in the build stdout only
- why both pathway relations FELL: the clique size cap, not the mapping
  - source: `thesis/RESEARCH_LOG.md`, step 3, the expansion off/on table
  - **[NO SAVED OUTPUT]** the off/on comparison was run ad hoc

### 5.1.7 Referential integrity of the rebuilt graph

- undeclared edge endpoints, missing has_site parents, orphan sites
  - source: `thesis/analysis/out/graph_protein_audit_rebuild.txt` section 2
- absence of `PROTEIN:nan`
  - source: same file, and the node table directly
- component counts of each embedding graph
  - source: same file, section 4

---

## 5.2 The spectral reproducibility defect and its repair

### 5.2.1 The symptom

- the first Test 3 pass: kinases flagged, and its seed control flagging almost
  as many with identical statistics
  - source: `outputs_prediction/rank_shift/rank_shift_summary.txt` and
    `rank_shift_summary_seedcontrol.txt` (the pre-repair pair)

### 5.2.2 The cause

- a graph with C components has a C-dimensional Laplacian null space; the
  solver was asked for `dimensions + 1` vectors against C = 29
  - source: `src_prediction/embeddings/embedding_strategy.py`,
    `SpectralEmbeddingStrategy` and its `drop_null_space` docstring
- C for each embedding graph on the rebuilt node set
  - source: `thesis/analysis/out/graph_protein_audit_rebuild.txt` section 4
- why an eigenvalue threshold cannot count C
  - source: `thesis/RESEARCH_LOG.md`, the 2026-11-03 item 5 entry

### 5.2.3 The measurement

- per-dimension correlation between seeds under three settings: as shipped,
  with a solver buffer, buffer plus discarding all C
  - **[NO SAVED OUTPUT]** the three-row table (median absolute correlation and
    dimensions above 0.9) exists only in `thesis/RESEARCH_LOG.md` and
    `thesis/TEST_STATUS.md`. This is the most important gap in the chapter: it
    is the evidence the repair works. A script must write it.

### 5.2.4 The repair verified end to end

- the post-repair spectral seed control flagging zero kinases, every delta and
  every KS statistic exactly zero
  - source: `outputs_prediction/rank_shift/rank_shift_summary_seedcontrol_spectral.txt`
  - per-kinase: `outputs_prediction/rank_shift/ks_seedcontrol_spectral.csv`
- the pre-repair count for contrast
  - source: `outputs_prediction/rank_shift/rank_shift_summary_seedcontrol.txt`

### 5.2.5 Why concat was dropped

- concat seed control: kinases flagged, median absolute delta
  - source: `outputs_prediction/rank_shift/rank_shift_summary_seedcontrol_concat.txt`
  - per-kinase: `ks_seedcontrol_concat.csv`
- KS saturation in all three concat modes
  - source: `thesis/analysis/out/test3_shortlist.txt`, the concat block
- the Procrustes-aligned seed averaging that did not fix it
  - source: `src_prediction/embeddings/embedding_strategy.py`,
    `SeedAveragedNode2VecStrategy`
- the decision and its cost, including the departure from her stated design
  - source: `thesis/RESEARCH_LOG.md`, "Concat is dropped from further runs"

---

## 5.3 Test 3, the healthy-versus-cancer rank shift

### 5.3.1 Design

- one shared node set; the graphs differ only in co-phosphorylation edges
- no cross validation; one global model per graph; `mask_own_edges=False`
  - source: the Design paragraph in any
    `outputs_prediction/rank_shift/rank_shift_summary_*.txt`
- sites scored, candidate kinases, known kinase-target edges
  - source: header of `outputs_prediction/rank_shift/logs/healthy_vs_cancer_spectral.log`
- the two controls and why each is needed
  - source: `--seed-control` and `--null-model` help text in
    `src_prediction/runners/run_rank_shift.py`

### 5.3.2 The raw comparison

- kinases tested, Holm significant, site-specific split
  - source: `outputs_prediction/rank_shift/rank_shift_summary_healthy_vs_cancer_spectral.txt`
- delta and KS distributions, all three modes side by side
  - source: `thesis/analysis/out/test3_shortlist.txt`, the spectral table
- per-kinase table
  - source: `outputs_prediction/rank_shift/ks_healthy_vs_cancer_spectral.csv`

### 5.3.3 The two-control rule as first specified

- kinases beating the seed control, the single null, and both
  - source: `thesis/analysis/out/test3_shortlist.txt`, "the rule applied"
  - per-kinase: `thesis/analysis/out/test3_rule_spectral.csv`
- cross-embedding agreement: direction disagreement count, Spearman of delta
  - source: `thesis/analysis/out/test3_shortlist.txt`
  - **[NO SAVED OUTPUT]** the Spearman value was computed ad hoc; the
    direction counts are in the report

### 5.3.4 Why one null draw is not a test

- fraction of kinases beating the single null, binomial test against 50%
- median real versus null absolute delta, paired Wilcoxon
  - source: `thesis/analysis/out/test3_shortlist.txt`, "HOW MUCH THE RULE
    ACTUALLY FILTERS"
- statement that the spectral shift is SMALLER than a degree-matched rewiring

### 5.3.5 The null distribution, 20 rewirings

- empirical p per kinase, BH-FDR across kinases
- kinases at FDR < 0.1 and < 0.05, with delta, empirical p, FDR, direction
- per-kinase null delta median and 95th percentile
  - source: **[PENDING]** `thesis/analysis/out/test3_null_fdr.txt` and
    `test3_null_fdr.csv`
  - inputs: `outputs_prediction/rank_shift/nulls/ks_nullseed01..20.csv`
  - driver: `thesis/analysis/run_test3_nulls.ps1`

### 5.3.6 All-sites extension

- runtime decomposition: fixed cost per run versus the site-proportional part
  - source: per-phase timings in
    `outputs_prediction/rank_shift/logs/healthy_vs_cancer_spectral.log` and
    `healthy_vs_cancer_concat.log`
- the memory constraint on `_build_scoring_cache`
  - source: `thesis/RESEARCH_LOG.md`, the runtime section
- all-sites result
  - source: **[PENDING]**, not run

---

## 5.4 Test 2, the candidate-kinase filter

- all human kinases in PhosphoSitePlus
- kinases kept by the ProteinExpression filter, unfiltered and at the
  identification threshold
- kinases kept by the phospho-detected filter
  - source: `outputs_prediction/kinase_filters/kinase_filters_report.txt`
  - lists: `kinases_all.csv`, `kinases_protein_expressed.csv`,
    `kinases_phospho_detected.csv` in the same directory
- why the ProteinExpression sheet cannot support the filter as written: sheet
  size and rows passing the threshold
  - source: `thesis/analysis/out/graph_protein_audit_rebuild.txt` section 5
- neither filter applied to any run; the decision is Dr. Ayati's
  - source: `thesis/TEST_STATUS.md`, Test 2 section

---

## 5.5 KSEA and its relation to the rank shift

### 5.5.1 KSEA on known substrates

- formula and its 2026-06-23 correction
  - source: `outputs_prediction/ksea/ksea_comparison.txt`
- scoreable kinases, and those reaching adjusted significance
  - source: `outputs_prediction/ksea/ksea_psp.csv`
- note: graph-independent. Computed from the liver fold-change data and
  PhosphoSitePlus substrate sets, so it carries over to the rebuilt graph
  unchanged

### 5.5.2 KSEA on predicted substrates: NOT carried over

- `ksea_generic_spectral.csv`, `ksea_liver_spectral.csv` and
  `ksea_three_way_comparison.csv` are built from leave-one-out top-1
  predictions on the OLD graph. They must be rerun or excluded.
  - source: `outputs_prediction/ksea/` and the KSEA notes in `CLAUDE.md`

### 5.5.3 Cross-reference against Test 3

- the Test 3 shortlist against both Test 2 filters and KSEA
  - source: `thesis/analysis/out/test3_shortlist.txt` and
    `test3_shortlist.csv`
- the single KSEA-significant kinase on the shortlist and its rank delta
  - same source
- to be regenerated once 5.3.5 lands, since the shortlist definition changes
  from the two-control rule to the FDR rule

---

## 5.6 Test 1, RokaiXplorer: prepared, not run

- the five converted input files and their shapes
  - source: `scripts/rokai/data/` and
    `scripts/rokai/data/mapping_report.txt`
- rows rejected for a missing accession or an unparseable site
  - source: `scripts/rokai/data/mapping_report.txt`
- the retracted 48.4% coverage figure and why it was wrong
  - source: `thesis/RESEARCH_LOG.md`, item 6 of the 2026-11-03 entry
- two blockers: the manual install, and the unpairable phospho and protein
  samples
  - source: `thesis/TEST_STATUS.md`, Test 1 section
- results
  - source: **[PENDING]**, not run

---

## 5.7 What this chapter does not claim

- the October validation retractions still stand and are not reopened here
  - source: `thesis/STATE.md`
- no claim about correlation TYPE on the rebuilt graph: only healthy and
  cancer were run, and the four-network comparison was not repeated
- no leave-one-out result on the rebuilt graph
- concat is reported only as a dropped arm

---

## Gaps to close before writing prose

Ordered by how much the chapter depends on them.

1. The spectral reproducibility measurement (5.2.3) has no saved output. It is
   the evidence for the central methodological claim of the chapter.
2. The symbol normalization report (5.1.4) prints to stdout and writes no
   file, so the 261 disagreements and the three kinases cannot be cited.
3. The DEPOD expansion before and after counts (5.1.6) exist only in build
   stdout, which is not committed.
4. The pathway-edge off/on comparison (5.1.6) was run ad hoc.
5. The cross-embedding Spearman (5.3.3) was computed ad hoc.
6. `thesis/analysis/out/test3_null_fdr.*` (5.3.5) is pending its runs.
