# Tier 3: decisions for you

Nothing in this file has been applied to the thesis. Page numbers refer to the
current PDF.

## 1. Table 4.1 build A and the 0.0009

### What I found

- **Build A still exists.** `outputs/rebuild_nodes.csv.gz` and
  `outputs/rebuild_edges.csv.gz` (dated 2026-11-02, untracked) give a healthy
  embedding graph with 19,358 edge-bearing nodes, 3,320,923 edge rows and 29
  components, which matches the table's description of build A. The audit said
  build A no longer existed. That was wrong.
- **It does not need rebuilding.** Rebuilding from tracked inputs would need the
  old builder (around commit `2a77a99`) and the liver workbook, which is off
  limits. Re-measuring from the saved edge file needs neither.
- **The measurement is what was never saved.** Six eigensolves are needed: three
  configurations, two seeds each.
- **Time.** I did not run it. My estimate is 10 to 30 minutes. The repaired
  spectral fit takes about 25 s on the larger Experiment 2 graph, but the
  unrepaired 33-vector solve on a degenerate spectrum can converge much more
  slowly, so this is uncertain.
- **Risk.** The 0.0009 describes a poorly converged solver. It may not come back
  exactly under the current SciPy, and the value could change.
- **Pointers are also wrong.** Table A.4 sends Table 4.1 to
  `thesis.analysis.spectral_fix`, whose output has no across-seed correlations.
  Table G.2 sends it to `fig_4_2_seedcorr.csv`, which covers build B only.

### What depends on it

No result depends on it numerically. Experiment 2 rests on its own seed control
(0 of 299). The build A numbers appear only as evidence for the repair:

| Place | Text that uses build A |
|---|---|
| Section 1.5 | median correlation from 0.0009 to 1.0000, all thirty-two dimensions |
| Section 4.2.3 and Table 4.1 | three rows; the paragraph comparing four and twelve spare vectors |
| Section 6.1.1 | 0.0009 to 1.0000, only 21 of 32 with the buffer alone, then 32 of 32 |
| Section 7.1.1 | 0.0009 to 1.0000, 32 of 32 |

### Option (a): re-measure from the saved file and archive it (my recommendation)

Add a script that reads `outputs/rebuild_edges.csv.gz`, runs the three
configurations under seeds 42 and 7, and writes
`thesis/analysis/out/spectral_repair_build_a.csv`. No results in `outputs*/`
change. If the values reproduce, the thesis text stays as it is and only the
pointers change:

> Table A.4: | the repair measured, Table 4.1 | 4.2.3 | `python -m thesis.analysis.spectral_repair_build_a` |
>
> Table G.2: | 4.1 | `thesis/analysis/out/spectral_repair_build_a.csv`, `thesis/figures/fig_4_2_seedcorr.csv` | `spectral_repair_build_a.py`, `make_figures.py` |

If the values differ, every place in the table above takes the new value, and
this sentence is added after Table 4.1:

> The unrepaired configuration does not converge to a stable basis on build A,
> so its median correlation is itself unstable and is reported here as measured
> in the archived run.

The edge file would also need to be kept, since it is untracked.

### Option (b): report build B, describe A as an unarchived observation

Table 4.1 keeps only its two build B rows. Section 4.2.3 reads:

> The repair was measured on a shared-node graph assembled from the Experiment 1
> workbook, with 19,476 edge-bearing nodes and 21 components. With 33 vectors and
> one dropped, 25 of the 32 dimensions are reproducible between seeds 42 and 7;
> with C + 33 vectors and all C dropped, all 32 are. In development, an earlier
> build with 29 components left the solver four spare vectors and gave a much
> lower agreement between seeds. That measurement was not archived and is not
> reported as a result.

Sections 1.5, 6.1.1 and 7.1.1 read:

> The repair raises the number of dimensions reproducible across seeds from 25
> of 32 to 32 of 32.

The sentence on 21 of 32 with the buffer alone is deleted from Section 6.1.1.

### Option (c): remove it

As (b), without the sentences about the earlier build. The argument that severity
depends on the number of spare vectors goes too, because it needs two builds:

> The repair was measured on a shared-node graph assembled from the Experiment 1
> workbook, with 19,476 edge-bearing nodes and 21 components. With 33 vectors and
> one dropped, 25 of the 32 dimensions are reproducible between seeds 42 and 7;
> with C + 33 vectors and all C dropped, all 32 are.

## 2. 159 against 165

### What each CoPheeMap table contains

Read from the header lines only.

| Table | Rows | Normal columns | Tumor columns | Column names |
|---|---:|---:|---:|---|
| Phosphosite | 57,919 | 165 | 165 | numbers: 111, 114, 124 (normal); 112, 113, 123 (tumor) |
| Protein | 11,175 | 165 | 165 | the same names, in the same order, as the phosphosite table |
| RNA-seq | 17,734 normal, 17,733 tumor | 159 | 159 | prefixed: P1014, P1016 (normal); T1013, T1015 (tumor) |

- Normal and tumor names never coincide within a data type.
- Column *i* of the normal table and column *i* of the tumor table differ by exactly
  one: normal minus tumor is +1 in 163 positions and -1 in 2 (RNA-seq: +1 in 157,
  -1 in 2).
- With the prefix removed, all 159 RNA-seq names of each condition are among the
  165 names of the same condition. Six normal and six tumor samples have no RNA-seq.
- The RNA-seq count, 159, equals the patient count of Gao et al. (2019). That is an
  observation and I cannot tell from the files whether it explains the difference.
- The Zenodo record says the data come from the study with PMID 31585088 (Gao et
  al., 2019), processed by the CPTAC pipelines (PMID 37582339). It says nothing
  about 165 samples, patients or pairing.

**Question for your advisor:** are the 165 proteomic sample pairs 159 patients plus
repeated or extra samples, or does the proteomic cohort really contain 165 patients?

### Draft wording

**Section 3.3.2, first sentences:**

> Experiment 2 uses the hepatocellular carcinoma release of CoPheeMap (Shi, 2024).
> Its record states that the data come from the proteogenomic study of Gao et al.
> (2019) and were processed by the CPTAC pipelines. The phosphosite and protein
> tables each hold 165 tumor and 165 normal samples and the RNA-seq tables 159 of
> each, as separate Normal and Tumor tables.

**Section 3.3.2, replacing the Pairing paragraph:**

> **Sample labels.** Normal and tumor sample labels never coincide. Column *i* of
> the normal table and column *i* of the tumor table carry labels that differ by
> one, for example 111 and 112, in the phosphosite, protein and RNA-seq tables. The
> files do not say what this numbering means, and they record no patient
> identifiers, so this thesis does not state how many patients the samples
> represent. Every correlation in the graph is computed within one condition and
> does not use the correspondence between columns. It enters only as a check on
> the differential-site analysis in Section 4.11.4.

**Section 4.11.4:**

> A paired t test that matches the normal and tumor columns by position (Section
> 3.3.2) is run on the same sites as a check on the unpaired result.

**Section 5.20:**

> The paired t test that matches columns by position gives 1,850 differential
> sites;

**Section 6.5, replacing "The pairing is inferred":**

> **The sample correspondence is not documented.** The 165 normal and 165 tumor
> samples can be matched by the numbering of their labels, and a test using that
> match gives nearly the same differential set as the unpaired test, 1,850 against
> 1,854 sites. The files do not state that the matched samples come from one
> patient, and the correlations, computed within one condition, do not use the match.

**Section 6.5, "The cohort is one study":**

> **The data come from one study.** Experiment 2 uses the CoPheeMap release, whose
> record attributes it to Gao et al. (2019). The Experiment 1 workbook is attributed
> to the same study by the advisor (see below). No result here is replicated in a
> second cohort.

**Section 2.6:**

> Experiment 2 uses the CoPheeMap release (Shi, 2024), which its record attributes
> to the same study and which distributes phosphosite and protein measurements for
> 165 tumor and 165 normal samples and RNA-seq measurements for 159 of each;

The word "adjacent" also goes in the places that describe CoPheeMap samples
(abstract does not use it; Sections 1.3, 2.6, 3.1), because the files say only Normal.

## 3. "The workbook is a subset of Gao et al."

`thesis/references.md` records this as the advisor's statement. The file itself
keeps two supplementary-table captions, which fit the attribution but do not prove it.

**Section 3.3.1:**

> According to Dr. Marzieh Ayati, who selected and preprocessed the data before this
> work began, the workbook is a subset of 18 tumor and 18 adjacent non-tumor samples
> from Gao et al. (2019), an integrated proteogenomic characterization of HBV-related
> hepatocellular carcinoma. This attribution was not verified independently. Both
> sheets carry captions consistent with it, "Table S4 Detailed information of unique
> proteins identified in HCC tumour tissues" and "Table S11 Identified and quantified
> phosphopeptides, phosphosites and corresponding phosphoproteins in HCC tumour and
> adjacent non-tumour tissues". Every Experiment 1 result is computed over the 36
> channels the workbook holds.

**Section 2.6:**

> The liver cancer measurements of Experiment 1 provide protein and phosphoprotein
> abundance for 18 tumor and 18 adjacent non-tumor samples. According to Dr. Marzieh
> Ayati, who selected and preprocessed them, they are a subset of the cohort of
> Gao et al. (2019), which comprises 159 patients.

**Table G.3, liver workbook row:**

> attributed by Dr. Marzieh Ayati to Gao et al. (2019); 18 tumor and 18 adjacent
> non-tumor samples, selected and preprocessed by her

## 4. Reported from Tier 2, no edit made

### Figure 4.1 against the pair-only pipeline

The six main boxes are still right in order. The differences:

1. **No motif input.** The pair-only features use the Kinase Library percentile and
   its missing flag, and nothing in the figure feeds them in.
2. **"Pair features" is ambiguous.** It meant the 128 embedding features when drawn.
   The final model has three: cosine, motif percentile and missing flag.
3. **Experiment 2 controls are absent.** The figure has no paired per-site shift, no
   50-null candidate rule and no Holm z test.
4. **Two controls are Experiment 1 only.** The popularity baseline and the variance
   decomposition as drawn belong to Experiment 1, and the figure does not say so.
5. **Ranking scope is missing.** Training uses 435 kinases and ranking uses 299 at
   13,051 sites.
6. **Caption mismatch.** The caption promises the two regimes as branches. They
   appear only in the title.
7. **Drawing faults.** "strip phosphorylates" overflows its box, the last two control
   boxes touch, and the leftmost box is clipped at the page edge.

### `verify_blockwise_corr.py`

The script now writes `thesis/analysis/out/verify_blockwise_corr.txt`, but **I did
not run it**, because it opens `data/liver/LiverCancer_ProtExp_Phospho_casecntrl.xlsx`,
which you told me not to touch. The "within 2e-11" claim therefore stays NO SOURCE.
Your options:

- allow a read-only run of the script, which takes minutes;
- let me replace the check with one that compares block-wise and direct correlations
  on the CoPheeMap tables, and reword Section 3.10.3 accordingly;
- delete the 2e-11 figure and keep the claim without it.
