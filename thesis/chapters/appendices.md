# APPENDIX A: REPRODUCIBILITY

## A.1 Environment

**Table A.1.** The computing environment.

| Item | Value |
|---|---|
| interpreter | `.venv312/Scripts/python`, CPython 3.12.10, 64-bit |
| Kinase Library environment | separate virtual environment, CPython 3.12.10, `kinase-library` 1.8.0 |
| Residual2Vec environment | separate virtual environment, CPython 3.12, `residual2vec` 0.0.10 from its source repository, torch 2.15 CPU, faiss-cpu 1.15, numba 0.68 |
| platform | Windows 10 build 19045, single workstation |
| physical memory | 15.9 GiB |
| repository HEAD at the time of writing | `54cc5c8` |
| R, used only by the RokaiXplorer activity check | R 4.6.2, per-user install, not on `PATH` |

Every command below is run from the repository root with the first
interpreter, except where the Kinase Library or the Residual2Vec environment is
named. The two separate environments keep those packages' dependencies out of
the main one. The bare `python` on this machine is a different installation and
lacks the dependencies.

The RokaiXplorer activity check is the one result not produced by a Python
interpreter. RokaiXplorer
v1.0.0 was cloned from its public repository, its dependencies installed by the
`install_dependencies.R` that it ships and the application launched with
`shiny::runApp` under R 4.6.2 on this same workstation, served on the local
loopback address. Running it locally pins the version to a checkout. Its
inputs and settings are recorded in Section 4.11.1 and Section A.5.

Two of the raw inputs, the STRING interaction table and the STRING aliases
file, and the CoPheeMap archive are excluded from version control because of
their size, so a fresh checkout must download them again before the graphs can
be built. Their releases are recorded in Section 3.3 and Appendix G.3.

## A.2 Experiment 2 Graph Construction

**Table A.2.** Commands that build the Experiment 2 graphs.

| Result | Command | Commit |
|---|---|---|
| coverage filter and symbol map | `python -m scripts.copheemap.preprocess_copheemap` | `14276ac` |
| UniProt window mapping, Table 3.5 | `python -m scripts.copheemap.map_sites_uniprot` | `14276ac` |
| edge-rule table, Table 3.8 | `python -m scripts.copheemap.edge_rule_table` | `14276ac` |
| block-wise correlation, verified on the Experiment 1 workbook | `python -m scripts.copheemap.verify_blockwise_corr`, output `thesis/analysis/out/verify_blockwise_corr.txt` | current |
| the two graphs, Tables 3.6 and 3.7 | `python -m src.graph.build_copheemap_network` | `eefa029` |
| co-phosphorylation distribution, Figure 3.2 | `python -m scripts.copheemap.cophos_distribution_v3` | `825f3ad` |
| PhosphoSitePlus audit, Section 3.9 | `python -m scripts.copheemap.psp_audit_v3` | `825f3ad` |

The build writes `outputs_v3/graph/copheemap_meta.json`, which records the node
set, the options in force, every relation count and the code revision.

## A.3 Audit

**Table A.3.** Audit commands.

| Result | Command |
|---|---|
| audit of the Experiment 2 build, Tables 3.9 to 3.11 and Figure 3.3 | `python -m thesis.analysis.copheemap_audit` |
| audit of the Experiment 1 networks, Section 3.7 | `python -m thesis.analysis.graph_protein_audit` |
| CoPheeMap sample labels, Section 3.3.2 | `python -m thesis.analysis.copheemap_sample_labels`, output `thesis/analysis/out/copheemap_sample_labels.txt` |

## A.4 The Experiment 1 Validation Suite

Each of these is read-only with respect to `src/`, `src_prediction/`, `data/`
and `outputs/` and writes only into `thesis/analysis/out/`.

**Table A.4.** Commands of the Experiment 1 validation suite.

| Result | Section | Command |
|---|---|---|
| trial-level and kinase-level significance | 5.1 | `python -m thesis.analysis.stat_tests` |
| network similarity under spectral | 5.1 | `python -m thesis.analysis.tier1_analyses` |
| seed variance | 5.2 | `python -m thesis.analysis.seedvar_compare` |
| seed-averaged node2vec | 5.2 | `python -m thesis.analysis.seed_averaged` |
| degree-preserving null, leave-one-out | 5.3 | `python -m thesis.analysis.null_compare` |
| the necroptosis case study | 5.3 | `python -m thesis.analysis.null_casestudy` |
| within-category ranking against the null | 5.3 | `python -m thesis.analysis.withincat_null` |
| site dependence | 5.4 | `python -m thesis.analysis.site_dependence` |
| popularity baseline | 5.5 | `python -m thesis.analysis.popularity_baseline` |
| degree against rank | 5.6 | `python -m thesis.analysis.degree_rank` |
| eigenvalue spectrum | 5.6.1 | `python -m thesis.analysis.spectral_spectrum` |
| null-space composition | 5.6.1 | `python -m thesis.analysis.spectral_nullspace` |
| the repair measured, Table 4.2, build A | 4.2.3 | `python -m thesis.analysis.spectral_repair_build_a` |
| embedding geometry | 5.6.1 | `python -m thesis.analysis.embedding_geometry` |
| correlation threshold variants | 5.6.1 | `python -m thesis.analysis.corr_edge_variants --k 96` |
| negative sampling audit | 5.7 | `python -m thesis.analysis.negative_sampling_audit` |
| random-negative rerun | 5.7 | `python -m thesis.analysis.random_negatives --mode loo --network <net> --seed <n>`, then `python -m thesis.analysis.randneg_compare` |
| KSEA two-tailed | 5.8 | `python -m thesis.analysis.ksea_twotailed` |
| KSEA against ranking overlap | 5.8 | `python -m thesis.analysis.ksea_ranking_overlap` |
| integrity across the eight runs | 5.1 | `python -m thesis.analysis.verify_tests` |

The eight leave-one-out runs these analyses consume were produced at two
commits, recorded per file in
`thesis/analysis/out/stat_tests_provenance.csv`: the four node2vec runs at
`2d72316` and the four spectral runs at `70ae35a`.

## A.5 Experiment 2: Models, Controls and Supporting Analyses

**Table A.5.** Commands of the Experiment 2 models, controls and supporting
analyses.

| Result | Section | Command | Commit |
|---|---|---|---|
| kinase detection filter, the strict set | 4.10.1 | `python -m src_prediction.runners.run_kinase_filters --source copheemap` | `20c1be5` |
| Kinase Library windows | 4.4.3 | `python -m scripts.copheemap.motif_windows_v4` | `de95913` |
| Kinase Library percentiles | 4.4.3 | Kinase Library environment: `python -I scripts/copheemap/kinlib_score_v4.py` | `de95913` |
| catalytic flag | 4.10.6 | `python -I scripts/copheemap/catalytic_v3.py` | `0a8f4a0` |
| embedding-feature model: real, seed control, 50 nulls | 5.11, 5.14 | `powershell -File scripts/copheemap/run_overnight_v3b.ps1`, then `python -m scripts.copheemap.after_v3b` | `0daf6e4`, `82216f4` |
| held-out five-fold cross-validation of the three models | 5.12.1 | `python -m thesis.analysis.heldout_cv` | `b01e290` |
| embedding-feature model: paired shift and rule | 5.14 | `python -m scripts.copheemap.paired_v3` | `522c3a1` |
| motif-augmented model: real, seed control, 50 nulls | 5.11, 5.14 | `powershell -File scripts/copheemap/run_overnight_v4.ps1 -Graph v3` | `60c9a1b` |
| motif-augmented model: analysis | 5.11, 5.14 | `python -m scripts.copheemap.after_v4 --root outputs_v4/rank_shift_v3graph`, then `after_v4_extra` with the same root | `a0a134a` |
| within-site variance decomposition, 500 sites | 4.4.2 | `python -m scripts.copheemap.smoke_v5` | `5056da5` |
| pair-only model: real, seed control, 50 nulls | 5.10 to 5.16 | `powershell -File scripts/copheemap/run_overnight_v5.ps1` | `86290bc` |
| pair-only model: analysis | 5.10 to 5.16 | `python -m scripts.copheemap.after_v5` | `86290bc` |
| candidate and focus-site tables | 5.13, 5.16, B | `python -m thesis.analysis.v5_tables` | `ee16847` |
| RokaiXplorer activity check, input | 4.11.1 | `python -m src_prediction.runners.run_rokai_prep --source copheemap` | `8c310be` |
| RokaiXplorer activity check, result | 5.17 | RokaiXplorer v1.0.0, local Shiny application, minimum substrates 2 and 1 | not scriptable |
| differential phosphosites, Welch and paired | 5.20, C | `python -m scripts.copheemap.diffsites_v3`, then `python -m scripts.copheemap.paired_check_v3` | `56d38f0`, `825f3ad` |
| kinase expression | 5.19 | `python -m scripts.copheemap.kinase_expression_v3` | `522c3a1` |
| activity from curated and motif-predicted substrates, kinase report | 5.18 | `python -m scripts.copheemap.kinase_report_v3` | `522c3a1` |
| pathway-node graph | 4.12.1 | `python -m src.graph.build_copheemap_pathway_nodes` | `2be5b89` |
| pathway-node comparison, 500 sites | 5.22 | `python -m scripts.copheemap.smoke_v4` | `066b0ca` |
| Residual2Vec, stochastic gradient | 5.22 | Residual2Vec environment: `scripts/copheemap/r2v_feasibility_v3.py` | `825f3ad` |
| Residual2Vec, matrix factorization seed control | 5.22 | `python -m src_prediction.runners.run_rank_shift --embedding r2v_mf --seed-control` | `78d3c6d` |
| chunking check, 150 sites | 4.9.1 | `python -m thesis.analysis.chunk_check`, output `thesis/analysis/out/chunk_check/chunk_check.txt` | current |
| Experiment 2 figures | III to V | `python -m thesis.figures.make_figures_exp2` | `54cc5c8` |

A single pair-only run is driven directly by
`python -m src_prediction.runners.run_rank_shift_v5`, with `--out-dir`, `--tag`
and either `--seed-control` or `--null-model --null-seed N`; the overnight
script runs the real comparison, the seed control and nulls 1 to 50 in order
and resumes after an interruption.

## A.6 Regenerating the Candidate List

`scripts/copheemap/after_v5.py` reads the saved per-site ranks of the real
comparison, the seed control and every finished null, applies the candidate
rule of Section 4.10.3 and writes the kinase report; it starts no run. It
prints the number of null files it read in its header, so its output always
states what it was computed from. `thesis/analysis/v5_tables.py` then writes
the candidate and focus-site tables of Chapter V and Appendix B from that
report.

# APPENDIX B: CANDIDATE AND FOCUS-SITE TABLES

## B.1 Supporting Evidence for the 23 Candidates

The 23 pair-only candidates of Table 5.8, in the same order, with the evidence
of Sections 5.17 to 5.19. Known sites are the kinase's PhosphoSitePlus
substrate sites in the graph. A dash means the kinase is not scored or not
measured. Source: `thesis/analysis/out/v5_candidates.csv`.

:::landscape

**Table B.1.** Supporting evidence for the 23 pair-only candidates.

| Kinase | Mean shift | Catalytic | Known sites | Motif matrix | RokaiXplorer z, min 2 | RokaiXplorer z, min 1 | Protein log2FC | Protein BH | RNA log2FC | RNA BH | Activity z, curated substrates | Activity z, motif-predicted substrates |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| GAK | -12.9 | yes | 3 | yes | - | - | +0.11 | 5.1e-05 | -0.03 | 0.642 | - | -0.49 |
| MAP3K3 | +11.3 | yes | 8 | yes | - | - | - | - | -0.06 | 0.297 | - | -8.72 |
| CDK16 | +6.6 | yes | 4 | yes | +2.42 | +2.42 | +0.22 | 9.8e-09 | +0.71 | 1.7e-23 | -0.27 | +9.44 |
| TNIK | -12.1 | yes | 5 | yes | - | - | -0.35 | 2.0e-10 | -0.58 | 2.0e-05 | - | -2.08 |
| FLT1 | +7.8 | yes | 7 | yes | - | - | +0.27 | 2.6e-06 | +0.83 | 2.7e-18 | - | -2.99 |
| AAK1 | -4.0 | yes | 2 | yes | - | - | +0.35 | 7.1e-28 | -0.08 | 0.328 | - | -0.23 |
| FAM20C | -8.0 | no | 10 | yes | - | - | -0.24 | 2.4e-08 | -0.62 | 4.0e-13 | - | +3.83 |
| CSF1R | +9.9 | yes | 4 | yes | - | - | -0.66 | 5.4e-31 | -1.17 | 1.2e-18 | - | -3.26 |
| PRKACB | +6.6 | yes | 7 | yes | +4.96 | +4.96 | -0.05 | 0.368 | -0.18 | 0.019 | - | -6.98 |
| MAP4K5 | +7.1 | yes | 1 | yes | - | - | +0.06 | 0.031 | +0.18 | 0.002 | - | -4.22 |
| AXL | +6.2 | yes | 18 | yes | - | +2.01 | -1.09 | 3.7e-59 | -1.49 | 5.5e-30 | - | -4.16 |
| CSK | +7.1 | yes | 11 | yes | - | +1.95 | -0.13 | 2.4e-06 | -0.24 | 3.7e-06 | - | -3.05 |
| ROCK1 | -5.3 | yes | 71 | yes | -7.99 | -7.99 | -0.12 | 4.3e-07 | -0.07 | 0.272 | -0.83 | -6.51 |
| RIPK2 | -4.6 | yes | 6 | yes | - | +10.28 | +0.52 | 1.5e-28 | +0.95 | 9.7e-26 | - | -12.17 |
| EIF2AK2 | +2.8 | yes | 23 | yes | +19.92 | +19.92 | +0.23 | 6.2e-13 | +0.28 | 3.0e-07 | +0.35 | -3.35 |
| PIK3C2A | +13.1 | yes | 2 | no | - | - | - | - | +0.16 | 0.002 | - | - |
| MAP3K11 | -13.0 | yes | 12 | yes | - | - | -0.09 | 0.001 | +0.14 | 0.026 | - | -5.83 |
| FGR | +6.9 | yes | 12 | yes | - | -11.57 | -0.33 | 2.4e-06 | -1.28 | 9.9e-25 | - | -4.38 |
| CDKL5 | -8.0 | yes | 28 | yes | +24.15 | +24.15 | - | - | +0.68 | 3.0e-04 | +2.88 | +2.94 |
| HCK | +7.0 | yes | 29 | yes | -6.11 | -6.11 | -0.50 | 5.8e-18 | -1.06 | 6.6e-16 | - | -3.80 |
| PDK4 | +4.3 | yes | 5 | yes | - | +0.40 | -1.45 | 3.3e-52 | -2.15 | 1.8e-31 | - | -10.35 |
| MAP3K1 | +1.2 | yes | 7 | yes | - | +6.55 | - | - | +0.25 | 4.2e-04 | - | -7.16 |
| DAPK3 | +2.7 | yes | 21 | yes | - | - | +0.13 | 3.4e-04 | +0.17 | 0.006 | - | -6.34 |

:::

## B.2 Focus Sites Under the Three Models

**Table B.2.** Ranks of the known kinases at the focus sites, out of 299, under
the three Experiment 2 models in both graphs. Source:
`thesis/analysis/out/v5_focus_sites.csv`.

| Site | Known kinase | Embedding-feature, healthy | Embedding-feature, cancer | Motif-augmented, healthy | Motif-augmented, cancer | Pair-only, healthy | Pair-only, cancer |
|---|---|---|---|---|---|---|---|
| NPM1 T199 | CDK1 | 20 | 18 | 14 | 35 | 19 | 14 |
| NPM1 T199 | CDK2 | 22 | 20 | 42 | 26 | 11 | 8 |
| NPM1 T199 | CDK6 | 150 | 57 | 82 | 13 | 20 | 17 |
| NPM1 T199 | MAP3K8 | 121 | 93 | 70 | 238 | 176 | 176 |
| NPM1 S70 | CDK1 | 24 | 18 | 8 | 23 | 3 | 2 |
| NPM1 S70 | CDK2 | 25 | 17 | 24 | 17 | 1 | 1 |
| SQSTM1 T269 | CDK1 | 14 | 14 | 75 | 110 | 148 | 139 |
| SQSTM1 T269 | CDKL5 | 211 | 221 | 149 | 100 | 84 | 68 |
| SQSTM1 T269 | MAPK13 | 149 | 129 | 59 | 38 | 69 | 87 |
| SQSTM1 S272 | CDK1 | 14 | 14 | 29 | 47 | 51 | 42 |
| SQSTM1 S272 | CDKL5 | 215 | 222 | 77 | 33 | 5 | 3 |
| SQSTM1 S272 | MAPK13 | 150 | 128 | 25 | 17 | 9 | 12 |
| TPX2 S738 | CDK1 | 285 | 49 | 9 | 31 | 6 | 17 |
| MCM2 S139 | CDK2 | 22 | 17 | 127 | 88 | 119 | 108 |
| MCM2 S139 | CDK7 | 54 | 55 | 92 | 109 | 138 | 150 |
| MCM2 S139 | CSNK2A1 | 67 | 45 | 5 | 4 | 1 | 2 |

## B.3 Candidates of the Ablations

**Embedding-feature model, 60 candidates**, by margin, with the median shift:
MYLK (-116), EEF2K (+108), GAK (+81), BMP2K (-84), MAP3K11 (+77), TAOK2 (+93), BCR (+103), PCK1 (-85), ABL2 (+55), PRKAA1 (+48), STK39 (-57), KHK (-63), HIPK3 (-39), CSF1R (-32), RPS6KA4 (+47), ILK (-61), MAP4K4 (+40), STK3 (+47), BLVRA (-37), PIP4K2A (+46), CAMK2G (-40), YES1 (-32), PKN1 (-35), TAOK1 (+68), FLT4 (-34), MAP3K2 (+61), DCLK1 (-42), PIK3R1 (-27), EPHB2 (-33), ARAF (+40), PIK3CD (-22), LATS1 (+78), PRKD3 (+41), SMG1 (-35), SIK3 (-49), PRKAG2 (-33), CAMKK1 (-47), PIK3CA (-27), DAPK1 (-34), MAP2K2 (+22), STK10 (-62), PRKAA2 (+20), WNK1 (+42), GRK5 (-24), STK19 (+27), CLK1 (-34), KDR (-10), SIK2 (+18), MAST4 (+47), AKT3 (-18), LYN (-11), LMTK2 (+47), PTK2 (-22), STK4 (+12), DYRK1A (+67), DDR1 (-23), MET (-20), CLK3 (-7), FES (+7), CDK6 (-20).

**Motif-augmented model, 5 candidates**, by margin, with the median shift:
MKNK1 (+179), MLKL (+80), TGM2 (-79), PHKA1 (-45), CDK1 (+38).

Sources: `outputs_v3/paired/paired_kinases.csv` and
`outputs_v5/kinase_report.csv`.

## B.4 Held-Out Evaluation by Annotation Stratum

**Table B.3.** Held-out accuracy of the three Experiment 2 models by annotation
stratum of the kinase, from the five-fold cross-validation of Section 5.12.1.
Ranks are among the 299 kinases; a random order gives a median rank of 150.

| Model | Graph | Stratum (pairs) | Median rank | Top 10 | Top 20 | MRR |
|---|---|---|---|---|---|---|
| embedding-feature | healthy | poor (23) | 207 | 0.0% | 0.0% | 0.007 |
| embedding-feature | healthy | average (119) | 146 | 0.0% | 0.0% | 0.009 |
| embedding-feature | healthy | rich (1,265) | 61 | 4.7% | 12.6% | 0.030 |
| embedding-feature | cancer | poor (23) | 191 | 0.0% | 0.0% | 0.006 |
| embedding-feature | cancer | average (119) | 139 | 0.0% | 0.0% | 0.010 |
| embedding-feature | cancer | rich (1,265) | 56 | 4.3% | 13.8% | 0.031 |
| motif-augmented | healthy | poor (23) | 157 | 4.3% | 21.7% | 0.024 |
| motif-augmented | healthy | average (119) | 105 | 4.2% | 9.2% | 0.022 |
| motif-augmented | healthy | rich (1,265) | 27 | 19.3% | 39.7% | 0.058 |
| motif-augmented | cancer | poor (23) | 134 | 8.7% | 8.7% | 0.022 |
| motif-augmented | cancer | average (119) | 93 | 11.8% | 22.7% | 0.044 |
| motif-augmented | cancer | rich (1,265) | 31 | 17.2% | 32.9% | 0.058 |
| pair-only | healthy | poor (23) | 102 | 17.4% | 26.1% | 0.055 |
| pair-only | healthy | average (119) | 44 | 16.8% | 31.9% | 0.079 |
| pair-only | healthy | rich (1,265) | 22 | 28.1% | 46.1% | 0.114 |
| pair-only | cancer | poor (23) | 69 | 8.7% | 21.7% | 0.030 |
| pair-only | cancer | average (119) | 52 | 19.3% | 28.6% | 0.064 |
| pair-only | cancer | rich (1,265) | 23 | 25.1% | 46.5% | 0.102 |

## B.5 The Candidate Pair Shortlist

The 321 pairs that pass the direction conditions of Section 5.24, before the
direction-specificity and protein-abundance conditions are applied. They cover
17 kinases at 300 sites on 262 proteins,
174 in the up direction and
147 in the down, and by annotation stratum
88 poor, 169 average and 64 rich.
Of the 278 with a measured protein,
192 are protein-explained and excluded from Table 5.14.
The full table, one row per pair with every column of Table 5.14 plus the
protein value and both flags, is
`outputs_v5/pairs/shortlist_annotated.csv`.

**Table B.4.** Direction specificity of the 17 shortlist kinases. The shift is
the cancer rank minus the healthy rank, so a negative median is a better rank
in tumor. Up and down are the 742 and 1,112 differential sites and non-diff is
the remaining 11,197 measured sites. The p-value is a two-sided Mann-Whitney
test of the up-site shifts against the down-site shifts, Holm corrected over
the 17 kinases. Expected means the medians separate the two site sets in the
direction the kinase's group predicts. A kinase is direction-specific when both
of the last two columns are yes. Source:
`outputs_v5/pairs/direction_specificity.csv`.

| Kinase | Group | n up | n down | Median shift, up | Median shift, down | Median shift, non-diff | p, Holm | Expected | Direction-specific |
|---|---|---|---|---|---|---|---|---|---|
| TNIK | up | 742 | 1112 | -23.0 | 4.0 | -11.0 | 8.2e-34 | yes | yes |
| GAK | up | 742 | 1112 | -2.0 | 13.5 | -12.0 | 1.8e-22 | yes | yes |
| ROCK1 | up | 742 | 1112 | 0.0 | 6.0 | -5.0 | 1.1e-18 | yes | yes |
| MAP3K1 | up | 742 | 1112 | -6.0 | -11.0 | -2.0 | 2.2e-12 | no | no |
| CDKL5 | up | 742 | 1112 | -15.0 | -7.0 | -4.0 | 9.2e-11 | yes | yes |
| MAP3K11 | up | 742 | 1112 | 2.0 | 9.0 | -9.0 | 3.1e-10 | yes | yes |
| FAM20C | up | 742 | 1112 | 1.0 | 11.0 | -7.0 | 7.4e-10 | yes | yes |
| AAK1 | up | 742 | 1112 | 13.0 | 11.0 | -8.0 | 1.0 | no | no |
| RIPK2 | up | 742 | 1112 | 2.0 | 2.0 | -4.0 | 1.0 | no | no |
| CDK16 | down | 742 | 1112 | 14.0 | 4.0 | 8.0 | 5.4e-26 | no | no |
| MAP3K3 | down | 742 | 1112 | 6.0 | 25.0 | 8.0 | 3.0e-23 | yes | yes |
| MAP4K5 | down | 742 | 1112 | 7.0 | 0.0 | 6.0 | 1.4e-14 | no | no |
| FGR | down | 742 | 1112 | -2.5 | 5.0 | 6.0 | 8.8e-14 | yes | yes |
| EIF2AK2 | down | 742 | 1112 | 0.0 | -3.0 | 3.0 | 3.1e-10 | no | no |
| PRKACB | down | 742 | 1112 | -3.0 | -5.0 | 8.0 | 3.2e-02 | no | no |
| DAPK3 | down | 742 | 1112 | -2.0 | -1.5 | 3.0 | 1.0 | yes | no |
| PDK4 | down | 742 | 1112 | -2.0 | -3.0 | 5.0 | 1.0 | no | no |

Five kinases reach a Holm-adjusted p below 0.05 while separating the two site
sets the wrong way, four of them in the worse-in-tumor group, which is why the
direction of the medians is a separate condition and not an inference from the
p-value.

## B.6 Candidate Pairs in the Down Direction

The down direction yields four pairs, against fifteen reported for the up
direction in Table 5.14, because only two of the fourteen candidates that rank
worse in tumor are direction-specific. Three of the four belong to MAP3K3.

**Table B.5.** Candidate kinase and site pairs in the down direction, passing
every condition of Section 5.24 with the matching graph being the healthy one:
not a known association, a differential site falling in tumor, a Kinase Library
percentile present and at least 90, a healthy rank of 10 or better, a
direction-specific kinase, a rank better in the healthy graph than in the
cancer graph, a healthy rank better than the motif-only rank and not
protein-explained. Ranks are among the 299 kinases. Source:
`outputs_v5/pairs/shortlist_body.csv`.

| Kinase | Site | Healthy rank | Cancer rank | Motif-only rank | Motif percentile | Site log2FC | Protein log2FC |
|---|---|---|---|---|---|---|---|
| MAP3K3 | PARVA S28 | 1 | 88 | 4 | 99.28 | -1.97 | -0.91 |
| MAP3K3 | UGP2 S103 | 1 | 4 | 3 | 95.63 | -3.29 | -1.93 |
| MAP3K3 | CNBP S164 | 1 | 26 | 5 | 95.25 | -1.17 | -0.16 |
| FGR | TMEM192 Y213 | 3 | 5 | 16 | 95.49 | -1.67 | -0.64 |

MAP3K3 at PARVA S28 ranks first of 299 in the healthy graph and 88th in the
cancer graph. That is a large shift concentrated in one kinase rather than an
unstable one: the Experiment 2 seed control moves no kinase at all, including
MAP3K3 (Section 5.10). The asymmetry between the two directions is reported as
a result in its own right. On these two graphs the tumor condition yields
direction-specific gains more readily than direction-specific losses.

## B.7 The Largest Top-K Gains

From Section 5.15, under the pair-only model at K = 20. A gain is a site at
which the kinase enters the top 20 in the cancer graph and did not hold it in
the healthy graph, and a loss is the reverse. Source:
`outputs_v5/kinase_report.csv`.

| Direction | Kinases | Sites each |
|---|---|---|
| largest gains in tumor | MAP3K20, LATS1, OXSR1, GAK, TAOK2 | more than 1,100 additional sites |
| largest losses in tumor | CDK12, CDK16, PKN1, PKN2 | more than 1,000 sites lost |

# APPENDIX C: THE DIFFERENTIAL PHOSPHOSITE DELIVERABLE

The analysis of Section 5.20 is independent of the graph, the embeddings and
the model, which is why it is the output most likely to be usable by an
experimental collaborator.

**Table C.1.** The differential phosphosite analysis.

| Quantity | Value |
|---|---|
| sites tested | 13,051 |
| significant at BH below 0.05, Welch | 10,663 |
| significant and absolute log2FC of at least 1 | **1,854** |
| up in tumor | 742 |
| down in tumor | 1,112 |
| differential under the paired test | 1,850 |
| differential under both tests | 1,849 |
| sites changing direction between the two tests | 0 |

The file is `outputs_v3/diffsites/diffsites_all.csv`, one row per measured
site, with the site identifier, the log2 fold change, the Welch p value and its
Benjamini-Hochberg adjustment. Two limitations apply to every row and are
restated here because the file will be read on its own: the paired check
matches normal and tumor columns by position, a correspondence the files do not
document, and no change is
corrected for the abundance of its protein.

# APPENDIX D: CODE LISTINGS

Six listings, each implementing a decision discussed in the body. Paths are
relative to the repository root.

## D.1 The Spectral Null-Space Repair

`src_prediction/embeddings/embedding_strategy.py`, in
`SpectralEmbeddingStrategy.fit`. Discussed in Section 4.2.3.

```python
if self.drop_null_space:
    n_null = nx.number_connected_components(
        graph if not graph.is_directed() else graph.to_undirected()
    )
else:
    n_null = 1
# With the repair, ask for the null space plus the dimensions wanted so
# the solver has room to converge. Without it, k stays exactly
# dimensions+1: k itself changes the answer, so the default path must
# keep the original value or every earlier result moves.
k = min(
    (n_null + self.dimensions + 1) if self.drop_null_space else (self.dimensions + 1),
    n - 1,
)
rng = np.random.default_rng(self.random_state)
eigenvalues, eigenvectors = spla.eigsh(L, k=k, which="SM", v0=rng.standard_normal(n))
order = np.argsort(eigenvalues)[n_null : n_null + self.dimensions]
coords = eigenvectors[:, order]
```

Both halves matter. The buffer in `k` lets ARPACK converge on a degenerate
eigenspace, and the slice from `n_null` discards one null vector per component
rather than exactly one. On the Experiment 2 graphs the solver returns seven of
the fifteen null vectors, so the slice also removes eight informative ones
(Section 4.2.3).

## D.2 Embedding Features

`src_prediction/data_prep/pair_features.py`. Discussed in Section 4.4.1.

```python
K = np.array([embeddings[k] for k in valid_kinases])
S = np.array([embeddings[s] for s in valid_sites])
features = np.hstack([K, S, np.abs(K - S), K * S])
```

The first block is constant for a given kinase across every site, which is the
per-kinase base rate discussed in Sections 4.4 and 6.3. The construction is
row-wise, which is why the chunking in Section 4.9.1 is bit-exact.

## D.3 Pair-Only Features

Condensed from `features_v4` in `src_prediction/engine/inference_v4.py` and
the column selection and scaling in `inference_v5.py`. Discussed in Section
4.4.2.

```python
K = np.array([emb[k] for k in kinases])
S = np.array([emb[s] for s in sites])
cos = (K * S).sum(axis=1) / np.maximum(
    np.linalg.norm(K, axis=1) * np.linalg.norm(S, axis=1), 1e-12
)
m = motif.get(kinases, sites)          # Kinase Library percentile / 100, NaN if none
miss = np.isnan(m)
X = np.hstack([S, K, cos[:, None], np.where(miss, 0.5, m)[:, None], miss[:, None]])
X = X[:, cols]                         # pair-only: the last three columns
X = StandardScaler().fit(X_train).transform(X)
```

The motif-augmented model keeps every column and the pair-only model keeps the
last three. Every column is standardized on the training matrix.

## D.4 The Negative Sampler

`src_prediction/data_prep/negative_sampling.py`. Discussed in Section 4.5 and
measured in Section 5.7.

```python
negatives = [k for k in candidate_kinase_ids if k not in true_kinases_for_site]

if max_negatives is not None:
    negatives = negatives[:max_negatives]
```

The slice is a head slice of an ordered list, not a sample, which is why 55 of
420 kinases supply every Experiment 1 negative. The defect is documented and
left in place for comparability with the frozen trial set.

## D.5 The Degree-Preserving Null

`src_prediction/runners/run_rank_shift.py`, in `_degree_preserving_null`.
Discussed in Section 4.7.1.

```python
nx.double_edge_swap(g, nswap=n_edges, max_tries=n_edges * 20, seed=seed)
```

Applied per relation, so each correlation relation is rewired within itself and
every node keeps its degree exactly. The number of swaps equals the edge count
and the attempt limit is twenty times that.

## D.6 The Candidate Rule

Condensed from `rule` in `scripts/copheemap/paired_v3.py`, used for all three
Experiment 2 models. Discussed in Section 4.10.3.

```python
ra, na = real.abs(), nulls.abs()                 # one row per kinase, one column per null
sd = na.std(axis=1, ddof=1)
null_max = na.max(axis=1)
margin = ra - null_max                           # effect size, selects nothing
beats_all = ra > null_max
z = np.where(sd.fillna(0) > 0, (ra - na.mean(axis=1)) / sd.where(sd > 0), np.nan)
p = stats.norm.sf(z)                             # one-sided
degenerate = ~(sd.fillna(0) > 0)                 # held out of the Holm family
holm_z[ok] = holm(p[ok])
candidate = beats_all & (holm_z < 0.05)
```

# APPENDIX E: RUN NOTES

## E.1 Hardware

Every result in this thesis was produced on one Windows 10 workstation with
15.9 GiB of physical memory. No high-performance computing cluster was used
for any reported result.

## E.2 Measured Runtimes

**Table E.1.** Measured runtimes.

| Operation | Time |
|---|---|
| spectral leave-one-out, 6,909 trials | about 62 min per run |
| node2vec leave-one-out, 6,909 trials | 357 to 378 min per run, 3.1 to 3.3 s per trial |
| Experiment 1 predict-all sweep, 12 combinations | roughly 30 min in total, approximate, from a development run |
| Experiment 2 graph build | 2.6 min |
| embedding-feature model, real, seed control and 50 nulls with the Residual2Vec runs | 12.2 h |
| motif-augmented model, 52 runs | 6.0 h |
| pair-only model, 52 runs | 3.85 h, 3.3 to 5.1 min per run |
| Residual2Vec matrix factorization, one embedding | 143 to 191 s |

The leave-one-out cost is dominated by the trial loop and not by the
embedding, which is fitted once per run. The Experiment 2 cost is set by the
two embeddings and two fits per run: the pair-only model trains on its three
features in about 7 seconds per graph, against about 19 seconds for the embedding-feature model (16 to 47 seconds over its runs) and a median of 94 seconds for the motif-augmented model (48 to 247 seconds over 104 fits).

## E.3 Memory

Each Experiment 2 run scores 3,902,249 pairs per graph, which at the 128
embedding features would need about 4 GB at once, so the scoring is built and
discarded in chunks of 500 sites. The pair-only runs peaked at 2.03 GiB. The
Residual2Vec matrix factorization on the stored residual matrix needs a single
3.93 GiB array and runs out of memory, which is why the matrix-free form of
Section 4.12.2 was written; that form peaks at 2.14 GiB.

# APPENDIX F: SUPPORTING TABLES FOR EXPERIMENT 1

The detailed tables behind the four Experiment 1 controls. Each is referenced
from the section of Chapter V that reports its headline number.

**Table F.1.** All ten paired contrasts in the four-network family, over the
6,894 rankable trials, Holm-corrected. Reported in Section 5.1.

| Contrast | Median A | Median B | Paired diff | Rank-biserial | p (Holm) |
|---|---|---|---|---|---|
| Generic vs Control, node2vec | 188.0 | 166.5 | 16.0 | +0.175 | 5.53e-36 |
| Generic vs Cancer, node2vec | 188.0 | 174.0 | 2.0 | +0.037 | 0.0085 |
| Generic vs Liver FC, node2vec | 188.0 | 165.0 | 7.0 | +0.249 | 3.21e-70 |
| Generic vs Control, spectral | 79.0 | 74.0 | 6.0 | +0.391 | 1.95e-172 |
| Generic vs Cancer, spectral | 79.0 | 74.0 | 6.0 | +0.380 | 6.77e-163 |
| Generic vs Liver FC, spectral | 79.0 | 74.0 | 6.0 | +0.380 | 1.40e-162 |
| Generic node2vec vs Generic spectral | 188.0 | 79.0 | 81.5 | +0.508 | 1.08e-291 |
| Control node2vec vs Control spectral | 166.5 | 74.0 | 73.0 | +0.626 | 0.0 |
| Cancer node2vec vs Cancer spectral | 174.0 | 74.0 | 92.0 | +0.640 | 0.0 |
| Liver FC node2vec vs Liver FC spectral | 165.0 | 74.0 | 67.0 | +0.583 | 0.0 |

**Table F.2.** The seed control. Node2vec refitted under seeds 42, 7 and 13,
with the context contrast placed beside the seed contrasts. Reported in
Section 5.2.

| Family | Contrast | Median A | Median B | Paired diff | Rank-biserial |
|---|---|---|---|---|---|
| context effect | Generic seed 42 vs Liver FC seed 42 | 188.0 | 165.0 | 7.0 | **+0.249** |
| seed noise | Generic seed 42 vs Generic seed 13 | 188.0 | 148.0 | 17.0 | **+0.373** |
| seed noise | Generic seed 42 vs Generic seed 7 | 188.0 | 177.0 | 4.0 | +0.071 |
| seed noise | Liver FC seed 42 vs seed 13 | 165.0 | 153.0 | -3.0 | -0.020 |
| seed noise | Liver FC seed 42 vs seed 7 | 165.0 | 157.0 | 8.0 | +0.117 |

**Table F.3.** Median adjusted rank by substrate-count category under the
generic network, the degree-preserving null and the real liver network.
Counts are LOO trials, not kinases. Reported in Section 5.3.

| Category | trials | Generic | Null | Liver FC |
|---|---|---|---|---|
| rich | 5,872 | 69.0 | **53.0** | **53.0** |
| average | 824 | 209.0 | **212.0** | **212.0** |
| poor | 198 | 231.0 | **272.5** | **272.5** |

**Table F.4.** Variance decomposition of within-site rank. Reported in
Section 5.4.

| Embedding | Network | Sites | eta squared | Median per-kinase rank SD | Kinases with SD at most 1 |
|---|---|---|---|---|---|
| spectral | Generic | 391 | 0.9886 | 4.93 | 6.0% |
| spectral | Control | 3,228 | **0.9997** | **1.05** | 48.2% |
| spectral | Liver FC | 3,228 | **0.9997** | **1.18** | 42.2% |
| node2vec | Generic | 391 | 0.9879 | 10.20 | 2.4% |
| node2vec | Control | 3,228 | 0.9903 | 9.08 | 3.4% |
| node2vec | Liver FC | 3,228 | 0.9920 | 8.20 | 3.9% |

**Table F.5.** The popularity baseline paired against each model over the
same trials. All four reach a Holm-adjusted p of zero to machine precision.
Reported in Section 5.5.

| Contrast | Median A | Median B | Rank-biserial | Baseline wins | Model wins |
|---|---|---|---|---|---|
| Popularity vs Generic spectral | 25.0 | 79.0 | **-0.758** | 5,775 | 949 |
| Popularity vs Liver FC spectral | 25.0 | 74.0 | **-0.686** | 5,271 | 1,513 |
| Popularity vs Generic node2vec | 25.0 | 174.3 | -0.873 | 6,159 | 734 |
| Popularity vs Liver FC node2vec | 25.0 | 158.3 | -0.863 | 6,039 | 847 |

**Table F.6.** Mean within-site rank regressed on embedding-graph degree and
on substrate count. Reported in Section 5.6.

| Network | Embedding | Degree rho | Degree R squared | Substrate-count rho | Median rank SD |
|---|---|---|---|---|---|
| generic | spectral | -0.9387 | 0.8546 | -0.3272 | 4.93 |
| control | spectral | **-0.9995** | **0.9707** | -0.4382 | 1.05 |
| liver FC | spectral | **-0.9973** | 0.9669 | -0.4483 | 1.18 |
| generic | node2vec | -0.3206 | 0.1070 | -0.0285 | 10.20 |
| control | node2vec | -0.4362 | 0.1949 | -0.1227 | 9.08 |
| liver FC | node2vec | -0.3594 | 0.1354 | -0.1788 | 8.20 |

**Table F.7.** Site-embedding commonality, spectral gap, component count and
sites retained under six correlation-edge variants. Reported in Section 5.6.1
and carried forward in Section 7.3.

| Variant | Site commonality | Spectral gap | Components | Sites kept |
|---|---|---|---|---|
| current, 80th percentile | 0.8882 | 3.68e-03 | 122 | 3,228 |
| FDR below 0.05 | 0.8462 | 3.93e-03 | 122 | 3,228 |
| at least 12 channels in common | 0.2244 | 5.53e-03 | 338 | 3,228 |
| **top 25% by absolute r** | **0.3685** | **8.08e-03** | 127 | **3,228** |
| all 18 channels | 0.1622 | 1.14e-02 | 667 | 2,529 |
| no correlation edges | 0.0588 | 3.02e-02 | 998 | **1,860** |

# APPENDIX G: DATA PROVENANCE

Every figure and every numbered table in this thesis, with the file its
numbers come from and the script that produced them. Paths are relative to the
repository root and the interpreter is the one in Appendix A.1.

## G.1 Figures

The Experiment 1 figures are produced by `thesis/figures/make_figures.py` and
the Experiment 2 figures by `thesis/figures/make_figures_exp2.py`, which the
first calls for those figure numbers. Each writes the PNG and, where the figure
is drawn from data, a CSV of the plotted values beside it.

**Table G.1.** Sources of the figures.

| Figure | Source file | Produced by |
|---|---|---|
| 3.1 | `outputs_v3/graph/copheemap_edges.csv.gz`, relation counts | `make_figures.py`, `fig_3_1_schema` |
| 3.2 | `outputs_v3/figures/cophos_distribution.png` and its bins | `scripts/copheemap/cophos_distribution_v3.py` |
| 3.3 | `outputs_v3/graph/copheemap_{nodes,edges}.csv.gz` | `thesis/analysis/copheemap_audit.py` |
| 4.1 | the design of Chapter IV; counts as in `outputs_v3/graph/copheemap_meta.json` and `thesis/analysis/out/heldout_cv_summary.csv` | `make_figures.py`, `fig_4_1_pipeline` |
| 4.2 | `thesis/analysis/out/spectral_repair_build_a.csv`, `thesis/figures/fig_4_2_seedcorr.csv` | `make_figures.py`, `fig_4_3_seedcorr` |
| 4.3 | `outputs_v4/smoke/smoke_stats.json`, eigenvalues | `make_figures_exp2.py`, `fig_4_3_spectrum` |
| 5.1 | `outputs_prediction/liver_multi_kinase_spectral/results.csv.gz` and `thesis/analysis/out/null/null_spectral_seed1_results.csv.gz` | `make_figures.py`, `fig_5_1_null_vs_real` |
| 5.2 | `thesis/analysis/out/relational_only/degree_rank_{network}_{embedding}.csv` | `make_figures.py`, `fig_5_2_rank_sd` |
| 5.3 | `thesis/analysis/out/popularity_baseline_trials.csv.gz` and the four model result files | `make_figures.py`, `fig_5_3_popularity` |
| 5.4 | `thesis/analysis/out/relational_only/degree_rank_{network}_{embedding}.csv` | `make_figures.py`, `fig_5_4_degree_rank` |
| 5.5 | `outputs_v3/paired/paired_kinases.csv`, `outputs_v5/kinase_report.csv` | `make_figures_exp2.py`, `fig_5_5_pct_improved` |
| 5.6 | `outputs_v5/kinase_report.csv` | `make_figures_exp2.py`, `fig_5_6_margins` |
| 5.7 | `outputs_v3/figures/activity_v1_v2.png` | `scripts/copheemap/activity_figure_v3.py` |

## G.2 Tables

**Table G.2.** Sources of the tables.

| Table | Source file | Produced by |
|---|---|---|
| 3.1, 3.2 | `outputs/{nodes,edges}.csv.gz`, `outputs/Liver_network_edges.csv.gz` | `thesis/analysis/graph_protein_audit.py` |
| 3.3 | the files of `data/raw/`, the liver workbook, the CoPheeMap archive, the UniProt proteome | counted directly |
| 3.4 | the CoPheeMap archive | `scripts/copheemap/preprocess_copheemap.py` |
| 3.5 | the UniProt mapping report | `scripts/copheemap/map_sites_uniprot.py` |
| 3.6, 3.9 to 3.11 | `thesis/analysis/out/copheemap_audit.txt` | `thesis/analysis/copheemap_audit.py` |
| 3.7 | `outputs_v3/graph/copheemap_meta.json` | `src/graph/build_copheemap_network.py` |
| 3.8 | `outputs_v3/edge_rules/edge_rule_table.csv` | `scripts/copheemap/edge_rule_table.py` |
| 4.1 | `thesis/analysis/out/spectral_repair_build_a.txt`, measured from `outputs/rebuild_edges.csv.gz` (untracked, not under version control; md5 `8994ff2cd551bdaf5228143172d5412a`); `thesis/figures/fig_4_2_seedcorr.csv` | `thesis/analysis/spectral_repair_build_a.py`, `make_figures.py` |
| 4.2, 4.3 | none; the designs of Chapter IV | written in place |
| 5.1 to 5.4 | the Experiment 1 outputs of Appendix A.4 | see Appendix A.4 |
| 5.5 | `outputs_v3/strict50/`, `outputs_v4/after_rank_shift_v3graph/after_v4.txt`, `outputs_v5/after_v5/after_v5.txt` | `after_v4.py`, `after_v5.py` |
| 5.6, B.3 | `thesis/analysis/out/heldout_cv_summary.csv` | `thesis/analysis/heldout_cv.py` |
| 5.7, B.1 | `thesis/analysis/out/v5_candidates.csv` | `thesis/analysis/v5_tables.py` |
| 5.8 | `outputs_v3/paired/report.txt`, `outputs_v4/after_rank_shift_v3graph/after_v4.txt`, `outputs_v5/after_v5/after_v5.txt` | `paired_v3.py`, `after_v4.py`, `after_v5.py` |
| 5.9 | the same three reports and `after_v4_extra.txt` | as above |
| 5.10, B.2 | `thesis/analysis/out/v5_focus_sites.csv` | `thesis/analysis/v5_tables.py` |
| 5.11 | `outputs_v4/smoke/smoke_report.txt` | `scripts/copheemap/smoke_v4.py` |
| 5.12 | `outputs_v3/after_v3b/after_v3b.txt`, `outputs_v3/r2v_mf/r2v_mf_audit.txt` | `after_v3b.py`, `run_rank_shift --embedding r2v_mf` |
| 5.13, 5.14 | the tables above, as cited in each row | see Appendix A.4 and A.5 |
| C.1 | `outputs_v3/diffsites/diffsites_report.txt`, `outputs_v3/diffsites/paired_report.txt` | `diffsites_v3.py`, `paired_check_v3.py` |
| E.1 | the run logs in `thesis/analysis/out/logs/`, `thesis/analysis/out/null/run_spectral.log`, `outputs_v3/logs/`, `outputs_v4/logs/`, `outputs_v5/logs/` | the overnight scripts |
| F.1 | `thesis/analysis/out/stat_tests_trial_level.csv` | `thesis/analysis/stat_tests.py` |
| F.2 | `thesis/analysis/out/seedvar_compare.csv` | `thesis/analysis/seedvar_compare.py` |
| F.3 | `thesis/analysis/out/null_compare.csv` | `thesis/analysis/null_compare.py` |
| F.4 | `thesis/analysis/out/site_dependence.csv` | `thesis/analysis/site_dependence.py` |
| F.5 | `thesis/analysis/out/popularity_baseline_tests.csv` | `thesis/analysis/popularity_baseline.py` |
| F.6 | `thesis/analysis/out/relational_only/degree_rank_{network}_{embedding}.csv` | `thesis/analysis/degree_rank.py` |
| F.7 | `thesis/analysis/out/relational_only/corr_edge_variants.txt` | `thesis/analysis/corr_edge_variants.py --k 96` |

## G.3 Raw Inputs

The file behind each row of Table 3.3, as the file was received.

**Table G.3.** Raw inputs.

| Source | File | Release |
|---|---|---|
| PhosphoSitePlus | `Kinase_Substrate_Dataset.tsv` | as supplied |
| DEPOD | `PPase_protSubtrates_201903.xls` | 201903, from `https://depod.zellbiologie.uni-bonn.de/download.php` |
| MSigDB | `MsigDB.txt` | a curated-collection export held by the laboratory of Dr. Marzieh Ayati; the release was not recorded. Section 3.3 gives the evidence for the collection |
| PTMsigDB | `PTMsigDB.txt` | as supplied |
| STRING, interactions | `high_confidence_score.csv` | filtered above the 700 confidence cutoff |
| STRING, protein info | `9606.protein.info.v12.5.txt.gz` | 12.5 |
| STRING, aliases | `9606.protein.aliases.v12.5.txt.gz` | 12.5 |
| PTMcode2 | `PTMcode2_associations_between_proteins.txt.gz` | as supplied, not enabled |
| Liver proteomics workbook | `LiverCancer_ProtExp_Phospho_casecntrl.xlsx` | 18 tumor and 18 adjacent non-tumor samples, provided, selected and preprocessed by Dr. Marzieh Ayati before this work began and identified by Dr. Ayati as a subset of Gao et al. (2019) |
| CoPheeMap HCC | `copheemap_hcc.tar.gz` | Zenodo record 10.5281/zenodo.14553766, md5 `6b67ac84db568b9fc6b77950d7f06a70` |
| UniProt reference proteome | UP000005640, canonical sequences and Ensembl mapping | release 2026_03; domain table release 2026_04 |
| Kinase Library | the `kinase-library` package | 1.8.0 |

The curated sources sit in `data/raw/`, the workbook in `data/liver/` and the
CoPheeMap and UniProt files in `data/processed/copheemap/`.

# APPENDIX H: SUPPORTING DETAIL MOVED FROM CHAPTER V

Three sections of Chapter V are given here in full. The body keeps the finding
of each and points here for the counts behind it. Nothing in this appendix is
a new measurement.

## H.1 Kinase Expression

Of the 299 ranked kinases, 262 are identified in the coverage-filtered protein
table, and 219 of them differ between tumor and normal at a
Benjamini-Hochberg adjusted p below 0.05, 113 up and 106 down. In the RNA-seq
table 294 are identified and 235 differ, 127 up and 108 down. Protein and RNA
fold changes agree, at a Spearman correlation of 0.753 over the 257 kinases
measured in both. Of the kinases with measured phosphosites of their own, 206
kinases with 597 sites, 188 have at least one site that differs. With about
155 samples per group most measured genes differ, so expression separates
little.

Among the 23 candidates, protein is measured for 19, of which 18 differ, and
RNA for all 23, of which 19 differ. Expression is a condition for a kinase's
activity to change and does not show that it did, so these figures say that
the candidates are expressed and regulated in this cohort and nothing more.

## H.2 Non-Catalytic Kinases

Twenty-eight of the 435 candidate kinases are flagged non-catalytic (Section
4.10.6). Among the pair-only candidates only FAM20C is flagged, and FAM20C is a
genuine protein kinase that the rule marks only for a missing domain
annotation. The ablations are more exposed: 7 of the 60 embedding-feature
candidates are flagged, BCR, BLVRA, KHK, PCK1, PIK3R1, PRKAG2 and STK19, and
both motif-augmented candidates that gain relevance in tumor, TGM2 and PHKA1,
are. The pair-only model's motif-missing feature contributes here: 56 of the
299 ranked kinases have no Kinase Library matrix, 30 of them flagged catalytic and 26 not, and the negative weight on the missing indicator demotes all of them at every site.

## H.3 Alternatives Not Adopted

**Pathway nodes.** Replacing the pathway cliques by pathway nodes (Section
4.12.1) was tested on 500 measured sites of the cancer graph, of which 56 known
pairs fall among the 299 ranked kinases.

**Table H.1.** Pathway nodes against pathway cliques on 500 measured sites of
the cancer graph.

| Features | Pathway encoding | Distinct kinases in any top 10 | Median rank of known pairs | Known pairs in top 10 | Known pairs in top 20 |
|---|---|---|---|---|---|
| embedding features | cliques | 18 | 55.0 | 4 | 15 |
| embedding features | pathway nodes | 11 | 59.5 | 6 | 9 |
| embedding and motif features | cliques | 63 | 23.0 | 13 | 25 |
| embedding and motif features | pathway nodes | 38 | 26.0 | 2 | 20 |

Pathway nodes made the ranking less site-specific under both feature sets, and
with the motif feature they also worsened the recovery of known pairs. Under
pathway nodes alone the same phosphoinositide 3-kinase and MAP kinase hubs,
PIK3CA, PIK3R1, MAPK3, MAPK1 and SRC among them, fill the top 10 of the focus
sites. Pathway cliques were therefore kept.

**Residual2Vec.** Both forms of Residual2Vec (Section 4.12.2) failed the seed
control, so neither could be used for the comparison.

**Table H.2.** The seed control for the spectral embedding and for Residual2Vec: the healthy graph embedded twice under seeds 42 and 7. Shifts here are unpaired: the difference between a kinase's two median ranks. This is why the spectral row, which is the embedding-feature model, shows 15 where the paired measure of Table 5.9 shows 12.

| Embedding | Kinases | Seed control: kinases flagged | Seed control: median absolute shift | Healthy against cancer: median absolute shift |
|---|---|---|---|---|
| spectral | 299 | 0 | 0 | 15 |
| Residual2Vec, stochastic gradient | 299 | 299 | 65 | 80 |
| Residual2Vec, stochastic gradient | 432 | 432 | 102 | 110 |
| Residual2Vec, matrix factorization | 432 | 432 | 42 | not run |

Rerunning the stochastic-gradient form on the same graph moves a kinase's
median rank by 65 ranks against 80 between the healthy and the cancer graph, so
a tumor shift cannot be told apart from rerunning the same graph; under the
candidate rule with twenty nulls it gives 14 kinases that beat every null and
no candidate. The matrix-factorization form is more stable, at a median seed
shift of 42, but its ranks under the two seeds correlate at a Spearman
coefficient of only 0.716 and agree exactly for 1.4% of pairs. The remaining
seed dependence comes from the block approximation, whose blocks are refitted
for every graph, so fixing its seed would not remove it from a comparison
between two graphs. The healthy-versus-cancer comparison and its nulls were
therefore not run with it.
