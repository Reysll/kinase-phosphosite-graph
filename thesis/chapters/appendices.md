# APPENDICES

Seven appendices. A gives the command that reproduces every result, with the
commit the artifact was produced at. B gives the full candidate shortlist. C
describes the differential phosphosite deliverable. D lists the code that
implements the decisions discussed in Chapters III and IV. E records the
hardware and the measured runtimes. F holds the detailed tables behind Chapter
V Part A. G records, for every figure and every numbered table, the file its
numbers come from and the script that produced them.

Tables, figures and code listings in these appendices are set at 10 point.

---

# APPENDIX A: REPRODUCIBILITY

## A.1 Environment

| Item | Value |
|---|---|
| interpreter | `.venv312/Scripts/python`, CPython 3.12.10, MSC v.1943, 64-bit |
| platform | Windows 10 build 19045, single workstation |
| physical memory | 15.9 GiB |
| repository HEAD at the time of writing | `3326851` |
| R, used only by Test 1 | R 4.6.2, per-user install, not on `PATH` |

<!-- source: measured 2026-11-03 via sys.version and platform.platform() -->

Every command below is run from the repository root with that interpreter. The
bare `python` on this machine is a different installation and lacks the
dependencies.

Test 1 is the one result not produced by that interpreter. RokaiXplorer v1.0.0
was cloned from its public repository, its dependencies installed by the
`install_dependencies.R` that it ships, and the application launched with
`shiny::runApp` under R 4.6.2 on this same workstation, served on the local
loopback address. Running it locally matters for reproducibility: the version is pinned to a
checkout and not to whatever a public deployment serves on a given day. Its two inputs and its
settings are recorded in Section A.5 and Section 4.9.1.

Two of the raw inputs, the STRING interaction table and the STRING aliases
file, are excluded from version control because of their size, so a fresh
checkout must download them again before the graph can be built. Their release
is recorded in Section 3.3.

## A.2 Graph Construction

| Result | Command | Commit |
|---|---|---|
| rebuilt graphs, union node set | `python -m src.graph.rebuild_network --node-set union --expand-ppase-multisite` | `58ec4be` |
| rebuilt graphs, strict node set | `python -m src.graph.rebuild_network --node-set strict --expand-ppase-multisite` | `58ec4be` |
| byte-identical rebuild check | the union command a second time with `--out-nodes`/`--out-edges` redirected | `418a205` |
| STRING identifier map swap | `src/core/gene_symbols.py`, exercised by the build | `d35c35e` |
| symbol normalization report | the build's own stdout, plus `outputs/rebuild_union_meta.json` | `4787ae9` |

The build writes `outputs/rebuild_union_meta.json`, which records the node set,
the options in force, every relation count, a read audit of every file opened
and a git commit hash. Both builds recorded `58ec4bec...-dirty`. The marker
appears because the build writes this metadata file into the tracked tree as it
runs, so running a build dirties the checkout as a side effect; the graph is
the product of that revision. The byte-identical node and edge files, whose
checksums Section 3.9.3 gives, are the reproducibility evidence.

## A.3 Audit

| Result | Command |
|---|---|
| audit of the rebuilt graph, Section 3.9.1 | `python -m thesis.analysis.graph_protein_audit --out thesis/analysis/out/graph_protein_audit_rebuild.txt` |
| audit of the Experiment 1 networks, Section 3.7 | the same script, output `graph_protein_audit.txt` |

## A.4 The Validation Suite of Part A

Each of these is read-only with respect to `src/`, `src_prediction/`, `data/`
and `outputs/`, and writes only into `thesis/analysis/out/`.

| Result | Section | Command |
|---|---|---|
| trial-level and kinase-level significance | 5.1 | `python -m thesis.analysis.stat_tests` |
| network similarity under spectral | 5.1.3 | `python -m thesis.analysis.tier1_analyses` |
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
| the repair measured | 5.6.1 | `python -m thesis.analysis.spectral_fix` |
| embedding geometry | 5.6.1 | `python -m thesis.analysis.embedding_geometry` |
| correlation threshold variants | 5.6.1 | `python -m thesis.analysis.corr_edge_variants --k 96` |
| negative sampling audit | 5.7 | `python -m thesis.analysis.negative_sampling_audit` |
| random-negative rerun | 5.7 | `python -m thesis.analysis.random_negatives --mode loo --network <net> --seed <n>`, then `python -m thesis.analysis.randneg_compare` |
| KSEA two-tailed | 5.18 | `python -m thesis.analysis.ksea_twotailed` |
| KSEA against ranking overlap | 5.18 | `python -m thesis.analysis.ksea_ranking_overlap` |
| differential phosphosites | 5.19 | `python -m thesis.analysis.differential_sites` |
| normalization check | 5.19 | `python -m thesis.analysis.check_normalization` |
| differential limitations | 5.19 | `python -m thesis.analysis.diffsites_limitations` |
| integrity across the eight runs | 5.1 | `python -m thesis.analysis.verify_tests` |

The eight leave-one-out runs these analyses consume were produced at two
commits, recorded per file in
`thesis/analysis/out/stat_tests_provenance.csv`: the four node2vec runs at
`2d72316` and the four spectral runs at `70ae35a`.

## A.5 The Three Tests

| Result | Section | Command | Commit |
|---|---|---|---|
| Test 1 input preparation | 5.12 | `python -m src_prediction.runners.run_rokai_prep` | writes `scripts/rokai/data/mapping_report.txt` |
| Test 1 result | 5.12 | RokaiXplorer v1.0.0, run as a local Shiny application, settings in Section 4.9.1 | not scriptable |
| Test 2 filters | 5.13 | `python -m src_prediction.runners.run_kinase_filters` | |
| Test 2 per-gene lookup | 5.16 | `python -m thesis.analysis.test2_lookup` | `6c922c7` |
| Test 3, 150 sites, six runs | 5.14.2 | `powershell -File thesis/analysis/run_test3.ps1` | `ed995f1` |
| Test 3, 20 nulls at 150 sites | 5.14.3 | `powershell -File thesis/analysis/run_test3_nulls.ps1 -Nulls 20` | `abd585e` |
| Test 3, all sites | 5.14.4 | `powershell -File thesis/analysis/run_test3_allsites.ps1 -Nulls 20` | `a03f24b` |
| Test 3 null analysis | 5.14.3 | `python -m thesis.analysis.test3_null_fdr` | `a74b46f` |
| Test 3 selection rule and shortlist | 5.14.5 | `python -m thesis.analysis.test3_candidates` | `7033638`, `505f535` |
| substrate overlap | 5.17 | `python -m thesis.analysis.test3_substrate_overlap` | `eec6aa3` |
| SQSTM1 per-sample analysis | 5.15 | `python -m thesis.analysis.sqstm1_lead_site` | `e3d11c0` |

A single Test 3 run is driven directly by
`python -m src_prediction.runners.run_rank_shift`, with `--all-sites` or
`--max-sites N`, `--embedding spectral`, `--seed-control` or `--null-model
--null-seed N`, and `--site-chunk-size 500`. The chunking that makes the
all-sites pass fit in memory landed at `ced3764`.

## A.6 Regenerating the Candidate List

`thesis/analysis/test3_candidates.py` holds no state and starts no runs, so it
is the script to rerun when an input changes. It prints the number of null
files it read in its header, so its output always states what it was computed
from. Rerun it when more nulls finish, when RokaiXplorer is rerun, or when the
KSEA or filter tables are rebuilt. A null sweep writing into the directory
while the script runs is handled and not fatal: an unreadable file is
skipped and named in a warning, and the null count in the header will be lower
than expected.

---

# APPENDIX B: THE FULL CANDIDATE SHORTLIST

The shortlist holds 62 candidates at a margin of 20 ranks or more over the
null maximum in both
site sets, sorted by three-way agreement and then by margin. Ranks, shift and
null maximum are from the all-sites run. `Excess` is the smaller of the two
site sets' margins. Source:
`thesis/analysis/out/test3_candidates_shortlist.csv`.

All-sites margins were computed against **twenty** null draws, as were the
150-site margins. They remain upper bounds in principle, because a maximum
over further draws can only rise; see Section 5.14.4.

:::landscape

| Kinase | Healthy | Cancer | Shift | Null max | Excess | Direction | Ph det | KSEA | KSEA p | Rokai | Rokai FDR | All 3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| AKT3 | 131 | 293 | 162 | 42 | 120 | lost | no | -1.06 | 2.4e-01 | -0.09 | 1.8e-01 | yes |
| PRKCE | 143 | 258 | 115 | 32 | 81 | lost | yes | -2.22 | 5.0e-02 | -0.20 | 6.6e-06 | yes |
| AKT2 | 82 | 183 | 101 | 35 | 66 | lost | no | -1.14 | 2.3e-01 | -0.13 | 1.8e-02 | yes |
| PRKCQ | 80 | 132 | 52 | 9 | 43 | lost | no | -1.11 | 2.3e-01 | -0.30 | 2.3e-04 | yes |
| CDKL5 | 290 | 122 | -168 | 138 | 29 | gained | no | 5.45 | 5.2e-07 | 0.60 | 9.6e-06 | yes |
| PAK1 | 63 | 102 | 39 | 18 | 21 | lost | yes | -3.18 | 5.9e-03 | -0.31 | 1.1e-14 | yes |
| PRKCI | 305 | 333 | 28 | 6 | 21 | lost | yes | -1.02 | 2.5e-01 | -0.35 | 7.4e-03 | yes |
| GSK3A | 100 | 281 | 181 | 32 | 148 | lost | yes | - | - | -0.44 | 6.7e-03 | incomplete |
| MAP2K2 | 85 | 279 | 194 | 57 | 137 | lost | yes | - | - | -0.20 | 2.3e-02 | incomplete |
| GAK | 330 | 160 | -170 | 69 | 100 | gained | yes | - | - | - | - | incomplete |
| PIK3CA | 177 | 270 | 93 | 6 | 86 | lost | no | - | - | - | - | incomplete |
| MAP3K8 | 138 | 234 | 96 | 16 | 80 | lost | yes | - | - | - | - | incomplete |
| PRKCB | 116 | 294 | 178 | 101 | 76 | lost | no | - | - | -0.07 | 3.9e-01 | incomplete |
| MAP2K1 | 85 | 188 | 103 | 46 | 57 | lost | no | - | - | -0.20 | 2.3e-02 | incomplete |
| PRKCH | 293 | 355 | 62 | 7 | 55 | lost | no | - | - | - | - | incomplete |
| EPHB2 | 199 | 281 | 82 | 29 | 53 | lost | no | - | - | - | - | incomplete |
| FGFR3 | 243 | 180 | -63 | 13 | 50 | gained | no | - | - | - | - | incomplete |
| PINK1 | 334 | 251 | -83 | 35 | 48 | gained | no | - | - | - | - | incomplete |
| GRK2 | 370 | 299 | -71 | 24 | 47 | gained | yes | - | - | - | - | incomplete |
| PRKCG | 262 | 351 | 89 | 45 | 44 | lost | no | - | - | -0.48 | 6.7e-06 | incomplete |
| CDK16 | 279 | 234 | -45 | 1 | 43 | gained | no | - | - | - | - | incomplete |
| PRKD2 | 136 | 293 | 157 | 113 | 42 | lost | yes | - | - | -0.14 | 1.8e-01 | incomplete |
| CSNK1G1 | 277 | 228 | -49 | 7 | 41 | gained | no | - | - | - | - | incomplete |
| PBK | 205 | 161 | -44 | 5 | 39 | gained | no | - | - | - | - | incomplete |
| PIK3CD | 198 | 272 | 74 | 36 | 38 | lost | no | - | - | - | - | incomplete |
| CDC42BPA | 247 | 200 | -47 | 10 | 37 | gained | yes | - | - | - | - | incomplete |
| ULK2 | 333 | 257 | -76 | 39 | 36 | gained | no | - | - | - | - | incomplete |
| FES | 266 | 363 | 97 | 61 | 36 | lost | no | - | - | - | - | incomplete |
| PIK3CG | 119 | 156 | 37 | 2 | 34 | lost | no | - | - | - | - | incomplete |
| MAP3K4 | 169 | 127 | -42 | 9 | 33 | gained | yes | - | - | - | - | incomplete |
| CSNK1G2 | 322 | 241 | -81 | 49 | 32 | gained | no | - | - | - | - | incomplete |
| EIF2AK3 | 160 | 121 | -39 | 6 | 32 | gained | no | - | - | - | - | incomplete |
| ROCK2 | 327 | 402 | 75 | 41 | 32 | lost | yes | - | - | - | - | incomplete |
| LIMK1 | 170 | 217 | 47 | 10 | 32 | lost | no | - | - | - | - | incomplete |
| MAP3K11 | 220 | 268 | 48 | 15 | 32 | lost | yes | - | - | - | - | incomplete |
| TLK1 | 277 | 134 | -143 | 113 | 29 | gained | yes | - | - | - | - | incomplete |
| STK38 | 270 | 202 | -68 | 39 | 29 | gained | no | - | - | - | - | incomplete |
| CDC42BPB | 268 | 231 | -37 | 7 | 29 | gained | yes | - | - | - | - | incomplete |
| MAP2K7 | 55 | 84 | 29 | 0 | 29 | lost | no | - | - | - | - | incomplete |
| PIK3C3 | 214 | 140 | -74 | 46 | 28 | gained | no | - | - | - | - | incomplete |
| PIK3CB | 87 | 144 | 57 | 29 | 28 | lost | no | - | - | - | - | incomplete |
| TNK1 | 154 | 122 | -32 | 3 | 27 | gained | yes | - | - | - | - | incomplete |
| ZAP70 | 47 | 89 | 42 | 17 | 25 | lost | no | - | - | - | - | incomplete |
| DYRK1B | 356 | 303 | -53 | 29 | 24 | gained | yes | - | - | - | - | incomplete |
| MAP3K6 | 277 | 245 | -32 | 8 | 23 | gained | no | - | - | - | - | incomplete |
| STK19 | 356 | 331 | -25 | 1 | 23 | gained | no | - | - | - | - | incomplete |
| NEK9 | 397 | 354 | -43 | 19 | 23 | gained | yes | - | - | - | - | incomplete |
| HIPK3 | 269 | 326 | 57 | 34 | 23 | lost | no | - | - | - | - | incomplete |
| JMJD6 | 158 | 91 | -67 | 43 | 23 | gained | no | - | - | - | - | incomplete |
| CDK14 | 208 | 163 | -45 | 23 | 22 | gained | yes | - | - | - | - | incomplete |
| STK24 | 233 | 107 | -126 | 104 | 22 | gained | no | - | - | - | - | incomplete |
| ULK1 | 146 | 78 | -68 | 47 | 21 | gained | yes | - | - | - | - | incomplete |
| CLK4 | 160 | 125 | -35 | 13 | 21 | gained | no | - | - | - | - | incomplete |
| CDK10 | 294 | 214 | -80 | 59 | 21 | gained | no | - | - | - | - | incomplete |
| MAPK6 | 428 | 223 | -205 | 183 | 21 | gained | yes | - | - | - | - | incomplete |
| TTBK2 | 312 | 205 | -107 | 87 | 20 | gained | no | - | - | - | - | incomplete |
| PIK3C2A | 147 | 122 | -25 | 4 | 20 | gained | yes | - | - | - | - | incomplete |
| PRKAB1 | 385 | 351 | -34 | 12 | 20 | gained | yes | 0.37 | 4.5e-01 | -0.00 | 9.6e-01 | no |
| PDK2 | 226 | 185 | -41 | 1 | 38 | gained | no | - | - | -0.09 | 2.6e-01 | no |
| PRKD3 | 269 | 224 | -45 | 14 | 28 | gained | no | - | - | -0.14 | 1.8e-01 | no |
| PRKCZ | 189 | 374 | 185 | 52 | 131 | lost | no | 0.19 | 4.6e-01 | -0.20 | 1.4e-02 | no |
| MAPK13 | 144 | 169 | 25 | 4 | 21 | lost | no | 5.10 | 2.7e-06 | 0.25 | 3.2e-04 | no |

:::


**Reading the table.** Agreement does not require significance. Of the seven
kinases agreeing in all three tests, only PRKCE, PAK1 and CDKL5 have both
cross-references significant at 0.05. 52 of the 62 candidates are not
KSEA-scoreable at all, which reflects KSEA's substrate coverage and not
Test 3. And 0 of the 62 pass the protein expression sheet's identification
rule.

## B.2 Suppressed by the Real Pairing

A further 120 kinases have a real absolute shift at least 20 ranks **below**
their null
maximum in both site sets. They are not candidates and they are not noise: the
real cancer edges move them less than a degree-preserving rewiring of those
same edges does, which is a result about the pairing and is the per-kinase form
of the aggregate finding in Section 5.14.2. The full list is in
`thesis/analysis/out/test3_candidates.txt` under the heading SUPPRESSED BY REAL
PAIRING, and the five with the smallest margins are TSSK1B, MYO3A, MERTK,
PRKACA and PKMYT1.

---

# APPENDIX C: THE DIFFERENTIAL PHOSPHOSITE DELIVERABLE

The analysis in Section 5.19 is independent of the graph, the embeddings and
the model, which is why it is the output most likely to be usable by an
experimental collaborator.

| Quantity | Value |
|---|---|
| sites tested | 2,973 |
| significant at BH-FDR below 0.05 | **1,548** |
| up in tumor | 801 |
| down in tumor | 747 |
| on the shortlist | 659 |
| significant under Welch without a batch term | 939 |
| sites whose significance depends on modeling batch | **643, 21.6%** |

<!-- source: thesis/analysis/out/diffsites/diffsites.txt -->

The shortlist is `thesis/advisor_package/differential_shortlist.csv`, 659 rows,
with a one-page summary in the same directory. Three limitations apply to every
row and are restated here because the file will be read on its own: the dataset
records no channel-to-patient pairing so no test is paired, 0 of the 659 sites
have usable protein-level data so no change is protein-corrected, and the
phosphorylation sheet required per-channel median centering before testing
because its channel medians span a factor of 6.13.

---

# APPENDIX D: CODE LISTINGS

Five listings, each implementing a decision discussed in the body. Paths are
relative to the repository root.

## D.1 The Spectral Null-Space Repair

`src_prediction/embeddings/embedding_strategy.py`, in
`SpectralEmbeddingStrategy.fit`. Discussed in Section 4.2.3 and verified in
Section 5.10.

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
rather than exactly one. `n_null` is counted on the graph rather than taken
from an eigenvalue threshold, because the solver does not resolve the
degenerate eigenvalues to better than about 1e-6 even with the buffer.

## D.2 Pair Features

`src_prediction/data_prep/pair_features.py`. Discussed in Section 4.4.

```python
K = np.array([embeddings[k] for k in valid_kinases])
S = np.array([embeddings[s] for s in valid_sites])
features = np.hstack([K, S, np.abs(K - S), K * S])
```

The first block is constant for a given kinase across every site, which is the
per-kinase base rate discussed in Sections 4.4 and 6.2. The construction is
row-wise, which is why the chunking in Section 4.7.1 is bit-exact.

## D.3 The Negative Sampler

`src_prediction/data_prep/negative_sampling.py`. Discussed in Section 4.5 and
measured in Section 5.7.

```python
negatives = [k for k in candidate_kinase_ids if k not in true_kinases_for_site]

if max_negatives is not None:
    negatives = negatives[:max_negatives]
```

The slice is a head slice of an ordered list, not a sample, which is why 55 of
420 kinases supply every negative. The defect is documented and left in place
for comparability with the frozen trial set; the random-negative rerun that
measures its effect is a separate code path.

## D.4 The Degree-Preserving Null

`src_prediction/runners/run_rank_shift.py`, in `_degree_preserving_null`.
Discussed in Section 4.8.1.

```python
nx.double_edge_swap(g, nswap=n_edges, max_tries=n_edges * 20, seed=seed)
```

Applied per relation, so each correlation relation is rewired within itself and
every node keeps its degree exactly. The number of swaps equals the edge count
and the attempt limit is twenty times that.

## D.5 The Selection Rule

`thesis/analysis/test3_candidates.py`. Discussed in Section 4.9.3 and applied
in Section 5.14.5.

```python
df["direction"] = np.where(df["delta"] < 0, "gained", "lost")

# THE RULE. The margin is against the null maximum, so a degenerate null
# is judged on the same footing as any other rather than dropped.
df["excess"] = df["abs_delta"] - df["null_max"]
df["beats_all_nulls"] = df["abs_delta"] > df["null_max"]
```

and, combining the two site sets:

```python
df["beats_all"] = df["beats_all_nulls_150"] & df["beats_all_nulls_all"]
df["direction_agrees"] = df["direction_150"] == df["direction_all"]
# the smaller of the two margins, so a candidate clears the bar on both
df["excess_min"] = df[["excess_150", "excess_all"]].min(axis=1)
df["is_candidate"] = (
    df["beats_all"] & df["direction_agrees"] & (df["excess_min"] >= args.excess_min)
)
```

The margin is taken against the maximum and not the mean, which is what
makes the rule applicable to a degenerate null: with identical draws the
maximum equals the mean, and no kinase is excluded for lacking variance to
divide by.

---

# APPENDIX E: RUN NOTES

## E.1 Hardware

Every result in this thesis was produced on one Windows 10 workstation with
15.9 GiB of physical memory. No high-performance computing cluster was used
for any reported result. Cluster submission scripts exist in
`scripts/cluster/` and were written for an earlier plan; the runs they produced
were incomplete, timed out, and are excluded. No cluster run is reported as a
result anywhere in this thesis.

## E.2 Measured Runtimes

| Operation | Time |
|---|---|
| spectral leave-one-out, 6,909 trials | about 62 min per run |
| node2vec leave-one-out, 6,909 trials | 357 to 378 min per run, 3.1 to 3.3 s per trial |
| predict-all sweep, 12 combinations | about 30 min in total |
| Test 3 at 150 sites, six runs | 43.5 min |
| Test 3, 20 nulls at 150 sites | 93.7 min |
| Test 3 at all 14,930 sites, seven runs | 55 min |

The leave-one-out cost is dominated by the trial loop and not by the
embedding, which is fitted once per run. The Test 3 cost is the opposite: the
site count is nearly free, since scoring 150 sites takes 0.5 seconds, and the
work is the fixed cost of loading the graph, fitting the embedding and fitting
the model.

## E.3 Memory, and Why the Scoring Cache Is Chunked

The all-sites pass needs a feature matrix over 6,449,760 pairs, which is 6.2
GiB at 128 features and 12.3 GiB at 256, against 15.9 GiB of physical memory
that must also hold the graph, the embeddings, a 1.05 GB training matrix and a
six-million-row result frame. The concatenated embedding therefore does not fit
at all and the spectral one is uncomfortably tight, which is why the cache is
built, scored and discarded in chunks of 500 sites.

Measured peak working set is flat in the site count, 3.27 GiB at 150 sites,
3.26 at 2,000 and 3.32 at 6,000, because the peak is set by loading the
3-million-edge graph. The all-sites runs peaked between 3.41 and 3.72 GB.

---

# APPENDIX F: SUPPORTING TABLES FOR CHAPTER V PART A

The detailed tables behind the four controls. Each is referenced from the
section of Part A that reports its headline number.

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
and carried forward in Section 7.2.

| Variant | Site commonality | Spectral gap | Components | Sites kept |
|---|---|---|---|---|
| current, 80th percentile | 0.8882 | 3.68e-03 | 122 | 3,228 |
| FDR below 0.05 | 0.8462 | 3.93e-03 | 122 | 3,228 |
| at least 12 channels in common | 0.2244 | 5.53e-03 | 338 | 3,228 |
| **top 25% by absolute r** | **0.3685** | **8.08e-03** | 127 | **3,228** |
| all 18 channels | 0.1622 | 1.14e-02 | 667 | 2,529 |
| no correlation edges | 0.0588 | 3.02e-02 | 998 | **1,860** |

---

# APPENDIX G: DATA PROVENANCE

Every figure and every numbered table in this thesis, with the file its
numbers come from and the script that produced them. Paths are relative to the
repository root and the interpreter is the one in Appendix A.1.

## G.1 Figures

All twelve figures are produced by one script, `thesis/figures/make_figures.py`,
which writes both the PNG at 300 dpi and a CSV of the plotted values beside it.
The figure can therefore be checked against its own numbers without rerunning
the analysis.

| Figure | Source file | Produced by |
|---|---|---|
| 3.1 | none; drawn from the relation list of Table 3.6 | `make_figures.py`, `fig_3_1_schema` |
| 3.2 | `outputs/rebuild_union_edges.csv.gz` | `make_figures.py`, `fig_3_2_ncommon` |
| 3.3 | `outputs/rebuild_union_edges.csv.gz` | `make_figures.py`, `fig_3_3_components` |
| 4.1 | none; drawn from the design of Chapter IV | `make_figures.py`, `fig_4_1_pipeline` |
| 4.2 | `outputs/rebuild_union_edges.csv.gz`, healthy relations | `make_figures.py`, `fig_4_2_spectrum` |
| 4.3 | `outputs/rebuild_union_edges.csv.gz`, healthy relations | `make_figures.py`, `fig_4_3_seedcorr` |
| 5.1 | `outputs_prediction/liver_multi_kinase_spectral/results.csv.gz` and `thesis/analysis/out/null/null_spectral_seed1_results.csv.gz` | `make_figures.py`, `fig_5_1_null_vs_real` |
| 5.2 | `thesis/analysis/out/relational_only/degree_rank_{network}_{embedding}.csv` | `make_figures.py`, `fig_5_2_degree_rank` |
| 5.3 | `thesis/analysis/out/popularity_baseline_trials.csv.gz` and the four model result files | `make_figures.py`, `fig_5_3_popularity` |
| 5.4 | `thesis/analysis/out/relational_only/degree_rank_{network}_{embedding}.csv` | `make_figures.py`, `fig_5_4_rank_sd` |
| 5.5 | `thesis/analysis/out/test3_candidates.csv` | `make_figures.py`, `fig_5_5_test3_margins` |
| 5.6 | `data/liver/LiverCancer_ProtExp_Phospho_casecntrl.xlsx` | `make_figures.py`, `fig_5_6_sqstm1`, after `thesis/analysis/sqstm1_lead_site.py` |

## G.2 Tables

| Table | Source file | Produced by |
|---|---|---|
| 3.1 | the seven files of `data/raw/` and the liver workbook, as supplied | counted directly |
| 3.2 | `outputs/rebuild_strict_meta.json`, `outputs/rebuild_union_meta.json` | `src/graph/rebuild_network.py` |
| 3.3 | `outputs/rebuild_union_nodes.csv.gz` | `src/graph/rebuild_network.py` |
| 3.4 | `outputs/rebuild_union_meta.json` | `src/graph/rebuild_network.py` |
| 3.5 | `src/core/gene_symbols.py`, applied to the STRING protein set | `thesis/analysis/symbol_normalization_report.py` |
| 3.6 | `thesis/analysis/out/graph_protein_audit.txt` and `graph_protein_audit_rebuild.txt` | `thesis/analysis/graph_protein_audit.py` |
| 4.1 | `thesis/figures/fig_4_3_seedcorr.csv`, and the earlier build measured in place | `make_figures.py`, `fig_4_3_seedcorr` |
| 4.2 | none; the control definitions of Section 4.8 | written in place |
| 5.1 | the four control outputs named in Appendix A.4 | see Appendix A.4 |
| 5.2 | Chapter V Parts A to D, as cited in each row | see Appendix A.4 and A.5 |
| F.1 | `thesis/analysis/out/stat_tests_trial_level.csv` | `thesis/analysis/stat_tests.py` |
| F.2 | `thesis/analysis/out/seedvar_compare.csv` | `thesis/analysis/seedvar_compare.py` |
| F.3 | `thesis/analysis/out/null_compare.csv` | `thesis/analysis/null_compare.py` |
| F.4 | `thesis/analysis/out/site_dependence.csv` | `thesis/analysis/site_dependence.py` |
| F.5 | `thesis/analysis/out/popularity_baseline_tests.csv` | `thesis/analysis/popularity_baseline.py` |
| F.6 | `thesis/analysis/out/relational_only/degree_rank_{network}_{embedding}.csv` | `thesis/analysis/degree_rank.py` |
| F.7 | `thesis/analysis/out/relational_only/corr_edge_variants.txt` | `thesis/analysis/corr_edge_variants.py --k 96` |

## G.3 Raw Inputs

The file behind each row of Table 3.3, as the file was received. The two
STRING files are excluded from version control for their size, as Appendix A.1
notes.

| Source | File | Release |
|---|---|---|
| PhosphoSitePlus | `Kinase_Substrate_Dataset.tsv` | as supplied |
| DEPOD | `PPase_protSubtrates_201903.xls` | 201903, from `https://depod.zellbiologie.uni-bonn.de/download.php` |
| MSigDB | `MsigDB.txt` | a curated-collection export held by the research group; the release was not recorded and the file carries no version row. Section 3.3 gives the evidence for the collection |
| PTMsigDB | `PTMsigDB.txt` | as supplied |
| STRING, interactions | `high_confidence_score.csv` | filtered above the 700 confidence cutoff |
| STRING, protein info | `9606.protein.info.v12.5.txt.gz` | 12.5 |
| STRING, aliases | `9606.protein.aliases.v12.5.txt.gz` | 12.5 |
| PTMcode2 | `PTMcode2_associations_between_proteins.txt.gz` | as supplied, not enabled |
| Liver proteomics | `LiverCancer_ProtExp_Phospho_casecntrl.xlsx` | a processed subset of 18 tumor and 18 matched adjacent non-tumor samples from Gao et al. (2019), selected and preprocessed by Dr. Marzieh Ayati before this work began |

All nine sit in `data/raw/`, except the liver workbook, which sits in
`data/liver/`. The build reads nothing else: its own read audit, reported in
Section 3.9.3, lists every file opened.

The tables in Appendices B, C and F.1 to F.7 name their own source in the
regeneration commands of Appendix A, which also give the commit each artifact
was produced at.
