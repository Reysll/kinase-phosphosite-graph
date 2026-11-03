# Morning report, 2026-11-03

Written for you, covering the overnight work. Numbers only, with the
interpretation kept separate and marked as such.

Commits: `abd585e` (item 1), `ced3764` (item 2), `a03f24b` (item 3). No
Co-Authored-By lines.

---

## 1. The 20 spectral nulls

The sweep finished at 05:40, 93.7 min for 20 runs, 4.6 to 5.1 min each.
Full report in `thesis/analysis/out/test3_null_fdr.txt`, per-kinase table in
`test3_null_fdr.csv`.

### Counts

| | value |
|---|---|
| kinases usable | 432 |
| with a degenerate null, SD = 0 | 205 |
| in the z family | 227 |
| z > 0, real shift above its null mean | 95 |
| z <= 0, at or below it | 132 |
| median z | -17.66 |
| **z test, BH-FDR < 0.10** | **92** |
| **z test, BH-FDR < 0.05** | **92** |
| **empirical add-one p, BH-FDR < 0.10** | **0** |
| **empirical add-one p, BH-FDR < 0.05** | **0** |
| passing both | 0 |

The same 92 kinases pass at both z thresholds. The two tests share no
passing kinase.

### The 10 largest passing shifts

`excess` is real |delta| minus the null mean, in ranks.

| kinase | healthy | cancer | delta | null mean | null SD | excess | z | direction |
|---|---|---|---|---|---|---|---|---|
| MAPKAPK2 | 16.0 | 285.0 | 269.0 | 248.9 | 0.36 | 20.1 | 55.8 | lost |
| MAP2K2 | 85.0 | 280.0 | 195.0 | 57.1 | 0.31 | 137.9 | 448.0 | lost |
| PRKCZ | 189.0 | 374.0 | 185.0 | 53.0 | 0.60 | 132.1 | 218.3 | lost |
| GSK3A | 100.0 | 281.0 | 181.0 | 32.9 | 0.22 | 148.1 | 666.8 | lost |
| PRKCB | 116.0 | 295.0 | 179.0 | 101.5 | 0.94 | 77.5 | 82.6 | lost |
| GAK | 330.0 | 160.0 | -170.0 | 69.0 | 0.97 | 101.0 | 103.8 | gained |
| CDKL5 | 290.0 | 123.0 | -167.0 | 137.8 | 0.29 | 29.2 | 99.4 | gained |
| PRKD2 | 136.5 | 293.5 | 157.0 | 113.0 | 0.60 | 44.0 | 73.8 | lost |
| TLK1 | 276.0 | 134.0 | -142.0 | 112.0 | 0.32 | 30.0 | 92.5 | gained |
| STK24 | 233.0 | 107.0 | -126.0 | 103.3 | 0.41 | 22.7 | 55.1 | gained |

### Non-normal nulls, the flag you asked for

| | value |
|---|---|
| Shapiro-Wilk p < 0.05 | 222 of 432 |
| \|skew\| > 1 | 115 |
| flagged AND passing the z test at FDR < 0.10 | 91 of 92 |

Skews reach plus or minus 4.13, which at N = 20 is one draw sitting apart
from nineteen identical ones.

### Why the z passes should not be read at face value

| | value |
|---|---|
| null SD, median across kinases | 0.11 |
| null SD, 90th percentile | 0.47 |
| null SD, max | 8.22 |
| kinases with null SD < 1 rank | 429 of 432 |
| passers with null SD < 1 rank | 92 of 92 |
| passers with excess < 5 ranks | 14 |
| passers with excess < 20 ranks | 49 |
| median excess, ranks | 16.9 |

The rewiring reproduces nearly the identical |delta| on all 20 seeds, so the
denominator is a fraction of one rank and z inflates without the effect being
large. Every one of the 92 passes rests on a sub-rank denominator.

### Why the empirical check returns zero

| | value |
|---|---|
| null draws | 20 |
| smallest attainable p, 1/(N+1) | 0.0476 |
| kinases beating every null | 175 of 432 |
| kinases needed at the floor for FDR < 0.10 | 206 |
| kinases needed at the floor for FDR < 0.05 | 412 |

175 beat all 20 nulls, 31 short of what BH needs. That bound is a property of
N = 20, not of the data.

### Cross-reference, the 92 passers

Against Test 2 (`outputs_prediction/kinase_filters/`) and KSEA
(`outputs_prediction/ksea/ksea_psp.csv`):

- in ProteinExpression: 5 (GSK3A, SMG1, PIK3C2A, ERBB2, LIMK2)
- surviving the strict filter: 1 (SMG1)
- phospho-detected: 31
- KSEA-scoreable: 13

| kinase | delta | KSEA | KSEA adj p |
|---|---|---|---|
| CDKL5 | -167.0 | 5.45 | 0.000 |
| MAPK13 | 25.0 | 5.10 | 0.000 |
| PRKG2 | 65.0 | -2.63 | 0.023 |
| MAPK3 | 29.0 | -2.34 | 0.047 |
| PRKDC | -3.0 | -2.24 | 0.050 |
| BRAF | 27.0 | -2.18 | 0.053 |
| MAPKAPK2 | 269.0 | 0.98 | 0.260 |
| ATR | -186.0 | 0.26 | 0.460 |
| PRKCZ | 185.0 | 0.19 | 0.460 |
| PRKAB1 | -33.0 | 0.37 | 0.447 |
| PRKCI | 28.0 | -1.02 | 0.254 |
| PLK3 | -37.0 | -0.21 | 0.460 |
| PRKAA1 | -125.5 | -0.76 | 0.334 |

### Interpretation, kept separate

The direction found with one null holds at 20. Median z is -17.66 and 132 of
227 kinases shift less under the real cancer edges than under a
degree-preserving rewiring of them. The 92 z passes are not a shortlist I
would send on as it stands: 91 of them carry a non-normality flag, all 92 have
a sub-rank denominator and only 14 clear 5 ranks of excess. Decision for you,
not one I made: whether to report Test 3 as a negative result at 150 sites, or
wait for the all-sites run below.

---

## 2. Chunking, and the verification

`_build_scoring_cache` is now chunked over sites, 500 per chunk by default and
settable with `--site-chunk-size`. Commit `ced3764`.

**Verification: exactly identical.** A 150-site spectral run at chunk 40, so
the sites pass through four chunks rather than one, against the stored
unchunked run:

| | healthy pass | cancer pass |
|---|---|---|
| rows | 64,800 / 64,800 | 64,800 / 64,800 |
| row order | identical | identical |
| site_node_id, kinase_node_id | identical | identical |
| is_true_kinase | identical | identical |
| score | bit identical, max \|diff\| 0.000e+00 | bit identical, max \|diff\| 0.000e+00 |
| rank_in_site | identical, 0 rows differ | identical, 0 rows differ |

Bit identical, not merely equal to tolerance, and the row order is unchanged
too.

Memory, measured by the process asking Windows for its own high-water mark:

| sites | chunk | wall clock | peak working set |
|---|---|---|---|
| 150 | 40 | 1.8 min | 3.27 GiB |
| 2,000 | 500 | 131 s | 3.26 GiB |
| 6,000 | 500 | 199 s | 3.32 GiB |

The peak is set by loading the 3.0M-edge graph, not by the site count.

---

## 3. Launch gate

All three conditions held, so the run was started.

| condition | result |
|---|---|
| chunked vs unchunked exactly identical | PASS, bit identical on both passes |
| 150-site spectral seed control flags 0 kinases | PASS, 0 of 432 under the chunked code |
| estimated peak memory below 12 GB | PASS, about 3.5 GB |

## 4. The all-sites run

**Launched** at 05:56:54 in its own PowerShell window, so it outlives the
session. Python PID 4116 confirmed running at 3.21 GB working set and climbing
CPU. Code commit `a03f24b`, clean tree.

- 7 runs: healthy vs cancer, seed control, 5 nulls
- 14,930 sites, 435 candidate kinases
- **expected finish: about 06:55**, estimate 1.0 h
- log: `outputs_prediction/rank_shift_allsites/logs/run_allsites_20261103_055654.log`
- per-run logs beside it, one `.log` and one `.err` per tag
- the z test runs itself at the end, into
  `thesis/analysis/out/test3_null_fdr_allsites.txt`

### One thing to decide, flagged rather than acted on

The runtime guess that set the 5-null default was wrong by a factor of six. I
had estimated 26 min per all-sites run from the 150-site timings. Measured,
after chunking, it is about 6 min, because scoring 150 sites takes 0.5 s and
the cost is almost all fixed: graph load, embedding, model fit. So:

| nulls | estimated total |
|---|---|
| 0 | 12 min |
| 5 (what is running) | 58 min |
| 20 | 3.3 h |

Twenty nulls at all sites is affordable in one night, which was not true under
the old estimate. Five nulls support the z test but floor the empirical p at
1/6 = 0.167, so the conservative check will be uninformative on this pass. I
ran 5 because that is what you specified, and did not override it.

Raising it costs only the extra 15 nulls, because a run whose summary file
exists is skipped:

```
powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'thesis\analysis\run_test3_allsites.ps1' -Nulls 20"
```

### Not done

`thesis/RESEARCH_LOG.md` and `thesis/TEST_STATUS.md` do not yet carry the
20-null result or the all-sites launch. I left them for after the run finishes,
so they record one outcome rather than two drafts.
