<#
  Test 3 on ALL sites, spectral only.

  Three kinds of run, in this order:

    healthy_vs_cancer   the comparison of interest
    seedcontrol         the same healthy graph twice, different seeds
    nullseedNN          a degree-preserving rewiring of the cancer
                        co-phosphorylation edges, one per seed

  Spectral only. Concat was dropped after its 150-site seed control flagged
  429 of 432 kinases even with Procrustes-aligned seed averaging, so it has no
  usable noise floor. See RESEARCH_LOG.md.

  The null count is a parameter because it dominates the runtime. Measured on
  this machine at chunk 500: 2,000 sites in 131 s and 6,000 sites in 199 s, so
  17 ms per site on top of about 110 s of fixed cost, which puts a 14,930-site
  spectral run at roughly 6 min. A null adds about 3.3 min of double_edge_swap
  over the 1.83M cancer co-phosphorylation edges, measured from the 150-site
  nulls (5.0 min against 1.8 min for the same comparison without rewiring).

    -Nulls 0    about 12 min   the comparison and its seed control only
    -Nulls 5    about 58 min   the default
    -Nulls 20   about 3.3 h

  Five nulls support the z test, which needs a mean and an SD, but NOT the
  empirical add-one p, whose floor at N = 5 is 1/6 = 0.167, so that check will
  be uninformative here. The report prints both and says so.

  At 3.3 h for 20, the null count is NOT the constraint it was assumed to be
  when this default was set. Raising -Nulls to 20 would make the all-sites
  empirical p comparable with the 150-site one, and costs only the extra 15
  runs, because a run whose summary file already exists is skipped.

  This run is only possible because _build_scoring_cache is chunked over
  sites: the unchunked version held every site's feature matrix at once, 6.2
  GiB for spectral at 14,930 sites against 15.9 GiB of RAM.

  Completed runs are skipped on the strength of their summary file, so an
  interrupted sweep resumes. A failing run does not stop the others.

  Start it with:
    powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'thesis\analysis\run_test3_allsites.ps1'"
#>

param(
    [int]$Nulls = 5,
    [int]$ChunkSize = 500,
    [string]$Nodes = "outputs/rebuild_union_nodes.csv.gz",
    [string]$Edges = "outputs/rebuild_union_edges.csv.gz",
    [string]$Meta = "outputs/rebuild_union_meta.json",
    [string]$OutDir = "outputs_prediction/rank_shift_allsites",
    [string]$LogDir = "outputs_prediction/rank_shift_allsites/logs",
    [switch]$Force
)

$ErrorActionPreference = 'Continue'
$python = ".venv312\Scripts\python.exe"
$NullDir = Join-Path $OutDir "nulls"

function Write-Stamp {
    param([string]$Message)
    $ts = Get-Date -Format 'yyyy-MM-dd HH:mm:ss'
    $line = "[$ts] $Message"
    Write-Host $line
    Add-Content -Path $script:RunLog -Value $line -Encoding utf8
}

New-Item -ItemType Directory -Force -Path $OutDir  | Out-Null
New-Item -ItemType Directory -Force -Path $LogDir  | Out-Null
New-Item -ItemType Directory -Force -Path $NullDir | Out-Null
$script:RunLog = Join-Path $LogDir ("run_allsites_" + (Get-Date -Format 'yyyyMMdd_HHmmss') + ".log")

$started_all = Get-Date
Write-Stamp "Test 3 ALL SITES starting"
Write-Stamp "  embedding    : spectral only"
Write-Stamp "  nulls        : $Nulls"
Write-Stamp "  site chunk   : $ChunkSize"
Write-Stamp "  out dir      : $OutDir"

# Provenance: which graph, built by which commit, and which code is running.
foreach ($f in @($Nodes, $Edges)) {
    if (Test-Path $f) {
        $i = Get-Item $f
        Write-Stamp ("  graph file   : {0}  {1:N1} MB  modified {2:yyyy-MM-dd HH:mm:ss}" -f `
                     $i.Name, ($i.Length / 1MB), $i.LastWriteTime)
    }
}
if (Test-Path $Meta) {
    try {
        $m = Get-Content $Meta -Raw | ConvertFrom-Json
        Write-Stamp "  BUILD COMMIT : $($m.git_commit)"
        Write-Stamp "  build nodes / edges : $($m.nodes) / $($m.edges)"
    } catch {
        Write-Stamp "  WARNING: could not read $Meta : $($_.Exception.Message)"
    }
} else {
    Write-Stamp "  WARNING: $Meta not found, build provenance unknown"
}
$head = & git rev-parse HEAD
if ($LASTEXITCODE -eq 0) {
    Write-Stamp "  CODE COMMIT  : $($head.Trim())"
    $dirty = & git status --porcelain --untracked-files=no
    if ($dirty) { Write-Stamp "  WARNING: working tree has uncommitted changes" }
}

# measured: 110 s fixed + 17 ms per site, and 3.3 min of rewiring per null
$est = 6 * 2 + $Nulls * 9.3
Write-Stamp ("  estimated runtime: {0:N1} h  ({1} runs)" -f ($est / 60), (2 + $Nulls))
Write-Stamp "  estimated peak memory: 3.5 GB  (measured 3.26 GB at 2,000 sites, 3.32 at 6,000)"


$missing = $false
foreach ($f in @($python, $Nodes, $Edges)) {
    if (-not (Test-Path $f)) { Write-Stamp "MISSING: $f"; $missing = $true }
}
if ($missing) {
    Write-Stamp "ABORTING: a required file is missing. Nothing was run."
    exit 1
}

# --- the run list ------------------------------------------------------------

$runs = @(
    @{ Tag = 'healthy_vs_cancer'; Desc = 'spectral, healthy vs cancer'
       Dir = $OutDir; Args = @() }
    @{ Tag = 'seedcontrol';       Desc = 'spectral, seed control'
       Dir = $OutDir; Args = @('--seed-control') }
)
foreach ($seed in 1..$Nulls) {
    if ($Nulls -lt 1) { break }
    $runs += @{ Tag = ("nullseed{0:d2}" -f $seed)
                Desc = "spectral, degree-preserving null, seed $seed"
                Dir = $NullDir
                Args = @('--null-model', '--null-seed', $seed) }
}

$results = @()
$n = 0

foreach ($run in $runs) {
    $n++
    $tag = $run.Tag
    $dir = $run.Dir
    $summary = Join-Path $dir "rank_shift_summary_$tag.txt"
    $log = Join-Path $LogDir "$tag.log"
    $err = Join-Path $LogDir "$tag.err"

    Write-Stamp ("=" * 70)
    Write-Stamp "RUN $n of $($runs.Count): $($run.Desc)  [$tag]"

    if ((Test-Path $summary) -and (-not $Force)) {
        Write-Stamp "  SKIP: $summary already exists (pass -Force to redo)"
        $results += [pscustomobject]@{ Run = $tag; Status = 'skipped'; Minutes = 0 }
        continue
    }

    $argList = @('-m', 'src_prediction.runners.run_rank_shift',
                 '--all-sites',
                 '--nodes', $Nodes,
                 '--edges', $Edges,
                 '--out-dir', $dir,
                 '--embedding', 'spectral',
                 '--site-chunk-size', $ChunkSize,
                 '--tag', $tag) + $run.Args

    Write-Stamp "  cmd: $python $($argList -join ' ')"
    $startedRun = Get-Date

    try {
        $proc = Start-Process -FilePath $python -ArgumentList $argList `
                              -NoNewWindow -Wait -PassThru `
                              -RedirectStandardOutput $log `
                              -RedirectStandardError $err
        $code = $proc.ExitCode
        # PeakWorkingSet64 reads 0 once the process has exited, so the run
        # reports its own high-water mark on its last line instead
        $peak = 0
        $peakLine = Select-String -Path $log -Pattern 'peak working set: ([0-9.]+) GiB' -ErrorAction SilentlyContinue | Select-Object -Last 1
        if ($peakLine) { $peak = [double]$peakLine.Matches[0].Groups[1].Value }
    } catch {
        Write-Stamp "  LAUNCH FAILED: $($_.Exception.Message)"
        $code = -1
        $peak = 0
    }
    $mins = [math]::Round(((Get-Date) - $startedRun).TotalMinutes, 1)

    if ($code -eq 0) {
        Write-Stamp "  OK in $mins min, peak memory $peak GB"
        $status = 'ok'
    } else {
        Write-Stamp "  FAILED, exit $code, after $mins min. Continuing."
        Write-Stamp "  see $err"
        $status = "failed($code)"
    }
    $results += [pscustomobject]@{ Run = $tag; Status = $status; Minutes = $mins; PeakGB = $peak }
}

# --- the z test over whatever nulls completed --------------------------------

Write-Stamp ("=" * 70)
Write-Stamp "All runs finished. Results:"
foreach ($r in $results) {
    Write-Stamp ("  {0,-20} {1,-12} {2,7} min  peak {3} GB" -f `
                 $r.Run, $r.Status, $r.Minutes, $r.PeakGB)
}
$total = [math]::Round(((Get-Date) - $started_all).TotalMinutes, 1)
Write-Stamp "Total wall clock: $total min"

$realKs = Join-Path $OutDir "ks_healthy_vs_cancer.csv"
$nullCount = (Get-ChildItem -Path $NullDir -Filter "ks_nullseed*.csv" -ErrorAction SilentlyContinue).Count

Write-Stamp ("=" * 70)
if ((Test-Path $realKs) -and ($nullCount -ge 2)) {
    Write-Stamp "Running the z test over $nullCount nulls"
    $fdrLog = Join-Path $LogDir "null_fdr.log"
    $fdrArgs = @('-m', 'thesis.analysis.test3_null_fdr',
                 '--real', $realKs,
                 '--nulls-dir', $NullDir,
                 '--out', 'thesis/analysis/out/test3_null_fdr_allsites.txt')
    try {
        $proc = Start-Process -FilePath $python -ArgumentList $fdrArgs `
                              -NoNewWindow -Wait -PassThru `
                              -RedirectStandardOutput $fdrLog `
                              -RedirectStandardError (Join-Path $LogDir "null_fdr.err")
        if ($proc.ExitCode -eq 0) {
            Write-Stamp "  OK -> thesis/analysis/out/test3_null_fdr_allsites.txt"
        } else {
            Write-Stamp "  FAILED, exit $($proc.ExitCode). See $fdrLog"
        }
    } catch {
        Write-Stamp "  LAUNCH FAILED: $($_.Exception.Message)"
    }
} else {
    Write-Stamp "SKIPPING the z test: it needs $realKs and at least 2 nulls"
    Write-Stamp "  real table present: $(Test-Path $realKs);  nulls found: $nullCount"
}

Write-Stamp ""
Write-Stamp "Full log: $script:RunLog"
