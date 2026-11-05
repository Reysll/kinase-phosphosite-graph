<#
  CoPheeMap overnight run: graph build, Test 3 on all sites, seed control and
  20 degree-preserving nulls. Spectral embedding only, as in the earlier
  all-sites runs.

  Steps, in order:
    1. build      src.graph.build_copheemap_network (98th percentile)
    2. test2      run_kinase_filters --source copheemap (the label file Test 3 reads)
    3. healthy_vs_cancer   Test 3, every graph site
    4. seedcontrol         the healthy graph twice, different seeds
    5. nullseed01..20      healthy vs a degree-preserving rewiring of the
                           cancer co-phosphorylation edges, seeds 1 to 20

  Resumable: a step is skipped when its final output exists (the build's meta
  file, Test 2's report, a run's summary file). Those are written last, so a
  step that was interrupted is redone. The first step that fails stops the
  script; rerunning it resumes from that step.

  Each step gets its own log, stamped with the time it started, under
  outputs_v3/logs/, and every line of this script's own log is timestamped.

  Estimated from the logged runs and the 2026-11-05 smoke test: build 3 min
  (skipped if already built), each Test 3 run about 8.3 min, each null about
  11.4 min (8.3 plus about 3.1 min of rewiring over 1.70M edges). About 4.1 h
  in total. Peak memory about 4 GiB: 3.45 GiB measured at 50 sites on this
  graph, and the logged all-sites runs grew about 15 MB per 1,000 sites.

  Start it with:
    powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\Users\chavy\OneDrive\python\Kinase_Substrate_HGN\scripts\copheemap\run_overnight.ps1'"
#>

param(
    [int]$Nulls = 20,
    [int]$ChunkSize = 500,
    [switch]$Force
)

$ErrorActionPreference = 'Stop'
Set-Location (Resolve-Path (Join-Path $PSScriptRoot '..\..'))

$python   = ".venv312\Scripts\python.exe"
$GraphDir = "outputs_v3\graph"
$Nodes    = "$GraphDir\copheemap_nodes.csv.gz"
$Edges    = "$GraphDir\copheemap_edges.csv.gz"
$Meta     = "$GraphDir\copheemap_meta.json"
$Filters  = "outputs_v3\kinase_filters\kinases_all.csv"
$Test2Rep = "outputs_v3\kinase_filters\kinase_filters_report.txt"
$OutDir   = "outputs_v3\rank_shift"
$NullDir  = "$OutDir\nulls"
$LogDir   = "outputs_v3\logs"

New-Item -ItemType Directory -Force -Path $OutDir, $NullDir, $LogDir | Out-Null
$script:RunLog = Join-Path $LogDir ("run_overnight_" + (Get-Date -Format 'yyyyMMdd_HHmmss') + ".log")

function Write-Stamp {
    param([string]$Message)
    $line = "[" + (Get-Date -Format 'yyyy-MM-dd HH:mm:ss') + "] " + $Message
    Write-Host $line
    Add-Content -Path $script:RunLog -Value $line -Encoding utf8
}

function Invoke-Step {
    param([string]$Name, [string]$Done, [string[]]$ArgList)

    Write-Stamp ("=" * 70)
    Write-Stamp "STEP $Name"
    if ((Test-Path $Done) -and (-not $Force)) {
        Write-Stamp "  SKIP: $Done exists"
        return
    }
    $stamp = Get-Date -Format 'yyyyMMdd_HHmmss'
    $log = Join-Path $LogDir "$($Name)_$stamp.log"
    $err = Join-Path $LogDir "$($Name)_$stamp.err"
    Write-Stamp "  cmd: $python $($ArgList -join ' ')"
    Write-Stamp "  log: $log"
    $t0 = Get-Date
    $proc = Start-Process -FilePath $python -ArgumentList $ArgList -NoNewWindow -Wait -PassThru `
                          -RedirectStandardOutput $log -RedirectStandardError $err
    $mins = [math]::Round(((Get-Date) - $t0).TotalMinutes, 1)
    $peak = ""
    $hit = Select-String -Path $log -Pattern 'peak working set: ([0-9.]+) GiB' | Select-Object -Last 1
    if ($hit) { $peak = ", peak memory $($hit.Matches[0].Groups[1].Value) GiB" }
    if ($proc.ExitCode -ne 0) {
        Write-Stamp "  FAILED with exit code $($proc.ExitCode) after $mins min. See $err"
        Write-Stamp "STOPPING. Rerun the same command to resume from this step."
        exit 1
    }
    if (-not (Test-Path $Done)) {
        Write-Stamp "  FAILED: exit code 0 but $Done was not written. See $log"
        Write-Stamp "STOPPING. Rerun the same command to resume from this step."
        exit 1
    }
    Write-Stamp "  OK in $mins min$peak"
}

$started = Get-Date
Write-Stamp "CoPheeMap overnight run starting"
Write-Stamp "  nulls: $Nulls   site chunk: $ChunkSize   out: $OutDir"
$head = & git rev-parse HEAD
Write-Stamp "  code commit: $($head.Trim())"
$dirty = & git status --porcelain --untracked-files=no
if ($dirty) { Write-Stamp "  WARNING: the working tree has uncommitted changes" }
Write-Stamp ("  estimated runtime: {0:N1} h" -f ((2 * 8.3 + $Nulls * 11.4) / 60))

if (-not (Test-Path $python)) {
    Write-Stamp "MISSING: $python. Nothing was run."
    exit 1
}

Invoke-Step -Name 'build' -Done $Meta -ArgList @(
    '-m', 'src.graph.build_copheemap_network', '--percentile', '98')
if (Test-Path $Meta) {
    $m = Get-Content $Meta -Raw | ConvertFrom-Json
    Write-Stamp "  graph: $($m.nodes) nodes, $($m.edges) edges, rule $($m.rule), built at $($m.git_commit)"
}

Invoke-Step -Name 'test2' -Done $Test2Rep -ArgList @(
    '-m', 'src_prediction.runners.run_kinase_filters', '--source', 'copheemap')

$common = @('-m', 'src_prediction.runners.run_rank_shift', '--all-sites',
            '--nodes', $Nodes, '--edges', $Edges,
            '--kinase-filters', $Filters,
            '--embedding', 'spectral', '--site-chunk-size', $ChunkSize)

Invoke-Step -Name 'healthy_vs_cancer' -Done "$OutDir\rank_shift_summary_healthy_vs_cancer.txt" `
    -ArgList ($common + @('--out-dir', $OutDir, '--tag', 'healthy_vs_cancer'))

Invoke-Step -Name 'seedcontrol' -Done "$OutDir\rank_shift_summary_seedcontrol.txt" `
    -ArgList ($common + @('--out-dir', $OutDir, '--tag', 'seedcontrol', '--seed-control'))

foreach ($seed in 1..$Nulls) {
    if ($Nulls -lt 1) { break }
    $tag = "nullseed{0:d2}" -f $seed
    Invoke-Step -Name $tag -Done "$NullDir\rank_shift_summary_$tag.txt" `
        -ArgList ($common + @('--out-dir', $NullDir, '--tag', $tag,
                              '--null-model', '--null-seed', $seed))
}

$total = [math]::Round(((Get-Date) - $started).TotalHours, 2)
Write-Stamp ("=" * 70)
Write-Stamp "ALL STEPS DONE in $total h"
Write-Stamp "Full log: $script:RunLog"
