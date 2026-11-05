<#
  CoPheeMap per-site null run: Test 3 on all sites and 20 degree-preserving
  nulls, each also saving per-site ranks for the site-candidate kinases
  (run_rank_shift --site-rank-kinases). Spectral embedding only, the same
  settings as run_overnight.ps1.

  Kinase list: outputs_v3/site_candidates/sitenull_kinases.txt, written by
  scripts.copheemap.site_candidates_v3 (the 32 site-candidate kinases plus
  CDK1, MAPK12 and MAPK13; CDKL5 is already among the 32, so 35 in all).

  Steps, in order:
    1. healthy_vs_cancer   Test 3, every graph site
    2. nullseed01..20      healthy vs a degree-preserving rewiring of the
                           cancer co-phosphorylation edges, seeds 1 to 20

  The graph and the Test 2 table must already exist (run_overnight.ps1 builds
  them); this script does not rebuild them.

  Resumable: a step is skipped when its summary file exists. The summary is
  written last, so a step that was interrupted is redone. The first step that
  fails stops the script; rerunning it resumes from that step.

  Each step gets its own log, stamped with the time it started, under
  outputs_v3/logs/, and every line of this script's own log is timestamped.

  Estimated from run_overnight_20261105_020724.log: the real comparison took
  9.3 min and the 20 nulls 9.0 to 10.6 min each (about 9.5 on average), so
  about 3.3 h in total. Peak memory about 4 GiB. Each run also writes the full
  ranks files (about 115 MB per pass, about 4.8 GB in all).

  Afterwards:
    .venv312/Scripts/python -m scripts.copheemap.site_null_v3

  Start it with:
    powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\Users\chavy\OneDrive\python\Kinase_Substrate_HGN\scripts\copheemap\run_overnight_sitenull.ps1'"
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
$Filters  = "outputs_v3\kinase_filters\kinases_all.csv"
$Kinases  = "outputs_v3\site_candidates\sitenull_kinases.txt"
$OutDir   = "outputs_v3\rank_shift_sitenull"
$NullDir  = "$OutDir\nulls"
$LogDir   = "outputs_v3\logs"

New-Item -ItemType Directory -Force -Path $OutDir, $NullDir, $LogDir | Out-Null
$script:RunLog = Join-Path $LogDir ("run_overnight_sitenull_" + (Get-Date -Format 'yyyyMMdd_HHmmss') + ".log")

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
    $log = Join-Path $LogDir "sitenull_$($Name)_$stamp.log"
    $err = Join-Path $LogDir "sitenull_$($Name)_$stamp.err"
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
Write-Stamp "CoPheeMap per-site null run starting"
Write-Stamp "  nulls: $Nulls   site chunk: $ChunkSize   out: $OutDir"
$head = & git rev-parse HEAD
Write-Stamp "  code commit: $($head.Trim())"
$dirty = & git status --porcelain --untracked-files=no
if ($dirty) { Write-Stamp "  WARNING: the working tree has uncommitted changes" }
Write-Stamp ("  estimated runtime: {0:N1} h" -f ((9.3 + $Nulls * 9.5) / 60))

foreach ($need in @($python, $Nodes, $Edges, $Filters, $Kinases)) {
    if (-not (Test-Path $need)) {
        Write-Stamp "MISSING: $need. Nothing was run."
        exit 1
    }
}
$nk = (Get-Content $Kinases | Where-Object { $_.Trim() }).Count
Write-Stamp "  site-rank kinases: $nk from $Kinases"

$common = @('-m', 'src_prediction.runners.run_rank_shift', '--all-sites',
            '--nodes', $Nodes, '--edges', $Edges,
            '--kinase-filters', $Filters,
            '--site-rank-kinases', $Kinases,
            '--embedding', 'spectral', '--site-chunk-size', $ChunkSize)

Invoke-Step -Name 'healthy_vs_cancer' -Done "$OutDir\rank_shift_summary_healthy_vs_cancer.txt" `
    -ArgList ($common + @('--out-dir', $OutDir, '--tag', 'healthy_vs_cancer'))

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
