<#
  CoPheeMap overnight run v3b: 30 more spectral nulls, then Residual2Vec.

  Steps, in order:
    1. spectral nullseed21..50   healthy vs a degree-preserving rewiring of the
                                 cancer co-phosphorylation edges, seeds 21 to 50,
                                 into outputs_v3/rank_shift/nulls/ (same settings
                                 as the existing 20; full per-site ranks saved)
    2. r2v healthy_vs_cancer     Test 3 on all sites with Residual2Vec SGD
                                 (configuration-model null, 32 dimensions)
    3. r2v seedcontrol           the healthy graph twice, seeds 42 and 7. The
                                 SGD embedding is stochastic, so this is its
                                 noise floor (spectral's is zero)
    4. r2v nullseed01..20        degree-preserving nulls, seeds 1 to 20
    Steps 2 to 4 write to outputs_v3/r2v/rank_shift/.

  Residual2Vec runs in its own venv. The runs themselves use .venv312;
  src_prediction/embeddings/r2v_strategy.py launches the r2v venv for each
  embedding (set by R2V_PYTHON, checked below).

  Resumable: a step is skipped when its summary file exists. The summary is
  written last, so a step that was interrupted is redone. The first step that
  fails stops the script; rerunning it resumes from that step.

  Each step gets its own log under outputs_v3/logs/, and every line of this
  script's own log is timestamped.

  Estimated runtime: spectral nulls 9.5 min each (run_overnight_20261105
  log); an r2v run is a spectral run plus two Residual2Vec embeddings of about
  4.8 min each (2026-11-06 smoke test: 13 min at 20 sites), about 20 min.
  30 x 9.5 + 22 x 20 = 725 min, about 12 h. Peak memory: about 4 GiB for
  the run plus about 2.2 GiB for the r2v embedding process while it runs.
  Disk: about 230 MB per run, about 12 GB in all.

  Afterwards:
    .venv312/Scripts/python -m scripts.copheemap.after_v3b

  Start it with:
    powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\Users\chavy\OneDrive\python\Kinase_Substrate_HGN\scripts\copheemap\run_overnight_v3b.ps1'"
#>

param(
    [int]$FirstNull = 21,
    [int]$LastNull = 50,
    [int]$R2VNulls = 20,
    [int]$ChunkSize = 500,
    [switch]$Force
)

$ErrorActionPreference = 'Stop'
Set-Location (Resolve-Path (Join-Path $PSScriptRoot '..\..'))

$python   = ".venv312\Scripts\python.exe"
if (-not $env:R2V_PYTHON) { $env:R2V_PYTHON = "C:\Users\chavy\r2v\venv\Scripts\python.exe" }
$GraphDir = "outputs_v3\graph"
$Nodes    = "$GraphDir\copheemap_nodes.csv.gz"
$Edges    = "$GraphDir\copheemap_edges.csv.gz"
$Filters  = "outputs_v3\kinase_filters\kinases_all.csv"
$SpecNull = "outputs_v3\rank_shift\nulls"
$R2VDir   = "outputs_v3\r2v\rank_shift"
$R2VNull  = "$R2VDir\nulls"
$LogDir   = "outputs_v3\logs"

New-Item -ItemType Directory -Force -Path $SpecNull, $R2VDir, $R2VNull, $LogDir | Out-Null
$script:RunLog = Join-Path $LogDir ("run_overnight_v3b_" + (Get-Date -Format 'yyyyMMdd_HHmmss') + ".log")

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
    $log = Join-Path $LogDir "v3b_$($Name)_$stamp.log"
    $err = Join-Path $LogDir "v3b_$($Name)_$stamp.err"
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
$nSpec = [math]::Max(0, $LastNull - $FirstNull + 1)
Write-Stamp "CoPheeMap overnight run v3b starting"
Write-Stamp "  spectral nulls: seeds $FirstNull to $LastNull ($nSpec)   r2v nulls: $R2VNulls   site chunk: $ChunkSize"
$head = & git rev-parse HEAD
Write-Stamp "  code commit: $($head.Trim())"
$dirty = & git status --porcelain --untracked-files=no
if ($dirty) { Write-Stamp "  WARNING: the working tree has uncommitted changes" }
Write-Stamp ("  estimated runtime: {0:N1} h" -f (($nSpec * 9.5 + (2 + $R2VNulls) * 20) / 60))

foreach ($need in @($python, $env:R2V_PYTHON, $Nodes, $Edges, $Filters)) {
    if (-not (Test-Path $need)) {
        Write-Stamp "MISSING: $need. Nothing was run."
        exit 1
    }
}
Write-Stamp "  r2v venv: $env:R2V_PYTHON"

function Get-Common([string]$Embedding) {
    return @('-m', 'src_prediction.runners.run_rank_shift', '--all-sites',
             '--nodes', $Nodes, '--edges', $Edges,
             '--kinase-filters', $Filters,
             '--embedding', $Embedding, '--site-chunk-size', $ChunkSize)
}

# ---- 1. spectral nulls 21 to 50 -------------------------------------------
$spec = Get-Common 'spectral'
foreach ($seed in $FirstNull..$LastNull) {
    if ($nSpec -lt 1) { break }
    $tag = "nullseed{0:d2}" -f $seed
    Invoke-Step -Name "spectral_$tag" -Done "$SpecNull\rank_shift_summary_$tag.txt" `
        -ArgList ($spec + @('--out-dir', $SpecNull, '--tag', $tag,
                            '--null-model', '--null-seed', $seed))
}

# ---- 2 to 4. Residual2Vec ----------------------------------------------------
$r2v = Get-Common 'r2v'
Invoke-Step -Name 'r2v_healthy_vs_cancer' -Done "$R2VDir\rank_shift_summary_healthy_vs_cancer.txt" `
    -ArgList ($r2v + @('--out-dir', $R2VDir, '--tag', 'healthy_vs_cancer'))

Invoke-Step -Name 'r2v_seedcontrol' -Done "$R2VDir\rank_shift_summary_seedcontrol.txt" `
    -ArgList ($r2v + @('--out-dir', $R2VDir, '--tag', 'seedcontrol', '--seed-control'))

foreach ($seed in 1..$R2VNulls) {
    if ($R2VNulls -lt 1) { break }
    $tag = "nullseed{0:d2}" -f $seed
    Invoke-Step -Name "r2v_$tag" -Done "$R2VNull\rank_shift_summary_$tag.txt" `
        -ArgList ($r2v + @('--out-dir', $R2VNull, '--tag', $tag,
                           '--null-model', '--null-seed', $seed))
}

$total = [math]::Round(((Get-Date) - $started).TotalHours, 2)
Write-Stamp ("=" * 70)
Write-Stamp "ALL STEPS DONE in $total h"
Write-Stamp "Full log: $script:RunLog"
