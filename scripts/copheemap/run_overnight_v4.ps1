<#
  CoPheeMap overnight run v4: pathway nodes (patch F) + motif feature (patch G).

  Steps, in order, all into outputs_v4\rank_shift\ (nulls into nulls\):
    1. healthy_vs_cancer   Test 3, healthy vs cancer graph
    2. seedcontrol         the healthy graph twice, spectral seeds 42 and 7
    3. nullseed01..50      healthy vs a degree-preserving rewiring of the cancer
                           co-phosphorylation edges, seeds 1 to 50

  Each run: src_prediction.runners.run_rank_shift_v4 on the pathway-node graph
  (outputs_v4\graph\copheemap_pw_*), features [site, kinase, cosine, Kinase
  Library motif percentile, motif missing], spectral 32 dimensions with the
  null-space repair, training on all 435 candidates, ranks saved for the
  strict set (299 Test 2 kinases x 13,051 measured sites) per site.
  -Graph v3 runs the same on the CoPheeMap p98 graph (motif feature only),
  into outputs_v4\rank_shift_v3graph\.

  Resumable: a step is skipped when its summary file exists. The summary is
  written last, so a step that was interrupted is redone. The first step that
  fails stops the script; rerunning it resumes from that step.

  Estimated runtime: about 12 min per run (2026-11-09 tests: two training fits
  of 155 to 285 s each dominate, embeddings 17 s, scoring the 13,051 sites and
  writing their ranks 1 to 2 min), 52 runs, about 10.4 h. Peak memory about
  1.5 GiB in the 60-site tests; the full strict set adds the rank tables, about
  3 GiB. Disk about 120 MB per run, about 6 GB in all.

  Afterwards (a few minutes):
    .venv312/Scripts/python -m scripts.copheemap.after_v4

  Start it with:
    powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\Users\chavy\OneDrive\python\Kinase_Substrate_HGN\scripts\copheemap\run_overnight_v4.ps1'"
#>

param(
    [int]$Nulls = 50,
    [ValidateSet('v4', 'v3')][string]$Graph = 'v4',
    [int]$ChunkSize = 500,
    [switch]$Force
)

$ErrorActionPreference = 'Stop'
Set-Location (Resolve-Path (Join-Path $PSScriptRoot '..\..'))

$python  = ".venv312\Scripts\python.exe"
$OutDir  = if ($Graph -eq 'v4') { "outputs_v4\rank_shift" } else { "outputs_v4\rank_shift_v3graph" }
$NullDir = "$OutDir\nulls"
$LogDir  = "outputs_v4\logs"
$Needs   = @($python, "outputs_v4\graph\copheemap_pw_nodes.csv.gz", "outputs_v4\graph\copheemap_pw_edges.csv.gz",
             "outputs_v4\kinlib\motif_percentile_all.csv.gz", "outputs_v3\kinase_filters\kinases_all.csv")
$PerRun  = 12

New-Item -ItemType Directory -Force -Path $OutDir, $NullDir, $LogDir | Out-Null
$script:RunLog = Join-Path $LogDir ("run_overnight_v4_" + (Get-Date -Format 'yyyyMMdd_HHmmss') + ".log")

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
    $log = Join-Path $LogDir "v4_$($Graph)_$($Name)_$stamp.log"
    $err = Join-Path $LogDir "v4_$($Graph)_$($Name)_$stamp.err"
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
Write-Stamp "CoPheeMap overnight run v4 starting (graph $Graph, nulls $Nulls, site chunk $ChunkSize)"
$head = & git rev-parse HEAD
Write-Stamp "  code commit: $($head.Trim())"
$dirty = & git status --porcelain --untracked-files=no
if ($dirty) { Write-Stamp "  WARNING: the working tree has uncommitted changes" }
Write-Stamp ("  estimated runtime: {0:N1} h" -f ((2 + $Nulls) * $PerRun / 60))

foreach ($need in $Needs) {
    if (-not (Test-Path $need)) {
        Write-Stamp "MISSING: $need. Nothing was run."
        exit 1
    }
}

$common = @('-W', 'ignore', '-m', 'src_prediction.runners.run_rank_shift_v4',
            '--graph', $Graph, '--features', 'v4', '--site-chunk-size', $ChunkSize)

Invoke-Step -Name 'healthy_vs_cancer' -Done "$OutDir\rank_shift_summary_healthy_vs_cancer.txt" `
    -ArgList ($common + @('--out-dir', $OutDir, '--tag', 'healthy_vs_cancer'))

Invoke-Step -Name 'seedcontrol' -Done "$OutDir\rank_shift_summary_seedcontrol.txt" `
    -ArgList ($common + @('--out-dir', $OutDir, '--tag', 'seedcontrol', '--seed-control'))

foreach ($seed in 1..$Nulls) {
    if ($Nulls -lt 1) { break }
    $tag = "nullseed{0:d2}" -f $seed
    Invoke-Step -Name $tag -Done "$NullDir\rank_shift_summary_$tag.txt" `
        -ArgList ($common + @('--out-dir', $NullDir, '--tag', $tag, '--null-model', '--null-seed', $seed))
}

$total = [math]::Round(((Get-Date) - $started).TotalHours, 2)
Write-Stamp ("=" * 70)
Write-Stamp "ALL STEPS DONE in $total h"
Write-Stamp "Full log: $script:RunLog"
