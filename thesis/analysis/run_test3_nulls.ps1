<#
  Test 3, the null DISTRIBUTION: 20 degree-preserving nulls, spectral only.

  The 2026-11-03 pass ran one null per embedding, which cannot support the
  decision rule: one draw means a kinase carrying no signal beats it about
  half the time, and that is what was measured (concat 50.9%, binomial
  p = 0.74). Twenty draws give each kinase an empirical p,

      p = (1 + #{nulls with |delta| >= real |delta|}) / 21

  which then takes a BH-FDR correction across kinases.

  Spectral only. Concat was dropped after its seed control flagged 429 of 432
  kinases even with Procrustes-aligned seed averaging, so it has no usable
  noise floor to measure a null against.

  Seeds 1 to 20. Seed 42 is the single null already in
  rank_shift_summary_nullmodel_spectral.txt and is deliberately NOT reused, so
  the 20 draws are independent of the one that motivated them.

  Completed runs are skipped on the strength of their summary file. A failing
  run does not stop the others.

  Start it with:
    powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'thesis\analysis\run_test3_nulls.ps1'"
#>

param(
    [int]$MaxSites = 150,
    [int]$Seeds = 20,
    [string]$Nodes = "outputs/rebuild_union_nodes.csv.gz",
    [string]$Edges = "outputs/rebuild_union_edges.csv.gz",
    [string]$Meta = "outputs/rebuild_union_meta.json",
    [string]$OutDir = "outputs_prediction/rank_shift/nulls",
    [string]$LogDir = "outputs_prediction/rank_shift/nulls/logs",
    [switch]$Force
)

$ErrorActionPreference = 'Continue'
$python = ".venv312\Scripts\python.exe"

function Write-Stamp {
    param([string]$Message)
    $ts = Get-Date -Format 'yyyy-MM-dd HH:mm:ss'
    $line = "[$ts] $Message"
    Write-Host $line
    Add-Content -Path $script:RunLog -Value $line -Encoding utf8
}

New-Item -ItemType Directory -Force -Path $OutDir | Out-Null
New-Item -ItemType Directory -Force -Path $LogDir | Out-Null
$script:RunLog = Join-Path $LogDir ("run_nulls_" + (Get-Date -Format 'yyyyMMdd_HHmmss') + ".log")

Write-Stamp "Test 3 null distribution starting"
Write-Stamp "  max sites : $MaxSites"
Write-Stamp "  null seeds: 1 to $Seeds"
Write-Stamp "  embedding : spectral only"

if (Test-Path $Meta) {
    try {
        $m = Get-Content $Meta -Raw | ConvertFrom-Json
        Write-Stamp "  BUILD COMMIT         : $($m.git_commit)"
        Write-Stamp "  build nodes / edges  : $($m.nodes) / $($m.edges)"
    } catch {
        Write-Stamp "  WARNING: could not read $Meta : $($_.Exception.Message)"
    }
}
$head = & git rev-parse HEAD
if ($LASTEXITCODE -eq 0) {
    Write-Stamp "  CODE COMMIT (now)    : $($head.Trim())"
    $dirty = & git status --porcelain --untracked-files=no
    if ($dirty) { Write-Stamp "  WARNING: working tree has uncommitted changes" }
}

$missing = $false
foreach ($f in @($python, $Nodes, $Edges)) {
    if (-not (Test-Path $f)) { Write-Stamp "MISSING: $f"; $missing = $true }
}
if ($missing) {
    Write-Stamp "ABORTING: a required file is missing. Nothing was run."
    exit 1
}

$results = @()

foreach ($seed in 1..$Seeds) {
    $tag = "nullseed{0:d2}" -f $seed
    $summary = Join-Path $OutDir "rank_shift_summary_$tag.txt"
    $log = Join-Path $LogDir "$tag.log"
    $err = Join-Path $LogDir "$tag.err"

    Write-Stamp ("=" * 70)
    Write-Stamp "NULL $seed of $Seeds  [$tag]"

    if ((Test-Path $summary) -and (-not $Force)) {
        Write-Stamp "  SKIP: $summary already exists (pass -Force to redo)"
        $results += [pscustomobject]@{ Seed = $seed; Status = 'skipped'; Minutes = 0 }
        continue
    }

    $argList = @('-m', 'src_prediction.runners.run_rank_shift',
                 '--max-sites', $MaxSites,
                 '--nodes', $Nodes,
                 '--edges', $Edges,
                 '--out-dir', $OutDir,
                 '--embedding', 'spectral',
                 '--null-model',
                 '--null-seed', $seed,
                 '--tag', $tag)

    $started = Get-Date
    try {
        $proc = Start-Process -FilePath $python -ArgumentList $argList `
                              -NoNewWindow -Wait -PassThru `
                              -RedirectStandardOutput $log `
                              -RedirectStandardError $err
        $code = $proc.ExitCode
    } catch {
        Write-Stamp "  LAUNCH FAILED: $($_.Exception.Message)"
        $code = -1
    }
    $mins = [math]::Round(((Get-Date) - $started).TotalMinutes, 1)

    if ($code -eq 0) {
        Write-Stamp "  OK in $mins min"
        $status = 'ok'
    } else {
        Write-Stamp "  FAILED, exit $code, after $mins min. Continuing."
        Write-Stamp "  see $err"
        $status = "failed($code)"
    }
    $results += [pscustomobject]@{ Seed = $seed; Status = $status; Minutes = $mins }
}

Write-Stamp ("=" * 70)
Write-Stamp "All nulls finished. Results:"
foreach ($r in $results) {
    Write-Stamp ("  seed {0,-4} {1,-12} {2,6} min" -f $r.Seed, $r.Status, $r.Minutes)
}
Write-Stamp "Total: $([math]::Round((($results | Measure-Object -Property Minutes -Sum).Sum), 1)) min"
Write-Stamp ""
Write-Stamp "Next: .venv312/Scripts/python -m thesis.analysis.test3_null_fdr"
Write-Stamp "Full log: $script:RunLog"
