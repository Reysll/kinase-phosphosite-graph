<#
  Test 3, overnight: kinase rank shift on the rebuilt union graph.

  Six runs, two passes each. Two embeddings crossed with three modes:

    embedding  concat    seed-averaged node2vec (42, 7, 13) + repaired spectral
               spectral  repaired spectral alone

    mode       healthy_vs_cancer  the comparison of interest
               seedcontrol        the same healthy graph twice, different seeds
               nullmodel          healthy vs a degree-preserving rewiring of
                                  the cancer co-phosphorylation edges

  A kinase counts as shifted only if its healthy-vs-cancer shift beats BOTH
  of its controls. The controls are run per embedding because each has its own
  noise floor; a concat threshold does not apply to a spectral run.

  Every run uses the spectral repair (drop_null_space). Without it the
  embedding is a function of the graph AND the seed, which is why the first
  Test 3 pass was indistinguishable from its own seed control.

  Completed runs are skipped on the strength of their summary file, so the
  script can be re-run after a failure or an interruption without repeating
  work. A failing run does not stop the others.

  The graph this reads is the 2026-11-03 union rebuild, which carries the
  DEPOD multi-site expansion and the STRING protein.info symbol mapping. It
  was built twice and the two runs are byte-identical. To rebuild it:
    .venv312\Scripts\python.exe -m src.graph.rebuild_network --node-set union

  Start it with:
    powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'thesis\analysis\run_test3.ps1'"
#>

param(
    [int]$MaxSites = 150,
    [string]$Nodes = "outputs/rebuild_union_nodes.csv.gz",
    [string]$Edges = "outputs/rebuild_union_edges.csv.gz",
    [string]$Meta = "outputs/rebuild_union_meta.json",
    [string]$OutDir = "outputs_prediction/rank_shift",
    [string]$LogDir = "outputs_prediction/rank_shift/logs",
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

# --- preflight ---------------------------------------------------------------

New-Item -ItemType Directory -Force -Path $OutDir  | Out-Null
New-Item -ItemType Directory -Force -Path $LogDir  | Out-Null
$script:RunLog = Join-Path $LogDir ("run_test3_" + (Get-Date -Format 'yyyyMMdd_HHmmss') + ".log")

Write-Stamp "Test 3 overnight run starting"
Write-Stamp "  max sites : $MaxSites"
Write-Stamp "  nodes     : $Nodes"
Write-Stamp "  edges     : $Edges"

# Provenance. Which graph these results came from, and which commit built it,
# so a run can be traced back later. The 2026-11-02 build could not be, which
# is why its pathway-edge count is still unexplained.
foreach ($f in @($Nodes, $Edges)) {
    if (Test-Path $f) {
        $i = Get-Item $f
        Write-Stamp ("  graph file: {0}  {1:N1} MB  modified {2:yyyy-MM-dd HH:mm:ss}" -f `
                     $i.Name, ($i.Length / 1MB), $i.LastWriteTime)
    }
}

if (Test-Path $Meta) {
    try {
        $m = Get-Content $Meta -Raw | ConvertFrom-Json
        Write-Stamp "  BUILD COMMIT         : $($m.git_commit)"
        Write-Stamp "  build node_set       : $($m.node_set)"
        Write-Stamp "  build ppase expanded : $($m.expand_ppase_multisite)"
        Write-Stamp "  build ptmcode2       : $($m.include_ptmcode2)"
        Write-Stamp "  build nodes / edges  : $($m.nodes) / $($m.edges)"
        Write-Stamp "  build symbols renamed: $($m.symbols_renamed)  ambiguous: $($m.symbols_ambiguous)"
        if ("$($m.git_commit)" -like "*dirty*") {
            Write-Stamp "  WARNING: the graph was built from an uncommitted working tree"
        }
    } catch {
        Write-Stamp "  WARNING: could not read $Meta : $($_.Exception.Message)"
    }
} else {
    Write-Stamp "  WARNING: $Meta not found, build provenance unknown"
}

$head = & git rev-parse HEAD
if ($LASTEXITCODE -eq 0) {
    Write-Stamp "  CODE COMMIT (now)    : $($head.Trim())"
    $dirty = & git status --porcelain --untracked-files=no
    if ($dirty) { Write-Stamp "  WARNING: working tree has uncommitted changes" }
}

$missing = $false
foreach ($f in @($python, $Nodes, $Edges)) {
    if (-not (Test-Path $f)) {
        Write-Stamp "MISSING: $f"
        $missing = $true
    }
}
if ($missing) {
    Write-Stamp "ABORTING: a required file is missing. Nothing was run."
    exit 1
}

# --- the six runs ------------------------------------------------------------

$runs = @(
    @{ Tag = 'healthy_vs_cancer_concat'
       Desc = 'concat, healthy vs cancer'
       Args = @('--embedding', 'concat', '--node2vec-seeds', '42,7,13') }

    @{ Tag = 'seedcontrol_concat'
       Desc = 'concat, seed control'
       Args = @('--embedding', 'concat', '--node2vec-seeds', '42,7,13', '--seed-control') }

    @{ Tag = 'nullmodel_concat'
       Desc = 'concat, degree-preserving null'
       Args = @('--embedding', 'concat', '--node2vec-seeds', '42,7,13', '--null-model') }

    @{ Tag = 'healthy_vs_cancer_spectral'
       Desc = 'spectral only, healthy vs cancer'
       Args = @('--embedding', 'spectral') }

    @{ Tag = 'seedcontrol_spectral'
       Desc = 'spectral only, seed control'
       Args = @('--embedding', 'spectral', '--seed-control') }

    @{ Tag = 'nullmodel_spectral'
       Desc = 'spectral only, degree-preserving null'
       Args = @('--embedding', 'spectral', '--null-model') }
)

$results = @()
$n = 0

foreach ($run in $runs) {
    $n++
    $tag = $run.Tag
    $summary = Join-Path $OutDir "rank_shift_summary_$tag.txt"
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
                 '--max-sites', $MaxSites,
                 '--nodes', $Nodes,
                 '--edges', $Edges,
                 '--out-dir', $OutDir,
                 '--tag', $tag) + $run.Args

    Write-Stamp "  cmd: $python $($argList -join ' ')"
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
    $results += [pscustomobject]@{ Run = $tag; Status = $status; Minutes = $mins }
}

# --- roll-up -----------------------------------------------------------------

Write-Stamp ("=" * 70)
Write-Stamp "All runs finished. Results:"
foreach ($r in $results) {
    Write-Stamp ("  {0,-28} {1,-12} {2,6} min" -f $r.Run, $r.Status, $r.Minutes)
}
Write-Stamp "Total: $([math]::Round((($results | Measure-Object -Property Minutes -Sum).Sum), 1)) min"
Write-Stamp ""
Write-Stamp "Next: compare each healthy_vs_cancer run against its OWN two controls."
Write-Stamp "A kinase is a candidate only if its shift beats both."
Write-Stamp "Per-kinase tables: $OutDir\ks_<tag>.csv"
Write-Stamp "Full log: $script:RunLog"
