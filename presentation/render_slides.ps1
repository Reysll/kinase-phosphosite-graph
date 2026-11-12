# Render every slide of a deck to PNG with PowerPoint (for checking layout).
#   powershell -NoProfile -File presentation\render_slides.ps1 [-Deck path] [-Out dir]
param(
    [string]$Deck = "presentation\CWRU_results_2026-11-13.pptx",
    [string]$Out = "presentation\render"
)
$ErrorActionPreference = 'Stop'
$deckPath = (Resolve-Path $Deck).Path
New-Item -ItemType Directory -Force -Path $Out | Out-Null
$outPath = (Resolve-Path $Out).Path
$pp = New-Object -ComObject PowerPoint.Application
$pres = $pp.Presentations.Open($deckPath, $true, $false, $false)
for ($i = 1; $i -le $pres.Slides.Count; $i++) {
    $pres.Slides.Item($i).Export((Join-Path $outPath ("slide_{0:d2}.png" -f $i)), "PNG", 1600, 900)
}
$n = $pres.Slides.Count
$pres.Close(); $pp.Quit()
Write-Host "rendered $n slides to $outPath"
