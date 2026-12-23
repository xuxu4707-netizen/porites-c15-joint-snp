# Packaging adapter. Keep all outputs in a fresh directory outside the repository.
param(
    [Parameter(Mandatory)][string]$Results,
    [Parameter(Mandatory)][string]$Destination,
    [string]$Python = "python"
)
$ErrorActionPreference='Stop'
$env:PYTHONUTF8='1'
$env:PYTHONDONTWRITEBYTECODE='1'
if ($env:PYTHONOPTIMIZE) {throw 'Python assertions must be enabled.'}
if (Test-Path -LiteralPath $Destination) {throw 'Choose a new output directory.'}
$source=(Resolve-Path -LiteralPath $Results).Path
$vcf=Join-Path $source 'merged/merged.stageC_recounted.vcf.gz'
$med=Import-Csv -LiteralPath (Join-Path $source 'stats/sample_dp_medians.tsv') -Delimiter "`t"
$names=(Import-Csv -LiteralPath (Join-Path $PSScriptRoot '../samples.tsv') -Delimiter "`t").sample
if (($med.sample -join ',') -cne ($names -join ',') -or ($med.median_DP_gt_0 -join ',') -ne '8,7,10,1,1,7,10,1,9,9,9,7') {
    throw 'Input sample order or positive-depth medians differ from this study.'
}
if (!(Test-Path -LiteralPath $vcf -PathType Leaf)) {throw 'Stage C VCF not found.'}
Add-Type -Path (Join-Path $PSScriptRoot 'GroupFilter.cs')
$dest=(New-Item -ItemType Directory -Path $Destination).FullName
$tmp=(New-Item -ItemType Directory -Path (Join-Path $dest 'work')).FullName
$med | Select-Object sample,@{Name='median_positive';Expression={$_.median_DP_gt_0}} |
    Export-Csv -LiteralPath (Join-Path $dest 'coverage.tsv') -Delimiter "`t" -NoTypeInformation -Encoding utf8NoBOM
foreach($script in 'vcf.py','analyse.py','verify.py'){
    Copy-Item -LiteralPath (Join-Path $PSScriptRoot $script) -Destination $dest
}
[GroupFilter]::Run($vcf,$tmp,0)
& $Python (Join-Path $dest 'vcf.py') $tmp
if ($LASTEXITCODE -ne 0) {throw 'VCF generation failed.'}
foreach($script in 'analyse.py','verify.py'){
    & $Python (Join-Path $dest $script)
    if ($LASTEXITCODE -ne 0) {throw "$script failed."}
}
