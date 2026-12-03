param(
  [Parameter(Mandatory=$true)][string]$Rscript,
  [Parameter(Mandatory=$true)][string]$BaselineLibrary,
  [Parameter(Mandatory=$true)][string]$CurrentLibrary,
  [Parameter(Mandatory=$true)][string]$Fixture,
  [Parameter(Mandatory=$true)][string]$Output
)
$ErrorActionPreference='Stop'
$Rscript=(Resolve-Path -LiteralPath $Rscript).Path
$BaselineLibrary=(Resolve-Path -LiteralPath $BaselineLibrary).Path
$CurrentLibrary=(Resolve-Path -LiteralPath $CurrentLibrary).Path
$Fixture=(Resolve-Path -LiteralPath $Fixture).Path
if(Test-Path -LiteralPath $Output){throw 'Use a fresh benchmark output directory'}
New-Item -ItemType Directory -Path $Output | Out-Null
$worker=Join-Path $PSScriptRoot 'benchmark_pipeline_optimizations.R'
$env:OMP_NUM_THREADS='1';$env:OPENBLAS_NUM_THREADS='1';$env:MKL_NUM_THREADS='1'
$reference=$null;$allRows=@();$receipts=@()
foreach($round in 0..3) {
  $order=if($round -eq 2){@('current','baseline')}else{@('baseline','current')}
  foreach($label in $order) {
    $name=if($round -eq 0){"warmup-$label"}else{"pair-$round-$label"}
    $folder=Join-Path $Output $name
    $library=if($label -eq 'baseline'){$BaselineLibrary}else{$CurrentLibrary}
    $log=Join-Path $Output "$name.log"
    Write-Output "BEGIN $name"
    & $Rscript --vanilla $worker run $library $Fixture $folder $label *> $log
    if($LASTEXITCODE -ne 0){Get-Content -LiteralPath $log -Tail 25;throw "Worker failed: $name"}
    $artifacts=@('pedigree.hap','pedigree.bim','pedigree.fam','founder_write.hap','founder_write.bim','founder_write.fam','founder_read.hap','founder_read.bim','founder_read.fam','genetic_sparse.rds','genetic_dense.rds')
    $hashes=@{}
    foreach($artifact in $artifacts){$hashes[$artifact]=(Get-FileHash -LiteralPath (Join-Path $folder $artifact) -Algorithm SHA256).Hash}
    if($null -eq $reference){$reference=$hashes}else{
      foreach($artifact in $artifacts){if($hashes[$artifact] -ne $reference[$artifact]){throw "Output parity failed: $name $artifact"}}
    }
    $hashes | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $folder 'parity-sha256.json')
    $rows=Import-Csv -LiteralPath (Join-Path $folder 'timings.csv')
    foreach($row in $rows){$row | Add-Member -NotePropertyName pair -NotePropertyValue $round}
    if($round -ne 0){$allRows+=$rows}
    $receipts+=@{name=$name;pair=$round;label=$label;parity='passed';log=$log}
    $total=($rows|ForEach-Object{[double]$_.elapsed}|Measure-Object -Sum).Sum
    Write-Output "END $name measured-stage-seconds=$total parity=passed"
  }
}
$allRows | Export-Csv -LiteralPath (Join-Path $Output 'measured-timings.csv') -NoTypeInformation
@{receipts=$receipts;artifact_sha256=$reference;worker_sha256=(Get-FileHash -LiteralPath $worker -Algorithm SHA256).Hash;
  runner_sha256=(Get-FileHash -LiteralPath $PSCommandPath -Algorithm SHA256).Hash;fixture_sha256=(Get-FileHash -LiteralPath (Join-Path $Fixture 'fixture.rds') -Algorithm SHA256).Hash} |
  ConvertTo-Json -Depth 6 | Set-Content -LiteralPath (Join-Path $Output 'receipts.json')
Write-Output 'PAIRED_BENCHMARK_COMPLETE'