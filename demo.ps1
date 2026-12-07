param([string]$OutDir = "demo-run", [string]$Pairtrace)
$ErrorActionPreference = 'Stop'
Push-Location $PSScriptRoot
try {
    if (!$Pairtrace -and (Test-Path -LiteralPath "$PSScriptRoot/bin/pairtrace.exe")) {
        $Pairtrace = "$PSScriptRoot/bin/pairtrace.exe"
    }
    if (!$Pairtrace) {
        cargo build --release --locked
        if ($LASTEXITCODE) { throw 'Cargo build failed' }
        $build = cargo metadata --format-version 1 --no-deps | ConvertFrom-Json
        $Pairtrace = Join-Path $build.target_directory 'release/pairtrace.exe'
    }
    if (Test-Path -LiteralPath $OutDir) { throw "Output exists: $OutDir" }
    $dir = New-Item -ItemType Directory -Path $OutDir -ErrorAction Stop
    & $Pairtrace prepare --raw-r1 fixtures/raw_R1.fq --raw-r2 fixtures/raw_R2.fq --left-r1 fixtures/left_R1.fq --left-r2 fixtures/left_R2.fq --right-r1 fixtures/right_R1.fq --right-r2 fixtures/right_R2.fq --cohort-size 12 --out-dir "$dir/inputs"
    if ($LASTEXITCODE) { throw 'Preparation failed' }
    & $Pairtrace compare --synthetic --manifest "$dir/inputs/cohort.tsv" --left-bam fixtures/left.sam --right-bam fixtures/right.sam --out-dir "$dir/results"
    if ($LASTEXITCODE) { throw 'Comparison failed' }
    Get-Content "$dir/results/summary.md"
} finally { Pop-Location }
