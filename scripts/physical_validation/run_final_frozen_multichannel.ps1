param(
    [string]$Python = "python",
    [string]$Seeds = "21-30",
    [int]$Channels = 7,
    [double]$SpacingGHz = 75,
    [int]$SamplesPerSymbol = 8
)

$ErrorActionPreference = "Stop"
Set-Location (Resolve-Path (Join-Path $PSScriptRoot "..\.."))
$env:PYTHONPATH = (Get-Location).Path

& $Python -m py_compile src\physical\dp_manakov_ssfm.py
& $Python -m py_compile src\physical\multichannel_manakov_ssfm.py
& $Python scripts\physical_validation\test_dp_manakov_smoke.py
& $Python scripts\physical_validation\test_frozen_multichannel_cssc.py

foreach ($Scenario in @("C", "S", "CS")) {
    foreach ($Steps in @(4, 8)) {
        $Out = "results\physical_validation\raw\${Scenario}_4096_steps${Steps}_10seed"
        & $Python src\physical\multichannel_manakov_ssfm.py `
            --scenario $Scenario `
            --seeds $Seeds `
            --symbols 4096 `
            --steps-per-span $Steps `
            --n-channels $Channels `
            --spacing-ghz $SpacingGHz `
            --sps $SamplesPerSymbol `
            --out-dir $Out
    }

    $OutFinal = "results\physical_validation\raw\${Scenario}_8192_steps8_10seed"
    & $Python src\physical\multichannel_manakov_ssfm.py `
        --scenario $Scenario `
        --seeds $Seeds `
        --symbols 8192 `
        --steps-per-span 8 `
        --n-channels $Channels `
        --spacing-ghz $SpacingGHz `
        --sps $SamplesPerSymbol `
        --out-dir $OutFinal
}

Write-Host "Frozen C/S/C+S reduced multichannel validation completed."
