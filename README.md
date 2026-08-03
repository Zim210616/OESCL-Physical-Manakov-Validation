# O-E-S-C-L Physical Manakov Validation Code

This standalone repository contains the code-availability package for the independent physical validation branch of the O-E-S-C-L study.

## What is included

- Single-channel dual-polarization Manakov SSFM validation for frozen C and S operating points.
- Reduced multichannel dual-polarization WDM Manakov validation for frozen C, S, and C+S operating points.
- Uniform and Maxwell–Boltzmann-shaped 16-QAM generation.
- Entropy-aware BMD-rate estimation.
- Numerical step-size checks at 4 and 8 steps per span.
- Reproduction commands for the final 7-channel, 10-seed, 8192-symbol runs.
- Curated aggregate results and an explicit scientific claim boundary.

## Scope boundary

This package is a **reduced physical Manakov validation tier**. It is not:

- a full 152-channel C+S waveform simulator;
- a Raman/SRS-aware full-band propagation engine;
- an experimentally calibrated transceiver digital twin;
- laboratory transmission validation.

The final reduced multichannel confidence intervals cross zero for C, S, and C+S. Therefore, this package does not support a claim of robust confirmed positive PCS gain.

## Environment

- Python 3.10 or newer
- NumPy
- PowerShell 5.1 or PowerShell 7+

Install the Python requirement:

```powershell
python -m pip install -r requirements.txt
```

## Quick smoke tests

Run from the repository root:

```powershell
$env:PYTHONPATH = (Get-Location).Path
python -m py_compile src\physical\dp_manakov_ssfm.py
python -m py_compile src\physical\multichannel_manakov_ssfm.py
python scripts\physical_validation\test_dp_manakov_smoke.py
python scripts\physical_validation\test_frozen_multichannel_cssc.py
```

## Reproduce the final frozen multichannel runs

```powershell
powershell -ExecutionPolicy Bypass -File scripts\physical_validation\run_final_frozen_multichannel.ps1
```

The script runs the following reduced physical protocol for C, S, and C+S:

- 7 WDM channels;
- 75 GHz spacing;
- 8 samples per symbol;
- seeds 21–30;
- 4096 symbols at 4 and 8 steps per span;
- 8192 symbols at 8 steps per span.

Results are written below `results/physical_validation/`.

## Curated results supplied with this package

The aggregate results are in:

- `results/final_frozen_multichannel_report/frozen_multichannel_cssc_final_summary.csv`
- `results/final_frozen_multichannel_report/frozen_multichannel_cssc_final_summary.md`

They were calculated from the completed local runs described in the study. Raw per-seed outputs are intentionally not fabricated in this package; the included PowerShell script regenerates them.

## Suggested code-availability statement

> The code used for the independent dual-polarization Manakov SSFM and reduced multichannel C/S/C+S validation is available at: **[INSERT PUBLIC GITHUB REPOSITORY URL]**. The repository includes the simulation code, frozen operating-point definitions, reproduction scripts, validation tests, aggregate results, and the documented claim boundary.

## Suggested repository name

`OESCL-Physical-Manakov-Validation`

## Important reporting language

Acceptable:

> The independent reduced physical Manakov branch showed that exploratory PCS tendencies weakened or became inconclusive under larger symbol counts and additional seeds. None of the frozen C, S, or C+S operating points produced a robust confirmed positive gain.

Avoid:

- “experimentally validated”;
- “full physical digital twin”;
- “full 152-channel C+S validation”;
- “confirmed PCS throughput gain.”
