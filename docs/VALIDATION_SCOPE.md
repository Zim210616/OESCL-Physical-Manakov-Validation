# Validation Scope

## Completed objective

The reduced physical-validation objective is complete for all three frozen operating points:

| Scenario | Dual polarization | Multichannel | Channels | Seeds | Largest symbol count |
|---|---:|---:|---:|---:|---:|
| C | Yes | Yes | 7 | 10 | 8192 |
| S | Yes | Yes | 7 | 10 | 8192 |
| C+S | Yes | Yes | 7 | 10 | 8192 |

## Physical elements represented

- dual-polarization complex envelopes;
- chromatic dispersion;
- distributed fiber attenuation;
- lumped span gain;
- approximate ASE noise;
- Manakov nonlinear factor 8/9;
- WDM frequency-offset superposition;
- center-channel extraction;
- entropy-aware BMD-rate comparison.

## Higher-fidelity items not represented

- full production-scale channel grids;
- true separated full C+S spectral occupancy;
- Raman/SRS-aware frequency-dependent gain/loss;
- calibrated transmitter and receiver hardware impairments;
- polarization-mode dispersion and adaptive MIMO equalization;
- laboratory measurements.
