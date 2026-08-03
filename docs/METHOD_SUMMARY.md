# Method Summary

## Single-channel physical branch

The single-channel branch propagates independent x- and y-polarization complex envelopes through repeated fiber spans using a symmetric split-step Fourier method. Each nonlinear step applies the Manakov phase rotation

`exp(j * (8/9) * gamma * (|Ax|^2 + |Ay|^2) * dz)`.

Distributed attenuation is applied within each linear half-step, while lumped span gain and approximate ASE noise are applied after each span.

## Reduced multichannel branch

An odd WDM channel grid is generated so that one channel is located at baseband. Independent dual-polarization symbol streams are frequency shifted and superposed. The aggregate fields are propagated with the same Manakov SSFM. The center channel is downconverted, ideally low-pass filtered, downsampled, and evaluated.

## Frozen operating points

| Scenario | Wavelength | Spans | Per-channel launch | beta2 | gamma | attenuation | NF |
|---|---:|---:|---:|---:|---:|---:|---:|
| C | 1550 nm | 10 | +2 dBm | -21.27 ps^2/km | 1.30 1/W/km | 0.20 dB/km | 5.0 dB |
| S | 1490 nm | 12 | -2 dBm | -18.50 ps^2/km | 1.35 1/W/km | 0.22 dB/km | 5.5 dB |
| C+S reduced proxy | 1520 nm | 12 | 0 dBm | -20.00 ps^2/km | 1.32 1/W/km | 0.21 dB/km | 5.5 dB |

All use 64 GBd and shaping parameter nu = 0.36.
