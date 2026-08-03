from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.physical.dp_manakov_ssfm import (
    C_LIGHT,
    H_PLANCK,
    dbm_to_watt,
    estimate_bmd_rate,
    mb_probabilities,
    parse_seeds,
    qam16_constellation,
    sample_symbols,
)


@dataclass(frozen=True)
class WdmScenario:
    name: str
    wavelength_nm: float
    spans: int
    span_length_km: float
    launch_power_dbm_per_channel: float
    beta2_ps2_per_km: float
    gamma_w_inv_km: float
    alpha_db_per_km: float
    noise_figure_db: float
    symbol_rate_gbaud: float
    nu: float


SCENARIOS = {
    "C": WdmScenario("C", 1550.0, 10, 80.0, 2.0, -21.27, 1.30, 0.20, 5.0, 64.0, 0.36),
    "S": WdmScenario("S", 1490.0, 12, 80.0, -2.0, -18.50, 1.35, 0.22, 5.5, 64.0, 0.36),
    "CS": WdmScenario("CS", 1520.0, 12, 80.0, 0.0, -20.00, 1.32, 0.21, 5.5, 64.0, 0.36),
}


def channel_offsets_hz(n_channels: int, spacing_ghz: float) -> np.ndarray:
    if n_channels < 1 or n_channels % 2 != 1:
        raise ValueError("n_channels must be a positive odd integer")
    return (np.arange(n_channels) - n_channels // 2) * spacing_ghz * 1e9


def upsample_rect(symbols: np.ndarray, samples_per_symbol: int) -> np.ndarray:
    return np.repeat(symbols, samples_per_symbol).astype(np.complex128)


def downsample_rect(samples: np.ndarray, samples_per_symbol: int, n_symbols: int) -> np.ndarray:
    trimmed = samples[: n_symbols * samples_per_symbol]
    return np.mean(trimmed.reshape(n_symbols, samples_per_symbol), axis=1)


def build_wdm_field(
    scenario: WdmScenario,
    seed: int,
    n_symbols: int,
    n_channels: int,
    spacing_ghz: float,
    samples_per_symbol: int,
    test_pcs: bool,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    const, bits = qam16_constellation()
    uniform_prob = np.ones(len(const)) / len(const)
    pcs_prob = mb_probabilities(const, scenario.nu)
    offsets = channel_offsets_hz(n_channels, spacing_ghz)
    test_index = n_channels // 2
    symbol_rate = scenario.symbol_rate_gbaud * 1e9
    sample_rate = symbol_rate * samples_per_symbol
    n_samples = n_symbols * samples_per_symbol
    time = np.arange(n_samples, dtype=float) / sample_rate
    polarization_scale = math.sqrt(dbm_to_watt(scenario.launch_power_dbm_per_channel) / 2.0)
    ax = np.zeros(n_samples, dtype=np.complex128)
    ay = np.zeros(n_samples, dtype=np.complex128)
    tx_test_x = tx_test_y = None

    for channel, offset in enumerate(offsets):
        if channel == test_index:
            rng_x = np.random.default_rng(seed * 100_000 + 10_000 + channel)
            rng_y = np.random.default_rng(seed * 100_000 + 20_000 + channel)
            probability = pcs_prob if test_pcs else uniform_prob
        else:
            rng_x = np.random.default_rng(seed * 100_000 + 30_000 + channel)
            rng_y = np.random.default_rng(seed * 100_000 + 40_000 + channel)
            probability = uniform_prob
        sx = sample_symbols(rng_x, const, probability, n_symbols)
        sy = sample_symbols(rng_y, const, probability, n_symbols)
        if channel == test_index:
            tx_test_x, tx_test_y = sx, sy
        carrier = np.exp(1j * 2.0 * np.pi * offset * time)
        ax += polarization_scale * upsample_rect(sx, samples_per_symbol) * carrier
        ay += polarization_scale * upsample_rect(sy, samples_per_symbol) * carrier

    if tx_test_x is None or tx_test_y is None:
        raise RuntimeError("Center channel was not generated")
    return ax, ay, tx_test_x, tx_test_y, const, bits


def propagate_wdm_manakov(
    ax: np.ndarray,
    ay: np.ndarray,
    scenario: WdmScenario,
    steps_per_span: int,
    samples_per_symbol: int,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray]:
    if steps_per_span < 1:
        raise ValueError("steps_per_span must be at least one")
    n = len(ax)
    symbol_rate = scenario.symbol_rate_gbaud * 1e9
    sample_rate = symbol_rate * samples_per_symbol
    omega = 2.0 * np.pi * np.fft.fftfreq(n, d=1.0 / sample_rate)
    beta2 = scenario.beta2_ps2_per_km * 1e-27
    gamma = scenario.gamma_w_inv_km / 1000.0
    alpha_np_per_m = scenario.alpha_db_per_km * math.log(10.0) / 10.0 / 1000.0
    span_m = scenario.span_length_km * 1000.0
    dz_m = span_m / steps_per_span
    half = dz_m / 2.0
    amplitude_half = math.exp(-alpha_np_per_m * half / 2.0)
    dispersion_half = np.exp(0.5j * beta2 * omega**2 * half)
    span_loss_power = math.exp(-alpha_np_per_m * span_m)
    span_gain_power = 1.0 / span_loss_power
    span_gain_amplitude = math.sqrt(span_gain_power)
    optical_frequency = C_LIGHT / (scenario.wavelength_nm * 1e-9)
    noise_factor = 10.0 ** (scenario.noise_figure_db / 10.0)
    ase_power = H_PLANCK * optical_frequency * (span_gain_power - 1.0) * noise_factor * sample_rate
    ase_sigma = math.sqrt(max(ase_power, 0.0) / 2.0)
    ax = np.asarray(ax, dtype=np.complex128).copy()
    ay = np.asarray(ay, dtype=np.complex128).copy()

    def linear_half(field: np.ndarray) -> np.ndarray:
        return np.fft.ifft(np.fft.fft(field) * dispersion_half) * amplitude_half

    for _ in range(scenario.spans):
        for _ in range(steps_per_span):
            ax = linear_half(ax)
            ay = linear_half(ay)
            total_power = np.abs(ax) ** 2 + np.abs(ay) ** 2
            rotation = np.exp(1j * (8.0 / 9.0) * gamma * total_power * dz_m)
            ax *= rotation
            ay *= rotation
            ax = linear_half(ax)
            ay = linear_half(ay)
        ax *= span_gain_amplitude
        ay *= span_gain_amplitude
        ax += ase_sigma * (rng.normal(size=n) + 1j * rng.normal(size=n))
        ay += ase_sigma * (rng.normal(size=n) + 1j * rng.normal(size=n))
    return ax, ay


def extract_center_channel(rx: np.ndarray, scenario: WdmScenario, n_symbols: int, samples_per_symbol: int) -> np.ndarray:
    symbol_rate = scenario.symbol_rate_gbaud * 1e9
    sample_rate = symbol_rate * samples_per_symbol
    frequencies = np.fft.fftfreq(len(rx), d=1.0 / sample_rate)
    spectrum = np.fft.fft(rx)
    spectrum[np.abs(frequencies) > 0.55 * symbol_rate] = 0.0
    return downsample_rect(np.fft.ifft(spectrum), samples_per_symbol, n_symbols)


def run_one(
    scenario: WdmScenario,
    seed: int,
    symbols: int,
    steps_per_span: int,
    n_channels: int,
    spacing_ghz: float,
    samples_per_symbol: int,
) -> dict:
    uniform_noise_rng = np.random.default_rng(seed * 12345 + 1)
    pcs_noise_rng = np.random.default_rng(seed * 12345 + 2)
    ax_u, ay_u, tx_ux, tx_uy, const, bits = build_wdm_field(
        scenario, seed, symbols, n_channels, spacing_ghz, samples_per_symbol, False
    )
    ax_p, ay_p, tx_px, tx_py, _, _ = build_wdm_field(
        scenario, seed, symbols, n_channels, spacing_ghz, samples_per_symbol, True
    )
    rx_ux_full, rx_uy_full = propagate_wdm_manakov(
        ax_u, ay_u, scenario, steps_per_span, samples_per_symbol, uniform_noise_rng
    )
    rx_px_full, rx_py_full = propagate_wdm_manakov(
        ax_p, ay_p, scenario, steps_per_span, samples_per_symbol, pcs_noise_rng
    )
    polarization_scale = math.sqrt(dbm_to_watt(scenario.launch_power_dbm_per_channel) / 2.0)
    rx_ux = extract_center_channel(rx_ux_full, scenario, symbols, samples_per_symbol) / polarization_scale
    rx_uy = extract_center_channel(rx_uy_full, scenario, symbols, samples_per_symbol) / polarization_scale
    rx_px = extract_center_channel(rx_px_full, scenario, symbols, samples_per_symbol) / polarization_scale
    rx_py = extract_center_channel(rx_py_full, scenario, symbols, samples_per_symbol) / polarization_scale
    uniform_prob = np.ones(len(const)) / len(const)
    pcs_prob = mb_probabilities(const, scenario.nu)
    ru_x, nu_x = estimate_bmd_rate(tx_ux, rx_ux, const, bits, uniform_prob)
    ru_y, nu_y = estimate_bmd_rate(tx_uy, rx_uy, const, bits, uniform_prob)
    rp_x, np_x = estimate_bmd_rate(tx_px, rx_px, const, bits, pcs_prob)
    rp_y, np_y = estimate_bmd_rate(tx_py, rx_py, const, bits, pcs_prob)
    uniform_rate = 0.5 * (ru_x + ru_y)
    pcs_rate = 0.5 * (rp_x + rp_y)
    uniform_noise = 0.5 * (nu_x + nu_y)
    pcs_noise = 0.5 * (np_x + np_y)
    return {
        "scenario": scenario.name,
        "seed": seed,
        "symbols": symbols,
        "steps_per_span": steps_per_span,
        "sps": samples_per_symbol,
        "n_channels": n_channels,
        "spacing_ghz": spacing_ghz,
        "spans": scenario.spans,
        "launch_power_dbm_per_channel": scenario.launch_power_dbm_per_channel,
        "nu": scenario.nu,
        "uniform_bmd_rate_bit_per_symbol": uniform_rate,
        "pcs_bmd_rate_bit_per_symbol": pcs_rate,
        "delta_bmd_gain_bit_per_symbol": pcs_rate - uniform_rate,
        "uniform_gsnr_db": 10.0 * math.log10(1.0 / max(uniform_noise, 1e-30)),
        "pcs_gsnr_db": 10.0 * math.log10(1.0 / max(pcs_noise, 1e-30)),
        "model": "physical_multichannel_manakov_wdm_reduced_v1",
    }


def summarize(rows: list[dict]) -> dict:
    gains = np.asarray([float(row["delta_bmd_gain_bit_per_symbol"]) for row in rows])
    n = len(gains)
    avg = float(np.mean(gains))
    std = float(np.std(gains, ddof=1)) if n > 1 else 0.0
    half = 1.96 * std / math.sqrt(n) if n > 1 else 0.0
    first = rows[0]
    return {
        "scenario": first["scenario"], "n": n, "symbols": first["symbols"],
        "steps_per_span": first["steps_per_span"], "sps": first["sps"],
        "n_channels": first["n_channels"], "spacing_ghz": first["spacing_ghz"],
        "mean_delta_bmd_gain_bit_per_symbol": avg,
        "std_delta_bmd_gain_bit_per_symbol": std,
        "ci95_lower_normal_approx": avg - half,
        "ci95_upper_normal_approx": avg + half,
        "status_note": "reduced_multichannel_physical_validation_not_full_band",
        "model": "physical_multichannel_manakov_wdm_reduced_v1",
    }


def write_outputs(rows: list[dict], out_dir: Path, scenario_name: str) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    csv_path = out_dir / f"multichannel_manakov_{scenario_name}_{stamp}.csv"
    json_path = out_dir / f"multichannel_manakov_{scenario_name}_{stamp}.summary.json"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader(); writer.writerows(rows)
    summary = summarize(rows)
    json_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Wrote {csv_path}")
    print(f"Wrote {json_path}")
    print(json.dumps(summary, indent=2))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--scenario", choices=sorted(SCENARIOS), default="CS")
    parser.add_argument("--seeds", default="21")
    parser.add_argument("--symbols", type=int, default=128)
    parser.add_argument("--steps-per-span", type=int, default=1)
    parser.add_argument("--n-channels", type=int, default=7)
    parser.add_argument("--spacing-ghz", type=float, default=75.0)
    parser.add_argument("--sps", type=int, default=8)
    parser.add_argument("--out-dir", default="results/physical_validation/multichannel_smoke")
    args = parser.parse_args()
    seeds = parse_seeds(args.seeds)
    rows = []
    for i, seed in enumerate(seeds, start=1):
        print(
            f"[{i}/{len(seeds)}] scenario={args.scenario}, seed={seed}, symbols={args.symbols}, "
            f"steps={args.steps_per_span}, nch={args.n_channels}, spacing={args.spacing_ghz} GHz, sps={args.sps}"
        )
        rows.append(run_one(
            SCENARIOS[args.scenario], seed, args.symbols, args.steps_per_span,
            args.n_channels, args.spacing_ghz, args.sps
        ))
    write_outputs(rows, Path(args.out_dir), args.scenario)


if __name__ == "__main__":
    main()
