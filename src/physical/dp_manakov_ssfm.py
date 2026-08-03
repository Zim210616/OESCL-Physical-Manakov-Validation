from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import numpy as np

C_LIGHT = 299_792_458.0
H_PLANCK = 6.62607015e-34


@dataclass(frozen=True)
class Scenario:
    name: str
    wavelength_nm: float
    spans: int
    span_length_km: float
    launch_power_dbm: float
    beta2_ps2_per_km: float
    gamma_w_inv_km: float
    alpha_db_per_km: float
    noise_figure_db: float
    symbol_rate_gbaud: float
    nu: float


SCENARIOS = {
    "C": Scenario("C", 1550.0, 10, 80.0, 2.0, -21.27, 1.30, 0.20, 5.0, 64.0, 0.36),
    "S": Scenario("S", 1490.0, 12, 80.0, -2.0, -18.50, 1.35, 0.22, 5.5, 64.0, 0.36),
}


def dbm_to_watt(dbm: float) -> float:
    return 1e-3 * 10.0 ** (dbm / 10.0)


def qam16_constellation() -> tuple[np.ndarray, np.ndarray]:
    levels = [-3, -1, 1, 3]
    gray = {-3: [0, 0], -1: [0, 1], 1: [1, 1], 3: [1, 0]}
    const = []
    bits = []
    for q in levels:
        for i in levels:
            const.append(i + 1j * q)
            bits.append(gray[i] + gray[q])
    const = np.asarray(const, dtype=np.complex128)
    const /= math.sqrt(float(np.mean(np.abs(const) ** 2)))
    return const, np.asarray(bits, dtype=np.int8)


def entropy_bits(prob: np.ndarray) -> float:
    p = np.asarray(prob, dtype=float)
    p = p[p > 0]
    return float(-np.sum(p * np.log2(p)))


def mb_probabilities(const: np.ndarray, nu: float) -> np.ndarray:
    weights = np.exp(-nu * np.abs(const) ** 2)
    return weights / np.sum(weights)


def parse_seeds(text: str) -> list[int]:
    out: list[int] = []
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-", 1)
            out.extend(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return sorted(set(out))


def sample_symbols(rng: np.random.Generator, const: np.ndarray, prob: np.ndarray, n: int) -> np.ndarray:
    indices = rng.choice(len(const), size=n, replace=True, p=prob)
    return const[indices]


def posterior_bit_entropy_sum(y: np.ndarray, const: np.ndarray, bits: np.ndarray, prob: np.ndarray, sigma2: float) -> float:
    sigma2 = max(float(sigma2), 1e-14)
    log_prior = np.log(np.maximum(prob, 1e-300))
    total = np.zeros(bits.shape[1], dtype=float)
    count = 0
    for start in range(0, len(y), 512):
        yy = y[start:start + 512]
        metric = -(np.abs(yy[:, None] - const[None, :]) ** 2) / sigma2 + log_prior[None, :]
        metric -= np.max(metric, axis=1, keepdims=True)
        post = np.exp(metric)
        post /= np.sum(post, axis=1, keepdims=True)
        for k in range(bits.shape[1]):
            p1 = np.sum(post[:, bits[:, k] == 1], axis=1)
            p1 = np.clip(p1, 1e-12, 1.0 - 1e-12)
            total[k] += float(np.sum(-(p1 * np.log2(p1) + (1.0 - p1) * np.log2(1.0 - p1))))
        count += len(yy)
    return float(np.sum(total / max(count, 1)))


def estimate_bmd_rate(tx: np.ndarray, rx: np.ndarray, const: np.ndarray, bits: np.ndarray, prob: np.ndarray) -> tuple[float, float]:
    denominator = np.vdot(tx, tx)
    gain = np.vdot(tx, rx) / denominator if abs(denominator) >= 1e-30 else 1.0 + 0j
    rx_equalized = rx / gain if abs(gain) >= 1e-30 else rx
    noise_variance = float(np.mean(np.abs(rx_equalized - tx) ** 2))
    rate = max(0.0, entropy_bits(prob) - posterior_bit_entropy_sum(rx_equalized, const, bits, prob, noise_variance))
    return float(rate), noise_variance


def propagate_dp_manakov(ax: np.ndarray, ay: np.ndarray, scenario: Scenario, steps_per_span: int, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    if steps_per_span < 1:
        raise ValueError("steps_per_span must be at least one")
    n = len(ax)
    symbol_rate = scenario.symbol_rate_gbaud * 1e9
    omega = 2.0 * np.pi * np.fft.fftfreq(n, d=1.0 / symbol_rate)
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
    ase_power = H_PLANCK * optical_frequency * (span_gain_power - 1.0) * noise_factor * symbol_rate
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


def run_one(scenario: Scenario, seed: int, symbols: int, steps_per_span: int) -> dict:
    rng = np.random.default_rng(seed)
    const, bits = qam16_constellation()
    uniform_prob = np.ones(len(const)) / len(const)
    pcs_prob = mb_probabilities(const, scenario.nu)
    polarization_scale = math.sqrt(dbm_to_watt(scenario.launch_power_dbm) / 2.0)
    ux = sample_symbols(rng, const, uniform_prob, symbols)
    uy = sample_symbols(rng, const, uniform_prob, symbols)
    px = sample_symbols(rng, const, pcs_prob, symbols)
    py = sample_symbols(rng, const, pcs_prob, symbols)
    rux, ruy = propagate_dp_manakov(ux * polarization_scale, uy * polarization_scale, scenario, steps_per_span, rng)
    rpx, rpy = propagate_dp_manakov(px * polarization_scale, py * polarization_scale, scenario, steps_per_span, rng)
    rux, ruy, rpx, rpy = (rux / polarization_scale, ruy / polarization_scale, rpx / polarization_scale, rpy / polarization_scale)
    ru_x, nu_x = estimate_bmd_rate(ux, rux, const, bits, uniform_prob)
    ru_y, nu_y = estimate_bmd_rate(uy, ruy, const, bits, uniform_prob)
    rp_x, np_x = estimate_bmd_rate(px, rpx, const, bits, pcs_prob)
    rp_y, np_y = estimate_bmd_rate(py, rpy, const, bits, pcs_prob)
    uniform_rate = 0.5 * (ru_x + ru_y)
    pcs_rate = 0.5 * (rp_x + rp_y)
    uniform_noise = 0.5 * (nu_x + nu_y)
    pcs_noise = 0.5 * (np_x + np_y)
    return {
        "scenario": scenario.name,
        "seed": seed,
        "symbols": symbols,
        "steps_per_span": steps_per_span,
        "spans": scenario.spans,
        "launch_power_dbm": scenario.launch_power_dbm,
        "nu": scenario.nu,
        "uniform_bmd_rate_bit_per_symbol": uniform_rate,
        "pcs_bmd_rate_bit_per_symbol": pcs_rate,
        "delta_bmd_gain_bit_per_symbol": pcs_rate - uniform_rate,
        "uniform_gsnr_db": 10.0 * math.log10(1.0 / max(uniform_noise, 1e-30)),
        "pcs_gsnr_db": 10.0 * math.log10(1.0 / max(pcs_noise, 1e-30)),
        "model": "physical_dp_manakov_ssfm_reduced_v1",
    }


def summarize(rows: list[dict]) -> dict:
    gains = np.asarray([float(row["delta_bmd_gain_bit_per_symbol"]) for row in rows])
    n = len(gains)
    avg = float(np.mean(gains))
    std = float(np.std(gains, ddof=1)) if n > 1 else 0.0
    half = 1.96 * std / math.sqrt(n) if n > 1 else 0.0
    return {
        "scenario": rows[0]["scenario"], "n": n,
        "mean_delta_bmd_gain_bit_per_symbol": avg,
        "std_delta_bmd_gain_bit_per_symbol": std,
        "ci95_lower_normal_approx": avg - half,
        "ci95_upper_normal_approx": avg + half,
        "status_note": "reduced_physical_validation_not_final_experiment",
        "model": "physical_dp_manakov_ssfm_reduced_v1",
    }


def write_outputs(rows: list[dict], out_dir: Path, scenario_name: str) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    csv_path = out_dir / f"dp_manakov_{scenario_name}_{stamp}.csv"
    json_path = out_dir / f"dp_manakov_{scenario_name}_{stamp}.summary.json"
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
    parser.add_argument("--scenario", choices=sorted(SCENARIOS), required=True)
    parser.add_argument("--seeds", default="21")
    parser.add_argument("--symbols", type=int, default=128)
    parser.add_argument("--steps-per-span", type=int, default=1)
    parser.add_argument("--out-dir", default="results/physical_validation/dp_smoke")
    args = parser.parse_args()
    rows = []
    for i, seed in enumerate(parse_seeds(args.seeds), start=1):
        print(f"[{i}] Running scenario={args.scenario}, seed={seed}")
        rows.append(run_one(SCENARIOS[args.scenario], seed, args.symbols, args.steps_per_span))
    write_outputs(rows, Path(args.out_dir), args.scenario)


if __name__ == "__main__":
    main()
