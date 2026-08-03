from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
from statistics import mean, stdev

T_CRITICAL_95 = {2: 12.706, 3: 4.303, 4: 3.182, 5: 2.776, 6: 2.571, 7: 2.447, 8: 2.365, 9: 2.306, 10: 2.262}


def summarize(path: Path) -> dict:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    gains = [float(row["delta_bmd_gain_bit_per_symbol"]) for row in rows]
    n = len(gains)
    avg = mean(gains)
    std = stdev(gains) if n > 1 else 0.0
    critical = T_CRITICAL_95.get(n, 1.96) if n > 1 else 0.0
    half = critical * std / math.sqrt(n) if n > 1 else 0.0
    return {"file": str(path), "n": n, "mean": avg, "std": std, "ci95_lower": avg-half, "ci95_upper": avg+half}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("root", nargs="?", default="results/physical_validation/raw")
    args = parser.parse_args()
    paths = sorted(Path(args.root).rglob("multichannel_manakov_*.csv"))
    if not paths:
        raise SystemExit(f"No result CSV files found below {args.root}")
    for path in paths:
        print(summarize(path))


if __name__ == "__main__":
    main()
