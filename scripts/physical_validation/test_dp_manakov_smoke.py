from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.physical.dp_manakov_ssfm import SCENARIOS, mb_probabilities, parse_seeds, qam16_constellation, run_one


def main() -> None:
    assert parse_seeds("21-23") == [21, 22, 23]
    const, bits = qam16_constellation()
    assert len(const) == 16 and bits.shape == (16, 4)
    assert abs(float(mb_probabilities(const, 0.36).sum()) - 1.0) < 1e-12
    row = run_one(SCENARIOS["C"], seed=21, symbols=64, steps_per_span=1)
    assert row["scenario"] == "C"
    assert "delta_bmd_gain_bit_per_symbol" in row
    print("physical DP Manakov smoke tests passed")


if __name__ == "__main__":
    main()
