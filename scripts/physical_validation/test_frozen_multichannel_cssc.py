from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.physical.multichannel_manakov_ssfm import SCENARIOS, channel_offsets_hz, run_one


def main() -> None:
    assert set(SCENARIOS) == {"C", "S", "CS"}
    offsets = channel_offsets_hz(7, 75.0)
    assert len(offsets) == 7 and offsets[3] == 0.0
    for scenario_name in ("C", "S", "CS"):
        row = run_one(
            SCENARIOS[scenario_name], seed=21, symbols=32, steps_per_span=1,
            n_channels=3, spacing_ghz=75.0, samples_per_symbol=4,
        )
        assert row["scenario"] == scenario_name
        assert row["n_channels"] == 3
        assert "delta_bmd_gain_bit_per_symbol" in row
    print("frozen multichannel C/S/CS smoke tests passed")


if __name__ == "__main__":
    main()
