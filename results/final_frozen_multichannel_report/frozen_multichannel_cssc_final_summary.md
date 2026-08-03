# Frozen C, S, and C+S Reduced Multichannel Manakov Results

The table reports Student-t 95% confidence intervals for the completed 10-seed runs.

| Scenario | n | Symbols | Steps/span | Channels | Mean gain | CI lower | CI upper | Status |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| C | 10 | 4096 | 4 | 7 | -0.000030257 | -0.000555962 | 0.000495449 | borderline_inconclusive |
| C | 10 | 4096 | 8 | 7 | -0.000145548 | -0.000716885 | 0.000425789 | borderline_inconclusive |
| C | 10 | 8192 | 8 | 7 | -0.000118131 | -0.000542271 | 0.000306008 | borderline_inconclusive |
| S | 10 | 4096 | 4 | 7 | 0.000003308 | -0.000480777 | 0.000487393 | borderline_inconclusive |
| S | 10 | 4096 | 8 | 7 | -0.000003102 | -0.000481752 | 0.000475549 | borderline_inconclusive |
| S | 10 | 8192 | 8 | 7 | -0.000133729 | -0.000645512 | 0.000378053 | borderline_inconclusive |
| C+S | 10 | 4096 | 4 | 7 | -0.000151961 | -0.000740007 | 0.000436085 | borderline_inconclusive |
| C+S | 10 | 4096 | 8 | 7 | -0.000178384 | -0.000871449 | 0.000514681 | borderline_inconclusive |
| C+S | 10 | 8192 | 8 | 7 | -0.000220725 | -0.000503232 | 0.000061783 | borderline_inconclusive |

## Final interpretation

- All final 8192-symbol confidence intervals cross zero.
- None of the frozen C, S, or C+S operating points supports a robust confirmed positive PCS gain.
- The reduced physical branch supports the validation-aware manuscript claim boundary.

## Data provenance

These are aggregate statistics from the completed local validation runs supplied during project development. Raw per-seed rows are not reconstructed or invented here; use the included PowerShell reproduction script to generate new raw outputs.