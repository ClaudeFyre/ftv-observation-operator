# Confirmation v1: tertiary analysis results (descriptive, no tests)

Executed once on 2026-11-08 with `run_confirmation_tertiary_v1.py --execute` after the freeze hashes were verified.
Raw output: `tertiary_result.json`, `tertiary_per_visit.csv`.

## Retrieval
- 148/148 reserved T3 visits retrieved by the direct route: 8.61 GB in 188 min, no failures.
- 148/148 analysed; none was skipped or imputed.

## Operator reproduction (26-neighbour, at least 4 neighbours, D1 loader)
- Median Dice against the source mask was 0.9956; 18/148 visits were below 0.95.
- 17 of those 18 have source masks under 1 mL. For masks over 1 mL (n = 54), the median Dice is 0.9974 and 1 is below 0.95.
- Median relative volume change vs the source threshold: +58.6% at PE 60 and −35.4% at PE 80. Development (T3): +57% and −35%.
- 60–80 band width: mean 0.346 log units, median 0.311 (IQR 0.14–0.49). Development weighted mean: 0.369.
- Zero flips: at 60, 5 of the 6 T3-zero patients gain volume (median 0.012 mL), and 6 flips are counted in total. At 80, 5 positive visits become zero.
- Source thresholds: 143 visits at 70, 4 at 50, 1 at 40.

## Coverage of the frozen 90% intervals (n = 148)

| Method | t = 60 | source | t = 80 | overlaps 60–80 band |
|---|---|---|---|---|
| linear_quantile_cqr | 0.946 | 0.966 | 0.966 | 0.980 |
| bayesian_raw | 0.878 | 0.885 | 0.899 | 0.953 |

### Per center (t = 60 / t = 80)

| Center | n | CQR | Bayesian |
|---|---|---|---|
| AAA | 32 | 1.000 / 0.969 | 0.906 / 0.938 |
| AAN | 116 | 0.931 / 0.966 | 0.871 / 0.888 |

## Interpretation
- CQR covers more patients than Bayesian at every threshold and in both centers.
- Coverage depends less on the threshold than in development. This is consistent with the conservative (over-covering) reserved intervals.
- This analysis is descriptive. It does not change the primary result.
