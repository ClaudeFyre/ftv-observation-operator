# Reserved-center confirmation v1: results

Executed once on 2026-11-08 under `CONFIRMATION_PROTOCOL_V1_FROZEN_2026-11-08.md` (freeze.json sha256 8a034561…; all hashes verified by the script). Final fit on 544 development patients (408 proper training, 136 calibration from centers AAB, AAK, AAV; ridge alpha 100). Test: 148 reserved patients, centers AAA (32) and AAN (116). Development dry-run immediately before freezing reproduced frozen outputs (max difference 4.4e-16).

## Primary endpoint — confirmed

Mean interval-score difference, linear-quantile CQR minus Bayesian predictive: **−0.486** (patient bootstrap 95% CI −0.918 to −0.120), two-sided sign-flip permutation p = **0.017** (100,000 permutations). Pre-specified criterion (negative, p < 0.05) met.

## Secondary endpoints (Holm-adjusted)

| | Result | p | p (Holm) |
|---|---|---|---|
| S1 overall 90% coverage | CQR 0.966 (CP 0.923–0.989) vs Bayesian 0.885 (0.822–0.932); discordant 12 vs 0 | 0.0005 | 0.0015 |
| S2 coverage, top early-volume quartile (n = 39) | CQR 0.923 vs Bayesian 0.667; discordant 10 vs 0 | 0.002 | 0.004 |
| S3 MAE, early ridge with T1 minus baseline ridge | −0.036 (−0.066 to −0.004) | 0.027 | 0.027 |
| S4 IS difference, T3 FTV = 0 | n = 6 (< 10): −0.365, descriptive only | — | — |

## Descriptive

| Method | Coverage | Mean width | Interval score | MAE |
|---|---|---|---|---|
| Ridge constant (calibrated) | 0.959 | 2.465 | 2.770 | 0.494 |
| Ridge scaled (calibrated) | 0.966 | 1.917 | 2.115 | 0.494 |
| Bayesian predictive (raw) | 0.885 | 1.762 | 2.653 | 0.493 |
| Bayesian scaled (calibrated) | 0.959 | 2.348 | 2.631 | 0.493 |
| OLS Student-t | 0.878 | 1.785 | 2.602 | 0.502 |
| Linear quantile (raw) | 0.926 | 1.910 | 2.150 | 0.493 |
| Linear quantile CQR | 0.966 | 1.953 | 2.168 | 0.493 |
| HGB quantile (raw) | 0.919 | 1.736 | 2.366 | 0.455 |
| HGB quantile CQR | 0.959 | 1.959 | 2.326 | 0.455 |

Per center (CQR / Bayesian): AAA coverage 1.000 / 0.938, IS 1.922 / 2.139; AAN coverage 0.957 / 0.871, IS 2.235 / 2.795. AURC (equal retention): learned scale 0.359 vs early volume 0.358 (full MAE 0.494) — no advantage of learned scale. T3-zero coverage 6/6 for both.

## Notes for reporting

- Calibrated methods over-cover (0.96–0.97 at nominal 0.90) on the reserved centers; the CQR gain comes mainly from avoiding Bayesian under-coverage in large early tumours, at the cost of wider intervals.
- Two centers only; one center contributes 116 of 148 patients.
- Tertiary measurement-aware analysis: completed on 2026-11-08 (`tertiary/TERTIARY_RESULTS_2026-11-08.md`, 148/148 examinations retrieved), reported in the manuscript as "Operator Sensitivity in the Reserved Centers".
