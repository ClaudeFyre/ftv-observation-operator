# Reserved-center confirmation protocol v1 — DRAFT, NOT FROZEN

Date: 2026-11-07. Supersedes the 2026-10-28 draft (`papers/tbme_digital_twin/CONFIRMATION_PLAN_DRAFT_2026-10-28.md`) for the TBME special-issue submission. Nothing in this file has been executed. The 148 reserved patients (two centers) have not been fitted, calibrated, predicted or scored. The draft becomes binding only when a hash-frozen copy is created after the two open decisions below are closed; after freezing, the reserved set is evaluated exactly once and reported in full whatever the result.

## Open decisions before freezing

1. Whether a measurement-aware tertiary analysis (PE-threshold band, as in development extension v4) is added for the reserved T3 visits. It is decided from development v4 results only, before any reserved pixel or outcome is read.
2. ~~Sign-off by the author team on the primary comparison below.~~ Closed 2026-11-07: the author team approved the primary comparison (linear-quantile CQR minus Bayesian raw, mean interval score, sign-flip permutation test) as written. Secondary endpoints and decision 1 are still open.

Known limitations that freezing does not resolve and that are reported as such: no actual dosing records; the clinical image feedback comes from a co-author breast surgeon, not an independent breast radiologist; only two reserved centers.

## Task, data and inputs (unchanged from development)

Forecast y3 = log(1 + FTV_PE,T3 / 1 mL) from information available at T1: clinical covariates, source treatment arm, T0 and T1 FTV_PE, and the shifted T0–T1 interval. Source FTV_PE values are used as published; no reserved pixel data are re-thresholded for the primary analysis. pCR, T2/T3 imaging other than the T3 target, and post-T1 treatment information are excluded. Patient list, center codes and eligibility are those of `baseline_results/partition_manifest.csv` (148 `confirmation_reserved_not_scored`).

## Final fitting

All 544 development patients. Calibration centers are chosen on the full development set with the existing deterministic rule (two or three whole centers with patient count closest to 25%, tie rule as in uncertainty v1, partition 0); remaining centers form proper training. Hyperparameter grids, preprocessing and model families are those of uncertainty v1 and quantile v2. All nine interval systems are fitted and reported. No reserved information enters fitting, tuning or calibration.

## Endpoints and tests

Nominal level 90%. Interval score IS = (U − L) + 20 (L − y)+ + 20 (y − U)+ on the y3 scale.

Primary: mean IS difference, linear-quantile CQR minus Bayesian predictive (raw), on the 148 reserved patients. Two-sided paired sign-flip permutation test on patient-level differences (100,000 permutations, seed 20261107), α = 0.05; point estimate with patient-bootstrap 95% CI. The comparison is between complete forecasting systems (different point models), as in development.

Secondary (Holm-adjusted across the four):
- S1 overall coverage, CQR versus Bayesian: exact McNemar test; each coverage with Clopper–Pearson 95% CI.
- S2 coverage in the largest early-volume quartile (quartile boundaries from development T1 FTV): exact McNemar.
- S3 MAE, early ridge (with T1) versus baseline ridge (without T1): paired sign-flip permutation.
- S4 interval-score difference restricted to observed T3 FTV_PE = 0 (reported descriptively without a test if fewer than 10 such patients).

Descriptive: per-center results for both centers; all nine methods' coverage, width, IS and MAE; equal-retention AURC for learned scale versus early-volume ordering; T3-zero coverage. Two centers do not support claims of broad hospital generalisation.

Interpretation fixed in advance: development findings are considered confirmed for the primary endpoint if the CQR − Bayesian IS difference is negative with p < 0.05. Any other outcome is reported as non-confirmation; no method, threshold or subgroup is changed and re-evaluated on the reserved set.

## Execution guards

Single run of a script whose hash, config, input hashes and output whitelist are recorded in the freeze file before execution. Failures or missing values are reported per patient; no imputation of the outcome. Any later modification moves the reserved set to development and requires new independent data for confirmation.
