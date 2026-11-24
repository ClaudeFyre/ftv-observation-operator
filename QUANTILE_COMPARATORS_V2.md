# Established quantile comparators: post-result development extension v2

Date: 2026-10-27. Written after inspecting uncertainty-v1 and its exploratory size analysis. This is an adaptive development extension, not an independent confirmation, new method, or revision of a frozen primary hypothesis. Preserve all v1 outputs and the original 148-patient reserve without scoring.

## Fixed evaluation

Use the same 544 development patients, all five original outer folds and all three v1 proper/calibration/validation role manifests. No new exclusions, outcomes or future predictors. Use the identical age/HR/HER2/arm/baseline-FTV/early-FTV/early-interval information and transform log(1 + FTV_PE / 1 mL). Fit imputation, scaling and encoding on proper training only, including in each tuning fold.

Add two established forecasters for quantiles 0.05, 0.50 and 0.95:

1. Linear quantile regression with L1 penalty alpha selected separately per quantile from [0.001, 0.01, 0.1] by mean pinball loss in three-fold center-grouped proper-training CV. Use HiGHS optimization, intercept and training-only features.
2. Histogram gradient boosting with quantile loss, learning rate 0.05, 150 iterations, maximum seven leaves, minimum 20 observations per leaf, L2 regularization 10, early stopping disabled, seed 27102027. These are fixed conservative settings, not a claim of globally optimized nonlinear prediction.

Sort the three predicted quantiles per case and clip to the known nonnegative outcome support. Record crossing frequency before rearrangement. Use the rearranged middle quantile as each forecaster's point prediction.

Evaluate raw 90% quantile intervals and a **non-shrinking CQR variant**: calibration score max(lower - y, y - upper, 0), kth order statistic k=ceil((n_cal+1)*0.9); expand both endpoints by this nonnegative value and clip below zero. This variant is deliberately distinct from allowing negative CQR corrections. No individual, subgroup or shifted-center coverage guarantee is claimed. Source: Romano, Patterson, Candes, *Conformalized Quantile Regression*, https://arxiv.org/abs/1905.03222. This extension applies existing methods.

## Metrics and rankings

Report point MAE, empirical 90% coverage, width and interval score globally, by center and by the already fixed proper-training-derived early-volume quartiles. Compare with all v1 90% results, without pooling repeated evaluations as independent patients. No favorable partition is selected after observing results.

For error ranking, use the two raw predicted quantile widths as scores on the **unchanged v1 common ridge forecast**; the quantile median is not substituted into that comparison. Retain identical ceil(fraction times outer-validation-fold size) counts for fractions 0.50–1.00 by 0.05, using original stable hash ties. Also report equal retention within outer-fold-by-size-quartile cells and the exact random risk under that allocation. All comparisons are descriptive: do not add a post-result significance claim or choose a method solely for Q4 performance. Report both baseline families regardless of outcome.

Before fitting freeze protocol, script, v1 helper code, cohort, original reserve, role manifest, saved common ridge predictions, fixed size groups and v1 output verification. Verify all v1 frozen hashes first. Independent output reconciliation must check site separation, reserve exclusion, source target/point-forecast agreement, calibration order statistics, interval endpoints/scores, rearrangement, equal retention counts and complete 544-patient evaluation per repetition.

## Interpretation

An improvement here narrows the explanation to established heteroskedastic prediction methods; it does not create a new digital-twin algorithm. A persistent size-conditional gap motivates later independent evaluation, not repeated use of the reserved centers for model selection. Pixel-mask validation remains a separate incomplete extraction check.
