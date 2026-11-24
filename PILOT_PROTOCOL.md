# Development-only visit-level FTV forecasting pilot

Date: 2026-10-27. Frozen before model fitting by `run_baselines.py` together with configuration, script, cohort and partition hashes. This is an exploratory feasibility pilot, separate from the original candidate mechanistic protocol.

## Purpose and claim

Determine whether early MRI and baseline clinical/arm information improve simple forecasts of later SER-derived FTV, using real measurements. No patient-specific pharmacology, treatment optimization, new reliability algorithm or digital-twin clinical validity is claimed.

## Population and measurements

Use the audited linked cohort with one valid nonnegative FTV_PE at each T0/T1/T3 and the same recorded PE threshold at those visits. Retain zero measurements. Four threshold-changing cases are excluded according to this measurement-consistency rule, not model performance. Imaging-pixel QC and equivalence to the original trial spreadsheet remain unverified. DICOM FTV_PE has units cc = mL according to the source dictionary.

Use shifted dates only to obtain within-patient T0-to-T1 intervals. These are not treatment durations. No actual future scan time or future treatment modifications are predictors. The toy temporal extrapolator uses a target horizon estimated from the training patients, not each target patient's realized T3 date. Its state is log-transformed imaging burden, not viable-cell burden.

## Confirmation reserve

Before fitting, choose two source centers with at least 30 eligible patients each whose combined count is closest to 20% of the eligible cohort. Ties are broken by SHA-256 of sorted center names with the fixed prefix `tbme-confirm-v1:`. This rule uses availability and center counts only, not outcomes or model errors. Hold all their patients out of this pilot. Record patient and center manifests.

The remaining centers constitute development data. Confirmation outcomes will not be scored or used for fitting, parameter choice, imputation or horizon estimation in this pilot. Descriptive whole-cohort availability auditing precedes this reserve and is disclosed. The reserve is an internal cross-center confirmation candidate, not an independent external study.

## Inputs and target

Target: y3 = log(1 + FTV_PE_T3 / 1 mL).

Clinical inputs: numeric age at screening, HR, HER2 and randomized treatment-arm name. All are baseline fields. Baseline MRI input: y0. Early MRI input: y1 and T0-to-T1 interval. pCR and T2/T3 measurements are not predictors. Any missing-age imputation, scaling and category encoding is fitted on training data only. Site ID defines groups, not prediction features.

## Models

1. Persistence: prediction y1.
2. One-change continuation: max(0, y1 + y1 − y0). A visit-level heuristic, not a treatment-time model.
3. Temporal straight-line continuation: max(0, y1 + (median training T0–T3 interval − target T0–T1 interval) × (y1−y0)/(target T0–T1 interval)). T0–T1 must be positive. Fall back to persistence if timing cannot be used. The target horizon is an estimated population quantity.
4. Baseline ridge: clinical inputs and y0.
5. Early ridge without arm: age, HR, HER2, y0, y1 and early interval.
6. Early ridge with arm: all clinical and early inputs.

Use identical outer folds and point-prediction nonnegativity constraints. Ridge regularization is selected only within each outer training set by three-fold center-grouped CV, from alpha = 0.01, 0.1, 1, 10, 100, 1000. Model choices and alpha grid precede the first pilot result.

## Evaluation

Five-fold GroupKFold by center on development patients. Every patient's predictions are generated without fitting on that patient or center. Aggregate absolute error in transformed FTV over all development patients. Primary diagnostic contrasts: early ridge with arm versus persistence; early ridge with arm versus baseline ridge. Report every listed model regardless of result.

Use 2,000 paired bootstrap resamples of development centers for descriptive 95% intervals of the MAE contrasts, seed 27102026. These intervals are conditional on the fitted cross-validation pipeline, with a limited number of centers; they are exploratory and do not establish clinical benefit or generalization to an external population. No formal hypothesis test or clinical superiority threshold is specified.

Record failures and verify finite, complete, one-per-patient predictions. No uncertainty calibration, selective rejection or evaluation of the confirmation reserve is performed in this pilot. Those require a subsequent frozen protocol.

## Continue condition

Continue if the measurements, partitions and training pipeline pass provenance/leakage checks and the results expose a specific scientific question worth testing. A positive early-MRI contrast is not evidence that a mechanistic model is necessary. If strong simple predictors explain the apparent opportunity, reassess the contribution before implementing a complex twin.
