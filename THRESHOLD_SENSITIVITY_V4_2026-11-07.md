# Development-only observation-operator (PE-threshold) sensitivity v4

Date: 2026-11-07. Specified after the v1–v3 development results, the fixed-five prereviews and the co-author clinical feedback (ZH, 2026-11-05), and before any pixel data for this extension are retrieved. It is exploratory development analysis, not confirmation. The 148 reserved patients are not read, retrieved or scored. Frozen v1–v3 inputs, models, calibration roles, intervals and results are not modified, and no model is refitted.

## Rationale

The forecast target, source FTV_PE, is an observation operator applied to DCE-MRI: voxels inside the manual VOI, outside OMIT, above the precontrast background threshold, with PE >= the source threshold (70% for most visits) and surviving a neighbour filter. Case review showed visible enhancing tissue excluded only because PE fell below the threshold (high precontrast signal, moderate enhancement), and v3 showed interval coverage failing mainly at the zero-FTV boundary. This extension quantifies how strongly the operator's threshold changes the target, whether that sensitivity concentrates near the boundary, and how frozen interval conclusions change when the target definition is perturbed. No threshold is chosen to improve forecasting performance.

## Sample (fixed before retrieval)

Development patients only, with valid T1 and T3 FTV_PE. Strata by observed source T3 FTV_PE: zero (all 29); (0, 1] mL (random 45 of 300); > 1 mL (random 46 of 215). Random draws use numpy default_rng(20261107) over patients sorted by canonical key. Total 120 patients; visits T1 and T3 (240 visits). Population estimates use inverse sampling-fraction weights (1, 300/45, 215/46). The fixed-five review patients are included only if drawn.

## Inputs per visit

The public Analysis Mask SEG and the cropped original DCE series of the same study. Only the three source phases named in the mask (private (0117,1035): precontrast, early, late) are retrieved, identified by 4 KB header range reads of TemporalPositionIdentifier. Retrieval uses the direct route (no VPN), at most 8 workers, a cap of 20 GB total, with size, DICM magic, PatientID, StudyInstanceUID, SeriesInstanceUID and SHA-256 checked per object. Missing or inconsistent visits are reported, not replaced.

## Operator re-implementation and validation gate

Source bits (embedded definitions): 1 = PE threshold, 2 = other neighbour/SER filter, 16 = background, 32 = outside manual VOI, 64 = OMIT. Bits 16/32/64 do not depend on the PE threshold and are kept from the source mask. PE = 100 (S_early − S_0)/S_0 on stored pixel values after rescale. For threshold t, candidate voxels are in-VOI, non-OMIT, non-background with PE >= t; the neighbour filter retains a candidate with at least 4 candidate neighbours. Two neighbourhood definitions are pre-listed (in-plane 8-neighbour; 3D 26-neighbour); the one with higher voxel agreement with the source retained set at each visit's own source threshold is used for all thresholds. This choice uses only reproduction of the source mask, never forecast outcomes.

Gate: report per-visit Dice and absolute volume difference between recomputed and source retained sets at the source threshold. Thresholds are interpreted relative to the recomputed source-threshold value, so implementation residuals largely cancel: y3(t) = y3_source + log(1 + V_rec(t)) − log(1 + V_rec(t_source)). If median Dice < 0.95, the extension is reported as an implementation discrepancy and no coverage analysis is interpreted.

Thresholds: t in {50, 60, 70, 80, 90, 100}%. The 60–80% band is the pre-specified plausible operator band.

## Analyses

1. Reproduction: Dice, voxel and mL differences at the source threshold, by stratum.
2. Operator sensitivity: V(t) and y(t) for T1 and T3; change from source threshold to 60% and 80%; zero/non-zero status changes; sensitivity by T3 stratum and weighted to the development population.
3. Frozen-interval coverage against perturbed T3 targets: for repetition 0 and all nine methods (Bayesian raw and linear CQR primary), empirical coverage of y3(t) for each t, overall (weighted) and by stratum.
4. Measurement band versus forecast error: band B_i = [min, max] of y3(t), t in {60, 70, 80}. Report band width, the fraction of patients whose ridge absolute error is not larger than the band half-width, and band-overlap coverage (interval intersects B_i) as a descriptive measurement-aware coverage. These are descriptive; no new interval method is proposed or tuned here.
5. T1 input sensitivity: descriptive y1(t) variation only; predictions are not recomputed.

Descriptive uncertainty: patient bootstrap within strata (2,000 resamples, seed 20261107) for weighted summaries. No hypothesis test is used to select a threshold.

## Outputs and guards

Directory threshold_sensitivity_v4/: protocol hash freeze, sample freeze, retrieval plan and manifest, per-visit operator table, aggregate tables, figures, independent verification and a summary. Any reserved ID anywhere stops execution. pCR and treatment administration are not read. Results do not change the forecasting target of the main analysis; they characterise its observation operator.

## Deviation log (added after freezing; the frozen hash in sample_freeze.json covers the text above this heading)

D1, 2026-11-08. Four of 240 analysis masks (individual identifiers withheld in this public release) declare Rows/Columns swapped relative to their DCE series, with identical orientation and pixel spacing. The pixel buffer is stored in the DCE layout: re-reading it with the DCE (Rows, Columns) reproduces the source mask at threshold 70 (Dice 0.986, 0.938, 0.993, 0.999), whereas transposing does not (0.08 to 0.23). The loader applies this re-read to every visit meeting the header condition; the rule is geometric and was fixed before any sensitivity or coverage result was computed. Results are also reported with these four visits excluded.
