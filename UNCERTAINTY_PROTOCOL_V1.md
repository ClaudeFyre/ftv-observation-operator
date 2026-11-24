# Development-only interval and reliability analysis v1

Date: 2026-10-27. This is a separately frozen extension of the completed visit-level baseline pilot. The original 148-patient confirmation reserve is unchanged and is not scored. All methods are established baselines, not proposed new algorithms.

## Population and measurement audit

Use exactly the 544 development patients in the frozen baseline partition. Preserve the existing 692-person cohort and all source data. Audit SER-subset volume <= PE-volume, zero measurements, same-patient field strength/manufacturer, threshold consistency and visit chronology. Manufacturer-name changes are flags for review, not automatic errors or exclusions. DWI QC fields are not used as though they validated DCE-derived FTV. No raw-pixel segmentation review is claimed.

The task remains T0+T1 to T3 log(1 + FTV_PE / 1 mL), with age, HR, HER2 and randomized-arm name. Future scan time, future MRI, pCR and later actual treatment changes cannot enter predictors. The new analysis is exploratory after observing the earlier development results.

## Three roles inside each outer development fold

Reuse the five original center-grouped outer folds. For each fold, its validation centers are never used to fit predictors, error scales or interval calibration. Inside the remaining centers choose a calibration subset of 2 or 3 complete centers, with count closest to 25% of outer-training patients. Rank possible subsets by size discrepancy and SHA-256 of the sorted center labels with prefix `tbme-uq-cal-v1:<fold>:`. The first subset is primary. The next two are prespecified calibration-partition sensitivities. Proper-training patients exclude calibration centers.

Each repetition evaluates the same 544 patients; repetitions are not independent samples and are not pooled as 1,632 unique patients. The 148-person reserve is excluded before target transformation or fitting. Record every proper/calibration/validation role before fitting. Calibration and validation represent different centers, so patient exchangeability cannot be assumed and nominal conformal coverage is assessed empirically rather than promised.

## Point forecasters

Common reliability forecaster: the prior early-MRI plus clinical/arm ridge pipeline. Fit all imputation, feature scaling and category encoding on proper training only. Tune alpha in [0.01, 0.1, 1, 10, 100, 1000] using three-fold center-grouped proper-training CV.

Additional interval forecasters: empirical-Bayes Bayesian ridge and ordinary least-squares Gaussian regression on the same proper-training features. Clip point forecasts and interval endpoints below zero to the known outcome support. Report each forecaster's point error; do not attribute differences between their errors to better uncertainty ranking.

For Bayesian ridge, explicitly center every encoded feature and the training response, fit slopes with no intercept, and compute posterior predictive variance using the centered queries. Include observation variance, slope-posterior variance and the flat-intercept term sigma^2/n. Hyperparameters are empirical Bayes estimated from proper training. This avoids relying on library predictive-variance centering behavior. Check against an independently solved precision matrix and a feature-translation invariance diagnostic before the clinical run. Treat resulting intervals as model-based, not guaranteed calibrated.

For OLS, use an intercept and the encoded design's pseudoinverse. Estimate residual variance with degrees of freedom n-rank. A query outside the observed design row span, or with an unseen arm, has an unidentifiable unregularized linear prediction: report an unbounded interval and non-estimability, not a falsely finite pseudoinverse interval. Known-design Student-t intervals include future observation noise. Latent-mean confidence intervals, if saved as diagnostics, are not treated as future-observation intervals or penalized as though they targeted that outcome.

## Prediction intervals

Nominal coverage levels 80%, 90%, 95%; 90% is primary. Compare:

1. Ridge with constant absolute-residual split calibration.
2. The same ridge with locally scaled residual split calibration. Learn scale from strict center-grouped cross-fitted residuals within proper training; log(abs residual + 0.05) is fitted by a fixed-alpha=10 ridge on the same input variables. Clip the predicted log scale to [-3,2]. This is an established heteroskedastic normalization heuristic.
3. Raw empirical-Bayes predictive Gaussian interval.
4. Bayesian predictive-standard-deviation normalized split calibration, centered on its own clipped point forecast.
5. Raw OLS Student-t future-observation interval, with infinity where non-estimable.

For split calibration use the kth order statistic, k=ceil((n_cal+1)*coverage). If k>n_cal, the quantile is infinite. Calibration residuals are computed using only proper-trained models. No thresholds use outer-validation outcomes. These are empirical cross-center evaluations; no patient-, site-, selected-subset- or shifted-domain coverage guarantee is claimed.

Report empirical coverage, mean/median width, infinite-interval fraction, interval score and point MAE, globally and by anonymous center. Subtype results are descriptive. An infinite interval has infinite width and interval score, even if it covers the outcome.

## Reliability rankings on one common point forecast

All rankings select from the same outer-validation ridge forecasts. Compare learned residual scale, Bayesian predictive SD, OLS predictive scale (infinity for non-estimable queries), 100-replicate center-bootstrap ridge dispersion, ten-nearest-proper-training-feature distance, early FTV, absolute early change and a deterministic label-independent random ranking. Bootstrap refits the full ridge pipeline with fixed proper-training-selected alpha, resampling proper-training centers with replacement.

Rank within each outer fold, retaining the lowest scores. Ties use a stable hash of patient key; clinical outcomes never break ties. For each retention fraction 0.50,0.55,...,1.00, retain ceil(fraction*n_validation) patients per fold and aggregate their error by actual retained count. Compare normalized area under this selective absolute-error curve (AURC), error at 80% requested retention, observed retained fraction and 90% interval coverage in selected subsets.

Primary diagnostic contrasts: learned residual scale minus bootstrap dispersion, and Bayesian SD minus expected random selection. Expected random risk is the full common-forecaster MAE at every fraction; also show one deterministic random curve as a finite-sample control. Negative AURC differences favor the left ranking. No clinical meaningful-error threshold or new risk-control theorem is specified.

For primary repetition 0, use 1,000 paired bootstrap resamples of the 16 development centers. Rerank resampled validation observations inside their original outer fold and recompute the curves. Report descriptive percentile intervals conditional on the fitted development pipeline. Repetitions 1–2 assess sensitivity only. Do not select a calibration split because it produced a favorable result.

## Integrity and reporting

Before fitting save hashes of this protocol, configuration, analysis script, source cohort, original reserve and derived role manifests. Independently reconcile interval coverage and point errors from saved predictions; verify no confirmation IDs occur, proper/calibration/validation sites are disjoint, and all scores/interval failures are accounted for. Verify finite quantile ordering and no future predictors. Store roles, predictions, calibration settings, training fits and diagnostics.

A well-calibrated wide interval and an effective error-ranking score are different properties. A decrease in error after deferring patients is not itself a clinical benefit. The study remains preliminary if rankings do not improve on simple controls, partition sensitivity is large, or measurement quality cannot support stronger interpretation.

## Primary sources

- Lei et al. *Distribution-Free Predictive Inference for Regression*. JASA 2018. DOI 10.1080/01621459.2017.1307116. https://arxiv.org/abs/1604.04173
- Dunn, Wasserman, Ramdas. *Distribution-Free Prediction Sets for Two-Layer Hierarchical Models*. https://arxiv.org/abs/1809.07441
- Johansson et al. *Conformal Regression with Reject Option*. PMLR 230:277–294, 2024. https://proceedings.mlr.press/v230/johansson24a.html
- The original compatible-set/profile equivalence audit remains separate; no mechanistic profile-likelihood model is implemented in this visit-level analysis.
