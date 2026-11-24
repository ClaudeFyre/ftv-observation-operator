# FTV Observation Operator

Analysis code accompanying the manuscript *Making the Observation Operator Explicit: Reproducible Functional Tumor Volume and Calibrated Cross-Center Forecasts in Breast MRI*, prepared for the IEEE Transactions on Biomedical Engineering Special Issue on **Digital Twins, Simulation-Based AI, and Medical World Models**.

The study converts the functional tumor volume (FTV) measurement in I-SPY2 / ACRIN 6698 from a fixed imaging label into an explicit, re-computable **observation operator**, and asks whether the calibration of interval forecasts survives plausible changes to that operator. A pre-specified study design compares nine interval systems in center-grouped development data and confirms the primary comparison **once** in two reserved centers after the protocol text, code, inputs and software versions were hash-frozen.

## Scope of this repository

**Included**

- Analysis scripts for cohort-level forecasting, interval construction, operator re-implementation, threshold sensitivity, the once-only confirmation, and audits.
- Frozen study protocols and configuration files.
- Hash/freeze records and aggregate result summaries.

**Not included — by design**

- No DICOM images, segmentation masks, per-patient tables, derived cohort files, or other patient-level outputs are distributed here.
- The underlying I-SPY2 / ACRIN 6698 collection is deidentified, public, and must be obtained independently from the Imaging Data Commons / The Cancer Imaging Archive. See the data section below.
- A small number of individual case identifiers that appeared in the original audit notes and exploratory code have been redacted in this public copy. `run_measurement_robustness_v3.py` reads them from an optional local `clinical_review_cases.txt` (one identifier per line); without that file it simply omits the corresponding descriptive subgroup. This file is not part of the frozen confirmation and does not affect the hash manifest in `confirmation_v1/freeze.json`.

This separation is intentional: the code and records are sufficient to audit the study design and reproduce the computation once the public source data are obtained, while no individual-level data are redistributed.

## Data source

- Imaging Data Commons: https://imaging.datacommons.cancer.gov/
- TCIA collection "ACRIN 6698 / I-SPY2 DWI and DCE MRI": https://www.cancerimagingarchive.net/
- The cohort construction, eligibility rules, center partition and operator definition are specified in the manuscript's Methods and Supplementary Material.

## Repository layout

| Path | Contents |
| --- | --- |
| `run_baselines.py`, `uq_methods_v1.py` | Point-forecast baselines and shared uncertainty/calibration utilities |
| `run_uncertainty_v1.py`, `run_quantile_comparators_v2.py` | Interval-system construction and development comparison |
| `run_measurement_robustness_v3.py`, `run_threshold_sensitivity_v4.py`, `fetch_threshold_sensitivity_v4.py` | FTV operator re-implementation and PE-threshold sensitivity |
| `run_confirmation_v1.py`, `run_confirmation_tertiary_v1.py`, `fetch_confirmation_tertiary_v1.py` | Once-only reserved-center confirmation and descriptive tertiary analysis |
| `audit_data_scope_2026-11-21.py`, `audit_vendor_stratified_and_provenance_2026-11-21.py` | Data-scope and acquisition-stratified audits |
| `verify_*.py`, `verify_method_equivalence.py` | Numerical verification utilities |
| `pilot_config.json`, `uncertainty_config_v1.json`, `method_equivalence_config.json` | Frozen analysis parameters |
| `*_PROTOCOL*.md`, `THRESHOLD_SENSITIVITY_V4_2026-11-07.md` | Pre-specified protocols, including the frozen confirmation protocol |
| `confirmation_v1/freeze.json` | SHA-256 manifest of protocol, code, inputs and environment frozen before reserved outcomes were read |
| `confirmation_v1/`, `data_scope_audit_2026-11-21/`, `*.md` | Aggregate result summaries only |

## Environment and reproduction

Python 3.12. Package versions used for the frozen analysis are recorded in `confirmation_v1/freeze.json`; `requirements.txt` lists the required packages.

The scripts expect the derived cohort and baseline tables in the relative locations used by the study (`cohort/`, `baseline_results/`, `uncertainty_v1/`, `quantile_v2/`, `measurement_robustness_v3/`, `threshold_sensitivity_v4/`). These tables are generated from the public source collection as described in the manuscript and are **not** shipped in this repository.

A typical audit sequence is:

1. Obtain the public I-SPY2 / ACRIN 6698 data and build the derived tables following Methods and Supplementary Material.
2. Verify that the SHA-256 hashes in `confirmation_v1/freeze.json` match your local protocol, code, configuration and input files. The confirmation script performs this check itself and refuses to run twice.
3. Re-run the development analyses, then the confirmation script, using the recorded configurations.

## Key reported findings

- The 3-D 26-neighbor operator reproduced source FTV masks with median Dice 0.9985 over 240 examinations (95% bootstrap CI 0.9979–0.9989); 0.9956 in 148 reserved examinations (0.9934–0.9971).
- Moving the PE threshold within a plausible 60–80% band shifted the forecast target by about two-thirds of the mean forecast error and changed empirical 90% interval coverage by up to 9 points, without changing the issued intervals.
- In the once-only reserved-center confirmation (148 patients, two centers), conformalized linear quantile regression lowered the interval score relative to Bayesian prediction by 0.486 (95% CI 0.12–0.92, p = 0.017), with empirical coverage 0.966 versus 0.885.

## Citation

The manuscript is under review. Please cite the published article once available, and refer to this repository by its commit hash or release tag for the exact analysis version.

## License

MIT — see `LICENSE`.
