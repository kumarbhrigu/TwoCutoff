# TwoCutoff News

## TwoCutoff 0.1.0.9000 (development version)

Results from this version differ from CRAN 0.1.0. Cite the version and commit used.

### Corrections that change results

- `adjust_score()`: `p_disease` is now the posterior probability of the higher-mean mixture component. In 0.1.0 the two mixing weights were recycled across rows, so every other observation received swapped weights, and component 2 was treated as disease regardless of its mean.
- `derive_cutoffs_sensspec()`: risk thresholds are chosen among all finite empirical ROC thresholds. Rule-out maximizes specificity subject to sensitivity >= `sens_target`; rule-in maximizes sensitivity subject to specificity >= `spec_target`. In 0.1.0, `pROC::coords(input = "sensitivity")` usually returned `NA` for continuous data, so the 5th-percentile and maximum-risk fallbacks were used instead of the requested targets. The ROC direction is now fixed (higher risk indicates outcome 1).
- Mapping from risk thresholds to biomarker cutoffs keeps each fitted risk paired with its own biomarker value and requires exactly one biomarker solution per target. Plateaus, multiple crossings and unreachable targets raise `twocutoff_mapping_error`.
- Both cutoff methods require finite cutoffs with `c_L < c_H`. Equal or crossed pairs raise `twocutoff_order_error`, which carries both candidate values, instead of a warning followed by classification.
- With `validate = TRUE`, the outer split precedes mixture fitting, covariate encoding, boosting and cutoff estimation. Cutoffs are estimated on development rows, and `evaluate_performance()`, `compare_performance()`, `plot_two_cutoff()` and `dca_analysis()` default to held-out rows.
- EM fits that do not reach the tolerance stop with `twocutoff_em_error` instead of being used.
- `CompCase = TRUE` excludes rows with missing values in the analysis columns only.
- A missing biomarker is no longer classified as indeterminate.
- `adjust_score()` now defaults to a shared variance for the two Gaussian mixture components and a maximum of 10,000 EM iterations per attempt with an absolute log-likelihood tolerance of 1e-6. EM still stops when the convergence criterion is met. Use `variance = "free", maxit = 1000, epsilon = 1e-8` to reproduce the previous defaults at the same seed. The fitted object records these settings in `variance`, `em$maxit` and `em$epsilon`.

### New output and diagnostics

- `adjust_score()` issues a `twocutoff_direction_warning` when higher biomarker values are clearly associated with outcome 0 in the development rows (upper 95% DeLong limit of the AUC below 0.5). Both cutoff rules assume that higher values indicate disease; previously a reversed marker produced inverted zones without any message.
- `derive_cutoffs_sensspec()` reports `risk_operating_points` and `biomarker_operating_points`, including achieved sensitivity and specificity on each scale, whether the target was met, and the case and control counts.
- `evaluate_performance()` reports the evaluation cohort, zone counts by outcome, definitive coverage, rule-out sensitivity and rule-in specificity with the full outcome groups as denominators, and missing-value counts.
- Categorical covariates are encoded from training levels, and seeds cover EM initialization, the split, cross-validation folds and boosting.
- Values exactly equal to `c_L` or `c_H` are indeterminate, as documented in 0.1.0.

## TwoCutoff 0.1.0 (2026-06-06)

### New Features
- Added `low_pct` and `high_pct` arguments to `derive_cutoffs_percentile()` for flexible percentile specification (instead of hardcoded 80th/20th).
- Added `loess_span` argument to `derive_cutoffs_sensspec()` to allow user control of smoothing in LOESS regression.
- Added `risk_col` argument to `dca_analysis()` to support custom risk score column names.
- Dynamic lower bound for decision curve plots (`ylim_lower`) to avoid clipping when net benefit is negative.
- Biomarker name is now stored in result objects (`cutoff.percentile`, `cutoff.sensspec`) and referenced directly in print methods.

### Improvements
- `evaluate_performance()` documentation updated to clarify that indeterminate subjects are excluded from sensitivity/specificity calculations.
- Print methods (`print.cutoff.percentile`, `print.cutoff.sensspec`) now display biomarker name explicitly instead of inferring from dataset.
- Cleaner output from `adjust_score()` when `validate = FALSE` (no `test_auc` included).
- Expanded test coverage in `tests/testthat/`:
  - Validation and error handling in `adjust_score`.
  - Edge cases and fallback cutoffs in `derive_cutoffs_*`.
  - Performance metrics validation for both cutoff methods.
  - New test files for `compare_performance()`, `dca_analysis()`, and `plot_two_cutoff()`.

### Bug Fixes
- Fixed fragile biomarker inference in print methods.
- Improved error messages for missing biomarker or non-binary outcome in `adjust_score()`.

---

This NEWS file summarizes the major changes, new arguments, documentation updates, and test coverage improvements for this release.
