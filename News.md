# TwoCutoff News

## TwoCutoff 0.1.0 (2026-06-06)

### New Features

- Added `low_pct` and `high_pct` arguments to
  [`derive_cutoffs_percentile()`](https://kumarbhrigu.github.io/TwoCutoff/reference/derive_cutoffs_percentile.md)
  for flexible percentile specification (instead of hardcoded
  80th/20th).
- Added `loess_span` argument to
  [`derive_cutoffs_sensspec()`](https://kumarbhrigu.github.io/TwoCutoff/reference/derive_cutoffs_sensspec.md)
  to allow user control of smoothing in LOESS regression.
- Added `risk_col` argument to
  [`dca_analysis()`](https://kumarbhrigu.github.io/TwoCutoff/reference/dca_analysis.md)
  to support custom risk score column names.
- Dynamic lower bound for decision curve plots (`ylim_lower`) to avoid
  clipping when net benefit is negative.
- Biomarker name is now stored in result objects (`cutoff.percentile`,
  `cutoff.sensspec`) and referenced directly in print methods.

### Improvements

- [`evaluate_performance()`](https://kumarbhrigu.github.io/TwoCutoff/reference/evaluate_performance.md)
  documentation updated to clarify that indeterminate subjects are
  excluded from sensitivity/specificity calculations.
- Print methods (`print.cutoff.percentile`, `print.cutoff.sensspec`) now
  display biomarker name explicitly instead of inferring from dataset.
- Cleaner output from
  [`adjust_score()`](https://kumarbhrigu.github.io/TwoCutoff/reference/adjust_score.md)
  when `validate = FALSE` (no `test_auc` included).
- Expanded test coverage in `tests/testthat/`:
  - Validation and error handling in `adjust_score`.
  - Edge cases and fallback cutoffs in `derive_cutoffs_*`.
  - Performance metrics validation for both cutoff methods.
  - New test files for
    [`compare_performance()`](https://kumarbhrigu.github.io/TwoCutoff/reference/compare_performance.md),
    [`dca_analysis()`](https://kumarbhrigu.github.io/TwoCutoff/reference/dca_analysis.md),
    and
    [`plot_two_cutoff()`](https://kumarbhrigu.github.io/TwoCutoff/reference/plot_two_cutoff.md).

### Bug Fixes

- Fixed fragile biomarker inference in print methods.
- Improved error messages for missing biomarker or non-binary outcome in
  [`adjust_score()`](https://kumarbhrigu.github.io/TwoCutoff/reference/adjust_score.md).

------------------------------------------------------------------------

This NEWS file summarizes the major changes, new arguments,
documentation updates, and test coverage improvements for this release.
