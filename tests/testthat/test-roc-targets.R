roc_fixture <- function(risk, outcome, biomarker = risk) {
  structure(list(data = data.frame(B = biomarker, y = outcome, adjusted_risk = risk),
                 outcome = "y"), class = "twocutoff.adjscore")
}

test_that("both operating points meet the requested minima on the six-person demo", {
  risk <- c(.1, .3, .5, .4, .6, .9)
  y <- c(0, 0, 0, 1, 1, 1)
  fit <- derive_cutoffs_sensspec(roc_fixture(risk, y), "B", loess_span = 1)
  pts <- fit$risk_operating_points
  expect_equal(pts$threshold, c(.35, .55))
  expect_equal(c(fit$c_L, fit$c_H), c(.35, .55))
  expect_equal(pts$sensitivity, c(1, 2/3))
  expect_equal(pts$specificity, c(2/3, 1))
  marker <- fit$biomarker_operating_points
  expect_equal(marker$sensitivity, pts$sensitivity)
  expect_equal(marker$specificity, pts$specificity)
  expect_identical(marker$meets_target, c(TRUE, TRUE))
  expect_equal(marker$n_positive, c(3, 3))
  expect_equal(marker$n_negative, c(3, 3))
  for (i in 1:2) {
    expect_equal(mean(risk[y == 1] >= pts$threshold[i]), pts$sensitivity[i])
    expect_equal(mean(risk[y == 0] < pts$threshold[i]), pts$specificity[i])
  }
})

test_that("ties favor the higher achieved target and do not depend on row order", {
  risk <- (1:6) / 10
  y <- c(0, 0, 1, 1, 0, 1)
  fit_points <- function(ix) tryCatch(derive_cutoffs_sensspec(
    roc_fixture(risk[ix], y[ix]), "B", sens_target = .6, spec_target = .3,
    loess_span = 1), twocutoff_order_error = identity)
  err <- fit_points(1:6)
  expect_s3_class(err, "twocutoff_order_error")
  expect_equal(err$reason, "equal")
  expect_equal(c(err$c_L, err$c_H), c(.25, .25))
  expect_null(err[["class"]])
  pts <- err$risk_operating_points
  expect_equal(pts$threshold, c(.25, .25))
  expect_identical(fit_points(6:1)$risk_operating_points, pts)
})

test_that("only finite empirical thresholds can satisfy a target", {
  obj <- roc_fixture(c(.1, .1, .9, .9), c(0, 1, 0, 1))
  expect_error(derive_cutoffs_sensspec(obj, "B", sens_target = .8, spec_target = .5),
               "finite.*sensitivity")
  expect_error(derive_cutoffs_sensspec(obj, "B", sens_target = .5, spec_target = .8),
               "finite.*specificity")
  obj$data$adjusted_risk[] <- .5
  expect_error(derive_cutoffs_sensspec(obj, "B"), "finite")
  for (bad in list(NA_real_, Inf, -.1, 1.1, c(.8, .9))) {
    expect_error(derive_cutoffs_sensspec(obj, "B", sens_target = bad), "sens_target")
    expect_error(derive_cutoffs_sensspec(obj, "B", spec_target = bad), "spec_target")
  }
})
test_that("mapped targets count boundary ties, missing values and only development patients", {
  risk <- c(1, 3, 5, 4, 6, 9, NA, NA, 8, 7) / 16
  fit <- roc_fixture(risk, c(0, 0, 0, 1, 1, 1, NA, 0, 1, 0),
                     c(2, 5.5, 5, 1, 3.5, 6, 4, NA, 0, 10))
  fit$split <- list(development = 1:8, held_out = 9:10)
  testthat::local_mocked_bindings(fit_risk_curve = function(...) {
    list(method = "loess", curve = data.frame(biomarker = c(0, 16), fitted_risk = 0:1))
  }, .package = "TwoCutoff")
  cut <- derive_cutoffs_sensspec(fit, "B")
  marker <- cut$biomarker_operating_points
  perf <- evaluate_performance(cut, "y", cohort = "development")
  expect_gte(cut$risk_operating_points["rule_out", "sensitivity"], .8)
  expect_equal(marker$cutoff, c(3.5, 5.5))
  expect_equal(marker$sensitivity, c(2/3, 1/3))
  expect_equal(marker$specificity, c(1/3, 1))
  expect_equal(marker["rule_out", "sensitivity"], perf$Rule_Out_Sensitivity)
  expect_equal(marker["rule_in", "specificity"], perf$Rule_In_Specificity)
  expect_identical(marker$meets_target, c(FALSE, TRUE))
  expect_output(print(cut), "Development performance at the mapped biomarker cutoffs")
})
