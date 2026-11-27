test_that("a real LOESS with three solutions reports them before classification", {
  b <- seq_len(40)
  risk <- .15 + .55 * b / 40 + .22 * sin(4 * pi * b / 40)
  obj <- structure(list(data = data.frame(b, adjusted_risk = risk, y = rep(0:1, 20)),
                        outcome = "y"), class = "twocutoff.adjscore")
  err <- tryCatch(derive_cutoffs_sensspec(obj, "b"), error = identity)
  expect_s3_class(err, "twocutoff_mapping_error")
  expect_identical(unname(err$status), c("multiple", "multiple"))
  expect_equal(err$candidates$rule_out$lower, c(1.1973, 10.7093, 17.6623), tolerance = 1e-4)
  expect_equal(err$candidates$rule_in$lower, c(23.3438, 28.1460, 39.4502), tolerance = 1e-4)
  expect_true(all(is.na(err$cutoffs)))
  expect_null(err[["class"]])
  for (rule in names(err$candidates)) {
    values <- err$candidates[[rule]]
    expect_equal(values$lower, values$upper)
    risks <- approx(err$mapping_curve$biomarker, err$mapping_curve$fitted_risk,
                    xout = values$lower)$y
    expect_equal(risks, rep(err$risk_operating_points[rule, "threshold"], nrow(values)))
  }
})

test_that("inverse candidates include plateaus, isolated vertices and boundary hits once", {
  inverse <- function(x, y, target) {
    TwoCutoff:::inverse_candidates(data.frame(biomarker = x, fitted_risk = y), target)
  }
  y <- c(.1, .5, .5, .5, .8, .5, .9)
  expect_equal(inverse(1:7, y, .5), data.frame(lower = c(2, 6), upper = c(4, 6)))
  expect_equal(inverse(c(1, 2, 2, 3), c(.1, .5, .5, .9), .5),
               data.frame(lower = 2, upper = 2))
  expect_equal(inverse(1:3, c(.1, .8, .1), .8), data.frame(lower = 2, upper = 2))
  expect_equal(inverse(1:3, c(.8, .4, .2), .8), data.frame(lower = 1, upper = 1))
  expect_equal(inverse(1:3, c(.8, .4, .2), .3), data.frame(lower = 2.5, upper = 2.5))
  expect_equal(nrow(inverse(1:3, c(.2, .4, .7), .1)), 0L)
  expect_equal(inverse(1:3, rep(.5, 3), .5), data.frame(lower = 1, upper = 3))
})

test_that("an isotonic plateau and an unreachable target preserve separate diagnostics", {
  # Development risk and labels give the ROC midpoints .4 and .7. The fitted
  # inverse curve is controlled here to exercise both statuses in the same call.
  obj <- structure(list(data = data.frame(b = 1:6, y = rep(0:1, each = 3),
                         adjusted_risk = c(.1, .3, .6, .5, .8, .9)), outcome = "y"),
                   class = "twocutoff.adjscore")
  testthat::local_mocked_bindings(fit_risk_curve = function(...) {
    list(method = "isotonic", curve = data.frame(biomarker = 1:4,
                                                 fitted_risk = c(.2, .4, .4, .6)))
  }, .package = "TwoCutoff")
  err <- tryCatch(derive_cutoffs_sensspec(obj, "b"), error = identity)
  expect_s3_class(err, "twocutoff_mapping_error")
  expect_identical(unname(err$status), c("plateau", "out_of_range"))
  expect_equal(err$candidates$rule_out, data.frame(lower = 2, upper = 3))
  expect_equal(nrow(err$candidates$rule_in), 0L)
  expect_equal(err$fitted_risk_range, c(.2, .6))
  expect_match(conditionMessage(err), "rule_out")
  expect_match(conditionMessage(err), "rule_in")
})
