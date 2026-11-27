fit_alzheimer_rows <- function(data, confounders = NULL, complete = TRUE, validate = FALSE) {
  set.seed(123)
  adjust_score(data, "PTAU", "DISEASE", confounders = confounders,
               CompCase = complete, validate = validate, maxit = 3000,
               xgb_params = list(nthread = 1))
}

test_that("a biomarker-only fit keeps 499 participants when an unused column has 100 NAs", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  d <- alzheimer_data
  d$participant <- seq_len(nrow(d))
  d$unused <- 1
  d$unused[1:100] <- NA
  d$PTAU[500] <- NA

  fit <- fit_alzheimer_rows(d)
  expected <- fit_alzheimer_rows(alzheimer_data[1:499, ])
  expect_identical(fit$data$participant, 1:499)
  expect_identical(fit$included_rows, 1:499)
  expect_identical(fit$excluded_by_column, list(PTAU = 500L))
  expect_identical(which(is.na(fit$data$unused)), 1:100)
  expect_equal(fit$data$p_disease, expected$data$p_disease, tolerance = 1e-10)
})

test_that("the outcome is required for supervised fits only", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  d <- alzheimer_data
  d$DISEASE[500] <- NA
  biomarker_only <- fit_alzheimer_rows(d)
  expect_identical(biomarker_only$included_rows, 1:500)
  expect_true(is.na(biomarker_only$data$DISEASE[500]))
  supervised <- fit_alzheimer_rows(d, "AGE")
  expect_identical(supervised$included_rows, 1:499)
  expect_identical(supervised$excluded_by_column, list(DISEASE = 500L))
  expect_true(all(is.finite(supervised$data$adjusted_risk)))
  expect_error(fit_alzheimer_rows(d, "AGE", complete = FALSE), "DISEASE")
})

test_that("complete cases use selected covariates and count overlapping exclusions once", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  d <- alzheimer_data
  d$AGE[c(4, 7)] <- NA
  d$SEX[7] <- NA
  d$BMI[] <- NA
  d$participant <- seq_len(nrow(d))
  fit <- fit_alzheimer_rows(d, c("AGE", "SEX"), validate = TRUE)
  keep <- setdiff(1:500, c(4L, 7L))
  expect_identical(fit$included_rows, keep)
  expect_identical(fit$data$participant, keep)
  expect_identical(fit$excluded_by_column, list(AGE = c(4L, 7L), SEX = 7L))
  expect_true(all(is.finite(fit$data$adjusted_risk)))
})

test_that("XGBoost handles missing covariates when complete cases are disabled", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  d <- alzheimer_data
  d$AGE[500] <- NA
  fit <- fit_alzheimer_rows(d, "AGE", complete = FALSE)
  expect_identical(fit$included_rows, 1:500)
  expect_length(fit$excluded_by_column, 0L)
  expect_true(is.na(fit$data$AGE[500]))
  predictors <- as.matrix(fit$data[, c("p_disease", "AGE")])
  native <- predict(fit$xgb_model, xgboost::xgb.DMatrix(predictors))
  expect_true(all(is.finite(fit$data$adjusted_risk)))
  expect_equal(fit$data$adjusted_risk, native)

  d$PTAU[1] <- NA
  expect_error(fit_alzheimer_rows(d, "AGE", complete = FALSE), "PTAU")
  d$AGE[] <- NA
  expect_error(fit_alzheimer_rows(d, "AGE"), "No complete rows")
})
test_that("an empty covariate selection is identical to a biomarker-only fit", {
  d <- alzheimer_data
  d$DISEASE[1] <- NA
  for (validate in c(FALSE, TRUE)) {
    fit <- function(columns) adjust_score(d, "PTAU", "DISEASE", confounders = columns,
                                          validate = validate, CompCase = TRUE)
    reference <- fit(NULL)
    empty <- fit(intersect("unused", names(d)))
    expect_identical(empty, reference)
    expect_equal(nrow(empty$data), 500)
    expect_null(empty$xgb_model)
    expect_identical(empty$split$held_out, integer())
  }
})
