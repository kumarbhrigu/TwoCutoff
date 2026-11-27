test_that("ambiguous predictor roles and output collisions fail before fitting", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  testthat::local_mocked_bindings(
    normalmixEM = function(...) stop("Unexpected call to fit the mixture"),
    .package = "TwoCutoff"
  )
  fit <- function(d, biomarker = "PTAU", outcome = "DISEASE", confounders = NULL) {
    adjust_score(d, biomarker, outcome, confounders)
  }
  d <- alzheimer_data
  expect_error(fit(d, confounders = c("AGE", "DISEASE")), "DISEASE")
  expect_error(fit(d, confounders = c("AGE", "AGE")), "AGE")
  expect_error(fit(d, confounders = "PTAU"), "PTAU")
  expect_error(fit(d, biomarker = "DISEASE"), "DISEASE")

  names(d)[names(d) == "PTAU"] <- "p_disease"
  expect_error(fit(d, biomarker = "p_disease"), "p_disease")
  d <- alzheimer_data
  names(d)[names(d) == "DISEASE"] <- "adjusted_risk"
  expect_error(fit(d, outcome = "adjusted_risk"), "adjusted_risk")
  d <- alzheimer_data
  d$p_disease <- 0.5
  expect_error(fit(d), "p_disease")
  d <- alzheimer_data
  names(d)[names(d) == "BMI"] <- "AGE"
  expect_error(fit(d, confounders = "AGE"), "AGE")
})
test_that("both cutoff methods use the fitted marker and reject a replacement column", {
  fit <- adjust_score(alzheimer_data, "PTAU", "DISEASE", c("AGE", "SEX", "BMI", "HTN", "DM"),
                      xgb_params = list(nthread = 1))
  expect_identical(fit$biomarker, "PTAU")
  old <- fit
  old$biomarker <- NULL
  for (derive in list(derive_cutoffs_percentile, derive_cutoffs_sensspec)) {
    expect_error(derive(fit, "AGE"), "fit used biomarker 'PTAU'.*'AGE'")
    expect_error(derive(fit, "DISEASE"), "fit used biomarker 'PTAU'.*'DISEASE'")
    automatic <- derive(fit)
    expect_identical(automatic, derive(fit, "PTAU"))
    expect_error(derive(old), "original biomarker")
    expect_identical(derive(old, "PTAU"), automatic)
  }
})
