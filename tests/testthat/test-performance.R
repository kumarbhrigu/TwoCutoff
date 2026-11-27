test_that("evaluate_performance returns correct metrics", {
  set.seed(3)
  df <- data.frame(PTAU = rnorm(20), DISEASE = rbinom(20, 1, 0.5))
  res <- adjust_score(df, biomarker = "PTAU", outcome = "DISEASE")
  cut <- derive_cutoffs_percentile(res, biomarker = "PTAU")
  perf <- evaluate_performance(cut, outcome = "DISEASE")

  expect_true(all(c("Sensitivity","Specificity","PPV","NPV") %in% names(perf)))
})


test_that("evaluate_performance metrics are valid", {
  res <- adjust_score(
    alzheimer_data,
    biomarker = "PTAU",
    outcome = "DISEASE",
    confounders = c("AGE","SEX","BMI","HTN","DM")
  )

  #cutoffs <- derive_cutoffs_sensspec(res, biomarker = "PTAU", outcome = "DISEASE")
  #res <- adjust_score(df, biomarker = "PTAU", outcome = "DISEASE")

  cut1 <- derive_cutoffs_percentile(res, biomarker = "PTAU")
  perf1 <- evaluate_performance(cut1, outcome = "DISEASE")
  expect_true(all(c("Sensitivity","Specificity","PPV","NPV") %in% names(perf1)))
  expect_true(all(perf1[, c("Sensitivity","Specificity","PPV","NPV")] >= 0 &
                    perf1[, c("Sensitivity","Specificity","PPV","NPV")] <= 1))
  expect_true(perf1$Percent_Indeterminate >= 0 &
                perf1$Percent_Indeterminate <= 100)


  cut2 <- derive_cutoffs_sensspec(res, biomarker = "PTAU", outcome = "DISEASE")
  expect_length(cut2$class, nrow(res$data))
  perf2 <- evaluate_performance(cut2, outcome = "DISEASE")
  expect_true(all(c("Sensitivity","Specificity","PPV","NPV") %in% names(perf2)))
  expect_true(all(perf2[, c("Sensitivity","Specificity")] >= 0 &
                    perf2[, c("Sensitivity","Specificity")] <= 1))
  expect_true(perf2$Percent_Indeterminate >= 0 &
                perf2$Percent_Indeterminate <= 100)
})
