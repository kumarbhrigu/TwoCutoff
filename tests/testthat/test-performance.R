test_that("evaluate_performance returns correct metrics", {
  set.seed(3)
  df <- data.frame(PTAU = c(10, 50, 30, 40),
                   DISEASE = c(0, 1, 0, 1))
  res <- adjust_score(df, biomarker = "PTAU", outcome = "DISEASE")
  cut <- derive_cutoffs_percentile(res, biomarker = "PTAU")
  perf <- evaluate_performance(cut, outcome = "DISEASE")

  expect_true(all(c("Sensitivity","Specificity","PPV","NPV") %in% names(perf)))
})


test_that("evaluate_performance metrics are valid", {
  set.seed(6)
  df <- data.frame(PTAU = rnorm(40), DISEASE = rbinom(40, 1, 0.5))
  res <- adjust_score(df, biomarker = "PTAU", outcome = "DISEASE")

  cut1 <- derive_cutoffs_percentile(res, biomarker = "PTAU")
  perf1 <- evaluate_performance(cut1, outcome = "DISEASE")
  expect_true(all(c("Sensitivity","Specificity","PPV","NPV") %in% names(perf1)))
  expect_true(all(perf1 >= 0 & perf1 <= 1))

  cut2 <- derive_cutoffs_sensspec(res, biomarker = "PTAU", outcome = "DISEASE")
  perf2 <- evaluate_performance(cut2, outcome = "DISEASE")
  expect_true(all(c("Sensitivity","Specificity","PPV","NPV") %in% names(perf2)))
  expect_true(all(perf2 >= 0 & perf2 <= 1))
})
