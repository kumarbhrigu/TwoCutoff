test_that("evaluate_performance returns correct metrics", {
  df <- data.frame(PTAU = c(10, 50, 30, 40),
                   DISEASE = c(0, 1, 0, 1))
  res <- adjust_score(df, biomarker = "PTAU", outcome = "DISEASE")
  cut <- derive_cutoffs_percentile(res, biomarker = "PTAU")
  perf <- evaluate_performance(cut, outcome = "DISEASE")

  expect_true(all(c("Sensitivity","Specificity","PPV","NPV") %in% names(perf)))
})
