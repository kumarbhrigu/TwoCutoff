test_that("derive_cutoffs_percentile returns valid cutoffs", {
  df <- data.frame(PTAU = rnorm(100, 30, 10),
                   DISEASE = rbinom(100, 1, 0.4))
  res <- adjust_score(df, biomarker = "PTAU", outcome = "DISEASE")
  cut <- derive_cutoffs_percentile(res, biomarker = "PTAU")

  expect_s3_class(cut, "cutoff.percentile")
  expect_true(cut$c_L < cut$c_H)
})
