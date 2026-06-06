test_that("derive_cutoffs_percentile returns valid cutoffs", {
  set.seed(2)
  df <- data.frame(PTAU = rnorm(100, 30, 10),
                   DISEASE = rbinom(100, 1, 0.4))
  res <- adjust_score(df, biomarker = "PTAU", outcome = "DISEASE")
  cut <- derive_cutoffs_percentile(res, biomarker = "PTAU")

  expect_s3_class(cut, "cutoff.percentile")
  expect_true(cut$c_L < cut$c_H)
})


test_that("derive_cutoffs_sensspec works and warns", {
  set.seed(5)
  df <- data.frame(PTAU = rnorm(20), DISEASE = rbinom(20, 1, 0.5))
  res <- adjust_score(df, biomarker = "PTAU", outcome = "DISEASE")

  expect_warning(
    cut <- derive_cutoffs_sensspec(res, biomarker = "PTAU", outcome = "DISEASE"),
    "Rule-out cutoff"
  )
  expect_s3_class(cut, "cutoff.sensspec")
})
