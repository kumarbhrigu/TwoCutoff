test_that("derive_cutoffs_percentile returns valid cutoffs", {
  set.seed(2)
  df <- data.frame(PTAU = rnorm(100, 30, 10),
                   DISEASE = rbinom(100, 1, 0.4))
  res <- adjust_score(df, biomarker = "PTAU", outcome = "DISEASE")
  cut <- derive_cutoffs_percentile(res, biomarker = "PTAU")

  expect_s3_class(cut, "cutoff.percentile")
  expect_true(cut$c_L < cut$c_H)
})


test_that("both variance models retain the empirical ROC point when free variance yields multiple cutoffs", {
  set.seed(5)
  df <- data.frame(PTAU = rnorm(20), DISEASE = rbinom(20, 1, 0.5))
  shared <- adjust_score(df, biomarker = "PTAU", outcome = "DISEASE")
  cut <- derive_cutoffs_sensspec(shared)
  expect_s3_class(cut, "cutoff.sensspec")
  expect_lt(cut$c_L, cut$c_H)
  expect_gte(cut$risk_operating_points["rule_in", "specificity"], .8)

  free <- adjust_score(df, biomarker = "PTAU", outcome = "DISEASE", variance = "free")
  cut <- tryCatch(derive_cutoffs_sensspec(free),
                  twocutoff_mapping_error = identity)
  expect_gte(cut$risk_operating_points["rule_in", "specificity"], .8)
  expect_s3_class(cut, "twocutoff_mapping_error")
  expect_identical(unname(cut$status), c("multiple", "multiple"))
})


test_that("the bundled data give a rule-out point meeting the sensitivity target", {
  res <- adjust_score(
    alzheimer_data,
    biomarker = "PTAU",
    outcome = "DISEASE",
    confounders = c("AGE","SEX","BMI","HTN","DM")
  )

  cut <- derive_cutoffs_sensspec(res, biomarker = "PTAU", outcome = "DISEASE")
  expect_gte(cut$risk_operating_points["rule_out", "sensitivity"], .8)
  expect_s3_class(cut, "cutoff.sensspec")
})
