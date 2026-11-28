# test-adjust_score.R

test_that("adjust_score returns correct structure", {
  set.seed(1)
  df <- data.frame(
    PTAU = rnorm(100, 30, 10),
    DISEASE = rbinom(100, 1, 0.4)
  )
  res <- adjust_score(df, biomarker = "PTAU", outcome = "DISEASE")

  expect_s3_class(res, "twocutoff.adjscore")
  expect_equal(res$em$maxit, 10000)
  expect_equal(res$em$epsilon, 1e-6)
  expect_lt(res$em$iterations, res$em$maxit)
  expect_true("p_disease" %in% names(res$data))
  expect_true("adjusted_risk" %in% names(res$data))
})

test_that("adjust_score handles validation and errors", {
  set.seed(4)
  df <- data.frame(PTAU = rnorm(50), DISEASE = rbinom(50, 1, 0.5))

  # validate = TRUE
  res <- adjust_score(df, biomarker = "PTAU", outcome = "DISEASE", validate = TRUE)
  expect_false("test_auc" %in% names(res))

  # missing biomarker
  expect_error(adjust_score(df, biomarker = "XYZ", outcome = "DISEASE"))

  # non-binary outcome
  df$DISEASE <- sample(letters[1:3], 50, replace = TRUE)
  expect_error(adjust_score(df, biomarker = "PTAU", outcome = "DISEASE"))
})
