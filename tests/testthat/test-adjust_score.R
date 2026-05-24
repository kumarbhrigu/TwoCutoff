test_that("adjust_score returns correct structure", {
  set.seed(1)
  df <- data.frame(
    PTAU = rnorm(100, 30, 10),
    DISEASE = rbinom(100, 1, 0.4)
  )
  res <- adjust_score(df, biomarker = "PTAU", outcome = "DISEASE")

  expect_s3_class(res, "twocutoff.adjscore")
  expect_true("p_disease" %in% names(res$data))
  expect_true("adjusted_risk" %in% names(res$data))
})
