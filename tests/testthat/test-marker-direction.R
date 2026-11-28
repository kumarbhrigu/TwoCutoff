test_that("a biomarker that clearly decreases with disease triggers a direction warning", {
  set.seed(7)
  y <- rbinom(400, 1, 0.3)
  ratio <- rnorm(400, -1.19 * y)
  expect_warning(
    suppressMessages(adjust_score(data.frame(R = ratio, Y = y), "R", "Y")),
    class = "twocutoff_direction_warning"
  )
  # Reorienting the marker removes the warning and leaves the fit usable.
  expect_no_warning(fit <- suppressMessages(adjust_score(data.frame(R = -ratio, Y = y), "R", "Y")))
  expect_s3_class(fit, "twocutoff.adjscore")
})

test_that("chance associations, missing outcomes and single-class data stay silent", {
  set.seed(4)
  noise <- data.frame(B = rnorm(50), Y = rbinom(50, 1, 0.5))
  observed <- as.numeric(pROC::auc(noise$Y, noise$B, levels = 0:1, direction = "<", quiet = TRUE))
  expect_lt(observed, 0.5)
  expect_no_warning(suppressMessages(adjust_score(noise, "B", "Y")))
  expect_no_warning(suppressMessages(adjust_score(data.frame(B = noise$B, Y = NA_real_), "B", "Y")))
  expect_no_warning(suppressMessages(adjust_score(data.frame(B = noise$B, Y = 0), "B", "Y")))
})

