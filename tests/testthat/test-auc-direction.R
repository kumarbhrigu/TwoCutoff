test_that("AUC uses the declared risk direction and reports undefined cohorts", {
  y <- c(0, 0, 1, 1)
  expect_equal(as.numeric(TwoCutoff:::risk_auc(y, c(.9, .8, .2, .1), "test")), 0)
  expect_equal(as.numeric(TwoCutoff:::risk_auc(y, rep(.5, 4L), "test")), .5)
  expect_warning(auc <- TwoCutoff:::risk_auc(c(0, 0), c(.3, .7), "test"),
                 "test.*2 negative.*0 positive")
  expect_identical(auc, NA_real_)
})

test_that("the ROC cutoffs use the same direction as the AUC", {
  n <- 40L
  risk <- seq_len(n) / n
  obj <- structure(list(outcome = "y", data = data.frame(b = risk, adjusted_risk = risk,
                            y = rep(c(1, 0), each = n / 2L))), class = "twocutoff.adjscore")
  observed <- new.env()
  testthat::local_mocked_bindings(roc = function(...) {
    curve <- pROC::roc(...)
    observed$curve <- curve
    curve
  }, .package = "TwoCutoff")
  suppressWarnings(derive_cutoffs_sensspec(obj, "b"))
  expect_identical(observed$curve$direction, "<")
  expect_equal(as.numeric(pROC::auc(observed$curve)), 0)
  obj$data$y <- 0
  expect_error(derive_cutoffs_sensspec(obj, "b"), "40 negative.*0 positive")
})

test_that("five stratified folds require five development subjects of each class", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  d <- alzheimer_data[1:100, ]
  d$DISEASE <- c(rep(0, 95), rep(1, 5))
  expect_error(adjust_score(d, "PTAU", "DISEASE", "AGE", validate = TRUE, seed = 1),
               "5-fold.*76 negative.*4 positive")
  d$DISEASE <- rep(0:1, each = 50)
  result <- adjust_score(d, "PTAU", "DISEASE", "AGE", validate = TRUE, maxit = 5000,
                         xgb_params = list(nthread = 1))
  expect_equal(unname(result$class_counts$development), c(40L, 40L))
  expect_equal(unname(result$class_counts$held_out), c(10L, 10L))
  expect_equal(unname(result$class_counts$cv_folds), matrix(8L, 5, 2))
  held <- result$split$held_out
  scores <- result$data$adjusted_risk[held]
  labels <- result$data$DISEASE[held]
  differences <- outer(scores[labels == 1], scores[labels == 0], "-")
  expect_equal(as.numeric(result$test_auc), mean((differences > 0) + 0.5 * (differences == 0)))
  expect_warning(loss_fit <- adjust_score(d, "PTAU", "DISEASE", "AGE",
                 xgb_params = list(nthread = 1, eval_metric = "logloss"), maxit = 5000),
                 "did not record a finite AUC")
  expect_identical(loss_fit$cv_auc, NA_real_)
  expect_true(all(is.finite(loss_fit$data$adjusted_risk)))
  expect_error(adjust_score(d, "PTAU", "DISEASE", "AGE",
                            xgb_params = list(objective = "binary:logitraw")), "probabilit")
})

test_that("a single-class outer holdout keeps predictions and records an undefined AUC", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  d <- alzheimer_data
  d$DISEASE <- rep(0:1, each = 250L)
  held <- 1:10
  testthat::local_mocked_bindings(createDataPartition = function(...) setdiff(1:500, held),
                                  .package = "TwoCutoff")
  expect_warning(result <- adjust_score(d, "PTAU", "DISEASE", "AGE", validate = TRUE,
                  maxit = 5000, xgb_params = list(nthread = 1)), "held.out.*10 negative.*0 positive")
  expect_identical(result$test_auc, NA_real_)
  expect_true(all(is.finite(result$data$adjusted_risk[held])))
})
