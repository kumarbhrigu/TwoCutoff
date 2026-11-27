test_that("CV selection uses the logged row for either early stopping format", {
  evaluation <- data.frame(iter = 1:3, test_auc_mean = c(0.72, 0.75, 0.78))
  legacy <- list(best_iteration = 2L, evaluation_log = evaluation)
  current <- list(early_stop = list(best_iteration = 2L), evaluation_log = evaluation)
  for (cv in list(legacy, current)) {
    result <- TwoCutoff:::cv_selection(cv)
    expect_equal(result$rounds, 2L)
    expect_equal(result$auc, 0.75)
  }
  for (invalid in list(NULL, 0L, 1.5, 4L, NA_integer_)) {
    cv <- list(best_iteration = invalid, evaluation_log = evaluation)
    expect_error(TwoCutoff:::cv_selection(cv), "iteration")
  }
  current$evaluation_log <- data.frame(iter = 1:3, test_logloss_mean = c(0.7, 0.6, 0.65))
  expect_warning(result <- TwoCutoff:::cv_selection(current), "AUC")
  expect_equal(result$rounds, 2L)
  expect_identical(result$auc, NA_real_)
})

test_that("the fitted booster uses the round chosen by its own cross-validation", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  recorded <- new.env()
  testthat::local_mocked_bindings(
    xgb.cv = function(...) {
      recorded$cv <- xgboost::xgb.cv(...)
      recorded$cv
    }, .package = "TwoCutoff"
  )

  set.seed(123)
  fit <- adjust_score(alzheimer_data, "PTAU", "DISEASE", c("AGE", "SEX"),
                      xgb_params = list(nthread = 1))
  cv <- recorded$cv
  selected <- if (is.null(cv[["early_stop"]])) cv$best_iteration else cv$early_stop$best_iteration
  actual <- if ("xgb.get.num.boosted.rounds" %in% getNamespaceExports("xgboost")) {
    getExportedValue("xgboost", "xgb.get.num.boosted.rounds")(fit$xgb_model)
  } else {
    fit$xgb_model$niter
  }
  expect_equal(actual, selected)
  expect_equal(fit$best_nrounds, selected)
  expect_equal(fit$cv_auc, cv$evaluation_log$test_auc_mean[cv$evaluation_log$iter == selected])
})
