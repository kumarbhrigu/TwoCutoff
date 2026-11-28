test_that("an unconverged EM fit fails before posterior scoring", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  testthat::local_mocked_bindings(
    p_disease_internal = function(...) stop("Unexpected posterior calculation"),
    .package = "TwoCutoff"
  )
  set.seed(123)
  invisible(utils::capture.output(
    reference <- mixtools::normalmixEM(alzheimer_data$PTAU, k = 2, maxit = 1, arbvar = FALSE)
  ))
  expected_change <- diff(reference$all.loglik)
  set.seed(71)
  before <- .Random.seed
  err <- tryCatch(adjust_score(alzheimer_data, "PTAU", "DISEASE", maxit = 1),
                  error = identity)
  expect_s3_class(err, "twocutoff_em_error")
  expect_match(conditionMessage(err), "1 iteration")
  expect_match(conditionMessage(err), sprintf("%.10g", expected_change), fixed = TRUE)
  expect_equal(err$em$iterations, 1L)
  expect_equal(err$em$loglik_change, expected_change)
  expect_false(err$em$converged)
  expect_true(err$em$at_limit)
  expect_identical(.Random.seed, before)
})

test_that("the last permitted iteration can legitimately meet the tolerance", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  set.seed(123)
  invisible(utils::capture.output(
    reference <- mixtools::normalmixEM(alzheimer_data$PTAU, k = 2, epsilon = 1e-6, arbvar = FALSE)
  ))
  iterations <- length(reference$all.loglik) - 1L
  set.seed(54)
  fit <- adjust_score(alzheimer_data, "PTAU", "DISEASE", maxit = iterations)
  expect_true(fit$em$converged)
  expect_true(fit$em$at_limit)
  expect_identical(fit$em$iterations, iterations)
  expect_equal(fit$em$loglik_change, tail(diff(reference$all.loglik), 1L))
  expect_equal(fit$mu, reference$mu)
  expect_true(all(is.finite(fit$data$p_disease)))
})

test_that("variance selects the mixture model and defaults to shared", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  fit <- function(...) adjust_score(alzheimer_data, "PTAU", "DISEASE", ...)
  default <- fit()
  shared <- fit(variance = "shared", maxit = 10000, epsilon = 1e-6)
  expect_identical(default, shared)
  expect_identical(default$variance, "shared")
  expect_length(default$sigma, 2L)
  expect_equal(default$sigma[1], default$sigma[2])
  expect_output(print(default), "Mixture variance: shared")
  expect_error(fit(variance = "pooled"), "shared.*free")

  # The unrestricted fit must reproduce the historical mixtools call at the same seed.
  invisible(utils::capture.output(reference <- withr::with_seed(123,
    mixtools::normalmixEM(alzheimer_data$PTAU, k = 2, maxit = 1000, epsilon = 1e-8))))
  free <- fit(variance = "free", maxit = 1000, epsilon = 1e-8)
  expect_identical(free$variance, "free")
  expect_equal(free$sigma, reference$sigma)
  expect_equal(free$mu, reference$mu)
  expect_equal(free$lambda, reference$lambda)
  expect_equal(free$data$p_disease, reference$posterior[, which.max(reference$mu)])
})

test_that("an invalid or decreasing likelihood trace cannot certify convergence", {
  check <- function(history) {
    TwoCutoff:::check_em_convergence(list(all.loglik = history, restarts = 0L), 10L, 1e-8)
  }
  expect_error(check(c(-100, -101)), "decreased", class = "twocutoff_em_error")
  expect_error(check(c(-100, NaN)), "non-finite", class = "twocutoff_em_error")
  expect_error(check(-100), "0 iteration", class = "twocutoff_em_error")
  expect_true(check(c(-1, -1 - .Machine$double.eps))$converged)
  expect_false(check(c(-5, -5))$at_limit)
})

test_that("the fit seed controls the mixture, split, folds and final predictions", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  observed <- new.env()
  testthat::local_mocked_bindings(
    createDataPartition = function(...) {
      indices <- caret::createDataPartition(...)
      observed$train <- as.integer(indices)
      indices
    },
    xgb.cv = function(...) {
      cv <- xgboost::xgb.cv(...)
      observed$folds <- cv$folds
      cv
    }, .package = "TwoCutoff"
  )
  run <- function(external_seed, validate, fit_seed = 123L) {
    set.seed(external_seed)
    before <- .Random.seed
    fit <- adjust_score(alzheimer_data, "PTAU", "DISEASE", c("AGE", "SEX"),
                        validate = validate, seed = fit_seed, maxit = 3000,
                        xgb_params = list(nthread = 1))
    expect_identical(.Random.seed, before)
    list(mu = fit$mu, sigma = fit$sigma, lambda = fit$lambda, em = fit$em,
         train = observed$train, folds = observed$folds, rounds = fit$best_nrounds,
         cv_auc = fit$cv_auc, test_auc = fit$test_auc,
         posterior = fit$data$p_disease, risks = fit$data$adjusted_risk)
  }
  for (validate in c(FALSE, TRUE)) {
    first <- run(1, validate)
    expect_identical(run(2, validate), first)
  }
  set.seed(123)
  expected_train <- caret::createDataPartition(factor(alzheimer_data$DISEASE, levels = 0:1),
                                              p = 0.8, list = FALSE)
  expect_identical(first$train, as.integer(expected_train))
  changed <- run(1, TRUE, fit_seed = 1L)
  expect_false(identical(first$train, changed$train))
  expect_false(identical(first$mu, changed$mu))
})
