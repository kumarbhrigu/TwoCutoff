test_that("a fixed outer holdout cannot change development parameters or cutoffs", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  d <- alzheimer_data
  d$id <- seq_len(nrow(d))
  d$PTAU[1] <- NA
  eligible <- d$id[-1]
  dev <- as.integer(withr::with_seed(123, caret::createDataPartition(
    factor(d$DISEASE[eligible], levels = 0:1), p = 0.8, list = FALSE)))
  held <- setdiff(seq_along(eligible), dev)
  # Freeze membership so perturbing test diagnoses cannot redraw a stratified split.
  testthat::local_mocked_bindings(createDataPartition = function(...) dev, .package = "TwoCutoff")
  fit <- function(data, validate = TRUE) {
    adjust_score(data, "PTAU", "DISEASE", c("AGE", "SEX"), validate = validate,
                 CompCase = TRUE, maxit = 5000, xgb_params = list(nthread = 1))
  }
  cutoffs <- function(model) list(
    derive_cutoffs_percentile(model, "PTAU"),
    suppressWarnings(derive_cutoffs_sensspec(model, "PTAU"))
  )
  reference <- fit(d[eligible[dev], ], validate = FALSE)
  original <- fit(d)
  changed <- d
  changed$PTAU[eligible[held]] <- changed$PTAU[eligible[held]] + 7
  changed$AGE[eligible[held]] <- changed$AGE[eligible[held]] + 5
  changed$DISEASE[eligible[held]] <- 1L - changed$DISEASE[eligible[held]]
  perturbed <- fit(changed)
  expected_cuts <- cutoffs(reference)

  for (actual in list(original, perturbed)) {
    expect_identical(actual$split, list(development = dev, held_out = held))
    expect_identical(actual$included_rows[dev], actual$data$id[dev])
    expect_identical(actual$included_rows[held], actual$data$id[held])
    expect_identical(actual[c("mu", "sigma", "lambda", "em", "best_nrounds", "cv_auc")],
                     reference[c("mu", "sigma", "lambda", "em", "best_nrounds", "cv_auc")])
    expect_identical(xgboost::xgb.dump(actual$xgb_model), xgboost::xgb.dump(reference$xgb_model))
    expect_identical(actual$data$adjusted_risk[dev], reference$data$adjusted_risk)
    both <- cutoffs(actual)
    for (i in seq_along(both)) {
      cut <- both[[i]]
      expect_identical(cut[c("c_L", "c_H")], expected_cuts[[i]][c("c_L", "c_H")])
      expect_identical(cut$split, actual$split)
      expect_identical(cut$included_rows, eligible)
      expect_equal(cut$class, ifelse(cut$data$PTAU < cut$c_L, "Negative",
                          ifelse(cut$data$PTAU > cut$c_H, "Positive", "Indeterminate")))
      manual <- cut
      manual$data <- cut$data[held, ]
      manual$class <- cut$class[held]
      manual$split <- NULL
      metrics <- evaluate_performance(cut, "DISEASE")
      check <- evaluate_performance(manual, "DISEASE")
      expect_identical(metrics$Cohort, "held_out")
      expect_equal(metrics$N, length(held))
      expect_equal(metrics[1:5], check[1:5])
      expect_equal(evaluate_performance(cut, "DISEASE", cohort = "development")$N, length(dev))
    }
    comparison <- compare_performance(both[[1]], both[[2]], "DISEASE")
    expect_identical(comparison$Cohort, rep("held_out", 2))
    expect_equal(comparison$N, rep(length(held), 2))
  }
  expect_false(identical(original$data$p_disease[held], perturbed$data$p_disease[held]))
})

test_that("held-out labels and measurements cannot move either cutoff estimator", {
  b <- c(seq(.02, .80, length.out = 40), seq(.20, .98, length.out = 40),
         seq(.03, .16, length.out = 10), seq(.84, .97, length.out = 10))
  y <- c(rep(0:1, each = 40), rep(0:1, each = 10))
  obj <- structure(list(data = data.frame(b, y, adjusted_risk = b),
                        outcome = "y", split = list(development = 1:80, held_out = 81:100)),
                   class = "twocutoff.adjscore")
  derive <- function(x) {
    cut <- derive_cutoffs_sensspec(x, "b", sens_target = .9, spec_target = .9)
    c(cut$c_L, cut$c_H)
  }
  expect_equal(derive(obj), c(.27, .73))
  flip <- c(81:83, 98:100)
  obj$data$y[flip] <- 1L - obj$data$y[flip]
  expect_equal(derive(obj), c(.27, .73))

  obj$data <- data.frame(b = c(1:10, 21:30, 11:12), y = 0,
                         adjusted_risk = c(rep(0, 10), rep(1, 10), 0, 0))
  obj$split <- list(development = 1:20, held_out = 21:22)
  expect_equal(derive_cutoffs_percentile(obj, "b")$c_L, 8.2)
  # Both fallback percentiles must also come from development rows.
  middle <- obj
  middle$data$adjusted_risk[] <- .5
  fallback <- derive_cutoffs_percentile(middle, "b", low_thresh = 0, high_thresh = 1)
  expect_equal(c(fallback$c_L, fallback$c_H), unname(quantile(obj$data$b[1:20], c(.05, .95))))
  obj$split <- NULL
  legacy <- derive_cutoffs_percentile(obj, "b")
  expect_equal(legacy$c_L, 9.8)
  expect_equal(evaluate_performance(legacy, "y")$N, 22L)
  expect_error(evaluate_performance(legacy, "y", cohort = "held_out"), "held.out")
  obj$test_auc <- 0.8
  expect_warning(derive_cutoffs_percentile(obj, "b"), "no recorded split")
  obj$split <- list(development = 1:20, held_out = 20:22)
  expect_error(derive_cutoffs_percentile(obj, "b"), "exactly once")
})
test_that("the explicit supervised reference model uses the same eligible rows and split", {
  fit <- function(covars, boost) adjust_score(alzheimer_data, "PTAU", "DISEASE", covars,
                                              validate = TRUE, fit_xgboost = boost,
                                              xgb_params = list(nthread = 1))
  base <- fit(character(), TRUE)
  full <- fit(c("AGE", "SEX", "BMI", "HTN", "DM"), TRUE)
  expect_identical(base$included_rows, full$included_rows)
  expect_identical(base$split, full$split)
  expect_identical(base$class_counts, full$class_counts)
  expect_identical(base$data$p_disease, full$data$p_disease)
  expect_true(length(base$best_nrounds) == 1L && base$best_nrounds > 0)
  expect_length(base$covariate_encoding, 0L)
  predictor <- matrix(base$data$p_disease, ncol = 1, dimnames = list(NULL, "p_disease"))
  expect_equal(as.numeric(predict(base$xgb_model, xgboost::xgb.DMatrix(predictor))),
               base$data$adjusted_risk)
  expect_true(is.finite(as.numeric(base$test_auc)))
  expect_output(print(base), "Supervised outcome predictions")
  expect_error(fit("AGE", FALSE), "Selected covariates")
  expect_error(fit(NULL, NA), "fit_xgboost")
})
