test_that("binary labels retain their meaning across model and ROC calls", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  train <- function(d) {
    set.seed(123)
    adjust_score(d, "PTAU", "DISEASE", "AGE", validate = TRUE, xgb_params = list(nthread = 1))
  }
  reference <- train(alzheimer_data)
  d <- alzheimer_data
  d$DISEASE <- factor(d$DISEASE, levels = c(1, 0))
  fit <- train(d)
  expect_identical(fit$data$DISEASE, d$DISEASE)
  expect_equal(fit$data$adjusted_risk, reference$data$adjusted_risk)
  expect_equal(fit$test_auc, reference$test_auc)
  cuts <- function(fit) tryCatch(derive_cutoffs_sensspec(fit, "PTAU", "DISEASE"),
                                 twocutoff_order_error = identity)
  actual <- cuts(fit)
  expected <- cuts(reference)
  expect_identical(class(actual), class(expected))
  expect_identical(actual[c("c_L", "c_H", "risk_operating_points")],
                   expected[c("c_L", "c_H", "risk_operating_points")])
  expect_identical(actual[["class"]], expected[["class"]])
})

test_that("performance, net benefit and plot counts use displayed zero and one labels", {
  cut <- structure(list(data = data.frame(x = c(10, 30), y = 0:1,
                                         adjusted_risk = c(0.1, 0.9)),
                        c_L = 15, c_H = 25, class = c("Negative", "Positive")),
                   class = "cutoff.percentile")
  reference <- dca_analysis(cut, "y", thresholds = c(0.4, 0.5))$data
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (levels in list(0:1, 1:0)) {
    cut$data$y <- factor(c("0", "1"), levels = levels)
    metrics <- evaluate_performance(cut, "y")
    expect_equal(metrics$Sensitivity, 1)
    expect_equal(metrics$Specificity, 1)
    expect_equal(dca_analysis(cut, "y", thresholds = c(0.4, 0.5))$data, reference)
    counts <- plot_two_cutoff(cut, "x", "y", add_table = FALSE)[[1]]
    expect_equal(as.integer(counts["Disease", "Positive"]), 1L)
    expect_equal(as.integer(counts["Control", "Negative"]), 1L)
  }
  cut$data$y <- factor(c("0", "2"))
  expect_error(evaluate_performance(cut, "y"), "binary")
})
