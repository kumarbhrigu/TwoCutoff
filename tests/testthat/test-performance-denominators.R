performance_fixture <- function(y, zones) {
  structure(list(data = data.frame(y), class = zones, c_L = 1, c_H = 2),
            class = "cutoff.percentile")
}

test_that("two missing results in four patients give one-half coverage", {
  obj <- performance_fixture(c(1, 0, 0, 1), c("Positive", "Negative", NA, NA))
  p <- evaluate_performance(obj, "y")
  expect_equal(as.numeric(p[1, c("Sensitivity", "Specificity", "PPV", "NPV")]), rep(1, 4))
  expect_equal(c(p$N, p$N_Definitive, p$N_Indeterminate, p$N_Missing_Classification),
               c(4, 2, 0, 2))
  expect_equal(c(p$N_Evaluable, p$Definitive_Coverage), c(2, .5))
  obj$data$y[c(1, 3)] <- NA
  p <- evaluate_performance(obj, "y")
  expect_equal(c(p$N_Evaluable, p$N_Missing_Outcome, p$Definitive_Coverage), c(1, 2, .5))
  expect_true(is.na(p$Sensitivity) && is.na(p$Rule_Out_Sensitivity))
  expect_equal(p$Rule_In_Specificity, 1)
})

test_that("two cutoff-specific rates include known gray-zone outcomes in their denominators", {
  obj <- performance_fixture(rep(c(1, 0), each = 50),
    rep(c("Negative", "Indeterminate", "Positive", "Negative", "Indeterminate", "Positive"),
        c(5, 25, 20, 30, 18, 2)))
  p <- evaluate_performance(obj, "y")
  expect_equal(c(p$TP, p$FN, p$TN, p$FP), c(20, 5, 30, 2))
  expect_equal(c(p$Indeterminate_Positive, p$Indeterminate_Negative), c(25, 18))
  expect_equal(c(p$N, p$N_Evaluable, p$N_Indeterminate, p$Definitive_Coverage), c(100, 100, 43, .57))
  expect_equal(c(p$Sensitivity, p$Specificity, p$Rule_Out_Sensitivity, p$Rule_In_Specificity),
               c(.8, .938, .90, .96))
})

test_that("missing biomarker values are distinct from boundary values and empty zones", {
  expect_identical(TwoCutoff:::classify_biomarker(c(NA, NaN, -Inf, Inf, 1, 2), 1, 2),
                   c(rep(NA_character_, 4), rep("Indeterminate", 2)))
  obj <- performance_fixture(c(0, 1, 0), rep("Indeterminate", 3))
  obj$data$b <- c(NA, 1, 2)
  obj$biomarker <- "b"
  p <- evaluate_performance(obj, "y")
  expect_equal(c(p$N_Indeterminate, p$N_Missing_Classification, p$N_Evaluable), c(2, 1, 2))
  expect_equal(c(p$Rule_Out_Sensitivity, p$Rule_In_Specificity), c(1, 1))
  expect_true(all(is.na(p[1, c("Sensitivity", "Specificity", "PPV", "NPV")])))
  obj$class[1] <- "invalid"
  expect_error(evaluate_performance(obj, "y"), "Unrecognized classification")
})
