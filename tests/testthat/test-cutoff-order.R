test_that("percentile cutoffs must be finite and strictly ordered before assigning zones", {
  derive <- function(b) {
    obj <- structure(list(data = data.frame(b = b, adjusted_risk = rep(c(.01, .9), each = 6))),
                     class = "twocutoff.adjscore")
    derive_cutoffs_percentile(obj, "b")
  }
  for (b in list(rep(5, 12), rep(c(10, 2), each = 6))) {
    err <- tryCatch(derive(b), twocutoff_order_error = identity)
    expect_s3_class(err, "twocutoff_order_error")
    expect_equal(c(err$c_L, err$c_H), b[c(1, 12)])
    expect_equal(err$reason, if (b[1] == b[12]) "equal" else "crossed")
    expect_null(err[["class"]])
  }
  expect_equal(derive(1:12)$class, c(rep("Negative", 4), rep("Indeterminate", 4),
                                     rep("Positive", 4)))
  expect_error(TwoCutoff:::check_cutoff_order(NA_real_, 10), class = "twocutoff_order_error")
})

test_that("evaluation and plotting reject overlapping zones in saved objects", {
  old <- structure(list(data = data.frame(b = 1:4, y = c(0, 0, 1, 1)),
                        class = rep("Negative", 4), c_L = 3, c_H = 2),
                   class = "cutoff.sensspec")
  expect_error(evaluate_performance(old, "y"), class = "twocutoff_order_error")
  expect_error(plot_two_cutoff(old, "b", "y"), class = "twocutoff_order_error")
  old$c_L <- c(1, 2)
  err <- tryCatch(plot_two_cutoff(old, "b", "y"), twocutoff_order_error = identity)
  expect_equal(err$panel, 2L)
  expect_equal(err$reason, "equal")
})
