test_that("decision curves use the requested probability column and display all strategies", {
  obj <- list(data = data.frame(y = c(1, 1, rep(0, 8)), score = c(.9, .9, rep(.1, 8))))
  dc <- dca_analysis(obj, "y", c(.5, .6), risk_col = "score")
  expect_equal(dc$data$NB_model, c(.2, .2))
  expect_equal(dc$data$NB_all, c(-.6, -1))
  expect_equal(dc$data$NB_none, c(0, 0))
  limits <- dc$plot$coordinates$limits$y
  expect_true(limits[1] <= -1 && limits[2] >= .2)
  expect_equal(dc$counts[["used"]], 10)
  expect_equal(dca_analysis(obj, "y", .5, "score", -.15)$plot$coordinates$limits$y[1], -.15)
  expect_error(dca_analysis(obj, "y", .5, "score", 2), "ylim_lower")
  for (bad in list(1, NA, -1, Inf, numeric(0))) {
    expect_error(dca_analysis(obj, "y", bad, "score"), "thresholds")
  }
  obj$data$score[1] <- 1.1
  expect_error(dca_analysis(obj, "y", .5, "score"), "probabilities")
})

test_that("DCA reports the held-out denominator used for every strategy", {
  obj <- list(data = data.frame(y = c(0, 1, 1, 0, 1, NA, NA),
                                score = c(.9, .1, .9, .1, NA, .7, NA)),
              split = list(development = 1:2, held_out = 3:7))
  dc <- dca_analysis(obj, "y", c(0, .5), "score")
  expect_equal(dc$cohort, "held_out")
  expect_equal(dc$counts, c(total = 5, used = 2, missing_risk = 2, missing_outcome = 2, excluded = 3))
  expect_equal(dc$data$NB_model, c(.5, .5))
  expect_equal(dc$data$NB_all, c(.5, 0))
  expect_equal(dca_analysis(obj, "y", .5, "score", cohort = "all")$counts[["used"]], 4)
  expect_equal(dca_analysis(obj, "y", .5, "score", cohort = "development")$data$NB_model, -.5)
  obj$data$score[] <- NA_real_
  expect_error(dca_analysis(obj, "y", .5, "score"), "No patients")
})
