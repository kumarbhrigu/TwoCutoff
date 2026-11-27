test_that("LOESS keeps each fitted value with the concentration used to fit it", {
  b <- 1:61
  d <- data.frame(b = b, adjusted_risk = b / 62, y = c(0, rep(0:1, 30)))
  d$adjusted_risk[1] <- NA
  derive <- function(data) {
    obj <- structure(list(data = data, outcome = "y"), class = "twocutoff.adjscore")
    derive_cutoffs_sensspec(obj, "b", loess_span = .6)
  }
  raw <- derive(d)
  clean <- derive(d[-1, ])
  expect_equal(c(raw$c_L, raw$c_H), c(14.5, 48.5))
  expect_equal(c(raw$c_L, raw$c_H), c(clean$c_L, clean$c_H))
  expect_identical(raw$mapping_curve$row, 2:61)
  expect_equal(raw$mapping_curve$fitted_risk, d$adjusted_risk[raw$mapping_curve$row])
  expect_equal(raw$mapping_curve$biomarker, d$b[raw$mapping_curve$row])
  shuffled <- derive(d[rev(b), ])
  expect_equal(c(shuffled$c_L, shuffled$c_H), c(raw$c_L, raw$c_H))
})

test_that("isotonic fitted risks stay paired after a row permutation or a tied concentration", {
  set.seed(2)
  b <- c(1:19, 19)
  risk <- runif(20)
  expect_lt(cor(b, risk), 0)
  fit <- function(i) TwoCutoff:::fit_risk_curve(b[i], risk[i], seq_along(i), .6)
  first <- fit(1:20)
  ix <- sample(20)
  shuffled <- fit(ix)
  expect_identical(first$method, "isotonic")
  expect_equal(first$curve[c("biomarker", "fitted_risk")], shuffled$curve[c("biomarker", "fitted_risk")])
  order_used <- order(b, -risk)
  expect_equal(first$curve$biomarker, b[order_used])
  expect_equal(first$curve$fitted_risk, isoreg(b[order_used], risk[order_used])$yf)
  expect_equal(shuffled$curve$biomarker, b[ix][shuffled$curve$row])
})

test_that("fitting requires distinct concentrations and retains constant risk for inversion", {
  fit <- function(b, r) TwoCutoff:::fit_risk_curve(b, r, seq_along(b), .6)
  expect_error(fit(c(NA, 2, Inf), c(.1, .2, .3)), "distinct biomarker")
  expect_equal(fit(1:3, rep(.5, 3))$curve$fitted_risk, rep(.5, 3))
  expect_equal(fit(1:5, 5:1)$curve$fitted_risk, rep(3, 5))
})
