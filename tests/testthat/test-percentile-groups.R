percentile_fixture <- function(b, risk) {
  structure(list(data = data.frame(b, adjusted_risk = risk)), class = "twocutoff.adjscore")
}

test_that("five usable patients trigger the same fallback with a missing or middle risk", {
  risk <- c(rep(.01, 5), NA, rep(.9, 6))
  cut <- derive_cutoffs_percentile(percentile_fixture(1:12, risk), "b")
  risk[6] <- .5
  known <- derive_cutoffs_percentile(percentile_fixture(1:12, risk), "b")
  expect_equal(c(cut$c_L, cut$c_H), c(1.55, 8))
  expect_equal(c(known$c_L, known$c_H), c(cut$c_L, cut$c_H))
  expect_identical(cut$group_counts, c(low = 5L, high = 6L))
  expect_identical(cut$fallback_used, c(low = TRUE, high = FALSE))
  expect_identical(cut$fallback_pool_n, 12L)
  risk[6] <- .01
  risk[7] <- NA
  cut <- derive_cutoffs_percentile(percentile_fixture(1:12, risk), "b")
  expect_identical(cut$group_counts, c(low = 6L, high = 5L))
  expect_identical(cut$fallback_used, c(low = FALSE, high = TRUE))
  expect_equal(c(cut$c_L, cut$c_H), c(5, 11.45))
})

test_that("both measurements must be finite to count toward a group", {
  d <- percentile_fixture(c(1:5, Inf, 7:11, NA, 13:15),
                          c(rep(.01, 6), rep(.9, 6), -Inf, Inf, NaN))
  cut <- derive_cutoffs_percentile(d, "b")
  expect_identical(cut$group_counts, c(low = 5L, high = 5L))
  expect_identical(cut$fallback_used, c(low = TRUE, high = TRUE))
  expected <- quantile(d$data$b[is.finite(d$data$b)], c(.05, .95), names = FALSE)
  expect_equal(c(cut$c_L, cut$c_H), expected)
  expect_error(derive_cutoffs_percentile(percentile_fixture(c(NA_real_, Inf), 0:1), "b"),
               "finite development biomarker")
})

test_that("risk limits and quantiles are valid probabilities and group membership is disjoint", {
  d <- percentile_fixture(1:12, rep(c(.1, .5), each = 6))
  for (arg in c("low_thresh", "high_thresh", "low_pct", "high_pct")) {
    for (value in list(-.1, 1.1, NA_real_, Inf, c(.2, .3))) {
      args <- c(list(d, "b"), stats::setNames(list(value), arg))
      expect_error(do.call(derive_cutoffs_percentile, args), arg)
    }
  }
  expect_error(derive_cutoffs_percentile(d, "b", .8, .2), "low_thresh.*high_thresh")
  expect_identical(derive_cutoffs_percentile(d, "b", .5, .5)$group_counts, c(low = 6L, high = 6L))
})
