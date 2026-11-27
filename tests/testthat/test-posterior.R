test_that("each observation uses the same fitted component weights", {
  posterior <- TwoCutoff:::p_disease_internal
  mu <- c(0, 2)
  sigma <- c(1, 1)
  lambda <- c(0.8, 0.2)

  expect_equal(posterior(rep(1, 4), mu, sigma, lambda), rep(0.2, 4))
  expect_equal(posterior(1, mu, sigma, lambda), 0.2)
  x <- c(-1, 0, 1, 2)
  perm <- c(2, 1, 4, 3)
  expect_equal(posterior(x[perm], mu, sigma, lambda),
               posterior(x, mu, sigma, lambda)[perm])
})

test_that("the higher-mean component is independent of the fitted labels", {
  posterior <- TwoCutoff:::p_disease_internal
  x <- c(-1, 0, 1, 2)
  low <- 0.8 * stats::dnorm(x, 0, 1)
  high <- 0.2 * stats::dnorm(x, 2, 1.5)
  expected <- high / (low + high)

  expect_equal(posterior(x, c(0, 2), c(1, 1.5), c(0.8, 0.2)), expected)
  expect_equal(posterior(x, c(2, 0), c(1.5, 1), c(0.2, 0.8)), expected)
  expect_error(posterior(x, c(1, 1), c(1, 2), c(0.8, 0.2)), "equal")
})

test_that("posterior odds remain defined when both ordinary densities underflow", {
  x <- c(-100, 100)
  actual <- TwoCutoff:::p_disease_internal(x, c(0, 2), c(1, 1), c(0.8, 0.2))
  # With unit variance the log density ratio simplifies to 2*x - 2.
  expected <- stats::plogis(log(0.2 / 0.8) + 2 * x - 2)
  expect_equal(log(actual), log(expected))
})

test_that("adjust_score returns the fitted mixture posterior on alzheimer_data", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  set.seed(123)
  fit <- adjust_score(alzheimer_data, biomarker = "PTAU", outcome = "DISEASE")
  high <- which.max(fit$mu)
  low <- which.min(fit$mu)
  x <- alzheimer_data$PTAU
  high_density <- fit$lambda[high] * stats::dnorm(x, fit$mu[high], fit$sigma[high])
  low_density <- fit$lambda[low] * stats::dnorm(x, fit$mu[low], fit$sigma[low])
  expected <- high_density / (high_density + low_density)

  expect_equal(fit$data$p_disease, expected, tolerance = 1e-10)
  expect_identical(fit$data$adjusted_risk, fit$data$p_disease)
  expect_output(print(fit), "Scores from the biomarker mixture posterior")
})
test_that("finite extreme observations retain the analytic posterior", {
  posterior <- TwoCutoff:::p_disease_internal
  x <- c(-1e200, -1e20, 1e20, 1e200)
  expect_equal(posterior(x, c(0, 2), c(1, 1), c(.5, .5)), c(0, 0, 1, 1))
  expect_equal(posterior(x, c(0, 2), c(1, 2), c(.5, .5)), rep(1, 4))
  expect_equal(posterior(x, c(0, 2), c(2, 1), c(.5, .5)), rep(0, 4))

  # A very small mean separation can still give a moderate posterior at huge x.
  expect_equal(posterior(c(-1e200, 1e200), c(0, 1e-200), c(1, 1), c(.8, .2)),
               plogis(log(.2/.8) + c(-1, 1)), tolerance = 1e-12)
  expect_equal(posterior(1.5e308, c(-1e308, 1e308), rep(1e308, 2), c(.5, .5)),
               plogis(3), tolerance = 1e-12)
  # Both squared z-scores overflow at these two exact equal-distance points.
  a <- 2^900
  expect_equal(posterior(c(a, -3*a), c(0, 3*a), c(1, 2), c(.5, .5)),
               rep(1/3, 2), tolerance = 1e-12)
  expect_equal(posterior(c(1, NA_real_), c(0, 2), c(1, 1), c(.5, .5)), c(.5, NA))
  # A large SD ratio and a tiny mean displacement can break apparent ties.
  expect_equal(posterior(c(-2^300, 2^300), c(0, 2^400), c(2^-100, 1), c(2^-100, 1)), c(0, 1))
  expect_equal(posterior(2^499, c(2^-200, 2^500), c(1, 1), c(.5, .5)), 0)
  expect_equal(posterior(c(0, 2^-500), c(-2^500, 2^500), c(1, 1), c(.5, .5)),
               c(.5, plogis(2)), tolerance = 1e-12)
})
