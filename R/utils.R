p_disease_internal <- function(x, mu, sigma, lambda) {
  # posterior probability calculation
  num <- lambda * dnorm(x, mean = mu[2], sd = sigma[2])
  den <- (1 - lambda) * dnorm(x, mean = mu[1], sd = sigma[1]) + num
  num / den
}
