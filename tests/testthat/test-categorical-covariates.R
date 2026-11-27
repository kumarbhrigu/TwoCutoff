test_that("categorical covariates give the same scores as their explicit encodings", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  d <- alzheimer_data
  site <- rep(c("A", "B", "C"), length.out = nrow(d))
  grade <- rep(c("mild", "moderate", "severe"), each = 7, length.out = nrow(d))
  site[5] <- NA
  grade[10] <- NA
  d$site <- factor(site, levels = c("C", "B", "A"))
  d$grade <- ordered(grade, levels = c("mild", "moderate", "severe"))
  d$site.A <- as.integer(site == "A")
  d$site.B <- as.integer(site == "B")
  d$site.C <- as.integer(site == "C")
  d$rank <- as.integer(d$grade) - 1L
  fit <- function(data, columns) {
    set.seed(123)
    adjust_score(data, "PTAU", "DISEASE", columns, validate = TRUE,
                 xgb_params = list(nthread = 1))
  }
  reference <- fit(d, c("SEX", "site.A", "site.B", "site.C", "rank"))
  d$SEX <- factor(d$SEX, levels = c(1, 0))
  encoded <- fit(d, c("SEX", "site", "grade"))
  expect_identical(encoded$included_rows, 1:500)
  expect_equal(encoded$data$adjusted_risk, reference$data$adjusted_risk)
  expect_true(all(is.finite(encoded$data$adjusted_risk)))
  expect_identical(encoded$covariate_encoding$grade$levels, c("mild", "moderate", "severe"))
  expect_identical(encoded$covariate_encoding$site$levels, c("A", "B", "C"))
  expect_true(is.na(encoded$data$site[5]))
})

test_that("the training rows determine categorical levels", {
  utils::data("alzheimer_data", package = "TwoCutoff", envir = environment())
  d <- alzheimer_data
  set.seed(123)
  train <- caret::createDataPartition(factor(d$DISEASE, levels = 0:1), p = 0.8, list = FALSE)
  held_out <- setdiff(seq_len(nrow(d)), train)
  d$site <- rep("known", nrow(d))
  d$site[held_out[1]] <- "new-site"
  d$site <- factor(d$site)
  set.seed(123)
  expect_error(adjust_score(d, "PTAU", "DISEASE", "site", validate = TRUE),
               "site.*new-site")
})
