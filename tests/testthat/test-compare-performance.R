test_that("comparison checks patient identity and preserves cutoff precision", {
  d <- data.frame(id = c("A", "B", "C", "D"), b = c(.2, .4003, .5, .9), y = c(0, 0, 1, 1))
  p <- structure(list(data = d, c_L = .4004, c_H = .7, biomarker = "b",
                      class = c("Negative", "Negative", "Indeterminate", "Positive"),
                      included_rows = 1:4), class = "cutoff.percentile")
  r <- p
  class(r) <- "cutoff.sensspec"
  same <- compare_performance(p, r, "y")
  expect_identical(same$c_L, c(.4004, .4004))
  expect_equal(same$N_Definitive, c(3, 3))
  ix <- c(3, 1, 4, 2)
  r$data <- r$data[ix, ]
  r$class <- r$class[ix]
  r$included_rows <- r$included_rows[ix]
  expect_error(compare_performance(p, r, "y"), "match in order")
  expect_equal(compare_performance(p, r, "y", id_col = "id"), same)
  r$data$b[1] <- .01
  expect_error(compare_performance(p, r, "y", id_col = "id"), "must agree")
  r$data$b[1] <- .5
  r$data$y[1] <- 0
  expect_error(compare_performance(p, r, "y", id_col = "id"), "must agree")
  r$data$id[1] <- "X"
  expect_error(compare_performance(p, r, "y", id_col = "id"), "different patient IDs")
  r$data$id[1] <- r$data$id[2]
  expect_error(compare_performance(p, r, "y", id_col = "id"), "unique")
  r$data$id[1] <- NA
  expect_error(compare_performance(p, r, "y", id_col = "id"), "nonmissing")
  r$biomarker <- "age"
  expect_error(compare_performance(p, r, "y"), "same biomarker")
})
