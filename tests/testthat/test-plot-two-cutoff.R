test_that("plot points, panel labels and tables use the performance evaluation rows", {
  obj <- structure(list(data = data.frame(b = 1:6, y = rep(0:1, 3)), biomarker = "b",
                        class = c("Negative", NA, "Indeterminate", "Positive", "Positive", "Positive"),
                        c_L = 2, c_H = 3, split = list(development = c(1L, 3L, 4L, 6L),
                                                      held_out = c(5L, 2L))),
                   class = "cutoff.percentile")
  seen <- new.env()
  testthat::local_mocked_bindings(wrap_plots = function(plots, ...) {
    seen$subtitle <- plots[[1]]$labels$subtitle
    seen$points <- plots[[1]]$data$biomarker
    patchwork::wrap_plots(plots, ...)
  }, .package = "TwoCutoff")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  plot_bins <- function(...) plot_two_cutoff(obj, "b", "y", add_table = FALSE, ...)
  held <- plot_bins()[[1]]
  expect_equal(sum(held), evaluate_performance(obj, "y")$N)
  expect_equal(as.integer(held["Disease", "Missing"]), 1L)
  expect_identical(seen$points, 5L)
  expect_identical(seen$subtitle, "Held-out cohort (N = 2)")
  expect_equal(sum(plot_bins(cohort = "development")[[1]]), 4)
  expect_equal(sum(plot_bins(cohort = "all")[[1]]), 6)
  obj$c_H <- c(3, 4)
  expect_equal(vapply(plot_bins(), sum, integer(1)), c(2L, 2L))
})

test_that("plot coordinates preserve concentration, and its table includes missing observations", {
  obj <- list(data = data.frame(b = c(1, 2, 3, 4, NA, Inf), y = c(0, 0, 1, NA, 1, 0)),
              biomarker = "b", c_L = 2, c_H = 3)
  seen <- new.env()
  testthat::local_mocked_bindings(wrap_plots = function(plots, ...) {
    seen$points <- ggplot2::ggplot_build(plots[[1]])$data[[1]]
    patchwork::wrap_plots(plots, ...)
  }, .package = "TwoCutoff")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  tbl <- plot_two_cutoff(obj, "b", "y", add_table = FALSE)[[1]]
  expect_identical(as.numeric(seen$points$y), c(1, 2, 3, 4))
  expect_equal(sum(tbl), 6)
  expect_equal(sum(tbl[, "Missing"]), 2)
  expect_equal(sum(tbl[, "Indeterminate"]), 2)
  expect_equal(as.integer(tbl["Missing outcome", "Positive"]), 1L)
  obj$class <- c(NA, "Indeterminate", "Indeterminate", "Positive", NA, NA)
  saved <- plot_two_cutoff(obj, "b", "y", add_table = FALSE)[[1]]
  expect_equal(sum(saved[, "Missing"]), 3)
  expect_identical(as.numeric(seen$points$y), c(2, 3, 4))
  expect_error(plot_two_cutoff(obj, "y", "y"), "derived for biomarker")
  obj$c_L <- c(1, 2)
  obj$c_H <- c(3, 4, 5)
  expect_error(plot_two_cutoff(obj, "b", "y"), "one value per panel")
})
