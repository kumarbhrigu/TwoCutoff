#' Compare cutoff methods
#'
#' Compares rule-out and rule-in cutoffs, classification results,
#' and performance metrics across multiple cutoff methods.
#'
#' @param percentile_result Output list from \code{derive_cutoffs_percentile()}.
#' @param sensspec_result Output list from \code{derive_cutoffs_sensspec()}.
#' @param outcome Character, name of binary disease outcome column (0/1).
#'
#' @return Data frame summarizing cutoffs and performance metrics for each method.
#'
#' @examples
#' \donttest{n <- 200
#' set.seed(123)
#'
#' # outcome
#' DISEASE <- rbinom(n, 1, 0.35)
#'
#' # biomarker depends on disease
#' PTAU <- rnorm(n, mean = 25 + 10 * DISEASE, sd = 8)
#'
#'# confounders (optional noise)
#' AGE <- round(rnorm(n, 73, 7))
#' SEX <- sample(c(0,1), n, replace = TRUE)
#' BMI <- rnorm(n, 25, 4)
#' HTN <- rbinom(n, 1, 0.3)
#' DM <- rbinom(n, 1, 0.2)
#'
#' df <- data.frame(PTAU, AGE, SEX, BMI, HTN, DM, DISEASE)
#'
#' res <- adjust_score(
#'  df,
#'  biomarker = "PTAU",
#'  outcome = "DISEASE",
#'  confounders = c("AGE","SEX","BMI","HTN","DM")
#')
#'
#' cutoffs_p <- derive_cutoffs_percentile(res, biomarker = "PTAU")
#' cutoffs_r <- derive_cutoffs_sensspec(res, biomarker = "PTAU", outcome = "DISEASE")
#' compare_performance(cutoffs_p, cutoffs_r, outcome = "DISEASE")}
#'
#' @export
compare_performance <- function(percentile_result,
                                sensspec_result,
                                outcome) {

  if (!inherits(percentile_result, "cutoff.percentile"))
    stop("\n percentile_result: Not a 'cutoff.percentile' object.\n")

  if (!inherits(sensspec_result, "cutoff.sensspec"))
    stop("\n sensspec_result: Not a 'cutoff.sensspec' object.\n")

  # Evaluate performance for each method
  perf_p <- evaluate_performance(percentile_result, outcome)
  perf_r <- evaluate_performance(sensspec_result, outcome)

  # Build summary table
  summary_table <- data.frame(
    Method = c("Percentile-based", "ROC-based"),
    c_L = c(percentile_result$c_L, sensspec_result$c_L),
    c_H = c(percentile_result$c_H, sensspec_result$c_H),
    Sensitivity = c(perf_p$Sensitivity, perf_r$Sensitivity),
    Specificity = c(perf_p$Specificity, perf_r$Specificity),
    PPV = c(perf_p$PPV, perf_r$PPV),
    NPV = c(perf_p$NPV, perf_r$NPV),
    Percent_Indeterminate = c(perf_p$Percent_Indeterminate,
                              perf_r$Percent_Indeterminate)
  )


  # Round only numeric columns
  summary_table_fmt <- summary_table
  numeric_cols <- sapply(summary_table_fmt, is.numeric)
  summary_table_fmt[numeric_cols] <- lapply(summary_table_fmt[numeric_cols], round, 3)

  return(summary_table_fmt)
}
