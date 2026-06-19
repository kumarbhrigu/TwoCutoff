#' Evaluate classification performance
#'
#' Computes diagnostic performance metrics based on classification results
#' from cutoff functions (percentile-based or ROC-based).
#'
#' The function uses the classification vector returned by
#' \code{derive_cutoffs_percentile()} or \code{derive_cutoffs_sensspec()}
#' and compares it against the true disease labels to compute:
#'
#' \itemize{
#'   \item \strong{NPV (Negative Predictive Value)}:
#'         TN / (TN + FN), proportion of true negatives among predicted negatives.
#'   \item \strong{PPV (Positive Predictive Value)}:
#'         TP / (TP + FP), proportion of true positives among predicted positives.
#'   \item \strong{Overall Sensitivity}:
#'         TP / (TP + FN) across the full cohort.
#'   \item \strong{Overall Specificity}:
#'         TN / (TN + FP) across the full cohort.
#'   \item \strong{\% in Middle Zone}:
#'         Proportion of subjects classified as indeterminate
#'         (those with biomarker values between c_L and c_H).
#' }
#'
#' @param cutoff_result Output list from \code{derive_cutoffs_percentile()} or
#'        \code{derive_cutoffs_sensspec()}, containing classification vector.
#' @param outcome Character, name of binary disease outcome column (0/1).
#'
#' @details
#' Indeterminate subjects (those with biomarker values between the rule-out
#' cutoff \code{c_L} and the rule-in cutoff \code{c_H}) are excluded from the
#' sensitivity and specificity calculations. They do not contribute to the
#' counts of true positives, true negatives, false positives, or false negatives.
#' This design is intentional to reflect clinical practice, where patients in
#' the gray zone are not classified as definitively diseased or non-diseased.
#' As a result, sensitivity and specificity are computed only on subjects
#' outside the indeterminate zone, while the proportion of indeterminate cases
#' is reported separately.
#'
#' @return Data frame with performance metrics.
#'
#' @examples
#' \donttest{n <- 500
#' set.seed(123)
#'
#' # outcome
#' DISEASE <- rbinom(n, 1, 0.35)
#'
#' # biomarker depends on disease
#' PTAU <- rnorm(n, mean = 25 + 10 * DISEASE, sd = 8)
#'
#' # confounders (optional noise)
#' AGE <- round(rnorm(n, 73, 7))
#' SEX <- sample(c(0, 1), n, replace = TRUE)
#' BMI <- rnorm(n, 25, 4)
#' HTN <- rbinom(n, 1, 0.3)
#' DM <- rbinom(n, 1, 0.2)
#'
#' df <- data.frame(PTAU, AGE, SEX, BMI, HTN, DM, DISEASE)
#'
#' res <- adjust_score(
#' df,
#' biomarker = "PTAU",
#' outcome = "DISEASE",
#' confounders = c("AGE","SEX","BMI","HTN","DM"))
#'
#' cutoffs <- derive_cutoffs_percentile(res, biomarker = "PTAU")
#' # cutoffs <- derive_cutoffs_sensspec(res, biomarker = "PTAU")
#'
#' perf <- evaluate_performance(cutoffs, outcome = "DISEASE")}
#'
#'
#' @export
evaluate_performance <- function(cutoff_result, outcome) {

  # Accept either cutoff.percentile or cutoff.sensspec
  if (!(inherits(cutoff_result, "cutoff.percentile") || inherits(cutoff_result, "cutoff.sensspec"))) {
    stop("\n cutoff_result must be a 'cutoff.percentile' or 'cutoff.sensspec' object.\n")
  }

  data <- cutoff_result$data

  if (!(outcome %in% names(data))) {
    stop("Outcome variable '", outcome, "' not found in dataset.")
  }

  predictions <- factor(cutoff_result$class,
                        levels = c("Positive","Negative","Indeterminate"))
  true_labels <- as.numeric(data[[outcome]])

  # Confusion matrix counts
  tp <- sum(predictions == "Positive" & true_labels == 1, na.rm = TRUE)
  tn <- sum(predictions == "Negative" & true_labels == 0, na.rm = TRUE)
  fp <- sum(predictions == "Positive" & true_labels == 0, na.rm = TRUE)
  fn <- sum(predictions == "Negative" & true_labels == 1, na.rm = TRUE)
  ind <- sum(predictions == "Indeterminate", na.rm = TRUE)
  total <- length(true_labels)

  # Metrics
  sens <- ifelse((tp + fn) > 0, tp / (tp + fn), NA)
  spec <- ifelse((tn + fp) > 0, tn / (tn + fp), NA)
  ppv  <- ifelse((tp + fp) > 0, tp / (tp + fp), NA)
  npv  <- ifelse((tn + fn) > 0, tn / (tn + fn), NA)
  pct_ind <- ind / total * 100

  # Build tidy data frame
  perf <- data.frame(
    Sensitivity = round(sens, 3),
    Specificity = round(spec, 3),
    PPV = round(ppv, 3),
    NPV = round(npv, 3),
    Percent_Indeterminate = round(pct_ind, 1)
  )


  return(perf)


}
