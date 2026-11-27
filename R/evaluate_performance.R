#' Evaluate classification performance
#'
#' Computes diagnostic performance metrics based on classification results
#' from cutoff functions (percentile-based or ROC-based).
#'
#' @param cutoff_result Output list from \code{derive_cutoffs_percentile()} or
#'        \code{derive_cutoffs_sensspec()}, containing classification vector.
#' @param outcome Character, name of binary disease outcome column (0/1).
#' @param cohort Evaluation cohort. The default uses held-out rows when a split is available
#'   and all rows otherwise. Select development, held_out or all to request a specific subset.
#'
#' @details
#' The three zone counts cover the selected cohort. A missing or non-finite biomarker
#' produces a missing classification. A measured value exactly on either cutoff is
#' indeterminate. Definitive coverage divides the number classified positive or
#' negative by the full cohort size, including patients with unknown outcomes.
#'
#' Sensitivity and specificity use patients with a definitive classification and a
#' known outcome. PPV and NPV use known outcomes in the positive and negative zones.
#' Rule-out sensitivity counts positive outcomes in the positive or indeterminate
#' zone divided by positive outcomes with a valid classification. Rule-in specificity
#' counts negative outcomes in the negative or indeterminate zone divided by negative
#' outcomes with a valid classification. A zero denominator yields \code{NA}.
#'
#' @return A one-row data frame with performance metrics.
#' The result includes the cohort size, definitive and indeterminate counts, missing
#' classification and outcome counts, and the number with a known outcome and valid
#' classification (\code{N_Evaluable}). Missing outcomes and missing classifications
#' can overlap. The six counts by outcome and zone give the numerators and denominators
#' for \code{Rule_Out_Sensitivity} and \code{Rule_In_Specificity}.
#' \code{Definitive_Coverage} and both cutoff-specific rates are proportions.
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
evaluate_performance <- function(cutoff_result, outcome,
                                 cohort = c("auto", "held_out", "development", "all")) {

  # Accept either cutoff.percentile or cutoff.sensspec
  if (!(inherits(cutoff_result, "cutoff.percentile") || inherits(cutoff_result, "cutoff.sensspec"))) {
    stop("\n cutoff_result must be a 'cutoff.percentile' or 'cutoff.sensspec' object.\n")
  }

  check_cutoff_order(cutoff_result$c_L, cutoff_result$c_H)
  data <- cutoff_result$data

  if (!(outcome %in% names(data))) {
    stop("Outcome variable '", outcome, "' not found in dataset.")
  }

  cohort <- evaluation_cohort(cutoff_result, match.arg(cohort))
  rows <- cohort_rows(cutoff_result, cohort)
  if (length(cutoff_result$class) != nrow(data)) stop("Expected one classification per data row.")
  predictions <- as.character(cutoff_result$class[rows])
  if (!all(is.na(predictions) | predictions %in% c("Positive", "Negative", "Indeterminate"))) {
    stop("Unrecognized classification in the evaluation cohort.")
  }
  # Older cutoff objects could label an unavailable biomarker as indeterminate.
  biomarker <- cutoff_result[["biomarker"]]
  if (length(biomarker) == 1L && biomarker %in% names(data)) {
    predictions[!is.finite(data[[biomarker]][rows])] <- NA_character_
  }
  true_labels <- binary_outcome(data[[outcome]][rows], outcome)

  # Confusion matrix counts
  tp <- sum(predictions == "Positive" & true_labels == 1, na.rm = TRUE)
  tn <- sum(predictions == "Negative" & true_labels == 0, na.rm = TRUE)
  fp <- sum(predictions == "Positive" & true_labels == 0, na.rm = TRUE)
  fn <- sum(predictions == "Negative" & true_labels == 1, na.rm = TRUE)
  ind <- sum(predictions == "Indeterminate", na.rm = TRUE)
  total <- length(true_labels)

  pos_gray <- sum(predictions == "Indeterminate" & true_labels == 1, na.rm = TRUE)
  neg_gray <- sum(predictions == "Indeterminate" & true_labels == 0, na.rm = TRUE)
  pos <- tp + fn + pos_gray
  neg <- tn + fp + neg_gray
  definitive <- sum(predictions %in% c("Positive", "Negative"))
  rate <- function(count, denominator) {
    if (denominator == 0L) NA_real_ else count / denominator
  }

  # Build tidy data frame
  perf <- data.frame(
    Sensitivity = round(rate(tp, tp + fn), 3),
    Specificity = round(rate(tn, tn + fp), 3),
    PPV = round(rate(tp, tp + fp), 3),
    NPV = round(rate(tn, tn + fn), 3),
    Percent_Indeterminate = round(100 * rate(ind, total), 1),
    Cohort = cohort,
    N = total,
    N_Definitive = definitive,
    N_Indeterminate = ind,
    N_Missing_Classification = sum(is.na(predictions)),
    N_Missing_Outcome = sum(is.na(true_labels)),
    N_Evaluable = pos + neg,
    Definitive_Coverage = rate(definitive, total),
    Rule_Out_Sensitivity = rate(tp + pos_gray, pos),
    Rule_In_Specificity = rate(tn + neg_gray, neg),
    TP = tp, FN = fn, TN = tn, FP = fp,
    Indeterminate_Positive = pos_gray, Indeterminate_Negative = neg_gray
  )


  return(perf)


}
