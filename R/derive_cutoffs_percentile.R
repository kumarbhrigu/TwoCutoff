#' Derive percentile-based biomarker cutoffs using adjusted risk
#'
#' Implements a two-cutoff approach to classify subjects into rule-out,
#' rule-in, or indeterminate zones using confounder-adjusted risk scores.
#'
#' \strong{Method}
#' \itemize{
#' \item The function uses \code{adjusted_risk} (from \code{adjust_score()})
#'         to define clinically meaningful risk groups.
#'   \item Low-risk group: subjects with adjusted risk < \code{low_thresh} (default 0.05),
#'   representing individuals unlikely to have disease.
#'         The rule-out cutoff (\code{c_L}) is defined as the 80th percentile
#'         of biomarker values within this group.
#'
#'   \item High-risk group: subjects with adjusted risk greater than \code{high_thresh}
#'         (default 0.70), representing individuals likely to have disease.
#'         The rule-in cutoff (\code{c_H}) is defined as the 20th percentile
#'         of biomarker values within this group.
#'   \item If either group is too small, fallback cutoffs are used based on
#'         the global biomarker distribution (5th and 95th percentiles).
#'   \item Final classification: biomarker < \code{c_L} "Negative";
#'         biomarker > \code{c_H} "Positive"; otherwise "Indeterminate".
#' }
#'
#' @param adjust_result Output list from \code{adjust_score()}, containing
#'        the dataset with biomarker, adjusted_risk, and outcome.
#' @param biomarker Character, name of biomarker column.
#' @param low_thresh Numeric, threshold for defining the low-risk group
#' (default = 0.05). Very small datasets may produce too few low-risk
#' subjects at extreme thresholds, triggering fallback cutoffs.
#'
#' @param high_thresh Numeric, threshold for defining the high-risk group
#' (default = 0.70). Very small datasets may produce too few high-risk
#' subjects at extreme thresholds, triggering fallback cutoffs.
#'
#' @param low_pct Numeric, percentile used to derive the rule-out cutoff
#'        within the low-risk group (default = 0.80).
#' @param high_pct Numeric, percentile used to derive the rule-in cutoff
#'        within the high-risk group (default = 0.20).
#'
#' @return List with rule-out cutoff (\code{c_L}), rule-in cutoff (\code{c_H}),
#'         classification vector, and augmented dataset.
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
#' confounders = c("AGE","SEX","BMI","HTN","DM")
#' )
#'
#' cutoffs <- derive_cutoffs_percentile(res, biomarker = "PTAU")
#' cutoffs$c_L; cutoffs$c_H
#' table(cutoffs$class)}
#'
#' @author Bhrigu Kumar Rajbongshi, Seyed Ehsan Saffari and Nastaran Marzban
#'
#' @references
#' Giacomucci, G., Crucitti, C., Ingannato, A., et al. (2025).
#' The two cut-offs approach for plasma p-tau217 in detecting Alzheimer's disease.
#' Alzheimer's & Dementia: Diagnosis, Assessment & Disease Monitoring, 17:e70116.
#'
#' Hazan, J., Liu, K.Y., Isaacs, J.D., Howard, R. (2025).
#' Cut-points and gray zones: The challenges of integrating Alzheimer's disease plasma biomarkers into clinical practice.
#' Alzheimer's & Dementia, 21:e70113.
#'
#' @importFrom stats quantile
#' @importFrom dplyr case_when
#'
#' @export
derive_cutoffs_percentile <- function(adjust_result,
                                      biomarker,
                                      low_thresh = 0.05,
                                      high_thresh = 0.70,
                                      low_pct = 0.80,   # NEW: user-facing argument
                                      high_pct = 0.20) { # NEW: user-facing argument
  if (!inherits(adjust_result, "twocutoff.adjscore"))
    stop("\n adjust_result: Not an 'twocutoff.adjscore' object.\n")

  data <- adjust_result$data

  if (!(biomarker %in% names(data))) {
    stop("Biomarker variable '", biomarker, "' not found in dataset.")
  }
  if (!("adjusted_risk" %in% names(data))) {
    stop("adjust_score() output must contain 'adjusted_risk'.")
  }

  biomarker_values <- data[[biomarker]]
  risk_scores <- data$adjusted_risk

  # Define low-risk and high-risk groups
  low_group <- biomarker_values[risk_scores < low_thresh]
  high_group <- biomarker_values[risk_scores >= high_thresh]

  # Rule-out cutoff (c_L)
  if (length(low_group) > 5) {
    c_L <- quantile(low_group, low_pct, na.rm = TRUE)   # use argument
  } else {
    c_L <- quantile(biomarker_values, 0.05, na.rm = TRUE)
    message(
      "Number of cases below low_thresh = ", low_thresh,
      " is too small, so fallback to 5th percentile of biomarker was used. ",
      "Consider using another low_thresh value if your dataset is small."
    )
  }

  # Rule-in cutoff (c_H)
  if (length(high_group) > 5) {
    c_H <- quantile(high_group, high_pct, na.rm = TRUE) # use argument
  } else {
    c_H <- quantile(biomarker_values, 0.95, na.rm = TRUE)
    message(
      "Number of cases above high_thresh = ", high_thresh,
      " is too small, so fallback to 95th percentile of biomarker was used. ",
      "Consider using another high_thresh value if your dataset is small."
    )
  }

  # --- Validate cutoff ordering ---
  if (c_L >= c_H) {
    warning(
      "Rule-out cutoff (c_L) >= rule-in cutoff (c_H). ",
      "Classifications may be unreliable."
    )
  }

  # Classification based on cutoffs
  classification <- dplyr::case_when(
    biomarker_values < c_L ~ "Negative",
    biomarker_values > c_H ~ "Positive",
    TRUE ~ "Indeterminate"
  )

  result <- list(
    biomarker = biomarker,          # NEW: store biomarker name
    c_L = as.numeric(c_L),
    c_H = as.numeric(c_H),
    class = classification,
    data = data
  )
  class(result) <- "cutoff.percentile"
  return(result)
}
