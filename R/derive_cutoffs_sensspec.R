#' Derive ROC-based biomarker cutoffs using adjusted risk
#'
#' Implements a ROC-guided two-cutoff approach to classify subjects into
#' rule-out, rule-in, or indeterminate zones using confounder-adjusted risk scores.
#'
#' \strong{Method}
#' \itemize{
#'   \item Compute ROC curve with predictor = \code{adjusted_risk} and outcome = true disease status.
#'   \item Identify thresholds:
#'         \itemize{
#'           \item Rule-out threshold (\code{T_L}): lowest risk threshold with sensitivity\eqn{\geq} \code{sens_target} (default 0.80).
#'           \item Rule-in threshold (\code{T_H}): highest risk threshold with specificity\eqn{\geq} \code{spec_target} (default 0.80).
#'         }
#'   \item Map thresholds back to biomarker scale by fitting a LOESS regression
#'         (\code{adjusted_risk \eqn{\sim} biomarker}, default span = 0.35 (user-adjustable via loess_span)) and
#'          interpolating biomarker values at \code{T_L} and \code{T_H}.
#'   \item Classification:
#'         \itemize{
#'           \item biomarker < \code{c_L}= "Negative" (rule-out).
#'           \item biomarker > \code{c_H}= "Positive" (rule-in).
#'           \item otherwise = "Indeterminate".
#'         }
#' }
#'
#' @param adjust_result Output list from \code{adjust_score()}, containing
#'        the augmented dataset with biomarker, adjusted_risk, and outcome.
#' @param biomarker Character, name of biomarker column.
#' @param outcome Character, name of binary disease outcome column (0/1).
#'        If missing, the outcome stored in \code{adjust_result} will be used.
#' @param sens_target Numeric, target sensitivity for rule-out threshold (default = 0.80).
#' @param spec_target Numeric, target specificity for rule-in threshold (default = 0.80).
#' @param loess_span Numeric, smoothing parameter for LOESS regression (default = 0.35). Smaller values give more flexibility, larger values give smoother fits.
#' @return List with rule-out cutoff (\code{c_L}), rule-in cutoff (\code{c_H}),
#'         classification vector, and augmented dataset.
#'
#' @examples
#' n <- 500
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
#' cutoffs <- derive_cutoffs_sensspec(res, biomarker = "PTAU", outcome = "DISEASE")
#' cutoffs$c_L; cutoffs$c_H
#' table(cutoffs$class)
#'
#' @author Bhrigu Kumar Rajbongshi, Seyed Ehsan Saffari and Nastaran Marzban
#' @references
#' Giacomucci, G., Crucitti, C., Ingannato, A., et al. (2025).
#' *The two cut-offs approach for plasma p-tau217 in detecting Alzheimer's disease.*
#' Alzheimer's & Dementia: Diagnosis, Assessment & Disease Monitoring, 17:e70116.
#'
#' Hazan, J., Liu, K.Y., Isaacs, J.D., Howard, R. (2025).
#' *Cut-points and gray zones: The challenges of integrating Alzheimer's disease plasma biomarkers into clinical practice.*
#' Alzheimer's & Dementia, 21:e70113.
#'
#' @importFrom stats loess approx cor isoreg
#' @importFrom pROC roc coords
#' @importFrom dplyr case_when
#'
#' @export
derive_cutoffs_sensspec <- function(adjust_result,
                                    biomarker,
                                    outcome,
                                    sens_target = 0.80,
                                    spec_target = 0.80,
                                    loess_span = 0.35) {

  if (!inherits(adjust_result, "twocutoff.adjscore"))
    stop("\n adjust_result: Not an 'twocutoff.adjscore' object.\n")


  data <- adjust_result$data

  if (!(biomarker %in% names(data))) {
    stop("Biomarker variable '", biomarker, "' not found in dataset.")
  }

  # Handle missing outcome FIRST
  if (missing(outcome)) {
    if (!("outcome" %in% names(adjust_result))) {
      stop("Outcome not provided and not found in adjust_result.")
    }
    outcome <- adjust_result$outcome
  }

  # Now safe to check
  if (!(outcome %in% names(data))) {
    stop("Outcome variable '", outcome, "' not found in dataset.")
  }
  if (!("adjusted_risk" %in% names(data))) {
    stop("adjust_score() output must contain 'adjusted_risk'.")
  }

  biomarker_values <- data[[biomarker]]
  risk_scores <- data$adjusted_risk
  true_labels <- data[[outcome]]

  # --- Compute ROC curve ---
  roc_obj <- roc(true_labels, risk_scores, quiet = TRUE)

  # Rule-out threshold (T_L): sensitivity ≥ sens_target
  sens_cut <- coords(roc_obj,
                           x = sens_target,
                           input = "sensitivity",
                           ret = "threshold",
                           transpose = FALSE)


  # Rule-in threshold (T_H): specificity ≥ spec_target
  spec_cut <- coords(roc_obj,
                           x = spec_target,
                           input = "specificity",
                           ret = "threshold",
                           transpose = FALSE)

  # pROC::coords() may return multiple candidate thresholds;
  # use the first threshold value
  sens_cut <- as.numeric(sens_cut[1, "threshold"])
  spec_cut <- as.numeric(spec_cut[1, "threshold"])

  # handle NA threshold
  if (is.na(sens_cut)){
    warning("Sensitivity target not achievable -> ",
            "using 5th percentile of adjusted risk as fallback threshold.")
    sens_cut <- quantile(risk_scores, 0.05, na.rm = TRUE)
  }

  if (is.na(spec_cut)){
    warning("Specificity target not achievable -> ",
            "using 95th percentile of adjusted risk as fallback threshold.")
    spec_cut <- max(risk_scores)
  }

  # --- Map thresholds back to biomarker scale ---

  # Check relationship between biomarker and adjusted risk
  if (cor(biomarker_values, risk_scores,
          use = "complete.obs") > 0) {

    # Use LOESS for approximately monotone relationships
    loess_fit <- loess(risk_scores ~ biomarker_values,
                              span =loess_span)

    ord <- order(loess_fit$fitted)

    x_sorted <- loess_fit$fitted[ord]
    y_sorted <- biomarker_values[ord]

  } else {

    message(
      "Non-monotone relationship detected between biomarker values ",
      "and adjusted risk. Using isotonic regression for stable cutoff mapping."
    )

    # Use isotonic regression for non-monotone cases
    iso_fit <- isoreg(biomarker_values, risk_scores)

    x_sorted <- iso_fit$yf
    y_sorted <- iso_fit$x
  }

  # remove duplicates
  keep <- !duplicated(x_sorted)

  x_sorted <- x_sorted[keep]
  y_sorted <- y_sorted[keep]

  c_L <- approx(x = x_sorted,
                       y = y_sorted,
                       xout = sens_cut,
                       rule = 2)$y

  c_H <- approx(x = x_sorted,
                       y = y_sorted,
                       xout = spec_cut,
                       rule = 2)$y

  # --- Validate cutoff ordering ---
  if (c_L >= c_H) {
    warning(
      "Rule-out cutoff (c_L) >= rule-in cutoff (c_H). ",
      "Classifications may be unreliable."
    )
  }



  # --- Classification ---
  classification <- case_when(
    biomarker_values < c_L ~ "Negative",
    biomarker_values > c_H ~ "Positive",
    TRUE ~ "Indeterminate"
  )

  result<-list(
    biomarker = biomarker,
    c_L = as.numeric(c_L),
    c_H = as.numeric(c_H),
    class = classification,
    data = data
  )
  class(result)<-"cutoff.sensspec"
  return(result)
}
