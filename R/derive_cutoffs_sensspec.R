#' Derive ROC-based biomarker cutoffs using adjusted risk
#'
#' Implements a ROC-guided two-cutoff approach to classify subjects into
#' rule-out, rule-in, or indeterminate zones using confounder-adjusted risk scores.
#'
#' \strong{Method}
#' \itemize{
#'   \item Compute ROC curve with predictor = \code{adjusted_risk} and outcome = true disease status.
#'         Higher scores correspond to outcome 1. Both outcome classes are required.
#'   \item Identify thresholds:
#'         \itemize{
#'           \item For rule-out, maximize specificity among finite empirical thresholds with sensitivity at least \code{sens_target}.
#'           \item For rule-in, maximize sensitivity among finite empirical thresholds with specificity at least \code{spec_target}.
#'           Ties favor the higher achieved value of the constrained metric, then the smaller threshold.
#'           The function stops if no finite threshold reaches a requested minimum.
#'         }
#'   \item Fit LOESS on the paired development observations when the correlation is positive,
#'         otherwise fit increasing isotonic regression. Connect fitted risks at adjacent
#'         distinct biomarker values by straight lines. Each risk threshold must intersect
#'         this curve at exactly one concentration within the observed range.
#'         A \code{twocutoff_mapping_error} reports each rule's \code{status}, all
#'         \code{candidates} as closed intervals (equal endpoints denote a point),
#'         the \code{cutoffs} uniquely determined, the fitted range, curve and ROC operating points.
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
#' @param biomarker Optional name of the fitted biomarker. The default uses the
#'        column recorded by \code{adjust_score()}. For older fits without this
#'        information, supply the original column name explicitly.
#' @param outcome Character, name of binary disease outcome column (0/1).
#'        If missing, the outcome stored in \code{adjust_result} will be used.
#' @param sens_target Numeric, target sensitivity for rule-out threshold (default = 0.80).
#' @param spec_target Numeric, target specificity for rule-in threshold (default = 0.80).
#' @param loess_span Numeric, smoothing parameter for LOESS regression (default = 0.35). Smaller values give more flexibility, larger values give smoother fits.
#' @return List with rule-out cutoff (\code{c_L}), rule-in cutoff (\code{c_H}),
#'         classification vector for all rows, and augmented dataset. A saved split
#'         restricts estimation to development rows.
#'         \code{risk_operating_points} records each selected risk threshold, its target,
#'         and its achieved sensitivity and specificity on the development risk scores.
#'         \code{biomarker_operating_points} reports the corresponding rates after
#'         mapping on development patients with a measured biomarker and known outcome.
#'         \code{meets_target} checks rule-out sensitivity or rule-in specificity.
#'         Both tables include the numbers of cases and controls used on that scale.
#'         The result carries forward \code{split} and \code{included_rows}.
#'         \code{mapping_method} names the smoother and \code{mapping_curve} contains
#'         the returned-data row position, biomarker, risk and fitted risk for each
#'         finite development pair, in biomarker order.
#'         Older objects without a split use all supplied rows for estimation.
#'         Three-zone classification requires finite cutoffs with \code{c_L < c_H}.
#'         A \code{twocutoff_order_error} carries \code{c_L}, \code{c_H} and \code{reason}
#'         when the proposed pair is equal, crossed or non-finite.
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
#' table(cutoffs$class)}
#'
#' @author Bhrigu Kumar Rajbongshi, Seyed Ehsan Saffari and Nastaran Marzban
#' @references
#' Giacomucci, G., Crucitti, C., Ingannato, A., et al. (2025).
#' The two cut-offs approach for plasma p-tau217 in detecting Alzheimer's disease.
#' Alzheimer's & Dementia: Diagnosis, Assessment & Disease Monitoring, 17:e70116.
#'
#' Hazan, J., Liu, K.Y., Isaacs, J.D., Howard, R. (2025).
#' Cut-points and gray zones: The challenges of integrating Alzheimer's disease plasma biomarkers into clinical practice.
#' Alzheimer's & Dementia, 21:e70113.
#'
#' @importFrom stats loess cor isoreg
#' @importFrom pROC roc coords
#' @importFrom dplyr case_when
#'
#' @export
derive_cutoffs_sensspec <- function(adjust_result,
                                    biomarker = NULL,
                                    outcome,
                                    sens_target = 0.80,
                                    spec_target = 0.80,
                                    loess_span = 0.35) {

  if (!inherits(adjust_result, "twocutoff.adjscore"))
    stop("\n adjust_result: Not an 'twocutoff.adjscore' object.\n")


  data <- adjust_result$data

  biomarker <- cutoff_biomarker(adjust_result, biomarker)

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
  targets <- list(sens_target = sens_target, spec_target = spec_target)
  for (name in names(targets)) {
    value <- targets[[name]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < 0 || value > 1) {
      stop(name, " must be a single finite number between 0 and 1.")
    }
  }

  development <- cohort_rows(adjust_result, "development")
  biomarker_values <- data[[biomarker]][development]
  risk_scores <- data$adjusted_risk[development]
  true_labels <- binary_outcome(data[[outcome]][development], outcome)

  # --- Compute ROC curve ---
  roc_rows <- is.finite(risk_scores) & !is.na(true_labels)
  counts <- class_counts(true_labels[roc_rows])
  if (any(counts == 0L)) {
    stop(sprintf("Cannot derive ROC cutoffs with %d negative and %d positive development observations.",
                 counts[1L], counts[2L]))
  }
  roc_obj <- roc(true_labels[roc_rows], risk_scores[roc_rows], levels = c(0, 1), direction = "<", quiet = TRUE)

  points <- coords(roc_obj, "all", ret = c("threshold", "sensitivity", "specificity"),
                   transpose = FALSE)
  points <- points[is.finite(points$threshold), , drop = FALSE]
  lower <- select_roc_point(points, sens_target, "sensitivity", "specificity")
  upper <- select_roc_point(points, spec_target, "specificity", "sensitivity")
  operating_points <- rbind(rule_out = lower, rule_in = upper)
  operating_points$target <- c(sens_target, spec_target)
  operating_points$n_positive <- unname(counts["positive"])
  operating_points$n_negative <- unname(counts["negative"])
  mapping <- fit_risk_curve(biomarker_values, risk_scores, development, loess_span)
  cutoffs <- map_roc_cutoffs(mapping, operating_points)
  c_L <- cutoffs[["rule_out"]]
  c_H <- cutoffs[["rule_in"]]

  check_cutoff_order(c_L, c_H, risk_operating_points = operating_points,
                     mapping_method = mapping$method, mapping_curve = mapping$curve)



  # --- Classification ---
  classification <- classify_biomarker(data[[biomarker]], c_L, c_H)
  zones <- classification[development]
  valid <- !is.na(zones) & !is.na(true_labels)
  cases <- zones[valid & true_labels == 1]
  controls <- zones[valid & true_labels == 0]
  biomarker_points <- data.frame(
    row.names = c("rule_out", "rule_in"), cutoff = c(c_L, c_H),
    target = c(sens_target, spec_target), n_positive = length(cases), n_negative = length(controls),
    sensitivity = if (length(cases)) c(mean(cases != "Negative"), mean(cases == "Positive")) else NA_real_,
    specificity = if (length(controls)) c(mean(controls == "Negative"), mean(controls != "Positive")) else NA_real_
  )
  biomarker_points$meets_target <- c(biomarker_points$sensitivity[1], biomarker_points$specificity[2]) >=
    biomarker_points$target

  result<-list(
    biomarker = biomarker,
    c_L = as.numeric(c_L),
    c_H = as.numeric(c_H),
    class = classification,
    data = data,
    split = adjust_result[["split"]],
    included_rows = adjust_result[["included_rows"]],
    risk_operating_points = operating_points,
    mapping_method = mapping$method,
    mapping_curve = mapping$curve,
    biomarker_operating_points = biomarker_points
  )
  class(result)<-"cutoff.sensspec"
  return(result)
}
