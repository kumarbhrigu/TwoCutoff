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
#'   \item High-risk group: subjects with adjusted risk at or above \code{high_thresh}
#'         (default 0.70), representing individuals likely to have disease.
#'         The rule-in cutoff (\code{c_H}) is defined as the 20th percentile
#'         of biomarker values within this group.
#'   \item Each group requires six development observations with finite risk and biomarker.
#'         Groups with five or fewer use the 5th or 95th percentile, respectively, of
#'         all finite development biomarker values. All four probability arguments must
#'         lie in [0, 1], with \code{low_thresh <= high_thresh}.
#'   \item Final classification: biomarker < \code{c_L} "Negative";
#'         biomarker > \code{c_H} "Positive"; otherwise "Indeterminate".
#' }
#'
#' @param adjust_result Output list from \code{adjust_score()}, containing
#'        the dataset with biomarker, adjusted_risk, and outcome.
#' @param biomarker Optional name of the fitted biomarker. The default uses the
#'        column recorded by \code{adjust_score()}. For older fits without this
#'        information, supply the original column name explicitly.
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
#'         classification vector for all rows, and augmented dataset. A saved split
#'         restricts estimation, including fallback rules, to development rows.
#'         The result carries forward \code{split} and \code{included_rows}.
#'         \code{group_counts} and \code{fallback_used} record the usable counts and
#'         fallback decisions by group. \code{fallback_pool_n} gives the number of
#'         finite development biomarker values available for fallback.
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
                                      biomarker = NULL,
                                      low_thresh = 0.05,
                                      high_thresh = 0.70,
                                      low_pct = 0.80,   # NEW: user-facing argument
                                      high_pct = 0.20) { # NEW: user-facing argument
  if (!inherits(adjust_result, "twocutoff.adjscore"))
    stop("\n adjust_result: Not an 'twocutoff.adjscore' object.\n")

  data <- adjust_result$data

  biomarker <- cutoff_biomarker(adjust_result, biomarker)
  if (!("adjusted_risk" %in% names(data))) {
    stop("adjust_score() output must contain 'adjusted_risk'.")
  }

  params <- list(low_thresh = low_thresh, high_thresh = high_thresh,
                 low_pct = low_pct, high_pct = high_pct)
  for (name in names(params)) {
    value <- params[[name]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < 0 || value > 1) {
      stop(name, " must be a single finite number between 0 and 1.")
    }
  }
  if (low_thresh > high_thresh) stop("low_thresh must be less than or equal to high_thresh.")
  development <- cohort_rows(adjust_result, "development")
  biomarker_values <- data[[biomarker]][development]
  risk_scores <- data$adjusted_risk[development]

  fallback_pool <- biomarker_values[is.finite(biomarker_values)]
  if (!length(fallback_pool)) stop("At least one finite development biomarker value is required.")
  usable <- is.finite(biomarker_values) & is.finite(risk_scores)
  groups <- list(low = biomarker_values[usable & risk_scores < low_thresh],
                 high = biomarker_values[usable & risk_scores >= high_thresh])
  group_counts <- lengths(groups)
  fallback_used <- group_counts < 6L
  cutoff <- function(group, group_pct, fallback_pct) {
    if (fallback_used[[group]]) {
      message("The ", group, "-risk group has ", group_counts[[group]],
              " usable patients. Using the development biomarker percentile at ", fallback_pct, ".")
      return(quantile(fallback_pool, fallback_pct, names = FALSE))
    }
    quantile(groups[[group]], group_pct, names = FALSE)
  }
  c_L <- cutoff("low", low_pct, .05)
  c_H <- cutoff("high", high_pct, .95)
  check_cutoff_order(c_L, c_H, group_counts = group_counts, fallback_used = fallback_used,
                     fallback_pool_n = length(fallback_pool))

  # Classification based on cutoffs
  classification <- classify_biomarker(data[[biomarker]], c_L, c_H)

  result <- list(
    biomarker = biomarker,
    group_counts = group_counts,
    fallback_used = fallback_used,
    fallback_pool_n = length(fallback_pool),
    c_L = as.numeric(c_L),
    c_H = as.numeric(c_H),
    class = classification,
    data = data,
    split = adjust_result[["split"]],
    included_rows = adjust_result[["included_rows"]]
  )
  class(result) <- "cutoff.percentile"
  return(result)
}
