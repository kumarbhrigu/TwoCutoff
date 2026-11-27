#' Decision Curve Analysis (DCA)
#'
#' This function evaluates the clinical utility of the confounder-adjusted risk model
#' by quantifying net benefit across a range of decision thresholds and comparing
#' against two reference strategies: treating all patients or treating none.
#'
#' \strong{Concept}
#' \itemize{
#'   \item DCA is a method to assess whether a predictive model improves clinical
#'         decision-making compared to default strategies.
#'   \item Net benefit (NB) balances true positives against false positives,
#'         weighted by the risk threshold:
#'         \deqn{NB(t) = \frac{TP(t)}{N} - \frac{FP(t)}{N} \cdot \frac{t}{1-t}}
#'         where \eqn{TP(t)} and \eqn{FP(t)} are counts at threshold \eqn{t}, and
#'         \eqn{N} is the total sample size.
#'   \item Interpretation: The model is clinically useful at thresholds where
#'         \deqn{NB(model) > \max(NB(treat\ all), NB(treat\ none))}.
#' }
#'
#' \strong{Implementation}
#' \itemize{
#'   \item Input: adjusted risk scores from \code{adjust_score()} and true disease labels.
#'   \item Thresholds: defaults to 0.01-0.60 in steps of 0.01 (\eqn{1\%} to \eqn{60\%} risk).
#'   \item Strategies compared:
#'         \itemize{
#'           \item Model: net benefit using adjusted risk predictions.
#'           \item Treat All: assume all subjects are positive.
#'           \item Treat None: assume all subjects are negative.
#'         }
#'   \item Output: a data frame of net benefit values across thresholds and a
#'         ggplot decision curve showing the three strategies.
#' }
#'
#' @param adjust_result Output list from \code{adjust_score()}, containing
#'        the augmented dataset with risk scores and outcome.
#' @param outcome Character, name of binary disease outcome column (0/1).
#' @param thresholds Finite probabilities in [0, 1), default 0.01 to 0.60 by 0.01.
#' @param risk_col Character, name of the risk score column to use
#'        (default = "adjusted_risk"). Allows generalisation beyond the
#'        default adjusted risk output.
#' @param ylim_lower Numeric, lower bound for the y-axis in the decision
#'        curve plot. If \code{NULL} (default), the bound is computed
#'        from the range of all three strategies.
#' @param cohort Evaluation cohort. The default uses held-out rows when available,
#'        or all rows otherwise. Each strategy uses the same rows with a known
#'        outcome and available probability in \code{risk_col}.
#'
#' @return A list with:
#' \itemize{
#'   \item \code{data}: Data frame of net benefit values for each strategy across thresholds.
#'   \item \code{plot}: ggplot object showing the decision curve.
#'   \item \code{counts} gives total, used, missing-risk, missing-outcome and excluded
#'         row counts. Missing reasons can overlap. \code{cohort} names the selected cohort.
#' }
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
#' # confounders (optional noise)
#' AGE <- round(rnorm(n, 73, 7))
#' SEX <- sample(c(0, 1), n, replace = TRUE)
#' BMI <- rnorm(n, 25, 4)
#' HTN <- rbinom(n, 1, 0.3)
#' DM <- rbinom(n, 1, 0.2)
#'
#' df <- data.frame(PTAU, AGE, SEX, BMI, HTN, DM, DISEASE)

#' res <- adjust_score(df,
#' biomarker = "PTAU",
#' outcome = "DISEASE",
#' confounders = c("AGE","SEX","BMI","HTN","DM"))
#'
#' dca_out <- dca_analysis(res, outcome = "DISEASE")
#' head(dca_out$data)
#' print(dca_out$plot)}
#'
#' @importFrom ggplot2 ggplot aes geom_line labs scale_color_manual
#'  theme_minimal theme element_blank element_rect coord_cartesian
#'
#' @export
dca_analysis <- function(adjust_result,
                         outcome,
                         thresholds = seq(0.01, 0.60, by = 0.01),
                         risk_col = "adjusted_risk",
                         ylim_lower = NULL,
                         cohort = c("auto", "held_out", "development", "all")) {
  cohort <- evaluation_cohort(adjust_result, match.arg(cohort))
  data <- adjust_result$data

  if (!(outcome %in% names(data))) {
    stop("Outcome variable '", outcome, "' not found in dataset.")
  }
  if (!(risk_col %in% names(data))) {
    stop("Risk score column '", risk_col, "' not found in dataset.")
  }

  if (!is.numeric(thresholds) || !is.null(dim(thresholds)) || !length(thresholds) ||
      any(!is.finite(thresholds) | thresholds < 0 | thresholds >= 1)) {
    stop("thresholds must be finite probabilities greater than or equal to 0 and strictly below 1.")
  }
  rows <- cohort_rows(adjust_result, cohort)
  risk_scores <- data[[risk_col]][rows]
  true_labels <- binary_outcome(data[[outcome]][rows], outcome)
  if (!is.numeric(risk_scores) || !is.null(dim(risk_scores)) ||
      any(!is.na(risk_scores) & (!is.finite(risk_scores) | risk_scores < 0 | risk_scores > 1))) {
    stop("Risk column '", risk_col, "' must contain probabilities in [0, 1] or missing values.")
  }
  valid <- !is.na(risk_scores) & !is.na(true_labels)
  counts <- c(total = length(valid), used = sum(valid), missing_risk = sum(is.na(risk_scores)),
              missing_outcome = sum(is.na(true_labels)), excluded = sum(!valid))
  if (!any(valid)) stop("No patients have both an available risk score and a known outcome.")
  risk_scores <- risk_scores[valid]
  true_labels <- true_labels[valid]
  prevalence <- mean(true_labels)
  odds <- thresholds / (1 - thresholds)
  nb_model <- vapply(thresholds, function(t) {
    action <- risk_scores >= t
    mean(action & true_labels == 1) - mean(action & true_labels == 0) * (t / (1 - t))
  }, numeric(1))
  results <- data.frame(Threshold = thresholds, NB_model = nb_model,
                        NB_all = prevalence - (1 - prevalence) * odds, NB_none = 0)
  bounds <- range(results[c("NB_model", "NB_all", "NB_none")])
  padding <- max(.01, .04 * diff(bounds))
  limits <- bounds + c(-padding, padding)
  if (!is.null(ylim_lower)) {
    if (!is.numeric(ylim_lower) || length(ylim_lower) != 1L ||
        !is.finite(ylim_lower) || ylim_lower >= limits[2L]) {
      stop("ylim_lower must be a finite number below the upper plot limit.")
    }
    limits[1L] <- ylim_lower
  }

  layers <- if (length(unique(thresholds)) == 1L) {
    list(ggplot2::geom_point(aes(y = NB_model, color = "Model")),
         ggplot2::geom_point(aes(y = NB_all, color = "Treat All")),
         ggplot2::geom_point(aes(y = NB_none, color = "Treat None")))
  } else {
    list(geom_line(aes(y = NB_model, color = "Model"), linewidth = 1.2),
         geom_line(aes(y = NB_all, color = "Treat All"), linetype = "dashed", linewidth = 1),
         geom_line(aes(y = NB_none, color = "Treat None"), linetype = "dotted", linewidth = 1))
  }
  p <- ggplot(results, aes(x = Threshold)) + layers +
    scale_color_manual(values = c("Model" = "#1f78b4",
                                  "Treat All" = "#33a02c",
                                  "Treat None" = "#e31a1c")) +
    labs(title = "Decision Curve Analysis",
         subtitle = "Net Benefit across Risk Thresholds",
         x = "Risk Threshold",
         y = "Net Benefit",
         color = "Strategy") +
    theme_minimal(base_size = 13) +
    theme(
      legend.position = "right",
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
    ) +
    coord_cartesian(ylim = limits)

  list(data = results, plot = p, counts = counts, cohort = cohort)
}

utils::globalVariables(c("Threshold","NB_model","NB_all","NB_none"))


