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
#' @param thresholds Numeric vector of risk thresholds (default = 0.01 to 0.60 by 0.01).
#' @param risk_col Character, name of the risk score column to use
#'        (default = "adjusted_risk"). Allows generalisation beyond the
#'        default adjusted risk output.
#' @param ylim_lower Numeric, lower bound for the y-axis in the decision
#'        curve plot. If \code{NULL} (default), the bound is computed
#'        dynamically as \code{min(NB_model, -0.05, na.rm = TRUE) - 0.01}.
#'
#' @return A list with:
#' \itemize{
#'   \item \code{data}: Data frame of net benefit values for each strategy across thresholds.
#'   \item \code{plot}: ggplot object showing the decision curve.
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
                         ylim_lower = NULL) {
  #require(ggplot2)
  data <- adjust_result$data

  if (!(outcome %in% names(data))) {
    stop("Outcome variable '", outcome, "' not found in dataset.")
  }
  if (!("adjusted_risk" %in% names(data))) {
    stop("adjust_score() output must contain 'adjusted_risk'.")
  }

  if (!(risk_col %in% names(data))) {
    stop("Risk score column '", risk_col, "' not found in dataset.")
  }

  risk_scores <- data[[risk_col]]
  true_labels <- as.numeric(data[[outcome]])
  N <- length(true_labels)

  results <- data.frame(
    Threshold = thresholds,
    NB_model = NA,
    NB_all = NA,
    NB_none = 0
  )

  for (i in seq_along(thresholds)) {
    t <- thresholds[i]

    # Predictions at threshold t
    pred <- ifelse(risk_scores >= t, 1, 0)

    TP <- sum(pred == 1 & true_labels == 1)
    FP <- sum(pred == 1 & true_labels == 0)

    # Net benefit for model
    results$NB_model[i] <- (TP / N) - (FP / N) * (t / (1 - t))

    # Net benefit for treat-all
    TP_all <- sum(true_labels == 1)
    FP_all <- sum(true_labels == 0)
    results$NB_all[i] <- (TP_all / N) - (FP_all / N) * (t / (1 - t))

    # Net benefit for treat-none = 0 (already set)
  }

  lower_bound <- if (is.null(ylim_lower)) {
    min(results$NB_model, -0.05, na.rm = TRUE) - 0.01
  } else {
    ylim_lower
  }

  p <- ggplot(results, aes(x = Threshold)) +
    geom_line(aes(y = NB_model, color = "Model"), linewidth = 1.2) +
    geom_line(aes(y = NB_all, color = "Treat All"), linetype = "dashed", linewidth = 1) +
    geom_line(aes(y = NB_none, color = "Treat None"), linetype = "dotted", linewidth = 1) +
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
    coord_cartesian(
      ylim = c(lower_bound,
               max(results$NB_all, na.rm = TRUE) + 0.05)
    )

  return(list(data = results, plot = p))
}

utils::globalVariables(c("Threshold","NB_model","NB_all","NB_none"))


