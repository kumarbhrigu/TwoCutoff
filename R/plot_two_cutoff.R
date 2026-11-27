#' Plot two-cutoff classification
#'
#' Visualizes biomarker values with rule-out and rule-in cutoffs,
#' using results from percentile-based or ROC-based cutoff functions.
#'
#' @param cutoff_result Output list from \code{derive_cutoffs_percentile()} or
#'        \code{derive_cutoffs_sensspec()}, containing:
#'        \itemize{
#'        \item \code{c_L}: lower cutoff (rule-out threshold)
#'        \item \code{c_H}: upper cutoff (rule-in threshold)
#'        \item \code{data}: dataset including biomarker and outcome
#'        }
#'
#' @param biomarker Character, name of biomarker column.
#' @param outcome Character, name of binary disease outcome column (0/1).
#' @param panel_title Optional character vector of panel titles.
#' @param negative_label Label for non-diseased group (default = "Control").
#' @param positive_label Label for diseased group  (default = "Disease").
#' @param ylab Y-axis label (default = "Plasma biomarker").
#' @param add_table Logical, whether to add confusion table below plot (default = NULL).
#' @param point_alpha Numeric, transparency for points (default = 0.55).
#' @param cohort Evaluation cohort, as in \code{evaluate_performance()}. The default
#'        selects held-out rows when available and all rows otherwise.
#'
#' @details
#' Subjects are classified as:
#' \itemize{
#'   \item Negative (rule-out): biomarker < \code{c_L}
#'   \item Positive (rule-in): biomarker > \code{c_H}
#'   \item Indeterminate: between \code{c_L} and \code{c_H}
#' }
#'
#' The plot shows jittered biomarker values by true group, with horizontal
#' dashed lines indicating the rule-out (\code{c_L}) and rule-in (\code{c_H}) thresholds.
#' Points are colored by predicted classification and jittered only horizontally.
#' The biomarker must match the stored cutoff biomarker when available. Missing
#' measurements appear in a separate table column. A missing outcome has its own
#' table row. Each cutoff and title must be scalar or supply one value per panel.
#'
#' @return Confusion tables for each panel (invisible).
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
#' plot_two_cutoff(cutoffs, biomarker = "PTAU", outcome = "DISEASE")}
#'
#' @author Bhrigu Kumar Rajbongshi, Seyed Ehsan Saffari and Nastaran Marzban
#'
#' @importFrom ggplot2 ggplot aes geom_jitter geom_hline labs theme element_text theme_minimal scale_color_manual
#' @importFrom dplyr case_when
#' @importFrom patchwork wrap_plots plot_layout
#' @importFrom gridExtra tableGrob ttheme_minimal
#' @import utils
#'
#' @export
plot_two_cutoff <- function(cutoff_result,
                            biomarker,
                            outcome,
                            panel_title = NULL,
                            negative_label = "Control",
                            positive_label = "Disease",
                            ylab = NULL,
                            add_table = NULL,
                            point_alpha = 0.55,
                            cohort = c("auto", "held_out", "development", "all")) {

  data <- cutoff_result$data
  stored <- cutoff_result[["biomarker"]]
  if (!is.null(stored) && !identical(stored, biomarker)) {
    stop("These cutoffs were derived for biomarker '", stored, "'.")
  }
  if (!(biomarker %in% names(data)) || !is.numeric(data[[biomarker]])) {
    stop("A numeric biomarker column is required.")
  }
  if (!(outcome %in% names(data))) stop("Outcome column '", outcome, "' was not found.")
  cohort <- evaluation_cohort(cutoff_result, match.arg(cohort))
  rows <- cohort_rows(cutoff_result, cohort)
  cohort_label <- switch(cohort, held_out = "Held-out", development = "Development", all = "All")
  subtitle <- sprintf("%s cohort (N = %d)", cohort_label, length(rows))
  biomarker_values <- data[[biomarker]][rows]
  true_labels <- binary_outcome(data[[outcome]][rows], outcome)
  c_L <- as.numeric(cutoff_result$c_L)
  c_H <- as.numeric(cutoff_result$c_H)

  if(is.null(ylab)){
    ylab <- biomarker
  }

  if (length(biomarker_values) != length(true_labels)) {
    stop("Biomarker and true_labels must have same length.")
  }

  # --- number of panels ---
  n_panels <- max(length(c_L), length(c_H), length(panel_title))
  if (n_panels < 1) stop("At least one pair of cutoffs must be provided.")
  sizes <- c(length(c_L), length(c_H))
  if (!is.null(panel_title)) sizes <- c(sizes, length(panel_title))
  if (!all(sizes %in% c(1L, n_panels))) stop("Each cutoff and title must be scalar or have one value per panel.")

  if (length(c_L) == 1) c_L <- rep(c_L, n_panels)
  if (length(c_H) == 1) c_H <- rep(c_H, n_panels)
  for (i in seq_len(n_panels)) check_cutoff_order(c_L[i], c_H[i], panel = i)
  if (!is.null(panel_title) && length(panel_title) == 1) {
    panel_title <- rep(panel_title, n_panels)
  }

  if (is.null(add_table)) add_table <- n_panels == 1
  if (n_panels > 1 && isTRUE(add_table)) {
    warning(
      "Confusion tables are currently supported only for single-panel plots. ",
      "Multiple panels may lead to overlapping or misaligned table layouts. ",
      "Setting add_table = FALSE."
    )
    add_table <- FALSE
  }

  plots <- vector("list", n_panels)
  tables <- vector("list", n_panels)

  for (i in seq_len(n_panels)) {

    class_i <- classify_biomarker(biomarker_values, c_L[i], c_H[i])
    saved_class <- cutoff_result[["class"]]
    if (n_panels == 1L && !is.null(saved_class)) {
      if (length(saved_class) != nrow(data)) stop("Expected one classification per data row.")
      saved_class <- as.character(saved_class[rows])
      if (!all(is.na(saved_class) | saved_class %in% c("Positive", "Negative", "Indeterminate"))) {
        stop("Unrecognized saved classification.")
      }
      class_i <- saved_class
      class_i[!is.finite(biomarker_values)] <- NA_character_
    }

    df_plot <- data.frame(
      biomarker = biomarker_values,
      group = ifelse(true_labels == 1, positive_label, negative_label),
      class_label = class_i
    )

    df_plot$group[is.na(true_labels)] <- "Missing outcome"
    title_i <- if (!is.null(panel_title)) panel_title[i] else "Two-cutoff classification"

    # --- ggplot ---
    points <- df_plot[is.finite(biomarker_values) & !is.na(class_i), , drop = FALSE]
    p <- ggplot(points, aes(x = group, y = biomarker, color = class_label)) +
      geom_jitter(width = 0.15, height = 0, alpha = point_alpha, size = 2) +
      scale_color_manual(values = c(
        Negative = "red",
        Indeterminate = "gray40",
        Positive = "blue"
      )) +
      geom_hline(yintercept = c_L[i], linetype = "dashed", color = "red", linewidth = 1) +
      geom_hline(yintercept = c_H[i], linetype = "dashed", color = "blue", linewidth = 1) +
      labs(
        x = NULL,
        y = ylab,
        title = title_i,
        subtitle = subtitle,
        color = NULL
      ) +
      theme_minimal(base_size = 12) +
      theme(
        legend.position = "bottom",
        plot.title = element_text(face = "bold", hjust = 0.5)
      )

    # --- confusion table ---
    bins <- c("Positive", "Indeterminate", "Negative")
    if (anyNA(class_i)) {
      class_i[is.na(class_i)] <- "Missing"
      bins <- c(bins, "Missing")
    }
    tbl <- table(
      `True group` = df_plot$group,
      `Predicted bin` = factor(class_i, levels = bins)
    )

    tables[[i]] <- tbl

    if (add_table) {
      m <- cbind(tbl, Total = rowSums(tbl))
      m <- rbind(m, Total = colSums(m))

      table_plot <- tableGrob(
        m,
        theme = ttheme_minimal(
          core = list(fg_params = list(cex = 0.9)),
          colhead = list(fg_params = list(fontface = "bold")),
          rowhead = list(fg_params = list(fontface = "bold"))
        )
      )

      p <- p / table_plot + patchwork::plot_layout(heights = c(4, 1.5))
    }

    plots[[i]] <- p
  }

  # --- combine panels ---
  final_plot <- wrap_plots(plots, nrow = 1)

  print(final_plot)

  invisible(tables)
}

utils::globalVariables(c("group", "biomarker","class_label"))


