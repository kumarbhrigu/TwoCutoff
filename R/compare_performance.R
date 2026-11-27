#' Compare cutoff methods
#'
#' Compares rule-out and rule-in cutoffs, classification results,
#' and performance metrics across multiple cutoff methods.
#'
#' @param percentile_result Output list from \code{derive_cutoffs_percentile()}.
#' @param sensspec_result Output list from \code{derive_cutoffs_sensspec()}.
#' @param outcome Character, name of binary disease outcome column (0/1).
#' @param cohort Evaluation cohort. The default uses held-out rows when a split is available
#'   and all rows otherwise. Select development, held_out or all to request a specific subset.
#' @param id_col Optional unique patient ID column in both result datasets. With an ID,
#'   the selected cohorts may be in different orders. Biomarker and outcome must agree
#'   for every matched ID. Without an ID, the original input rows of the evaluation
#'   cohort must match in order, including their recorded positions when available.
#'
#' @return Data frame summarizing cutoffs and performance metrics for each method.
#'   The columns \code{Cohort} and \code{N} identify the evaluation cohort and its row count.
#'
#' @examples
#' \donttest{data(alzheimer_data)
#' res <- adjust_score(
#'  alzheimer_data,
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
                                outcome,
                                cohort = c("auto", "held_out", "development", "all"),
                                id_col = NULL) {

  if (!inherits(percentile_result, "cutoff.percentile"))
    stop("\n percentile_result: Not a 'cutoff.percentile' object.\n")

  if (!inherits(sensspec_result, "cutoff.sensspec"))
    stop("\n sensspec_result: Not a 'cutoff.sensspec' object.\n")

  # Evaluate performance for each method
  cohort <- match.arg(cohort)
  perf_p <- evaluate_performance(percentile_result, outcome, cohort)
  perf_r <- evaluate_performance(sensspec_result, outcome, cohort)

  if (!identical(perf_p$Cohort, perf_r$Cohort)) stop("The methods selected different evaluation cohorts.")
  marker <- percentile_result[["biomarker"]]
  if (length(marker) != 1L || !identical(marker, sensspec_result[["biomarker"]])) {
    stop("Both methods must identify the same biomarker.")
  }
  left_rows <- cohort_rows(percentile_result, perf_p$Cohort)
  right_rows <- cohort_rows(sensspec_result, perf_r$Cohort)
  left <- as.data.frame(percentile_result$data)[left_rows, , drop = FALSE]
  right <- as.data.frame(sensspec_result$data)[right_rows, , drop = FALSE]
  if (!(marker %in% names(left)) || !(marker %in% names(right))) stop("Missing stored biomarker column.")
  if (is.null(id_col)) {
    output_cols <- c("p_disease", "adjusted_risk")
    a <- left[!names(left) %in% output_cols]
    b <- right[!names(right) %in% output_cols]
    li <- percentile_result[["included_rows"]]
    ri <- sensspec_result[["included_rows"]]
    if (!identical(a, b) ||
        (!is.null(li) && !is.null(ri) && !identical(li[left_rows], ri[right_rows]))) {
      stop("Input rows must match in order without an ID. Supply id_col to match patients by ID.")
    }
  } else {
    if (!is.character(id_col) || length(id_col) != 1L ||
        !(id_col %in% names(left)) || !(id_col %in% names(right))) {
      stop("id_col must name an ID column present in both datasets.")
    }
    ids <- function(x) {
      v <- x[[id_col]]
      if (!is.atomic(v) || !is.null(dim(v)) || anyNA(v) || anyDuplicated(v) ||
          any(!nzchar(trimws(as.character(v))))) stop("Each evaluation row needs a unique nonmissing ID.")
      v
    }
    a <- ids(left)
    b <- ids(right)
    ix <- match(a, b)
    if (length(a) != length(b) || anyNA(ix)) stop("The evaluation cohorts contain different patient IDs.")
    if (!identical(as.numeric(left[[marker]]), as.numeric(right[[marker]][ix])) ||
        !identical(binary_outcome(left[[outcome]], outcome), binary_outcome(right[[outcome]][ix], outcome))) {
      stop("Biomarker and outcome must agree for every matched patient ID.")
    }
  }
  cutoffs <- data.frame(
    Method = c("Percentile-based", "ROC-based"),
    c_L = c(percentile_result$c_L, sensspec_result$c_L),
    c_H = c(percentile_result$c_H, sensspec_result$c_H)
  )
  cbind(cutoffs, rbind(perf_p, perf_r))
}
