#' Print Method for twocutoff.adjscore Objects
#'
#' The \code{print.twocutoff.adjscore} function provides a concise summary of the output
#' from the \code{adjust_score} function. It displays mixture parameters, score
#' summaries, and observed outcome counts.
#'
#' @param x An object of class \code{twocutoff.adjscore}, returned by the \code{adjust_score} function.
#' @param ... Additional arguments (not used).
#'
#' @return The object is returned invisibly after printing a summary.
#' @rdname print.twocutoff.adjscore
#' @method print twocutoff.adjscore
#' @export
print.twocutoff.adjscore <- function(x, ...) {
  if (!inherits(x, "twocutoff.adjscore"))
    stop("\n Not an 'twocutoff.adjscore' object.\n")

  cat("Finite Mixture Model for Biomarker\n")
  cat("Number of components:", length(x$mu), "\n\n")

  if (!is.null(x[["variance"]])) cat("Mixture variance:", x[["variance"]], "\n")
  cat("Component means:", round(x$mu, 3), "\n")
  cat("Component SDs:", round(x$sigma, 3), "\n")
  cat("Mixing proportions:", round(x$lambda, 3), "\n\n")

  cat("Posterior probabilities (p_disease):\n")
  cat("Range:", round(range(x$data$p_disease, na.rm = TRUE), 3), "\n")
  cat("Mean:", round(mean(x$data$p_disease, na.rm = TRUE), 3), "\n\n")

  if (is.null(x[["xgb_model"]])) {
    cat("Scores from the biomarker mixture posterior:\n")
  } else {
    cat("Supervised outcome predictions:\n")
  }
  cat("Range:", round(range(x$data$adjusted_risk, na.rm = TRUE), 3), "\n")
  cat("Mean:", round(mean(x$data$adjusted_risk, na.rm = TRUE), 3), "\n\n")

  cat("Outcome distribution:\n")
  print(table(x$data[[x$outcome]], useNA = "ifany"))

  invisible(x)
}



#' Print method for derive_cutoffs_percentile objects
#'
#' Provides a concise summary of percentile-based cutoff results.
#'
#' @param x An object returned by \code{derive_cutoffs_percentile()}.
#' @param ... Additional arguments (ignored)
#' @return Returns print output for the mentioned object
#' @rdname print.cutoff.percentile
#' @method print cutoff.percentile
#' @export
print.cutoff.percentile <- function(x, ...) {

  if (!inherits(x, "cutoff.percentile"))
    stop("\n Not a 'cutoff.percentile' object.\n")

  cat("Percentile-based Cutoff Results\n")
  cat("--------------------------------\n")
  cat("Rule-out cutoff (c_L):", round(x$c_L, 3), "\n")
  cat("Rule-in cutoff (c_H):", round(x$c_H, 3), "\n\n")

  cat("Classification counts (all eligible rows):\n")
  print(table(x$class, useNA = "ifany"))

  cat("\nSummary of biomarker values:\n")
  biomarker_name <- x$biomarker
  biomarker_values <- x$data[[biomarker_name]]
  cat("Biomarker:", biomarker_name, "\n")
  cat("Range:", round(range(biomarker_values, na.rm = TRUE), 3), "\n")
  cat("Mean:", round(mean(biomarker_values, na.rm = TRUE), 3), "\n")

  invisible(x)
}



#' Print method for derive_cutoffs_sensspec objects
#'
#' Provides a concise summary of ROC-based cutoff results.
#'
#' @param x An object returned by \code{derive_cutoffs_sensspec()}.
#' @param ... Additional arguments (ignored).
#' @return Returns print output for the mentioned object
#' @rdname print.cutoff.sensspec
#' @method print cutoff.sensspec
#' @export
print.cutoff.sensspec <- function(x, ...) {

  if (!inherits(x, "cutoff.sensspec"))
    stop("\n Not a 'cutoff.sensspec' object.\n")

  cat("ROC-based Cutoff Results\n")
  cat("-------------------------\n")
  cat("Rule-out cutoff (c_L):", round(x$c_L, 3), "\n")
  cat("Rule-in cutoff (c_H):", round(x$c_H, 3), "\n\n")

  if (!is.null(x[["biomarker_operating_points"]])) {
    cat("Development performance at the mapped biomarker cutoffs:\n")
    print(x$biomarker_operating_points)
  }
  cat("Classification counts (all eligible rows):\n")
  print(table(x$class, useNA = "ifany"))

  cat("\nSummary of biomarker values:\n")
  biomarker_name <- x$biomarker
  biomarker_values <- x$data[[biomarker_name]]
  cat("Biomarker:", biomarker_name, "\n")
  cat("Range:", round(range(biomarker_values, na.rm = TRUE), 3), "\n")
  cat("Mean:", round(mean(biomarker_values, na.rm = TRUE), 3), "\n")

  invisible(x)
}

