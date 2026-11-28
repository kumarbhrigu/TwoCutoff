#' Adjust biomarker score with confounder-adjusted risk model
#'
#' Function for biomarker score with confounder-adjusted risk model
#'
#' This function implements a two-stage modeling pipeline:
#'
#' \strong{Stage 1: Finite Mixture Model (FMM)}
#' \itemize{
#'   \item Fits a 2-component Gaussian mixture model to the biomarker distribution
#'         using the Expectation-Maximization (EM) algorithm
#'         (up to \code{maxit} iterations, tolerance \code{epsilon}).
#'   \item Estimates component means (\eqn{\mu_1, \mu_2}), standard deviations
#'         (\eqn{\sigma_1, \sigma_2}), and mixing proportions (\eqn{\pi}).
#'   \item Computes \code{p_disease}, the posterior probability that a subject
#'         belongs to the higher-mean component given the biomarker value:
#'         \deqn{\hat{p}(x) = \frac{\pi_H f_H(x)}{\pi_H f_H(x) + \pi_L f_L(x)}}
#'         where \eqn{\pi_H, \pi_L} and \eqn{f_H, f_L} are the fitted mixture
#'         weights and Gaussian densities of the higher- and lower-mean components.
#' }
#'
#' \strong{Stage 2: Confounder-Adjusted Risk Model (xgboost)}
#' \itemize{
#'   \item Trains a binary logistic xgboost model using predictors:
#'         \code{p_disease} (from FMM) plus specified confounders.
#'   \item Model complexity (number of boosting iterations) is selected via
#'         cross-validation with early stopping.
#'   \item Produces an \code{adjusted_risk} score in [0,1] for each subject,
#'         representing the confounder-adjusted probability of disease.
#' }
#'
#' @param data_set Data frame containing biomarker, outcome, and confounders.
#' @param biomarker Character, name of biomarker column.
#' @param outcome Character, name of the binary outcome column. Numeric, character,
#'   and factor values labelled 0 and 1 identify the same two groups.
#' @param confounders Character vector of confounder column names (default = NULL).
#'   An empty vector selects the same biomarker-only model as \code{NULL}.
#'   Observed training levels determine the encoding. Ordered factors use their
#'   declared order. Nominal factors and character columns use indicators, with
#'   one indicator for a binary factor. Unseen validation levels raise an error.
#' @param k Integer, number of mixture components (default = 2).
#' @param maxit Integer, maximum EM iterations per attempt (default = 10000).
#'   EM stops earlier when the log-likelihood change reaches \code{epsilon}.
#' @param epsilon Numeric, absolute log-likelihood convergence tolerance for EM (default = 1e-6).
#' @param CompCase Logical. If TRUE, a biomarker-only fit requires an observed
#'   biomarker. An xgboost fit also requires the outcome and all selected
#'   confounders. Rows missing any of these values are excluded before fitting.
#'   If FALSE (default), missing biomarker values and missing xgboost training
#'   labels raise an error. Missing confounder values are passed to xgboost.
#' @param xgb_params Optional list of hyperparameters passed to \code{xgboost::xgb.train}.
#' Can override default settings such as \code{max_depth = 3}, \code{eta = 0.05},
#'   \code{subsample = 0.8}, and \code{colsample_bytree = 0.8}.
#'   The supported probability objectives are \code{binary:logistic} and \code{reg:logistic}.
#' @param validate Logical, whether to perform a train/test split.
#' If TRUE, eligible rows are split by outcome class before fitting the mixture, encoding covariates
#' or training xgboost. Both cutoff methods estimate thresholds on development rows.
#' The frozen scoring model and cutoffs apply to all eligible rows.
#' Validation is performed when an xgboost model is fitted.
#' @param test_size Numeric, proportion of data used for the test set.
#'   Only used when \code{validate = TRUE}. Must be between 0 and 1.
#' @param seed Integer seed for EM initialization, the optional train/test split,
#'   cross-validation and final boosting. Each stage resets its random state.
#'   For reproducible results, use the same software versions and RNG settings.
#'   The caller's R random state is restored on return or error.
#' @param fit_xgboost Logical. Defaults to TRUE when covariates are selected.
#'   Set TRUE with an empty covariate selection to train a supervised comparison
#'   model using only the biomarker posterior. For a paired comparison, supply
#'   identical eligible rows in the same order, seed, split and training settings.
#' @param variance Variance structure of the Gaussian mixture. \code{"shared"}
#'   (default) estimates one common variance for both components. \code{"free"}
#'   estimates a separate variance for each component, as in earlier fits.
#'
#' @return A list containing:
#' \itemize{
#'   \item Mixture parameters (\code{mu}, \code{sigma}, \code{lambda}).
#'         \code{variance} records the fitted variance structure. \code{sigma}
#'         gives the standard deviation of each component in the same order as \code{mu}.
#'   \item \code{biomarker} names the fitted biomarker used for deriving cutoffs.
#'   \item \code{seed} is the fit seed. \code{em} records convergence, iterations
#'         in the final EM attempt, the last change in log-likelihood, tolerance,
#'         iteration limit, whether that limit was reached and the restart count.
#'   \item Fitted xgboost model object.
#'   \item Training AUC (\code{train_auc}).
#'   \item AUC treats higher risk as evidence for outcome 1. A single-class holdout
#'         yields \code{NA} for test AUC and a warning with its class counts.
#'   \item For supervised fits, \code{class_counts} reports negative and positive
#'         counts in development, the holdout and each of five stratified CV folds.
#'         Development requires at least five observations of each class.
#'   \item Number of boosting rounds selected by cross-validation (\code{best_nrounds}),
#'         or \code{NULL} when no xgboost model is fitted.
#'   \item Mean validation-fold AUC for xgboost tuning at the selected round (\code{cv_auc}).
#'         Cross-validation uses features fitted once on the development cohort.
#'         If cross-validation did not record a finite AUC, this is \code{NA}.
#'   \item Test/validation AUC on held-out data (\code{test_auc}, only if \code{validate = TRUE}).
#'   \item Augmented dataset with columns:
#'         \code{p_disease} (posterior probability from FMM) and
#'         \code{adjusted_risk} (confounder-adjusted risk score).
#'   \item \code{split$development} and \code{split$held_out} are positions in the
#'         returned data. For example, \code{included_rows[split$held_out]} identifies
#'         held-out rows in the original input. Fits without a holdout have an empty
#'         \code{split$held_out}.
#'   \item \code{included_rows} gives the original row positions in the returned
#'         dataset's order. \code{excluded_by_column} lists excluded input row
#'         positions by the column with a missing value. A row can appear under
#'         multiple columns.
#'   \item \code{covariate_encoding} records each categorical predictor's observed
#'         training levels and whether it used their declared order.
#' }
#'
#' @details
#' Interpreting \code{p_disease} as disease-related assumes that the higher-mean
#' component corresponds to disease. Component order in the fit is arbitrary.
#' Equal fitted means prevent identification of a higher-mean component and raise an error.
#' A \code{twocutoff_direction_warning} is issued when higher biomarker values are
#' associated with outcome 0 among development rows with a known outcome (upper 95\% DeLong limit of the AUC below 0.5).
#' EM must reach its log-likelihood tolerance before scores are calculated. A
#' decrease larger than floating-point roundoff also fails. Convergence on the
#' final permitted iteration is valid. If the returned likelihood history fails
#' this check, a \code{twocutoff_em_error}
#' reports the iteration count and last change, with diagnostics in \code{em}.
#' Input columns for the biomarker, outcome, and each confounder must be distinct
#' and identifiable by name. The output names \code{p_disease} and \code{adjusted_risk}
#' are reserved and must be absent from the input dataset.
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
#'
#' res <- adjust_score(
#' df,
#' biomarker = "PTAU", outcome = "DISEASE",
#' confounders = c("AGE","SEX","BMI","HTN","DM"), validate = TRUE)
#' head(res$data[,c("PTAU","p_disease","adjusted_risk")])}
#'
#' @importFrom stats dnorm predict
#' @importFrom utils modifyList
#' @importFrom mixtools normalmixEM
#' @importFrom xgboost xgb.DMatrix xgb.train xgb.cv
#' @importFrom caret createDataPartition
#' @importFrom pROC auc
#'
#' @export
adjust_score <- function(data_set,
                         biomarker,
                         outcome,
                         confounders = NULL,
                         k = 2,
                         maxit = 10000,
                         epsilon = 1e-6,
                         CompCase = FALSE,
                         xgb_params = NULL,
                         validate = FALSE,
                         test_size = 0.2,
                         seed = 123,
                         fit_xgboost = length(confounders) > 0L,
                         variance = c("shared", "free")) {

  # --- Check required variables ---
  variance <- match.arg(variance)
  if (!(biomarker %in% names(data_set))) {
    stop("Biomarker variable '", biomarker, "' not found in dataset.")
  }

  if (!(outcome %in% names(data_set))) {
    stop("Outcome variable '", outcome, "' not found in dataset.")
  }

  if (!length(confounders)) confounders <- NULL
  if (!is.logical(fit_xgboost) || length(fit_xgboost) != 1L || is.na(fit_xgboost)) {
    stop("fit_xgboost must be TRUE or FALSE.")
  }
  if (!fit_xgboost && length(confounders)) stop("Selected covariates require fit_xgboost = TRUE.")
  missing_vars <- setdiff(confounders, names(data_set))
  if (length(missing_vars) > 0) {
    stop("Missing confounders: ", paste(missing_vars, collapse = ", "))
  }
  roles <- c(biomarker, outcome, confounders)
  repeated <- unique(roles[duplicated(roles)])
  if (length(repeated)) {
    stop("Each input variable must be specified once with one role: ", paste(repeated, collapse = ", "))
  }
  ambiguous <- intersect(roles, names(data_set)[duplicated(names(data_set))])
  if (length(ambiguous)) {
    stop("Multiple input columns have the same requested name: ", paste(ambiguous, collapse = ", "))
  }
  reserved <- intersect(c("p_disease", "adjusted_risk"), names(data_set))
  if (length(reserved)) {
    stop("Input already contains reserved output column(s): ", paste(reserved, collapse = ", "))
  }

  # --- Validate variables ---
  labels <- binary_outcome(data_set[[outcome]], outcome)

  if (k != 2) {
    stop("Currently only k = 2 components are supported.")
  }
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed != trunc(seed) || abs(seed) > .Machine$integer.max) {
    stop("seed must be a single integer representable in R.")
  }
  if (!is.numeric(maxit) || length(maxit) != 1L || !is.finite(maxit) ||
      maxit < 1 || maxit != trunc(maxit)) {
    stop("maxit must be a positive integer.")
  }
  if (!is.numeric(epsilon) || length(epsilon) != 1L || !is.finite(epsilon) || epsilon <= 0) {
    stop("epsilon must be a positive finite number.")
  }

  # --- Handle missing values ---
  required_columns <- biomarker
  if (fit_xgboost) {
    required_columns <- c(biomarker, outcome)
    if (CompCase) required_columns <- c(required_columns, confounders)
  }
  excluded_by_column <- list()
  for (column in unique(required_columns)) {
    rows <- which(!stats::complete.cases(data_set[[column]]))
    if (length(rows)) excluded_by_column[[column]] <- rows
  }
  excluded_rows <- unique(unlist(excluded_by_column, use.names = FALSE))
  if (!CompCase && length(excluded_rows)) {
    stop("Missing values in required column(s): ",
         paste(names(excluded_by_column), collapse = ", "), ". Use CompCase = TRUE.")
  }
  included_rows <- setdiff(seq_len(nrow(data_set)), excluded_rows)
  if (!length(included_rows)) {
    stop("No complete rows for the analysis columns: ", paste(required_columns, collapse = ", "))
  }
  if (length(excluded_rows)) {
    data_set <- data_set[included_rows, , drop = FALSE]
    message("Complete case analysis excluded ", length(excluded_rows),
            " row(s) with missing values in ", paste(names(excluded_by_column), collapse = ", "), ".")
  }

  biomarker_values <- data_set[[biomarker]]
  y <- labels[included_rows]
  idx <- seq_len(nrow(data_set))
  held <- integer()
  if (validate && fit_xgboost) {
    if (!is.numeric(test_size) || length(test_size) != 1L || !is.finite(test_size) ||
        test_size <= 0 || test_size >= 1) {
      stop("test_size must be between 0 and 1")
    }
    idx <- withr::with_seed(seed, as.integer(createDataPartition(
      factor(y, levels = 0:1), p = 1 - test_size, list = FALSE)))
    held <- setdiff(seq_len(nrow(data_set)), idx)
    if (!length(idx) || !length(held)) stop("Validation requires both development and held-out rows.")
  }
  counts <- NULL
  if (fit_xgboost) {
    if (!is.null(xgb_params$objective) &&
        !identical(xgb_params$objective, "binary:logistic") &&
        !identical(xgb_params$objective, "reg:logistic")) {
      stop("The xgboost objective must return binary probabilities: use 'binary:logistic' or 'reg:logistic'.")
    }
    counts <- list(development = class_counts(y[idx]), held_out = class_counts(y[held]))
    if (any(counts$development < 5L)) {
      stop(sprintf("5-fold cross-validation requires at least 5 of each class in development (%d negative, %d positive).",
                   counts$development[1L], counts$development[2L]))
    }
  }

  check_marker_direction(biomarker_values[idx], y[idx], biomarker)

  # --- Fit mixture model ---
  # mixtools changes the warning option internally and prints failure even if
  # the last allowed iteration meets tolerance. Use its likelihood trace instead.
  previous_warn <- getOption("warn")
  on.exit(options(warn = previous_warn), add = TRUE)
  invisible(utils::capture.output(
    fit <- withr::with_seed(seed, normalmixEM(x = biomarker_values[idx], k = k, maxit = maxit,
                                             epsilon = epsilon, arbvar = variance == "free"))
  ))
  em <- check_em_convergence(fit, maxit, epsilon)

  mu <- fit$mu
  sigma <- fit$sigma
  lambda <- fit$lambda

  data_set$p_disease <- p_disease_internal(biomarker_values, mu, sigma, lambda)
  covariate_encoding <- list()

  # --- xgboost model ---
  if (fit_xgboost) {

    encoded <- encode_predictors(data_set, confounders, idx)
    X <- encoded$matrix
    covariate_encoding <- encoded$encoding
    y_train <- y[idx]
    dtrain <- xgb.DMatrix(X[idx, , drop = FALSE], label = y_train)

    if (validate) {
      y_test <- y[held]
      dtest <- xgb.DMatrix(X[held, , drop = FALSE], label = y_test)
    }

    # --- Parameters ---
    default_params <- list(
      objective = "binary:logistic",
      eval_metric = "auc",
      max_depth = 3,
      eta = 0.05,
      subsample = 0.8,
      colsample_bytree = 0.8
    )

    params <- if (!is.null(xgb_params)) {
      modifyList(default_params, xgb_params)
    } else default_params

    # --- Cross-validation ---
    boost_seeds <- withr::with_seed(seed, sample.int(.Machine$integer.max, 2L))
    folds <- withr::with_seed(boost_seeds[1L], caret::createFolds(factor(y_train, levels = 0:1), k = 5L))
    counts$cv_folds <- t(vapply(folds, function(rows) class_counts(y_train[rows]), integer(2L)))
    if (any(counts$cv_folds == 0L)) stop("Each cross-validation fold must contain both outcome classes.")
    cv <- withr::with_seed(boost_seeds[1L], xgb.cv(
      params = params,
      data = dtrain,
      nrounds = 500,
      folds = folds,
      early_stopping_rounds = 10,
      verbose = 0
    ))

    selected <- cv_selection(cv)
    best_nrounds <- selected$rounds

    # --- Final model ---
    xgb_model <- withr::with_seed(boost_seeds[2L], xgb.train(
      params = params,
      data = dtrain,
      nrounds = best_nrounds,
      verbose = 0
    ))

    # --- AUC calculations ---
    cv_auc <- selected$auc

    if (validate) {
      pred_train <- predict(xgb_model, dtrain)
      train_auc <- risk_auc(y_train, pred_train, "development")

      pred_test <- predict(xgb_model, dtest)
      test_auc <- risk_auc(y_test, pred_test, "held-out cohort")

    } else {
      pred_train <- predict(xgb_model, dtrain)
      train_auc <- risk_auc(y, pred_train, "development")
      test_auc <- NULL
    }

    # --- Predict full data ---
    dfull <- xgb.DMatrix(X)
    data_set$adjusted_risk <- predict(xgb_model, dfull)

  } else {
    if (validate) {
      message(
        "validate = TRUE ignored because no confounders were provided; ",
        "no xgboost model was fitted."
      )
    }
    message("No confounders provided. adjusted_risk set equal to p_disease (no xgboost model fitted).")
    xgb_model <- NULL
    best_nrounds <- NULL
    data_set$adjusted_risk <- data_set$p_disease
    train_auc <- NULL
    cv_auc <- NULL
    test_auc <- NULL
  }

  # --- Output ---
  result <- list(
    mu = mu,
    sigma = sigma,
    lambda = lambda,
    xgb_model = xgb_model,
    outcome = outcome,
    train_auc = train_auc,
    cv_auc = cv_auc,
    #test_auc = test_auc,
    data = data_set
  )

  if (isTRUE(validate)) {
    result$test_auc <- test_auc
  }
  result["best_nrounds"] <- list(best_nrounds)
  result$included_rows <- included_rows
  result$excluded_by_column <- excluded_by_column
  result$covariate_encoding <- covariate_encoding
  result$seed <- seed
  result$em <- em
  result$split <- list(development = idx, held_out = held)
  result$class_counts <- counts
  result$biomarker <- unname(biomarker)
  result$variance <- variance

  class(result) <- "twocutoff.adjscore"
  return(result)
}
