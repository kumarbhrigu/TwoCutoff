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
#'   \item Computes the posterior probability of disease for each subject:
#'         \deqn{\hat{p}(x) = \frac{\hat{\pi} \cdot N(x|\hat{\mu}_2,\hat{\sigma}_2)}{\hat{\pi} \cdot N(x|\hat{\mu}_2,\hat{\sigma}_2) + (1-\hat{\pi}) \cdot N(x|\hat{\mu}_1,\hat{\sigma}_1)}}
#'         where \eqn{N(x|\mu,\sigma)} is the Gaussian density.
#'   \item The resulting \code{p_disease} represents the latent probability of disease
#'         given the biomarker value.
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
#' @param outcome Character, name of binary outcome column (0/1).
#' @param confounders Character vector of confounder column names (default = NULL).
#' @param k Integer, number of mixture components (default = 2).
#' @param maxit Integer, maximum EM iterations.
#' @param epsilon Numeric, convergence tolerance for EM.
#' @param CompCase Logical, whether to perform complete case analysis (default = FALSE).
#' @param xgb_params Optional list of hyperparameters passed to \code{xgboost::xgb.train}.
#' Can override default settings such as \code{max_depth = 3}, \code{eta = 0.05},
#'   \code{subsample = 0.8}, and \code{colsample_bytree = 0.8}.
#' @param validate Logical, whether to perform a train/test split.
#' If TRUE, model performance is evaluated on a held-out test set.
#' Validation is only performed when confounders are provided and
#' an xgboost model is fitted.
#' @param test_size Numeric, proportion of data used for the test set.
#'   Only used when \code{validate = TRUE}. Must be between 0 and 1.
#' @param seed Integer, random seed for reproducibility of the train/test split.
#'
#' @return A list containing:
#' \itemize{
#'   \item Mixture parameters (\code{mu}, \code{sigma}, \code{lambda}).
#'   \item Fitted xgboost model object.
#'   \item Training AUC (\code{train_auc}).
#'   \item Cross-validated AUC from xgboost CV (\code{cv_auc}).
#'   \item Test/validation AUC on held-out data (\code{test_auc}, only if \code{validate = TRUE}).
#'   \item Augmented dataset with columns:
#'         \code{p_disease} (posterior probability from FMM) and
#'         \code{adjusted_risk} (confounder-adjusted risk score).
#' }
#'
#' @details
#' The disease component is identified using \code{which.max(mu)}, assuming that
#' higher biomarker values correspond to disease. If this assumption does not
#' hold for your dataset, results may be misleading. A warning is issued if the assumption may not hold.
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
#' @importFrom stats dnorm na.omit predict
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
                         maxit = 1000,
                         epsilon = 1e-8,
                         CompCase = FALSE,
                         xgb_params = NULL,
                         validate = FALSE,
                         test_size = 0.2,
                         seed = 123) {

  # --- Check required variables ---
  if (!(biomarker %in% names(data_set))) {
    stop("Biomarker variable '", biomarker, "' not found in dataset.")
  }

  if (!(outcome %in% names(data_set))) {
    stop("Outcome variable '", outcome, "' not found in dataset.")
  }

  # --- Validate variables ---
  if (!all(data_set[[outcome]] %in% c(0, 1, NA))) {
    stop("Outcome variable must be binary (0/1).")
  }

  if (k != 2) {
    stop("Currently only k = 2 components are supported.")
  }

  # --- Handle missing values ---
  if (anyNA(data_set[[biomarker]])) {
    if (CompCase) {
      n_before <- nrow(data_set)
      data_set <- na.omit(data_set)
      n_after <- nrow(data_set)
      message("Complete case analysis applied: ", n_before - n_after,
              " patients excluded due to missing biomarker values.")
    } else {
      stop("Missing values detected in biomarker. Use CompCase = TRUE.")
    }
  }

  biomarker_values <- data_set[[biomarker]]

  # --- Fit mixture model ---
  fit <- normalmixEM(
    x = biomarker_values,
    k = k,
    maxit = maxit,
    epsilon = epsilon
  )

  mu <- fit$mu
  sigma <- fit$sigma
  lambda <- fit$lambda

  # Identify disease vs control
  idx_d <- which.max(mu)
  idx_c <- which.min(mu)


  mu_d <- mu[idx_d]; sigma_d <- sigma[idx_d]; pi_d <- lambda[idx_d]
  mu_c <- mu[idx_c]; sigma_c <- sigma[idx_c]; pi_c <- lambda[idx_c]

  # --- Posterior probability ---
  # p_disease <- function(x) {
  #   d_d <- dnorm(x, mu_d, sigma_d)
  #   d_c <- dnorm(x, mu_c, sigma_c)
  #   p <- (pi_d * d_d) / (pi_d * d_d + pi_c * d_c + 1e-12)
  #   pmin(pmax(p, 0.001), 0.999)
  # }

  #data_set$p_disease <- p_disease(biomarker_values)

  data_set$p_disease <- p_disease_internal(data_set[[biomarker]], mu, sigma, lambda)

  if (mu[1] > mu[2]) {
    warning("Assumption check: lower biomarker mean identified as disease. Verify dataset.")
  }


  # --- xgboost model ---
  if (!is.null(confounders)) {

    missing_vars <- setdiff(confounders, names(data_set))
    if (length(missing_vars) > 0) {
      stop("Missing confounders: ", paste(missing_vars, collapse = ", "))
    }

    X <- as.matrix(data_set[, c("p_disease", confounders)])
    y <- data_set[[outcome]]

    # --- Train/Test split ---
    if (validate) {
      if (test_size <= 0 || test_size >= 1) {
        stop("test_size must be between 0 and 1")
      }

      set.seed(seed)
      idx <- createDataPartition(y, p = 1 - test_size, list = FALSE)

      X_train <- X[idx, ]; y_train <- y[idx]
      X_test  <- X[-idx, ]; y_test <- y[-idx]

      dtrain <- xgb.DMatrix(X_train, label = y_train)
      dtest  <- xgb.DMatrix(X_test,  label = y_test)

    } else {
      dtrain <- xgb.DMatrix(X, label = y)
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
    cv <- xgb.cv(
      params = params,
      data = dtrain,
      nrounds = 500,
      nfold = 5,
      early_stopping_rounds = 10,
      verbose = 0
    )

    best_nrounds <- cv$best_iteration
    if (is.null(best_nrounds)) best_nrounds <- 100

    # --- Final model ---
    xgb_model <- xgb.train(
      params = params,
      data = dtrain,
      nrounds = best_nrounds,
      verbose = 0
    )

    # --- AUC calculations ---
    cv_auc <- max(cv$evaluation_log$test_auc_mean, na.rm = TRUE)

    if (validate) {
      pred_train <- predict(xgb_model, dtrain)
      train_auc <- auc(y_train, pred_train)

      pred_test <- predict(xgb_model, dtest)
      test_auc <- auc(y_test, pred_test)

    } else {
      pred_train <- predict(xgb_model, dtrain)
      train_auc <- auc(y, pred_train)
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

  class(result) <- "twocutoff.adjscore"
  return(result)
}
