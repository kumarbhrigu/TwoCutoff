cutoff_biomarker <- function(fit, biomarker) {
  fitted <- fit[["biomarker"]]
  if (is.null(biomarker)) {
    if (is.null(fitted)) stop("This fit does not record its biomarker. Supply the original biomarker column name.")
    biomarker <- fitted
  }
  if (!is.character(biomarker) || length(biomarker) != 1L || is.na(biomarker) || !nzchar(biomarker)) {
    stop("biomarker must name one column.")
  }
  if (!is.null(fitted) && biomarker != fitted) {
    stop("The fit used biomarker '", fitted, "'; cutoffs cannot be derived for '", biomarker, "' from this fit.")
  }
  if (!(biomarker %in% names(fit$data))) stop("Biomarker variable '", biomarker, "' not found in dataset.")
  unname(biomarker)
}

classify_biomarker <- function(values, lower, upper) {
  dplyr::case_when(
    !is.finite(values) ~ NA_character_,
    values < lower ~ "Negative",
    values > upper ~ "Positive",
    TRUE ~ "Indeterminate"
  )
}

check_cutoff_order <- function(c_L, c_H, ...) {
  if (length(c_L) != 1L || length(c_H) != 1L) stop("One lower and one upper cutoff are required.")
  c_L <- as.numeric(c_L)
  c_H <- as.numeric(c_H)
  if (is.finite(c_L) && is.finite(c_H) && c_L < c_H) return(invisible(NULL))
  reason <- if (!all(is.finite(c(c_L, c_H)))) "non_finite" else if (c_L == c_H) "equal" else "crossed"
  stop(errorCondition(sprintf("Three-zone classification requires finite cutoffs with c_L < c_H. Candidate cutoffs are %s (c_L = %.12g, c_H = %.12g).",
                              reason, c_L, c_H),
                      class = "twocutoff_order_error", reason = reason, c_L = c_L, c_H = c_H, ...))
}

fit_risk_curve <- function(biomarker, risk, rows, span) {
  valid <- is.finite(biomarker) & is.finite(risk)
  curve <- data.frame(row = rows[valid], biomarker = biomarker[valid], risk = risk[valid])
  if (length(unique(curve$biomarker)) < 2L) stop("Mapping requires at least two distinct biomarker values.")
  # isoreg orders increasing concentrations and breaks concentration ties by decreasing response.
  curve <- curve[order(curve$biomarker, -curve$risk), , drop = FALSE]
  rownames(curve) <- NULL
  if (length(unique(curve$risk)) > 1L && cor(curve$biomarker, curve$risk) > 0) {
    method <- "loess"
    curve$fitted_risk <- as.numeric(loess(risk ~ biomarker, data = curve, span = span)$fitted)
  } else {
    method <- "isotonic"
    curve$fitted_risk <- isoreg(curve$biomarker, curve$risk)$yf
  }
  if (any(!is.finite(curve$fitted_risk))) stop("The biomarker mapping produced non-finite fitted risks.")
  list(curve = curve, method = method)
}

inverse_candidates <- function(curve, target) {
  knots <- curve[!duplicated(curve$biomarker), , drop = FALSE]
  b <- knots$biomarker
  y <- knots$fitted_risk
  n <- length(y)
  # Treat roundoff at a knot as a single hit. Consecutive hits form an interval.
  on <- abs(y - target) <= 8 * .Machine$double.eps * pmax(abs(y), abs(target), .Machine$double.xmin)
  starts <- which(on & !c(FALSE, on[-n]))
  ends <- which(on & !c(on[-1L], FALSE))
  below <- y < target
  j <- which(!on[-n] & !on[-1L] & (below[-n] != below[-1L]))
  w <- (target - y[j]) / (y[j + 1L] - y[j])
  roots <- (1 - w) * b[j] + w * b[j + 1L]
  values <- data.frame(lower = c(b[starts], roots), upper = c(b[ends], roots))
  values <- values[order(values$lower), , drop = FALSE]
  rownames(values) <- NULL
  values
}

map_roc_cutoffs <- function(mapping, operating_points) {
  targets <- stats::setNames(operating_points$threshold, rownames(operating_points))
  candidates <- lapply(targets, function(t) inverse_candidates(mapping$curve, t))
  status <- vapply(candidates, function(x) {
    if (!nrow(x)) return("out_of_range")
    if (any(x$lower < x$upper)) return("plateau")
    if (nrow(x) > 1L) return("multiple")
    "unique"
  }, character(1))
  cutoffs <- vapply(candidates, function(x) {
    if (nrow(x) == 1L && x$lower == x$upper) x$lower else NA_real_
  }, numeric(1))
  if (any(status != "unique")) {
    fitted_range <- range(mapping$curve$fitted_risk)
    describe <- function(rule) {
      x <- candidates[[rule]]
      detail <- if (!nrow(x)) {
        sprintf("outside fitted risk range [%g, %g]", fitted_range[1L], fitted_range[2L])
      } else {
        paste(ifelse(x$lower == x$upper, format(x$lower, digits = 8, trim = TRUE),
                     sprintf("[%g, %g]", x$lower, x$upper)), collapse = ", ")
      }
      sprintf("%s (risk %g, %s): %s", rule, targets[[rule]], status[[rule]], detail)
    }
    stop(errorCondition(paste("A unique biomarker cutoff is required for each risk target.",
                              paste(vapply(names(targets), describe, character(1)), collapse = "; ")),
                        class = "twocutoff_mapping_error", status = status, candidates = candidates,
                        cutoffs = cutoffs, fitted_risk_range = fitted_range,
                        risk_operating_points = operating_points, mapping_method = mapping$method,
                        mapping_curve = mapping$curve))
  }
  cutoffs
}

select_roc_point <- function(points, target, metric, other_metric) {
  candidates <- points[points[[metric]] >= target, , drop = FALSE]
  if (!nrow(candidates)) {
    stop(sprintf("No finite empirical ROC threshold reaches %s >= %g.", metric, target))
  }
  ranked <- order(-candidates[[other_metric]], -candidates[[metric]], candidates$threshold)
  candidates[ranked[1L], , drop = FALSE]
}

# The package treats higher biomarker values as evidence for outcome 1. Warn when the
# development data clearly point the other way (upper 95% DeLong limit of the AUC below
# 0.5), because both cutoff rules would then be reversed. Chance AUCs near 0.5 stay silent.
check_marker_direction <- function(values, y, biomarker) {
  known <- is.finite(values) & !is.na(y)
  counts <- class_counts(y[known])
  if (any(counts < 2L)) return(invisible(NA_real_))
  curve <- pROC::roc(y[known], values[known], levels = c(0, 1), direction = "<", quiet = TRUE)
  interval <- as.numeric(pROC::ci.auc(curve, method = "delong"))
  if (is.finite(interval[3L]) && interval[3L] < 0.5) {
    warning(warningCondition(sprintf(paste(
      "In the development data, higher '%s' values are associated with outcome 0",
      "(AUC = %.3f, 95%% CI %.3f-%.3f). TwoCutoff assumes higher biomarker values indicate",
      "outcome 1; if lower values indicate disease, multiply the biomarker by -1 before",
      "fitting and back-transform the cutoffs."),
      biomarker, interval[2L], interval[1L], interval[3L]), class = "twocutoff_direction_warning"))
  }
  invisible(interval[2L])
}

class_counts <- function(y) {
  structure(tabulate(y + 1L, nbins = 2L), names = c("negative", "positive"))
}

risk_auc <- function(y, risk, cohort) {
  counts <- class_counts(y[is.finite(risk)])
  if (any(counts == 0L)) {
    warning(sprintf("AUC is undefined in %s (%d negative, %d positive).", cohort, counts[1L], counts[2L]))
    return(NA_real_)
  }
  auc(y, risk, levels = c(0, 1), direction = "<", quiet = TRUE)
}

evaluation_cohort <- function(result, cohort) {
  if (cohort == "auto") {
    return(if (length(result[["split"]]$held_out)) "held_out" else "all")
  }
  if (cohort == "development" && is.null(result[["split"]])) {
    stop("No development split is recorded in this object. Use cohort = 'all' for the available rows.")
  }
  cohort
}

cohort_rows <- function(result, cohort) {
  all_rows <- seq_len(nrow(result$data))
  split <- result[["split"]]
  if (is.null(split)) {
    if (cohort == "held_out") stop("No held-out rows are recorded in this object.")
    if (cohort == "development" && !is.null(result[["test_auc"]])) {
      warning("The saved fit has a test AUC but no recorded split. Estimating cutoffs on all available rows.")
    }
    return(all_rows)
  }
  if (!is.list(split) || !all(c("development", "held_out") %in% names(split)) ||
      !is.numeric(split$development) || !is.numeric(split$held_out) ||
      !length(split$development)) {
    stop("Invalid development/held-out split in this object.")
  }
  rows <- c(split$development, split$held_out)
  if (length(rows) != length(all_rows) || anyDuplicated(rows) || !setequal(rows, all_rows)) {
    stop("The recorded split must assign each returned row exactly once.")
  }
  if (cohort == "all") return(all_rows)
  if (cohort == "held_out" && !length(split$held_out)) stop("No held-out rows are recorded in this object.")
  split[[cohort]]
}

binary_outcome <- function(values, column) {
  if (is.factor(values)) values <- as.character(values)
  if (!all(values[!is.na(values)] %in% c(0, 1))) {
    stop("Outcome '", column, "' must be binary (0/1).")
  }
  as.numeric(values)
}

encode_predictors <- function(data, confounders, training_rows) {
  blocks <- list(p_disease = matrix(data$p_disease, ncol = 1L,
                                    dimnames = list(NULL, "p_disease")))
  encoding <- list()
  for (column in confounders) {
    values <- data[[column]]
    if (is.character(values) || is.factor(values)) {
      labels <- as.character(values)
      observed <- unique(labels[training_rows])
      observed <- observed[!is.na(observed)]
      ordered <- is.ordered(values)
      levels_used <- if (ordered) {
        intersect(levels(values), observed)
      } else {
        sort(observed, method = "radix")
      }
      unseen <- setdiff(labels[!is.na(labels)], levels_used)
      if (length(unseen)) {
        stop("Covariate '", column, "' has levels absent from training: ", paste(unseen, collapse = ", "))
      }
      encoding[[column]] <- list(ordered = ordered, levels = levels_used)
      if (!ordered && length(levels_used) > 2L) {
        indicators <- outer(labels, levels_used, "==") * 1
        colnames(indicators) <- paste(column, make.names(levels_used), sep = ".")
        blocks[[column]] <- indicators
        next
      }
      # A two-level nominal factor needs only one indicator.
      values <- match(labels, levels_used) - 1L
    }
    if (!(is.numeric(values) || is.logical(values)) || !is.null(dim(values))) {
      stop("Unsupported covariate type for '", column, "'.")
    }
    blocks[[column]] <- matrix(values, ncol = 1L, dimnames = list(NULL, column))
  }
  predictors <- do.call(cbind, unname(blocks))
  colnames(predictors) <- make.unique(colnames(predictors))
  list(matrix = predictors, encoding = encoding)
}

check_em_convergence <- function(fit, maxit, epsilon) {
  history <- fit$all.loglik
  iterations <- max(0L, length(history) - 1L)
  change <- if (iterations > 0L) history[iterations + 1L] - history[iterations] else NA_real_

  reason <- NULL
  if (!is.finite(change) || any(!is.finite(history))) {
    reason <- "incomplete or non-finite log-likelihood history"
  } else {
    roundoff <- .Machine$double.eps * max(1, abs(history[c(iterations, iterations + 1L)]))
    if (change < -roundoff) {
      reason <- "log-likelihood decreased"
    } else if (abs(change) > epsilon) {
      reason <- "tolerance was not reached"
    }
  }
  em <- list(converged = is.null(reason), iterations = iterations, loglik_change = change,
             epsilon = epsilon, maxit = maxit, at_limit = iterations >= maxit,
             restarts = fit$restarts)
  if (!em$converged) {
    message <- sprintf("EM did not converge after %d iteration(s): %s. Final log-likelihood change = %.10g (tolerance %.10g).",
                       iterations, reason, change, epsilon)
    stop(errorCondition(message, class = "twocutoff_em_error", em = em))
  }
  em
}

# Represent (x - center) / sd as fraction * 2^power even outside double range.
scaled_offset <- function(x, center, sd) {
  offset <- as.double(x) - center
  overflow <- is.infinite(offset) & is.finite(x)
  offset[overflow] <- x[overflow] / 2 - center / 2
  power <- pmin(floor(log2(abs(offset))), 1023)
  power[offset == 0 & !is.na(offset)] <- 0
  sd_power <- min(floor(log2(sd)), 1023)
  list(fraction = (offset / 2^power) / (sd / 2^sd_power),
       power = power - sd_power + overflow)
}

# Align powers before addition. Zero terms do not determine the common scale.
sum_scaled_offsets <- function(a, b, a_weight = 1) {
  av <- a_weight * a$fraction
  ap <- ifelse(av == 0, -Inf, a$power)
  bp <- ifelse(b$fraction == 0, -Inf, b$power)
  power <- pmax(ap, bp)
  power[power == -Inf & !is.na(power)] <- 0
  list(fraction = av * 2^(ap - power) + b$fraction * 2^(bp - power), power = power)
}

p_disease_internal <- function(x, mu, sigma, lambda) {
  if (mu[1] == mu[2]) {
    stop("Cannot identify the higher-mean component when the fitted means are equal.")
  }

  high <- which.max(mu)
  narrow <- which.min(sigma)
  wide <- 3L - narrow
  zn <- scaled_offset(x, mu[narrow], sigma[narrow])
  zw <- scaled_offset(x, mu[wide], sigma[wide])
  gap <- scaled_offset(mu[wide], mu[narrow], sigma[wide])

  # The quadratic part of log(f_wide / f_narrow) is (zn - zw)(zn + zw)/2.
  # zn - zw = zn * (sd_wide - sd_narrow)/sd_wide + (mu_wide - mu_narrow)/sd_wide.
  # At equal SDs this difference is independent of x, even in the far tails.
  relative_sd_gap <- (sigma[wide] - sigma[narrow]) / sigma[wide]
  if (relative_sd_gap > 0.5) {
    # Add the potentially cancelling large terms first. Forming (1 - sd_n/sd_w)
    # can erase the entire contribution of the narrower SD.
    correction <- scaled_offset(x, mu[narrow], sigma[wide])
    difference <- sum_scaled_offsets(correction, sum_scaled_offsets(zn, gap), -1)
    total <- sum_scaled_offsets(correction, sum_scaled_offsets(gap, zn, -1))
  } else {
    difference <- sum_scaled_offsets(zn, gap, relative_sd_gap)
    total <- sum_scaled_offsets(zn, zw)
  }
  if (sigma[narrow] == sigma[wide]) {
    # At the midpoint, independently rounding x - mu loses a small displacement.
    # Evaluate 2*x - mu1 - mu2 before dividing by the common SD.
    big <- which.max(abs(mu))
    small <- 3L - big
    twice_x <- scaled_offset(x, 0, 1)
    twice_x$power <- twice_x$power + 1
    centered <- sum_scaled_offsets(scaled_offset(-mu[big], 0, 1), twice_x)
    centered <- sum_scaled_offsets(scaled_offset(-mu[small], 0, 1), centered)
    means_first <- which(2 * abs(x) < abs(mu[small]))
    if (length(means_first)) {
      both_means <- scaled_offset(-mu[big], mu[small], 1)
      other <- sum_scaled_offsets(both_means, lapply(twice_x, `[`, means_first))
      centered$fraction[means_first] <- other$fraction
      centered$power[means_first] <- other$power
    }
    inverse_sd <- scaled_offset(1, 0, sigma[narrow])
    total <- list(fraction = centered$fraction * inverse_sd$fraction,
                  power = centered$power + inverse_sd$power)
  }
  log_magnitude <- log(abs(difference$fraction)) + log(abs(total$fraction)) +
    (difference$power + total$power - 1) * log(2)
  quadratic <- sign(difference$fraction) * sign(total$fraction) * exp(log_magnitude)
  log_odds <- (log(lambda[wide]) - log(lambda[narrow])) +
    (log(sigma[narrow]) - log(sigma[wide])) + quadratic
  stats::plogis(if (high == wide) log_odds else -log_odds)
}

cv_selection <- function(cv) {
  rounds <- cv[["early_stop"]][["best_iteration"]]
  if (is.null(rounds)) {
    rounds <- cv[["best_iteration"]]
  }
  if (length(rounds) != 1L || !is.numeric(rounds) || !is.finite(rounds) ||
      rounds < 1 || rounds != floor(rounds)) {
    stop("XGBoost cross-validation returned no valid best iteration.")
  }

  evaluation <- cv[["evaluation_log"]]
  row <- match(rounds, evaluation[["iter"]])
  if (is.na(row)) {
    stop("The selected XGBoost iteration is missing from the evaluation log.")
  }
  auc <- evaluation[["test_auc_mean"]][row]
  if (length(auc) != 1L || !is.finite(auc)) {
    warning("Cross-validation did not record a finite AUC at the selected iteration.")
    auc <- NA_real_
  }
  list(rounds = rounds, auc = auc)
}
