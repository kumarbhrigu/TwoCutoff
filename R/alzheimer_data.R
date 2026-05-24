#' Alzheimer’s Biomarker Dataset
#'
#' This dataset contains simulated patient-level data for Alzheimer’s disease biomarker analysis.
#' It includes demographic variables, clinical covariates, biomarker values, and disease status.
#' The dataset is suitable for testing finite mixture models, cutoff derivation, and performance evaluation.
#'
#' @docType data
#' @usage data(alzheimer_data)
#' @format A data frame with 500 rows and 7 variables:
#' \describe{
#'   \item{PTAU}{\code{numeric}: Plasma p-tau biomarker concentration (pg/mL).}
#'   \item{AGE}{\code{numeric}: Age in years (approx. 57–96).}
#'   \item{SEX}{\code{integer}: Sex (0 = Female, 1 = Male).}
#'   \item{BMI}{\code{numeric}: Body Mass Index  (kg/m\eqn{^2}).}
#'   \item{HTN}{\code{integer}: Hypertension status (0 = no, 1 = yes).}
#'   \item{DM}{\code{integer}: Diabetes status (0 = no, 1 = yes).}
#'   \item{DISEASE}{\code{integer}: Alzheimer’s disease status (0 = no disease, 1 = disease).}
#' }
#'
#' @details
#' - The dataset mimics typical biomarker distributions observed in Alzheimer’s cohorts.
#' - Covariates (AGE, SEX, BMI, HTN, DM) act as confounders in biomarker–disease associations.
#' - Useful for demonstrating the two-cutoff approach in biomarker classification.
#'
"alzheimer_data"
