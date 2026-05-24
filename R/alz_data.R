#' Alzheimer’s Biomarker Dataset
#'
#' This dataset contains simulated patient-level data for Alzheimer’s disease biomarker analysis.
#' It includes demographic variables, genetic information, biomarker values, and derived subgroup labels.
#' The dataset is suitable for testing finite mixture models, cutoff derivation, and performance evaluation.
#'
#' @docType data
#' @usage data(alz_data)
#' @format A data frame with 200 rows and 9 variables:
#' \describe{
#'   \item{RID}{\code{integer}: Unique patient identifier (1–200).}
#'   \item{AGE}{\code{numeric}: Age at plasma collection (57–96 years).}
#'   \item{PTGENDER}{\code{integer}: Gender (0 = Female, 1 = Male).}
#'   \item{PTEDUCAT}{\code{numeric}: Years of education (8–20).}
#'   \item{APOE4}{\code{integer}: Apolipoprotein E genotype count (0, 1, or 2 alleles).}
#'   \item{PTAU}{\code{numeric}: Plasma p-tau217 concentration (pg/mL).}
#'   \item{DISEASE}{\code{integer}: Alzheimer’s disease status (0 = no disease, 1 = disease).}
#'   \item{age_group}{\code{character}: Derived age group (<65 or ≥65).}
#'   \item{gender_label}{\code{character}: Gender label ("Male" or "Female").}
#'   \item{edu_group}{\code{character}: Education group (<12 or ≥12 years).}
#' }
#'
#' @details
#' - The dataset mimics typical biomarker distributions observed in Alzheimer’s cohorts.
#' - Variables such as \code{age_group}, \code{gender_label}, and \code{edu_group} are derived for subgroup analysis.
#' - Useful for demonstrating the two-cutoff approach in biomarker classification.
#'
"alz_data"
