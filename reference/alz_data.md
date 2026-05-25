# Alzheimer’s Biomarker Dataset

This dataset contains simulated patient-level data for Alzheimer’s
disease biomarker analysis. It includes demographic variables, genetic
information, biomarker values, and derived subgroup labels. The dataset
is suitable for testing finite mixture models, cutoff derivation, and
performance evaluation.

## Usage

``` r
data(alz_data)
```

## Format

A data frame with 200 rows and 9 variables:

- RID:

  `integer`: Unique patient identifier (1–200).

- AGE:

  `numeric`: Age at plasma collection (57–96 years).

- PTGENDER:

  `integer`: Gender (0 = Female, 1 = Male).

- PTEDUCAT:

  `numeric`: Years of education (8–20).

- APOE4:

  `integer`: Apolipoprotein E genotype count (0, 1, or 2 alleles).

- PTAU:

  `numeric`: Plasma p-tau217 concentration (pg/mL).

- DISEASE:

  `integer`: Alzheimer’s disease status (0 = no disease, 1 = disease).

- age_group:

  `character`: Derived age group (\<65 or ≥65).

- gender_label:

  `character`: Gender label ("Male" or "Female").

- edu_group:

  `character`: Education group (\<12 or ≥12 years).

## Details

\- The dataset mimics typical biomarker distributions observed in
Alzheimer’s cohorts. - Variables such as `age_group`, `gender_label`,
and `edu_group` are derived for subgroup analysis. - Useful for
demonstrating the two-cutoff approach in biomarker classification.
