# _Deriving Clinically Interpretable Cutoffs for Disease Biomarkers_

<!-- badges: start -->

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) [![CRAN status](https://www.r-pkg.org/badges/version/TwoCutoff)](https://CRAN.R-project.org/package=TwoCutoff) [![Total downloads](https://cranlogs.r-pkg.org/badges/grand-total/TwoCutoff)](https://cranlogs.r-pkg.org/badges/grand-total/TwoCutoff) [![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)

<!-- badges: end -->

<br/>

An R package for biomarker evaluation that introduces a two‑stage cutoff framework. Instead of a single threshold, it defines both a **rule‑out cutoff (cL)** and a **rule‑in cutoff (cH)**, creating three groups: non‑diseased, diseased, and an intermediate *gray zone*. This approach improves diagnostic interpretability and supports clinical decision‑making.

---------------------

## ✨ Features

The TwoCutoff package supports reproducible diagnostic pipelines by integrating:

-   📌 **adjust_score()** -- Gaussian mixture + confounder‑adjusted XGBoost risk modeling\
-   📊 **derive_cutoffs_percentile()** -- percentile‑based cutoff derivation\
-   📊 **derive_cutoffs_sensspec()** -- ROC‑based cutoff derivation\
-   📈 **evaluate_performance()** -- sensitivity, specificity, PPV, NPV metrics\
-   🔍 **compare_performance()** -- side‑by‑side comparison of cutoff methods\
-   📉 **dca_analysis()** -- decision curve analysis for clinical utility\
-   🎨 **plot_two_cutoff()** -- visualization of cutoffs and confusion matrix

------------------------------------------------------------------------

## Mixture fitting

`adjust_score()` estimates a common variance for the two biomarker components by default. Use `variance = "free"` to estimate each component's variance separately. EM runs for up to 10,000 iterations per attempt with a default log-likelihood tolerance of 1e-6. The fit records the variance setting in `fit$variance`, the cap in `fit$em$maxit` and the actual number of iterations in `fit$em$iterations`.

```r
fit <- adjust_score(alzheimer_data, "PTAU", "DISEASE")
fit_free <- adjust_score(alzheimer_data, "PTAU", "DISEASE", variance = "free")
# Reproduce the earlier defaults at the same seed.
fit_original <- adjust_score(alzheimer_data, "PTAU", "DISEASE", variance = "free", maxit = 1000, epsilon = 1e-8)
```

## 🛠 Installation

``` r
# Install from CRAN (when available) 
install.packages("TwoCutoff")

# Or install the development version from GitHub:
install.packages("remotes")
remotes::install_github("kumarbhrigu/TwoCutoff")
```
