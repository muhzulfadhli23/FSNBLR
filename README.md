# FSNBLR: An R Package for Multivariable Fourier Series Nonparametric Binary Logistic Regression

[![R-Version](https://img.shields.io/badge/R-%3E%3D%204.0.0-blue.svg)](https://CRAN.R-project.org/)
[![Version](https://img.shields.io/badge/version-0.1.0-brightgreen.svg)](https://github.com/muhzulfadhli23/FSNBLR)
[![RPubs Vignette](https://img.shields.io/badge/RPubs-Tutorial%20%26%20Vignette-orange.svg)](https://rpubs.com/muhzulfadhli23/fsnblr)

**`FSNBLR`** (`v0.1.0`) provides a modular, dimension-agnostic computational framework in R for estimating, testing, visualizing, and evaluating **Multivariable Fourier Series Nonparametric Binary Logistic Regression** models.

Unlike classical parametric binary logistic regression that enforces strict linearity on the log-odds scale, `FSNBLR` approximates smooth nonlinear covariate effects using a multivariable cosine Fourier series expansion with a unified global intercept $\beta_0$ and optional predictor standardization (`scale = TRUE`).

📖 **Full Interactive Tutorial & Empirical Vignette:** [https://rpubs.com/muhzulfadhli23/fsnblr](https://rpubs.com/muhzulfadhli23/fsnblr)

---

## Key Features & Package Architecture

Every routine dynamically adapts to arbitrary covariate dimensions ($p \ge 1$) and heterogeneous oscillation vectors $K = (K_1, \dots, K_p)$ using clean English arguments and standard R S3 object-oriented conventions:

| Function / Method | Analytical Role |
| :--- | :--- |
| `fourier_basis()` | Constructs the multivariable cosine Fourier basis matrix with optional centering/scaling (`scale = TRUE`). |
| `optimal_oscillation()` | Performs exhaustive grid search across candidate harmonic tuples to minimize the Akaike Information Criterion (AIC). |
| `fsnblr_fit()` | Fits the FSNBLR model via custom Newton-Raphson scoring (`"newton"`) or IRLS (`"glm"`), returning an S3 object of class `"fsnblr"`. |
| `fsnblr_test()` | Conducts conditional simultaneous Likelihood Ratio Tests (LRT) and partial Wald hypothesis tests. |
| `fsnblr_ci()` | Computes asymptotic confidence intervals, exponentiated basis multipliers, and `ggplot2` forest plots. |
| `fsnblr_classification()` | Evaluates threshold-dependent classification diagnostics (Accuracy, APPER, Sensitivity, Specificity, Balanced Accuracy, Press's $Q$) across $\tau \in [0, 1]$ and threshold-free ROC-AUC. |
| `print()`, `summary()` | Standard S3 inspection and conditional inference summary tables. |
| `plot()` | Unified S3 visualizations: `"fitted"`, `"effects"` (partial smooth curves $\hat{f}_v(x_v)$), `"ci"`, and `"accuracy"`. |
| `predict()` | Out-of-sample prediction (`"response"`, `"link"`, `"class"`) applying stored training-set scaling parameters to prevent data leakage. |

---

## Installation

You can install the development version of `FSNBLR` directly from GitHub:

```r
# Install remotes if not already available
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

# Install FSNBLR from GitHub
remotes::install_github("muhzulfadhli23/FSNBLR")
```

---

## Programmatic Workflow

Below is the complete end-to-end analytical pipeline matching our [RPubs Vignette](https://rpubs.com/muhzulfadhli23/fsnblr) and accompanying *Journal of Statistical Software* manuscript ($N = 128$, $p = 5$):

```r
library(FSNBLR)
library(mgcv)
library(ggplot2)

# 1. Exhaustive AIC Grid Search for Optimal Oscillation Vector K
opt_k <- optimal_oscillation(
  y = y,
  X = X,
  K_max = c(4, 4, 4, 4, 4),
  scale = TRUE,
  export_excel = TRUE,
  file_name = "FSNBLR_AIC_Results.xlsx",
  verbose = TRUE
)

cat("Optimal Oscillation Vector (K_opt):", opt_k$K_optimal_label, "\n")
cat("Minimum AIC:", round(opt_k$min_AIC, 4), "\n")

# 2. Maximum Likelihood Estimation via Newton-Raphson Scoring
model_fit <- fsnblr_fit(
  y = y,
  X = X,
  K = opt_k$K_optimal,
  method = "newton",
  scale = TRUE,
  plot = TRUE
)

summary(model_fit)

# 3. Conditional Hypothesis Testing & Confidence Intervals
test_res <- fsnblr_test(model_fit, alpha = 0.05, verbose = TRUE)
ci_res   <- fsnblr_ci(model_fit, alpha = 0.05, plot = TRUE)

# 4. Centered Univariate Partial Smooth Effect Curves
plot(model_fit, which = "effects")

# 5. Classification Diagnostics & Out-of-Sample Prediction
class_eval <- fsnblr_classification(model_fit, threshold = 0.5, plot = TRUE)
cat("Threshold-Free ROC-AUC:", round(class_eval$roc_auc, 2), "%\n")
cat("Optimal Cut-off Threshold:", class_eval$optimal_threshold, "\n")

pred_probs <- predict(model_fit, newdata = X[1:5, ], type = "response")
pred_class <- predict(model_fit, newdata = X[1:5, ], type = "class", threshold = 0.5)
```

---

## Empirical Benchmark Summary (5-Fold Stratified Cross-Validation)

On the empirical multivariable classification dataset ($N = 128$, $p = 5$), `optimal_oscillation()` selects $K_{\text{opt}} = (2, 4, 4, 3, 4)$ with $\text{AIC} = 139.0421$, achieving an in-sample ROC-AUC of **91.82%** and classification accuracy of **85.94%** at $\tau_{\text{opt}} = 0.48$.

Out-of-sample generalization benchmarked across 5-fold stratified cross-validation (`inst/replication/replication_FSNBLR.R`):

| Model | Implementation | Out-of-Sample ROC-AUC (%) | Binomial Log-Loss | Classification Accuracy at $\tau = 0.50$ (%) |
| :--- | :--- | :---: | :---: | :---: |
| **FSNBLR** | `FSNBLR::fsnblr_fit()` | $79.85 \pm 12.24$ | $0.9160 \pm 0.7724$ | $70.96 \pm 11.55$ |
| **GLM (Parametric)** | `stats::glm()` | $80.55 \pm 9.01$ | $0.5544 \pm 0.1388$ | $71.03 \pm 6.76$ |
| **GAM (Thin-Plate Spline)** | `mgcv::gam()` | $79.37 \pm 9.77$ | $0.5883 \pm 0.1650$ | $72.50 \pm 7.05$ |

---

## References

- Zulfadhli, M., Budiantara, I. N., & Ratnasari, V. (2024). Nonparametric Regression Estimator of Multivariable Fourier Series for Categorical Data. *MethodsX*, 13, 102983. [https://doi.org/10.1016/j.mex.2024.102983](https://doi.org/10.1016/j.mex.2024.102983)
- Zulfadhli, M., Budiantara, I. N., Ratnasari, V., Suriaslan, A. S., & Dhewy, R. C. (2025). A Statistical Inference Framework for FSNBLR: Modeling Underdeveloped Regional Status in Eastern Indonesia. *MethodsX*, 15, 103746.

---

## Author & Maintainer

**Muhammad Zulfadhli**  
Department of Statistics, Faculty of Science and Data Analytics  
Institut Teknologi Sepuluh Nopember (ITS), Surabaya, Indonesia  
Email: [muhammadzulfadhli23@gmail.com](mailto:muhammadzulfadhli23@gmail.com)
