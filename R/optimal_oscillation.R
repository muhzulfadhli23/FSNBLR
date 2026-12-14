#' Determine Optimal Oscillation Parameters (K) Based on Minimum AIC
#'
#' Evaluates all candidate oscillation combinations across the Cartesian product
#' grid 1:K_max[v] and selects the optimal multivariable oscillation vector
#' minimizing the Akaike Information Criterion (AIC).
#'
#' @param y A binary response vector (coded 0 or 1) of length N.
#' @param X A numeric matrix or data.frame of predictor variables (N x p).
#' @param K_max An integer vector of maximum oscillation bounds for each predictor (length p).
#' @param scale Logical; if TRUE (default), predictors are standardized prior to
#'   Fourier basis expansion to ensure numerical stability.
#' @param export_excel Logical; if TRUE, the AIC results are exported to an Excel file.
#' @param file_name Output Excel file name when export_excel = TRUE
#'   (default: `"FSNBLR_AIC_Results.xlsx"`).
#' @param verbose Logical; if TRUE (default), prints the optimal search summary to the console.
#'
#' @return A list containing `all_combinations` (data.frame), `K_optimal` (integer vector),
#'   `K_optimal_label` (character string), `min_AIC` (numeric scalar), and `scale` (logical).
#' @export
optimal_oscillation <- function(y, X, K_max, scale = TRUE,
                                export_excel = FALSE,
                                file_name = "FSNBLR_AIC_Results.xlsx",
                                verbose = TRUE) {
  y <- as.vector(y)
  X <- as.matrix(X)
  N <- nrow(X)
  p <- ncol(X)

  if (!is.numeric(X)) {
    stop("The predictor matrix 'X' must be numeric.", call. = FALSE)
  }
  if (length(y) != N || !all(y %in% c(0, 1))) {
    stop("'y' must be a binary vector (0 or 1) with length equal to nrow(X).", call. = FALSE)
  }
  if (length(K_max) != p || any(K_max < 1) || any(K_max != as.integer(K_max))) {
    stop("The vector 'K_max' must contain positive integers with length equal to ncol(X).", call. = FALSE)
  }

  grid_list <- lapply(K_max, function(k_val) seq_len(k_val))
  combinations <- expand.grid(grid_list, KEEP.OUT.ATTRS = FALSE)
  total_comb <- nrow(combinations)

  results <- data.frame(
    K = character(total_comb),
    Parameters = integer(total_comb),
    Deviance = numeric(total_comb),
    AIC = numeric(total_comb),
    stringsAsFactors = FALSE
  )

  for (i in seq_len(total_comb)) {
    k_vec <- as.integer(combinations[i, ])
    X_fourier <- fourier_basis(X, K = k_vec, scale = scale)
    model <- suppressWarnings(stats::glm(y ~ X_fourier, family = stats::binomial(link = "logit")))

    results$K[i] <- paste(k_vec, collapse = ",")
    results$Parameters[i] <- length(stats::coef(model))
    results$Deviance[i] <- stats::deviance(model)
    results$AIC[i] <- stats::AIC(model)
  }

  min_idx <- which.min(results$AIC)
  k_opt_str <- results$K[min_idx]
  k_opt_vec <- as.integer(strsplit(k_opt_str, ",")[[1]])
  min_aic <- results$AIC[min_idx]

  if (isTRUE(export_excel)) {
    if (!requireNamespace("openxlsx", quietly = TRUE)) {
      stop("Package 'openxlsx' is required when export_excel = TRUE.", call. = FALSE)
    }
    openxlsx::write.xlsx(results, file = file_name, rowNames = FALSE, overwrite = TRUE)
    if (isTRUE(verbose)) {
      message("AIC grid search results successfully exported to: ", file_name)
    }
  }

  if (isTRUE(verbose)) {
    cat("=== OPTIMAL OSCILLATION SEARCH RESULTS (MINIMUM AIC) ===\n")
    cat("Optimal K Combination :", k_opt_str, "\n")
    cat("Minimum AIC Value     :", round(min_aic, 4), "\n\n")
  }

  return(list(
    all_combinations = results,
    K_optimal = k_opt_vec,
    K_optimal_label = k_opt_str,
    min_AIC = min_aic,
    scale = scale
  ))
}
