#' Simultaneous (LRT) and Partial (Wald Test) Hypothesis Testing for FSNBLR Model
#'
#' Performs simultaneous Likelihood Ratio Testing (LRT) and individual Wald
#' hypothesis testing conditioned on the selected oscillation vector K.
#'
#' @param object An object of class `"fsnblr"` returned by `fsnblr_fit()`.
#' @param alpha Significance level (default: 0.05).
#' @param verbose Logical; if TRUE (default), prints the hypothesis test tables to the console.
#'
#' @return A list containing `joint_test`, `partial_test`, `lrt_object`, and `note`.
#' @export
fsnblr_test <- function(object, alpha = 0.05, verbose = TRUE) {
  if (!inherits(object, "fsnblr")) {
    stop("Input must be an object of class 'fsnblr' returned by fsnblr_fit().", call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1) {
    stop("'alpha' must be a single numeric value strictly between 0 and 1.", call. = FALSE)
  }

  y <- object$y
  X_fourier <- object$X_fourier

  model_full <- stats::glm(y ~ X_fourier, family = stats::binomial(link = "logit"))
  model_null <- stats::glm(y ~ 1, family = stats::binomial(link = "logit"))

  lrt_res <- lmtest::lrtest(model_null, model_full)
  G_stat <- as.numeric(lrt_res$Chisq[2])
  df_lrt <- as.integer(lrt_res$Df[2])
  p_val_joint <- as.numeric(lrt_res$`Pr(>Chisq)`[2])

  joint_df <- data.frame(
    Statistic_G = G_stat,
    df = df_lrt,
    Critical_ChiSq = stats::qchisq(1 - alpha, df = df_lrt),
    P_Value = p_val_joint,
    Decision = ifelse(p_val_joint < alpha, "Reject H0 (Simultaneously Significant)", "Fail to Reject H0"),
    stringsAsFactors = FALSE
  )

  beta_hat <- as.numeric(object$coefficients)
  se_beta <- sqrt(diag(object$vcov))
  z_wald <- beta_hat / se_beta
  p_val_partial <- 2 * stats::pnorm(-abs(z_wald))

  partial_df <- data.frame(
    Parameter = names(object$coefficients),
    Estimate = beta_hat,
    Std_Error = se_beta,
    Wald_Z = z_wald,
    P_Value = p_val_partial,
    Decision = ifelse(p_val_partial < alpha, "Significant", "Not Significant"),
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  post_sel_note <- "Note: P-values and test statistics are conditional on the selected oscillation vector K."

  if (isTRUE(verbose)) {
    cat("=== SIMULTANEOUS HYPOTHESIS TEST (LIKELIHOOD RATIO TEST) ===\n")
    print(joint_df, row.names = FALSE)
    cat("\n=== PARTIAL HYPOTHESIS TEST (WALD TEST) ===\n")
    print(partial_df, row.names = FALSE)
    cat("\n", post_sel_note, "\n", sep = "")
  }

  return(list(
    joint_test = joint_df,
    partial_test = partial_df,
    lrt_object = lrt_res,
    note = post_sel_note
  ))
}
