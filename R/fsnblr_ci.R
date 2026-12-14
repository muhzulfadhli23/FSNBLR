#' Compute Asymptotic Confidence Intervals and Basis Multipliers for FSNBLR Model
#'
#' Computes (1 - alpha)100% asymptotic Wald confidence intervals and exponentiated
#' basis multipliers conditioned on the selected oscillation vector K, with an
#' optional ggplot2 forest plot.
#'
#' @param object An object of class `"fsnblr"` returned by `fsnblr_fit()`.
#' @param alpha Significance level (default: 0.05).
#' @param plot Logical; if TRUE, displays a confidence interval forest plot.
#'
#' @return A data frame containing `Parameter`, `Estimate`, `Std_Error`, `CI_Lower`,
#'   `CI_Upper`, `Exp_Estimate`, `Exp_CI_Lower`, `Exp_CI_Upper`, and `Decision`.
#' @importFrom rlang .data
#' @export
fsnblr_ci <- function(object, alpha = 0.05, plot = TRUE) {
  if (!inherits(object, "fsnblr")) {
    stop("Input must be an object of class 'fsnblr' returned by fsnblr_fit().", call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1) {
    stop("'alpha' must be a single numeric value strictly between 0 and 1.", call. = FALSE)
  }

  beta_hat <- as.numeric(object$coefficients)
  se_beta <- sqrt(diag(object$vcov))
  z_alpha <- stats::qnorm(1 - alpha / 2)

  lower_bound <- beta_hat - z_alpha * se_beta
  upper_bound <- beta_hat + z_alpha * se_beta

  decision <- ifelse(lower_bound > 0 | upper_bound < 0, "Significant", "Not Significant")

  ci_results <- data.frame(
    Parameter = names(object$coefficients),
    Estimate = beta_hat,
    Std_Error = se_beta,
    CI_Lower = lower_bound,
    CI_Upper = upper_bound,
    Exp_Estimate = exp(beta_hat),
    Exp_CI_Lower = exp(lower_bound),
    Exp_CI_Upper = exp(upper_bound),
    Decision = decision,
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  attr(ci_results, "note") <- "Confidence intervals are conditional on the selected oscillation vector K."

  if (isTRUE(plot)) {
    df_plot <- ci_results
    df_plot$Parameter <- factor(df_plot$Parameter, levels = rev(df_plot$Parameter))

    p <- ggplot2::ggplot(df_plot, ggplot2::aes(x = .data$Estimate, y = .data$Parameter)) +
      ggplot2::geom_vline(xintercept = 0, color = "darkgray", linetype = "dashed", linewidth = 0.8) +
      ggplot2::geom_errorbarh(ggplot2::aes(xmin = .data$CI_Lower, xmax = .data$CI_Upper),
                              height = 0.3, linewidth = 0.8, color = "#0b4f8a") +
      ggplot2::geom_point(size = 2.5, color = "#0b4f8a") +
      ggplot2::labs(
        title = paste0((1 - alpha) * 100, "% Confidence Interval of FSNBLR Parameters"),
        x = "Estimate",
        y = "Parameter"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 12),
        axis.title = ggplot2::element_text(face = "bold", size = 10)
      )
    print(p)
  }

  return(ci_results)
}
