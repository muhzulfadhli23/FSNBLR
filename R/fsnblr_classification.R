#' Threshold-Dependent Classification Diagnostics and Threshold-Free ROC-AUC
#'
#' Evaluates binary classification performance across a 101-point probability
#' cut-off grid (0.00 to 1.00) and computes the threshold-free ROC-AUC.
#'
#' @param object An object of class `"fsnblr"` returned by `fsnblr_fit()`.
#' @param threshold A specific probability cut-off threshold in [0, 1] (default: 0.5).
#' @param plot Logical; if TRUE, displays a plot of classification accuracy across thresholds.
#'
#' @return A list containing `threshold_summary`, `confusion_matrix`, `metrics_at_threshold`,
#'   `roc_auc`, `max_accuracy`, and `optimal_threshold`.
#' @export
fsnblr_classification <- function(object, threshold = 0.5, plot = TRUE) {
  if (!inherits(object, "fsnblr")) {
    stop("Input must be an object of class 'fsnblr' returned by fsnblr_fit().", call. = FALSE)
  }
  if (!is.numeric(threshold) || length(threshold) != 1L || threshold < 0 || threshold > 1) {
    stop("'threshold' must be a single numeric value between 0 and 1.", call. = FALSE)
  }

  y <- object$y
  pi_hat <- object$fitted.values
  n <- length(y)

  # Exact threshold-free ROC-AUC via Mann-Whitney U / Wilcoxon concordance
  n_pos <- sum(y == 1)
  n_neg <- sum(y == 0)
  if (n_pos > 0 && n_neg > 0) {
    ranks <- rank(pi_hat)
    roc_auc <- ((sum(ranks[y == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)) * 100
  } else {
    roc_auc <- NA_real_
  }

  th_seq <- seq(0, 1, by = 0.01)
  nth <- length(th_seq)
  metrics <- data.frame(
    Threshold = th_seq,
    Accuracy = numeric(nth),
    APPER = numeric(nth),
    Sensitivity = numeric(nth),
    Specificity = numeric(nth),
    Balanced_Accuracy = numeric(nth),
    Press_Q = numeric(nth)
  )

  for (j in seq_len(nth)) {
    ypred <- ifelse(pi_hat > th_seq[j], 1, 0)
    n00 <- sum(y == 0 & ypred == 0) # True Negatives
    n01 <- sum(y == 0 & ypred == 1) # False Positives
    n10 <- sum(y == 1 & ypred == 0) # False Negatives
    n11 <- sum(y == 1 & ypred == 1) # True Positives

    acc <- ((n00 + n11) / n) * 100
    apper <- 100 - acc
    sens <- ifelse((n10 + n11) > 0, (n11 / (n10 + n11)) * 100, 0)
    spec <- ifelse((n00 + n01) > 0, (n00 / (n00 + n01)) * 100, 0)
    bal_acc <- (sens + spec) / 2
    press_q <- ((n - 2 * (n00 + n11))^2) / n

    metrics[j, 2:7] <- c(acc, apper, sens, spec, bal_acc, press_q)
  }

  ypred_at_tau <- ifelse(pi_hat > threshold, 1, 0)
  conf_matrix <- table(Observed = y, Predicted = ypred_at_tau)

  n00_t <- sum(y == 0 & ypred_at_tau == 0)
  n01_t <- sum(y == 0 & ypred_at_tau == 1)
  n10_t <- sum(y == 1 & ypred_at_tau == 0)
  n11_t <- sum(y == 1 & ypred_at_tau == 1)
  acc_t <- ((n00_t + n11_t) / n) * 100
  sens_t <- ifelse((n10_t + n11_t) > 0, (n11_t / (n10_t + n11_t)) * 100, 0)
  spec_t <- ifelse((n00_t + n01_t) > 0, (n00_t / (n00_t + n01_t)) * 100, 0)

  metrics_at_tau <- data.frame(
    Threshold = threshold,
    Accuracy = acc_t,
    APPER = 100 - acc_t,
    Sensitivity = sens_t,
    Specificity = spec_t,
    Balanced_Accuracy = (sens_t + spec_t) / 2,
    Press_Q = ((n - 2 * (n00_t + n11_t))^2) / n
  )

  best_idx <- which.max(metrics$Accuracy)
  max_acc <- metrics$Accuracy[best_idx]
  opt_tau <- metrics$Threshold[best_idx]

  if (isTRUE(plot)) {
    graphics::plot(
      metrics$Threshold, metrics$Accuracy,
      type = "l", col = "#0b4f8a", lwd = 2,
      xlab = "Cut-off Probability",
      ylab = "Classification Accuracy (%)",
      main = "FSNBLR Model Classification Accuracy"
    )
    graphics::abline(v = opt_tau, col = "#d62728", lty = 2)
  }

  return(list(
    threshold_summary = metrics,
    confusion_matrix = conf_matrix,
    metrics_at_threshold = metrics_at_tau,
    roc_auc = roc_auc,
    max_accuracy = max_acc,
    optimal_threshold = opt_tau
  ))
}
