#' Print Method for FSNBLR Models
#'
#' @param x An object of class `"fsnblr"`.
#' @param ... Additional arguments passed to or from other methods.
#' @export
print.fsnblr <- function(x, ...) {
  cat("\nCall:\n", paste(deparse(x$call), sep = "\n", collapse = "\n"), "\n\n", sep = "")
  cat("Oscillation Vector K : (", paste(x$K, collapse = ", "), ")\n", sep = "")
  cat("Optimization Method  :", x$method, "| Standardized X:", x$scale, "\n\n")
  cat("Coefficients:\n")
  print(round(x$coefficients, 4))
  cat("\nResidual Deviance:", round(x$deviance, 4), "  AIC:", round(x$aic, 4), "\n")
  invisible(x)
}

#' Summary Method for FSNBLR Models
#'
#' @param object An object of class `"fsnblr"`.
#' @param alpha Significance level for hypothesis testing (default: 0.05).
#' @param ... Additional arguments.
#' @export
summary.fsnblr <- function(object, alpha = 0.05, ...) {
  test_res <- fsnblr_test(object, alpha = alpha, verbose = FALSE)
  res <- list(
    call = object$call,
    K = object$K,
    method = object$method,
    scale = object$scale,
    deviance = object$deviance,
    aic = object$aic,
    joint_test = test_res$joint_test,
    coefficients = test_res$partial_test,
    note = test_res$note
  )
  class(res) <- "summary.fsnblr"
  return(res)
}

#' @export
print.summary.fsnblr <- function(x, ...) {
  cat("\nMultivariable Fourier Series Nonparametric Binary Logistic Regression\n")
  cat("Oscillation Vector K: (", paste(x$K, collapse = ", "), ") | Method: ", x$method, "\n\n", sep = "")
  cat("Simultaneous Likelihood Ratio Test:\n")
  print(x$joint_test, row.names = FALSE)
  cat("\nParameter Estimates & Partial Wald Tests:\n")
  print(x$coefficients, row.names = FALSE)
  cat("\nResidual Deviance:", round(x$deviance, 4), " | AIC:", round(x$aic, 4), "\n")
  cat(x$note, "\n", sep = "")
  invisible(x)
}

#' Out-of-Sample Prediction Method for FSNBLR Models
#'
#' @param object An object of class `"fsnblr"`.
#' @param newdata Optional matrix or data.frame of new predictor observations.
#' @param type Prediction scale: `"response"` (probabilities, default), `"link"`
#'   (log-odds), or `"class"` (binary 0/1 classification).
#' @param threshold Probability cut-off when `type = "class"` (default: 0.5).
#' @param ... Additional arguments.
#' @export
predict.fsnblr <- function(object, newdata = NULL,
                           type = c("response", "link", "class"),
                           threshold = 0.5, ...) {
  type <- match.arg(type)

  if (is.null(newdata)) {
    pi_hat <- object$fitted.values
    pi_clamped <- pmax(pmin(pi_hat, 1 - 1e-15), 1e-15)
    eta <- log(pi_clamped / (1 - pi_clamped))
  } else {
    X_new <- as.matrix(newdata)
    if (ncol(X_new) != ncol(object$X)) {
      stop("'newdata' must have the same number of columns as the training matrix X.", call. = FALSE)
    }
    Z_new <- fourier_basis(
      X_new,
      K = object$K,
      scale = object$scale,
      scale_params = object$scale_params
    )
    Z_design <- cbind(Intercept = 1, Z_new)
    eta <- as.vector(Z_design %*% object$coefficients)
    pi_hat <- 1 / (1 + exp(-eta))
  }

  switch(
    type,
    link = eta,
    response = pi_hat,
    class = ifelse(pi_hat > threshold, 1, 0)
  )
}

#' Plot Method for FSNBLR Models
#'
#' @param x An object of class `"fsnblr"`.
#' @param which Plot type: `"fitted"` (observed vs. fitted probabilities),
#'   `"effects"` (univariate partial smooth curves f_v(x_v)), `"ci"` (forest plot),
#'   or `"accuracy"` (threshold accuracy curve).
#' @param ... Additional arguments.
#' @export
plot.fsnblr <- function(x, which = c("fitted", "effects", "ci", "accuracy"), ...) {
  which <- match.arg(which)
  if (which == "fitted") {
    N <- length(x$y)
    old_par <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old_par))

    graphics::par(mar = c(6.5, 4.5, 3.2, 1.5), xpd = NA)
    graphics::plot(
      seq_len(N), x$y,
      pch = 16, col = "black", ylim = c(0, 1.05),
      xlab = "Observation", ylab = "Probability / Status",
      main = "Observed vs. Estimated FSNBLR Model Plot"
    )
    graphics::lines(seq_len(N), x$fitted.values, col = "blue", lwd = 2)

    # Overlay full-canvas coordinate system so legend sits cleanly below "Observation"
    graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0.4, 0, 0, 0), new = TRUE)
    graphics::plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n", xlab = "", ylab = "")
    graphics::legend(
      "bottom", horiz = TRUE, bty = "n",
      legend = c("Observed", "FSNBLR Estimate"),
      pch = c(16, NA), lty = c(NA, 1), lwd = c(NA, 2),
      col = c("black", "blue")
    )

  } else if (which == "effects") {
    p <- ncol(x$X)
    var_names <- colnames(x$X)
    est <- x$coefficients
    vcov_mat <- x$vcov
    K <- x$K

    old_par <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old_par))
    ncol_grid <- min(3L, p)
    nrow_grid <- ceiling(p / ncol_grid)
    graphics::par(mfrow = c(nrow_grid, ncol_grid), mar = c(4, 4, 2.5, 1))

    col_start <- 2L
    for (v in seq_len(p)) {
      n_terms <- 1L + K[v]
      idx <- col_start:(col_start + n_terms - 1L)
      col_start <- col_start + n_terms

      x_raw <- x$X[, v]
      x_seq <- seq(min(x_raw), max(x_raw), length.out = 200)
      x_scaled <- if (isTRUE(x$scale)) {
        (x_seq - x$scale_params$center[v]) / x$scale_params$scale[v]
      } else {
        x_seq
      }

      B_v <- matrix(0, nrow = 200, ncol = n_terms)
      B_v[, 1] <- x_scaled
      for (j in seq_len(K[v])) {
        B_v[, j + 1L] <- cos(j * x_scaled)
      }

      f_hat <- as.vector(B_v %*% est[idx])
      f_hat <- f_hat - mean(f_hat)
      se_f <- sqrt(rowSums((B_v %*% vcov_mat[idx, idx, drop = FALSE]) * B_v))

      ylim_range <- range(c(f_hat - 1.96 * se_f, f_hat + 1.96 * se_f))
      graphics::plot(
        x_seq, f_hat, type = "l", col = "#0b4f8a", lwd = 2,
        ylim = ylim_range, xlab = var_names[v],
        ylab = paste0("Partial f(", var_names[v], ")"),
        main = paste0("Smooth Effect: ", var_names[v], " (K=", K[v], ")")
      )
      graphics::polygon(
        c(x_seq, rev(x_seq)),
        c(f_hat - 1.96 * se_f, rev(f_hat + 1.96 * se_f)),
        col = grDevices::rgb(0.12, 0.47, 0.71, 0.2), border = NA
      )
      graphics::abline(h = 0, lty = 2, col = "grey50")
      graphics::rug(x_raw)
    }
  } else if (which == "ci") {
    fsnblr_ci(x, plot = TRUE)
  } else if (which == "accuracy") {
    fsnblr_classification(x, plot = TRUE)
  }

  invisible(x)
}
