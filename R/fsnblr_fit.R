#' Estimate FSNBLR Model Parameters
#'
#' Fits a multivariable Fourier Series Nonparametric Binary Logistic Regression
#' (FSNBLR) model via custom Newton-Raphson scoring or Iteratively Reweighted
#' Least Squares (IRLS) and returns an S3 object of class `"fsnblr"`.
#'
#' @param y A binary response vector (coded 0 or 1) of length N.
#' @param X A numeric matrix or data.frame of predictor variables (N x p).
#' @param K An integer vector of oscillation parameters for each predictor (length p).
#' @param method Estimation method: `"newton"` (default) or `"glm"`.
#' @param scale Logical; if TRUE (default), predictors are standardized prior to
#'   Fourier basis expansion.
#' @param max_iter Maximum number of Newton-Raphson iterations (default: 500).
#' @param tol Convergence tolerance on maximum absolute parameter change (default: 1e-6).
#' @param plot Logical; if TRUE, displays a plot of observed values vs. estimated probabilities.
#'
#' @return An S3 object of class `"fsnblr"` containing `coefficients`, `fitted.values`,
#'   `deviance`, `aic`, `logLik`, `hessian`, `vcov`, `y`, `X`, `X_fourier`, `K`,
#'   `scale`, `scale_params`, `method`, `nobs`, and `df.residual`.
#' @export
fsnblr_fit <- function(y, X, K, method = c("newton", "glm"),
                       scale = TRUE, max_iter = 500L, tol = 1e-6,
                       plot = TRUE) {
  method <- match.arg(method)
  cl <- match.call()

  y <- as.vector(y)
  X <- as.matrix(X)
  N <- length(y)

  if (!is.numeric(X)) {
    stop("The predictor matrix 'X' must be numeric.", call. = FALSE)
  }
  if (nrow(X) != N || !all(y %in% c(0, 1))) {
    stop("'y' must be a binary vector (0 or 1) with length equal to nrow(X).", call. = FALSE)
  }
  if (is.null(colnames(X))) {
    colnames(X) <- paste0("X", seq_len(ncol(X)))
  }

  X_fourier <- fourier_basis(X, K = K, scale = scale)
  scale_params <- attr(X_fourier, "scale_params")
  X_design <- cbind(Intercept = rep(1, N), X_fourier)
  k_cols <- ncol(X_design)

  if (method == "newton") {
    beta <- rep(0, k_cols)
    it <- 1L
    converged <- FALSE

    repeat {
      eta <- as.vector(X_design %*% beta)
      phix <- 1 / (1 + exp(-eta))
      phix <- pmax(pmin(phix, 1 - 1e-15), 1e-15)

      u <- as.vector(crossprod(X_design, y - phix))
      w <- phix * (1 - phix)
      H <- -crossprod(X_design, X_design * w)

      step <- tryCatch(
        solve(H, u),
        error = function(e) {
          stop("Observed Hessian matrix is singular; try scale = TRUE or smaller K.", call. = FALSE)
        }
      )

      beta_new <- beta - as.vector(step)
      if (max(abs(beta_new - beta)) < tol) {
        beta <- beta_new
        converged <- TRUE
        break
      }
      if (it >= max_iter) {
        beta <- beta_new
        break
      }
      beta <- beta_new
      it <- it + 1L
    }

    if (!converged) {
      warning("Newton-Raphson optimization did not converge within max_iter iterations.", call. = FALSE)
    }

    eta_final <- as.vector(X_design %*% beta)
    pix <- 1 / (1 + exp(-eta_final))
    pix <- pmax(pmin(pix, 1 - 1e-15), 1e-15)
    w_final <- pix * (1 - pix)
    H <- -crossprod(X_design, X_design * w_final)

    loglik_val <- sum(y * log(pix) + (1 - y) * log(1 - pix))
    deviance_val <- -2 * loglik_val
    vcov_mat <- solve(-H)
  } else {
    model <- stats::glm(y ~ X_fourier, family = stats::binomial(link = "logit"))
    beta <- as.numeric(stats::coef(model))
    pix <- as.numeric(stats::fitted(model))
    pix <- pmax(pmin(pix, 1 - 1e-15), 1e-15)
    loglik_val <- as.numeric(stats::logLik(model))
    deviance_val <- stats::deviance(model)
    vcov_mat <- stats::vcov(model)
    H <- -solve(vcov_mat)
  }

  names(beta) <- colnames(X_design)
  rownames(vcov_mat) <- colnames(vcov_mat) <- colnames(X_design)
  rownames(H) <- colnames(H) <- colnames(X_design)
  aic_val <- -2 * loglik_val + 2 * k_cols

  res <- structure(
    list(
      call = cl,
      coefficients = beta,
      fitted.values = pix,
      deviance = deviance_val,
      aic = aic_val,
      logLik = loglik_val,
      hessian = H,
      vcov = vcov_mat,
      y = y,
      X = X,
      X_fourier = X_fourier,
      K = as.integer(K),
      scale = scale,
      scale_params = scale_params,
      method = method,
      nobs = N,
      df.residual = N - k_cols
    ),
    class = "fsnblr"
  )

  if (isTRUE(plot)) {
    plot(res, which = "fitted")
  }

  return(res)
}
