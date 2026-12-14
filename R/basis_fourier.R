#' Construct Cosine Fourier Series Basis Matrix
#'
#' Constructs the expanded multivariable cosine Fourier series basis matrix
#' (without an intercept column) for arbitrary predictor dimensions, with
#' optional z-score standardization of continuous predictors.
#'
#' @param X A numeric matrix or data.frame containing predictor variables (N x p).
#' @param K An integer vector of positive oscillation parameters for each predictor (length p).
#' @param scale Logical; if TRUE (default), predictors are centered and scaled to
#'   zero mean and unit variance prior to basis expansion.
#' @param scale_params Optional list containing pre-computed `center` and `scale`
#'   vectors (used internally by `predict.fsnblr()` for out-of-sample data).
#'
#' @return An expanded design matrix C augmented with Fourier series terms, with
#'   attached `"scale_params"` and `"K"` attributes.
#' @export
fourier_basis <- function(X, K, scale = TRUE, scale_params = NULL) {
  X <- as.matrix(X)
  if (!is.numeric(X)) {
    stop("The predictor matrix 'X' must be numeric.", call. = FALSE)
  }

  N <- nrow(X)
  p <- ncol(X)

  if (length(K) != p || any(K < 1) || any(K != as.integer(K))) {
    stop("The vector 'K' must contain positive integers with length equal to ncol(X) (p).", call. = FALSE)
  }

  if (is.null(colnames(X))) {
    colnames(X) <- paste0("X", seq_len(p))
  }
  var_names <- colnames(X)

  # Standardize predictors if requested and store scaling parameters
  if (isTRUE(scale)) {
    if (is.null(scale_params)) {
      centers <- colMeans(X, na.rm = TRUE)
      scales <- apply(X, 2, stats::sd, na.rm = TRUE)
      scales[scales == 0 | is.na(scales)] <- 1
      scale_params <- list(center = centers, scale = scales)
    }
    X <- sweep(X, 2, scale_params$center, "-")
    X <- sweep(X, 2, scale_params$scale, "/")
  } else {
    scale_params <- NULL
  }

  total_cols <- p + sum(K)
  C <- matrix(0, nrow = N, ncol = total_cols)
  col_names <- character(total_cols)

  col_idx <- 1L
  for (v in seq_len(p)) {
    C[, col_idx] <- X[, v]
    col_names[col_idx] <- var_names[v]
    col_idx <- col_idx + 1L

    if (K[v] >= 1L) {
      for (j in seq_len(K[v])) {
        C[, col_idx] <- cos(j * X[, v])
        col_names[col_idx] <- paste0("cos(", j, "*", var_names[v], ")")
        col_idx <- col_idx + 1L
      }
    }
  }

  colnames(C) <- col_names
  attr(C, "scale_params") <- scale_params
  attr(C, "K") <- as.integer(K)
  return(C)
}
