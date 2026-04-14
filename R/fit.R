#' Statistical model fitting with automatic differentiation
#'
#' This module provides the `fit()` function for maximum likelihood estimation
#' and the `femtofit` class for representing fitted models. The interface
#' follows standard R conventions, implementing base R generics like
#' `coef()`, `vcov()`, `confint()`, `logLik()`, etc.
#'
#' @name fitting
#' @importFrom stats coef confint vcov sd setNames
#' @importFrom graphics abline legend
NULL


#' Fit a model via maximum likelihood
#'
#' Finds the maximum likelihood estimates of parameters and returns a
#' fitted model object with standard errors, confidence intervals, and
#' other inference quantities computed automatically via autodiff.
#'
#' @param loglik A log-likelihood function. Can be specified in two ways:
#'   \itemize{
#'     \item Named arguments: `function(mu, sigma) loglik_normal(mu, sigma, x)`
#'     \item Single parameter argument: `function(p) loglik_normal(p$mu, p$sigma, x)`
#'   }
#'   The function should return a scalar value object.
#' @param params Named numeric vector of initial parameter values,
#'   e.g., `c(mu = 0, sigma = 1)`.
#' @param method Optimization method: "bfgs" (default), "lbfgs", "newton", or "gradient".
#' @param nobs Optional number of observations used in fitting. Setting this
#'   enables `BIC()` (which needs `nobs`) and is reported by `nobs(result)`.
#'   If omitted, `BIC()` returns `NA`.
#' @param predict_fn Optional prediction function. Should take arguments
#'   `(params, newdata)` where `params` is a named list of parameter values
#'   and `newdata` is the new data for prediction. If provided, enables
#'   use of `predict()` on the fitted model.
#' @param ... Additional arguments passed to the optimizer.
#'
#' @return A `femtofit` object containing:
#'   \itemize{
#'     \item Coefficient estimates (accessible via `coef()`)
#'     \item Variance-covariance matrix (accessible via `vcov()`)
#'     \item Log-likelihood value (accessible via `logLik()`)
#'     \item Standard errors, Hessian, convergence info
#'   }
#'
#' @examples
#' \dontrun{
#' # Generate data
#' set.seed(42)
#' x <- rnorm(100, mean = 5, sd = 2)
#'
#' # Fit using named arguments (recommended)
#' result <- fit(
#'   function(mu, sigma) loglik_normal(mu, sigma, x),
#'   params = c(mu = 0, sigma = 1)
#' )
#'
#' # Or using single parameter argument
#' result <- fit(
#'   function(p) loglik_normal(p$mu, p$sigma, x),
#'   params = c(mu = 0, sigma = 1)
#' )
#'
#' # Standard R generics work
#' coef(result)      # Parameter estimates
#' vcov(result)      # Variance-covariance matrix
#' confint(result)   # 95% confidence intervals
#' logLik(result)    # Log-likelihood (works with AIC/BIC)
#' AIC(result)       # Akaike information criterion
#' summary(result)   # Full summary with p-values
#' }
#'
#' @export
fit <- function(loglik, params, method = c("bfgs", "lbfgs", "newton", "gradient"),
                nobs = NULL, predict_fn = NULL, ...) {
  method <- match.arg(method)
  call <- match.call()

  # Ensure params are named
  if (is.null(names(params))) {
    names(params) <- paste0("p", seq_along(params))
  }
  param_names <- names(params)
  n <- length(params)

  # Analyze the loglik function signature
  fn_formals <- formals(loglik)
  fn_args <- names(fn_formals)

  # Determine how to call the function
  # Case 1: Function takes named arguments matching param names
  # Case 2: Function takes a single argument (list/params object)
  if (length(fn_args) >= n && all(param_names %in% fn_args)) {
    # Named arguments style: function(mu, sigma, ...)
    wrapped_fn <- function(val_list) {
      args <- setNames(val_list, param_names)
      do.call(loglik, args)
    }
  } else if (length(fn_args) >= 1) {
    # Single argument style: function(p) where p is a named list
    wrapped_fn <- function(val_list) {
      p <- setNames(val_list, param_names)
      loglik(p)
    }
  } else {
    stop("loglik function must accept either named arguments or a single parameter list")
  }

  # Convert initial params to list of value objects
  initial_vals <- lapply(as.list(params), val)

  # Run optimizer
  opt <- switch(method,
    "bfgs" = bfgs(wrapped_fn, initial_vals, maximize = TRUE, ...),
    "lbfgs" = lbfgs(wrapped_fn, initial_vals, maximize = TRUE, ...),
    "newton" = newton_raphson(wrapped_fn, initial_vals, maximize = TRUE, ...),
    "gradient" = gradient_ascent(wrapped_fn, initial_vals, maximize = TRUE, ...)
  )

  # Extract estimates
  estimate <- sapply(opt$params, get_data)
  names(estimate) <- param_names

  # Compute Hessian if not already computed (newton provides it)
  if (is.null(opt$hessian)) {
    final_vals <- lapply(as.list(estimate), val)
    H <- hessian(wrapped_fn, final_vals)
  } else {
    H <- opt$hessian
  }
  rownames(H) <- colnames(H) <- param_names

  # Compute variance-covariance matrix from Hessian
  # For log-likelihood, vcov = -H^{-1}

  vcov_mat <- tryCatch({
    solve(-H)
  }, error = function(e) {
    warning("Could not invert Hessian; standard errors unavailable")
    matrix(NA_real_, n, n, dimnames = list(param_names, param_names))
  })
  rownames(vcov_mat) <- colnames(vcov_mat) <- param_names

  # Create femtofit object. We stash wrapped_fn so that profile_loglik() can
  # re-optimize with one parameter frozen — i.e. compute actual profile
  # likelihoods rather than a quadratic approximation.
  fit_obj <- femtofit(
    coefficients = estimate,
    vcov = vcov_mat,
    loglik = opt$value,
    hessian = H,
    gradient = opt$gradient,
    converged = opt$converged,
    iterations = opt$iterations,
    nobs = nobs,
    call = call,
    predict_fn = predict_fn
  )
  fit_obj$wrapped_fn <- wrapped_fn
  fit_obj$method <- method
  fit_obj
}


#' Constructor for femtofit objects
#'
#' Creates a fitted model object from MLE results. This is primarily
#' an internal constructor; users typically obtain femtofit objects
#' from the `fit()` function.
#'
#' @param coefficients Named numeric vector of parameter estimates.
#' @param vcov Variance-covariance matrix (named).
#' @param loglik Log-likelihood value at the MLE.
#' @param hessian Hessian matrix at the MLE.
#' @param gradient Gradient vector at the MLE (should be near zero).
#' @param converged Logical indicating convergence.
#' @param iterations Number of iterations performed.
#' @param nobs Number of observations (optional).
#' @param call The original function call (optional).
#' @param predict_fn Optional prediction function (optional).
#'
#' @return A `femtofit` object.
#'
#' @export
femtofit <- function(coefficients, vcov, loglik, hessian = NULL,
                     gradient = NULL, converged = TRUE, iterations = NA_integer_,
                     nobs = NULL, call = NULL, predict_fn = NULL) {
  structure(
    list(
      coefficients = coefficients,
      vcov = vcov,
      loglik = loglik,
      hessian = hessian,
      gradient = gradient,
      converged = converged,
      iterations = iterations,
      nobs = nobs,
      call = call,
      predict_fn = predict_fn
    ),
    class = "femtofit"
  )
}


#' @describeIn femtofit Extract coefficient estimates
#' @param object A `femtofit` object.
#' @param ... Additional arguments (ignored).
#' @export
coef.femtofit <- function(object, ...) {
  object$coefficients
}


#' @describeIn femtofit Extract variance-covariance matrix
#' @export
vcov.femtofit <- function(object, ...) {
  object$vcov
}


#' @describeIn femtofit Compute confidence intervals
#' @param parm Parameter names or indices (default: all parameters).
#' @param level Confidence level (default: 0.95).
#' @importFrom stats qnorm
#' @export
confint.femtofit <- function(object, parm, level = 0.95, ...) {
  cf <- coef(object)
  ses <- sqrt(diag(vcov(object)))

  a <- (1 - level) / 2
  z <- qnorm(1 - a)

  ci <- cbind(cf - z * ses, cf + z * ses)
  colnames(ci) <- format_percent(c(a, 1 - a))

  if (!missing(parm)) {
    ci <- ci[parm, , drop = FALSE]
  }

  ci
}


#' @describeIn femtofit Extract log-likelihood (enables AIC/BIC)
#' @export
logLik.femtofit <- function(object, ...) {
  ll <- object$loglik
  attr(ll, "df") <- length(coef(object))
  if (!is.null(object$nobs)) {
    attr(ll, "nobs") <- object$nobs
  }
  class(ll) <- "logLik"
  ll
}


#' @describeIn femtofit Number of observations
#' @importFrom stats nobs
#' @export
nobs.femtofit <- function(object, ...) {
  object$nobs
}


#' @describeIn femtofit Print fitted model
#' @param x A `femtofit` object.
#' @export
print.femtofit <- function(x, ...) {
  cat("femtofit: Maximum Likelihood Estimation\n\n")

  cat("Coefficients:\n")
  print(coef(x))

  cat("\nLog-likelihood:", format(x$loglik, digits = 4), "\n")

  if (!x$converged) {
    cat("Warning: optimization did not converge\n")
  }

  invisible(x)
}


#' @describeIn femtofit Summary of fitted model
#' @export
summary.femtofit <- function(object, ...) {
  cf <- coef(object)
  se <- sqrt(diag(vcov(object)))
  z <- cf / se
  p <- 2 * pnorm(-abs(z))

  coef_table <- cbind(
    Estimate = cf,
    `Std. Error` = se,
    `z value` = z,
    `Pr(>|z|)` = p
  )

  structure(
    list(
      call = object$call,
      coefficients = coef_table,
      loglik = object$loglik,
      aic = AIC(object),
      bic = if (!is.null(object$nobs)) BIC(object) else NA_real_,
      converged = object$converged,
      iterations = object$iterations
    ),
    class = "summary.femtofit"
  )
}


#' @describeIn femtofit Print summary
#' @importFrom stats printCoefmat pnorm AIC BIC
#' @export
print.summary.femtofit <- function(x, ...) {
  cat("femtofit: Maximum Likelihood Estimation\n")

  if (!is.null(x$call)) {
    cat("\nCall:\n")
    print(x$call)
  }

  cat("\nCoefficients:\n")
  printCoefmat(x$coefficients, P.values = TRUE, has.Pvalue = TRUE,
               signif.stars = TRUE, na.print = "NA")

  cat("\n---\n")
  cat("Log-likelihood:", format(x$loglik, digits = 4))
  cat("    AIC:", format(x$aic, digits = 4))
  if (!is.na(x$bic)) {
    cat("    BIC:", format(x$bic, digits = 4))
  }
  cat("\n")

  if (x$converged) {
    cat("Converged in", x$iterations, "iterations\n")
  } else {
    cat("Warning: Did not converge after", x$iterations, "iterations\n")
  }

  invisible(x)
}


#' Standard errors from a fitted model
#'
#' Extracts standard errors of coefficient estimates.
#'
#' @param object A `femtofit` object.
#' @param ... Additional arguments (ignored).
#'
#' @return Named numeric vector of standard errors.
#'
#' @export
se <- function(object, ...) {
  UseMethod("se")
}


#' @describeIn se Standard errors for femtofit
#' @export
se.femtofit <- function(object, ...) {
  ses <- sqrt(diag(vcov(object)))
  names(ses) <- names(coef(object))
  ses
}


#' Observed Fisher information matrix
#'
#' Returns the observed Fisher information matrix, which is the
#' negative Hessian of the log-likelihood at the MLE.
#'
#' @param object A fitted model object.
#' @param ... Additional arguments.
#'
#' @return The observed information matrix.
#'
#' @export
observed_info <- function(object, ...) {
  UseMethod("observed_info")
}


#' @describeIn observed_info Observed information for femtofit
#' @export
observed_info.femtofit <- function(object, ...) {
  -object$hessian
}


#' Predictions from a fitted model
#'
#' Generate predictions from a `femtofit` object using the prediction
#' function supplied at fit time.
#'
#' @param object A `femtofit` object.
#' @param newdata New data for prediction. The format depends on the
#'   prediction function provided to `fit()`.
#' @param ... Additional arguments passed to the prediction function.
#'
#' @return Predictions, as returned by the prediction function.
#'
#' @details
#' For `predict()` to work, a `predict_fn` must have been provided
#' when calling `fit()`. The prediction function should have signature
#' `function(params, newdata, ...)` where `params` is a named list
#' of parameter values.
#'
#' @examples
#' \dontrun{
#' # Linear regression example
#' x <- 1:10
#' y <- 2 + 3*x + rnorm(10, sd = 0.5)
#'
#' # Fit with prediction function
#' result <- fit(
#'   function(a, b, log_sigma) {
#'     sigma <- exp(log_sigma)
#'     predicted <- a + b * x
#'     loglik_normal(predicted, sigma, y)
#'   },
#'   params = c(a = 0, b = 1, log_sigma = 0),
#'   predict_fn = function(params, newdata) {
#'     params$a + params$b * newdata
#'   }
#' )
#'
#' # Predict for new x values
#' predict(result, newdata = c(11, 12, 13))
#' }
#'
#' @export
predict.femtofit <- function(object, newdata, ...) {
  if (is.null(object$predict_fn)) {
    stop("No prediction function available. ",
         "Supply predict_fn to fit() to enable predictions.")
  }

  # Convert coefficients to named list
  params <- as.list(coef(object))

  object$predict_fn(params, newdata, ...)
}


# Helper function to format percentages for confint column names
format_percent <- function(x) {
  paste0(format(100 * x, trim = TRUE, scientific = FALSE), "%")
}


#' Compare multiple fitted models
#'
#' Creates a comparison table of AIC, BIC, and other statistics for
#' multiple fitted models. Useful for model selection.
#'
#' @param ... One or more `femtofit` objects to compare.
#' @param names Optional character vector of model names. If not provided,
#'   names are extracted from the call or generated automatically.
#'
#' @return A data.frame with columns for each model's statistics,
#'   including log-likelihood, AIC, BIC, delta AIC, and AIC weights.
#'
#' @details
#' Models are ranked by AIC. Delta AIC is calculated relative to the
#' best model (lowest AIC). AIC weights represent the relative likelihood
#' that each model is the best, assuming one of the models is true.
#'
#' @examples
#' \dontrun{
#' # Fit competing models
#' m1 <- fit(function(mu) loglik_normal(mu, 1, x), c(mu = 0))
#' m2 <- fit(function(mu, sigma) loglik_normal(mu, sigma, x), c(mu = 0, sigma = 1))
#'
#' # Compare models
#' compare(m1, m2, names = c("Fixed sigma", "Free sigma"))
#' }
#'
#' @seealso \code{\link{anova.femtofit}} for likelihood ratio tests
#' @export
compare <- function(..., names = NULL) {
  models <- list(...)

  if (length(models) == 0) {
    stop("At least one model must be provided")
  }

  # Validate all models are femtofit
  for (i in seq_along(models)) {
    if (!inherits(models[[i]], "femtofit")) {
      stop("All arguments must be femtofit objects")
    }
  }

  # Extract model names
  if (is.null(names)) {
    call_args <- as.list(match.call())[-1]
    call_args$names <- NULL
    names <- sapply(call_args, deparse)
    if (length(names) != length(models)) {
      names <- paste0("Model ", seq_along(models))
    }
  }

  # Extract statistics
  n_models <- length(models)
  df <- sapply(models, function(m) length(coef(m)))
  loglik <- sapply(models, function(m) m$loglik)
  aic <- sapply(models, AIC)
  bic <- sapply(models, function(m) {
    if (!is.null(m$nobs)) BIC(m) else NA_real_
  })

  # Compute delta AIC and weights
  min_aic <- min(aic)
  delta_aic <- aic - min_aic
  aic_weights <- exp(-0.5 * delta_aic) / sum(exp(-0.5 * delta_aic))

  # Create result table
  result <- data.frame(
    Model = names,
    df = df,
    logLik = loglik,
    AIC = aic,
    BIC = bic,
    dAIC = delta_aic,
    weight = aic_weights,
    stringsAsFactors = FALSE
  )

  # Sort by AIC
  result <- result[order(result$AIC), ]
  rownames(result) <- NULL

  class(result) <- c("model_comparison", "data.frame")
  result
}


#' Print model comparison
#'
#' @param x A `model_comparison` object from [compare()].
#' @param digits Number of digits for rounding.
#' @param ... Additional arguments (ignored).
#'
#' @export
print.model_comparison <- function(x, digits = 2, ...) {
  cat("Model Comparison (ranked by AIC)\n\n")

  # Format for printing
  x_print <- x
  x_print$logLik <- round(x_print$logLik, digits)
  x_print$AIC <- round(x_print$AIC, digits)
  x_print$BIC <- round(x_print$BIC, digits)
  x_print$dAIC <- round(x_print$dAIC, digits)
  x_print$weight <- round(x_print$weight, 3)

  print.data.frame(x_print, row.names = FALSE)
  invisible(x)
}


#' Analysis of variance for femtofit models
#'
#' Performs likelihood ratio tests comparing nested models.
#' When given a single model, reports the log-likelihood and degrees of freedom.
#' When given multiple models, performs sequential likelihood ratio tests.
#'
#' @param object A `femtofit` object.
#' @param ... Additional `femtofit` objects to compare (must be nested).
#'
#' @return An `anova.femtofit` object containing the comparison table.
#'
#' @details
#' Models should be provided in order from simplest (fewest parameters) to
#' most complex. The likelihood ratio test compares each model to the
#' previous one.
#'
#' @examples
#' \dontrun{
#' # Compare nested models
#' m1 <- fit(function(mu) loglik_normal(mu, 1, x), c(mu = 0))
#' m2 <- fit(function(mu, sigma) loglik_normal(mu, sigma, x), c(mu = 0, sigma = 1))
#'
#' anova(m1, m2)  # LRT comparing m1 vs m2
#' }
#'
#' @seealso \code{\link{compare}} for AIC-based comparison,
#'   \code{\link{lrt}} for explicit likelihood ratio tests
#' @export
anova.femtofit <- function(object, ...) {
  models <- c(list(object), list(...))
  n_models <- length(models)

  # Extract statistics
  df <- sapply(models, function(m) length(coef(m)))
  loglik <- sapply(models, function(m) m$loglik)

  if (n_models == 1) {
    # Single model: just report stats
    result <- data.frame(
      Df = df,
      logLik = loglik,
      stringsAsFactors = FALSE
    )
    rownames(result) <- deparse(substitute(object))
  } else {
    # Multiple models: compute LRT
    names <- c(deparse(substitute(object)),
               sapply(substitute(list(...))[-1], deparse))
    if (length(names) != n_models) {
      names <- paste0("Model ", seq_len(n_models))
    }

    # Ensure models are ordered by df
    ord <- order(df)
    models <- models[ord]
    df <- df[ord]
    loglik <- loglik[ord]
    names <- names[ord]

    # Compute differences
    df_diff <- c(NA, diff(df))
    loglik_diff <- c(NA, diff(loglik))
    chisq <- 2 * loglik_diff
    pval <- pchisq(chisq, df = df_diff, lower.tail = FALSE)

    result <- data.frame(
      Df = df,
      logLik = loglik,
      `Df diff` = df_diff,
      Chisq = chisq,
      `Pr(>Chisq)` = pval,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    rownames(result) <- names
  }

  class(result) <- c("anova.femtofit", "data.frame")
  attr(result, "heading") <- "Analysis of Deviance Table (Likelihood Ratio Tests)"
  result
}


#' Print anova table for femtofit
#'
#' @param x An `anova.femtofit` object from [anova.femtofit()].
#' @param digits Number of significant digits for printing.
#' @param ... Additional arguments (ignored).
#'
#' @importFrom stats printCoefmat pchisq
#' @export
print.anova.femtofit <- function(x, digits = 4, ...) {
  cat(attr(x, "heading"), "\n\n")

  # Format for printing
  x_print <- as.matrix(x)
  if ("Pr(>Chisq)" %in% colnames(x)) {
    printCoefmat(x_print, digits = digits, P.values = TRUE,
                 has.Pvalue = TRUE, na.print = "", cs.ind = 1:2)
  } else {
    print.data.frame(x, digits = digits)
  }
  invisible(x)
}
