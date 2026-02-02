# Tests for fit() function and femtofit class

# Helper: Normal log-likelihood with log(sigma) parameterization
# This is the standard approach for constrained positive parameters
loglik_normal_logsig <- function(mu, log_sigma, x) {
  sigma <- exp(log_sigma)
  loglik_normal(mu, sigma, x)
}

test_that("fit() works with named arguments style", {
  set.seed(42)
  x <- rnorm(100, mean = 5, sd = 2)

  # Use log(sigma) parameterization to keep sigma > 0
  result <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0)  # log(1) = 0
  )

  expect_s3_class(result, "femtofit")
  expect_true(result$converged)

  # Check estimates are close to true values
  expect_equal(unname(coef(result)["mu"]), mean(x), tolerance = 0.2)
  expect_equal(unname(exp(coef(result)["log_sigma"])), sd(x), tolerance = 0.3)
})


test_that("fit() works with single parameter argument style", {
  set.seed(42)
  x <- rnorm(100, mean = 5, sd = 2)

  result <- fit(
    function(p) loglik_normal_logsig(p$mu, p$log_sigma, x),
    params = c(mu = 0, log_sigma = 0)
  )

  expect_s3_class(result, "femtofit")
  expect_true(result$converged)

  # Check estimates
  expect_equal(unname(coef(result)["mu"]), mean(x), tolerance = 0.2)
})


test_that("fit() works with different optimization methods", {
  set.seed(123)
  x <- rexp(50, rate = 2)

  # BFGS (default)
  result_bfgs <- fit(
    function(rate) loglik_exponential(rate, x),
    params = c(rate = 1),
    method = "bfgs"
  )
  expect_true(result_bfgs$converged)

  # L-BFGS
  result_lbfgs <- fit(
    function(rate) loglik_exponential(rate, x),
    params = c(rate = 1),
    method = "lbfgs"
  )
  expect_true(result_lbfgs$converged)

  # Newton-Raphson
  result_newton <- fit(
    function(rate) loglik_exponential(rate, x),
    params = c(rate = 1),
    method = "newton"
  )
  expect_true(result_newton$converged)

  # All should give similar estimates
  expect_equal(coef(result_bfgs), coef(result_lbfgs), tolerance = 0.01)
  expect_equal(coef(result_bfgs), coef(result_newton), tolerance = 0.01)
})


test_that("coef() returns named vector", {
  set.seed(42)
  x <- rnorm(50, mean = 3, sd = 1)

  result <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0)
  )

  cf <- coef(result)
  expect_type(cf, "double")
  expect_named(cf, c("mu", "log_sigma"))
})


test_that("vcov() returns named matrix", {
  set.seed(42)
  x <- rnorm(50, mean = 3, sd = 1)

  result <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0)
  )

  V <- vcov(result)
  expect_true(is.matrix(V))
  expect_equal(dim(V), c(2, 2))
  expect_equal(rownames(V), c("mu", "log_sigma"))
  expect_equal(colnames(V), c("mu", "log_sigma"))

  # Should be symmetric
  expect_equal(V, t(V))

  # Should be positive definite (for a well-identified model)
  expect_true(all(eigen(V)$values > 0))
})


test_that("confint() returns confidence intervals", {
  set.seed(42)
  x <- rnorm(100, mean = 5, sd = 2)

  result <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0)
  )

  # Default 95% CI
  ci <- confint(result)
  expect_true(is.matrix(ci))
  expect_equal(dim(ci), c(2, 2))
  expect_equal(rownames(ci), c("mu", "log_sigma"))

  # Lower < estimate < upper
  expect_true(all(ci[, 1] < coef(result)))
  expect_true(all(coef(result) < ci[, 2]))

  # 90% CI should be narrower
  ci90 <- confint(result, level = 0.90)
  expect_true(all((ci90[, 2] - ci90[, 1]) < (ci[, 2] - ci[, 1])))

  # Subset by parameter name
  ci_mu <- confint(result, parm = "mu")
  expect_equal(nrow(ci_mu), 1)
  expect_equal(rownames(ci_mu), "mu")
})


test_that("logLik() returns proper logLik object", {
  set.seed(42)
  x <- rnorm(50, mean = 3, sd = 1)

  result <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0)
  )

  ll <- logLik(result)
  expect_s3_class(ll, "logLik")
  expect_equal(attr(ll, "df"), 2)  # 2 parameters
})


test_that("AIC() and BIC() work via logLik()", {
  set.seed(42)
  x <- rnorm(50, mean = 3, sd = 1)

  result <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0)
  )

  # AIC should work
  aic_val <- AIC(result)
  expect_type(aic_val, "double")
  expect_true(is.finite(aic_val))

  # AIC = -2 * loglik + 2 * k
  expected_aic <- -2 * result$loglik + 2 * 2
  expect_equal(aic_val, expected_aic)
})


test_that("se() returns standard errors", {
  set.seed(42)
  x <- rnorm(100, mean = 5, sd = 2)

  result <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0)
  )

  ses <- se(result)
  expect_type(ses, "double")
  expect_named(ses, c("mu", "log_sigma"))
  expect_true(all(ses > 0))

  # SE should equal sqrt(diag(vcov))
  expect_equal(ses, sqrt(diag(vcov(result))))
})


test_that("summary() produces coefficient table", {
  set.seed(42)
  x <- rnorm(50, mean = 3, sd = 1)

  result <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0)
  )

  s <- summary(result)
  expect_s3_class(s, "summary.femtofit")

  # Coefficient table
  expect_true(is.matrix(s$coefficients))
  expect_equal(colnames(s$coefficients),
               c("Estimate", "Std. Error", "z value", "Pr(>|z|)"))
  expect_equal(rownames(s$coefficients), c("mu", "log_sigma"))

  # Other components
  expect_equal(s$loglik, result$loglik)
  expect_true(is.finite(s$aic))
})


test_that("print methods work without error", {
  set.seed(42)
  x <- rnorm(50, mean = 3, sd = 1)

  result <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0)
  )

  # print.femtofit
  expect_output(print(result), "femtofit")
  expect_output(print(result), "Coefficients")

  # print.summary.femtofit
  expect_output(print(summary(result)), "femtofit")
  expect_output(print(summary(result)), "Log-likelihood")
  expect_output(print(summary(result)), "AIC")
})


test_that("observed_info() returns negative Hessian", {
  set.seed(42)
  x <- rnorm(50, mean = 3, sd = 1)

  result <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0)
  )

  info <- observed_info(result)
  expect_true(is.matrix(info))
  expect_equal(dim(info), c(2, 2))

  # Should be negative of Hessian
  expect_equal(info, -result$hessian)

  # Should be positive definite (at MLE of well-identified model)
  expect_true(all(eigen(info)$values > 0))
})


test_that("fit() works with Poisson distribution", {
  set.seed(42)
  x <- rpois(100, lambda = 3.5)

  result <- fit(
    function(lambda) loglik_poisson(lambda, x),
    params = c(lambda = 1)
  )

  expect_true(result$converged)
  expect_equal(unname(coef(result)["lambda"]), mean(x), tolerance = 0.1)
})


test_that("fit() works with exponential distribution", {
  set.seed(42)
  x <- rexp(100, rate = 2.5)

  result <- fit(
    function(rate) loglik_exponential(rate, x),
    params = c(rate = 1)
  )

  expect_true(result$converged)
  # MLE for exponential rate is 1/mean
  expect_equal(unname(coef(result)["rate"]), 1/mean(x), tolerance = 0.15)
})


test_that("fit() handles unnamed params by generating names", {
  set.seed(42)
  x <- rexp(50, rate = 2)

  result <- fit(
    function(p) loglik_exponential(p$p1, x),
    params = c(1)  # No names
  )

  expect_named(coef(result), "p1")
})


test_that("femtofit stores the original call", {
  set.seed(42)
  x <- rnorm(50, mean = 3, sd = 1)

  result <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0)
  )

  expect_false(is.null(result$call))
})


test_that("fit() produces reasonable standard errors", {
  set.seed(42)
  n <- 200
  true_mu <- 5
  true_sigma <- 2
  x <- rnorm(n, mean = true_mu, sd = true_sigma)

  result <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0)
  )

  # Theoretical SE for mu: sigma / sqrt(n)
  theoretical_se_mu <- true_sigma / sqrt(n)

  # Estimated SE should be in the right ballpark
  expect_equal(unname(se(result)["mu"]), theoretical_se_mu, tolerance = 0.05)

  # True value should be within 2 SEs of estimate (most of the time)
  expect_true(abs(coef(result)["mu"] - true_mu) < 2.5 * se(result)["mu"])
})


# --- predict.femtofit tests ---

test_that("predict() works with simple example", {
  set.seed(42)
  x <- rnorm(100, mean = 5, sd = 2)

  # Simple normal MLE with prediction function
  result <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0),
    predict_fn = function(params, newdata) {
      # For normal distribution, "prediction" is just the mean
      rep(params$mu, length(newdata))
    }
  )

  # Predict for new data indices
  preds <- predict(result, newdata = 1:5)

  expect_type(preds, "double")
  expect_length(preds, 5)

  # All predictions should equal the estimated mean
  expect_equal(preds, rep(coef(result)["mu"], 5), ignore_attr = TRUE)
})


test_that("predict() errors without predict_fn", {
  set.seed(42)
  x <- rexp(50, rate = 2)

  result <- fit(
    function(rate) loglik_exponential(rate, x),
    params = c(rate = 1)
    # No predict_fn provided
  )

  expect_error(
    predict(result, newdata = 1:5),
    "No prediction function available"
  )
})


test_that("predict() passes additional arguments to predict_fn", {
  set.seed(42)
  x <- rnorm(100, mean = 5, sd = 2)

  result <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0),
    predict_fn = function(params, newdata, type = "mean") {
      if (type == "mean") {
        return(rep(params$mu, length(newdata)))
      } else if (type == "variance") {
        return(rep(exp(params$log_sigma)^2, length(newdata)))
      }
    }
  )

  # Default type (mean)
  preds1 <- predict(result, newdata = c(1, 2))
  expect_length(preds1, 2)

  # Custom type (variance)
  preds2 <- predict(result, newdata = c(1, 2), type = "variance")
  expect_length(preds2, 2)
  expect_false(identical(preds1, preds2))
})


test_that("predict_fn is stored in femtofit object", {
  set.seed(42)
  x <- rnorm(50, mean = 3, sd = 1)

  my_predict <- function(params, newdata) params$mu

  result <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0),
    predict_fn = my_predict
  )

  expect_false(is.null(result$predict_fn))
  expect_true(is.function(result$predict_fn))
})


# --- Model comparison tests ---

test_that("compare() works with multiple models", {
  set.seed(42)
  x <- rnorm(100, mean = 5, sd = 2)

  # Fit two models with different complexity
  m1 <- fit(
    function(mu) loglik_normal(mu, 2, x),  # Fixed sigma
    params = c(mu = 0)
  )

  m2 <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0)
  )

  # Compare models
  comp <- compare(m1, m2)

  expect_s3_class(comp, "model_comparison")
  expect_s3_class(comp, "data.frame")
  expect_equal(nrow(comp), 2)
  expect_true("AIC" %in% names(comp))
  expect_true("dAIC" %in% names(comp))
  expect_true("weight" %in% names(comp))

  # Best model (lowest AIC) should have dAIC = 0
  expect_equal(comp$dAIC[1], 0)

  # Weights should sum to 1
  expect_equal(sum(comp$weight), 1)
})


test_that("compare() accepts custom names", {
  set.seed(42)
  x <- rexp(50, rate = 2)

  # Use log-reparameterization to avoid NaN when optimizer tries negative rates
  m1 <- fit(function(log_rate) loglik_exponential(exp(log_rate), x), c(log_rate = 0))
  m2 <- fit(function(log_rate) loglik_exponential(exp(log_rate), x), c(log_rate = log(2)))

  comp <- compare(m1, m2, names = c("Init 1", "Init 2"))

  expect_true("Init 1" %in% comp$Model)
  expect_true("Init 2" %in% comp$Model)
})


test_that("compare() orders by AIC", {
  set.seed(42)
  x <- rnorm(100, mean = 5, sd = 2)

  # m2 has more parameters, likely higher AIC
  m1 <- fit(
    function(mu) loglik_normal(mu, 2, x),
    params = c(mu = 0)
  )

  m2 <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0)
  )

  comp <- compare(m1, m2)

  # Should be sorted by AIC
  expect_true(comp$AIC[1] <= comp$AIC[2])
})


test_that("compare() errors with no models", {
  expect_error(compare(), "At least one model")
})


test_that("compare() errors with non-femtofit objects", {
  expect_error(compare(lm(1:10 ~ 1)), "femtofit objects")
})


test_that("anova.femtofit() works with single model", {
  set.seed(42)
  x <- rnorm(50, mean = 3, sd = 1)

  result <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0)
  )

  aov <- anova(result)

  expect_s3_class(aov, "anova.femtofit")
  expect_equal(nrow(aov), 1)
  expect_true("Df" %in% names(aov))
  expect_true("logLik" %in% names(aov))
})


test_that("anova.femtofit() performs LRT with multiple models", {
  set.seed(42)
  x <- rnorm(100, mean = 5, sd = 2)

  # Nested models
  m1 <- fit(
    function(mu) loglik_normal(mu, 2, x),
    params = c(mu = 0)
  )

  m2 <- fit(
    function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
    params = c(mu = 0, log_sigma = 0)
  )

  aov <- anova(m1, m2)

  expect_s3_class(aov, "anova.femtofit")
  expect_equal(nrow(aov), 2)
  expect_true("Chisq" %in% names(aov))
  expect_true("Pr(>Chisq)" %in% names(aov))

  # First model should have NA for comparison stats
  expect_true(is.na(aov$Chisq[1]))

  # Chi-sq should be positive (more complex model has higher LL)
  expect_true(aov$Chisq[2] > 0 || is.na(aov$Chisq[2]))
})


test_that("print.model_comparison works", {
  set.seed(42)
  x <- rexp(50, rate = 2)

  # Use log-reparameterization to avoid NaN when optimizer tries negative rates
  m1 <- fit(function(log_rate) loglik_exponential(exp(log_rate), x), c(log_rate = 0))
  m2 <- fit(function(log_rate) loglik_exponential(exp(log_rate), x), c(log_rate = log(2)))

  comp <- compare(m1, m2)

  expect_output(print(comp), "Model Comparison")
  expect_output(print(comp), "AIC")
})


test_that("print.anova.femtofit works", {
  set.seed(42)
  x <- rnorm(100, mean = 5, sd = 2)

  m1 <- fit(function(mu) loglik_normal(mu, 2, x), c(mu = 0))
  m2 <- fit(function(mu, log_sigma) loglik_normal_logsig(mu, log_sigma, x),
            c(mu = 0, log_sigma = 0))

  aov <- anova(m1, m2)

  expect_output(print(aov), "Analysis of Deviance")
})
