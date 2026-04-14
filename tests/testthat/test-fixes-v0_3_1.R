# Tests for bug fixes applied post-v0.3.0.
#
# Each test documents the exact bug it guards against, so when a regression
# reintroduces the behavior the failure message points straight at the story.

# --- log1p(-p) in binomial/bernoulli ------------------------------------------

test_that("loglik_bernoulli hessian computes through dual (was broken by log(val(1)-p))", {
  x <- c(1, 0, 1, 1, 0, 1, 0, 1)

  # Under the old code this path called log(val(1) - p) where p was a dual,
  # and dispatch to `-.value` hit as_matrix(dual) and errored out.
  # hessian() passes a list of duals; unpack inside.
  ll_fn <- function(params) {
    p <- sigmoid(params[[1]])
    loglik_bernoulli(p, x)
  }
  H <- hessian(ll_fn, list(val(0)))
  expect_true(is.finite(H[1, 1]))
  expect_equal(dim(H), c(1, 1))
  expect_true(H[1, 1] < 0)  # log-likelihood is concave in logit_p
})

test_that("loglik_binomial hessian computes through dual", {
  x <- c(3, 5, 2, 7, 4)
  n_trials <- 10

  ll_fn <- function(params) {
    p <- sigmoid(params[[1]])
    loglik_binomial(p, x, size = n_trials)
  }
  H <- hessian(ll_fn, list(val(0)))
  expect_true(is.finite(H[1, 1]))
  expect_true(H[1, 1] < 0)
})

test_that("loglik_bernoulli matches dbinom formula", {
  # Sanity-check that log1p(-p) rewrite preserves the numerical value.
  x <- c(1, 0, 1, 1, 0)
  p <- val(0.4)
  ll_femto <- get_data(loglik_bernoulli(p, x))
  ll_ref <- sum(dbinom(x, size = 1, prob = 0.4, log = TRUE))
  expect_equal(ll_femto, ll_ref)
})

# --- loglik_negbinom autodiff through r ---------------------------------------

test_that("loglik_negbinom gradient propagates through r", {
  # Old code called get_data(r) inside the lgamma sum, cutting off autodiff.
  x <- c(3, 1, 4, 1, 5, 9, 2, 6)
  r <- val(2)
  p <- val(0.3)

  ll <- loglik_negbinom(r, p, x)
  backward(ll)

  # Analytic dL/dr = sum(digamma(x + r)) - n * digamma(r) + n * log(p)
  n <- length(x)
  analytic <- sum(digamma(x + 2)) - n * digamma(2) + n * log(0.3)
  expect_equal(grad(r), analytic, tolerance = 1e-8)
})

test_that("loglik_negbinom numeric r still works", {
  # Non-autodiff path should continue to produce the right scalar value.
  x <- c(3, 1, 4)
  ll <- loglik_negbinom(r = 2, p = val(0.3), x = x)
  ll_ref <- sum(dnbinom(x, size = 2, prob = 0.3, log = TRUE))
  expect_equal(get_data(ll), ll_ref, tolerance = 1e-10)
})

# --- nobs threaded through fit() so BIC() works -------------------------------

test_that("BIC returns finite value when nobs is passed to fit()", {
  set.seed(1)
  x <- rnorm(50, mean = 2, sd = 1)

  result <- fit(
    function(mu, log_sigma) loglik_normal(mu, exp(log_sigma), x),
    params = c(mu = 0, log_sigma = 0),
    nobs = length(x)
  )

  expect_equal(nobs(result), 50)
  expect_true(is.finite(BIC(result)))
  expect_true(is.finite(AIC(result)))
})

test_that("BIC errors informatively when nobs is not set (stats::BIC needs it)", {
  # When fit() is called without nobs, logLik() omits the "nobs" attribute,
  # and stats::BIC.default errors with log(NULL). Document this so users who
  # forget the argument get a clear call-stack. (Passing nobs is the fix —
  # see the BIC-works test above.)
  set.seed(1)
  x <- rnorm(30)
  result <- fit(
    function(mu, log_sigma) loglik_normal(mu, exp(log_sigma), x),
    params = c(mu = 0, log_sigma = 0)
  )
  expect_error(BIC(result), "non-numeric")
  expect_null(nobs(result))
})

# --- log_safe gradient zeroed past the clamp ----------------------------------

test_that("log_safe.value returns zero gradient where x was clamped", {
  # Old code returned 1/eps at the clamp (~4.5e15), which corrupts optimizers.
  x <- val(c(1, 0.5, -1e-20, 2))  # third element is below eps
  out <- log_safe(x)
  backward(out)
  g <- as.vector(grad(x))

  expect_equal(g[1], 1 / 1)
  expect_equal(g[2], 1 / 0.5)
  expect_equal(g[3], 0)        # clamped: gradient suppressed
  expect_equal(g[4], 1 / 2)
})

# --- lrt() warns on negative statistic ----------------------------------------

test_that("lrt() warns when alt_ll < null_ll", {
  expect_warning(
    res <- lrt(null_model = -10, alt_model = -12, df = 1),
    "negative"
  )
  # With a negative statistic pchisq returns 1; guard against that silent pass.
  expect_equal(res$p.value, 1)
})

# --- accumulate_grad refactor preserves scalar-broadcast semantics ------------

test_that("scalar-broadcast gradients sum correctly after accumulate_grad refactor", {
  # y = a * x where a is scalar, x is 3-vector.
  # dL/da (with L = sum(y)) should be sum(x) = 1+2+3 = 6.
  a <- val(2)
  x <- val(c(1, 2, 3))
  y <- a * x
  L <- sum(y)
  backward(L)
  expect_equal(grad(a), 6)
  expect_equal(as.vector(grad(x)), c(2, 2, 2))
})

test_that("scalar-broadcast gradient under subtraction reduces with sign", {
  a <- val(5)
  x <- val(c(1, 2, 3))
  y <- a - x           # y_i = a - x_i
  L <- sum(y)          # L = 3a - sum(x)
  backward(L)
  expect_equal(grad(a), 3)
  expect_equal(as.vector(grad(x)), c(-1, -1, -1))
})

# --- Real profile likelihood (previously a quadratic approximation) -----------

test_that("profile_loglik returns real profile (not quadratic approx) after fit()", {
  set.seed(42)
  x <- rnorm(80, mean = 2, sd = 1.5)

  result <- fit(
    function(mu, log_sigma) loglik_normal(mu, exp(log_sigma), x),
    params = c(mu = 0, log_sigma = 0)
  )

  prof <- profile_loglik(result, "mu", n_points = 11)
  expect_false(isTRUE(prof$is_quadratic_approx))
  # Max of profile loglik should equal the joint MLE loglik (up to tolerance).
  expect_lte(max(prof$profile_loglik), prof$max_loglik + 1e-6)
  expect_gte(max(prof$profile_loglik), prof$max_loglik - 1e-4)
})
