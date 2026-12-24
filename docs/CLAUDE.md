# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working
with code in this repository.

## Project Overview

`femtograd` is an R package implementing automatic differentiation (AD)
via backpropagation using computational graphs. It’s inspired by
Karpathy’s micrograd but implemented in R using R6 classes. The focus is
on **pedagogy and modern statistics** rather than large-scale ML.

Key capabilities: - First-order gradients via reverse-mode AD
(backpropagation) - Second-order derivatives (Hessians) via
forward-over-reverse AD - Built-in log-likelihood functions for
exponential family distributions - MLE optimization with Newton-Raphson,
BFGS, L-BFGS - Statistical inference: standard errors, confidence
intervals, hypothesis tests - Bootstrap inference and profile likelihood

## Development Commands

``` r
devtools::document()          # Generate roxygen2 docs
devtools::test()              # Run all tests
devtools::test(filter="ops")  # Run single test file
covr::package_coverage()      # Check test coverage
pkgdown::build_site()         # Build documentation site
```

## Core Architecture

### Computational Graph (R/value.R, R/ops.R)

The package uses a DAG to represent mathematical expressions:

- **value**: R6 class representing nodes. Stores `data` (matrix), `grad`
  (matrix), `backward_fn`, `prev` (parents)
- **Operations**: S3 methods for differentiable ops (+, -, \*, /, ^,
  log, exp, sqrt, sin, cos, lgamma, digamma, sigmoid, etc.)
- **Graph traversal** (`R/util.R`):
  [`topological_sort()`](https://queelius.github.io/femtograd/reference/topological_sort.md)
  orders nodes for the reverse pass;
  [`backward()`](https://queelius.github.io/femtograd/reference/backward.md)
  invokes `backward_fn`s in reverse topological order

### Forward-Mode AD for Hessians (R/dual.R, R/hessian.R)

Second derivatives via forward-over-reverse mode: - **dual**: Stores
(primal, tangent) pairs for forward-mode AD - **hessian()**: Creates
dual numbers with value primals, runs forward pass to build tangent
graph, runs backward on tangent for d²f/dθⱼdθᵢ

### Statistical Infrastructure

| File                | Purpose                                                                                                                                                                                                                                                                                                                                                |
|---------------------|--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `R/distributions.R` | Log-likelihoods: normal, exponential, Poisson, binomial, gamma, beta, negbinom, Weibull, Pareto                                                                                                                                                                                                                                                        |
| `R/optimize.R`      | Optimizers: gradient_ascent/descent, newton_raphson, bfgs, lbfgs, find_mle                                                                                                                                                                                                                                                                             |
| `R/fit.R`           | [`fit()`](https://queelius.github.io/femtograd/reference/fit.md) returns femtofit with R generics (coef, vcov, confint, logLik, AIC, BIC, summary)                                                                                                                                                                                                     |
| `R/hypothesis.R`    | [`lrt()`](https://queelius.github.io/femtograd/reference/lrt.md) for LR tests, [`wald_test()`](https://queelius.github.io/femtograd/reference/wald_test.md) for Wald tests (hypothesize-compatible)                                                                                                                                                    |
| `R/profile.R`       | [`profile_loglik()`](https://queelius.github.io/femtograd/reference/profile_loglik.md), [`confint_profile()`](https://queelius.github.io/femtograd/reference/confint_profile.md) for profile-based CIs                                                                                                                                                 |
| `R/bootstrap.R`     | [`bootstrap_fit()`](https://queelius.github.io/femtograd/reference/bootstrap_fit.md) with percentile/basic/normal CIs                                                                                                                                                                                                                                  |
| `R/diagnostics.R`   | [`check_hessian()`](https://queelius.github.io/femtograd/reference/check_hessian.md), [`check_convergence()`](https://queelius.github.io/femtograd/reference/check_convergence.md), [`diagnostics()`](https://queelius.github.io/femtograd/reference/diagnostics.md), [`se_reliable()`](https://queelius.github.io/femtograd/reference/se_reliable.md) |
| `R/transforms.R`    | [`positive()`](https://queelius.github.io/femtograd/reference/positive.md), [`probability()`](https://queelius.github.io/femtograd/reference/probability.md), [`bounded()`](https://queelius.github.io/femtograd/reference/bounded.md) and inverse transforms                                                                                          |
| `R/stability.R`     | logsumexp, softmax, log_sigmoid, sigmoid_stable, safe log/div/exp                                                                                                                                                                                                                                                                                      |

## Key Design Principles

1.  **Pedagogy over performance**: Code is written for clarity, not
    speed
2.  **Statistics focus**: Designed for MLE, Hessians, and inference
    rather than deep learning
3.  **Base R generics**: Uses standard R generics for interoperability
4.  **Matrix representation**: All values are matrices internally (see
    DESIGN.md)
5.  **Lazy gradient computation**: Gradients only computed on
    [`backward()`](https://queelius.github.io/femtograd/reference/backward.md)
    call
6.  **Gradient accumulation**: Parent node gradients accumulate from
    multiple children

## Important Implementation Details

### Matrix Representation

All data is stored as matrices (see DESIGN.md for rationale):

``` r
val(5)           # 1×1 matrix internally
val(c(1,2,3))    # 3×1 column matrix internally
get_data(x)          # Returns scalar for 1×1 (drop=TRUE default)
get_data(x, drop=FALSE)  # Always returns matrix
```

### Broadcasting

Scalar (1×1) matrices broadcast over larger matrices:

``` r
a <- val(2)           # 1×1
x <- val(c(1,2,3))    # 3×1
y <- a * x            # 3×1: c(2,4,6)
backward(y)
grad(a)  # Scalar: sum of gradients = 6
grad(x)  # 3×1: c(2,2,2)
```

### Operator Dispatch

R dispatches S3 methods based on the first argument. femtograd handles
both orderings:

``` r
x <- val(5)
x * 2     # Works: dispatches to *.value
2 * x     # Also works: scalar converted to value internally
```

### Gradient Update Pattern

``` r
# WRONG: Creates new value, breaks graph
rate <- rate + lr * grad(rate)

# CORRECT: Update data in place
get_data(rate) <- get_data(rate) + lr * grad(rate)
```

### Finding MLE with Standard Errors (Recommended)

``` r
# Use log-parameterization for constrained parameters (e.g., sigma > 0)
result <- fit(
  function(mu, log_sigma) {
    sigma <- exp(log_sigma)
    loglik_normal(mu, sigma, data)
  },
  params = c(mu = 0, log_sigma = 0)
)

coef(result)      # Named parameter estimates
vcov(result)      # Variance-covariance matrix
confint(result)   # 95% confidence intervals
se(result)        # Standard errors
logLik(result)    # Log-likelihood (works with AIC/BIC)
summary(result)   # Full summary with z-values and p-values
```

### Hypothesis Testing

``` r
# Likelihood ratio test
lrt(null_model, alt_model, df = 1)

# Wald test on fitted model
wald_test(fitted_model, parm = "mu", null_value = 0)

# Access results
pval(test_result)
test_stat(test_result)
is_significant_at(test_result, alpha = 0.05)
```

### Bootstrap Inference

``` r
# loglik_maker pattern: function that takes data, returns loglik function
boot_result <- bootstrap_fit(
  loglik_maker = function(d) function(rate) loglik_exponential(rate, d),
  data = x,
  params = c(rate = 1),
  n_boot = 500
)
confint(boot_result, type = "percentile")
```

### Parameter Constraints

Use built-in transforms for constrained parameters:

``` r
# sigma > 0: use positive() or exp()
# 0 < p < 1: use probability() or sigmoid()
# a < x < b: use bounded(x, a, b)

result <- fit(
  function(mu, log_sigma) {
    sigma <- positive(log_sigma)  # or exp(log_sigma)
    loglik_normal(mu, sigma, data)
  },
  params = c(mu = 0, log_sigma = 0)
)
```

## Test Files

- `test-ops.R`: Arithmetic, transcendentals, activation functions
- `test-numerical-gradients.R`: Gradient validation via finite
  differences
- `test-math-ops.R`: lgamma, digamma, sin, cos, etc.
- `test-dual.R`: Forward-mode AD and dual number operations
- `test-hessian.R`: Hessian computation
- `test-distributions.R`: Log-likelihood functions
- `test-optimize.R`: Optimization and MLE routines
- `test-fit.R`: fit() function and femtofit class
- `test-hypothesis.R`: LR tests, Wald tests
- `test-profile.R`: Profile likelihood
- `test-bootstrap.R`: Bootstrap inference
- `test-diagnostics.R`: Model diagnostics
- `test-transforms.R`: Parameter transforms
- `test-stability.R`: Numerical stability utilities
- `test-analytical.R`: Known gradients/Hessians (power rule, chain rule,
  etc.)
- `test-value.R`: `value` R6 class internals (construction, matrix
  storage, graph assembly)

## Where to Look for Examples

- **Vignettes** (`vignettes/*.Rmd`) are the canonical worked examples:
  `getting-started`, `computational-graphs`, `inference`,
  `survival-analysis`, `architecture`. Read these before inventing new
  example code.
- **`DESIGN.md`** documents *why* values are always stored as matrices.
  Read before changing storage or broadcasting semantics.
- **`bench/benchmark_vs_dual.R`** compares reverse-mode (femtograd) vs
  forward-mode (`nabla`) timing. Not part of the test suite.
