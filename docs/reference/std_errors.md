# Compute standard errors from Hessian

Extracts standard errors from the Hessian of a log-likelihood.
`SE(theta_i) = sqrt(diag(solve(I(theta))))` where `I = -H`.

## Usage

``` r
std_errors(hess, is_loglik = TRUE)
```

## Arguments

- hess:

  The Hessian matrix (from
  [`hessian()`](https://queelius.github.io/femtograd/reference/hessian.md))

- is_loglik:

  If TRUE, treats hess as Hessian of log-likelihood and uses -H⁻¹. If
  FALSE, uses H⁻¹ directly.

## Value

A numeric vector of standard errors
