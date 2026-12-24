# Safe logarithm (handles zeros)

Computes log(x) with protection against log(0) = -Inf. Optionally clamps
input to a minimum value.

## Usage

``` r
log_safe(x, eps = .Machine$double.eps)
```

## Arguments

- x:

  A value object or numeric

- eps:

  Minimum value to clamp x to (default: .Machine\$double.eps)

## Value

log(max(x, eps))

## Details

This is useful when computing log-likelihoods where probabilities might
numerically become zero. Where `x > eps`, the gradient is the true
`1/x`. Where the clamp triggered (`x <= eps`), the gradient is zeroed
out rather than returning the explosive `1/eps` value — propagating a
huge gradient from a region where the primal is known to be wrong would
actively mislead the optimizer.
