# Re-optimize nuisance parameters with one parameter fixed at a grid of values.

Internal helper for `profile_loglik`. For each value in `grid`,
constructs a wrapped objective over the nuisance parameters, optimizes
via BFGS, and returns the maximized log-likelihood.

## Usage

``` r
profile_reoptimize(object, parm_idx, grid, ...)
```
