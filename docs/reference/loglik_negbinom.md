# Negative binomial log-likelihood

Computes the log-likelihood for negative binomial (failures until r
successes). `L(r,p|x) = sum(lchoose(x+r-1, x) + r*log(p) + x*log(1-p))`

## Usage

``` r
loglik_negbinom(r, p, x)
```

## Arguments

- r:

  Number of successes parameter (value object or fixed positive)

- p:

  Success probability (value object), must be in (0,1)

- x:

  Integer vector of failure counts

## Value

A value object representing the log-likelihood
