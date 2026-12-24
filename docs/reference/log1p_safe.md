# Log1p with underflow protection (deprecated alias for log1p)

This is a thin alias for [`log1p()`](https://rdrr.io/r/base/Log.html),
kept only for backward compatibility.
[`log1p()`](https://rdrr.io/r/base/Log.html) already has `log1p.value`
and `log1p.dual` methods registered by femtograd, so it is numerically
stable and autodiff-aware on its own. Use
[`log1p()`](https://rdrr.io/r/base/Log.html) directly.

## Usage

``` r
log1p_safe(x)
```

## Arguments

- x:

  A value object, dual, or numeric.

## Value

`log1p(x)`.
