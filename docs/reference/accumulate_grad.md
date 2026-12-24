# Accumulate a gradient contribution into a parent node.

Handles the broadcasting adjoint: if `parent` was a 1x1 scalar broadcast
over a larger output, the incoming gradient must be summed across the
broadcast axes before accumulating. If shapes already match, the
gradient is added directly.

## Usage

``` r
accumulate_grad(parent, grad_delta, sign = 1)
```

## Arguments

- parent:

  A value object whose `$grad` field will be updated in place.

- grad_delta:

  The gradient contribution (matrix or scalar) to accumulate.

- sign:

  A multiplier (typically `+1` or `-1`).

## Value

Invisibly NULL; mutates `parent$grad`.

## Details

Used inside the `backward_fn` of every binary op to avoid copy-pasting
the same `if (is_scalar_matrix(...)) sum else direct` dance.
