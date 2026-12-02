# Map a model's design columns to the effects they belong to

Reads the model frame the model stores, so the design is the one it was
fitted to, whichever imputation it came from.

## Usage

``` r
.design_effects(model)
```

## Arguments

- model:

  A fitted [`stats::glm()`](https://rdrr.io/r/stats/glm.html),
  [`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html) or
  [`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html) that
  kept its model frame.

## Value

A character vector named by design column: the effect (term label) each
column belongs to, `NA` for the intercept.
