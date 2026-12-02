# Analysed response of a fitted logistic model

Analysed response of a fitted logistic model

## Usage

``` r
.analysed_response(model)
```

## Arguments

- model:

  A fitted [`stats::glm()`](https://rdrr.io/r/stats/glm.html),
  [`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html) or
  [`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html).

## Value

A list: `y`, the analysed response as level positions (1 for the first
level), and `counts`, the number analysed at each level.
