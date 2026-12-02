# Score test of the proportional-odds assumption

The test PROC LOGISTIC prints for a cumulative-logit model: the score
statistic, at the proportional-odds estimates, for the model that gives
each cumulative logit its own slopes, using that model's observed
information (the negative Hessian of its log-likelihood), as
`PROC LOGISTIC` does.

## Usage

``` r
.proportional_odds_test(model)
```

## Arguments

- model:

  A fitted [`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html)
  logit model.

## Value

A named numeric vector: `statistic`, `df` and `p.value`.
