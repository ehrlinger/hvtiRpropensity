# The AIC, SC and -2 log L of a fit and of its intercept-only model

The intercept-only model keeps the fit's offset and, without an
intercept, is the offset alone, as PROC LOGISTIC's is. A
[`stats::glm()`](https://rdrr.io/r/stats/glm.html) reports that model's
deviance itself. For
[`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html) and
[`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html) it is
computed from the response counts, which holds only with intercepts and
no offset; otherwise the intercept-only column is `NA`.

## Usage

``` r
.fit_statistics(model, n_parameters)
```

## Arguments

- model:

  Fitted model.

- n_parameters:

  Number of estimated parameters, intercepts included.

## Value

A data frame in the layout of PROC LOGISTIC's Model Fit Statistics.
