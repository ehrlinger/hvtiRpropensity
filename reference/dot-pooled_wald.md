# Pooled Wald test across imputations (the D1 statistic)

Li, Raghunathan and Rubin's (1991) test that a set of coefficients is
zero, from each imputation's estimates and covariance. It is the test
SAS `PROC MIANALYZE` reports for a `TEST` statement with the `MULT`
option.

## Usage

``` r
.pooled_wald(estimates, covariances, index)
```

## Arguments

- estimates:

  List of coefficient vectors, one per imputation.

- covariances:

  List of covariance matrices, one per imputation.

- index:

  Positions of the coefficients tested.

## Value

A named numeric vector: `statistic` (an F statistic), `df`, `df_den` and
`p.value`.
