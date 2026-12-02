# Concordance of a score with an ordered response

Every pair of patients with different responses is concordant when the
one with the higher response has the higher score, discordant when it
has the lower score, and tied otherwise. These are the counts behind
PROC LOGISTIC's Association of Predicted Probabilities and Observed
Responses, computed exactly, as SAS does with `BINWIDTH=0`. By default
SAS first rounds the probabilities into bins 0.002 wide, which moves its
`c` in about the third decimal.

## Usage

``` r
.concordance(score, y)
```

## Arguments

- score:

  Numeric score, larger meaning a higher response is predicted.

- y:

  Response as level positions.

## Value

A one-row data frame.
