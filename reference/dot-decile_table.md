# The decile table of the group's %deciles macro

Patients are ranked by predicted probability into `groups` groups as
`PROC RANK GROUPS= TIES=MEAN` ranks them, and each group's expected
events (the sum of its probabilities) are set against its observed
events. The p-value is the macro's `%CHISQGF`: a chi-square of observed
against expected events and non-events, whose square root is referred to
a t distribution on the group's size less one. The first row, `decile`
`NA`, is the whole cohort, as `PROC SUMMARY` prints it.

## Usage

``` r
.decile_table(p, y, groups = 10L)
```

## Arguments

- p:

  Predicted probability of the event.

- y:

  Event indicator, 0 or 1.

- groups:

  Number of groups.

## Value

A data frame.
