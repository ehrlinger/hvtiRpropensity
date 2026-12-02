# The Hosmer-Lemeshow partition, as PROC LOGISTIC forms it

Patients are sorted by predicted probability and placed, a block of
equal probabilities at a time, into groups of about a tenth of the
cohort. A block joins the current group while the group holds fewer than
the target and half the block still fits; otherwise it starts the next
group. A last group no larger than half the target is merged into the
one before.

## Usage

``` r
.hosmer_lemeshow_partition(p, y)
```

## Arguments

- p:

  Predicted probability of the event.

- y:

  Event indicator, 0 or 1.

## Value

A data frame, one row per group.
