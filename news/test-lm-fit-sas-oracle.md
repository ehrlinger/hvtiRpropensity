* `fit_logistic()`'s proportional-odds score test now uses the observed
  information, as SAS `PROC LOGISTIC` does. 0.2.5 used the expected
  information, which gives a different statistic: 0.00570 against SAS's 0.00512
  on the package's test data. A study that reported the test from 0.2.5 should
  re-run it.
* The pooled D1 test's denominator degrees of freedom are now right when there
  are few imputations or few coefficients (`k(m - 1)` of 4 or less, for `k`
  coefficients and `m` imputations). 0.2.5 squared `(1 + r)` where Li,
  Raghunathan and Rubin (1991) square `(1 + 1/r)`, and its p-values there were
  too large; with three imputations and two slopes it reported 0.43 where SAS
  `PROC MIANALYZE` reports 0.32. The F statistic was right.
* Both were found by a new SAS oracle for the fit tables, now in the tests,
  which compares the tables `fit_logistic()` added in 0.2.5 with
  `PROC LOGISTIC` and `PROC MIANALYZE`. The `%deciles` table is the one it
  does not cover: it comes from the group's macro, and is still checked only
  against R computations of the macro's formulas.
