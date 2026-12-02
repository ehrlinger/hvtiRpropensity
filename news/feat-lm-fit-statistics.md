* `fit_logistic()` now returns the fit tables that SAS `PROC LOGISTIC` prints,
  so an analyst can judge a fit without its listing. A new "Fit tables"
  section on its help page describes each one.
  * `$tables$fit_statistics`: AIC, SC and −2 log L, for the intercept-only
    model and the full model. The intercept-only model keeps any offset. It
    is `NA` for an ordinal or nominal model with an offset, and for a nominal
    model without an intercept.
  * `$tables$global_tests`: the likelihood-ratio and Wald tests of all the
    slopes.
  * `$tables$type3`: one Wald test per effect.
  * `$tables$association`: the c-statistic, Somers' D, gamma and tau-a, for
    binary and ordinal models.
  * `$tables$hosmer_lemeshow` and its partition, on `PROC LOGISTIC`'s
    `LACKFIT` grouping, for binary models.
  * `$tables$deciles`: the group's `%deciles` table, for binary models.
  * `$tables$proportional_odds`: the score test of the proportional-odds
    assumption, for ordinal models with three or more levels.

  With multiple imputation, every table is reported for each imputation. The
  global and Type 3 tests also add a pooled D1 test (Li, Raghunathan and Rubin
  1991), the test `PROC MIANALYZE` reports with `MULT`.
* `ps_logistic()`, `ps_nominal()` and `ps_ordinal()` return the same fit
  tables, since they keep every table of the `fit_logistic()` model they fit.
* `$tables$estimates` from `fit_logistic()` gains `odds_ratio_low` and
  `odds_ratio_high`, the Wald limits of the odds ratio.
* `nnet::multinom()` fits inside `fit_logistic()` now keep their model frame,
  as the `glm()` and `polr()` fits always have.
