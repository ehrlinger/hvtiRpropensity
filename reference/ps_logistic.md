# Estimate propensity scores via binary logistic regression

Fits `stats::glm(..., family = binomial())` and appends the estimated
propensity score, its logit, and a matching weight to the dataset.
Supports multiply-imputed data in a stacked "long" format.

## Usage

``` r
ps_logistic(
  formula,
  data,
  treatment_col = NULL,
  id_col = "id",
  imputation_col = NULL,
  score_col = "prob_t",
  logit_col = "logit_t",
  weight_col = "mt_wt",
  covariate_cols = NULL,
  treatment_levels = NULL,
  treated_level = NULL,
  covariates
)
```

## Arguments

- formula:

  A formula with the binary treatment on the left-hand side, e.g.
  `tavr ~ age + female + ef + diabetes`.

- data:

  A data frame. If `imputation_col` is set, `data` must be a stacked
  "long" MI data frame as produced by
  `mice::complete(mids, action = "long")`.

- treatment_col:

  Name of the binary treatment column: 0/1 or logical, or any two values
  when `treated_level` or `treatment_levels` names them. If `NULL`
  (default), extracted from the LHS of `formula`.

- id_col:

  Patient identifier column. Required when `imputation_col` is set.
  Default `"id"`.

- imputation_col:

  Name of the imputation-index column in a stacked MI data frame. `NULL`
  (default) means a single complete dataset is supplied.

- score_col:

  Output column name for the propensity score (probability of
  treatment). Default `"prob_t"`.

- logit_col:

  Output column name for the logit of the propensity score,
  `log(p / (1 - p))`. Default `"logit_t"`.

- weight_col:

  Output column name for the Li-Greene matching weight (ATM). Default
  `"mt_wt"`.

- covariate_cols:

  Character vector of covariate column names for SMD balance
  diagnostics, used as given. A 0/1 or logical column takes the binary
  standardized difference, a factor or character column the categorical
  one of
  [`ps_stddiff()`](https://ehrlinger.github.io/hvtiRpropensity/reference/ps_stddiff.md)
  (one row per column), any other numeric column the Gaussian one. If
  `NULL` (default), every numeric, logical, factor or character column
  that varies is used, except identifier-like text columns (every value
  different), `treatment_col`, `score_col`, `logit_col`, `weight_col`,
  `id_col` and the fixed columns this package appends (`quintile`,
  `decile`, `iptw`, `match`, `pair_id` and the like). A predictor named
  in `formula` is always kept.

- treatment_levels:

  Complete binary treatment levels. `NULL` takes them from the data: the
  two values present when `treated_level` is given, otherwise 0/1 or
  `FALSE`/`TRUE`.

- treated_level:

  Level whose probability is the propensity score. When
  `treatment_levels` is supplied and this is `NULL`, its last value is
  used. Given alone, the treatment may hold any two values (a factor
  such as `"TAVR"`/`"SAVR"`, for example) and this names the treated
  one.

- covariates:

  Deprecated: the old name of `covariate_cols`. It still works, and
  warns once per session, for one release.

## Value

An object of class `c("ps_logistic", "ps_data")` with:

- `$data`:

  `data` (the lowest-numbered imputation when `imputation_col` is set,
  without that column) with `score_col`, `logit_col`, `weight_col`,
  `quintile`, and `decile` columns appended. `score_col` is the
  probability of `treated_level`. `quintile` and `decile` rank
  `score_col` among patients with a treatment. `weight_col` holds the
  Li-Greene matching weight, `min(p, 1 - p) / p` for treated patients
  and `min(p, 1 - p) / (1 - p)` for controls, which targets the ATM
  estimand (average treatment effect among the matched; Li & Greene,
  2013,
  [doi:10.1515/ijb-2012-0030](https://doi.org/10.1515/ijb-2012-0030) ).

- `$meta`:

  Named list: `formula`, `treatment_col`, `id_col`, `imputation_col`,
  `score_col`, `logit_col`, `weight_col`, `treatment_levels`,
  `treated_level`, `bundle_version`, `model_family` (`"binary"`),
  `package_versions`, `method` (`"logistic"` or `"logistic-MI"`),
  `n_imputations`, `n_total`, `n_missing_treatment`.

- `$tables`:

  Named list: `smd` (`variable`, `smd`), `group_counts`, and the model
  tables of
  [`fit_logistic()`](https://ehrlinger.github.io/hvtiRpropensity/reference/fit_logistic.md):
  `estimates`, `covariance`, `by_imputation`, `fit_status` and the fit
  tables (see "Fit tables" in
  [`fit_logistic()`](https://ehrlinger.github.io/hvtiRpropensity/reference/fit_logistic.md)).
  `group_counts` has one row per treatment level, named as declared,
  with a logical `treated` flag and the count `n`.

- `$models`:

  The fitted [`stats::glm()`](https://rdrr.io/r/stats/glm.html) models,
  one per imputation, named by imputation index.

## Details

**Multiple imputation.** When `imputation_col` is supplied, the model is
fit separately on each imputed dataset, and each patient's predicted
probabilities are averaged across the imputations on the probability
scale, not the logit scale. `logit_col` is the logit of that average.
Leyrat et al. (2019) call this the "across" approach. It is not Rubin's
rules, which pool coefficients and their variances; `$tables$estimates`
holds the coefficients pooled that way. The averaging mirrors the SAS
template workflow of `PROC LOGISTIC ... BY _IMPUTATION_` followed by
`PROC SUMMARY mean=`.

`$data` is built from the lowest-numbered imputation, and its covariate
values are the ones the `smd` balance table measures. That table reports
balance in one imputed dataset, not across all of them.

In Leyrat et al.'s simulations of inverse probability of treatment
weighting, only the "within" approach was unbiased in every scenario
they studied, and they recommend it with the outcome included in the
imputation model. To follow it, call `ps_logistic()` once per imputed
dataset, without `imputation_col`; match or weight within each dataset;
estimate the treatment effect in each; then pool those estimates and
their variances with Rubin's rules.

**The matching weight** appended as `weight_col` is
`min(p, 1-p) / (p * trt + (1-p) * (1-trt))`, which equals the `mt_wt`
column produced in the SAS templates (Li & Greene, 2013). It targets the
ATM estimand (average treatment effect among the matched). Neither
[`ps_match()`](https://ehrlinger.github.io/hvtiRpropensity/reference/ps_match.md)
nor
[`ps_weight()`](https://ehrlinger.github.io/hvtiRpropensity/reference/ps_weight.md)
reads it; both work from `score_col`. Pass it as `weight_col` to
[`ps_stddiff()`](https://ehrlinger.github.io/hvtiRpropensity/reference/ps_stddiff.md)
or
[`ps_mw_var()`](https://ehrlinger.github.io/hvtiRpropensity/reference/ps_mw_var.md),
or use it as the weight in an outcome model.

A patient with a missing treatment is left out of the model fit, as
[`stats::glm()`](https://rdrr.io/r/stats/glm.html) drops the row, and
out of the strata, the balance tables and the group counts. The model
needs no treatment to predict, so that patient still gets `score_col`
and `logit_col`; `weight_col`, `quintile` and `decile` are missing. One
warning states how many such patients there are, and
`$meta$n_missing_treatment` keeps the count. A patient missing a
predictor gets no score; `$tables$fit_status` counts those rows.

## References

Leyrat C, Seaman SR, White IR, Douglas I, Smeeth L, Kim J, Resche-Rigon
M, Carpenter JR, Williamson EJ (2019). Propensity score analysis with
partially observed covariates: how should multiple imputation be used?
*Statistical Methods in Medical Research*, 28(1), 3–19.
[doi:10.1177/0962280217713032](https://doi.org/10.1177/0962280217713032)

Li L, Greene T (2013). A weighting analogue to pair matching in
propensity score analysis. *The International Journal of Biostatistics*,
9(2), 215–234.
[doi:10.1515/ijb-2012-0030](https://doi.org/10.1515/ijb-2012-0030)

## See also

[`ps_match()`](https://ehrlinger.github.io/hvtiRpropensity/reference/ps_match.md),
[`ps_weight()`](https://ehrlinger.github.io/hvtiRpropensity/reference/ps_weight.md),
[`ps_ordinal()`](https://ehrlinger.github.io/hvtiRpropensity/reference/ps_ordinal.md),
[`ps_nominal()`](https://ehrlinger.github.io/hvtiRpropensity/reference/ps_nominal.md),
[`fit_logistic()`](https://ehrlinger.github.io/hvtiRpropensity/reference/fit_logistic.md),
[`sample_ps_data()`](https://ehrlinger.github.io/hvtiRpropensity/reference/sample_ps_data.md)

## Examples

``` r
dta <- sample_ps_data(n = 200, seed = 42)
dta$prob_t <- NULL

# --- Single complete dataset (mirrors tp.lm.logistic_propensity_score.nomi.sas)
# Equivalent to: PROC LOGISTIC data=built descending; model tavr = ...;
obj <- ps_logistic(
  tavr ~ age + female + ef + diabetes + hypertension,
  data = dta
)
print(obj)
#> <ps_logistic>
#>   N total     : 400
#>   Treatment   : tavr
#>   PS column   : prob_t
#>   Weight col  : mt_wt
#>   Method      : logistic
#>   Tables      : smd, group_counts, estimates, covariance, by_imputation, fit_status, fit_statistics, global_tests, type3, association, hosmer_lemeshow, hosmer_lemeshow_partition, deciles 
summary(obj)
#> Summary of <ps_logistic>
#> 
#> Smd:
#>       variable     smd
#> 1          age -0.7994
#> 2       female  0.3999
#> 3           ef  0.6139
#> 4     diabetes -0.0556
#> 5 hypertension -0.0310
#> 
#> Group counts:
#>   group treated   n
#> 1     0   FALSE 200
#> 2     1    TRUE 200
#> 
#> Estimates:
#>           term    estimate  std.error  statistic  df      p.value    conf.low
#> 1  (Intercept)  4.24504327 1.30086827  3.2632384 Inf 1.101468e-03  1.69538831
#> 2          age -0.10638803 0.01575522 -6.7525593 Inf 1.452597e-11 -0.13726769
#> 3       female  0.75688483 0.23165843  3.2672449 Inf 1.085997e-03  0.30284264
#> 4           ef  0.06194245 0.01223150  5.0641747 Inf 4.101735e-07  0.03796915
#> 5     diabetes -0.06529637 0.25459818 -0.2564683 Inf 7.975892e-01 -0.56429962
#> 6 hypertension -0.01084919 0.23719636 -0.0457393 Inf 9.635180e-01 -0.47574552
#>     conf.high odds_ratio odds_ratio_low odds_ratio_high pooled
#> 1  6.79469822 69.7587783      5.4487614      893.099698  FALSE
#> 2 -0.07550838  0.8990757      0.8717368        0.927272  FALSE
#> 3  1.21092701  2.1316255      1.3537014        3.356595  FALSE
#> 4  0.08591575  1.0639011      1.0386992        1.089715  FALSE
#> 5  0.43370689  0.9367898      0.5687584        1.542967  FALSE
#> 6  0.45404713  0.9892094      0.6214216        1.574672  FALSE
#> 
#> Covariance:
#>               (Intercept)           age        female            ef
#> (Intercept)   1.692258249 -1.724556e-02  7.125339e-03 -6.768683e-03
#> age          -0.017245556  2.482268e-04 -3.290512e-04 -1.950182e-05
#> female        0.007125339 -3.290512e-04  5.366563e-02 -8.526194e-05
#> ef           -0.006768683 -1.950182e-05 -8.526194e-05  1.496096e-04
#> diabetes     -0.012736931 -1.199707e-04 -1.767623e-03  1.059612e-04
#> hypertension -0.039021927 -6.723910e-06 -1.699813e-03  1.024544e-04
#>                   diabetes  hypertension
#> (Intercept)  -0.0127369307 -3.902193e-02
#> age          -0.0001199707 -6.723910e-06
#> female       -0.0017676234 -1.699813e-03
#> ef            0.0001059612  1.024544e-04
#> diabetes      0.0648202310 -2.589114e-03
#> hypertension -0.0025891136  5.626211e-02
#> 
#> By imputation:
#>              imputation         term    estimate  std.error
#> (Intercept)           1  (Intercept)  4.24504327 1.30086827
#> age                   1          age -0.10638803 0.01575522
#> female                1       female  0.75688483 0.23165843
#> ef                    1           ef  0.06194245 0.01223150
#> diabetes              1     diabetes -0.06529637 0.25459818
#> hypertension          1 hypertension -0.01084919 0.23719636
#> 
#> Fit status:
#>   imputation converged n_input n_analyzed n_excluded
#> 1          1      TRUE     400        400          0
#> 
#> Fit statistics:
#>   imputation criterion intercept_only intercept_and_covariates
#> 1          1       AIC       556.5177                 462.9532
#> 2          1        SC       560.5092                 486.9019
#> 3          1  -2 Log L       554.5177                 450.9532
#> 
#> Global tests:
#>   imputation             test statistic df df_den      p.value
#> 1          1 Likelihood Ratio  103.5646  5     NA 9.362440e-21
#> 2          1             Wald   73.3656  5     NA 2.039645e-14
#> 
#> Type3:
#>         effect imputation test    statistic df df_den      p.value
#> 1          age          1 Wald 45.597057050  1     NA 1.452597e-11
#> 2       female          1 Wald 10.674889009  1     NA 1.085997e-03
#> 3           ef          1 Wald 25.645864959  1     NA 4.101735e-07
#> 4     diabetes          1 Wald  0.065776001  1     NA 7.975892e-01
#> 5 hypertension          1 Wald  0.002092083  1     NA 9.635180e-01
#> 
#> Association:
#>   imputation pairs percent_concordant percent_discordant percent_tied somers_d
#> 1          1 40000            78.7475            21.2525            0  0.57495
#>     gamma     tau_a        c
#> 1 0.57495 0.2881955 0.787475
#> 
#> Hosmer lemeshow:
#>   imputation statistic df   p.value
#> 1          1  8.261555  8 0.4083468
#> 
#> Hosmer lemeshow partition:
#>    imputation group  n events_observed events_expected nonevents_observed
#> 1           1     1 40               5        4.414303                 35
#> 2           1     2 40              10        8.527107                 30
#> 3           1     3 40               8       11.545716                 32
#> 4           1     4 40              14       15.288168                 26
#> 5           1     5 40              19       18.774182                 21
#> 6           1     6 40              21       21.872116                 19
#> 7           1     7 40              25       24.880212                 15
#> 8           1     8 40              31       27.893982                  9
#> 9           1     9 40              35       31.352547                  5
#> 10          1    10 40              32       35.451669                  8
#>    nonevents_expected
#> 1           35.585697
#> 2           31.472893
#> 3           28.454284
#> 4           24.711832
#> 5           21.225818
#> 6           18.127884
#> 7           15.119788
#> 8           12.106018
#> 9            8.647453
#> 10           4.548331
#> 
#> Deciles:
#>    imputation decile cases   expected mean_probability observed mean_event
#> 1           1     NA   400 200.000000        0.5000000      200      0.500
#> 2           1      0    40   4.414303        0.1103576        5      0.125
#> 3           1      1    40   8.527107        0.2131777       10      0.250
#> 4           1      2    40  11.545716        0.2886429        8      0.200
#> 5           1      3    40  15.288168        0.3822042       14      0.350
#> 6           1      4    40  18.774182        0.4693545       19      0.475
#> 7           1      5    40  21.872116        0.5468029       21      0.525
#> 8           1      6    40  24.880212        0.6220053       25      0.625
#> 9           1      7    40  27.893982        0.6973495       31      0.775
#> 10          1      8    40  31.352547        0.7838137       35      0.875
#> 11          1      9    40  35.451669        0.8862917       32      0.800
#>         abs_diff      pct_diff    p.value min_probability max_probability
#> 1   7.474910e-12  1.865175e-14 1.00000000      0.02041461       0.9751462
#> 2  -5.856975e-01 -1.464244e-02 0.76913979      0.02041461       0.1639622
#> 3  -1.472893e+00 -3.682232e-02 0.57286543      0.16605054       0.2492342
#> 4   3.545716e+00  8.864290e-02 0.22340044      0.24976550       0.3316736
#> 5   1.288168e+00  3.220419e-02 0.67740434      0.33251639       0.4201779
#> 6  -2.258182e-01 -5.645455e-03 0.94333005      0.42090547       0.5194936
#> 7   8.721158e-01  2.180289e-02 0.78324039      0.52041601       0.5842618
#> 8  -1.197881e-01 -2.994702e-03 0.96904101      0.58585470       0.6560178
#> 9  -3.106018e+00 -7.765046e-02 0.29164134      0.65769760       0.7367664
#> 10 -3.647453e+00 -9.118633e-02 0.16912034      0.73753919       0.8314533
#> 11  3.451669e+00  8.629172e-02 0.09351541      0.83183622       0.9751462
#> 

# The function appends:
#   prob_t   -- propensity score (p-hat; SAS _p_ / _propen_)
#   logit_t  -- log(p/(1-p))    (SAS _logit_)
#   mt_wt    -- matching weight  (SAS mt_wt = min(p,1-p)/(p*trt+(1-p)*(1-trt)))
#   quintile -- rank-based quintile, ceiling(rank * 5 / n)
#   decile   -- rank-based decile
head(obj$data[, c("id", "tavr", "prob_t", "logit_t", "mt_wt",
                  "quintile", "decile")])
#>   id tavr    prob_t    logit_t     mt_wt quintile decile
#> 1  1    0 0.1112484 -2.0780524 0.1251738        1      1
#> 2  2    0 0.5270896  0.1084644 1.0000000        3      6
#> 3  3    0 0.3951929 -0.4255358 0.6534196        2      4
#> 4  4    0 0.2836606 -0.9263756 0.3959863        2      3
#> 5  5    0 0.3751620 -0.5101344 0.6004149        2      4
#> 6  6    0 0.3148051 -0.7777498 0.4594387        2      3

# Pass the scored data to ps_match() for downstream matching
matched <- ps_match(obj$data, treatment_col = "tavr", score_col = obj$meta$score_col, seed = 42)
nrow(matched$data[matched$data$match == 1L, ])
#> [1] 400

# --- Multiply-imputed data (mirrors tp.lm.logistic_propensity_score.sas)
# Equivalent to:
#   PROC LOGISTIC data=built descending; BY _IMPUTATION_; model tavr = ...;
#   PROC SUMMARY data=decile; class ccfid; var _p_; output out=... mean=_propen;
# \donttest{
# Simulate a stacked MI dataset (2 imputations, column "_Imputation_")
dta_mi <- rbind(
  cbind(dta, `_Imputation_` = 1L),
  cbind(dta, `_Imputation_` = 2L)
)
names(dta_mi)[names(dta_mi) == "_Imputation_"] <- "imp"

obj_mi <- ps_logistic(
  tavr ~ age + female + ef + diabetes + hypertension,
  data           = dta_mi,
  imputation_col = "imp",
  id_col         = "id"
)
print(obj_mi)
#> <ps_logistic>
#>   N total     : 400
#>   Treatment   : tavr
#>   PS column   : prob_t
#>   Weight col  : mt_wt
#>   Method      : logistic-MI (2 imputations)
#>   Tables      : smd, group_counts, estimates, covariance, by_imputation, fit_status, fit_statistics, global_tests, type3, association, hosmer_lemeshow, hosmer_lemeshow_partition, deciles 
# Per-patient PS is the average across the two imputed-dataset predictions,
# matching the PROC SUMMARY mean= step in the SAS template.
head(obj_mi$data[, c("id", "tavr", "prob_t")])
#>   id tavr    prob_t
#> 1  1    0 0.1112484
#> 2  2    0 0.5270896
#> 3  3    0 0.3951929
#> 4  4    0 0.2836606
#> 5  5    0 0.3751620
#> 6  6    0 0.3148051
# }
```
