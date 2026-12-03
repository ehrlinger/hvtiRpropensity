# Propensity Score Nearest-Neighbour Matching

Performs greedy 1:1 or 1:k nearest-neighbour matching without
replacement on a pre-computed propensity score column. Returns a
`ps_match` object whose `$data` slot is the **full** original dataset
with a `match` column set to `1` for matched patients and `0` for
unmatched patients.

## Usage

``` r
ps_match(
  data,
  treatment_col,
  score_col = "prob_t",
  id_col = "id",
  caliper = NULL,
  covariate_cols = NULL,
  match_col = "match",
  ratio = 1L,
  seed = NULL,
  treated_level = NULL,
  scale = c("probability", "logit"),
  caliper_sd = NULL,
  covariates
)
```

## Arguments

- data:

  A data frame. Must contain `treatment_col`, `score_col`, and `id_col`.

- treatment_col:

  Name of the binary treatment column (0/1 or logical). Required: it has
  no default, because a study's column name never is one. Omitting it is
  deprecated, warns once per session and still means `"tavr"`, for one
  release.

- score_col:

  Name of the numeric propensity score column, on the scale named by
  `scale`: probabilities in \[0, 1\] for `scale = "probability"`, or
  logits (any finite value, such as the `logit_t` column
  [`ps_logistic()`](https://ehrlinger.github.io/hvtiRpropensity/reference/ps_logistic.md)
  appends) for `scale = "logit"`. Default `"prob_t"`.

- id_col:

  Name of the patient identifier column. Default `"id"`.

- caliper:

  Maximum allowable difference in `score_col`, on its own scale, for a
  match to be accepted. `NULL` (default) imposes no caliper unless
  `caliper_sd` is given. Give at most one of `caliper` and `caliper_sd`.

- covariate_cols:

  Character vector of covariate columns for SMD diagnostics, used as
  given. A 0/1 or logical column takes the binary standardized
  difference, a factor or character column the categorical one of
  [`ps_stddiff()`](https://ehrlinger.github.io/hvtiRpropensity/reference/ps_stddiff.md)
  (one row per column), any other numeric column the Gaussian one. If
  `NULL` (default), every numeric, logical, factor or character column
  that varies is used, except identifier-like text columns (every value
  different), `treatment_col`, `score_col`, `id_col`, `match_col` and
  the fixed columns this package appends (`prob_t`, `logit_t`, `mt_wt`,
  `iptw`, `pair_id`, `match_wt`, `quintile`, `decile`, `bs`, `cluster`).

- match_col:

  Name of the output match-indicator column appended to `$data`. Default
  `"match"`. If the column already exists it is overwritten. It cannot
  be `"pair_id"`, nor `"match_wt"` when `ratio > 1`.

- ratio:

  The most controls matched to each treated patient: one whole number,
  at least `1`. Default `1` (1:1 pairs). Above `1`, controls are taken
  in rounds and `match_wt` is appended; see 1:k matching above.

- seed:

  Seed for the random shuffling of treated-patient order that reduces
  order-dependence. `NULL` (default) or one whole number. With a seed,
  the random number stream is set to `abs(seed)` immediately before the
  draws, the result is reproducible whatever ran earlier in the session,
  the caller's stream is restored afterwards, and the seed is kept in
  `$meta$seed`. With `NULL` the draws come from the caller's stream and
  advance it, and `$meta$seed` is `NA`.

- treated_level:

  The value of `treatment_col` that is treated. `NULL` (default)
  requires a 0/1 or logical column and takes 1 or `TRUE`. Give a value,
  for example `"transcatheter"`, to use a column holding any two values.

- scale:

  The scale `score_col` is on, and so the scale distances and the
  caliper are measured on: `"probability"` (default) or `"logit"`. The
  recommended caliper, 0.2 standard deviations of the logit of the
  propensity score (Austin 2011), needs `scale = "logit"`.

- caliper_sd:

  Caliper in pooled standard-deviation units of `score_col`: the caliper
  applied is `caliper_sd * sqrt((var_t + var_c) / 2)`, where `var_t` and
  `var_c` are the variances of `score_col` among treated and control
  patients (missing values dropped). `NULL` (default) uses `caliper`
  instead. `scale = "logit", caliper_sd = 0.2` is the Austin (2011)
  recommendation.

- covariates:

  Deprecated: the old name of `covariate_cols`. It still works, and
  warns once per session, for one release.

## Value

An object of class `c("ps_match", "ps_data")` with:

- `$data`:

  The full input data frame with `match_col` and `pair_id` appended.
  `match_col` is `1` for matched patients and `0` otherwise. `pair_id`
  is an integer identifying the match set each patient belongs to: a
  treated patient and its one control, or its controls when `ratio > 1`
  (`NA` for unmatched patients). When `ratio > 1`, `match_wt` is
  appended too: `1` for matched treated patients, `1 / m` for a control
  in a set of `m` controls, `NA` for unmatched patients. Filter to
  `match == 1` to obtain the matched subset.

- `$meta`:

  Named list: `treatment_col`, `treated_level` (the value of
  `treatment_col` taken as treated), `score_col`, `id_col`, `match_col`,
  `pair_id_col`, `scale`, `caliper` (the absolute caliper applied, on
  `scale`), `caliper_sd`, `method`, `seed`, `n_total`, `n_excluded`
  (rows with a missing treatment or score), `n_matched` (the number of
  match sets, so the number of matched treated patients), `n_unmatched`
  (treated patients left without a match; unmatched controls are not
  counted), `ratio`, `weight_col` (`"match_wt"`, or `NA` when
  `ratio = 1`) and `n_short` (treated patients matched to fewer than
  `ratio` controls; `0` when `ratio = 1`).

- `$tables`:

  Named list: `smd_before`, `smd_after` (`variable`, `smd`; weighted by
  `match_wt` when `ratio > 1`), `group_counts_before`,
  `group_counts_after` (`group`, `treated`, `n`, counting rows, so
  controls can outnumber treated when `ratio > 1`), and, when
  `ratio > 1`, `set_sizes` (`n_controls` from 1 to `ratio`, `n_sets`).
  Group tables name each group by its value in `treatment_col` (`0`/`1`,
  `FALSE`/`TRUE`, or the two values when `treated_level` is given) and
  carry a logical `treated` column.

## Details

**1:k matching.** With `ratio = k`, controls are taken in rounds: every
treated patient, in the random order set by `seed`, takes its nearest
eligible control, then each takes a second in the same order, and so on
to `k`, as the SAS greedy macros do. A treated patient that finds fewer
than `k` controls inside the caliper keeps the ones it found
(`$meta$n_short` counts them), so match sets can differ in size. The
matched sample is then analysed with the weight `match_wt`: `1` for a
treated patient and `1 / m` for each of the `m` controls in its set, so
each set's controls together count as one patient. `smd_after` uses that
weight.

**Estimand.** Every treated patient looks for a control, so the matched
sample targets the average treatment effect on the treated (ATT). A
treated patient who finds no control within the caliper, or none at all
once the controls run out, is dropped, and the estimand shifts to the
treated patients who could be matched, in practice those inside common
support. `$meta$n_unmatched` counts them; when it is not zero, say which
population the estimate describes. With `ratio > 1`, a set short of `k`
controls keeps its treated patient, so it does not move the estimand,
provided the analysis uses `match_wt`.

**Ties.** Treated patients are visited in a random order set by `seed`.
When two or more remaining controls are equally close to a treated
patient (within `1e-12` on the score scale), the one with the smallest
`id_col` value is taken, so the choice does not depend on the row order
of the controls. The same rule applies in every round of a 1:k match.
The random visiting order is drawn once over the treated rows as they
stand, so reordering the treated rows can change the pairs for one
`seed`. Only controls within the caliper are candidates, so a tie is
broken among eligible controls.

The `$tables` slot contains standardised mean difference (SMD) tables
before and after matching, and group counts.
[`hvtiPlotR::hv_mirror_hist()`](https://ehrlinger.github.io/hvtiPlotR/reference/hv_mirror_hist.html)
reads `$data` directly, and
[`hvtiPlotR::hv_balance()`](https://ehrlinger.github.io/hvtiPlotR/reference/hv_balance.html)
reads the object itself (hvtiPlotR 2.8.10 or later).

A patient with a missing treatment or a missing score cannot be matched.
Those rows stay in `$data` with `match_col` set to `0`, are left out of
the treated and control pools, the SMD tables and the group counts, and
one warning states how many there are. `$meta$n_excluded` keeps the
count.

## References

Austin PC (2011). Optimal caliper widths for propensity-score matching
when estimating differences in means and differences in proportions in
observational studies. *Pharmaceutical Statistics*, 10(2), 150–161.
[doi:10.1002/pst.433](https://doi.org/10.1002/pst.433)

## See also

[`ps_weight()`](https://ehrlinger.github.io/hvtiRpropensity/reference/ps_weight.md),
[`sample_ps_data()`](https://ehrlinger.github.io/hvtiRpropensity/reference/sample_ps_data.md),
[`hvtiPlotR::hv_mirror_hist()`](https://ehrlinger.github.io/hvtiPlotR/reference/hv_mirror_hist.html),
[`hvtiPlotR::hv_balance()`](https://ehrlinger.github.io/hvtiPlotR/reference/hv_balance.html)

## Examples

``` r
dta <- sample_ps_data(n = 200, seed = 42)

# 1. Build the matched object
obj <- ps_match(dta, treatment_col = "tavr")

# 2. Inspect diagnostics
print(obj)
#> <ps_match>
#>   N total     : 400
#>   Treatment   : tavr
#>   PS column   : prob_t
#>   Method      : nearest-neighbour 1:1
#>   Tables      : smd_before, smd_after, group_counts_before, group_counts_after 
summary(obj)
#> Summary of <ps_match>
#> 
#> Smd before:
#>       variable     smd
#> 1          age -0.7994
#> 2       female  0.3999
#> 3           ef  0.6139
#> 4     diabetes -0.0556
#> 5 hypertension -0.0310
#> 
#> Smd after:
#>       variable     smd
#> 1          age -0.7994
#> 2       female  0.3999
#> 3           ef  0.6139
#> 4     diabetes -0.0556
#> 5 hypertension -0.0310
#> 
#> Group counts before:
#>   group treated   n
#> 1     0   FALSE 200
#> 2     1    TRUE 200
#> 
#> Group counts after:
#>   group treated   n
#> 1     0   FALSE 200
#> 2     1    TRUE 200
#> 

# 3. Extract the full data (with match indicator)
head(obj$data)
#>   id tavr      age female       ef diabetes hypertension    prob_t match
#> 1  1    0 88.96767      0 51.95379        1            1 0.1112484     1
#> 2  2    0 73.48241      0 59.60242        0            1 0.5270896     1
#> 3  3    0 80.90503      1 52.38991        1            0 0.3951929     1
#> 4  4    0 83.06290      0 59.35072        0            1 0.2836606     1
#> 5  5    0 81.23415      1 50.53527        0            0 0.3751620     1
#> 6  6    0 77.15100      0 51.42113        0            0 0.3148051     1
#>   pair_id
#> 1     186
#> 2      45
#> 3     104
#> 4     129
#> 5       3
#> 6      27
table(obj$data$match)
#> 
#>   1 
#> 400 

# 4. Matched subset only
matched <- obj$data[obj$data$match == 1L, ]
nrow(matched)
#> [1] 400

# 5. Match on the logit with a 0.2 SD caliper (Austin 2011)
dta$logit_t <- stats::qlogis(dta$prob_t)
obj_logit <- ps_match(dta, treatment_col = "tavr", score_col = "logit_t",
                      scale = "logit", caliper_sd = 0.2)
obj_logit$meta$caliper
#> [1] 0.2170102

# 6. Up to two controls per treated patient, in rounds
few <- dta[dta$tavr == 0L | dta$id %% 2L == 0L, ]
obj_k <- ps_match(few, treatment_col = "tavr", ratio = 2, seed = 1)
obj_k$tables$set_sizes
#>   n_controls n_sets
#> 1          1      0
#> 2          2    100
sets <- obj_k$data[obj_k$data$match == 1L, c("id", "tavr", "pair_id", "match_wt")]
head(sets[order(sets$pair_id), ])
#>      id tavr pair_id match_wt
#> 88   88    0       1      0.5
#> 136 136    0       1      0.5
#> 336 336    1       1      1.0
#> 144 144    0       2      0.5
#> 146 146    0       2      0.5
#> 278 278    1       2      1.0
```
