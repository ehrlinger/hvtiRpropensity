###############################################################################
## ps-weight.R
##
## Propensity-score weighting: inverse-probability (IPTW), matching and
## overlap weights.
##
## Computes the weight column (`iptw` by default) that
## `hvtiPlotR::hv_mirror_hist()` reads in weighted mode. The Li-Greene matching
## weight (`estimand = "ATM"`) is the same value as the `mt_wt` column
## ps_logistic() and ps_forest() append.
##
## Workflow:
##   1. dta  <- sample_ps_data()            # or your own data frame
##   2. obj  <- ps_weight(dta, ...)         # build ps_weight object
##   3. print(obj) / summary(obj)           # inspect diagnostics
##   4. obj$data                            # data with weight column appended
###############################################################################


#' Propensity-Score Weighting: IPTW, Matching and Overlap Weights
#'
#' Computes weights from a pre-computed propensity score column and
#' appends them to the dataset.  `estimand` picks the target: the average
#' treatment effect in the whole sample (ATE, the default), in the treated
#' (ATT), in the controls (ATC), in the population a 1:1 match would keep
#' (ATM, the Li-Greene matching weight), or in the overlap population (ATO).
#' The ATM weight equals the `mt_wt` column [ps_logistic()] and [ps_forest()]
#' append, so a weighted analysis can take either.
#' Returns a `ps_weight` object whose `$tables` slot contains SMD tables
#' (unweighted and weighted) and effective-N diagnostics. Its `$data` feeds
#' `hvtiPlotR::hv_mirror_hist()` in weighted mode, and `hvtiPlotR::hv_balance()`
#' reads the object itself (hvtiPlotR 2.8.10 or later).
#'
#' A patient with a missing treatment or a missing score cannot be weighted.
#' Those rows stay in `$data` with a missing `weight_col`, are left out of the
#' stabilising treatment proportion, the SMD tables, the group counts and the
#' effective sample sizes, and one warning states how many there are.
#' `$meta$n_excluded` keeps the count.
#'
#' @param data           A data frame.  Must contain `treatment_col` and
#'   `score_col`.
#' @param treatment_col  Name of the binary treatment column (0/1 or logical).
#'   Required: it has no default, because a study's
#'   column name never is one. Omitting it is deprecated, warns once per
#'   session and still means `"tavr"`, for one release.
#' @param score_col      Name of the numeric propensity score column (values
#'   in \[0, 1\]).  Default `"prob_t"`.
#' @param estimand       Causal estimand.  One of:
#'   - `"ATE"` (default): average treatment effect.
#'     Treated weights = `1/ps`; control weights = `1/(1-ps)`.
#'   - `"ATT"`: average treatment effect on the treated.
#'     Treated weights = `1`; control weights = `ps/(1-ps)`.
#'   - `"ATC"`: average treatment effect on the controls.
#'     Treated weights = `(1-ps)/ps`; control weights = `1`.
#'   - `"ATM"`: average treatment effect among the matched (Li and Greene
#'     2013), the matching weight of the SAS templates' `mt_wt`.
#'     Treated weights = `min(ps, 1-ps)/ps`; control weights =
#'     `min(ps, 1-ps)/(1-ps)`. Every weight is at most 1.
#'   - `"ATO"`: average treatment effect in the overlap population (Li,
#'     Morgan and Zaslavsky 2018). Treated weights = `1-ps`; control weights
#'     = `ps`. Every weight is at most 1.
#' @param stabilise      Logical.  If `TRUE` (default) and `estimand = "ATE"`,
#'   each weight is multiplied by the marginal probability of the patient's
#'   own arm (`P(treated)` or `P(control)`).  Stabilisation is defined for the
#'   ATE only: for `"ATT"` and `"ATC"` it has no effect, so the reference arm
#'   keeps weights of exactly 1.  `$meta$stabilised` records whether it was
#'   applied.
#' @param trim           Optional numeric in (0, 0.5).  If supplied, weights
#'   outside the (`trim`, `1 - trim`) quantile range are winsorised, within the
#'   arm that is reweighted. For `"ATT"` only the control weights are trimmed,
#'   at quantiles of the control weights, and every treated weight stays
#'   exactly 1; `"ATC"` is the mirror image. For `"ATE"`, `"ATM"` and `"ATO"`
#'   both arms are reweighted, so the quantiles are taken over all weights
#'   pooled across both arms (Lee, Lessler and Stuart, 2011). Matching and
#'   overlap weights are bounded by 1 and seldom need it. Default `NULL` (no
#'   trimming).
#' @param covariate_cols Character vector of covariate columns for SMD
#'   diagnostics, used as given.  A 0/1 or logical column takes the binary
#'   standardized difference, a factor or character column the categorical
#'   one of [ps_stddiff()] (one row per column), any other numeric column the
#'   Gaussian one.  If `NULL` (default), every numeric, logical, factor or
#'   character column that varies is used, except identifier-like text columns
#'   (every value different), `treatment_col`, `score_col`, `weight_col`,
#'   `id_col` and the fixed columns this package appends (`prob_t`,
#'   `logit_t`, `mt_wt`, `iptw`, `match`, `pair_id`, `match_wt`, `quintile`,
#'   `decile`, `bs`, `cluster`).
#' @param weight_col     Name of the output weight column appended to `$data`.
#'   Default `"iptw"`.  If the column already exists it is overwritten.
#'
#' @param treated_level The value of `treatment_col` that is treated. `NULL`
#'   (default) requires a 0/1 or logical column and takes 1 or `TRUE`. Give a
#'   value, for example `"transcatheter"`, to use a column holding any two
#'   values.
#' @param id_col The patient identifier column, left out of the default
#'   covariates. Default `"id"`; it need not exist in `data`.
#' @param covariates Deprecated: the old name of `covariate_cols`. It still works, and
#'   warns once per session, for one release.
#' @return An object of class `c("ps_weight", "ps_data")` with:
#' \describe{
#'   \item{`$data`}{The input data frame with `weight_col` appended.}
#'   \item{`$meta`}{Named list: `treatment_col`, `treated_level` (the value of
#'     `treatment_col` taken as treated), `score_col`, `weight_col`,
#'     `estimand`, `stabilised`, `trim`, `method` (`"IPTW-ATE"`, `"IPTW-ATT"`,
#'     `"IPTW-ATC"`, `"MW-ATM"` or `"OW-ATO"`), `n_total`, `n_excluded`
#'     (rows with a missing treatment or score).}
#'   \item{`$tables`}{Named list: `smd_unweighted`, `smd_weighted`
#'     (`variable`, `smd`), `group_counts` (`group`, `treated`, `n`) and
#'     `effective_n` (`group`, `treated`, `n_effective`, the Kish effective
#'     sample size). Group tables name each group by its value in
#'     `treatment_col` (`0`/`1`, `FALSE`/`TRUE`, or the two values when
#'     `treated_level` is given) and carry a logical `treated` column.}
#' }
#'
#' @references Lee BK, Lessler J, Stuart EA (2011). Weight trimming and
#'   propensity score weighting. *PLoS ONE*, 6(3), e18174.
#'   \doi{10.1371/journal.pone.0018174}
#'
#'   Li L, Greene T (2013). A weighting analogue to pair matching in
#'   propensity score analysis. *The International Journal of Biostatistics*,
#'   9(2), 215-234. \doi{10.1515/ijb-2012-0030}
#'
#'   Li F, Morgan KL, Zaslavsky AM (2018). Balancing covariates via
#'   propensity score weighting. *Journal of the American Statistical
#'   Association*, 113(521), 390-400. \doi{10.1080/01621459.2016.1260466}
#'
#' @seealso [ps_match()], [sample_ps_data()],
#'   `hvtiPlotR::hv_mirror_hist()`, `hvtiPlotR::hv_balance()`
#'
#' @examples
#' dta <- sample_ps_data(n = 200, seed = 42)
#'
#' # 1. ATE weights (default)
#' obj <- ps_weight(dta, treatment_col = "tavr")
#' print(obj)
#' summary(obj)
#'
#' # 2. ATT weights: treated patients keep a weight of 1
#' obj_att <- ps_weight(dta, treatment_col = "tavr", estimand = "ATT")
#' summary(obj_att)
#'
#' # 3. Matching weights (ATM): the same values as ps_logistic()'s mt_wt
#' obj_atm <- ps_weight(dta, treatment_col = "tavr", estimand = "ATM",
#'                      weight_col = "mt_wt")
#' summary(obj_atm)
#'
#' # 4. Extract data with weights appended
#' head(obj$data[, c("id", "tavr", "prob_t", "iptw")])
#'
#' @export
ps_weight <- function(data,
                      treatment_col,
                      score_col     = "prob_t",
                      estimand      = c("ATE", "ATT", "ATC", "ATM", "ATO"),
                      stabilise     = TRUE,
                      trim          = NULL,
                      covariate_cols = NULL,
                      weight_col    = "iptw",
                      treated_level = NULL,
                      id_col        = "id",
                      covariates) {
  if (!missing(covariates)) {
    covariate_cols <- .renamed_arg("ps_weight", "covariates", "covariate_cols", covariates, !missing(covariate_cols))
  }
  covariates <- covariate_cols
  if (missing(treatment_col)) treatment_col <- .default_treatment_col("ps_weight")

  # ---- Input validation ---------------------------------------------------
  estimand <- match.arg(estimand)
  .check_df(data)
  .check_cols(data, c(treatment_col, score_col))
  treatment <- .treatment_indicator(data, treatment_col, treated_level, warn_na = FALSE)
  original_treatment <- data[[treatment_col]]
  data[[treatment_col]] <- treatment$trt
  .check_probability(data, score_col)

  if (!is.null(trim)) {
    if (!is.numeric(trim) || length(trim) != 1L || is.na(trim) || trim <= 0 || trim >= 0.5) {
      stop(
        "ps_weight(): `trim` must be a number in (0, 0.5) or NULL.",
        call. = FALSE
      )
    }
  }

  # ---- Compute raw IPTW weights ------------------------------------------
  ps  <- data[[score_col]]
  trt <- as.integer(data[[treatment_col]])
  excluded <- .warn_excluded(is.na(trt) | is.na(ps), treatment_col, score_col,
                             "weighting and the balance tables, and get a missing weight")
  kept <- !excluded

  w <- switch(estimand,
    ATE = ifelse(trt == 1L, 1 / ps, 1 / (1 - ps)),
    ATT = ifelse(trt == 1L, 1,      ps / (1 - ps)),
    ATC = ifelse(trt == 1L, (1 - ps) / ps, 1),
    ATM = .matching_weight(ps, trt),
    ATO = ifelse(trt == 1L, 1 - ps, ps)
  )
  w[excluded] <- NA_real_

  # ---- Stabilise (ATE only) -----------------------------------------------
  # Stabilising by the marginal treatment probability is defined for the ATE.
  # For the ATT and ATC the reference arm's weights stay exactly 1.
  stabilised <- isTRUE(stabilise) && estimand == "ATE"
  if (stabilised) {
    p_trt <- mean(trt[kept] == 1L)
    p_ctl <- 1 - p_trt
    stab  <- ifelse(trt == 1L, p_trt, p_ctl)
    w     <- w * stab
  }

  # A patient whose score gives a weight of 0, or the ATM's 0/0, stops the call, named.
  stop_zero <- function(zero) {
    if (length(zero) == 0L) return(invisible(NULL))
    who <- if (id_col %in% names(data)) paste0("`", id_col, "` ", paste(utils::head(data[[id_col]][zero], 10L),
                                                                       collapse = ", "))
           else paste("row", paste(utils::head(zero, 10L), collapse = ", "))
    # Trimming cannot give a matching weight to a patient with no overlap at all.
    fix <- if (estimand == "ATM") "Remove those patients." else
      "Set `trim` to winsorise them, or remove those patients."
    stop(errorCondition(
      sprintf(paste0("ps_weight(): %d patient(s) get a weight of 0, or 0/0, because `%s` is exactly %s for a %s ",
                     "patient under the %s: %s%s. %s"),
              length(zero), score_col,
              switch(estimand, ATT = "0", ATC = "1", "0 or 1"),
              switch(estimand, ATT = "control", ATC = "treated", "treated or control"), estimand,
              who, if (length(zero) > 10L) ", ..." else "", fix),
      class = "hvtiRpropensity_weight",
      call = NULL
    ))
  }
  # Under the ATM a score of exactly 0 or 1 is a patient no match could keep, weighted 0 or 0/0. It is checked
  # before trimming, which would lift a weight of 0 above zero and so weight that patient after all.
  if (estimand == "ATM") stop_zero(which(kept & (ps == 0 | ps == 1)))

  # ---- Winsorise (trim) ---------------------------------------------------
  # Only the reweighted arm is trimmed for the ATT and ATC; see .trim_weights().
  if (!is.null(trim)) w <- .trim_weights(w, trt, estimand, trim)
  if (any(is.infinite(w))) {
    stop(errorCondition(
      sprintf(paste0("ps_weight(): %d weight(s) are infinite because `%s` is exactly 0 or 1 for a patient in the arm ",
                     "that divides by it. Set `trim` to winsorise them, or remove those patients."),
              sum(is.infinite(w)), score_col),
      class = "hvtiRpropensity_weight",
      call = NULL
    ))
  }
  stop_zero(which(kept & w == 0))

  # ---- Build output data frame -------------------------------------------
  out              <- data
  out[[weight_col]] <- w

  # ---- SMD diagnostics ---------------------------------------------------
  if (is.null(covariates)) {
    covariates <- .default_covariates(data, c(treatment_col, score_col, weight_col, id_col))
  }

  smd_unweighted <- .smd_table(data[kept, , drop = FALSE], treatment_col, covariates)

  # Weighted SMD uses the weight column via a weighted mean / variance
  smd_weighted <- .smd_table(out[kept, , drop = FALSE], treatment_col, covariates, weight_col = weight_col)

  group_labels <- treatment$labels
  out[[treatment_col]] <- original_treatment
  group_counts <- data.frame(
    group   = group_labels,
    treated = c(FALSE, TRUE),
    n       = c(sum(kept & trt == 0L), sum(kept & trt == 1L))
  )

  effective_n <- data.frame(
    group       = group_labels,
    treated     = c(FALSE, TRUE),
    n_effective = c(
      .effective_n(w[kept & trt == 0L]),
      .effective_n(w[kept & trt == 1L])
    )
  )

  # ---- Assemble ps_data object -------------------------------------------
  new_ps_data(
    data = out,
    meta = list(
      treatment_col = treatment_col,
      treated_level = treatment$labels[[2L]],
      score_col     = score_col,
      weight_col    = weight_col,
      estimand      = estimand,
      stabilised    = stabilised,
      trim          = trim,
      method        = switch(estimand, ATM = "MW-ATM", ATO = "OW-ATO", paste0("IPTW-", estimand)),
      n_total       = nrow(data),
      n_excluded    = sum(excluded)
    ),
    tables = list(
      smd_unweighted = smd_unweighted,
      smd_weighted   = smd_weighted,
      group_counts   = group_counts,
      effective_n    = effective_n
    ),
    subclass = "ps_weight"
  )
}


# ---------------------------------------------------------------------------
# Internal helpers for ps_weight
# ---------------------------------------------------------------------------

#' Effective sample size for a weight vector
#' @keywords internal
.effective_n <- function(w) {
  if (length(w) == 0L) return(NA_real_)
  round(sum(w)^2 / sum(w^2), 1)
}
