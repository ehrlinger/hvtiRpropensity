###############################################################################
## ps-match.R
##
## Propensity score nearest-neighbour matching (binary treatment).
##
## Ports the matching logic used in the SAS programs that produce the
## `match` column consumed by `hvtiPlotR::hv_mirror_hist()`.
##
## Workflow:
##   1. dta  <- sample_ps_data()            # or your own data frame
##   2. obj  <- ps_match(dta, ...)          # build ps_match object
##   3. print(obj) / summary(obj)           # inspect diagnostics
##   4. obj$data                            # matched data frame (match == 1)
###############################################################################


#' Propensity Score Nearest-Neighbour Matching
#'
#' Performs greedy 1:1 or 1:k nearest-neighbour matching without replacement
#' on a pre-computed propensity score column.  Returns a `ps_match` object
#' whose `$data` slot is the **full** original dataset with a `match` column
#' set to `1` for matched patients and `0` for unmatched patients.
#'
#' **1:k matching.** With `ratio = k`, controls are taken in rounds: every
#' treated patient, in the random order set by `seed`, takes its nearest
#' eligible control, then each takes a second in the same order, and so on to
#' `k`, as the SAS greedy macros do. A treated patient that finds fewer than
#' `k` controls inside the caliper keeps the ones it found (`$meta$n_short`
#' counts them), so match sets can differ in size. The matched sample is then
#' analysed with the weight `match_wt`: `1` for a treated patient and
#' `1 / m` for each of the `m` controls in its set, so each set's controls
#' together count as one patient. `smd_after` uses that weight.
#'
#' **Estimand.** Every treated patient looks for a control, so the matched
#' sample targets the average treatment effect on the treated (ATT). A treated
#' patient who finds no control within the caliper, or none at all once the
#' controls run out, is dropped, and the estimand shifts to the treated
#' patients who could be matched, in practice those inside common support.
#' `$meta$n_unmatched` counts them; when it is not zero, say which population
#' the estimate describes. With `ratio > 1`, a set short of `k` controls keeps
#' its treated patient, so it does not move the estimand, provided the
#' analysis uses `match_wt`.
#'
#' **Ties.** Treated patients are visited in a random order set by `seed`.
#' When two or more remaining controls are equally close to a treated patient
#' (within `1e-12` on the score scale), the one with the smallest `id_col`
#' value is taken, so the choice does not depend on the row order of the
#' controls. The same rule applies in every round of a 1:k match. The random
#' visiting order is drawn once over the treated rows as they stand, so
#' reordering the treated rows can change the pairs for one `seed`.
#' Only controls within the caliper are candidates, so a tie is broken among
#' eligible controls.
#'
#' The `$tables` slot contains standardised mean difference (SMD) tables
#' before and after matching, and group counts. `hvtiPlotR::hv_mirror_hist()`
#' reads `$data` directly, and `hvtiPlotR::hv_balance()` reads the object
#' itself (hvtiPlotR 2.8.10 or later).
#'
#' A patient with a missing treatment or a missing score cannot be matched.
#' Those rows stay in `$data` with `match_col` set to `0`, are left out of the
#' treated and control pools, the SMD tables and the group counts, and one
#' warning states how many there are. `$meta$n_excluded` keeps the count.
#'
#' @param data           A data frame.  Must contain `treatment_col`,
#'   `score_col`, and `id_col`.
#' @param treatment_col  Name of the binary treatment column (0/1 or
#'   logical).  Required: it has no default, because a study's
#'   column name never is one. Omitting it is deprecated, warns once per
#'   session and still means `"tavr"`, for one release.
#' @param score_col      Name of the numeric propensity score column, on the
#'   scale named by `scale`: probabilities in \[0, 1\] for
#'   `scale = "probability"`, or logits (any finite value, such as the
#'   `logit_t` column [ps_logistic()] appends) for `scale = "logit"`.
#'   Default `"prob_t"`.
#' @param id_col         Name of the patient identifier column.
#'   Default `"id"`.
#' @param caliper        Maximum allowable difference in `score_col`, on its
#'   own scale, for a match to be accepted.  `NULL` (default) imposes no
#'   caliper unless `caliper_sd` is given.  Give at most one of `caliper` and
#'   `caliper_sd`.
#' @param covariate_cols Character vector of covariate columns for SMD
#'   diagnostics, used as given.  A 0/1 or logical column takes the binary
#'   standardized difference, a factor or character column the categorical
#'   one of [ps_stddiff()] (one row per column), any other numeric column the
#'   Gaussian one.  If `NULL` (default), every numeric, logical, factor or
#'   character column that varies is used, except identifier-like text columns
#'   (every value different), `treatment_col`, `score_col`, `id_col`,
#'   `match_col` and the fixed columns this package appends (`prob_t`,
#'   `logit_t`, `mt_wt`, `iptw`, `pair_id`, `match_wt`, `quintile`, `decile`,
#'   `bs`, `cluster`).
#' @param match_col      Name of the output match-indicator column appended
#'   to `$data`.  Default `"match"`.  If the column already exists it is
#'   overwritten.  It cannot be `"pair_id"`, nor `"match_wt"` when
#'   `ratio > 1`.
#' @param ratio          The most controls matched to each treated patient:
#'   one whole number, at least `1`.  Default `1` (1:1 pairs).  Above `1`,
#'   controls are taken in rounds and `match_wt` is appended; see 1:k
#'   matching above.
#' @param seed           Seed for the random shuffling of treated-patient
#'   order that reduces order-dependence. `NULL` (default) or one whole number. With a
#'   seed, the random number stream is set to `abs(seed)` immediately before the draws,
#'   the result is reproducible whatever ran earlier in the session, the
#'   caller's stream is restored afterwards, and the seed is kept in
#'   `$meta$seed`. With `NULL` the draws come from the caller's stream and
#'   advance it, and `$meta$seed` is `NA`.
#'
#' @param treated_level The value of `treatment_col` that is treated. `NULL`
#'   (default) requires a 0/1 or logical column and takes 1 or `TRUE`. Give a
#'   value, for example `"transcatheter"`, to use a column holding any two
#'   values.
#' @param scale          The scale `score_col` is on, and so the scale distances
#'   and the caliper are measured on: `"probability"` (default) or `"logit"`.
#'   The recommended caliper, 0.2 standard deviations of the logit of the
#'   propensity score (Austin 2011), needs `scale = "logit"`.
#' @param caliper_sd     Caliper in pooled standard-deviation units of
#'   `score_col`: the caliper applied is `caliper_sd * sqrt((var_t + var_c) / 2)`,
#'   where `var_t` and `var_c` are the variances of `score_col` among treated
#'   and control patients (missing values dropped).  `NULL` (default) uses
#'   `caliper` instead.  `scale = "logit", caliper_sd = 0.2`
#'   is the Austin (2011) recommendation.
#' @references Austin PC (2011). Optimal caliper widths for propensity-score
#'   matching when estimating differences in means and differences in
#'   proportions in observational studies. *Pharmaceutical Statistics*,
#'   10(2), 150--161.  \doi{10.1002/pst.433}
#' @param covariates Deprecated: the old name of `covariate_cols`. It still works, and
#'   warns once per session, for one release.
#' @return An object of class `c("ps_match", "ps_data")` with:
#' \describe{
#'   \item{`$data`}{The full input data frame with `match_col` and `pair_id`
#'     appended.  `match_col` is `1` for matched patients and `0` otherwise.
#'     `pair_id` is an integer identifying the match set each patient belongs
#'     to: a treated patient and its one control, or its controls when
#'     `ratio > 1` (`NA` for unmatched patients).  When `ratio > 1`,
#'     `match_wt` is appended too: `1` for matched treated patients, `1 / m`
#'     for a control in a set of `m` controls, `NA` for unmatched patients.
#'     Filter to `match == 1` to obtain the matched subset.}
#'   \item{`$meta`}{Named list: `treatment_col`, `treated_level` (the value of
#'     `treatment_col` taken as treated), `score_col`, `id_col`, `match_col`,
#'     `pair_id_col`, `scale`, `caliper` (the absolute caliper applied, on
#'     `scale`), `caliper_sd`, `method`, `seed`, `n_total`, `n_excluded` (rows
#'     with a missing treatment or score), `n_matched` (the number of match
#'     sets, so the number of matched treated patients), `n_unmatched`
#'     (treated patients left without a match; unmatched controls are not
#'     counted), `ratio`, `weight_col` (`"match_wt"`, or `NA` when
#'     `ratio = 1`) and `n_short` (treated patients matched to fewer than
#'     `ratio` controls; `0` when `ratio = 1`).}
#'   \item{`$tables`}{Named list: `smd_before`, `smd_after` (`variable`,
#'     `smd`; weighted by `match_wt` when `ratio > 1`), `group_counts_before`,
#'     `group_counts_after` (`group`, `treated`, `n`, counting rows, so
#'     controls can outnumber treated when `ratio > 1`), and, when
#'     `ratio > 1`, `set_sizes` (`n_controls` from 1 to `ratio`, `n_sets`).
#'     Group tables name each group by its value in `treatment_col` (`0`/`1`,
#'     `FALSE`/`TRUE`, or the two values when `treated_level` is given) and
#'     carry a logical `treated` column.}
#' }
#'
#' @seealso [ps_weight()], [sample_ps_data()],
#'   `hvtiPlotR::hv_mirror_hist()`, `hvtiPlotR::hv_balance()`
#'
#' @examples
#' dta <- sample_ps_data(n = 200, seed = 42)
#'
#' # 1. Build the matched object
#' obj <- ps_match(dta, treatment_col = "tavr")
#'
#' # 2. Inspect diagnostics
#' print(obj)
#' summary(obj)
#'
#' # 3. Extract the full data (with match indicator)
#' head(obj$data)
#' table(obj$data$match)
#'
#' # 4. Matched subset only
#' matched <- obj$data[obj$data$match == 1L, ]
#' nrow(matched)
#'
#' # 5. Match on the logit with a 0.2 SD caliper (Austin 2011)
#' dta$logit_t <- stats::qlogis(dta$prob_t)
#' obj_logit <- ps_match(dta, treatment_col = "tavr", score_col = "logit_t",
#'                       scale = "logit", caliper_sd = 0.2)
#' obj_logit$meta$caliper
#'
#' # 6. Up to two controls per treated patient, in rounds
#' few <- dta[dta$tavr == 0L | dta$id %% 2L == 0L, ]
#' obj_k <- ps_match(few, treatment_col = "tavr", ratio = 2, seed = 1)
#' obj_k$tables$set_sizes
#' sets <- obj_k$data[obj_k$data$match == 1L, c("id", "tavr", "pair_id", "match_wt")]
#' head(sets[order(sets$pair_id), ])
#'
#' @export
ps_match <- function(data,
                     treatment_col,
                     score_col     = "prob_t",
                     id_col        = "id",
                     caliper       = NULL,
                     covariate_cols = NULL,
                     match_col     = "match",
                     ratio         = 1L,
                     seed          = NULL,
                     treated_level = NULL,
                     scale         = c("probability", "logit"),
                     caliper_sd    = NULL,
                     covariates) {
  if (!missing(covariates)) {
    covariate_cols <- .renamed_arg("ps_match", "covariates", "covariate_cols", covariates, !missing(covariate_cols))
  }
  covariates <- covariate_cols
  if (missing(treatment_col)) treatment_col <- .default_treatment_col("ps_match")

  # ---- Input validation ---------------------------------------------------
  .check_df(data)
  seed <- .seed_value(seed)
  .check_cols(data, c(treatment_col, score_col, id_col))
  treatment <- .treatment_indicator(data, treatment_col, treated_level, warn_na = FALSE)
  original_treatment <- data[[treatment_col]]
  data[[treatment_col]] <- treatment$trt
  scale <- match.arg(scale)
  if (scale == "probability") {
    .check_probability(data, score_col,
                       hint = "For a score on the logit scale, such as `logit_t`, set `scale = \"logit\"`.")
  } else if (!is.numeric(data[[score_col]]) || any(is.infinite(data[[score_col]]))) {
    stop(
      sprintf("ps_match(): Column `%s` must contain finite numeric logits.", score_col),
      call. = FALSE
    )
  } else if (all(data[[score_col]] >= 0 & data[[score_col]] <= 1, na.rm = TRUE)) {
    warning(
      sprintf(paste(
      "ps_match(): Every value of `%s` lies in [0, 1], so it looks like a probability, but `scale = \"logit\"`",
      "expects logits, such as `score_col = \"logit_t\"`."
    ), score_col),
      call. = FALSE
    )
  }

  if (!is.null(caliper) &&
      (!is.numeric(caliper) || length(caliper) != 1L || is.na(caliper) || caliper <= 0)) {
    stop(
      "ps_match(): `caliper` must be a positive number or NULL.",
      call. = FALSE
    )
  }
  if (!is.null(caliper_sd)) {
    if (!is.numeric(caliper_sd) || length(caliper_sd) != 1L || is.na(caliper_sd) || caliper_sd <= 0) {
      stop(
        "ps_match(): `caliper_sd` must be a positive number or NULL.",
        call. = FALSE
      )
    }
    if (!is.null(caliper)) {
      stop(
        "ps_match(): Give at most one of `caliper` and `caliper_sd`.",
        call. = FALSE
      )
    }
    is_t <- as.integer(data[[treatment_col]]) == 1L
    pooled_sd <- sqrt((stats::var(data[[score_col]][is_t], na.rm = TRUE) +
                         stats::var(data[[score_col]][!is_t], na.rm = TRUE)) / 2)
    caliper <- caliper_sd * pooled_sd
  }
  if (!is.numeric(ratio) || length(ratio) != 1L || !is.finite(ratio) || ratio < 1 || ratio != round(ratio)) {
    stop(
      sprintf("ps_match(): `ratio` must be one whole number of at least 1, not `ratio = %s`.",
              paste(deparse(ratio), collapse = "")),
      call. = FALSE
    )
  }
  ratio <- as.integer(ratio)
  if (identical(match_col, "pair_id")) {
    stop(
      "ps_match(): `match_col` cannot be \"pair_id\": the match-set id is written there.",
      call. = FALSE
    )
  }
  if (ratio > 1L && identical(match_col, "match_wt")) {
    stop(
      "ps_match(): `match_col` cannot be \"match_wt\" when `ratio > 1`: the matched-set weight is written there.",
      call. = FALSE
    )
  }

  # ---- Warn if pair_id column already exists in input data ---------------
  if ("pair_id" %in% names(data)) {
    warning(
      "ps_match(): Input data already contains a column named 'pair_id'. It will be overwritten.",
      call. = FALSE
    )
  }
  if (ratio > 1L && "match_wt" %in% names(data)) {
    warning(
      "ps_match(): Input data already contains a column named 'match_wt'. It will be overwritten.",
      call. = FALSE
    )
  }

  # ---- Split treated / control -------------------------------------------
  trt <- as.integer(data[[treatment_col]])
  ps  <- data[[score_col]]
  excluded <- .warn_excluded(is.na(trt) | is.na(ps), treatment_col, score_col, "matching")

  idx_t <- which(trt == 1L & !excluded)   # treated rows
  idx_c <- which(trt == 0L & !excluded)   # control rows

  ps_t <- ps[idx_t]
  ps_c <- ps[idx_c]
  # Ties: controls equally close to a treated patient go to the smallest id_col
  # value, so the choice does not depend on the controls' row order.
  id_rank_c <- rank(data[[id_col]][idx_c], ties.method = "first", na.last = TRUE)

  # ---- Nearest-neighbour matching (greedy, without replacement) ----------
  # Rounds: every treated patient, in one random order, takes its nearest
  # eligible control before any takes a second, as the SAS greedy macros do.
  n_t        <- length(idx_t)
  set_c      <- integer(length(idx_c))   # treated position each control went to; 0 = still free
  n_ctrl     <- integer(n_t)             # controls found by each treated patient
  first_rank <- integer(n_t)             # order of each treated patient's first control: the set id
  n_sets     <- 0L

  # Randomise treated order to reduce order-dependence.
  # Use seed if supplied for reproducibility.
  if (!is.null(seed)) withr::local_seed(seed)
  order_t <- sample(seq_len(n_t))

  for (round in seq_len(ratio)) {
    for (i in order_t) {
      # Missed a control last round: the pool only shrinks, so it cannot find one now.
      if (n_ctrl[i] < round - 1L) next
      remaining_idx <- which(set_c == 0L)
      if (length(remaining_idx) == 0L) break

      dists     <- abs(ps_t[i] - ps_c[remaining_idx])
      # The caliper goes first: a control within the tie tolerance of the nearest
      # one but outside the caliper must not displace an eligible one (#122).
      if (!is.null(caliper)) {
        remaining_idx <- remaining_idx[dists <= caliper]
        dists         <- dists[dists <= caliper]
      }
      if (!length(dists)) next
      tied      <- which(dists <= min(dists) + 1e-12)
      best_pos  <- tied[which.min(id_rank_c[remaining_idx[tied]])]  # position within remaining_idx
      best      <- remaining_idx[best_pos]    # index into idx_c

      set_c[best] <- i
      n_ctrl[i]   <- n_ctrl[i] + 1L
      if (n_ctrl[i] == 1L) {
        n_sets        <- n_sets + 1L
        first_rank[i] <- n_sets
      }
    }
  }

  matched_t <- which(n_ctrl > 0L)
  matched_t <- matched_t[order(first_rank[matched_t])]
  used_c    <- which(set_c > 0L)
  pair_t    <- idx_t[matched_t]
  pair_c    <- idx_c[used_c]

  # ---- Build output data frame -------------------------------------------
  out <- data
  out[[match_col]] <- 0L
  out[[match_col]][c(pair_t, pair_c)] <- 1L

  # Match-set identifier: 1..n_sets for matched rows, shared by a treated
  # patient and its controls; NA for unmatched rows.
  out[["pair_id"]] <- NA_integer_
  if (length(pair_t) > 0L) {
    out[["pair_id"]][pair_t] <- first_rank[matched_t]
    out[["pair_id"]][pair_c] <- first_rank[set_c[used_c]]
  }

  # Matched-analysis weight, 1:k only: treated 1, each control 1 / (controls in its set).
  weight_col <- NA_character_
  if (ratio > 1L) {
    weight_col <- "match_wt"
    out[[weight_col]] <- NA_real_
    out[[weight_col]][pair_t] <- 1
    out[[weight_col]][pair_c] <- 1 / n_ctrl[set_c[used_c]]
  }

  # ---- SMD diagnostics ---------------------------------------------------
  if (is.null(covariates)) {
    covariates <- .default_covariates(data, c(treatment_col, score_col, id_col, match_col))
  }

  # Type each covariate once, so smd_before and smd_after use the same formula.
  types <- .covariate_types(data[!excluded, , drop = FALSE], covariates)
  smd_before <- .smd_table(data[!excluded, , drop = FALSE], treatment_col, covariates, types = types)

  matched_rows <- out[[match_col]] == 1L
  smd_after    <- .smd_table(out[matched_rows, ], treatment_col, covariates,
                             weight_col = if (ratio > 1L) weight_col, types = types)

  n_matched_t <- length(pair_t)
  n_matched_c <- length(pair_c)

  group_labels <- treatment$labels
  out[[treatment_col]] <- original_treatment
  group_counts_before <- data.frame(
    group   = group_labels,
    treated = c(FALSE, TRUE),
    n       = c(length(idx_c), length(idx_t))
  )
  group_counts_after <- data.frame(
    group   = group_labels,
    treated = c(FALSE, TRUE),
    n       = c(n_matched_c, n_matched_t)
  )

  tables <- list(
    smd_before           = smd_before,
    smd_after            = smd_after,
    group_counts_before  = group_counts_before,
    group_counts_after   = group_counts_after
  )
  if (ratio > 1L) {
    tables$set_sizes <- data.frame(n_controls = seq_len(ratio),
                                   n_sets     = tabulate(n_ctrl[n_ctrl > 0L], nbins = ratio))
  }

  # ---- Assemble ps_data object -------------------------------------------
  new_ps_data(
    data = out,
    meta = list(
      treatment_col = treatment_col,
      treated_level = treatment$labels[[2L]],
      score_col     = score_col,
      id_col        = id_col,
      match_col     = match_col,
      pair_id_col   = "pair_id",
      scale         = scale,
      caliper       = caliper,
      caliper_sd    = caliper_sd,
      method        = sprintf("nearest-neighbour 1:%d", ratio),
      seed          = if (is.null(seed)) NA_integer_ else seed,
      n_total       = nrow(data),
      n_excluded    = sum(excluded),
      n_matched     = n_matched_t,   # matched sets, so matched treated patients
      n_unmatched   = length(idx_t) - n_matched_t,
      ratio         = ratio,
      weight_col    = weight_col,
      n_short       = sum(n_ctrl > 0L & n_ctrl < ratio)
    ),
    tables = tables,
    subclass = "ps_match",
    provenance = .provenance("nearest-neighbour matching", seed)
  )
}
