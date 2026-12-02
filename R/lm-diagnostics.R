###############################################################################
## lm-diagnostics.R
##
## Fit diagnostics for fit_logistic() bundles: the tables SAS PROC LOGISTIC
## prints for a fit, and the decile table the group's %deciles macro adds.
###############################################################################


#' Map a model's design columns to the effects they belong to
#'
#' Reads the model frame the model stores, so the design is the one it was
#' fitted to, whichever imputation it came from.
#'
#' @param model A fitted [stats::glm()], [MASS::polr()] or [nnet::multinom()]
#'   that kept its model frame.
#' @return A character vector named by design column: the effect (term label)
#'   each column belongs to, `NA` for the intercept.
#' @keywords internal
.design_effects <- function(model) {
  tt <- stats::delete.response(stats::terms(model))
  design <- stats::model.matrix(tt, model$model, contrasts.arg = model$contrasts)
  labels <- attr(tt, "term.labels")
  assign <- attr(design, "assign")
  effects <- rep.int(NA_character_, length(assign))
  effects[assign > 0L] <- labels[assign[assign > 0L]]
  stats::setNames(effects, colnames(design))
}


#' The effect each coefficient of a normalized model belongs to
#'
#' @param terms Coefficient names, as [.model_components()] returns them.
#' @param design_effects Output of [.design_effects()].
#' @param model The fitted model, for a nominal model's response levels.
#' @param family Model family.
#' @return A character vector parallel to `terms`; `NA` for an intercept or an
#'   ordinal threshold, which no effect test includes.
#' @keywords internal
.term_effects <- function(terms, design_effects, model, family) {
  keys <- names(design_effects)
  values <- unname(design_effects)
  if (identical(family, "nominal")) {
    levels <- rownames(stats::coef(model))
    if (is.null(levels)) levels <- model$lev[[2L]]
    keys <- unlist(lapply(levels, function(level) paste0(level, ":", keys)), use.names = FALSE)
    values <- rep(values, times = length(levels))
  }
  values[match(terms, keys)]
}


#' Wald chi-square that a set of coefficients is zero
#'
#' @param estimate Coefficient vector.
#' @param covariance Its covariance matrix.
#' @return One number.
#' @keywords internal
.wald_chisq <- function(estimate, covariance) {
  drop(crossprod(estimate, solve(covariance, estimate)))
}


#' Pooled Wald test across imputations (the D1 statistic)
#'
#' Li, Raghunathan and Rubin's (1991) test that a set of coefficients is zero,
#' from each imputation's estimates and covariance. It is the test SAS
#' `PROC MIANALYZE` reports for a `TEST` statement with the `MULT` option.
#'
#' @param estimates List of coefficient vectors, one per imputation.
#' @param covariances List of covariance matrices, one per imputation.
#' @param index Positions of the coefficients tested.
#' @return A named numeric vector: `statistic` (an F statistic), `df`,
#'   `df_den` and `p.value`.
#' @keywords internal
.pooled_wald <- function(estimates, covariances, index) {
  m <- length(estimates)
  k <- length(index)
  q <- do.call(rbind, lapply(estimates, function(estimate) unname(estimate[index])))
  qbar <- colMeans(q)
  ubar <- Reduce(`+`, lapply(covariances, function(v) v[index, index, drop = FALSE])) / m
  between <- stats::cov(q)
  r <- (1 + 1 / m) * sum(diag(between %*% solve(ubar))) / k
  statistic <- drop(crossprod(qbar, solve(ubar, qbar))) / (k * (1 + r))
  t <- k * (m - 1)
  df_den <- if (r <= 0) {
    Inf
  } else if (t > 4) {
    4 + (t - 4) * (1 + (1 - 2 / t) / r)^2
  } else {
    t * (1 + 1 / k) * (1 + 1 / r)^2 / 2
  }
  c(statistic = statistic, df = k, df_den = df_den,
    p.value = stats::pf(statistic, k, df_den, lower.tail = FALSE))
}


#' Analysed response of a fitted logistic model
#'
#' @param model A fitted [stats::glm()], [MASS::polr()] or [nnet::multinom()].
#' @return A list: `y`, the analysed response as level positions (1 for the
#'   first level), and `counts`, the number analysed at each level.
#' @keywords internal
.analysed_response <- function(model) {
  if (inherits(model, "glm")) {
    y <- as.integer(model$y) + 1L
    n_levels <- 2L
  } else if (inherits(model, "polr")) {
    y <- as.integer(model$model[[1L]])
    n_levels <- length(model$lev)
  } else {
    indicator <- model$residuals + model$fitted.values
    # A two-level multinom() keeps one probability column, as a vector or as
    # an n x 1 matrix: the second level's.
    if (NCOL(indicator) == 1L) indicator <- cbind(1 - as.vector(indicator), as.vector(indicator))
    y <- max.col(round(indicator), ties.method = "first")
    n_levels <- ncol(indicator)
  }
  list(y = y, counts = tabulate(y, nbins = n_levels))
}


#' The AIC, SC and -2 log L of a fit and of its intercept-only model
#'
#' The intercept-only model keeps the fit's offset and, without an intercept,
#' is the offset alone, as PROC LOGISTIC's is. A [stats::glm()] reports that
#' model's deviance itself. For [MASS::polr()] and [nnet::multinom()] it is
#' computed from the response counts, which holds only with intercepts and no
#' offset; otherwise the intercept-only column is `NA`.
#'
#' @param model Fitted model.
#' @param n_parameters Number of estimated parameters, intercepts included.
#' @return A data frame in the layout of PROC LOGISTIC's Model Fit Statistics.
#' @keywords internal
.fit_statistics <- function(model, n_parameters) {
  counts <- .analysed_response(model)$counts
  n <- sum(counts)
  tt <- stats::terms(model)
  intercept <- attr(tt, "intercept") == 1L
  if (inherits(model, "glm")) {
    null_m2 <- model$null.deviance
    null_k <- as.integer(intercept)
  } else if (!is.null(attr(tt, "offset")) || (!intercept && !inherits(model, "polr"))) {
    null_m2 <- null_k <- NA_real_
  } else {
    seen <- counts[counts > 0L]
    null_m2 <- -2 * sum(seen * log(seen / n))
    null_k <- length(counts) - 1L
  }
  model_m2 <- -2 * as.numeric(stats::logLik(model))
  data.frame(
    criterion = c("AIC", "SC", "-2 Log L"),
    intercept_only = c(null_m2 + 2 * null_k, null_m2 + null_k * log(n), null_m2),
    intercept_and_covariates = c(model_m2 + 2 * n_parameters, model_m2 + n_parameters * log(n), model_m2),
    stringsAsFactors = FALSE
  )
}


#' Concordance of a score with an ordered response
#'
#' Every pair of patients with different responses is concordant when the one
#' with the higher response has the higher score, discordant when it has the
#' lower score, and tied otherwise. These are the counts behind PROC
#' LOGISTIC's Association of Predicted Probabilities and Observed Responses,
#' computed exactly, as SAS does with `BINWIDTH=0`. By default SAS first rounds
#' the probabilities into bins 0.002 wide, which moves its `c` in about the
#' third decimal.
#'
#' @param score Numeric score, larger meaning a higher response is predicted.
#' @param y Response as level positions.
#' @return A one-row data frame.
#' @keywords internal
.concordance <- function(score, y) {
  levels <- sort(unique(y))
  concordant <- discordant <- tied <- pairs <- 0
  for (a in seq_along(levels)[-length(levels)]) {
    for (b in seq.int(a + 1L, length(levels))) {
      low <- score[y == levels[[a]]]
      high <- score[y == levels[[b]]]
      n_pairs <- length(low) * length(high)
      ranks <- rank(c(low, high), ties.method = "average")
      wins <- sum(ranks[length(low) + seq_along(high)]) - length(high) * (length(high) + 1) / 2
      values <- unique(c(low, high))
      ties <- sum(tabulate(match(low, values), length(values)) *
                    tabulate(match(high, values), length(values)))
      concordant <- concordant + wins - ties / 2
      tied <- tied + ties
      discordant <- discordant + n_pairs - (wins - ties / 2) - ties
      pairs <- pairs + n_pairs
    }
  }
  n <- length(y)
  data.frame(
    pairs = pairs,
    percent_concordant = 100 * concordant / pairs,
    percent_discordant = 100 * discordant / pairs,
    percent_tied = 100 * tied / pairs,
    somers_d = (concordant - discordant) / pairs,
    gamma = (concordant - discordant) / (concordant + discordant),
    tau_a = (concordant - discordant) / (n * (n - 1) / 2),
    c = (concordant + tied / 2) / pairs
  )
}


#' The Hosmer-Lemeshow partition, as PROC LOGISTIC forms it
#'
#' Patients are sorted by predicted probability and placed, a block of equal
#' probabilities at a time, into groups of about a tenth of the cohort. A block
#' joins the current group while the group holds fewer than the target and
#' half the block still fits; otherwise it starts the next group. A last group
#' no larger than half the target is merged into the one before.
#'
#' @param p Predicted probability of the event.
#' @param y Event indicator, 0 or 1.
#' @return A data frame, one row per group.
#' @keywords internal
.hosmer_lemeshow_partition <- function(p, y) {
  n <- length(p)
  order <- order(p)
  p <- p[order]
  y <- y[order]
  block <- cumsum(c(TRUE, diff(p) != 0))
  block_size <- tabulate(block)
  target <- floor(0.1 * n + 0.5)
  block_group <- integer(length(block_size))
  group <- 1L
  filled <- 0
  for (j in seq_along(block_size)) {
    if (j > 1L && !(filled < target && filled + floor(0.5 * block_size[[j]]) <= target)) {
      group <- group + 1L
      filled <- 0
    }
    block_group[[j]] <- group
    filled <- filled + block_size[[j]]
  }
  row_group <- block_group[block]
  last <- max(row_group)
  if (last > 1L && sum(row_group == last) <= floor(0.05 * n)) {
    row_group[row_group == last] <- last - 1L
  }
  groups <- sort(unique(row_group))
  data.frame(
    group = seq_along(groups),
    n = vapply(groups, function(g) sum(row_group == g), numeric(1L)),
    events_observed = vapply(groups, function(g) sum(y[row_group == g]), numeric(1L)),
    events_expected = vapply(groups, function(g) sum(p[row_group == g]), numeric(1L)),
    nonevents_observed = vapply(groups, function(g) sum(1 - y[row_group == g]), numeric(1L)),
    nonevents_expected = vapply(groups, function(g) sum(1 - p[row_group == g]), numeric(1L))
  )
}


#' The decile table of the group's %deciles macro
#'
#' Patients are ranked by predicted probability into `groups` groups as
#' `PROC RANK GROUPS= TIES=MEAN` ranks them, and each group's expected events
#' (the sum of its probabilities) are set against its observed events. The
#' p-value is the macro's `%CHISQGF`: a chi-square of observed against expected
#' events and non-events, whose square root is referred to a t distribution on
#' the group's size less one. The first row, `decile` `NA`, is the whole cohort,
#' as `PROC SUMMARY` prints it.
#'
#' @param p Predicted probability of the event.
#' @param y Event indicator, 0 or 1.
#' @param groups Number of groups.
#' @return A data frame.
#' @keywords internal
.decile_table <- function(p, y, groups = 10L) {
  n <- length(p)
  decile <- floor(rank(p, ties.method = "average") * groups / (n + 1))
  row <- function(rows, label) {
    cases <- sum(rows)
    expected <- sum(p[rows])
    observed <- sum(y[rows])
    z <- sqrt((observed - expected)^2 / expected + ((cases - observed) - (cases - expected))^2 / (cases - expected))
    data.frame(
      decile = label,
      cases = cases,
      expected = expected,
      mean_probability = expected / cases,
      observed = observed,
      mean_event = observed / cases,
      abs_diff = expected - observed,
      pct_diff = expected / cases - observed / cases,
      p.value = if (cases > 1) 2 * stats::pt(z, cases - 1, lower.tail = FALSE) else NA_real_,
      min_probability = min(p[rows]),
      max_probability = max(p[rows])
    )
  }
  do.call(rbind, c(
    list(row(rep.int(TRUE, n), NA_integer_)),
    lapply(sort(unique(decile)), function(d) row(decile == d, as.integer(d)))
  ))
}


#' Score test of the proportional-odds assumption
#'
#' The test PROC LOGISTIC prints for a cumulative-logit model: the score
#' statistic, at the proportional-odds estimates, for the model that gives each
#' cumulative logit its own slopes, using that model's observed information
#' (the negative Hessian of its log-likelihood), as `PROC LOGISTIC` does.
#'
#' @param model A fitted [MASS::polr()] logit model.
#' @return A named numeric vector: `statistic`, `df` and `p.value`.
#' @keywords internal
.proportional_odds_test <- function(model) {
  design <- stats::model.matrix(model)
  design <- design[, colnames(design) != "(Intercept)", drop = FALSE]
  y <- as.integer(model$model[[1L]])
  n_cuts <- length(model$zeta)
  # The offset stays in every cumulative logit, fixed, as it is in the fit.
  offset <- stats::model.offset(model$model)
  if (is.null(offset)) offset <- 0
  eta <- outer(-(drop(design %*% stats::coef(model)) + offset), model$zeta, `+`)
  cumulative <- cbind(0, stats::plogis(eta), 1)
  probability <- cumulative[, -1L, drop = FALSE] - cumulative[, -(n_cuts + 2L), drop = FALSE]
  density <- stats::dlogis(eta)
  # The logistic density's derivative, for the observed information.
  slope <- density * (1 - 2 * stats::plogis(eta))
  z <- cbind(1, design)
  q <- ncol(z)
  score <- numeric(n_cuts * q)
  information <- matrix(0, n_cuts * q, n_cuts * q)
  # Cut k bounds category k from above and category k + 1 from below. The
  # information is the OBSERVED one, the negative Hessian, as PROC LOGISTIC
  # uses: the expected information gives a different statistic.
  for (k in seq_len(n_cuts)) {
    ik <- (k - 1L) * q + seq_len(q)
    upper <- y == k
    lower <- y == k + 1L
    p_upper <- probability[, k]
    p_lower <- probability[, k + 1L]
    weight <- (upper / p_upper - lower / p_lower) * density[, k]
    score[ik] <- colSums(z * weight)
    curvature <- upper * (density[, k]^2 / p_upper^2 - slope[, k] / p_upper) +
      lower * (density[, k]^2 / p_lower^2 + slope[, k] / p_lower)
    information[ik, ik] <- crossprod(z * curvature, z)
    if (k < n_cuts) {
      il <- ik + q
      # Only category k + 1 depends on both cut k and cut k + 1.
      block <- crossprod(z * (-lower * density[, k] * density[, k + 1L] / p_lower^2), z)
      information[ik, il] <- block
      information[il, ik] <- t(block)
    }
  }
  statistic <- drop(crossprod(score, solve(information, score)))
  df <- ncol(design) * (n_cuts - 1L)
  c(statistic = statistic, df = df, p.value = stats::pchisq(statistic, df, lower.tail = FALSE))
}


#' Fit diagnostics for a fit_logistic() bundle
#'
#' @param models Fitted models, one per imputation, named by imputation.
#' @param family Model family.
#' @return A named list of tables.
#' @keywords internal
.logistic_diagnostics <- function(models, family) {
  labels <- names(models)
  if (is.null(labels) || any(!nzchar(labels))) labels <- as.character(seq_along(models))
  components <- lapply(models, .model_components, family = family)
  estimates <- lapply(components, `[[`, "estimate")
  covariances <- lapply(components, `[[`, "covariance")
  terms <- names(estimates[[1L]])
  effect <- .term_effects(terms, .design_effects(models[[1L]]), models[[1L]], family)
  tested <- which(!is.na(effect))
  effects <- unique(effect[tested])
  pooled <- length(models) > 1L

  fit_statistics <- do.call(rbind, lapply(seq_along(models), function(i) {
    cbind(imputation = labels[[i]], .fit_statistics(models[[i]], length(estimates[[i]])),
          stringsAsFactors = FALSE)
  }))

  test_row <- function(imputation, test, statistic, df, df_den, p_value) {
    data.frame(imputation = imputation, test = test, statistic = statistic, df = as.numeric(df),
               df_den = df_den, p.value = p_value, stringsAsFactors = FALSE)
  }
  # An intercept-only model has nothing to test: PROC LOGISTIC prints no global
  # or Type 3 test for it, and these tables keep their columns with no rows.
  empty <- test_row(character(), character(), numeric(), numeric(), numeric(), numeric())
  global_tests <- if (!length(tested)) empty else do.call(rbind, lapply(seq_along(models), function(i) {
    m2 <- fit_statistics[fit_statistics$imputation == labels[[i]] & fit_statistics$criterion == "-2 Log L", ]
    lr <- m2$intercept_only - m2$intercept_and_covariates
    wald <- .wald_chisq(estimates[[i]][tested], covariances[[i]][tested, tested, drop = FALSE])
    k <- length(tested)
    rbind(
      test_row(labels[[i]], "Likelihood Ratio", lr, k, NA_real_, stats::pchisq(lr, k, lower.tail = FALSE)),
      test_row(labels[[i]], "Wald", wald, k, NA_real_, stats::pchisq(wald, k, lower.tail = FALSE))
    )
  }))
  if (pooled && length(tested)) {
    d1 <- .pooled_wald(estimates, covariances, tested)
    global_tests <- rbind(global_tests, test_row("pooled", "Wald (D1)", d1[["statistic"]], d1[["df"]],
                                                 d1[["df_den"]], d1[["p.value"]]))
  }

  type3_empty <- cbind(effect = character(), empty, stringsAsFactors = FALSE)
  type3 <- do.call(rbind, c(list(type3_empty), lapply(effects, function(e) {
    index <- which(effect == e)
    rows <- do.call(rbind, lapply(seq_along(models), function(i) {
      wald <- .wald_chisq(estimates[[i]][index], covariances[[i]][index, index, drop = FALSE])
      test_row(labels[[i]], "Wald", wald, length(index), NA_real_,
               stats::pchisq(wald, length(index), lower.tail = FALSE))
    }))
    if (pooled) {
      d1 <- .pooled_wald(estimates, covariances, index)
      rows <- rbind(rows, test_row("pooled", "Wald (D1)", d1[["statistic"]], d1[["df"]],
                                   d1[["df_den"]], d1[["p.value"]]))
    }
    cbind(effect = e, rows, stringsAsFactors = FALSE)
  })))

  out <- list(fit_statistics = fit_statistics, global_tests = global_tests, type3 = type3)

  if (family %in% c("binary", "ordinal")) {
    out$association <- do.call(rbind, lapply(seq_along(models), function(i) {
      model <- models[[i]]
      response <- .analysed_response(model)
      score <- if (inherits(model, "polr")) {
        drop(model$fitted.values %*% seq_len(ncol(model$fitted.values)))
      } else {
        model$fitted.values
      }
      cbind(imputation = labels[[i]], .concordance(score, response$y), stringsAsFactors = FALSE)
    }))
  }

  if (identical(family, "binary")) {
    partitions <- lapply(seq_along(models), function(i) {
      cbind(imputation = labels[[i]],
            .hosmer_lemeshow_partition(models[[i]]$fitted.values, models[[i]]$y),
            stringsAsFactors = FALSE)
    })
    out$hosmer_lemeshow <- do.call(rbind, lapply(partitions, function(part) {
      statistic <- sum((part$events_observed - part$events_expected)^2 / part$events_expected +
                         (part$nonevents_observed - part$nonevents_expected)^2 / part$nonevents_expected)
      df <- nrow(part) - 2
      # Fewer than three groups, as when every probability is the same, leave
      # no degrees of freedom; PROC LOGISTIC then reports no test either.
      if (df < 1) statistic <- df <- NA_real_
      data.frame(imputation = part$imputation[[1L]], statistic = statistic, df = df,
                 p.value = if (is.na(df)) NA_real_ else stats::pchisq(statistic, df, lower.tail = FALSE),
                 stringsAsFactors = FALSE)
    }))
    out$hosmer_lemeshow_partition <- do.call(rbind, partitions)
    out$deciles <- do.call(rbind, lapply(seq_along(models), function(i) {
      cbind(imputation = labels[[i]], .decile_table(models[[i]]$fitted.values, models[[i]]$y),
            stringsAsFactors = FALSE)
    }))
  }

  if (identical(family, "ordinal") && inherits(models[[1L]], "polr") && length(tested)) {
    out$proportional_odds <- do.call(rbind, lapply(seq_along(models), function(i) {
      po <- .proportional_odds_test(models[[i]])
      data.frame(imputation = labels[[i]], statistic = po[["statistic"]], df = po[["df"]],
                 p.value = po[["p.value"]], stringsAsFactors = FALSE)
    }))
  }
  out
}
