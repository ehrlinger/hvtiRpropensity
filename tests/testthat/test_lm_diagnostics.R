###############################################################################
## test_lm_diagnostics.R
##
## The fit tables fit_logistic() adds: fit statistics, global and Type 3 tests,
## association, Hosmer-Lemeshow, the %deciles table and the proportional-odds
## score test. Each is checked against an independent computation.
###############################################################################

diag_fixture <- function() {
  utils::read.csv(testthat::test_path("fixtures", "lm-sas", "input.csv"))
}

diag_binary <- function(data = NULL, formula = binary ~ x1_imp + x2, ...) {
  if (is.null(data)) {
    data <- diag_fixture()
    data <- data[data$imputation == 1L, ]
  }
  fit_logistic(formula, data, family = "binary", outcome_levels = c(0, 1), event_level = 1, ...)
}

test_that("each family gets its own set of fit tables", {
  skip_if_not_installed("MASS")
  skip_if_not_installed("nnet")
  d <- diag_fixture()
  one <- d[d$imputation == 1L, ]
  common <- c("estimates", "covariance", "by_imputation", "fit_status",
              "fit_statistics", "global_tests", "type3")
  expect_named(diag_binary()$tables,
               c(common, "association", "hosmer_lemeshow", "hosmer_lemeshow_partition", "deciles"))
  ordinal <- fit_logistic(ordinal ~ x1_imp + x2, one, family = "ordinal",
                          outcome_levels = c("low", "mid", "high"))
  expect_named(ordinal$tables, c(common, "association", "proportional_odds"))
  nominal <- fit_logistic(nominal ~ x1_imp + x2, one, family = "nominal",
                          outcome_levels = c("a", "b", "c"), reference_level = "a")
  expect_named(nominal$tables, common)
})

test_that("odds-ratio limits are the exponentiated Wald limits", {
  skip_if_not_installed("MASS")
  est <- diag_binary()$tables$estimates
  expect_equal(est$odds_ratio_low, exp(est$conf.low))
  expect_equal(est$odds_ratio_high, exp(est$conf.high))
  expect_identical(match(c("odds_ratio", "odds_ratio_low", "odds_ratio_high"), names(est)),
                   match("odds_ratio", names(est)) + 0:2)

  one <- diag_fixture()
  one <- one[one$imputation == 1L, ]
  ordinal <- fit_logistic(ordinal ~ x1_imp + x2, one, family = "ordinal",
                          outcome_levels = c("low", "mid", "high"))$tables$estimates
  threshold <- startsWith(ordinal$term, "threshold:")
  expect_true(all(is.na(ordinal$odds_ratio_low[threshold])))
  expect_false(anyNA(ordinal$odds_ratio_low[!threshold]))
})

test_that("binary fit statistics and global tests match glm()", {
  fit <- diag_binary()
  g <- fit$models[[1L]]
  fs <- fit$tables$fit_statistics
  k <- length(stats::coef(g))
  n <- length(g$y)
  model <- stats::setNames(fs$intercept_and_covariates, fs$criterion)
  null <- stats::setNames(fs$intercept_only, fs$criterion)
  expect_equal(model[["-2 Log L"]], g$deviance)
  expect_equal(model[["AIC"]], stats::AIC(g))
  expect_equal(model[["SC"]], g$deviance + k * log(n))
  expect_equal(null[["-2 Log L"]], g$null.deviance)
  expect_equal(null[["AIC"]], g$null.deviance + 2)

  gt <- fit$tables$global_tests
  lr <- gt[gt$test == "Likelihood Ratio", ]
  expect_equal(lr$statistic, g$null.deviance - g$deviance)
  expect_identical(lr$df, k - 1)
  b <- stats::coef(g)[-1L]
  v <- stats::vcov(g)[-1L, -1L]
  expect_equal(gt$statistic[gt$test == "Wald"], drop(t(b) %*% solve(v) %*% b))
})

test_that("Type 3 tests one coefficient as z squared and a factor jointly", {
  d <- diag_fixture()
  one <- d[d$imputation == 1L, ]
  one$band <- cut(one$x2, c(-Inf, 0, 1, Inf), labels = c("low", "mid", "high"))
  fit <- diag_binary(one, binary ~ x1_imp + band)
  t3 <- fit$tables$type3
  est <- fit$tables$estimates
  expect_identical(t3$effect, c("x1_imp", "band"))
  expect_equal(t3$statistic[t3$effect == "x1_imp"], est$statistic[est$term == "x1_imp"]^2)
  g <- fit$models[[1L]]
  idx <- c("bandmid", "bandhigh")
  b <- stats::coef(g)[idx]
  expect_equal(t3$statistic[t3$effect == "band"], drop(t(b) %*% solve(stats::vcov(g)[idx, idx]) %*% b))
  expect_identical(t3$df[t3$effect == "band"], 2)
})

test_that("nominal Type 3 tests an effect across every response level", {
  skip_if_not_installed("nnet")
  one <- diag_fixture()
  one <- one[one$imputation == 1L, ]
  fit <- fit_logistic(nominal ~ x1_imp + x2, one, family = "nominal",
                      outcome_levels = c("a", "b", "c"), reference_level = "a")
  t3 <- fit$tables$type3
  expect_identical(t3$df, c(2, 2))
  idx <- c("b:x2", "c:x2")
  b <- fit$tables$estimates$estimate[match(idx, fit$tables$estimates$term)]
  v <- fit$tables$covariance[idx, idx]
  expect_equal(t3$statistic[t3$effect == "x2"], drop(t(b) %*% solve(v) %*% b))
  expect_equal(fit$tables$fit_statistics$intercept_and_covariates[3L], fit$models[[1L]]$deviance)
})

brute_concordance <- function(score, y) {
  pairs <- conc <- disc <- tied <- 0
  for (i in seq_along(y)) for (j in seq_along(y)) {
    if (y[[i]] > y[[j]]) {
      pairs <- pairs + 1
      if (score[[i]] > score[[j]]) conc <- conc + 1
      else if (score[[i]] < score[[j]]) disc <- disc + 1
      else tied <- tied + 1
    }
  }
  c(pairs = pairs, c = (conc + tied / 2) / pairs, somers_d = (conc - disc) / pairs,
    percent_tied = 100 * tied / pairs)
}

test_that("association statistics count concordant pairs exactly", {
  score <- c(0.1, 0.4, 0.4, 0.35, 0.8, 0.8, 0.2, 0.6)
  y <- c(1L, 2L, 1L, 2L, 2L, 1L, 1L, 2L)
  got <- .concordance(score, y)
  ref <- brute_concordance(score, y)
  expect_equal(c(got$pairs, got$c, got$somers_d, got$percent_tied), unname(ref))

  y3 <- c(1L, 3L, 2L, 2L, 3L, 1L, 2L, 3L)
  got3 <- .concordance(score, y3)
  ref3 <- brute_concordance(score, y3)
  expect_equal(c(got3$pairs, got3$c, got3$somers_d, got3$percent_tied), unname(ref3))
})

test_that("the binary c-statistic agrees with validate_logistic() on the fitting data", {
  fit <- diag_binary()
  one <- diag_fixture()
  one <- one[one$imputation == 1L, ]
  expect_equal(fit$tables$association$c, validate_logistic(fit, one)$tables$performance$auc)
})

test_that("the ordinal association uses the predicted mean score", {
  skip_if_not_installed("MASS")
  one <- diag_fixture()
  one <- one[one$imputation == 1L, ]
  fit <- fit_logistic(ordinal ~ x1_imp + x2, one, family = "ordinal",
                      outcome_levels = c("low", "mid", "high"))
  m <- fit$models[[1L]]
  score <- drop(m$fitted.values %*% 1:3)
  ref <- brute_concordance(score, as.integer(m$model[[1L]]))
  expect_equal(fit$tables$association$c, unname(ref[["c"]]))
})

test_that("the Hosmer-Lemeshow partition keeps tied blocks whole and merges a small last group", {
  part <- .hosmer_lemeshow_partition(seq(0.01, 0.99, length.out = 100), rep(0:1, 50))
  expect_equal(part$n, rep(10, 10))

  p <- c(rep(0.1, 15), seq(0.2, 0.9, length.out = 85))
  part <- .hosmer_lemeshow_partition(p, rep(0:1, 50))
  expect_equal(part$n[[1L]], 15)
  expect_equal(sum(part$n), 100)

  # 103 patients: target 10, so the last group would hold 3 (<= 5) and merges.
  part <- .hosmer_lemeshow_partition(seq(0.01, 0.99, length.out = 103), rep(0:1, length.out = 103))
  expect_equal(part$n, c(rep(10, 9), 13))

  fit <- diag_binary()
  hl <- fit$tables$hosmer_lemeshow
  pt <- fit$tables$hosmer_lemeshow_partition
  expect_equal(hl$statistic, sum((pt$events_observed - pt$events_expected)^2 / pt$events_expected +
                                   (pt$nonevents_observed - pt$nonevents_expected)^2 / pt$nonevents_expected))
  expect_equal(hl$df, nrow(pt) - 2)
  expect_equal(sum(pt$n), length(fit$models[[1L]]$y))
})

test_that("the decile table groups as PROC RANK GROUPS=10 TIES=MEAN does", {
  p <- c(0.05, 0.1, 0.1, 0.2, 0.3, 0.3, 0.3, 0.5, 0.7, 0.9, 0.95)
  y <- c(0, 0, 1, 0, 0, 1, 0, 1, 1, 1, 1)
  tab <- .decile_table(p, y)
  rank_group <- floor(rank(p) * 10 / (length(p) + 1))
  expect_true(is.na(tab$decile[[1L]]))
  expect_identical(tab$decile[-1L], sort(unique(as.integer(rank_group))))
  expect_equal(tab$cases[-1L], as.vector(table(rank_group)))
  expect_equal(tab$expected[[1L]], sum(p))
  expect_equal(tab$observed[[1L]], sum(y))

  # %CHISQGF: sqrt of the observed-vs-expected chi-square on a t with n - 1 df.
  row <- tab[nrow(tab), ]
  z <- sqrt((row$observed - row$expected)^2 / row$expected +
              (row$observed - row$expected)^2 / (row$cases - row$expected))
  expect_equal(row$p.value, if (row$cases > 1) 2 * stats::pt(z, row$cases - 1, lower.tail = FALSE) else NA_real_)

  fit <- diag_binary()
  expect_equal(fit$tables$deciles$cases[[1L]], length(fit$models[[1L]]$y))

  # Imputed: one table per imputation, each over that imputation's own fit.
  mi <- diag_binary(diag_fixture(), imputation_col = "imputation")
  dec <- mi$tables$deciles
  expect_identical(unique(dec$imputation), c("1", "2", "3"))
  for (i in c("1", "2", "3")) {
    m <- mi$models[[i]]
    one <- dec[dec$imputation == i, ]
    expect_equal(one$cases[[1L]], length(m$y))
    expect_equal(one$expected[[1L]], sum(m$fitted.values))
  }
})

test_that("the proportional-odds score is the gradient of the unconstrained model", {
  skip_if_not_installed("MASS")
  one <- diag_fixture()
  one <- one[one$imputation == 1L, ]
  fit <- fit_logistic(ordinal ~ x1_imp + x2, one, family = "ordinal",
                      outcome_levels = c("low", "mid", "high"))
  m <- fit$models[[1L]]
  x <- stats::model.matrix(m)[, -1L]
  y <- as.integer(m$model[[1L]])
  loglik <- function(theta) {
    a <- theta[c(1L, 4L)]
    b1 <- theta[2:3]
    b2 <- theta[5:6]
    f1 <- stats::plogis(a[[1L]] + x %*% b1)
    f2 <- stats::plogis(a[[2L]] + x %*% b2)
    p <- cbind(f1, f2 - f1, 1 - f2)
    sum(log(p[cbind(seq_along(y), y)]))
  }
  theta0 <- c(m$zeta[[1L]], -stats::coef(m), m$zeta[[2L]], -stats::coef(m))
  numeric_score <- vapply(seq_along(theta0), function(i) {
    h <- 1e-6
    up <- theta0
    dn <- theta0
    up[[i]] <- up[[i]] + h
    dn[[i]] <- dn[[i]] - h
    (loglik(up) - loglik(dn)) / (2 * h)
  }, numeric(1L))
  # At the proportional-odds maximum the constrained directions score zero, so
  # the statistic is driven by the split slopes alone.
  expect_lt(abs(sum(numeric_score[c(2L, 5L)])), 1e-5)
  po <- fit$tables$proportional_odds
  expect_identical(po$df, 2)
  expect_gte(po$statistic, 0)

  set.seed(20261202)
  n <- 600
  z <- stats::rnorm(n)
  u <- stats::runif(n)
  # Non-proportional: z moves the lower cut strongly and the upper cut not at all.
  level <- ifelse(u < stats::plogis(-0.5 - 1.5 * z), 1L, ifelse(u < stats::plogis(1), 2L, 3L))
  sim <- data.frame(level = c("a", "b", "c")[level], z = z)
  bad <- fit_logistic(level ~ z, sim, family = "ordinal", outcome_levels = c("a", "b", "c"))
  expect_lt(bad$tables$proportional_odds$p.value, 1e-3)
})

test_that("pooled tests are Li, Raghunathan and Rubin's D1", {
  d <- diag_fixture()
  fit <- diag_binary(d, imputation_col = "imputation")
  gt <- fit$tables$global_tests
  expect_identical(unique(gt$imputation), c("1", "2", "3", "pooled"))
  pooled <- gt[gt$imputation == "pooled", ]
  # F statistics cross-checked against mice::D1() (mitml, method "D1") on 2026-12-02.
  expect_equal(pooled$statistic, 1.134253, tolerance = 1e-6)
  t3 <- fit$tables$type3
  expect_equal(t3$statistic[t3$imputation == "pooled" & t3$effect == "x1_imp"], 0.01440665, tolerance = 1e-6)

  # Identical imputations carry no between-imputation variance: D1 is the Wald
  # chi-square over its degrees of freedom, on infinite denominator df.
  one <- d[d$imputation == 1L, ]
  twin <- rbind(one, transform(one, imputation = 2L))
  same <- diag_binary(twin, imputation_col = "imputation")$tables$global_tests
  wald <- same$statistic[same$imputation == "1" & same$test == "Wald"]
  d1 <- same[same$imputation == "pooled", ]
  expect_equal(d1$statistic, wald / 2)
  expect_identical(d1$df_den, Inf)
  expect_equal(d1$p.value, stats::pchisq(wald, 2, lower.tail = FALSE))
})

test_that("an intercept-only model reports fit statistics and no tests", {
  fit <- diag_binary(formula = binary ~ 1)
  fs <- fit$tables$fit_statistics
  expect_equal(fs$intercept_only, fs$intercept_and_covariates)
  expect_identical(nrow(fit$tables$global_tests), 0L)
  expect_identical(nrow(fit$tables$type3), 0L)
  expect_named(fit$tables$type3, c("effect", "imputation", "test", "statistic", "df", "df_den", "p.value"))
  expect_equal(fit$tables$association$c, 0.5)
  expect_true(is.na(fit$tables$hosmer_lemeshow$p.value))
})

test_that("a two-level nominal model has the binary model's intercept-only fit", {
  skip_if_not_installed("nnet")
  one <- diag_fixture()
  one <- one[one$imputation == 1L, ]
  one$two <- c("a", "b")[one$binary + 1L]
  fit <- fit_logistic(two ~ x1_imp + x2, one, family = "nominal",
                      outcome_levels = c("a", "b"), reference_level = "a")
  ref <- stats::glm(binary ~ x1_imp + x2, stats::binomial(), one)
  fs <- fit$tables$fit_statistics
  expect_equal(fs$intercept_only[fs$criterion == "-2 Log L"], ref$null.deviance, tolerance = 1e-6)
  lr <- fit$tables$global_tests
  expect_equal(lr$statistic[lr$test == "Likelihood Ratio"], ref$null.deviance - ref$deviance, tolerance = 1e-5)
})

test_that("the intercept-only model keeps an offset and drops a missing intercept", {
  skip_if_not_installed("MASS")
  one <- diag_fixture()
  one <- one[one$imputation == 1L, ]
  for (f in list(binary ~ x1_imp + offset(x2), binary ~ 0 + x1_imp + x2)) {
    fit <- diag_binary(one, f)
    g <- fit$models[[1L]]
    gt <- fit$tables$global_tests
    expect_equal(gt$statistic[gt$test == "Likelihood Ratio"], g$null.deviance - g$deviance)
  }
  fs <- diag_binary(one, binary ~ 0 + x1_imp + x2)$tables$fit_statistics
  expect_equal(fs$intercept_only[fs$criterion == "AIC"], fs$intercept_only[fs$criterion == "-2 Log L"])

  # polr has no deviance for its offset-only model, so it reports none.
  po <- fit_logistic(ordinal ~ x1_imp + offset(x2), one, family = "ordinal",
                     outcome_levels = c("low", "mid", "high"))
  expect_true(all(is.na(po$tables$fit_statistics$intercept_only)))
  expect_true(is.na(po$tables$global_tests$statistic[po$tables$global_tests$test == "Likelihood Ratio"]))
})

test_that("the proportional-odds statistic matches an independent numerical computation", {
  skip_if_not_installed("MASS")
  withr::local_seed(1)
  n <- 150
  x1 <- stats::rnorm(n)
  x2 <- stats::rbinom(n, 1, 0.4)
  u <- stats::runif(n)
  lev <- ifelse(u < stats::plogis(-0.5 - x1), 1L,
                ifelse(u < stats::plogis(0.8 - 0.3 * x1 + 0.5 * x2), 2L,
                       ifelse(u < stats::plogis(2 - 0.6 * x1), 3L, 4L)))
  sim <- data.frame(y = c("a", "b", "c", "d")[lev], x1 = x1, x2 = x2, off = stats::runif(n, -1, 1))
  independent <- function(fit) {
    m <- fit$models[[1L]]
    z <- cbind(1, stats::model.matrix(m)[, -1L, drop = FALSE])
    off <- stats::model.offset(m$model)
    if (is.null(off)) off <- rep(0, nrow(z))
    y <- as.integer(m$model[[1L]])
    cuts <- length(m$zeta)
    q <- ncol(z)
    theta <- unlist(lapply(seq_len(cuts), function(k) c(m$zeta[[k]], -stats::coef(m))))
    # polr: P(Y <= k) = plogis(zeta_k - x'b - offset).
    probs <- function(th, i) {
      eta <- vapply(seq_len(cuts), function(k) sum(z[i, ] * th[(k - 1L) * q + seq_len(q)]), numeric(1L)) - off[[i]]
      diff(c(0, stats::plogis(eta), 1))
    }
    grad <- function(i, j) {
      vapply(seq_along(theta), function(l) {
        up <- theta
        dn <- theta
        up[[l]] <- up[[l]] + 1e-6
        dn[[l]] <- dn[[l]] - 1e-6
        (log(probs(up, i)[[j]]) - log(probs(dn, i)[[j]])) / 2e-6
      }, numeric(1L))
    }
    # The implied probabilities are the fitted ones, offset included.
    implied <- t(vapply(seq_along(y), function(i) probs(theta, i), numeric(cuts + 1L)))
    expect_equal(unname(implied), unname(m$fitted.values), tolerance = 1e-8)
    score <- Reduce(`+`, lapply(seq_along(y), function(i) grad(i, y[[i]])))
    # The OBSERVED information, as PROC LOGISTIC uses: the negative Hessian of
    # the total log-likelihood, by central differences. An expected-information
    # check agreed with the expected-information code and missed SAS by 11%.
    loglik <- function(th) sum(vapply(seq_along(y), function(i) log(probs(th, i)[[y[[i]]]]), numeric(1L)))
    h <- 1e-4
    nth <- length(theta)
    info <- matrix(0, nth, nth)
    for (a in seq_len(nth)) {
      for (b in a:nth) {
        shift <- function(sa, sb) {
          th <- theta
          th[[a]] <- th[[a]] + sa * h
          th[[b]] <- th[[b]] + sb * h
          loglik(th)
        }
        info[a, b] <- -(shift(1, 1) - shift(1, -1) - shift(-1, 1) + shift(-1, -1)) / (4 * h^2)
        info[b, a] <- info[a, b]
      }
    }
    drop(crossprod(score, solve(info, score)))
  }
  fit <- fit_logistic(y ~ x1 + x2, sim, family = "ordinal", outcome_levels = c("a", "b", "c", "d"))
  expect_equal(fit$tables$proportional_odds$statistic, independent(fit), tolerance = 1e-5)
  expect_identical(fit$tables$proportional_odds$df, 4)
  offset_fit <- fit_logistic(y ~ x1 + x2 + offset(off), sim, family = "ordinal",
                             outcome_levels = c("a", "b", "c", "d"))
  expect_equal(offset_fit$tables$proportional_odds$statistic, independent(offset_fit), tolerance = 1e-5)
})
