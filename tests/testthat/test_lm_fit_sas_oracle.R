###############################################################################
## test_lm_fit_sas_oracle.R
##
## The fit tables fit_logistic() adds to $tables, against the independent
## SAS 9.4M8 run of fixtures/lm-sas-fit/generate-fit-fixtures.sas on the same
## synthetic input as the model oracle. $tables$deciles is not covered: it is
## the group's %deciles macro, which the program does not run.
###############################################################################

sas_fit_oracle <- function(file) {
  utils::read.csv(testthat::test_path("fixtures", "lm-sas-fit", file))
}

fit_oracle_input <- function() {
  d <- utils::read.csv(testthat::test_path("fixtures", "lm-sas", "input.csv"))
  # The program's three-level CLASS effect, cut from x2 the same way.
  d$band <- cut(d$x2, c(-Inf, 0, 1, Inf), labels = c("low", "mid", "high"))
  d
}

expect_oracle <- function(actual, expected, tolerance) {
  testthat::expect_identical(length(actual), length(expected))
  testthat::expect_lt(max(abs(as.numeric(actual) - as.numeric(expected))), tolerance)
}

# A SAS GlobalTests table holds Likelihood Ratio, Score and Wald rows; R reports
# the first and last.
expect_global_tests <- function(actual, expected, tolerance) {
  expected <- expected[match(actual$test, expected$Test), ]
  testthat::expect_identical(actual$test, c("Likelihood Ratio", "Wald"))
  expect_oracle(actual$statistic, expected$ChiSq, tolerance)
  testthat::expect_identical(as.numeric(actual$df), as.numeric(expected$DF))
  expect_oracle(actual$p.value, expected$ProbChiSq, tolerance)
}

expect_fit_statistics <- function(actual, expected, tolerance) {
  expected <- expected[match(actual$criterion, expected$Criterion), ]
  testthat::expect_identical(actual$criterion, c("AIC", "SC", "-2 Log L"))
  expect_oracle(actual$intercept_only, expected$InterceptOnly, tolerance)
  expect_oracle(actual$intercept_and_covariates, expected$InterceptAndCovariates, tolerance)
}

# SAS prints the association table in two label/value column pairs.
expect_association <- function(actual, expected, tolerance) {
  value <- function(label) {
    c(expected$nValue1[expected$Label1 == label], expected$nValue2[expected$Label2 == label])
  }
  expect_oracle(actual$percent_concordant, value("Percent Concordant"), tolerance)
  expect_oracle(actual$percent_discordant, value("Percent Discordant"), tolerance)
  expect_oracle(actual$percent_tied, value("Percent Tied"), tolerance)
  expect_oracle(actual$pairs, value("Pairs"), tolerance)
  expect_oracle(actual$somers_d, value("Somers' D"), tolerance)
  expect_oracle(actual$gamma, value("Gamma"), tolerance)
  expect_oracle(actual$tau_a, value("Tau-a"), tolerance)
  expect_oracle(actual$c, value("c"), tolerance)
}

test_that("the controlled SAS fit-oracle run is complete and clean", {
  expected <- paste0(c(
    "binary-fit", "binary-global", "binary-association", "binary-hl-partition", "binary-hl",
    "binary-odds-ratios", "binary-type3", "binary-band-global", "ordinal-fit", "ordinal-global",
    "ordinal-association", "ordinal-po", "nominal-fit", "nominal-global", "nominal-type3",
    "mi-fit", "mi-global", "mi-association", "mi-hl", "pooled-mult", "sas-environment"
  ), ".csv")
  fixture_dir <- testthat::test_path("fixtures", "lm-sas-fit")
  expect_length(expected, 21L)
  expect_true(all(file.exists(file.path(fixture_dir, expected))))

  summary <- readLines(file.path(fixture_dir, "sas-run-summary.txt"), warn = FALSE)
  expect_true("csv_outputs=21" %in% summary)
  expect_true("errors=0" %in% summary)
  expect_true("warnings=0" %in% summary)
  expect_true("completion_marker=LM_FIT_ORACLE_COMPLETE expected_outputs=21" %in% summary)

  environment <- sas_fit_oracle("sas-environment.csv")
  expect_identical(environment$product_version, "9.04.01M8P02222023")
  expect_identical(environment$platform, "Linux")
})

# Tolerances: the fixtures are unformatted exports at GCONV=1e-12. Each
# tolerance holds a 10x margin or more over the largest difference measured on
# 2026-12-02. Counts and the association statistics agree to 1e-13; the fit
# statistics, Hosmer-Lemeshow and the proportional-odds test to 1e-9. Wald
# statistics and odds-ratio limits rest on the covariance, which glm() leaves
# about 1e-6 from SAS's; nnet::multinom() converges more loosely still.

test_that("binary fit tables agree with the SAS oracle", {
  d <- fit_oracle_input()
  one <- d[d$imputation == 1L, ]
  fit <- fit_logistic(binary ~ x1_imp + x2, one, family = "binary",
                      outcome_levels = c(0, 1), event_level = 1)

  expect_fit_statistics(fit$tables$fit_statistics, sas_fit_oracle("binary-fit.csv"), 1e-6)
  expect_global_tests(fit$tables$global_tests, sas_fit_oracle("binary-global.csv"), 1e-5)
  # BINWIDTH=0: SAS counts pairs exactly, as R does.
  expect_association(fit$tables$association, sas_fit_oracle("binary-association.csv"), 1e-8)

  hl <- sas_fit_oracle("binary-hl.csv")
  expect_oracle(fit$tables$hosmer_lemeshow$statistic, hl$ChiSq, 1e-6)
  expect_identical(as.numeric(fit$tables$hosmer_lemeshow$df), as.numeric(hl$DF))
  expect_oracle(fit$tables$hosmer_lemeshow$p.value, hl$ProbChiSq, 1e-6)

  partition <- sas_fit_oracle("binary-hl-partition.csv")
  ours <- fit$tables$hosmer_lemeshow_partition
  expect_identical(as.integer(ours$group), as.integer(partition$Group))
  expect_identical(as.integer(ours$n), as.integer(partition$Total))
  expect_identical(as.numeric(ours$events_observed), as.numeric(partition$EventsObserved))
  expect_identical(as.numeric(ours$nonevents_observed), as.numeric(partition$NoneventsObserved))
  expect_oracle(ours$events_expected, partition$EventsExpected, 1e-6)
  expect_oracle(ours$nonevents_expected, partition$NoneventsExpected, 1e-6)

  odds <- sas_fit_oracle("binary-odds-ratios.csv")
  estimates <- fit$tables$estimates[match(odds$Effect, fit$tables$estimates$term), ]
  expect_oracle(estimates$odds_ratio, odds$OddsRatioEst, 1e-6)
  expect_oracle(estimates$odds_ratio_low, odds$LowerCL, 1e-5)
  expect_oracle(estimates$odds_ratio_high, odds$UpperCL, 1e-5)
})

test_that("Type 3 tests on one and two degrees of freedom agree with the SAS oracle", {
  d <- fit_oracle_input()
  one <- d[d$imputation == 1L, ]
  fit <- fit_logistic(binary ~ x1_imp + band, one, family = "binary",
                      outcome_levels = c(0, 1), event_level = 1)

  type3 <- sas_fit_oracle("binary-type3.csv")
  ours <- fit$tables$type3[match(type3$Effect, fit$tables$type3$effect), ]
  expect_identical(as.numeric(ours$df), as.numeric(type3$DF))
  # glm() stops at its own deviance criterion, looser than GCONV=1e-12, so a
  # Wald statistic on the CLASS effect differs by about 2e-5.
  expect_oracle(ours$statistic, type3$WaldChiSq, 2e-4)
  expect_oracle(ours$p.value, type3$ProbChiSq, 2e-4)
  expect_global_tests(fit$tables$global_tests, sas_fit_oracle("binary-band-global.csv"), 2e-4)
})

test_that("ordinal fit tables and the proportional-odds test agree with the SAS oracle", {
  skip_if_not_installed("MASS")
  d <- fit_oracle_input()
  one <- d[d$imputation == 1L, ]
  fit <- fit_logistic(ordinal ~ x1_imp + x2, one, family = "ordinal",
                      outcome_levels = c("low", "mid", "high"))

  expect_fit_statistics(fit$tables$fit_statistics, sas_fit_oracle("ordinal-fit.csv"), 1e-6)
  expect_global_tests(fit$tables$global_tests, sas_fit_oracle("ordinal-global.csv"), 1e-5)
  # SAS refuses BINWIDTH=0 for a polytomous response; 1e-6 splits every pair.
  expect_association(fit$tables$association, sas_fit_oracle("ordinal-association.csv"), 1e-8)

  # The score test uses the observed information. With the expected information,
  # which 0.2.5 used, the statistic here is 0.00570 against SAS's 0.00512.
  po <- sas_fit_oracle("ordinal-po.csv")
  expect_oracle(fit$tables$proportional_odds$statistic, po$ChiSq, 1e-8)
  expect_identical(as.numeric(fit$tables$proportional_odds$df), as.numeric(po$DF))
  expect_oracle(fit$tables$proportional_odds$p.value, po$ProbChiSq, 1e-8)
})

test_that("nominal fit tables and Type 3 agree with the SAS oracle", {
  skip_if_not_installed("nnet")
  d <- fit_oracle_input()
  one <- d[d$imputation == 1L, ]
  fit <- fit_logistic(nominal ~ x1_imp + band, one, family = "nominal",
                      outcome_levels = c("a", "b", "c"), reference_level = "a")

  # nnet::multinom() converges more loosely than GCONV=1e-12: its Wald
  # statistics sit about 1e-4 from SAS's.
  expect_fit_statistics(fit$tables$fit_statistics, sas_fit_oracle("nominal-fit.csv"), 1e-6)
  expect_global_tests(fit$tables$global_tests, sas_fit_oracle("nominal-global.csv"), 2e-3)
  type3 <- sas_fit_oracle("nominal-type3.csv")
  ours <- fit$tables$type3[match(type3$Effect, fit$tables$type3$effect), ]
  expect_identical(as.numeric(ours$df), as.numeric(type3$DF))
  expect_oracle(ours$statistic, type3$WaldChiSq, 2e-3)
  expect_oracle(ours$p.value, type3$ProbChiSq, 2e-3)
})

test_that("multiply imputed fit tables and the pooled D1 tests agree with the SAS oracle", {
  d <- fit_oracle_input()
  fit <- fit_logistic(binary ~ x1_imp + x2, d, family = "binary", imputation_col = "imputation",
                      outcome_levels = c(0, 1), event_level = 1)

  sas_fit <- sas_fit_oracle("mi-fit.csv")
  sas_global <- sas_fit_oracle("mi-global.csv")
  sas_association <- sas_fit_oracle("mi-association.csv")
  sas_hl <- sas_fit_oracle("mi-hl.csv")
  for (i in 1:3) {
    expect_fit_statistics(fit$tables$fit_statistics[fit$tables$fit_statistics$imputation == i, ],
                          sas_fit[sas_fit$imputation == i, ], 1e-6)
    global <- fit$tables$global_tests
    expect_global_tests(global[global$imputation == as.character(i), ],
                        sas_global[sas_global$imputation == i, ], 1e-5)
    expect_association(fit$tables$association[fit$tables$association$imputation == as.character(i), ],
                       sas_association[sas_association$imputation == i, ], 1e-8)
    hl <- fit$tables$hosmer_lemeshow
    expect_oracle(hl$statistic[hl$imputation == as.character(i)], sas_hl$ChiSq[sas_hl$imputation == i], 1e-6)
  }

  # PROC MIANALYZE's TEST ... / MULT: the slopes jointly, then each alone. With
  # three nearly identical imputations r is tiny, so the denominator degrees of
  # freedom run to 1e7 and beyond; 0.2.5 squared (1 + r) where Li, Raghunathan
  # and Rubin square (1 + 1/r), and reported about 3.
  mult <- sas_fit_oracle("pooled-mult.csv")
  global <- fit$tables$global_tests
  type3 <- fit$tables$type3
  pooled <- rbind(
    global[global$imputation == "pooled", c("statistic", "df", "df_den", "p.value")],
    type3[type3$imputation == "pooled" & type3$effect == "x1_imp", c("statistic", "df", "df_den", "p.value")],
    type3[type3$imputation == "pooled" & type3$effect == "x2", c("statistic", "df", "df_den", "p.value")]
  )
  expect_identical(mult$Test, c("slopes", "x1_imp", "x2"))
  expect_identical(as.numeric(pooled$df), as.numeric(mult$NumDF))
  expect_lt(max(abs(pooled$statistic / mult$FValue - 1)), 1e-5)
  expect_lt(max(abs(pooled$df_den / mult$DenDF - 1)), 1e-4)
  expect_oracle(pooled$p.value, mult$ProbF, 1e-4)
})
