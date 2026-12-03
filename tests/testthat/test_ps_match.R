###############################################################################
## test_ps_match.R
##
## Tests for ps_match().
###############################################################################

dta <- sample_ps_data(n = 100, seed = 42)

# ---- Class and structure ----------------------------------------------------

test_that("ps_match() returns a ps_match / ps_data object", {
  obj <- ps_match(dta)
  expect_s3_class(obj, "ps_match")
  expect_s3_class(obj, "ps_data")
})

test_that("ps_match() object has $data, $meta, $tables slots", {
  obj <- ps_match(dta)
  expect_true(!is.null(obj$data))
  expect_true(!is.null(obj$meta))
  expect_true(!is.null(obj$tables))
})

# ---- $data ------------------------------------------------------------------

test_that("$data has the same number of rows as the input", {
  obj <- ps_match(dta)
  expect_equal(nrow(obj$data), nrow(dta))
})

test_that("$data gains a 'match' column with values 0 or 1", {
  obj <- ps_match(dta)
  expect_true("match" %in% names(obj$data))
  expect_true(all(obj$data$match %in% c(0L, 1L)))
})

test_that("matched subset has equal group sizes", {
  obj <- ps_match(dta)
  matched <- obj$data[obj$data$match == 1L, ]
  expect_equal(sum(matched$tavr == 1L), sum(matched$tavr == 0L))
})

# ---- $meta ------------------------------------------------------------------

test_that("$meta contains required keys", {
  obj <- ps_match(dta)
  expect_true(all(c("treatment_col", "score_col", "id_col", "match_col",
                    "method", "n_total", "n_matched", "n_unmatched") %in%
                    names(obj$meta)))
})

test_that("n_total equals nrow(data)", {
  obj <- ps_match(dta)
  expect_equal(obj$meta$n_total, nrow(dta))
})

test_that("n_matched + n_unmatched equals number of treated patients", {
  obj <- ps_match(dta)
  n_trt <- sum(dta$tavr == 1L)
  expect_equal(obj$meta$n_matched + obj$meta$n_unmatched, n_trt)
})

# ---- $tables ----------------------------------------------------------------

test_that("$tables contains smd_before and smd_after", {
  obj <- ps_match(dta)
  expect_true(all(c("smd_before", "smd_after",
                    "group_counts_before", "group_counts_after") %in%
                    names(obj$tables)))
})

test_that("SMD tables have 'variable' and 'smd' columns", {
  obj <- ps_match(dta)
  expect_true(all(c("variable", "smd") %in% names(obj$tables$smd_before)))
  expect_true(all(c("variable", "smd") %in% names(obj$tables$smd_after)))
})

# ---- Caliper ----------------------------------------------------------------

test_that("a caliper leaves unmatched a treated patient whose nearest control is farther away", {
  # Treated scores 0.30 and 0.80; control scores 0.31 and 0.50. Whichever
  # treated patient goes first, 0.30 takes 0.31 (distance 0.01) and the
  # nearest control left for 0.80 is 0.50, at distance 0.30.
  d <- data.frame(id = 1:4, tavr = c(1L, 1L, 0L, 0L), prob_t = c(0.30, 0.80, 0.31, 0.50), x = c(1, 2, 3, 5))
  expect_equal(ps_match(d, seed = 1)$meta$n_matched, 2L)
  for (seed in 1:5) {
    obj <- ps_match(d, caliper = 0.05, seed = seed)
    expect_equal(obj$meta$n_matched, 1L)
    expect_equal(obj$meta$n_unmatched, 1L)
    expect_equal(obj$data$match, c(1L, 0L, 1L, 0L))
  }
})

test_that("a caliper tighter than every treated-control distance matches zero pairs", {
  # The closest treated-control distance is 0.6 - 0.3 = 0.3, above the 0.1 caliper.
  d <- data.frame(id = 1:4, tavr = c(1L, 1L, 0L, 0L), prob_t = c(0.2, 0.3, 0.6, 0.7), x = c(1, 2, 3, 5))
  expect_no_error(obj <- ps_match(d, caliper = 0.1, seed = 1))
  expect_equal(obj$meta$n_matched, 0L)
  expect_equal(obj$meta$n_unmatched, 2L)
  expect_true(all(obj$data$match == 0L))
  expect_true(all(is.na(obj$data$pair_id)))
  expect_true(all(is.na(obj$tables$smd_after$smd)))
})

# ---- Custom column names ----------------------------------------------------

test_that("custom match_col name is respected", {
  obj <- ps_match(dta, match_col = "is_matched")
  expect_true("is_matched" %in% names(obj$data))
})

# ---- Input validation -------------------------------------------------------

test_that("ps_match() errors on non-data-frame input", {
  expect_error(ps_match(list(tavr = 1, prob_t = 0.5, id = 1)))
})

test_that("ps_match() errors on missing treatment column", {
  expect_error(ps_match(dta, treatment_col = "missing_col"))
})

test_that("ps_match() errors on non-binary treatment column", {
  bad <- dta
  bad$tavr <- 2L
  expect_error(ps_match(bad))
})

test_that("ps_match() errors on out-of-range propensity score", {
  bad <- dta
  bad$prob_t[1] <- 1.5
  expect_error(ps_match(bad))
})

test_that("ps_match() errors on invalid caliper", {
  expect_error(ps_match(dta, caliper = -0.1))
  expect_error(ps_match(dta, caliper = "a"))
})

test_that("ps_match() errors when ratio is not a whole number of at least 1", {
  expect_error(ps_match(dta, ratio = 0), "`ratio` must be one whole number")
})

test_that("group count tables name groups by their treatment value", {
  obj <- ps_match(dta)
  for (tbl in obj$tables[c("group_counts_before", "group_counts_after")]) {
    expect_named(tbl, c("group", "treated", "n"))
    expect_identical(tbl$group, c("0", "1"))
    expect_identical(tbl$treated, c(FALSE, TRUE))
  }
  expect_equal(obj$tables$group_counts_before$n, c(sum(dta$tavr == 0), sum(dta$tavr == 1)))
})

# ---- Logit scale ------------------------------------------------------------

test_that("scale = 'logit' gives the same pairs as the linear-rescale workaround", {
  d <- sample_ps_data(n = 300, seed = 42)
  d$logit_t <- stats::qlogis(d$prob_t)
  rng <- diff(range(d$logit_t))
  d$logit_01 <- (d$logit_t - min(d$logit_t)) / rng
  cal <- 0.2 * stats::sd(d$logit_t)

  obj_logit  <- ps_match(d, score_col = "logit_t", scale = "logit", caliper = cal, seed = 101)
  obj_manual <- ps_match(d, score_col = "logit_01", caliper = cal / rng, seed = 101)

  expect_identical(obj_logit$data$match, obj_manual$data$match)
  expect_identical(obj_logit$data$pair_id, obj_manual$data$pair_id)
  expect_lt(sum(obj_logit$data$match), nrow(d))  # the caliper actually binds
})

test_that("caliper_sd is pooled SD units of score_col on the chosen scale", {
  d <- sample_ps_data(n = 300, seed = 42)
  d$logit_t <- stats::qlogis(d$prob_t)
  pooled_sd <- sqrt((stats::var(d$logit_t[d$tavr == 1L]) + stats::var(d$logit_t[d$tavr == 0L])) / 2)
  obj_sd  <- ps_match(d, score_col = "logit_t", scale = "logit", caliper_sd = 0.2, seed = 101)
  obj_abs <- ps_match(d, score_col = "logit_t", scale = "logit", caliper = 0.2 * pooled_sd, seed = 101)
  expect_identical(obj_sd$data$pair_id, obj_abs$data$pair_id)
  expect_equal(obj_sd$meta$caliper, 0.2 * pooled_sd)
  expect_identical(obj_sd$meta$caliper_sd, 0.2)
  expect_identical(obj_sd$meta$scale, "logit")
})

test_that("matching on logit_t leaves prob_t and identifiers out of the default balance table", {
  d <- sample_ps_data(n = 300, seed = 42)
  d$logit_t <- stats::qlogis(d$prob_t)
  obj <- ps_match(d, score_col = "logit_t", scale = "logit", caliper_sd = 0.2, seed = 101)
  for (tbl in obj$tables[c("smd_before", "smd_after")]) {
    expect_false(any(c("prob_t", "logit_t", "id", "match", "pair_id") %in% tbl$variable))
  }
  explicit <- ps_match(d, score_col = "logit_t", scale = "logit", caliper_sd = 0.2, seed = 101,
                       covariate_cols = c("prob_t", "age"))
  expect_identical(explicit$tables$smd_before$variable, c("prob_t", "age"))
})

test_that("scale defaults to probability and still rejects values outside [0, 1]", {
  d <- dta
  d$logit_t <- stats::qlogis(d$prob_t)
  expect_identical(ps_match(d, seed = 1)$meta$scale, "probability")
  expect_error(ps_match(d, score_col = "logit_t"), "\\[0, 1\\]")
  expect_no_error(ps_match(d, score_col = "logit_t", scale = "logit"))
})

test_that("logit scale and caliper_sd reject bad input", {
  d <- dta
  d$logit_t <- stats::qlogis(d$prob_t)
  d$logit_t[1] <- Inf
  expect_error(ps_match(d, score_col = "logit_t", scale = "logit"), "finite")
  expect_error(ps_match(dta, scale = "odds"))
  expect_error(ps_match(dta, caliper_sd = -1), "caliper_sd")
  expect_error(ps_match(dta, caliper_sd = 0.2, caliper = 0.01), "at most one")
})

test_that("caliper_sd ignores patients with missing treatment", {
  d <- sample_ps_data(n = 300, seed = 42)
  d$logit_t <- stats::qlogis(d$prob_t)
  extra <- d[1L, ]
  extra$id <- max(d$id) + 1L
  extra$tavr <- NA
  extra$logit_t <- 50
  base <- ps_match(d, score_col = "logit_t", scale = "logit", caliper_sd = 0.2, seed = 101)
  with_na <- suppressWarnings(
    ps_match(rbind(d, extra), score_col = "logit_t", scale = "logit", caliper_sd = 0.2, seed = 101)
  )
  expect_equal(with_na$meta$caliper, base$meta$caliper)
})

test_that("scale = 'logit' warns when the score column looks like probabilities", {
  expect_warning(ps_match(dta, scale = "logit", seed = 1), "expects logits")
  d <- dta
  d$logit_t <- stats::qlogis(d$prob_t)
  expect_no_warning(ps_match(d, score_col = "logit_t", scale = "logit", seed = 1))
})

test_that("the probability-range error points at scale = 'logit'", {
  d <- dta
  d$logit_t <- stats::qlogis(d$prob_t)
  expect_error(ps_match(d, score_col = "logit_t"), "scale = \"logit\"", fixed = TRUE)
})

# A logit-scale match, and the same pairs read as a probability-scale match.
logit_pair <- function() {
  d <- sample_ps_data(n = 200, seed = 42)
  d$logit_t <- stats::qlogis(d$prob_t)
  m <- ps_match(d, score_col = "logit_t", scale = "logit", caliper_sd = 0.2, seed = 1)
  p <- m
  p$meta$score_col <- "prob_t"
  p$meta$scale <- "probability"
  list(logit = m, prob = p)
}

test_that("ps_support() back-transforms a logit-scale ps_match object", {
  mp <- logit_pair()
  s_logit <- ps_support(mp$logit)
  s_prob  <- ps_support(mp$prob)
  expect_equal(s_logit$tables, s_prob$tables)
  expect_equal(s_logit$meta$common_support, s_prob$meta$common_support)
  expect_identical(s_logit$data$weak_trim, s_prob$data$weak_trim)
})

test_that("sa_overlap() and sa_trim_sweep() back-transform a logit-scale ps_match object", {
  mp <- logit_pair()
  expect_equal(sa_overlap(mp$logit)$tables, sa_overlap(mp$prob)$tables)
  expect_equal(sa_overlap(mp$logit)$meta$overlap_region, sa_overlap(mp$prob)$meta$overlap_region)
  expect_equal(sa_trim_sweep(mp$logit)$tables, sa_trim_sweep(mp$prob)$tables)
})

test_that("ps_rmst() gives the same matched-pair analysis from a logit-scale ps_match object as from prob_t", {
  skip_if_not_installed("survival")
  mp <- logit_pair()
  for (k in names(mp)) {
    withr::with_seed(7, mp[[k]]$data$t <- stats::rexp(nrow(mp[[k]]$data), 0.2))
    mp[[k]]$data$e <- as.integer(mp[[k]]$data$t < 5)
  }
  r_logit <- ps_rmst(mp$logit, "t", "e", tau = 4, n_boot = 5, seed = 1)
  r_prob  <- ps_rmst(mp$prob, "t", "e", tau = 4, n_boot = 5, seed = 1)
  expect_identical(r_logit$meta$scale, "logit")
  expect_identical(r_logit$meta$resampling, "pair")
  expect_equal(r_logit$tables, r_prob$tables)
  # Score weights on a matched set are refused on either scale; ps_support() output, which is not a match,
  # carries the score-weight comparison in the next test.
  expect_error(ps_rmst(mp$logit, "t", "e", tau = 4, weights = "ATE", n_boot = 2), "unweighted")
})

test_that("ps_support() and ps_rmst() carry the score scale forward when chained", {
  skip_if_not_installed("survival")
  mp <- logit_pair()
  for (k in names(mp)) {
    withr::with_seed(7, mp[[k]]$data$t <- stats::rexp(nrow(mp[[k]]$data), 0.2))
    mp[[k]]$data$e <- as.integer(mp[[k]]$data$t < 5)
  }
  s_logit <- ps_support(mp$logit)
  s_prob  <- ps_support(mp$prob)
  expect_identical(s_logit$meta$scale, "logit")
  expect_identical(s_prob$meta$scale, "probability")
  expect_identical(ps_support(ps_support(mp$logit))$meta$scale, "logit")

  r_logit <- ps_rmst(s_logit, "t", "e", tau = 4, weights = c("ATO", "ATE"), n_boot = 2, seed = 1)
  r_prob  <- ps_rmst(s_prob, "t", "e", tau = 4, weights = c("ATO", "ATE"), n_boot = 2, seed = 1)
  expect_identical(r_logit$meta$scale, "logit")
  expect_equal(r_logit$tables, r_prob$tables)
  expect_equal(r_logit$data$w_ate, r_prob$data$w_ate)
  expect_equal(r_logit$data$w_ato, r_prob$data$w_ato)
  expect_lt(max(r_logit$data$w_ate), 1 / 1e-3)
  expect_equal(ps_support(r_logit)$tables, ps_support(r_prob)$tables)
  expect_equal(sa_overlap(s_logit)$tables, sa_overlap(s_prob)$tables)
})

test_that("ps_support() records scale = 'probability' when the input records none", {
  d <- sample_ps_data(n = 200, seed = 3)[, c("id", "tavr", "age", "ef")]
  expect_identical(ps_support(ps_logistic(tavr ~ age + ef, d))$meta$scale, "probability")
})

test_that("tied match distances go to the smallest id, whatever the row order", {
  d <- data.frame(id = c(1, 2, 3), tavr = c(1, 0, 0), prob_t = c(0.5, 0.4, 0.6), age = c(60, 70, 80))
  m1 <- ps_match(d, covariate_cols = "age", seed = 1)
  m2 <- ps_match(d[c(1, 3, 2), ], covariate_cols = "age", seed = 1)
  expect_identical(m1$data$id[m1$data$match == 1L & m1$data$tavr == 0], 2)
  expect_identical(m2$data$id[m2$data$match == 1L & m2$data$tavr == 0], 2)
})

test_that("the caliper is applied before the tie-break", {
  # PR #122 review: A is within the tie tolerance of B but outside the caliper.
  d <- data.frame(id = c(1, 2, 3), tavr = c(1, 0, 0), prob_t = c(0.5, 0.5 + 8e-13, 0.5))
  m <- ps_match(d, treatment_col = "tavr", caliper = 4e-13, covariate_cols = character(0), seed = 1)
  expect_identical(m$meta$n_matched, 1L)
  expect_identical(m$data$id[m$data$match == 1L & m$data$tavr == 0], 3)
})
