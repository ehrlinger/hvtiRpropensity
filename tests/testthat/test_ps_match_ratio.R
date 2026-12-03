###############################################################################
## test_ps_match_ratio.R
##
## 1:k matching in ps_match(): rounds, variable set size, match_wt, weighted
## smd_after, and the two downstream functions that assumed pairs.
###############################################################################

# A seed whose visiting order over two treated patients is (1, 2), found the way
# ps_match() draws it, so the hand-worked examples below do not rest on luck.
seed_12 <- Find(function(s) identical(withr::with_seed(s, sample(seq_len(2L))), 1:2), 1:100)

# T1 = 0.50 and T2 = 0.53 (ids 1, 2); controls C1..C4 (ids 3..6).
toy <- data.frame(
  id  = 1:6,
  trt = c(1L, 1L, 0L, 0L, 0L, 0L),
  ps  = c(0.50, 0.53, 0.51, 0.52, 0.40, 0.70),
  x   = c(1, 2, 3, 4, 5, 6)
)

# sample_ps_data() has equal arms, so a 1:k match needs most treated rows dropped.
few_treated <- function(n, seed) {
  d <- sample_ps_data(n = n, seed = seed)
  d[d$tavr == 0L | seq_len(nrow(d)) %% 3L == 0L, ]
}

ctrl_ids <- function(obj, treated_id) {
  d <- obj$data
  set <- d$pair_id[d$id == treated_id]
  sort(d$id[d$trt == 0L & d$pair_id %in% set])
}

# ---- ratio = 1 is unchanged ------------------------------------------------

# The fixture was saved by 0.2.6 on macOS, and on that machine this branch's output is identical() to it.
# sample_ps_data() draws age, ef and prob_t through libm functions whose last bits differ across platforms,
# so elsewhere the inputs, and the caliper computed from them, differ in the 16th digit. The matching
# decisions must not: match and pair_id are compared exactly, the doubles to testthat's tolerance.
test_that("ratio = 1 output matches 0.2.6: the same pairs, the same diagnostics", {
  fx <- readRDS(test_path("fixtures", "ps-match", "ratio1-main-0.2.6.rds"))
  dta <- sample_ps_data(n = 200, seed = 42)
  dta$logit_t <- stats::qlogis(dta$prob_t)
  cfg <- list(plain = list(seed = 1), seed7 = list(seed = 7), cal = list(seed = 3, caliper = 0.02),
              logit_sd = list(seed = 11, score_col = "logit_t", scale = "logit", caliper_sd = 0.2))
  for (nm in names(cfg)) {
    o <- do.call(ps_match, c(list(dta, treatment_col = "tavr"), cfg[[nm]]))
    expect_identical(o$data$match, fx[[nm]]$data$match, label = nm)
    expect_identical(o$data$pair_id, fx[[nm]]$data$pair_id, label = nm)
    expect_identical(names(o$data), names(fx[[nm]]$data), label = nm)
    expect_equal(o$data, fx[[nm]]$data, label = nm)
    expect_equal(o$tables, fx[[nm]]$tables, label = nm)
    kept <- setdiff(names(fx[[nm]]$meta), "provenance")  # provenance carries a timestamp
    expect_equal(o$meta[kept], fx[[nm]]$meta[kept], label = nm)
    expect_identical(o$meta$ratio, 1L)
  }
})

test_that("ratio = 1 and ratio = 1L agree and write no match_wt", {
  a <- ps_match(toy, "trt", score_col = "ps", ratio = 1, seed = 5)
  b <- ps_match(toy, "trt", score_col = "ps", ratio = 1L, seed = 5)
  expect_identical(a$data, b$data)
  expect_false("match_wt" %in% names(a$data))
  expect_identical(a$meta$weight_col, NA_character_)
  expect_identical(a$meta$method, "nearest-neighbour 1:1")
})

# ---- Rounds ----------------------------------------------------------------

test_that("controls are taken in rounds, not k at a time", {
  # Round 1: T1 takes C1 (0.51), then T2 takes C2 (0.52).
  # Round 2: T1 takes C3 (0.40, 0.10 away), T2 takes C4 (0.70).
  # Filling at once would give T1 {C1, C2} and T2 {C3, C4}.
  obj <- ps_match(toy, "trt", score_col = "ps", ratio = 2, seed = seed_12)
  expect_identical(ctrl_ids(obj, 1L), c(3L, 5L))
  expect_identical(ctrl_ids(obj, 2L), c(4L, 6L))
  expect_identical(obj$meta$ratio, 2L)
  expect_identical(obj$meta$method, "nearest-neighbour 1:2")
  expect_identical(obj$meta$n_matched, 2L)
  expect_identical(obj$meta$n_unmatched, 0L)
  expect_identical(obj$meta$n_short, 0L)
})

test_that("the caliper holds in every round and a short set is kept", {
  # Caliper 0.15: round 2 leaves T2 only C4, 0.17 away, so T2 keeps one control.
  obj <- ps_match(toy, "trt", score_col = "ps", ratio = 2, caliper = 0.15, seed = seed_12)
  expect_identical(ctrl_ids(obj, 1L), c(3L, 5L))
  expect_identical(ctrl_ids(obj, 2L), 4L)
  expect_identical(obj$data$match, c(1L, 1L, 1L, 1L, 1L, 0L))
  expect_identical(obj$meta$n_short, 1L)
  expect_identical(obj$meta$n_unmatched, 0L)
  expect_identical(obj$tables$set_sizes, data.frame(n_controls = 1:2, n_sets = c(1L, 1L)))
})

test_that("a treated patient with no control in reach is unmatched, not short", {
  d <- rbind(toy, data.frame(id = 7L, trt = 1L, ps = 0.95, x = 7))
  obj <- ps_match(d, "trt", score_col = "ps", ratio = 2, caliper = 0.15, seed = 4)
  expect_true(is.na(obj$data$pair_id[obj$data$id == 7L]))
  expect_identical(obj$meta$n_unmatched, 1L)
})

test_that("ties in a later round go to the smallest id", {
  d <- data.frame(id = c(1L, 10L, 12L, 11L), trt = c(1L, 0L, 0L, 0L), ps = c(0.5, 0.5, 0.6, 0.6), x = 1:4)
  obj <- ps_match(d, "trt", score_col = "ps", ratio = 2, seed = 1)
  expect_identical(ctrl_ids(obj, 1L), c(10L, 11L))
})

test_that("a ratio larger than the control pool keeps what there is", {
  obj <- ps_match(toy, "trt", score_col = "ps", ratio = 5, seed = seed_12)
  expect_identical(sum(obj$data$match), 6L)
  expect_identical(obj$meta$n_short, 2L)
})

# ---- match_wt and smd_after ------------------------------------------------

test_that("match_wt is 1 for treated, 1 / set size for controls, NA unmatched", {
  obj <- ps_match(toy, "trt", score_col = "ps", ratio = 2, caliper = 0.15, seed = seed_12)
  expect_identical(obj$meta$weight_col, "match_wt")
  expect_equal(obj$data$match_wt, c(1, 1, 0.5, 1, 0.5, NA))  # T1 {C1, C3}, T2 {C2}
})

test_that("weights sum to the matched treated count in each arm", {
  obj <- ps_match(few_treated(n = 300, seed = 2), "tavr", ratio = 3, caliper = 0.05, seed = 8)
  m <- obj$data[obj$data$match == 1L, ]
  expect_equal(sum(m$match_wt[m$tavr == 1L]), obj$meta$n_matched)
  expect_equal(sum(m$match_wt[m$tavr == 0L]), obj$meta$n_matched)
  expect_identical(sum(obj$tables$set_sizes$n_sets), obj$meta$n_matched)
})

test_that("smd_after is weighted by match_wt when ratio > 1", {
  dta <- few_treated(n = 300, seed = 2)
  obj <- ps_match(dta, "tavr", ratio = 2, seed = 8, covariate_cols = c("age", "female"))
  m <- obj$data[obj$data$match == 1L, ]
  direct <- ps_stddiff(m, treatment_col = "tavr", gaussian_cols = "age", binary_cols = "female",
                       weight_col = "match_wt")$tables$stddiff
  expect_equal(obj$tables$smd_after$smd, round(direct$stddiff[match(c("age", "female"), direct$variable)], 4L))
})

test_that("match_wt is never picked as a default covariate", {
  dta <- sample_ps_data(n = 200, seed = 3)
  dta$match_wt <- stats::runif(nrow(dta))
  obj <- suppressWarnings(ps_match(dta, "tavr", seed = 1))
  expect_false("match_wt" %in% obj$tables$smd_before$variable)
})

# ---- Validation ------------------------------------------------------------

test_that("ratio must be one whole number of at least 1", {
  for (bad in list(0, 1.5, NA, c(1, 2), "2", -1, Inf)) {
    expect_error(ps_match(toy, "trt", score_col = "ps", ratio = bad), "`ratio` must be one whole number",
                 label = deparse(bad))
  }
})

test_that("a match_col named match_wt is refused when ratio > 1", {
  # The weight would overwrite the match flag written under the same name.
  expect_error(ps_match(toy, "trt", score_col = "ps", ratio = 2, match_col = "match_wt"),
               "`match_col` cannot be \"match_wt\"", fixed = TRUE)
  expect_no_error(ps_match(toy, "trt", score_col = "ps", ratio = 1, match_col = "match_wt"))
})

test_that("a match_col named pair_id is refused at any ratio", {
  # The match-set id would overwrite the match flag written under the same name.
  for (k in 1:2) {
    expect_error(ps_match(toy, "trt", score_col = "ps", ratio = k, match_col = "pair_id"),
                 "`match_col` cannot be \"pair_id\"", fixed = TRUE)
  }
})

# ---- Downstream ------------------------------------------------------------

test_that("sa_rosenbaum() refuses match sets with more than one control", {
  d <- few_treated(n = 200, seed = 4)
  d$y <- stats::rnorm(nrow(d))
  obj <- ps_match(d, "tavr", ratio = 2, seed = 1)
  expect_error(sa_rosenbaum(obj, "y"), "one control per pair")
  expect_error(sa_rosenbaum(obj$data, "y", treatment_col = "tavr"), "one control per pair")
})

test_that("ps_rmst() weights a 1:k match by match_wt", {
  skip_if_not_installed("survival")
  d <- few_treated(n = 200, seed = 9)
  u <- (seq_len(nrow(d)) * 0.618034) %% 1
  d$t <- pmin(-log(u + 1e-3) / (0.4 * exp(-1.5 * d$tavr)), 5)
  d$e <- as.integer(d$t < 5)
  m <- ps_match(d, "tavr", ratio = 2, caliper = 0.05, seed = 1)
  expect_gt(m$meta$n_short, 0L)
  r <- ps_rmst(m, "t", "e", tau = 4, n_boot = 10, seed = 3)
  est <- r$tables$estimates
  md <- m$data[m$data$match == 1L, ]
  a <- md$tavr == 1L
  km <- function(time, event, w) {
    f <- survival::survfit(survival::Surv(time, event) ~ 1, weights = w)
    tt <- c(0, f$time)
    ss <- c(1, f$surv)
    keep <- tt <= 4
    sum(diff(c(tt[keep], 4)) * ss[keep])
  }
  expect_equal(est$rmst_control, km(md$t[!a], md$e[!a], md$match_wt[!a]))
  expect_equal(est$rmst_treated, km(md$t[a], md$e[a], md$match_wt[a]))
  expect_equal(est$ess_control, sum(md$match_wt[!a])^2 / sum(md$match_wt[!a]^2))
})
