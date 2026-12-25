test_that("permutation_algorithm replaces permutation_method", {
  expect_error(exactt_control(permutation_method = "heap"), "unused argument")
  for (algorithm in c("auto", "RcppAlgos", "heap")) {
    control <- exactt_control(permutation_algorithm = algorithm)
    expect_identical(control$permutation_algorithm, algorithm)
  }
})

test_that("exactt groups block and permutation arguments before statistic options", {
  expect_identical(names(formals(exactt)),
                   c("formula", "data", "parameter", "alpha", "alternative",
                     "n_blocks", "block_config", "permutation_group",
                     "stratum_coupling", "studentize", "optimization", "control"))
  config <- data.frame(supp = c("OJ", "VC"), n_blocks = 3L)
  positional <- exactt(len ~ dose + supp, ToothGrowth, "dose", 0.05, "two_sided",
                       NULL, config, "cyclic", "unsynchronized", FALSE, "none",
                       exactt_control())
  named <- exactt(len ~ dose + supp, ToothGrowth, parameter = "dose",
                  block_config = config, permutation_group = "cyclic",
                  stratum_coupling = "unsynchronized", studentize = FALSE,
                  optimization = "none")
  expect_identical(positional$results, named$results)
})

test_that("randomization options follow the existing positional controls", {
  expect_identical(names(formals(exactt_control))[11:12],
                   c("return_permuted_data", "return_canonical_ordering"))
  expect_identical(tail(names(formals(exactt_control)), 6L),
                   c("backend", "comparison_tolerance", "max_batch_cells", "parallel",
                     "randomized", "randomization_seed"))
})

test_that("confint returns full confidence sets at the requested level", {
  curve <- data.frame(beta0.start=c(-Inf,-2,-1,0,1),
                      beta0.end=c(-2,-1,0,1,Inf),
                      pvals=c(.01,.2,.01,.3,.01))
  fit <- structure(list(results=list(x=list(pvalue_curve=curve))), class="exactt")
  result <- confint(fit)
  expect_named(result, "x")
  expect_equal(result$x$lower_bound, c(-2,0))
  expect_equal(result$x$upper_bound, c(-1,1))
  expect_named(result$x, c("lower_bound", "upper_bound"))
  expect_equal(confint(fit, parm=1), result)
  expect_equal(nrow(confint(fit,level=.5)$x), 0L)
  expect_named(confint(fit, level = .5)$x, c("lower_bound", "upper_bound"))
  expect_error(confint(fit,level=1), "level")
  expect_error(confint(fit,parm="unknown"), "Unknown")
})

test_that("ToothGrowth gives the same 90% confidence set through every public route", {
  fit_at <- function(alpha) {
    exactt(len ~ dose + supp, data = datasets::ToothGrowth, parameter = "dose",
           n_blocks = 5L, optimization = "none", alpha = alpha)
  }
  fit_90 <- fit_at(.10)
  fit_95 <- fit_at(.05)
  expected <- summary(fit_90)$confidence_intervals

  # The p-value at -2 is exactly the nominal cutoff, so this entire region
  # is outside the set. Recomputing alpha as 1 - .90 used to include it.
  curve <- fit_90$results$dose$pvalue_curve
  expect_identical(exactt:::.evaluate_pvalue_curve(curve, -2), .10)
  expect_false(any(expected$dose$lower_bound <= -2 & expected$dose$upper_bound >= -2))
  expect_identical(confint(fit_90, level = .90), expected)
  expect_identical(confint(fit_95, level = .90), expected)
  expect_identical(summary(fit_95, alpha = .10)$confidence_intervals, expected)
})

test_that("confidence levels preserve adjacent inputs and the fitted cutoff", {
  curve <- data.frame(beta0.start = c(-Inf, 0), beta0.end = c(0, Inf),
                      pvals = c(.1, 1))
  # A saved fit can carry only its curve. The left region changes from
  # excluded to included one representable confidence level above .90.
  fit <- structure(list(results = list(x = list(pvalue_curve = curve))), class = "exactt")
  for (level in c(.90 - 2^-53, .90)) {
    expect_identical(confint(fit, level = level)$x$lower_bound, 0)
  }
  expect_identical(confint(fit, level = .90 + 2^-53)$x$lower_bound, -Inf)

  # This deliberate cutoff is one double below .10 and maps to the same
  # reported .90 level. The original fitted cutoff determines inclusion.
  alpha <- .10 - 2^-56
  expect_identical(1 - alpha, .90)
  fit$alpha <- alpha
  expect_identical(confint(fit, level = .90)$x$lower_bound, -Inf)
  fit$alpha <- NULL
  fit$results$x$alpha <- alpha
  expect_identical(confint(fit, level = .90)$x$lower_bound, -Inf)
})

test_that("a very small positive confidence level retains only p equal to one", {
  curve <- data.frame(beta0.start = c(-Inf, 0), beta0.end = c(0, Inf),
                      pvals = c(1 - 2^-53, 1))
  fit <- structure(list(results = list(x = list(pvalue_curve = curve))), class = "exactt")
  expect_identical(confint(fit, level = .Machine$double.xmin)$x,
                   data.frame(lower_bound = 0, upper_bound = Inf))
})

test_that("confint reports bounds while preserving internal boundary decisions", {
  curve <- exactt:::.build_certified_affine_curve(
    c(1, 0), c(0, 5), 100 * .Machine$double.eps, "greater"
  )
  interval <- exactt:::.extract_confidence_interval(curve, .5)
  fit <- structure(list(results = list(x = list(
    pvalue_curve = curve, confidence_interval = interval
  ))), class = "exactt")

  reported <- confint(fit, level = .5)$x
  expect_identical(reported, interval)
  expect_identical(fit$results$x$confidence_interval, interval)
  expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(
    reported$lower_bound, exactt:::.certified_next_double(reported$lower_bound)
  )), c(.5, 1), tolerance = 0)

  singleton <- exactt:::.build_certified_affine_curve(
    c(0, 0), c(1, 0), 0, "two_sided"
  )
  fit$results$x$pvalue_curve <- singleton
  expect_identical(confint(fit, level = .5)$x,
                   data.frame(lower_bound = 0, upper_bound = 0))
})

test_that("stored exact-rank curves retain their original confidence sets", {
  # Earlier exact fits carried rank counts alongside the displayed p-values.
  curve <- structure(
    data.frame(beta0.start = c(-Inf, .5), beta0.end = c(.5, Inf), pvals = c(1/3, 1)),
    exact_action_count = 6L, exact_rank_counts = c(2, 6), exact_roots = "1/2"
  )
  fit <- structure(list(results = list(x = list(pvalue_curve = curve))), class = "exactt")
  restored <- unserialize(serialize(fit, NULL))
  expect_identical(exactt:::.check_pvalue_curve(curve), curve)
  expect_equal(confint(restored, level = .5)$x,
               data.frame(lower_bound = .5, upper_bound = Inf))
  # The exact 2/6 rank exceeds the rounded binary64 value of 1/3.
  expect_identical(exactt:::.extract_confidence_interval(curve, 1/3)$lower_bound, -Inf)
  expect_identical(exactt:::.extract_confidence_interval(curve, 1/3 + 2^-54)$lower_bound, .5)
  attr(curve, "exact_rank_counts") <- NULL
  expect_error(exactt:::.check_pvalue_curve(curve), "rank-count metadata")
})

test_that("re-inverting a certified rank uses the same cutoff as the fit", {
  # 3/10 is greater than the R double .30 even though both display as .30.
  curve <- structure(
    data.frame(beta0.start = c(-Inf, 0), beta0.end = c(0, Inf), pvals = c(.3, 1)),
    certified_action_count = 10L,
    boundary_rank_counts = data.frame(beta = 0, rank = 10L)
  )
  fit <- structure(list(results = list(x = list(pvalue_curve = curve))), class = "exactt")
  expect_identical(exactt:::.extract_confidence_interval(curve, .30)$lower_bound, -Inf)
  expect_identical(confint(fit, level = .70)$x$lower_bound, -Inf)
})
