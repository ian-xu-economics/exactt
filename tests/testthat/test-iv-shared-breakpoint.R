test_that("strict unstudentized IV counts departures and arrivals at a double root", {
  d <- data.frame(y = c(-1, -1, 1, 1), d = c(-2, 2, -1, 1),
                  z1 = c(-1, -1, 1, 1), z2 = c(-3, 3, -1, 1))
  f <- exactt(y ~ d | z1 + z2, d, parameter = "d", n_blocks = 4,
              studentize = FALSE, optimization = "none", alpha = .75,
              control = exactt_control(canonical_ordering = FALSE, comparison_tolerance = 0))
  expect_identical(exactt:::.evaluate_pvalue_curve(f$results$d$pvalue_curve, c(-1/8, 0, 1/8)),
                   c(14, 24, 14)/24)
  expect_equal(confint(f, level = .1)$d, data.frame(lower_bound = 0, upper_bound = 0))
})

test_that("opposite IV crossings need an inclusive point even without a double root", {
  # Every statistic is nonnegative. Relative to beta^2 + 1, the two
  # nonidentity actions have gaps +beta and -beta.
  statistic <- list(type = "quadratic", a = c(1, 1, 1), b = c(0, 1, -1),
                    c = c(1, 1, 1), comparison_tolerance = 0)
  curve <- exactt:::.build_pvalue_curve(statistic, "two_sided")
  expect_identical(exactt:::.evaluate_pvalue_curve(curve, c(-1/8, 0, 1/8)),
                   c(2, 3, 2)/3)
  expect_equal(subset(curve, beta0.start == beta0.end),
               data.frame(beta0.start = 0, beta0.end = 0, pvals = 1),
               ignore_attr = "row.names")
})

test_that("OLS retains the singleton when two actions cross the cutoff together", {
  d <- data.frame(x = c(0, 1, 3), y = c(0, 2, 1))
  f <- exactt(y ~ x, d, parameter = "x", n_blocks = 3, studentize = FALSE,
              optimization = "none", alternative = "two_sided",
              control = exactt_control(canonical_ordering = FALSE,
                                        comparison_tolerance = 1/8))
  curve <- f$results$x$pvalue_curve
  expect_identical(exactt:::.evaluate_pvalue_curve(curve, c(575/128, 9/2, 577/128)),
                   c(2, 3, 2)/6)
  ci <- confint(f, level = .6)$x
  expect_true(any(ci$lower_bound == 9/2 & ci$upper_bound == 9/2))
})

test_that("strict IV inversion is invariant to a common instrument rescaling", {
  d <- data.frame(y = c(-1, -1, 1, 1), d = c(-2, 2, -1, 1),
                  z1 = c(-1, -1, 1, 1), z2 = c(-3, 3, -1, 1))
  for (k in c(1, 2^-20, 2^20)) {
    scaled <- transform(d, z1 = k * z1, z2 = k * z2)
    fit <- exactt(y ~ d | z1 + z2, scaled, parameter = "d", n_blocks = 4,
                  studentize = FALSE, optimization = "none", alpha = .75,
                  control = exactt_control(canonical_ordering = FALSE,
                                            comparison_tolerance = 0))
    curve <- fit$results$d$pvalue_curve
    expect_identical(exactt:::.evaluate_pvalue_curve(curve, c(-1/8, 0, 1/8)),
                     c(14, 24, 14)/24)
    expect_equal(confint(fit, level = .1)$d, data.frame(lower_bound = 0, upper_bound = 0))
  }
})

test_that("only an exactly zero leading term drops the distant IV crossing", {
  for (a in c(0, 2^-40)) {
    # These score levels are nonnegative for every null value.
    statistic <- list(type = "quadratic", a = c(1, 1 + a), b = c(0, 1),
                      c = c(2, 1), comparison_tolerance = 0)
    curve <- exactt:::.build_pvalue_curve(statistic, "two_sided")
    expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(-2^41, 0, 2)),
                 c(if (a == 0) .5 else 1, .5, 1))
  }
})
