# Strict affine curves use stored coefficients, with inclusive equality
# and no practical near-tie cutoff. Keep this independent scalar oracle simple.
.strict_affine_rank <- function(statistic, beta, alternative) {
  vapply(beta, function(value) {
    scores <- statistic$b + statistic$m * value
    mean(switch(alternative,
      two_sided = abs(scores) >= abs(scores[1L]),
      greater = scores >= scores[1L],
      less = scores <= scores[1L]))
  }, numeric(1L))
}

test_that("strict affine curves handle parallel, constant and tied scores", {
  fixtures <- list(
    list(b = c(0, -1), m = c(1, 1)),
    list(b = c(0, 1), m = c(1, -1)),
    list(b = c(0, 1), m = c(1, 1)),
    list(b = c(1, 0), m = c(0, 1)),
    list(b = c(0, 1), m = c(1, 0)),
    list(b = c(1, -1, 2, 0), m = c(0, 0, 0, 0)),
    list(b = c(1, 1, -1), m = c(2, 2, -2)),
    list(b = c(0, 0), m = c(0, 0)),
    list(b = 1, m = 0)
  )
  beta <- c(-4, -1, -.5, 0, .5, 1, 4)
  for (values in fixtures) for (alternative in c("two_sided", "less", "greater")) {
    statistic <- c(list(type = "line", comparison_tolerance = 0), values)
    curve <- exactt:::.build_pvalue_curve(statistic, alternative)
    expect_equal(exactt:::.evaluate_pvalue_curve(curve, beta),
                 .strict_affine_rank(statistic, beta, alternative))
    expect_identical(curve,
      exactt:::.build_tolerance_pvalue_curve(statistic, alternative, use_fast = FALSE))
    # Old/internal statistic objects without a cutoff retain strict behavior.
    statistic$comparison_tolerance <- NULL
    expect_identical(exactt:::.build_pvalue_curve(statistic, alternative), curve)
  }
})

test_that("strict affine boundaries retain isolated and simultaneous ties", {
  fixtures <- list(
    list(b = c(0, 0), m = c(1, 0), alternative = "two_sided", root = 0),
    list(b = c(1, 0, 2), m = c(0, 1, -1), alternative = "two_sided", root = 1),
    list(b = c(0, 0, 0), m = c(0, 1, -1), alternative = "greater", root = 0),
    list(b = c(0, 0, 0), m = c(0, 1, -1), alternative = "less", root = 0)
  )
  for (values in fixtures) {
    statistic <- list(type = "line", b = values$b, m = values$m, comparison_tolerance = 0)
    curve <- exactt:::.build_pvalue_curve(statistic, values$alternative)
    beta <- values$root + c(-1, 0, 1)
    expect_equal(exactt:::.evaluate_pvalue_curve(curve, beta),
                 .strict_affine_rank(statistic, beta, values$alternative))
    singleton <- curve$beta0.start == values$root & curve$beta0.end == values$root
    expect_true(any(singleton))
    expect_equal(curve$pvals[singleton], 1)
    confidence <- exactt:::.extract_confidence_interval(curve, .75)
    isolated <- confidence$lower_bound == values$root & confidence$upper_bound == values$root
    expect_true(any(isolated))
  }
})

test_that("strict parallel and zero-slope confidence sets have correct orientation", {
  for (values in list(list(b = c(0, -1), m = c(1, 1)),
                      list(b = c(0, 1), m = c(1, -1)))) {
    statistic <- c(list(type = "line", comparison_tolerance = 0), values)
    curve <- exactt:::.build_pvalue_curve(statistic, "two_sided")
    confidence <- exactt:::.extract_confidence_interval(curve, .5)
    expect_equal(confidence, data.frame(lower_bound = -Inf, upper_bound = .5))
    expect_equal(exactt:::.evaluate_pvalue_curve(curve, .5), 1)
  }
  statistic <- list(type = "line", b = c(1, 0), m = c(0, 1), comparison_tolerance = 0)
  curve <- exactt:::.build_pvalue_curve(statistic, "two_sided")
  confidence <- exactt:::.extract_confidence_interval(curve, .5)
  expect_equal(confidence, data.frame(lower_bound = c(-Inf, 1), upper_bound = c(-1, Inf)))
  expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(-1, 1)), c(1, 1))
})

test_that("strict affine curves keep adjacent roots and tiny nonzero differences", {
  adjacent <- 1 + .Machine$double.eps
  statistic <- list(type = "line", b = c(0, -1, -adjacent), m = c(0, 1, 1),
                    comparison_tolerance = 0)
  curve <- exactt:::.build_pvalue_curve(statistic, "greater")
  expect_equal(curve$beta0.start, c(-Inf, 1, adjacent), tolerance = 0)
  expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(0, 1, adjacent, 2)),
               c(1 / 3, 2 / 3, 1, 1), tolerance = 0)
  statistic <- list(type = "line", b = c(1, 1 - .Machine$double.eps), m = c(0, 0),
                    comparison_tolerance = 0)
  expect_equal(exactt:::.build_pvalue_curve(statistic, "two_sided")$pvals, .5)
  statistic$comparison_tolerance <- 100 * .Machine$double.eps
  expect_equal(exactt:::.build_pvalue_curve(statistic, "two_sided")$pvals, 1)
})

test_that("strict affine vectorized sweeps match all general tail curves", {
  set.seed(20261110)
  beta <- c(-3.125, -.125, 0, 1.125, 3.125)
  for (i in seq_len(50L)) {
    statistic <- list(type = "line", b = sample(-10:10, 12L, replace = TRUE),
      m = sample(-10:10, 12L, replace = TRUE), comparison_tolerance = 0)
    for (alternative in c("two_sided", "less", "greater")) {
      curve <- exactt:::.build_pvalue_curve(statistic, alternative)
      expect_identical(curve,
        exactt:::.build_tolerance_pvalue_curve(statistic, alternative, use_fast = FALSE))
      # These integer coefficients evaluate exactly at the binary probes.
      expect_equal(exactt:::.evaluate_pvalue_curve(curve, beta),
                   .strict_affine_rank(statistic, beta, alternative))
    }
  }
})

test_that("strict affine unrepresentable roots fail instead of disappearing", {
  overflow <- list(type = "line", b = c(0, 1e308), m = c(0, 1e-308),
                   comparison_tolerance = 0)
  underflow <- list(type = "line", b = c(0, 1e-308), m = c(0, 1e308),
                    comparison_tolerance = 0)
  for (alternative in c("two_sided", "less", "greater")) {
    expect_error(exactt:::.build_pvalue_curve(overflow, alternative), "outside the finite numeric range")
    expect_error(exactt:::.build_pvalue_curve(underflow, alternative), "underflowed")
  }
})


test_that("strict affine tails do not lose finite intercept differences", {
  statistic <- list(type = "line", b = c(0, -1), m = c(1, 1), comparison_tolerance = 0)
  # Scalar evaluation of beta - 1 rounds to beta at this scale, but the stored
  # affine functions are distinct. No epsilon or finite far-tail probe is used.
  for (alternative in c("two_sided", "less", "greater")) {
    expected <- switch(alternative, two_sided = c(1, .5),
                       less = c(1, 1), greater = c(.5, .5))
    expect_equal(exactt:::.evaluate_pvalue_curve(
      exactt:::.build_pvalue_curve(statistic, alternative), c(-1e100, 1e100)), expected)
  }
})

test_that("public strict fits retain zero-slope actions and boundary ties", {
  data <- data.frame(y = c(0, 1, 3, 2), x = c(-1, 0, 0, 1))
  beta <- c(-10, -1, 0, 1, 2, 3, 10)
  for (backend in c("R", "Rcpp")) for (alternative in c("two_sided", "less", "greater")) {
    fit <- exactt(y ~ x, data, parameter = "x", n_blocks = 4,
      studentize = FALSE, optimization = "none", alternative = alternative,
      control = exactt_control(backend = backend,
        permutation_algorithm = "heap", canonical_ordering = FALSE, comparison_tolerance = 0))
    statistic <- fit$results$x$statistic
    expect_true(any(statistic$m == 0))
    expect_equal(exactt:::.evaluate_pvalue_curve(fit$results$x$pvalue_curve, beta),
                 .strict_affine_rank(statistic, beta, alternative))
    expect_equal(statistic$comparison_tolerance, 0)
    if (alternative == "two_sided") {
      confidence <- exactt:::.extract_confidence_interval(fit$results$x$pvalue_curve, .25)
      expect_equal(confidence, data.frame(lower_bound = -1, upper_bound = 3))
      expect_true(all(exactt:::.evaluate_pvalue_curve(fit$results$x$pvalue_curve, c(-1, 3)) > .25))
      singleton <- exactt:::.extract_confidence_interval(fit$results$x$pvalue_curve, .75)
      expect_equal(singleton, data.frame(lower_bound = 1, upper_bound = 1))
      expect_gt(exactt:::.evaluate_pvalue_curve(fit$results$x$pvalue_curve, 1), .75)
    }
  }
})

test_that("public strict affine p-values include a shared tie at the default null", {
  data <- data.frame(y = c(1, 1, 3, 1), x = c(-1, 0, 0, 1))
  for (backend in c("R", "Rcpp")) {
    fit <- exactt(y ~ x, data, parameter = "x", n_blocks = 4,
      studentize = FALSE, optimization = "none",
      control = exactt_control(backend = backend,
        permutation_algorithm = "heap", canonical_ordering = FALSE, comparison_tolerance = 0))
    expect_equal(fit$results$x$p_value, 1)
  }
})
