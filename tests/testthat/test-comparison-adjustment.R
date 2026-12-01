test_that("the fitted curve uses the cutoff-adjusted OLS and IV diagnostics", {
  set.seed(48106)
  n <- 96L
  d <- data.frame(w = rnorm(n), z1 = rnorm(n), z2 = rnorm(n))
  d$x <- 1.1 * d$z1 + .5 * d$z2 + rnorm(n)
  d$y <- .7 * d$x + .35 * d$w + rnorm(n)
  beta <- c(-2, -.3, 0, .4, 1.6)
  tolerance <- .05
  for (method in c("unstudentized", "pivotal", "keep_x1", "annihilate_x1", "iv", "iv_pivotal")) {
    iv <- startsWith(method, "iv")
    studentize <- !method %in% c("unstudentized", "iv")
    denominator <- if (iv || !studentize) "pivotal" else method
    for (alternative in if (iv) "two_sided" else c("two_sided", "greater", "less")) {
      fit <- exactt(
        if (iv) y ~ x + w | z1 + z2 + w else y ~ x + w,
        d, parameter = "x", n_blocks = 4, studentize = studentize,
        optimization = "none", alternative = alternative,
        control = exactt_control(denominator = denominator,
          canonical_ordering = FALSE, comparison_tolerance = tolerance)
      )
      result <- fit$results$x
      comparisons <- result$diagnostics$statistic_comparisons
      expect_identical(comparisons$unadjusted, result$statistic)
      expect_identical(comparisons$adjusted$tolerance, tolerance)
      expect_identical(
        exactt:::.build_pvalue_curve(comparisons$unadjusted, alternative, comparisons$adjusted),
        result$pvalue_curve
      )
      expect_identical(
        exactt:::.build_pvalue_curve(comparisons$unadjusted, alternative),
        result$pvalue_curve
      )
      values <- as.matrix(randomization_distribution(fit, beta)$x)
      observed <- matrix(values[1L, ], nrow(values), ncol(values), byrow = TRUE)
      slack <- tolerance * pmax(abs(values), abs(observed))
      expected <- switch(alternative, greater = values >= observed - slack,
        less = values <= observed + slack,
        two_sided = abs(values) >= (1 - tolerance) * abs(observed))
      expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, beta),
                   unname(colMeans(expected)))
    }
  }
})

test_that("certified breakpoint diagnostics retain exact operands and boundary ranks", {
  data <- data.frame(x = c(0, 1, 3), y = c(0, 2, 1))
  fit <- exactt(y ~ x, data, parameter = "x", n_blocks = 3,
                studentize = FALSE, optimization = "none", alternative = "greater",
                control = exactt_control(canonical_ordering = FALSE,
                                          comparison_tolerance = 0))
  result <- fit$results$x
  comparisons <- result$diagnostics$statistic_comparisons
  expect_identical(comparisons$adjusted$representation, "certified_affine")
  expect_identical(comparisons$boundary_rank_counts,
                   attr(result$pvalue_curve, "boundary_rank_counts"))
  expect_equal(with(comparisons$boundary_rank_counts, rank[beta == 1/3]), 3)
  expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, 1/3), 3/6)
})

test_that("adjusted affine diagnostics hold the direct gap plus the cutoff correction", {
  statistic <- list(type = "line", b = c(4, 5), m = c(-2, 3),
                    comparison_tolerance = .125)
  adjusted <- exactt:::.prepare_statistic_comparison(statistic, "two_sided")
  expect_equal(adjusted$coefficients$minus[, 2L], c(1, 5) + .125 * c(4, -2))
  expect_equal(adjusted$coefficients$plus[, 2L], c(9, 1) - .125 * c(4, -2))
})
