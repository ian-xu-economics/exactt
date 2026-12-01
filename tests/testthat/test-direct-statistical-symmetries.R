test_that("intercept-only centering preserves duplicate-value permutation ranks", {
  # Independent integer oracle. 3*x-4 is an exact positive multiple of the
  # intercept-adjusted regressor; all 36 local S3 x S3 actions are explicit.
  x <- c(0, 1, 3, 0, 1, 3)
  y <- c(0, 1, 12, 7, 20, 3)
  local <- cbind(c(1L, 2L, 3L), c(1L, 3L, 2L), c(2L, 1L, 3L),
                 c(2L, 3L, 1L), c(3L, 1L, 2L), c(3L, 2L, 1L))
  grid <- expand.grid(first = 1:6, second = 1:6)
  indices <- rbind(local[, grid$first], local[, grid$second] + 3L)
  scores <- colSums((3 * x - 4) * matrix(y[indices], nrow = 6L))
  expect_identical(sum(scores <= scores[1L]), 24L)
  for (alternative in c("less", "greater", "two_sided")) {
    expected <- switch(alternative, less = mean(scores <= scores[1L]),
      greater = mean(scores >= scores[1L]), two_sided = mean(abs(scores) >= abs(scores[1L])))
    fit <- exactt(y ~ x, data.frame(x, y), parameter = "x", studentize = FALSE,
      optimization = "none", alternative = alternative,
      stratum_coupling = "unsynchronized",
      block_config = data.frame(n_observations = c(3L, 3L), n_blocks = c(3L, 3L)),
      control = exactt_control(canonical_ordering = FALSE))
    expect_equal(fit$results$x$p_value, expected)
    expect_equal(exactt:::.evaluate_direct_pvalue(
      fit$results$x$statistic$comparison, 0, alternative), expected)
  }
})

test_that("the two-block pivotal test counts both permutations when the treatment repeats", {
  data <- data.frame(x = rep(c(0, 1, 0, 1), 2),
                     z = c(6, 9, 3, -3, -3, -3, 4, -5),
                     y = c(1, 0, 0, 0, -1, 0, 0, 0))
  # The swap fixes x and reverses y, so both scores at zero are exactly zero.
  fit <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 2L,
    optimization = "none", studentize = TRUE, alternative = "less",
    control = exactt_control(denominator = "pivotal",
                             canonical_ordering = FALSE, backend = "R"))
  result <- fit$results$x
  expect_identical(result$p_value, 1)
  expect_identical(result$pvalue_curve$pvals, 1)
  scores <- as.matrix(randomization_distribution(fit, c(-1, 0, 1))$x)
  expect_identical(scores[1L, ], scores[2L, ])
})

test_that("balanced binary complements retain exact two-sided ties", {
  # The sole nonidentity action satisfies P*x=1-x. After annihilating the
  # intercept, P*v=-v; every numerator magnitude and denominator is identical.
  data <- data.frame(x = c(0, 1, 0, 0, 1, 1), y = c(0, 1, 3, 20, 7, 12))
  for (studentize in c(FALSE, TRUE)) {
    for (denominator in c("pivotal", "keep_x1", "annihilate_x1")) {
      fit <- exactt(y ~ x, data, parameter = "x", optimization = "none",
        studentize = studentize, stratum_coupling = "synchronized",
        block_config = data.frame(n_observations = c(2L, 4L), n_blocks = c(2L, 2L)),
        control = exactt_control(denominator = denominator,
                                  canonical_ordering = FALSE))
      expect_equal(fit$results$x$pvalue_curve$pvals, 1)
      expect_equal(exactt:::.evaluate_direct_pvalue(
        fit$results$x$statistic$comparison, c(-10, 0, 10), "two_sided"), rep(1, 3L))
    }
  }
})

test_that("constant-sum certificates work with nonconstant nuisance columns", {
  data <- data.frame(x = c(0, 0, 0, 1, 1, 1), z = c(0, 1, 2, 0, 1, 2),
                     y = c(0, 1, 3, 20, 7, 12))
  for (group in c("non_overlapping", "cyclic")) {
    for (denominator in c("keep_x1", "annihilate_x1")) {
      fit <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 2L,
        permutation_group = group, optimization = "none", studentize = TRUE,
        control = exactt_control(denominator = denominator,
                                  canonical_ordering = FALSE))
      expect_true(fit$results$x$statistic$comparison$opposite_numerator[2L])
      expect_equal(fit$results$x$pvalue_curve$pvals, 1)
    }
  }
})

test_that("constant-sum witnesses preserve hidden binary differences", {
  p <- c(2L, 1L, 4L, 3L)
  expect_true(exactt:::.comparison_has_constant_sum(c(0, 1, 0, 1), p))
  x <- c(1, 2^-54, 1, 0)
  expect_true(all(x + x[p] == 1)) # Rounded sums alone give a false witness.
  expect_false(exactt:::.comparison_has_constant_sum(x, p))
})

test_that("expert vectors do not inherit generated opposite certificates", {
  data <- data.frame(x = c(0, 0, 0, 1, 1, 1), y = c(0, 1, 3, 20, 7, 12))
  fit <- exactt(y ~ x, data, parameter = "x", n_blocks = 2L,
    optimization = "none", studentize = FALSE,
    control = exactt_control(canonical_ordering = FALSE,
                              x1_annihilated = matrix(1:6)))
  expect_false(fit$results$x$statistic$comparison$diagnostics$numerator_invariant)
  expect_false(fit$results$x$statistic$comparison$opposite_numerator[2L])
})
