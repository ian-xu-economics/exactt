test_that("all cyclic shifts of a repeated treatment are exact OLS ties", {
  set.seed(54)
  z <- rnorm(120L)
  u <- rnorm(60L)
  data <- data.frame(x = rep(c(0, 1, 0, 1, 0), 24L), z = z, y = c(u, -u))
  for (method in c("unstudentized", "pivotal", "annihilate_x1", "keep_x1")) {
    studentized <- method != "unstudentized"
    fit <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 24L,
      permutation_group = "cyclic", alternative = "greater", optimization = "none",
      studentize = studentized, control = exactt_control(canonical_ordering = FALSE,
        denominator = if (studentized) method else "pivotal"))
    result <- fit$results$x
    expect_identical(result$p_value, 1)
    expect_identical(result$pvalue_curve$pvals, 1)
    expect_equal(confint(fit)$x, data.frame(lower_bound = -Inf, upper_bound = Inf))
    scores <- unname(as.matrix(randomization_distribution(fit, c(-1, 0, 1))$x))
    expect_identical(scores, scores[rep(1L, 24L), , drop = FALSE])
  }
})

test_that("a two-block shift preserves an alternating pair of treatment patterns", {
  set.seed(72)
  first <- c(0, 1, 0, 1, 0, 0)
  second <- c(0, 1, 1, 0, 1, 0)
  data <- data.frame(x = rep(c(first, second), 2L), y = rnorm(24L), z = rnorm(24L))
  nulls <- c(-2, 0, 1)
  for (method in c("unstudentized", "pivotal", "annihilate_x1", "keep_x1")) {
    studentized <- method != "unstudentized"
    denominator <- if (studentized) method else "pivotal"
    fit <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 4L,
      permutation_group = "cyclic", alternative = "greater", optimization = "none",
      studentize = studentized, control = exactt_control(denominator = denominator,
        canonical_ordering = FALSE, return_permuted_data = TRUE,
        return_permutation_matrices = TRUE))
    scores <- unname(as.matrix(randomization_distribution(fit, nulls)$x))
    expect_identical(scores[3L, ], scores[1L, ])
    oracle <- direct_ols_oracle(fit, nulls, studentized, denominator)
    expect_equal(scores, oracle)
    oracle[3L, ] <- oracle[1L, ]  # The reference regression agrees up to rounding.
    result <- fit$results$x
    expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, nulls),
                 direct_oracle_pvalue(oracle, "greater"))
    expect_equal(min(result$pvalue_curve$pvals), 2 / 4)
  }
})

test_that("cyclic shifts do not use the full symmetric group's nuisance rank rule", {
  set.seed(803)
  z <- matrix(rnorm(12L), nrow = 3L)
  expect_equal(qr(z[, -1L] - z[, 1L])$rank, 3L)
  data <- data.frame(x = c(1, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0),
                     z = as.vector(z), y = rnorm(12L))
  fit <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 4L,
    permutation_group = "cyclic", alternative = "greater", optimization = "none",
    studentize = TRUE, control = exactt_control(canonical_ordering = FALSE,
      return_permuted_data = TRUE, return_permutation_matrices = TRUE))
  nulls <- c(-2, 0, 1)
  scores <- unname(as.matrix(randomization_distribution(fit, nulls)$x))
  oracle <- direct_ols_oracle(fit, nulls, TRUE, "pivotal")
  expect_equal(scores, oracle)
  expect_lt(min(fit$results$x$pvalue_curve$pvals), 1)
})
