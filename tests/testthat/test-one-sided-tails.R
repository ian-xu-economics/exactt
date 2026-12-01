test_that("one-sided affine curves match inclusive permutation tail counts", {
  statistic <- list(
    type = "line",
    b = c(2, 2, 5, 1, -4, 4, -4),
    m = c(-1, -1, -1, -1, 1, -3, 2)
  )
  # Include distinct crossings, a coincident line, and parallel lines on
  # both sides of the identity, with unequal numbers of rising/falling gaps.
  beta0 <- c(-4, 0, 1, 1.5, 2, 2.5, 3, 5)
  values <- statistic$b + outer(statistic$m, beta0)

  for (alternative in c("less", "greater")) {
    curve <- exactt:::.build_pvalue_curve(statistic, alternative)
    expected <- apply(values, 2L, function(x) {
      if (alternative == "greater") mean(x >= x[[1L]]) else mean(x <= x[[1L]])
    })

    expect_equal(
      exactt:::.evaluate_pvalue_curve(curve, beta0),
      expected,
      info = alternative
    )
  }
})

test_that("constant-denominator rational curves use the same inclusive tails", {
  statistic <- direct_rational_fixture(
    numerator = data.frame(
      b = c(2, 2, 5, 1, -4, 4, -4),
      m = c(-1, -1, -1, -1, 1, -3, 2)
    ),
    denominator = matrix(rep(c(1, 0, 0), 7L), nrow = 3L)
  )
  beta0 <- c(-4, 0, 0.5, 1.5, 2.5, 4, 5)
  values <- statistic$numerator$b + outer(statistic$numerator$m, beta0)

  for (alternative in c("less", "greater")) {
    curve <- exactt:::.build_pvalue_curve(statistic, alternative)
    expected <- apply(values, 2L, function(x) {
      if (alternative == "greater") mean(x >= x[[1L]]) else mean(x <= x[[1L]])
    })

    expect_equal(
      exactt:::.evaluate_pvalue_curve(curve, beta0),
      expected,
      info = alternative
    )
  }
})

test_that("beta-dependent denominators preserve one-sided tail direction", {
  statistic <- direct_rational_fixture(
    numerator = data.frame(b = c(2, 0, 1, 3), m = c(-1, 1, 0, -2)),
    denominator = cbind(c(1, 0, 1), c(4, 0, 1), c(1, 0, 0.5), c(9, 0, 2))
  )
  beta0 <- c(-4, -1, 0, 0.5, 1, 4)
  values <- vapply(beta0, function(beta) {
    (statistic$numerator$b + statistic$numerator$m * beta) /
      sqrt(drop(c(1, beta, beta^2) %*% statistic$comparison$denominator))
  }, numeric(4L))

  for (alternative in c("less", "greater")) {
    curve <- exactt:::.build_pvalue_curve(statistic, alternative)
    expected <- apply(values, 2L, function(x) {
      if (alternative == "greater") mean(x >= x[[1L]]) else mean(x <= x[[1L]])
    })

    expect_equal(
      exactt:::.evaluate_pvalue_curve(curve, beta0),
      expected,
      info = alternative
    )
  }
})

test_that("one-sided fits return the corresponding tails and confidence bounds", {
  data <- data.frame(y = c(0, 1, 1, 4, 3, 7), d = 0:5)
  beta0 <- c(-4, -1, 0, 1, 2, 4, 8)

  for (studentize in c(FALSE, TRUE)) {
    for (alternative in c("less", "greater")) {
      fit <- exactt(
        y ~ d,
        data = data,
        parameter = "d",
        alpha = 0.2,
        n_blocks = 3L,
        alternative = alternative,
        studentize = studentize,
        optimization = "none",
        control = exactt_control(
          canonical_ordering = FALSE,
          permutation_algorithm = "heap"
        )
      )
      result <- fit$results$d
      values <- as.matrix(randomization_distribution(fit, beta0)$d)
      expected <- apply(values, 2L, function(x) {
        if (alternative == "greater") mean(x >= x[[1L]]) else mean(x <= x[[1L]])
      })

      expect_equal(
        exactt:::.evaluate_pvalue_curve(result$pvalue_curve, beta0),
        unname(expected)
      )
      expect_equal(result$p_value, unname(expected[beta0 == 0]))

      if (!studentize) {
        changes <- diff(result$pvalue_curve$pvals)
        bounds <- result$confidence_interval
        expect_equal(nrow(bounds), 1L)
        if (alternative == "greater") {
          expect_true(all(changes >= 0))
          expect_true(is.finite(bounds$lower_bound))
          expect_equal(bounds$upper_bound, Inf)
        } else {
          expect_true(all(changes <= 0))
          expect_equal(bounds$lower_bound, -Inf)
          expect_true(is.finite(bounds$upper_bound))
        }
      }
    }
  }
})
