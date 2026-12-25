test_that("randomized IV counts coincident lines, joint crossings and a tangency", {
  # Relative to 1 + beta^2, the gaps are 0, 0, beta, -beta, beta^2.
  # The last gap is positive on both open intervals and zero at their boundary.
  statistic <- list(type = "quadratic", a = c(1, 1, 1, 1, 2),
                    b = c(0, 0, 1, -1, 0), c = rep(1, 5), comparison_tolerance = 0)
  statistic$coefficient_gaps <- rbind(statistic$c - 1, statistic$b, statistic$a - 1)
  expected <- data.frame(beta0.start = c(-Inf, 0, 0), beta0.end = c(0, 0, Inf),
                         n_greater = c(2, 0, 2), n_equal = c(2, 5, 2))
  for (studentized in c(FALSE, TRUE)) {
    statistic$studentized <- studentized
    prepared <- exactt:::.prepare_statistic_comparison(statistic, "two_sided")
    curve <- exactt:::.build_pvalue_curve(statistic, "two_sided", prepared, randomized = TRUE)
    expect_identical(attr(curve, "randomization_counts"), expected)
    expect_identical(exactt:::.evaluate_pvalue_curve(curve, c(-1, 0, 1)), c(.8, 1, .8))
  }
})

test_that("randomized IV probabilities agree with direct permutation ranks", {
  rows <- seq_len(30L)
  d <- data.frame(y = sin(rows) + rows / 5, x = cos(rows) + rows / 7,
                  z = rows %% 7, z2 = sin(rows / 3), w = rows %% 3)
  nulls <- c(-1.625, 0, 1.125, 2.5)
  for (studentize in c(FALSE, TRUE)) {
    fit <- exactt(y ~ x + w | z + z2 + w, d, parameter = "x", n_blocks = 3L,
                  studentize = studentize, alpha = .4, optimization = "none",
                  control = exactt_control(randomized = TRUE, randomization_seed = 84L,
                                           canonical_ordering = FALSE))
    scores <- as.matrix(randomization_distribution(fit, nulls)$x)
    greater <- colSums(sweep(scores, 2L, scores[1L, ], ">"))
    equal <- colSums(sweep(scores, 2L, scores[1L, ], "=="))
    expected <- pmax(0, pmin(1, (.4 * nrow(scores) - greater) / equal))
    probabilities <- fit$results$x$conditional_rejection_probability_curve
    for (i in seq_along(nulls)) {
      cell <- with(probabilities, (beta0.start < nulls[i] & nulls[i] < beta0.end) |
                     (beta0.start == nulls[i] & beta0.end == nulls[i]))
      expect_equal(probabilities$conditional_rejection_probability[cell], expected[[i]])
      expect_equal(probabilities$n_greater[cell], greater[[i]])
      expect_equal(probabilities$n_equal[cell], equal[[i]])
    }
  }
})
