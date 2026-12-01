test_that("constant outcomes retain exact zero-null ties under outcome differences", {
  # Every gY equals Y exactly. This equality does not depend on the accuracy
  # of the nuisance projection or on a nonzero numerical tie tolerance.
  data <- data.frame(
    x = c(.1, .3, .7, .2, 1.1, -.4, 1.3, -.9, .8, -.6, .05, .33),
    y = rep(1, 12L)
  )
  for (tolerance in c(0, 100 * .Machine$double.eps)) {
    for (alternative in c("greater", "less", "two_sided")) {
      fit <- exactt(y ~ x, data, parameter = "x", n_blocks = 3L,
        optimization = "none", studentize = FALSE, alternative = alternative,
        control = exactt_control(backend = "R",
          comparison_tolerance = tolerance, canonical_ordering = FALSE,
          permutation_algorithm = "heap"))
      result <- fit$results$x
      comparison <- result$statistic$comparison
      expect_null(result$statistic$integer_numerator)
      expect_false(comparison$diagnostics$integer_centering_certificate)
      expect_equal(unname(comparison$numerator[1L, ]), rep(0, 6L), tolerance = 0)
      expect_identical(result$p_value, 1)
      expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, 0), 1,
                   tolerance = 0)
      expect_equal(exactt:::.evaluate_direct_pvalue(comparison, 0, alternative),
                   1, tolerance = 0)
    }
  }
})

test_that("generic outcome differences preserve non-involution line orientation", {
  # Independent dyadic arithmetic for a supplied vector, without assuming
  # v = QX: N_I=2-.5*beta, N_g=3.5-2*beta, N_g2=9.5-8*beta.
  # All three lines meet at beta=1; the identity is greatest above that point.
  x <- matrix(c(1, 4, 2), ncol = 1L)
  y <- matrix(c(2, 5, 3), ncol = 1L)
  v <- matrix(c(.5, -1, 2), ncol = 1L)
  indices <- cbind(1:3, c(2L, 3L, 1L), c(3L, 1L, 2L))
  statistic <- exactt:::.compute_direct_statistic_engine(
    y, x, matrix(numeric(), 3L, 0L), indices, indices, v,
    studentize = FALSE, denominator = "pivotal",
    control = exactt_control(comparison_tolerance = 0)
  )
  comparison <- statistic$comparison
  expect_false(comparison$diagnostics$numerator_invariant)
  expect_identical(unname(comparison$identity), c(2, -.5))
  expect_identical(unname(comparison$numerator[1:2, ]),
                   rbind(c(0, 1.5, 7.5), c(0, -1.5, -7.5)))
  expect_identical(statistic$b, c(2, 3.5, 9.5))
  expect_identical(statistic$m, c(-.5, -2, -8))
  beta <- c(0, 1, 2)
  for (alternative in c("greater", "less")) {
    expected <- if (alternative == "greater") c(1, 1, 1 / 3) else c(1 / 3, 1, 1)
    curve <- exactt:::.build_direct_pvalue_curve(comparison, alternative)
    expect_equal(exactt:::.evaluate_pvalue_curve(curve, beta), expected, tolerance = 0)
    expect_equal(exactt:::.evaluate_direct_pvalue(comparison, beta, alternative),
                 expected, tolerance = 0)
  }
})

test_that("outcome differences retain certified same and opposite numerator relations", {
  same_data <- direct_nuisance_symmetry_data()
  same_fit <- exactt(y ~ x + z, same_data, parameter = "x", n_blocks = 3L,
    optimization = "none", studentize = FALSE,
    control = exactt_control(backend = "R",
      comparison_tolerance = 0, canonical_ordering = FALSE))
  same <- same_fit$results$x$statistic$comparison
  certified_same <- which(same$diagnostics$nuisance_symmetry)
  expect_gt(length(certified_same), 0L)
  expect_true(all(same$same_numerator[certified_same]))
  expect_true(all(same$numerator[1:2, certified_same, drop = FALSE] == 0))
  expect_equal(same$numerator[3:4, certified_same, drop = FALSE],
               matrix(2 * same$identity, nrow = 2L, ncol = length(certified_same)),
               ignore_attr = TRUE, tolerance = 0)

  opposite_data <- data.frame(
    x = c(0, 0, 0, 1, 1, 1), z = c(0, 1, 2, 0, 1, 2),
    y = c(1.9, 1, 7.7, 5.4, 6.4, 9.4)
  )
  opposite_fit <- exactt(y ~ x + z, opposite_data, parameter = "x", n_blocks = 2L,
    optimization = "none", studentize = FALSE,
    control = exactt_control(backend = "R",
      comparison_tolerance = 0, canonical_ordering = FALSE))
  opposite <- opposite_fit$results$x$statistic$comparison
  expect_null(opposite_fit$results$x$statistic$integer_numerator)
  expect_true(opposite$opposite_numerator[[2L]])
  expect_identical(unname(opposite$numerator[1:2, 2L]), unname(-2 * opposite$identity))
  expect_identical(unname(opposite$numerator[3:4, 2L]), c(0, 0))
  expect_equal(exactt:::.evaluate_pvalue_curve(opposite_fit$results$x$pvalue_curve,
                                             c(-10, 0, 10)), rep(1, 3L), tolerance = 0)
})
