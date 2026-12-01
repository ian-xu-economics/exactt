test_that("pivotal IV agrees with forward-permuted residuals and independent covariance solves", {
  rows <- 1:18
  data <- data.frame(y = sin(rows) + rows / 7, x = cos(rows / 2) + rows / 6,
                     w = sin(rows / 5), z1 = rows %% 7, z2 = cos(rows))
  indices <- cbind(id = rows, cycle = c(7:18, 1:6), reverse_cycle = c(13:18, 1:12))
  basis <- indices[, "id", drop = FALSE]
  projection <- qr(cbind(1, data$x, data$w))
  residuals <- qr.resid(projection, data$y)
  # This deliberately incomplete basis distinguishes g(QY) from Q(gY).
  expect_gt(max(abs(residuals[indices[, 2L]] - qr.resid(projection, data$y[indices[, 2L]]))), 0.1)

  nulls <- seq(-3.3, 4.7, length.out = 65L)
  for (formula in list(y ~ x + w | z1 + w, y ~ x + w | z1 + z2 + w)) {
    for (tolerance in c(0, 100 * .Machine$double.eps, 0.8)) {
      fit <- exactt(formula, data, parameter = "x", n_blocks = 3L, optimization = "none",
                    studentize = TRUE, alpha = 0.5, control = exactt_control(
                      canonical_ordering = FALSE, permutation_indices = indices,
                      basis_indices = basis, comparison_tolerance = tolerance))
      result <- fit$results$x
      instruments <- result$diagnostics$z_annihilated
      score_at <- function(t) {
        apply(indices, 2L, function(p) {
          moments <- crossprod(instruments, (data$y - t * data$x)[p])
          covariance <- crossprod(residuals[p] * instruments)
          as.numeric(crossprod(moments, solve(covariance, moments)))
        })
      }
      # Interpolate the independent scores at -1, 0 and 1 to check all three gaps.
      gap_at <- function(t) {
        scores <- score_at(t)
        scores - scores[[1L]]
      }
      expected_gaps <- rbind(gap_at(0), (gap_at(1) - gap_at(-1)) / 2,
                             (gap_at(1) + gap_at(-1)) / 2 - gap_at(0))
      expect_equal(unname(result$statistic$coefficient_gaps), unname(expected_gaps), tolerance = 1e-11)
      scores <- vapply(nulls, score_at, numeric(ncol(indices)))
      pvalues <- colMeans(sweep(scores, 2L, (1 - tolerance) * scores[1L, ], ">="))
      expect_equal(unname(as.matrix(randomization_distribution(fit, nulls)$x)), unname(scores),
                   tolerance = 1e-11)
      expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, nulls), unname(pvalues))
      intervals <- result$confidence_interval
      in_set <- vapply(nulls, function(t) any(intervals$lower_bound <= t & t <= intervals$upper_bound),
                       logical(1L))
      expect_identical(in_set, unname(pvalues > 0.5))
    }
  }
})

test_that("pivotal IV retains a covariance gap lost in the separately rounded levels", {
  large <- 2^30
  y <- matrix(c(large, 0, 1, 0, -1, -large, 0, 0))
  x <- matrix(c(rep(0, 7L), 1))
  z <- matrix(c(1, 1, 0, 1, 0, 0, -2, -1))
  p <- cbind(id = 1:8, swap = c(1L, 3L, 2L, 5L, 4L, 6:8))
  statistic <- exactt:::.compute_iv_statistic_engine(y, x, matrix(1, 8L), z, p, p, TRUE, 1e-8)
  # QY = Y in exact arithmetic. Both moments are large + t, while variances
  # are large^2 and large^2 + 2. Only the shared zero at -large is a strict tie.
  expect_identical(statistic$c[[1L]], statistic$c[[2L]])
  expect_lt(statistic$coefficient_gaps["delta_c", 2L], 0)
  for (cutoff in c(0, 2^-63)) {
    statistic$comparison_tolerance <- cutoff
    curve <- exactt:::.build_pvalue_curve(statistic, "two_sided")
    expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(-large - 1, -large, -large + 1, 0)),
                 c(0.5, 1, 0.5, 0.5))
    interval <- exactt:::.extract_confidence_interval(curve, 0.75)
    expect_equal(c(interval$lower_bound, interval$upper_bound), rep(-large, 2L), tolerance = 0)
  }
  statistic$comparison_tolerance <- 100 * .Machine$double.eps
  curve <- exactt:::.build_pvalue_curve(statistic, "two_sided")
  expect_equal(curve$pvals, 1)
})

test_that("pivotal IV handles identity-only fits and rejects unusable covariance or indices", {
  x <- matrix(1:4)
  y <- matrix(c(-1, 1, 2, 3))
  z <- matrix(c(1, 0, 0, 0))
  p <- cbind(id = 1:4, swap = c(2L, 1L, 3L, 4L))
  fit <- function(actions, residuals) {
    exactt:::.pivotal_iv_coefficients(y, x, z, actions, residuals, 1e-8)
  }
  id <- p[, 1L, drop = FALSE]
  values <- fit(id, c(1, 0, 0, 0))
  expect_identical(dim(values$coefficient_gaps), c(3L, 1L))
  expect_equal(unname(values$coefficient_gaps), matrix(0, 3L, 1L))
  expect_equal(unname(c(values$c, values$b, values$a)), c(1, 2, 1))
  expect_error(fit(p, c(1, 0, 0, 0)), "covariance matrix is singular")
  expect_error(fit(id, rep(0, 4L)), "covariance matrix is singular")
  expect_error(fit(p[, 2:1], rep(1, 4L)), "must be the identity")
  expect_error(fit(cbind(id, c(2L, 2L, 3L, 4L)), rep(1, 4L)), "every row exactly once")
})
