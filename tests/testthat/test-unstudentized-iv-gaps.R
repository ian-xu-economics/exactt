test_that("IV gaps give the coefficients of each instrument's squared-score difference", {
  y <- c(7, -4, 6, 2, -3)
  x <- c(1, 2, -3, 5, 4)
  z <- cbind(c(1, -1, 0, 2, -2), c(2, 1, -3, 0, 0))
  indices <- cbind(id = 1:5, cycle = c(2:5, 1L), reverse = 5:1)
  gaps <- exactt:::.unstudentized_iv_coefficient_gaps(y, x, z, indices)

  # With these integers all three evaluations and the interpolation are exact.
  gap_at <- function(t) {
    residual <- y - t * x
    score <- apply(indices, 2L, function(p) sum(crossprod(z, residual[p])^2))
    score - score[[1L]]
  }
  expected <- rbind(delta_c = gap_at(0), delta_b = (gap_at(1) - gap_at(-1)) / 2,
                    delta_a = (gap_at(1) + gap_at(-1)) / 2 - gap_at(0))
  expect_identical(gaps, expected)
  expect_identical(exactt:::.unstudentized_iv_coefficient_gaps(y, x, z, indices[, 1L, drop = FALSE]),
                   gaps[, 1L, drop = FALSE])

  # Stacking the same design forces separate batches for the two permutations.
  copies <- 4000L
  stacked <- rep(seq_along(y), copies)
  offsets <- seq_along(stacked) - stacked
  actions <- apply(indices, 2L, function(p) offsets + p[stacked])
  expect_equal(exactt:::.unstudentized_iv_coefficient_gaps(y[stacked], x[stacked], z[stacked, ], actions),
               copies^2 * expected, tolerance = 0)
})

test_that("quadratic statistics reject malformed direct IV gaps", {
  statistic <- list(type = "quadratic", a = c(1, 0), b = c(0, 0), c = c(0, 1),
                    root_tolerance = 1e-8)
  for (invalid in list(matrix(0, 2, 3), matrix(Inf, 3, 2), matrix(1, 3, 2))) {
    statistic$coefficient_gaps <- invalid
    expect_error(exactt:::.build_pvalue_curve(statistic, "two_sided"), "IV coefficient gaps")
  }
})

test_that("unstudentized IV inverts the gap even when the two squared scores round equal", {
  large <- 2^54
  y <- matrix(c(large, 1, 0, 0))
  x <- matrix(c(1, 0, 0, 0))
  z <- matrix(c(1, 1, 0, -2))
  indices <- cbind(id = 1:4, swap = c(1L, 3L, 2L, 4L))
  statistic <- exactt:::.compute_iv_statistic_engine(y, x, matrix(1, 4L), z,
    indices, indices, studentize = FALSE, root_tolerance = 1e-8)
  # The instrument moments are large + 1 - t and large - t. Their squared
  # difference is 2t - 2*large - 1; the constant rounds to -2*large.
  expect_identical(statistic$c[[1L]], statistic$c[[2L]])
  expect_identical(unname(statistic$coefficient_gaps[, 2L]), c(-2 * large, 2, 0))
  for (tolerance in c(0, 2^-60)) {
    statistic$comparison_tolerance <- tolerance
    curve <- exactt:::.build_pvalue_curve(statistic, "two_sided")
    expect_equal(exactt:::.evaluate_pvalue_curve(curve, 0), 0.5)
    interval <- exactt:::.extract_confidence_interval(curve, 0.75)
    expect_false(any(interval$lower_bound <= 0 & interval$upper_bound >= 0))
  }
  statistic$comparison_tolerance <- 100 * .Machine$double.eps
  curve <- exactt:::.build_pvalue_curve(statistic, "two_sided")
  expect_equal(exactt:::.evaluate_pvalue_curve(curve, 0), 1)
})

test_that("unstudentized IV fits agree with pointwise instrument scores and ordinary inversion", {
  rows <- 1:30
  data <- data.frame(y = sin(rows) + rows / 5, x = cos(rows) + rows / 7,
                     z = rows %% 7, z2 = sin(rows / 3), w = rows %% 3)
  nulls <- seq(-2.35, 3.65, length.out = 41L)
  for (formula in list(y ~ x + w | z + w, y ~ x + w | z + z2 + w)) {
    for (tolerance in c(0, 100 * .Machine$double.eps, 0.8)) {
      fit <- exactt(formula, data, parameter = "x", n_blocks = 3L, optimization = "none",
                    studentize = FALSE, alpha = 0.5, control = exactt_control(
                      canonical_ordering = FALSE, return_permuted_data = TRUE,
                      return_permutation_matrices = TRUE, comparison_tolerance = tolerance))
      result <- fit$results$x
      z <- result$diagnostics$z_annihilated
      p <- result$diagnostics$permutation_structure$permutation_indices
      frame <- result$row_permuted_data
      scores <- vapply(nulls, function(t) {
        residual <- frame$y - t * frame$x
        colSums(crossprod(z, matrix(residual[p], nrow(p)))^2)
      }, numeric(ncol(p)))
      ranks <- colMeans(sweep(scores, 2L, (1 - tolerance) * scores[1L, ], ">="))
      expect_equal(unname(as.matrix(randomization_distribution(fit, nulls)$x)), unname(scores))
      expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, nulls), unname(ranks))

      previous <- result$statistic
      previous$coefficient_gaps <- NULL
      previous_curve <- exactt:::.build_pvalue_curve(previous, "two_sided")
      expect_equal(result$pvalue_curve, previous_curve, tolerance = 1e-10)
      expect_equal(result$confidence_interval,
                   exactt:::.extract_confidence_interval(previous_curve, 0.5), tolerance = 1e-10)
    }
  }
})
