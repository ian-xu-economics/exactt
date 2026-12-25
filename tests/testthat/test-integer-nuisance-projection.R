integer_nuisance_boundary_data <- function(remainder = FALSE) {
  data <- data.frame(
    x = c(0, 1, 3, 2, 4, 0, 1, 5, 2, 0, 3, 4),
    y = c(1, 4, 0, 7, 3, 2, 8, 1, 5, 9, 2, 6),
    z = rep(0:1, 6)
  )
  if (remainder) data <- rbind(data, data.frame(x = 6, y = 11, z = 2))
  data
}

test_that("fraction-free nuisance scores preserve a default-cutoff boundary", {
  data <- integer_nuisance_boundary_data()
  beta <- c(-0.4077669902912622, -0.4077669902912621, -0.40776699029126207)
  expected_weights <- c(-33, -5, 3, 7, 15, -17, -7, 29, 5, -31, 17, 17)
  for (backend in c("R", "auto")) {
    fit <- exactt(y ~ x + z, data, parameter = "x", studentize = FALSE,
      stratum_coupling = "unsynchronized",
      optimization = "none", block_config = data.frame(
        n_observations = c(6L, 6L), n_blocks = c(2L, 2L)),
      control = exactt_control(backend = backend,
        canonical_ordering = FALSE, return_permutation_matrices = TRUE))
    result <- fit$results$x
    certificate <- result$statistic$integer_numerator
    expect_equal(certificate$weights / certificate$projection_scale,
                 expected_weights / 12, tolerance = 0)
    expect_identical(certificate$nuisance_rank, 3L)
    expect_false(result$diagnostics$row_class_projection$applied)
    # Independent exact affine scores are (-138,-345), (-114,-273),
    # (-318,-145), (-294,-73), with a common positive scale of twelve.
    # At each supplied stored double, the opposite-score gap is within the
    # documented relative cutoff. Rounded QR weights formerly lost this tie.
    expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, beta),
                 rep(1, 3), tolerance = 0)
    expect_equal(exactt:::.evaluate_direct_pvalue(result$statistic$comparison,
      beta, "two_sided"), rep(1, 3), tolerance = 0)
    # Certificates change inference arithmetic, not statistic reporting units.
    actions <- result$diagnostics$permutation_structure$permutation_indices
    scores <- colSums(expected_weights * matrix(data$y[actions], nrow(data))) / 12
    expect_equal(as.numeric(randomization_distribution(fit, 0)$x[, 1]),
                 abs(scores), tolerance = 1e-12)
  }
})

test_that("integer nuisance projection includes exact crossing ties at zero cutoff", {
  data <- integer_nuisance_boundary_data(remainder = TRUE)
  for (alternative in c("greater", "less", "two_sided")) {
    fit <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 3,
      studentize = FALSE, optimization = "none", alternative = alternative,
      control = exactt_control(backend = "R",
        canonical_ordering = FALSE, comparison_tolerance = 0))
    result <- fit$results$x
    expected <- if (alternative == "less") 5 / 6 else 1 / 2
    # Exact differences from identity at -9/8 are
    # 0, 87/8, -39/4, 0, -10, -89/8. There are three inclusive upper ties/ranks.
    expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, -9 / 8),
                 expected, tolerance = 0)
    expect_false(is.null(result$statistic$integer_numerator))
    if (alternative != "less") {
      confidence <- exactt:::.extract_confidence_interval(result$pvalue_curve, .4)
      expect_equal(confidence$lower_bound, -9 / 8, tolerance = 0)
    }
  }
})

test_that("integer nuisance certificates use complete orbits and bounded arithmetic", {
  data <- integer_nuisance_boundary_data()
  indices <- cbind(1:12, c(4:6, 1:3, 7:12), c(1:6, 10:12, 7:9),
                   c(4:6, 1:3, 10:12, 7:9))
  nuisance <- cbind(1, data$z)
  calculate <- exactt:::.integer_nuisance_coefficients
  full <- calculate(data$x, data$y, nuisance, indices, indices)
  sampled <- calculate(data$x, data$y, nuisance, indices, indices[, 1, drop = FALSE])
  expect_identical(sampled$weights, full$weights)
  expect_identical(sampled$projection_scale, full$projection_scale)
  expect_equal(full$b / full$scale,
               c(-23 / 2, -53 / 2, -19 / 2, -49 / 2), tolerance = 0)
  expect_equal(full$m / full$scale,
               c(-115 / 4, -145 / 12, -91 / 4, -73 / 12), tolerance = 0)
  # Redundant or rescaled integer nuisance columns span the same exact space.
  redundant <- calculate(data$x, data$y, cbind(nuisance, 3 * nuisance[, 2]),
                         indices, indices)
  expect_identical(redundant$b, full$b)
  expect_identical(redundant$m, full$m)
  scaled <- calculate(data$x / 8, data$y / 8, nuisance, indices, indices)
  expect_identical(scaled$b, full$b)
  expect_identical(scaled$m, full$m)
  expect_identical(scaled$scale, 64 * full$scale)
  expect_identical(scaled$weights / scaled$projection_scale,
                   (full$weights / full$projection_scale) / 8)
  expect_null(calculate(data$x / 2^49, data$y / 2^49, nuisance, indices, indices))
  expect_null(calculate(data$x, data$y, nuisance / 8, indices, indices))
  expect_null(calculate(data$x * 2^49, data$y, nuisance, indices, indices))
  expect_null(calculate(data$x * 2^24, data$y * 2^24, nuisance, indices, indices))
  large <- matrix(seq_len(129), ncol = 1)
  expect_null(calculate(seq_len(129), seq_len(129), large, large, large))
  # Rank-nine nuisance designs exceed the deliberately small exact-reference cap.
  identity <- matrix(seq_len(10), ncol = 1)
  expect_null(calculate(1:10, 1:10, diag(10), identity, identity))
})

test_that("integer numerator scope excludes supplied projections and studentization", {
  data <- integer_nuisance_boundary_data()
  fit <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 2,
    studentize = FALSE, optimization = "none", control = exactt_control(
      backend = "R", canonical_ordering = FALSE,
      x1_annihilated = matrix(seq_len(nrow(data)), ncol = 1)))
  expect_null(fit$results$x$statistic$integer_numerator)
  control <- exactt_control()
  expect_null(exactt:::.resolve_integer_nuisance_coefficients(
    matrix(data$y), matrix(data$x), cbind(1, data$z), matrix(1:12), matrix(1:12),
    matrix(data$x), TRUE, control, automatic_projection = TRUE))
})

test_that("expert bases retain their stipulated span without group identities", {
  data <- data.frame(x = c(0, 2, 1, 5), y = c(1, 4, 2, 0), z = c(0, 0, 1, 1))
  indices <- cbind(1:4, c(2:4, 1L))
  basis <- matrix(1:4, ncol = 1)
  # This supplied span is only intercept,z. No claim that these actions define
  # a valid randomization group is needed to check the requested arithmetic.
  fit <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 2, studentize = FALSE,
    optimization = "none", control = exactt_control(
      backend = "R", canonical_ordering = FALSE,
      permutation_indices = indices, basis_indices = basis))
  certificate <- fit$results$x$statistic$integer_numerator
  expect_equal(certificate$weights / certificate$projection_scale,
               c(-1, 1, -2, 2), tolerance = 0)
  expect_equal(certificate$b / certificate$scale, c(-1, 0), tolerance = 0)
  expect_equal(certificate$m / certificate$scale, c(-10, 11), tolerance = 0)
})
