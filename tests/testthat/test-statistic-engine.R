# Independent QR reference for fixtures, not a package ordering objective.
.statistic_reference_residuals <- function(regressand, regressor) {
  qr.resid(qr(cbind(1, regressor)), regressand)
}

test_that("pivotal denominator matches annihilated residual scale without X2", {
  y <- matrix(c(1, 3, 2, 5), ncol = 1L)
  X1 <- matrix(c(0, 1, 0, 1), ncol = 1L)
  X2 <- matrix(numeric(0L), nrow = 4L, ncol = 0L)
  x1_annihilated <- matrix(c(-0.5, 0.5, -0.5, 0.5), ncol = 1L)
  permutation_indices <- matrix(
    c(1L, 2L, 3L, 4L, 3L, 4L, 1L, 2L),
    nrow = 4L
  )
  permutation_basis_indices <- permutation_indices

  statistic <- exactt:::.compute_statistic_engine(
    y = y,
    X1 = X1,
    X2 = X2,
    x1_annihilated = x1_annihilated,
    permutation_indices = permutation_indices,
    basis_indices = permutation_basis_indices,
    studentize = TRUE, denominator = "pivotal", alternative = "two_sided",
    control = exactt_control()
  )

  denominator_design <- exactt:::.generate_permuted_matrix(
    input_matrix = X1,
    permutation_indices = permutation_basis_indices
  )
  residuals <- .statistic_reference_residuals(
    regressand = exactt:::.generate_permuted_matrix(
      input_matrix = y,
      permutation_indices = permutation_indices,
      drop_dependent = FALSE
    ),
    regressor = denominator_design
  )
  expected <- as.numeric(sqrt(crossprod(x1_annihilated^2, residuals^2)))

  expect_identical(statistic$type, "line")
  expect_equal(statistic$sigma, expected)
})

test_that("pivotal denominator includes secondary design when needed", {
  y <- matrix(c(1, 3, 2, 5), ncol = 1L)
  X1 <- matrix(c(0, 1, 0, 1), ncol = 1L)
  X2 <- matrix(c(2, 0, 1, 3), ncol = 1L)
  x1_annihilated <- matrix(c(-0.5, 0.5, -0.5, 0.5), ncol = 1L)
  permutation_indices <- matrix(
    c(1L, 2L, 3L, 4L, 3L, 4L, 1L, 2L),
    nrow = 4L
  )
  permutation_basis_indices <- permutation_indices

  statistic <- exactt:::.compute_statistic_engine(
    y = y,
    X1 = X1,
    X2 = X2,
    x1_annihilated = x1_annihilated,
    permutation_indices = permutation_indices,
    basis_indices = permutation_basis_indices,
    studentize = TRUE, denominator = "pivotal", alternative = "two_sided",
    control = exactt_control()
  )

  denominator_design <- cbind(
    exactt:::.generate_permuted_matrix(X1, permutation_basis_indices),
    exactt:::.generate_permuted_matrix(X2, permutation_basis_indices)
  )
  residuals <- .statistic_reference_residuals(
    regressand = exactt:::.generate_permuted_matrix(
      input_matrix = y,
      permutation_indices = permutation_indices,
      drop_dependent = FALSE
    ),
    regressor = denominator_design
  )
  expected <- as.numeric(sqrt(crossprod(x1_annihilated^2, residuals^2)))

  expect_identical(statistic$type, "line")
  expect_equal(statistic$sigma, expected)
})

test_that("denominator engine dispatches pivotal branch", {
  y <- matrix(c(1, 3, 2, 5), ncol = 1L)
  X1 <- matrix(c(0, 1, 0, 1), ncol = 1L)
  X2 <- matrix(numeric(0L), nrow = 4L, ncol = 0L)
  x1_annihilated <- matrix(c(-0.5, 0.5, -0.5, 0.5), ncol = 1L)
  permutation_indices <- matrix(seq_len(4L), ncol = 1L)

  statistic <- exactt:::.compute_statistic_engine(
    y = y,
    X1 = X1,
    X2 = X2,
    x1_annihilated = x1_annihilated,
    permutation_indices = permutation_indices,
    basis_indices = permutation_indices,
    denominator = "pivotal",
    studentize = TRUE, alternative = "two_sided",
    control = exactt_control()
  )

  expect_identical(statistic$type, "line")
  expect_true(is.numeric(statistic$sigma))
})

test_that("annihilate_x1 denominator returns weighted residual polynomials", {
  y <- matrix(c(1, 2, 4, 6, 7, 9), ncol = 1L)
  X1 <- matrix(c(0, 1, 0, 1, 0, 1), ncol = 1L)
  X2 <- matrix(c(2, 0, 1, 3, 4, 2), ncol = 1L)
  x1_annihilated <- matrix(c(-1, 1, -0.5, 0.5, -1, 1), ncol = 1L)
  permutation_indices <- matrix(
    c(1L, 2L, 3L, 4L, 5L, 6L, 3L, 4L, 5L, 6L, 1L, 2L),
    nrow = 6L
  )
  basis_indices <- permutation_indices

  statistic <- exactt:::.compute_statistic_engine(
    y = y,
    X1 = X1,
    X2 = X2,
    x1_annihilated = x1_annihilated,
    permutation_indices = permutation_indices,
    basis_indices = basis_indices,
    studentize = TRUE, denominator = "annihilate_x1", alternative = "two_sided",
    control = exactt_control()
  )

  denominator_design <- cbind(
    X1,
    exactt:::.generate_permuted_matrix(X2, basis_indices)
  )
  y_residuals <- .statistic_reference_residuals(
    regressand = exactt:::.generate_permuted_matrix(
      y,
      permutation_indices,
      drop_dependent = FALSE
    ),
    regressor = denominator_design
  )
  x1_residuals <- .statistic_reference_residuals(
    regressand = exactt:::.generate_permuted_matrix(
      X1,
      permutation_indices,
      drop_dependent = FALSE
    ),
    regressor = denominator_design
  )
  weights <- as.numeric(x1_annihilated)^2
  expected <- rbind(
    constant = colSums(weights * y_residuals^2),
    linear = -2 * colSums(weights * x1_residuals * y_residuals),
    quadratic = colSums(weights * x1_residuals^2)
  )

  expect_identical(statistic$type, "rational")
  expect_null(statistic[["denominator"]])
  expect_equal(unname(statistic$comparison$denominator), unname(expected))
})

test_that("keep_x1 denominator centers permutations without secondary design", {
  y <- matrix(c(1, 2, 4, 6, 7, 9), ncol = 1L)
  X1 <- matrix(c(0, 1, 0, 1, 0, 1), ncol = 1L)
  X2 <- matrix(numeric(0L), nrow = 6L, ncol = 0L)
  x1_annihilated <- matrix(c(-1, 1, -0.5, 0.5, -1, 1), ncol = 1L)
  permutation_indices <- matrix(
    c(1L, 2L, 3L, 4L, 5L, 6L, 3L, 4L, 5L, 6L, 1L, 2L),
    nrow = 6L
  )

  statistic <- exactt:::.compute_statistic_engine(
    y = y,
    X1 = X1,
    X2 = X2,
    x1_annihilated = x1_annihilated,
    permutation_indices = permutation_indices,
    basis_indices = permutation_indices,
    studentize = TRUE, denominator = "keep_x1", alternative = "two_sided",
    control = exactt_control()
  )

  empty_design <- matrix(numeric(0L), nrow = 6L, ncol = 0L)
  y_residuals <- .statistic_reference_residuals(
    regressand = exactt:::.generate_permuted_matrix(
      y,
      permutation_indices,
      drop_dependent = FALSE
    ),
    regressor = empty_design
  )
  x1_residuals <- .statistic_reference_residuals(
    regressand = exactt:::.generate_permuted_matrix(
      X1,
      permutation_indices,
      drop_dependent = FALSE
    ),
    regressor = empty_design
  )
  weights <- as.numeric(x1_annihilated)^2
  expected <- rbind(
    constant = colSums(weights * y_residuals^2),
    linear = -2 * colSums(weights * x1_residuals * y_residuals),
    quadratic = colSums(weights * x1_residuals^2)
  )

  expect_identical(statistic$type, "rational")
  expect_null(statistic[["denominator"]])
  expect_equal(unname(statistic$comparison$denominator), unname(expected))
})

test_that("statistic engine returns rational object for beta-dependent denominators", {
  y <- matrix(c(1, 2, 4, 6, 7, 9), ncol = 1L)
  X1 <- matrix(c(0, 1, 0, 1, 0, 1), ncol = 1L)
  X2 <- matrix(c(2, 0, 1, 3, 4, 2), ncol = 1L)
  x1_annihilated <- matrix(c(-1, 1, -0.5, 0.5, -1, 1), ncol = 1L)
  permutation_indices <- matrix(
    c(1L, 2L, 3L, 4L, 5L, 6L, 3L, 4L, 5L, 6L, 1L, 2L),
    nrow = 6L
  )

  statistic <- exactt:::.compute_statistic_engine(
    y = y,
    X1 = X1,
    X2 = X2,
    permutation_indices = permutation_indices,
    basis_indices = permutation_indices,
    x1_annihilated = x1_annihilated,
    studentize = TRUE,
    denominator = "annihilate_x1",
    alternative = "two_sided",
    control = exactt_control(denominator = "annihilate_x1")
  )

  expect_identical(statistic$type, "rational")
  expect_named(statistic, c("type", "numerator", "root_tolerance",
                            "comparison", "comparison_tolerance"))
  expect_equal(dim(statistic$comparison$denominator), c(3L, ncol(permutation_indices)))
  expect_no_error(exactt:::.check_rational_statistic(statistic))
  old_statistic <- statistic
  old_statistic$denominator <- statistic$comparison$denominator
  old_statistic$comparison <- NULL
  expect_identical(exactt:::.eval_rational_statistic_at(statistic, c(-1, 0, 1)),
                   exactt:::.eval_rational_statistic_at(old_statistic, c(-1, 0, 1)))
})

test_that("studentized IV retains independent directions in the combined orbit", {
  rows <- seq_len(12L)
  swap <- c(7:12, 1:6)
  x <- as.numeric(rows == 1L)
  nuisance <- x[swap] + 2^-26 * (rows == 2L)
  x1 <- matrix(x)
  x2 <- cbind("(Intercept)" = 1, nuisance = nuisance)
  basis <- cbind(rows, swap)
  residualizer <- exactt:::.make_iv_studentized_residualizer(x1, x2, basis)
  design <- cbind("(Intercept)" = 1, exactt:::.build_denominator_pivotal_design(x1, x2, basis))

  # Together the two orbits and the intercept fit four rows individually
  # and a common mean on the remaining rows.
  y <- c(4, -1, 3, 2, 1, 5, 9, 4, -3, 2, -2, 0)
  outcomes <- cbind(y, y[swap])
  remaining <- setdiff(rows, c(1L, 2L, 7L, 8L))
  expected <- outcomes * 0
  expected[remaining, ] <- sweep(outcomes[remaining, ], 2L, colMeans(outcomes[remaining, ]))
  expect_identical(residualizer$rank, 5L)
  expect_identical(residualizer, qr(design, tol = max(dim(design)) * .Machine$double.eps))
  expect_equal(qr.resid(residualizer, outcomes), expected, tolerance = 1e-7)
})

test_that("IV statistic engine computes unstudentized quadratic coefficients", {
  y <- matrix(c(1, 3, 2, 5), ncol = 1L)
  X1 <- matrix(c(0, 1, 0, 1), ncol = 1L)
  X2 <- matrix(numeric(0L), nrow = 4L, ncol = 0L)
  z_annihilated <- matrix(c(-0.5, 0.5, -0.25, 0.25), ncol = 1L)
  permutation_indices <- matrix(
    c(1L, 2L, 3L, 4L, 3L, 4L, 1L, 2L),
    nrow = 4L
  )

  statistic <- exactt:::.compute_statistic_engine(
    y = y,
    X1 = X1,
    X2 = X2,
    permutation_indices = permutation_indices,
    basis_indices = permutation_indices,
    x1_annihilated = NULL,
    z_annihilated = z_annihilated,
    studentize = FALSE,
    denominator = "pivotal",
    alternative = "two_sided",
    control = exactt_control()
  )

  z_dot_x1 <- crossprod(
    z_annihilated,
    exactt:::.generate_permuted_matrix(
      X1,
      permutation_indices,
      drop_dependent = FALSE
    )
  )
  z_dot_y <- crossprod(
    z_annihilated,
    exactt:::.generate_permuted_matrix(
      y,
      permutation_indices,
      drop_dependent = FALSE
    )
  )

  expect_identical(statistic$type, "quadratic")
  expect_equal(statistic$a, as.numeric(colSums(z_dot_x1^2)))
  expect_equal(statistic$b, as.numeric(-2 * colSums(z_dot_y * z_dot_x1)))
  expect_equal(statistic$c, as.numeric(colSums(z_dot_y^2)))
})

test_that("statistic engine returns line object when unstudentized", {
  y <- matrix(c(1, 3, 2, 5), ncol = 1L)
  X1 <- matrix(c(0, 1, 0, 1), ncol = 1L)
  X2 <- matrix(numeric(0L), nrow = 4L, ncol = 0L)
  x1_annihilated <- matrix(c(-0.5, 0.5, -0.5, 0.5), ncol = 1L)
  permutation_indices <- matrix(
    c(1L, 2L, 3L, 4L, 3L, 4L, 1L, 2L),
    nrow = 4L
  )

  statistic <- exactt:::.compute_statistic_engine(
    y = y,
    X1 = X1,
    X2 = X2,
    permutation_indices = permutation_indices,
    basis_indices = permutation_indices,
    x1_annihilated = x1_annihilated,
    studentize = FALSE,
    denominator = "pivotal",
    alternative = "two_sided",
    control = exactt_control()
  )

  expected_m <- as.numeric(-crossprod(
    x1_annihilated,
    matrix(
      X1[as.vector(permutation_indices), , drop = FALSE],
      ncol = ncol(permutation_indices)
    )
  ))
  expected_b <- as.numeric(crossprod(
    x1_annihilated,
    matrix(
      y[as.vector(permutation_indices), , drop = FALSE],
      ncol = ncol(permutation_indices)
    )
  ))

  expect_identical(statistic$type, "line")
  expect_equal(statistic$m, expected_m)
  expect_equal(statistic$b, expected_b)
})
