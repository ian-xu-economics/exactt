# QR of the combined orbit design, including an intercept, for the pivotal QY.
.make_iv_studentized_residualizer <- function(X1, X2, basis_indices) {
  design <- .build_denominator_pivotal_design(
    X1 = X1,
    X2 = X2,
    permutation_basis_indices = basis_indices
  )
  design <- cbind("(Intercept)" = 1, design)

  .design_qr(design)
}


# For one action, compute the covariance of the weighted instrument moments.
.iv_instrument_covariance <- function(residuals, instruments) {
  crossprod(residuals * instruments)
}

# Symmetrize the difference-of-squares form for the direct covariance gap.
.iv_covariance_gap <- function(residuals, difference, total) {
  product <- crossprod(residuals * difference, residuals * total)
  (product + t(product)) / 2
}


# Solve an IV covariance system, using Cholesky when possible.
.solve_iv_sigma <- function(sigma, rhs, tolerance) {
  chol_factor <- tryCatch(
    chol(sigma),
    error = function(error) NULL
  )

  if (!is.null(chol_factor)) {
    return(backsolve(
      chol_factor,
      forwardsolve(t(chol_factor), rhs)
    ))
  }

  tryCatch(
    qr.solve(sigma, rhs, tol = tolerance),
    error = function(error) {
      .abort(
        "The IV covariance matrix is singular for at least one permutation.",
        call. = FALSE
      )
    }
  )
}

# Build the design used to residualize denominator components.
.build_denominator_pivotal_design <- function(X1,
                                              X2,
                                              permutation_basis_indices) {
  gx1 <- .generate_permuted_matrix(
    input_matrix = X1,
    permutation_indices = permutation_basis_indices
  )

  if (.denominator_has_no_secondary_design(X2)) {
    return(gx1)
  }

  cbind(
    gx1,
    .generate_permuted_matrix(
      input_matrix = X2,
      permutation_indices = permutation_basis_indices
    )
  )
}

# Detect denominator cases without a nontrivial nuisance design.
.denominator_has_no_secondary_design <- function(X2) {
  ncol(X2) == 0L || .is_intercept_only_matrix(X2)
}
