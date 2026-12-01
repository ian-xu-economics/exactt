#' Compute the IV quadratic statistic coefficients
#'
#' @param y Outcome matrix.
#' @param X1 Primary regressor matrix.
#' @param X2 Nuisance regressor matrix.
#' @param z_annihilated Residualized excluded instruments.
#' @param permutation_indices Row permutations.
#' @param basis_indices Basis indices for studentized residualization.
#' @param studentize If `TRUE`, use permutation-specific residual covariance.
#' @param root_tolerance Tolerance used when solving covariance systems.
#' @param tied_iv_actions Optional logical mask of block actions whose IV
#'   statistic equals the identity statistic at every null.
#'
#' @return A `"quadratic"` statistic object.
#'
#' @details
#' For each permutation, the IV comparison against the identity statistic is a
#' quadratic function of the null value. The p-value curve builder consumes the
#' resulting coefficient vectors.
#'
#' @noRd
.compute_iv_statistic_engine <- function(
    y,
    X1,
    X2,
    z_annihilated,
    permutation_indices,
    basis_indices,
    studentize,
    root_tolerance,
    tied_iv_actions = NULL
) {
  inputs <- .prepare_iv_statistic_inputs(
    y = y,
    X1 = X1,
    X2 = X2,
    z_annihilated = z_annihilated,
    permutation_indices = permutation_indices,
    basis_indices = basis_indices
  )

  # Compute the identity once and keep a coefficient column for every action.
  actions <- seq_len(ncol(permutation_indices))
  tied <- actions[tied_iv_actions]
  tied <- tied[tied != 1L]
  if (length(tied)) actions <- actions[-tied]
  coefficients <- if (studentize) {
    residualizer <- .make_iv_studentized_residualizer(
      X1 = inputs$X1,
      X2 = inputs$X2,
      basis_indices = inputs$basis_indices
    )
    .pivotal_iv_coefficients(
      inputs$y, inputs$X1, inputs$z_annihilated, inputs$permutation_indices,
      as.numeric(qr.resid(residualizer, inputs$y)), root_tolerance, actions
    )
  } else {
    .unstudentized_iv_coefficients(
      inputs$y, inputs$X1, inputs$z_annihilated, inputs$permutation_indices, actions
    )
  }
  if (length(tied)) {
    for (term in c("a", "b", "c")) coefficients[[term]][tied] <- coefficients[[term]][1L]
  }

  list(
    type = "quadratic",
    a = coefficients$a,
    b = coefficients$b,
    c = coefficients$c,
    root_tolerance = root_tolerance,
    studentized = studentize,
    coefficient_gaps = coefficients$coefficient_gaps
  )
}

# Trim IV inputs to the rows represented in the permutation matrix.
.prepare_iv_statistic_inputs <- function(
    y,
    X1,
    X2,
    z_annihilated,
    permutation_indices,
    basis_indices
) {
  n_obs <- nrow(permutation_indices)
  row_index <- seq_len(n_obs)
  z_annihilated <- .validate_z_annihilated(
    z_annihilated = z_annihilated,
    X1 = X1[row_index, , drop = FALSE]
  )

  list(
    y = y[row_index, , drop = FALSE],
    X1 = X1[row_index, , drop = FALSE],
    X2 = X2[row_index, , drop = FALSE],
    z_annihilated = z_annihilated[row_index, , drop = FALSE],
    permutation_indices = permutation_indices,
    basis_indices = basis_indices[row_index, , drop = FALSE]
  )
}

# Check residualized instruments against the primary regressor rows.
.validate_z_annihilated <- function(z_annihilated, X1) {
  z_annihilated <- .as_numeric_matrix(
    z_annihilated,
    "z_annihilated"
  )

  if (nrow(z_annihilated) != nrow(X1)) {
    .abort(
      "`z_annihilated` must have the same number of rows as `X1`.",
      call. = FALSE
    )
  }

  z_annihilated
}


# Report the unstudentized score levels separately from their direct gaps.
.unstudentized_iv_coefficients <- function(y, x, z_annihilated, permutation_indices,
                                           actions = seq_len(ncol(permutation_indices))) {
  n_perms <- ncol(permutation_indices)
  a <- numeric(n_perms)
  b <- numeric(n_perms)
  c <- numeric(n_perms)

  for (g in actions) {
    moments <- .unstudentized_iv_moments(y, x, z_annihilated, permutation_indices[, g])
    z_dot_x1 <- moments$x
    z_dot_y <- moments$y

    a[[g]] <- as.numeric(crossprod(z_dot_x1))
    b[[g]] <- as.numeric(-2 * crossprod(z_dot_y, z_dot_x1))
    c[[g]] <- as.numeric(crossprod(z_dot_y))
  }

  names(a) <- names(b) <- names(c) <- colnames(permutation_indices)
  list(a = a, b = b, c = c, coefficient_gaps =
         .unstudentized_iv_coefficient_gaps(y, x, z_annihilated, permutation_indices, actions))
}


# Coefficients of (1,t) H (1,t)' in increasing powers. The gap form H need
# not be symmetric, so both off-diagonal entries contribute to the linear term.
.iv_quadratic_terms <- function(form) {
  c(form[1L, 1L], form[1L, 2L] + form[2L, 1L], form[2L, 2L])
}

# Pivotal IV uses g(QY) even for a supplied orbit basis. Moving g onto the
# instruments gives Z_g = g^{-1} Z and keeps the same residuals for every action.
.pivotal_iv_coefficients <- function(y, x, instruments, indices, residuals, tolerance,
                                     actions = seq_len(ncol(indices))) {
  rows <- seq_len(nrow(instruments))
  if (!all(indices[, 1L] == rows)) {
    .abort("The first column of pivotal IV permutation indices must be the identity.", call. = FALSE)
  }
  # Multiplying these two columns by (1,t)' gives Y - t X1.
  data_columns <- cbind(y, -x)
  identity_moments <- .iv_instrument_moments(instruments, data_columns)
  identity_covariance <- .iv_instrument_covariance(residuals, instruments)
  identity_solution <- .solve_iv_sigma(identity_covariance, identity_moments, tolerance)

  levels <- matrix(0, 3L, ncol(indices), dimnames = list(NULL, colnames(indices)))
  gaps <- levels
  rownames(gaps) <- c("delta_c", "delta_b", "delta_a")
  levels[, 1L] <- .iv_quadratic_terms(crossprod(identity_moments, identity_solution))
  for (g in actions[-1L]) {
    inverse_rows <- match(rows, indices[, g])
    if (anyNA(inverse_rows)) {
      .abort("Each pivotal IV permutation must contain every row exactly once.", call. = FALSE)
    }
    permuted <- instruments[inverse_rows, , drop = FALSE]
    difference <- permuted - instruments
    total <- permuted + instruments
    covariance <- .iv_instrument_covariance(residuals, permuted)
    covariance_gap <- .iv_covariance_gap(residuals, difference, total)

    moments <- .iv_instrument_moments(permuted, data_columns)
    moment_gap <- .iv_instrument_moments(difference, data_columns)
    moment_sum <- .iv_instrument_moments(total, data_columns)
    # Factor this covariance once for the score, the moment sum, and the
    # identity moments appearing in the inverse-covariance correction.
    solved <- .solve_iv_sigma(covariance, cbind(moments, moment_sum, identity_moments), tolerance)
    levels[, g] <- .iv_quadratic_terms(crossprod(moments, solved[, 1:2, drop = FALSE]))
    moment_term <- crossprod(moment_gap, solved[, 3:4, drop = FALSE])
    covariance_term <- crossprod(solved[, 5:6, drop = FALSE], covariance_gap %*% identity_solution)
    gaps[, g] <- .iv_quadratic_terms(moment_term - covariance_term)
  }
  list(a = levels[3L, ], b = levels[2L, ], c = levels[1L, ], coefficient_gaps = gaps)
}

# Coefficients of Q_g(t) - Q_Id(t), in increasing powers of t. For each
# instrument, factor the difference of squares of its two score lines.
.unstudentized_iv_coefficient_gaps <- function(y, x, instruments, indices,
                                                actions = seq_len(ncol(indices))) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  n_perms <- ncol(indices)
  gaps <- matrix(0, 3L, n_perms,
                 dimnames = list(c("delta_c", "delta_b", "delta_a"), colnames(indices)))
  active <- actions[-1L]
  if (!length(active)) return(gaps)

  batch_size <- .direct_batch_size(length(y))
  starts <- seq.int(1L, length(active), by = batch_size)
  for (j in seq_len(ncol(instruments))) {
    z <- instruments[, j]
    x_bound <- .direct_dot_error_bound(z, x)
    y_bound <- .direct_dot_error_bound(z, y)
    for (start in starts) {
      columns <- active[seq.int(start, min(start + batch_size - 1, length(active)))]
      permutations <- indices[, columns, drop = FALSE]
      # Rows are z'(g-I) and z'(g+I) applied to the original data.
      pairs <- .iv_moment_contrasts(z, x, y, permutations, x_bound, y_bound)
      x_pair <- pairs$x
      y_pair <- pairs$y
      gaps[, columns] <- gaps[, columns, drop = FALSE] + rbind(
        y_pair[1L, ] * y_pair[2L, ],
        -(x_pair[1L, ] * y_pair[2L, ] + y_pair[1L, ] * x_pair[2L, ]),
        x_pair[1L, ] * x_pair[2L, ]
      )
    }
  }
  gaps
}
