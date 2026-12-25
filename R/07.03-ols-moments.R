# Select and compute OLS moment contrasts without applying studentization.
.compute_ols_moments <- function(x, y, v, nuisance, permutation_indices, context,
                                 studentize, pivotal, integer_scores, two_sided) {
  if (!pivotal) {
    return(.direct_comparison_numerators(
      x, y, v, permutation_indices, context, studentize, integer_scores
    ))
  }
  # When g fixes the ordered X1 blocks, g^{-1}w = w. Reuse the identity for
  # these actions. Full block-contrast rank gives the same result for all actions.
  actions <- seq_len(ncol(permutation_indices))
  tied <- if (isTRUE(context$block_certificate)) actions else actions[context$fixed_x1_actions]
  all_tied <- length(tied) == length(actions)
  tied <- tied[tied != 1L]
  active <- if (length(tied)) actions[-tied] else actions
  opposite <- integer()
  if (length(active) > 1L && !is.null(context$fixed_x1_actions)) {
    opposite <- .pivotal_opposite_columns(x, nuisance, permutation_indices, active[-1L])
    if (length(opposite)) active <- active[!active %in% opposite]
  }
  coefficients <- .direct_pivotal_numerators(
    x, y, v, permutation_indices,
    computed_weights = isTRUE(context$automatic_nuisance_projection), two_sided = two_sided,
    action_columns = active
  )
  identity <- coefficients$identity      # (b_Id, m_Id)
  gaps <- coefficients$gaps
  if (length(tied) || length(opposite)) {
    # Restore the original action order and exactly fill certified moments.
    positions <- rep.int(1L, length(actions))
    positions[active] <- seq_along(active)
    gaps <- gaps[, positions, drop = FALSE]
    if (length(opposite)) {
      gaps[1:2, opposite] <- -2 * identity
      if (two_sided) gaps[3:4, opposite] <- 0
    }
  } else {
    positions <- NULL
  }
  list(identity = identity, gaps = gaps, active = active, positions = positions,
       all_tied = all_tied, tied = tied, opposite = opposite)
}


# Reduce one active batch in C++, then apply the same cancellation checks as
# the R batch. Generic slopes have a leading minus sign in the stored result.
.direct_native_numerator_batch <- function(x, y, v, indices, invariant, y_bound, x_bound) {
  gaps <- .direct_numerator_batch_cpp(x, y, v, indices, invariant)
  gaps[1L, ] <- .direct_recover_contrast(v, y, indices, -1L, gaps[1L, ], NULL, y_bound)
  gaps[3L, ] <- .direct_recover_contrast(v, y, indices, 1L, gaps[3L, ], NULL, y_bound)
  if (!invariant) {
    gaps[2L, ] <- -.direct_recover_contrast(v, x, indices, -1L, -gaps[2L, ], NULL, x_bound)
    gaps[4L, ] <- -.direct_recover_contrast(v, x, indices, 1L, -gaps[4L, ], NULL, x_bound)
  }
  gaps
}

# Certify small-integer intercept-only scores. The bounds cover every integer
# multiplication and partial sum for either orientation and either sign.
.direct_integer_centered_coefficients <- function(x, y, indices, projected = NULL) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  n <- length(x)
  if (any(!is.finite(c(x, y))) || any(x != trunc(x)) || any(y != trunc(y)) ||
      n * max(abs(x)) > 2^48 || max(abs(y)) > 2^48) return(NULL)
  weights <- n * x - sum(x)
  if (2 * n * max(abs(weights)) * max(abs(c(x, y))) > 2^50) return(NULL)
  if (is.null(projected)) return(.direct_integer_weighted_coefficients(x, y, weights, indices))
  # For an intercept-only projection the fraction-free algorithm reduced
  # (n*x - sum(x))/n by a common integer divisor. Restore that exact factor.
  factor <- n / projected$scale
  list(identity = projected$identity * factor, gaps = projected$gaps * factor)
}

# Either integer certificate bounds the exact unscaled weights and scores.
.direct_integer_weighted_coefficients <- function(x, y, weights, indices) {
  identity <- c(b = sum(weights * y), m = -sum(weights * x))
  gaps <- .empty_numerator_comparisons(ncol(indices))
  size <- .direct_batch_size(length(weights))
  for (start in seq.int(1L, ncol(indices), by = size)) {
    columns <- seq.int(start, min(start + size - 1, ncol(indices)))
    p <- indices[, columns, drop = FALSE]
    gaps[c(1L, 3L), columns] <- .direct_data_contrasts(weights, y, p)
    gaps[c(2L, 4L), columns] <- -.direct_data_contrasts(weights, x, p)
  }
  list(identity = identity, gaps = gaps)
}

# One column per action holds its intercept and slope differences and sums.
.empty_numerator_comparisons <- function(actions) {
  matrix(0, 4L, actions, dimnames = list(c("delta_b", "delta_m", "sum_b", "sum_m"), NULL))
}

# Build the comparison bank from the cached residualized regressor. Structural
# certificates precede floating contrasts; projection identities require the
# provenance of the annihilator and never apply to an arbitrary expert vector.
.direct_comparison_numerators <- function(x, y, v, indices, context, studentize,
                                          projected) {
  n <- length(v)
  actions <- ncol(indices)
  if (isTRUE(context$x1_in_nuisance_span)) {
    # Q_GX2 X1 = 0 gives the zero line for every permutation and every null.
    tied <- rep(TRUE, actions)
    return(list(identity = c(b = 0, m = 0), gaps = .empty_numerator_comparisons(actions),
                same = tied, opposite = tied, nuisance_symmetry = logical(actions),
                scale = 1, integer_centering = FALSE))
  }
  invariant <- isTRUE(context$numerator_invariant)
  # A supplied basis must span the nuisance orbit. Computed weights therefore
  # use squared slopes even when generated-group symmetry proofs are unavailable.
  squared_slopes <- invariant || isTRUE(context$automatic_nuisance_projection)
  integer_scores <- if (!studentize && isTRUE(context$integer_centering_eligible)) {
    .direct_integer_centered_coefficients(x, y, indices, projected)
  }
  centered <- !is.null(integer_scores)
  if (!centered && !is.null(projected)) {
    # Nuisance-adjusted scores use the usual unscaled comparison units.
    integer_scores <- list(identity = projected$identity / projected$scale,
                           gaps = projected$gaps / projected$scale)
  }
  if (is.null(integer_scores)) {
    identity <- c(b = .direct_identity_dot(v, y),
                  m = if (squared_slopes) -sum(v^2) else -.direct_identity_dot(v, x))
    gaps <- .empty_numerator_comparisons(actions)
    y_bound <- .direct_dot_error_bound(v, y)
    x_bound <- if (!squared_slopes) .direct_dot_error_bound(v, x)
  } else {
    identity <- integer_scores$identity
    gaps <- integer_scores$gaps
  }
  complement <- if (invariant && isTRUE(context$nuisance_has_constant)) {
    .comparison_constant_complement(x)
  }
  bound <- 64 * n * .Machine$double.eps * max(.comparison_norm(x), .comparison_norm(v))
  same <- opposite <- nuisance_symmetry <- logical(actions)
  size <- .direct_batch_size(n)
  native <- is.null(integer_scores) && identical(.native_backend_state$mode, "Rcpp") &&
    is.integer(indices) && .native_kernels_available()
  for (start in seq.int(1L, actions, by = size)) {
    columns <- seq.int(start, min(start + size - 1, actions))
    p <- indices[, columns, drop = FALSE]
    permuted_v <- matrix(v[p], n)
    flags <- .direct_batch_symmetries(x, v, p, permuted_v, context,
                                      columns, bound, complement)
    same[columns] <- flags$same
    opposite[columns] <- flags$opposite
    nuisance_symmetry[columns] <- flags$nuisance_symmetry
    if (!is.null(integer_scores)) next
    active <- !flags$same & !flags$opposite
    if (!any(active)) next
    if (!all(active)) {
      columns <- columns[active]
      p <- p[, active, drop = FALSE]
      if (!native && squared_slopes) permuted_v <- permuted_v[, active, drop = FALSE]
    }
    if (native) {
      gaps[, columns] <- .direct_native_numerator_batch(x, y, v, p, squared_slopes, y_bound, x_bound)
      next
    }
    gaps[c(1L, 3L), columns] <- .direct_data_contrasts(v, y, p, y_bound)
    if (squared_slopes) {
      gaps[2L, columns] <- colSums((permuted_v - v)^2) / 2
      gaps[4L, columns] <- -colSums((permuted_v + v)^2) / 2
    } else {
      gaps[c(2L, 4L), columns] <- -.direct_data_contrasts(v, x, p, x_bound)
    }
  }
  if (is.null(integer_scores)) {
    gaps[3:4, same] <- 2 * identity
    gaps[1:2, opposite & !same] <- -2 * identity
  }
  zero <- context$zero_intercepts
  if (length(zero) && any(!zero)) {
    # A supplied basis contains Y but only some gY. With b_Id = 0,
    # both the slope-independent contrasts b_g +/- b_Id equal b_g.
    outside <- which(!zero & !same & !opposite)
    b <- numeric(actions)
    b[outside] <- if (is.null(integer_scores)) {
      vapply(outside, function(g) .direct_identity_dot(v, y[indices[, g]]), numeric(1L))
    } else identity[[1L]] + gaps[1L, outside]
    identity[[1L]] <- 0
    gaps[1L, ] <- gaps[3L, ] <- b
  }
  gaps[1:2, 1L] <- 0
  list(identity = identity, gaps = gaps, same = same, opposite = opposite,
       nuisance_symmetry = nuisance_symmetry, scale = if (centered) n else 1,
       integer_centering = centered)
}


# If X1 + gX1 is constant, projecting out that constant gives g*w = -w.
# A zero sum needs no intercept. Check only the remaining generated actions.
.pivotal_opposite_columns <- function(x, nuisance, indices, columns) {
  complement <- .comparison_constant_complement(x)
  if (is.null(complement) ||
      (complement[1L] != -x[1L] && !.comparison_nuisance_has_constant(nuisance))) {
    return(integer())
  }
  opposite <- logical(length(columns))
  size <- .direct_batch_size(length(x))
  for (start in seq.int(1L, length(columns), by = size)) {
    batch <- seq.int(start, min(start + size - 1, length(columns)))
    opposite[batch] <- .comparison_matching_columns(x, complement, indices, columns[batch])
  }
  columns[opposite]
}

# Return (b_Id, m_Id) and each permutation's intercept and slope differences.
# Two-sided tests also use their sums. For v = Q_{GX2} X1 the slopes use squared norms.
.direct_pivotal_numerators <- function(x, y, v, indices, computed_weights, two_sided = TRUE,
                                       action_columns = seq_len(ncol(indices))) {
  identity <- c(b = sum(v * y), m = if (computed_weights) -sum(v^2) else -sum(v * x))
  rows <- c("delta_b", "delta_m")
  if (two_sided) rows <- c(rows, "sum_b", "sum_m")
  actions <- length(action_columns)
  gaps <- matrix(0, length(rows), actions, dimnames = list(rows, NULL))
  batch_size <- .direct_batch_size(length(v))
  native <- identical(.native_backend_state$mode, "Rcpp") &&
    is.integer(indices) && .native_kernels_available()
  for (start in seq.int(1L, actions, by = batch_size)) {
    columns <- seq.int(start, min(start + batch_size - 1, actions))
    p <- indices[, action_columns[columns], drop = FALSE]
    if (native) {
      gaps[, columns] <- .direct_numerator_batch_cpp(x, y, v, p, computed_weights, two_sided)
    } else {
      permuted_y <- matrix(y[p], nrow = length(y))
      gaps[1L, columns] <- crossprod(v, permuted_y - y)
      if (two_sided) gaps[3L, columns] <- crossprod(v, permuted_y + y)
      if (computed_weights) {
        permuted_v <- matrix(v[p], nrow = length(v))
        gaps[2L, columns] <- colSums((permuted_v - v)^2) / 2
        if (two_sided) gaps[4L, columns] <- -colSums((permuted_v + v)^2) / 2
      } else {
        permuted_x <- matrix(x[p], nrow = length(x))
        gaps[2L, columns] <- -crossprod(v, permuted_x - x)
        if (two_sided) gaps[4L, columns] <- -crossprod(v, permuted_x + x)
      }
    }
  }
  gaps[1:2, 1L] <- 0
  if (two_sided) gaps[3:4, 1L] <- 2 * identity
  list(identity = identity, gaps = gaps)
}
