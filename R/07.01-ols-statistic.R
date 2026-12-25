# Prepare OLS-specific scores and metadata before the direct comparison.
.compute_ols_statistic_engine <- function(y, X1, X2, permutation_indices,
                                          basis_indices, x1_annihilated,
                                          studentize, denominator, alternative,
                                          control, comparison_context) {
  zero_intercepts <- comparison_context$zero_intercepts
  # In unstudentized OLS, Y enters only through the intercepts. Use exact
  # zeros for these products while keeping the computed slopes at every null.
  if (length(zero_intercepts) && all(zero_intercepts)) y[] <- 0
  integer_numerator <- if (!isTRUE(comparison_context$x1_in_nuisance_span)) {
    .resolve_integer_nuisance_coefficients(
      y, X1, X2, basis_indices, permutation_indices, x1_annihilated,
      studentize, control, comparison_context$automatic_nuisance_projection,
      comparison_context$numerical_nuisance_rank
    )
  }
  integer_scores <- integer_numerator$direct_scores
  if (!is.null(integer_scores)) {
    integer_numerator$direct_scores <- NULL
  }
  statistic <- .compute_direct_statistic_engine(
    y = y, X1 = X1, X2 = X2, permutation_indices = permutation_indices,
    basis_indices = basis_indices, x1_annihilated = x1_annihilated,
    studentize = studentize, denominator = denominator, control = control,
    context = comparison_context, integer_scores = integer_scores, alternative = alternative
  )
  if (isTRUE(statistic$comparison$diagnostics$paired_common_scale)) {
    integer_numerator <- .resolve_integer_nuisance_coefficients(
      y, X1, X2, basis_indices, permutation_indices, x1_annihilated,
      studentize, control, comparison_context$automatic_nuisance_projection,
      comparison_context$numerical_nuisance_rank, common_pivotal_scale = TRUE)
    if (!is.null(integer_numerator)) {
      integer_numerator$direct_scores <- NULL
      cutoff <- .certified_affine_cutoff(integer_numerator$b, integer_numerator$m,
        statistic$comparison$comparison_tolerance, alternative)
      if (is.na(cutoff)) integer_numerator <- NULL
    }
  }
  if (!is.null(integer_numerator)) {
    integer_numerator$b[zero_intercepts] <- 0
    statistic$integer_numerator <- integer_numerator
    statistic$comparison$paired_boundary <- NULL
    statistic$comparison$integer_numerator <- integer_numerator
    statistic$comparison$diagnostics$integer_nuisance_projection <- TRUE
  }
  if (isTRUE(comparison_context$x1_in_nuisance_span)) {
    statistic$comparison$diagnostics$x1_in_nuisance_span <- TRUE
  }
  if (!studentize && is.null(integer_numerator) && !any(zero_intercepts) &&
      isTRUE(comparison_context$automatic_nuisance_projection) &&
      !isTRUE(comparison_context$x1_in_nuisance_span) &&
      is.null(statistic$comparison$paired_boundary)) {
    statistic$comparison$expanded_numerator <- .expanded_ols_numerator(
      y, X1, X2, basis_indices, permutation_indices, x1_annihilated, control,
      comparison_context$numerical_nuisance_rank, statistic$comparison$comparison_tolerance)
  }
  statistic$comparison_tolerance <- statistic$comparison$comparison_tolerance
  statistic
}


# Construct one direct OLS comparison per action from residualized weights.
.compute_direct_statistic_engine <- function(y, X1, X2, permutation_indices,
                                             basis_indices, x1_annihilated,
                                             studentize, denominator, control,
                                             context = NULL, integer_scores = NULL,
                                             alternative = "two_sided") {
  rows <- seq_len(nrow(permutation_indices))
  y <- as.numeric(y[rows, , drop = FALSE])
  x <- as.numeric(X1[rows, , drop = FALSE])
  v <- as.numeric(.validate_x1_annihilated(
    x1_annihilated[rows, , drop = FALSE], X1[rows, , drop = FALSE]
  ))
  tolerance <- .resolve_comparison_tolerance(control$comparison_tolerance)
  pivotal <- studentize && denominator == "pivotal"
  if (!pivotal && is.null(context)) {
    context <- list(numerator_invariant = FALSE, group_invariant = FALSE,
                    block_certificate = FALSE)
  }
  nuisance <- X2[rows, , drop = FALSE]
  basis <- basis_indices[rows, , drop = FALSE]
  two_sided <- alternative == "two_sided"
  moments <- .compute_ols_moments(
    x, y, v, nuisance, permutation_indices, context, studentize, pivotal,
    integer_scores, two_sided
  )
  if ((pivotal || !studentize) && is.null(integer_scores) &&
      isTRUE(context$automatic_nuisance_projection) && isTRUE(context$generated_group) &&
      !any(context$zero_intercepts) && !isTRUE(context$x1_in_nuisance_span)) {
    paired <- .paired_ols_identity(x, y, nuisance, basis, context$numerical_nuisance_rank,
                                  moments$identity[[1L]], with_boundary = TRUE)
    if (!is.null(paired)) {
      identity <- paired$identity
      if (ncol(permutation_indices) == 2L && all(permutation_indices == basis)) {
        moments$paired_boundary <- paired$boundary
      }
      moved <- which(basis[, 2L] != seq_along(x))[1L]
      swapped <- permutation_indices[moved, ] != moved
      moments$identity <- identity
      moments$gaps[1:2, ] <- outer(identity, -2 * swapped)
      if (nrow(moments$gaps) == 4L) moments$gaps[3:4, ] <- outer(identity, 2 * !swapped)
    }
  }
  studentization <- .compute_ols_studentization(
    y, x, nuisance, v, basis, permutation_indices, context, studentize,
    denominator, pivotal, moments, control$max_batch_cells
  )
  if (pivotal) {
    statistic <- .assemble_ols_pivotal_comparison(moments, studentization$scales, context, tolerance, two_sided)
    if (isTRUE(studentization$scales$paired_common)) statistic$comparison$paired_boundary <- moments$paired_boundary
    return(statistic)
  }
  coefficients <- moments
  gaps <- coefficients$gaps
  identity <- coefficients$identity
  same <- coefficients$same
  opposite <- coefficients$opposite
  numerator_scale <- coefficients$scale
  prepared <- studentization$prepared
  scales <- studentization$scales
  squared <- scales$squared
  factors <- scales$factors
  delta_squared <- scales$delta_squared

  numerator <- data.frame(b = (identity[[1L]] + gaps[1L, ]) / numerator_scale,
                          m = (identity[[2L]] + gaps[2L, ]) / numerator_scale)
  numerator[same, ] <- rep(identity / numerator_scale, each = sum(same))
  numerator[opposite & !same, ] <- rep(-identity / numerator_scale,
                                       each = sum(opposite & !same))
  statistic <- if (prepared$type == "constant") {
    list(type = "line", b = numerator$b, m = numerator$m)
  } else {
    list(type = "rational", numerator = numerator,
         root_tolerance = control$denominator_root_tolerance)
  }
  comparison <- list(
    comparison_tolerance = tolerance,
    numerator_scale = numerator_scale,
    version = 1L,
    identity = identity,
    numerator = gaps,
    denominator = squared,
    denominator_delta = delta_squared,
    denominator_factor = factors,
    denominator_type = prepared$type,
    denominator_rule = prepared$rule,
    root_tolerance = control$denominator_root_tolerance,
    same_numerator = same,
    opposite_numerator = opposite,
    diagnostics = list(
      numerator_invariant = isTRUE(context$numerator_invariant),
      integer_centering_certificate = coefficients$integer_centering,
      denominator_invariant = prepared$invariant,
      block_certificate = isTRUE(context$block_certificate),
      nuisance_symmetry = coefficients$nuisance_symmetry,
      projection_invariant = isTRUE(context$projection_invariant),
      nuisance_rank = context$nuisance_rank,
      nuisance_columns = context$nuisance_columns
    )
  )
  if (prepared$type == "constant") {
    comparison$minus <- gaps[1:2, , drop = FALSE]
    comparison$plus <- gaps[3:4, , drop = FALSE]
  }
  if (any(!is.finite(c(identity, gaps, squared, delta_squared, factors,
                       comparison$minus, comparison$plus)))) {
    .abort("Direct comparison coefficients overflowed. Rescale the inputs.",
           call. = FALSE)
  }
  comparison$diagnostics$integer_keep_x1_zero_audit <-
    if (studentize && denominator == "keep_x1" &&
        isTRUE(context$integer_centering_eligible)) {
      .audit_integer_keep_x1_zero(comparison, x, y, permutation_indices)
    } else "unsupported"
  if (!studentize) comparison$paired_boundary <- moments$paired_boundary
  statistic[["comparison"]] <- comparison
  statistic
}


# A scale fixed across nulls yields affine comparison coefficients.
.assemble_ols_pivotal_comparison <- function(moments, scales, context,
                                              tolerance, two_sided) {
  identity <- moments$identity
  gaps <- moments$gaps
  tied <- moments$tied
  opposite <- moments$opposite
  all_tied <- moments$all_tied
  # r_g = (sigma_g^2 - sigma_Id^2) / [(sigma_g + sigma_Id) sigma_Id].
  sigma <- scales$sigma
  relative_gap <- scales$gap / (sigma + sigma[1L]) / sigma[1L]
  adjustment <- outer(identity, relative_gap)
  # At zero tolerance, minus gives crossings with T_Id. A two-sided test
  # also needs plus for crossings with -T_Id.
  comparison <- list(
    version = 2L, comparison_tolerance = tolerance, denominator_type = "numeric",
    identity = identity, numerator = gaps, minus = gaps[1:2, , drop = FALSE] - adjustment
  )
  if (two_sided) comparison$plus <- gaps[3:4, , drop = FALSE] + adjustment
  if (!all_tied && length(tied)) comparison$tied_columns <- tied
  if (length(opposite)) comparison$opposite_columns <- opposite
  comparison$denominator <- rbind(scales$variance, 0, 0)
  comparison$denominator_delta <- rbind(scales$gap, 0, 0)
  comparison$denominator_factor <- rbind(sigma, 0, 0)
  comparison$diagnostics <- list(block_certificate = all_tied,
                                 nuisance_rank = context$nuisance_rank,
                                 nuisance_columns = context$nuisance_columns)

  if (isTRUE(scales$paired_common)) comparison$diagnostics$paired_common_scale <- TRUE

  # The reporting coefficients describe T_g itself.
  list(type = "line", b = (identity[[1L]] + gaps[1L, ]) / sigma,
       m = (identity[[2L]] + gaps[2L, ]) / sigma, sigma = sigma,
       comparison = comparison)
}


# Distribution values are for reporting. Inference uses comparison coefficients
# even when reconstruction rounds a small difference out of these values.
.evaluate_direct_randomization_statistic <- function(statistic, beta0) {
  comparison <- statistic[["comparison"]]
  # Previously saved exact fits store their original lines as rational strings.
  if (!is.null(comparison$exact)) {
    exact <- comparison$exact
    return(matrix(vapply(beta0, function(beta) {
      as.numeric((gmp::as.bigq(exact$b) + gmp::as.bigq(beta) *
        gmp::as.bigq(exact$m)) / exact$scale)
    }, numeric(length(exact$b))), nrow = length(exact$b)))
  }
  numerator <- comparison$numerator
  identity <- comparison$identity[[1L]] + comparison$identity[[2L]] * beta0
  values <- matrix(identity, ncol(numerator), length(beta0), byrow = TRUE) +
    numerator[1L, ] + outer(numerator[2L, ], beta0)
  if (identical(comparison$version, 2L)) {
    opposite <- comparison$opposite_columns
    if (length(opposite)) values[opposite, ] <- rep(-identity, each = length(opposite))
    return(values / statistic$sigma)
  }
  values[comparison$same_numerator, ] <- rep(identity,
                                            each = sum(comparison$same_numerator))
  opposite <- comparison$opposite_numerator & !comparison$same_numerator
  values[opposite, ] <- rep(-identity, each = sum(opposite))
  for (g in seq_len(nrow(values))) {
    sigma <- .direct_denominator_scale(comparison$denominator_factor[, g], beta0)
    .check_direct_denominator_scale(sigma)
    values[g, ] <- values[g, ] / sigma /
      (if (is.null(comparison$numerator_scale)) 1 else comparison$numerator_scale)
  }
  values
}

# Detection only at beta0=0, not a certificate for the fitted curve. For a
# bounded integer intercept-only keep_x1 model, w=n*x-sum(x), r=n*y-sum(y)
# give N_g=w'y_g and D_g=sum(w^2*r_g^2). Common positive factors cancel.
# Unsupported inputs retain the generic path; a proven disagreement aborts.
.audit_integer_keep_x1_zero <- function(comparison, x, y, indices) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  n <- length(x)
  if (any(!is.finite(c(x, y))) || any(x != trunc(x)) || any(y != trunc(y)) ||
      n * max(abs(c(x, y))) > 2^48) return("unsupported")
  weights <- n * x - sum(x)
  residual <- n * y - sum(y)
  numerator_bound <- n * max(abs(weights)) * max(abs(y))
  denominator_bound <- n * max(abs(weights))^2 * max(abs(residual))^2
  if (numerator_bound > 2^48 || denominator_bound > 2^48) return("unsupported")
  numerator <- colSums(weights * matrix(y[indices], nrow = n))
  squared <- colSums(weights^2 * matrix(residual[indices]^2, nrow = n))
  if (max(abs(numerator))^2 * max(squared) > 2^50) return("unsupported")
  # The guard diagnoses rank discrepancies only on a strictly positive domain.
  # Zero scales are left to the existing domain validation, not ranked here.
  if (any(squared == 0)) return("unsupported")
  left <- numerator^2 * squared[[1L]]
  right <- numerator[[1L]]^2 * squared
  signs <- sign(numerator)
  identity_sign <- signs[[1L]]
  greater <- signs > identity_sign |
    (signs == identity_sign & if (identity_sign >= 0) left >= right else left <= right)
  less <- signs < identity_sign |
    (signs == identity_sign & if (identity_sign >= 0) left <= right else left >= right)
  expected <- list(greater = greater, less = less, two_sided = left >= right)
  for (alternative in names(expected)) {
    for (g in seq_len(ncol(indices))[-1L]) {
      observed <- .direct_pair_active(comparison, g, 0, alternative)
      relaxed <- !is.null(comparison$comparison_tolerance) && comparison$comparison_tolerance > 0
      mismatch <- if (relaxed) expected[[alternative]][[g]] && !observed else
        !identical(observed, expected[[alternative]][[g]])
      if (mismatch) {
        .abort("An exact bounded-integer keep_x1 audit detected an unresolved ",
               "comparison at beta0 = 0. The direct studentized curve is not ",
               "numerically certified for this input; use independent exact ",
               "or higher-precision validation.", call. = FALSE)
      }
    }
  }
  if (!is.null(comparison$comparison_tolerance) && comparison$comparison_tolerance > 0)
    "strict_inclusions_preserved_at_zero_only" else "agreed_at_zero_only"
}
