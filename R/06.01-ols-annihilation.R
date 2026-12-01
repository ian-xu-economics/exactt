# OLS annihilation: compute QX1 using the engine's GX2 design and QR.

# Prepare the numerator projection and the provenance for algebraic shortcuts.
.resolve_direct_annihilation <- function(inputs, control, rows, nuisance,
                                         design, projector, studentized_rule = NULL) {
  x <- inputs$X1[rows, , drop = FALSE]
  supplied <- !is.null(control$x1_annihilated)
  generated_group <- inputs$permutation_group %in% c("non_overlapping", "cyclic")
  zero_intercepts <- NULL
  if (!supplied) {
    # Append X1 last and use the original GX2 tolerance for both ranks.
    if (.augmented_design_rank(design, x) == projector$rank) {
      if (!is.null(studentized_rule)) {
        .abort("Studentized OLS is undefined (0/0) for `", inputs$parameter,
               "`. Adding X1 to the nuisance orbit GX2 does not increase its numerical QR rank, ",
               "so the score and its standard error are both zero.", call. = FALSE)
      }
      x[] <- 0
      return(list(
        x1_annihilated = x, z_annihilated = NULL, nuisance_dimension = projector$rank,
        comparison_context = list(x1_in_nuisance_span = TRUE, numerator_invariant = generated_group,
                                  projection_invariant = generated_group, nuisance_rank = projector$rank,
                                  nuisance_columns = projector$n_columns)
      ))
    }
    y <- inputs$y[rows, , drop = FALSE]
    if (.augmented_design_rank(design, y) == projector$rank) {
      if (!is.null(studentized_rule)) {
        .abort("Studentized OLS is undefined (0/0) at beta0 = 0 for `", inputs$parameter,
               "`. Adding Y to the nuisance orbit GX2 does not increase its numerical QR rank, ",
               "so the identity score is zero and its studentizing denominator is zero.",
               call. = FALSE)
      }
      indices <- inputs$permutation_indices
      zero_intercepts <- rep(TRUE, ncol(indices))
      if (!generated_group) {
        # A supplied basis may contain Y without containing every gY.
        for (g in seq_len(ncol(indices))[-1L]) {
          zero_intercepts[g] <- .augmented_design_rank(design, y[indices[, g]]) == projector$rank
        }
      }
    }
  }
  blocks <- if (!supplied) .permutable_block_indices(inputs)
  pivotal <- identical(studentized_rule, "pivotal")
  if (pivotal) {
    permuted_cols <- setdiff(seq_len(ncol(nuisance)), inputs$nonpermuted_cols)
    certificate <- .comparison_block_certificates(inputs, nuisance[, permuted_cols, drop = FALSE],
                                                  blocks)
    if (certificate$all) {
      return(.direct_pivotal_block_residuals(x, inputs$y[rows, , drop = FALSE],
                                            nuisance, certificate$blocks))
    }
  }
  intercept_only <- .is_intercept_only_matrix(nuisance)
  v <- if (supplied) {
    .prepare_precomputed_x1_annihilated(control$x1_annihilated, inputs$X1,
                                       nrow(x))
  } else if (intercept_only) {
    # Residualizing against the intercept subtracts the column mean.
    sweep(x, 2L, colMeans(x), check.margin = FALSE)
  } else {
    .comparison_residuals(projector, x)
  }
  fixed <- .fixed_block_actions(x, blocks, inputs$permutation_indices)
  if (pivotal) {
    dimnames(v) <- dimnames(x)
    return(list(
      x1_annihilated = v, z_annihilated = NULL, nuisance_dimension = projector$rank,
      comparison_context = list(nuisance_rank = projector$rank, nuisance_columns = projector$n_columns,
                                fixed_x1_actions = fixed, block_certificate = length(fixed) > 0L && all(fixed))
    ))
  }

  numerator_invariant <- generated_group && !supplied
  certificates <- if (numerator_invariant) {
    .comparison_block_certificates(inputs, nuisance, blocks)
  } else {
    list(blocks = list(), all = FALSE)
  }
  if (length(certificates$blocks) > 0L) {
    v <- .apply_comparison_block_certificates(v, x, certificates$blocks)
  }
  signatures <- if (numerator_invariant && !certificates$all) {
    .comparison_nuisance_signatures(x, nuisance)
  } else list()

  list(
    x1_annihilated = v,
    z_annihilated = NULL,
    nuisance_dimension = projector$rank,
    comparison_context = list(
      zero_intercepts = zero_intercepts,
      numerator_invariant = numerator_invariant,
      fixed_x1_actions = fixed,
      integer_centering_eligible = numerator_invariant && intercept_only,
      group_invariant = generated_group,
      nuisance_projector = projector,
      nuisance_rank = projector$rank,
      nuisance_columns = projector$n_columns,
      projection_invariant = generated_group,
      nuisance_signatures = signatures,
      nuisance_has_constant = .comparison_nuisance_has_constant(nuisance),
      block_certificate = certificates$all
    )
  )
}

# A nonzero constant design column ensures that residualization removes constants.
.comparison_nuisance_has_constant <- function(nuisance) {
  any(vapply(seq_len(ncol(nuisance)), function(j) {
    nuisance[1L, j] != 0 && all(nuisance[, j] == nuisance[1L, j])
  }, logical(1L)))
}

# Apply proven block symmetries, checking that projection error is small.
.apply_comparison_block_certificates <- function(v, x, blocks) {
  original <- v
  for (index in blocks) {
    means <- rowMeans(matrix(v[index], nrow(index)))
    v[index] <- rep(means, ncol(index))
  }
  error_bound <- 64 * nrow(x) * .Machine$double.eps *
    max(.comparison_norm(x), .comparison_norm(original))
  if (.comparison_norm(v - original) > error_bound) {
    .abort(
      "The nuisance projection conflicts with an exact block-contrast ",
      "certificate. Rescale the design or check its numerical rank.",
      call. = FALSE
    )
  }
  v
}

# Validate and trim a precomputed residualized primary regressor.
.prepare_precomputed_x1_annihilated <- function(x1_annihilated, X1, n_obs) {
  x1_annihilated <- .as_numeric_matrix(
    x1_annihilated,
    "x1_annihilated"
  )

  if (nrow(x1_annihilated) == nrow(X1)) {
    x1_annihilated <- x1_annihilated[seq_len(n_obs), , drop = FALSE]
  }

  .validate_x1_annihilated(
    x1_annihilated = x1_annihilated,
    X1 = X1[seq_len(n_obs), , drop = FALSE]
  )
}
