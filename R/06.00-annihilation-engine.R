# Remove the nuisance span GX2 from the tested regressor X1 or instruments Z.

# Resolve the residualized primary regressor or instruments.
.resolve_single_parameter_annihilation <- function(inputs, control, studentize = FALSE) {
  rows <- seq_len(inputs$n_obs)
  nuisance <- inputs$X2[rows, , drop = FALSE]
  is_iv <- !is.null(inputs$z)
  if (is_iv) {
    attr(nuisance, "assign") <- attr(inputs$X2, "assign")
  }
  design <- .assemble_permuted_columns(
    nuisance, inputs$basis_indices[rows, , drop = FALSE], inputs$nonpermuted_cols
  )
  projector <- .comparison_design_projector(design)

  if (!is_iv) {
    studentized_rule <- if (studentize) control$denominator
    annihilation <- .resolve_direct_annihilation(
      inputs, control, rows, nuisance, design, projector, studentized_rule
    )
    if (!identical(studentized_rule, "pivotal") &&
        !isTRUE(annihilation$comparison_context$x1_in_nuisance_span)) {
      annihilation <- .resolve_row_class_annihilation(annihilation, inputs, control)
    }
    annihilation$comparison_context$generated_group <- inputs$permutation_group %in% c("non_overlapping", "cyclic")
    annihilation$comparison_context$automatic_nuisance_projection <-
      is.null(control$x1_annihilated)
    annihilation$comparison_context$numerical_nuisance_rank <-
      annihilation$nuisance_dimension
    return(annihilation)
  }

  .resolve_iv_annihilation(inputs, studentize, rows, nuisance, design, projector)
}

# Keep the final design QR so later responses use the same nuisance space.
.comparison_design_projector <- function(design) {
  decomposition <- .design_qr(design)
  list(qr = decomposition, rank = decomposition$rank,
       n_columns = ncol(design), n_obs = nrow(design))
}

# Apply the stored QR to each column, preserving empty- and full-space projections.
.comparison_residuals <- function(projector, values) {
  values <- as.matrix(values)
  if (nrow(values) != projector$n_obs) {
    .abort("Comparison residuals and projection must use the same rows.",
           call. = FALSE)
  }
  if (projector$rank == 0L) {
    return(values)
  }
  if (projector$rank == projector$n_obs) {
    return(values * 0)
  }
  matrix(qr.resid(projector$qr, values), nrow = nrow(values))
}

# Check whether the annihilate_x1 denominator can permute its fitted residuals.
.comparison_projection_is_invariant <- function(projector, basis) {
  # Test the space retained by the QR, including designs with redundant columns.
  if (projector$rank == 0L || projector$rank == projector$n_obs) return(TRUE)
  if (ncol(basis) == 1L) return(TRUE)
  vectors <- qr.Q(projector$qr)[, seq_len(projector$rank), drop = FALSE]
  residual_rows <- seq.int(projector$rank + 1L, projector$n_obs)
  bound <- 64 * projector$n_obs * .Machine$double.eps * sqrt(projector$rank)
  actions <- seq_len(ncol(basis))[-1L]
  # Bound each temporary to about 1 MiB, or one action for large designs.
  chunk_size <- max(1L, 131072L %/% (projector$n_obs * projector$rank))
  for (start in seq.int(1L, length(actions), by = chunk_size)) {
    group <- actions[seq.int(start, min(length(actions), start + chunk_size - 1L))]
    # Orthogonal coordinates preserve the residual norm. Avoid transforming
    # back to observation space solely to measure that norm. Columns cycle
    # through actions within each vector of the retained orthonormal basis.
    permuted <- matrix(vectors[as.vector(basis[, group, drop = FALSE]), , drop = FALSE],
                       nrow = projector$n_obs)
    coordinates <- qr.qty(projector$qr, permuted)
    residual <- coordinates[residual_rows, , drop = FALSE]
    # Unit-length input columns bound these squares, so scaling is unnecessary.
    norms_squared <- rowSums(matrix(colSums(residual^2), nrow = length(group)))
    if (any(norms_squared > bound^2)) return(FALSE)
  }
  TRUE
}

# Stable Euclidean norm for projection checks and denominator construction.
.comparison_norm <- function(x) {
  scale <- max(abs(x), 0)
  if (scale == 0) return(0)
  scale * sqrt(sum((x / scale)^2))
}
