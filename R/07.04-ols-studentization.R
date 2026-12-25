# Compute the chosen OLS scale; pivotal actions reuse one outcome residual.
.compute_ols_studentization <- function(y, x, nuisance, v, basis, permutation_indices,
                                        context, studentize, denominator, pivotal,
                                        moments, max_batch_cells) {
  if (pivotal) {
    scales <- if (!is.null(context$block_outcome_residuals)) {
      .direct_pivotal_columns(v, context$block_outcome_residuals, permutation_indices,
                              max_batch_cells, moments$active)
    } else {
      .direct_pivotal_variances(y, x, nuisance, v, basis, permutation_indices,
                               max_batch_cells, moments$active)
    }
    if (!is.null(moments$positions)) scales <- lapply(scales, `[`, moments$positions)
    # The generated denominator orbit commutes with every action and includes
    # the intercept. If Py=y or Py=c-y, the squared pivotal residual is fixed.
    same <- logical(ncol(permutation_indices))
    if (isTRUE(context$generated_group) && length(moments$active) > 1L) {
      complement <- .comparison_constant_complement(y)
      columns <- moments$active[-1L]
      width <- .direct_batch_size(length(y))
      for (start in seq.int(1L, length(columns), by = width)) {
        batch <- columns[seq.int(start, min(start + width - 1L, length(columns)))]
        same[batch] <- .comparison_matching_columns(y, y, permutation_indices, batch)
        other <- batch[!same[batch]]
        if (!is.null(complement) && length(other)) {
          same[other] <- .comparison_matching_columns(y, complement, permutation_indices, other)
        }
      }
      scales$variance[same] <- scales$variance[1L]
      scales$gap[same] <- 0
      scales$sigma[same] <- scales$sigma[1L]
    }
    # Equal variance follows either from a certified weight symmetry (the
    # action was omitted from active) or from the outcome symmetry above.
    if (isTRUE(context$generated_group) && ncol(basis) == 2L &&
        ncol(permutation_indices) == 2L && all(permutation_indices == basis)) {
      p <- basis[, 2L]
      scales$paired_common <- all(p[p] == seq_along(y)) &&
        (!2L %in% moments$active || same[2L])
    }
    return(list(scales = scales))
  }

  prepared <- .prepare_direct_denominator(
    y, x, nuisance, v, basis, studentize, denominator, context
  )
  scales <- .direct_denominator_columns(
    prepared, y, x, v, permutation_indices, moments$same, moments$opposite,
    max_batch_cells, context$fixed_x1_actions
  )
  list(prepared = prepared, scales = scales)
}


# The beta-dependent rules can require projecting permuted differences later.
.prepare_direct_denominator <- function(y, x, nuisance, v, basis,
                                        studentize, rule, context) {
  if (!studentize) return(list(type = "constant", invariant = TRUE))

  intercept <- which(colnames(nuisance) == "(Intercept)")
  if (rule == "keep_x1" && length(intercept) > 0L && !is.null(context$nuisance_projector)) {
    projector <- context$nuisance_projector
  } else {
    # Both denominator rules include an intercept, even for no-intercept formulas.
    controls <- nuisance[, setdiff(seq_len(ncol(nuisance)), intercept), drop = FALSE]
    orbit <- .assemble_permuted_columns(controls, basis, integer(0L))
    design <- cbind("(Intercept)" = 1, if (rule == "annihilate_x1") x, orbit)
    projector <- .comparison_design_projector(design)
  }
  residuals <- .comparison_residuals(projector, cbind(y, x))
  a <- residuals[, 1L]
  c <- residuals[, 2L]
  # The generated nuisance orbit (including the intercept) is invariant under g.
  # Supplied bases use the projected permutation differences.
  invariant <- isTRUE(context$group_invariant)
  if (rule == "annihilate_x1") {
    bound <- 64 * length(x) * .Machine$double.eps * .comparison_norm(x)
    if (.comparison_norm(c) > bound) {
      .abort("The studentizing projection does not annihilate X1 accurately. ",
             "Rescale the design or check its numerical rank.", call. = FALSE)
    }
    c[] <- 0
    invariant <- invariant && isTRUE(context$block_certificate) &&
      .comparison_projection_is_invariant(projector, basis)
  }

  full_rank <- projector$rank == projector$n_columns
  identity <- .direct_weighted_quadratic(
    .direct_checked_product(v, a), .direct_checked_product(v, c)
  )
  if (all(identity$factor == 0)) {
    .abort("The identity studentizing denominator is zero. ",
           "The studentized statistic is undefined.", call. = FALSE)
  }

  list(
    type = "polynomial",
    rule = rule,
    invariant = invariant,
    symmetry_invariant = invariant ||
      (rule == "annihilate_x1" && full_rank &&
         isTRUE(context$numerator_invariant)),
    projector = projector,
    a = a,
    c = c,
    a_squared = .direct_checked_product(a, a),
    ac = .direct_checked_product(a, c),
    c_squared = .direct_checked_product(c, c),
    identity = identity
  )
}

# Preserve a nonnegative evaluation form D(beta) = (f1 + beta*f2)^2 +
# (beta*f3)^2 as well as the polynomial used to locate intersections.
.direct_weighted_quadratic <- function(a, c) {
  squares_a <- .direct_checked_product(a, a)
  products_ac <- .direct_checked_product(a, c)
  squares_c <- .direct_checked_product(c, c)
  variance <- sum(squares_a)
  norm_a <- .comparison_norm(a)
  if (norm_a == 0) {
    factor <- c(0, -.comparison_norm(c), 0)
  } else {
    direction <- a / norm_a
    along <- sum(direction * c)
    perpendicular <- c - direction * along
    perpendicular_norm <- .comparison_norm(perpendicular)
    # A mathematically collinear pair can acquire a tiny perpendicular
    # component through normalization/QR roundoff. That would falsely make a
    # denominator positive everywhere. Reject unresolved singularity rather
    # than treating an approximate zero as an exact zero (or as positive).
    bound <- 64 * length(c) * .Machine$double.eps * .comparison_norm(c)
    if (along != 0 && perpendicular_norm > 0 && perpendicular_norm <= bound) {
      .abort("A studentizing denominator is numerically indistinguishable ",
             "from zero at a null value. Its positive domain cannot be ",
             "resolved in double precision; check the design or use ",
             "higher-precision validation.", call. = FALSE)
    }
    factor <- c(norm_a, -along, perpendicular_norm)
  }
  list(
    coefficients = c(variance, -2 * sum(products_ac), sum(squares_c)),
    factor = factor
  )
}

# Build denominator coefficients in action order. Only keep_x1 groups several
# permutations in a batch. The first action always has the identity denominator.
.direct_denominator_columns <- function(prepared, y, x, v, permutation_indices,
                                        same, opposite, max_batch_cells, fixed_x1_actions = NULL) {
  n <- length(v)
  n_perms <- ncol(permutation_indices)
  delta_squared <- matrix(0, 3L, n_perms)
  if (prepared$type == "constant") {
    squared <- delta_squared
    squared[1L, ] <- 1
    return(list(squared = squared, factors = squared, delta_squared = delta_squared))
  }

  squared <- matrix(prepared$identity$coefficients, 3L, n_perms)
  factors <- matrix(prepared$identity$factor, 3L, n_perms)
  active <- seq_len(n_perms)[-1L]
  # Fixing X1 preserves its weights and the denominator projection for this
  # action, even when other actions move the X1 column in annihilate_x1.
  if (!is.null(fixed_x1_actions)) active <- active[!fixed_x1_actions[active]]
  if (prepared$symmetry_invariant) active <- active[!(same | opposite)[active]]
  # The native keep_x1 terms matrix has three columns per permutation.
  width <- if (prepared$rule == "keep_x1") {
    max(1L, min(max_batch_cells %/% n, .Machine$integer.max %/% 3L))
  } else 1L
  if (length(active)) for (start in seq.int(1L, length(active), by = width)) {
    columns <- active[seq.int(start, min(start + as.double(width) - 1, length(active)))]
    indices <- permutation_indices[, columns, drop = FALSE]
    batch <- .direct_denominator_batch(prepared, y, x, v, indices, max_batch_cells)
    delta_squared[, columns] <- batch$delta
    # The stored denominator scales use the existing per-column norm calculation.
    for (j in seq_along(columns)) {
      value <- .direct_weighted_quadratic(batch$weighted_y[, j], batch$weighted_x[, j])
      squared[, columns[j]] <- value$coefficients
      factors[, columns[j]] <- value$factor
    }
  }
  list(squared = squared, factors = factors, delta_squared = delta_squared)
}

# Return weighted residuals and the three variance-gap coefficients per column.
.direct_denominator_batch <- function(prepared, y, x, v, indices, max_batch_cells) {
  n <- length(v)
  # Repeat a length-n operand down each column for the checked vector kernel.
  product <- function(left, right) {
    size <- max(length(left), length(right))
    if (length(left) < size) left <- rep_len(left, size)
    if (length(right) < size) right <- rep_len(right, size)
    matrix(.direct_checked_product(as.vector(left), as.vector(right)), nrow = n)
  }
  a <- prepared$a
  c <- prepared$c
  if (prepared$invariant) {
    if (prepared$rule == "keep_x1" && n <= max_batch_cells &&
        .use_native_kernel(length(indices), 512L)) {
      batch <- .keep_x1_batch_cpp(v, indices, a, c, prepared$a_squared, prepared$ac,
                                  prepared$c_squared, max_batch_cells)
      if (length(batch)) {
        delta <- matrix(colSums(batch$terms), 3L, ncol(indices))
        delta[2L, ] <- -2 * delta[2L, ]
        return(list(delta = delta, weighted_y = batch$weighted_y, weighted_x = batch$weighted_x))
      }
    }
    # Scatter to the forward destinations so each column holds inverse-permuted v.
    weights <- matrix(0, n, ncol(indices))
    offsets <- rep((seq_len(ncol(indices)) - 1) * n, each = n)
    weights[as.vector(indices) + offsets] <- v
    weight_gap <- product(weights - v, weights + v)
    delta <- rbind(
      colSums(product(weight_gap, prepared$a_squared)),
      -2 * colSums(product(weight_gap, prepared$ac)),
      colSums(product(weight_gap, prepared$c_squared))
    )
  } else {
    # Use the same stored QR for every permuted difference in this batch.
    weights <- v
    dy <- matrix(y[indices], n) - y
    dx <- matrix(x[indices], n) - x
    residual_gaps <- .comparison_residuals(prepared$projector, cbind(dy, dx))
    columns <- seq_len(ncol(indices))
    da <- residual_gaps[, columns, drop = FALSE]
    dc <- residual_gaps[, ncol(indices) + columns, drop = FALSE]
    weights_squared <- .direct_checked_product(v, v)
    delta <- rbind(
      colSums(product(weights_squared, product(da, 2 * a + da))),
      -2 * colSums(product(weights_squared, product(a, dc) + product(c, da) + product(da, dc))),
      colSums(product(weights_squared, product(dc, 2 * c + dc)))
    )
    a <- a + da
    c <- c + dc
  }
  list(delta = delta, weighted_y = product(weights, a), weighted_x = product(weights, c))
}

# Evaluate standard deviations from their nonnegative factor representation.
.direct_denominator_scale <- function(factor, beta) {
  first <- factor[1L] + beta * factor[2L]
  second <- beta * factor[3L]
  scale <- pmax(abs(first), abs(second))
  result <- numeric(length(scale))
  positive <- scale > 0 & is.finite(scale)
  result[positive] <- scale[positive] * sqrt(
    (first[positive] / scale[positive])^2 +
      (second[positive] / scale[positive])^2
  )
  result[!is.finite(scale)] <- Inf
  result
}

# Fail explicitly instead of changing the denominator of the permutation count.
.check_direct_denominator_scale <- function(sigma) {
  if (any(!is.finite(sigma) | sigma <= 0)) {
    .abort("A studentizing denominator is zero or non-finite. ",
           "The direct comparison is undefined; rescale or check the design.",
           call. = FALSE)
  }
  invisible(TRUE)
}


# With full block-contrast rank, both projections have one residual per block
# position. Regress the position means, weighting by their observation counts.
.direct_pivotal_block_residuals <- function(x, y, nuisance, blocks) {
  position <- seq_len(nrow(x))
  for (index in blocks) position[index] <- rep(index[, 1L], ncol(index))
  position <- match(position, unique(position))
  root_count <- sqrt(tabulate(position))
  weighted_means <- function(values) rowsum(values, position, reorder = FALSE) / root_count

  nuisance_means <- weighted_means(nuisance)
  x_means <- weighted_means(x)
  nuisance_qr <- .design_qr(nuisance_means)
  weights <- qr.resid(nuisance_qr, x_means) / root_count

  controls <- setdiff(seq_len(ncol(nuisance)), which(colnames(nuisance) == "(Intercept)"))
  outcome_design <- cbind(root_count, x_means, nuisance_means[, controls, drop = FALSE])
  residuals <- qr.resid(.design_qr(outcome_design), weighted_means(y)) / root_count

  contrast_rank <- nrow(x) - length(root_count)
  rank <- contrast_rank + nuisance_qr$rank
  list(x1_annihilated = weights[position, , drop = FALSE], z_annihilated = NULL,
       nuisance_dimension = rank, comparison_context = list(
         block_certificate = TRUE, block_outcome_residuals = as.numeric(residuals[position]),
         nuisance_rank = rank, nuisance_columns = contrast_rank + ncol(nuisance_means)
       ))
}


# Pivotal standard errors use the same fitted outcome residuals for every action.
.direct_pivotal_variances <- function(y, x, nuisance, weights, basis, permutation_indices,
                                      max_batch_cells,
                                      action_columns = seq_len(ncol(permutation_indices))) {
  # Include the intercept exactly once, also for no-intercept model formulas.
  intercept <- which(colnames(nuisance) == "(Intercept)")
  controls <- nuisance[, setdiff(seq_len(ncol(nuisance)), intercept), drop = FALSE]
  orbit <- .assemble_permuted_columns(cbind(x, controls), basis, integer(0L))
  design <- cbind("(Intercept)" = 1, orbit)
  residuals <- qr.resid(.design_qr(design), y)
  .direct_pivotal_columns(weights, as.numeric(residuals), permutation_indices, max_batch_cells,
                          action_columns)
}

# Column g holds inverse-permuted weights, so the residual vector stays fixed.
# A single column larger than the native limit uses the same formulas in R.
.direct_pivotal_columns <- function(weights, residuals, permutation_indices,
                                    max_batch_cells = exactt_control()$max_batch_cells,
                                    action_columns = seq_len(ncol(permutation_indices))) {
  n <- nrow(permutation_indices)
  actions <- length(action_columns)
  width <- max(1L, max_batch_cells %/% n)
  native <- n <= max_batch_cells && (.native_backend_state$mode != "auto" || actions >= 8L) &&
    .use_native_kernel(as.double(n) * actions, 512L)
  residuals_squared <- residuals^2
  variance <- gap <- numeric(actions)

  for (start in seq.int(1L, actions, by = width)) {
    columns <- seq.int(start, min(start + as.double(width) - 1, actions))
    indices <- permutation_indices[, action_columns[columns], drop = FALSE]
    if (native) {
      products <- .pivotal_batch_cpp(weights, residuals, residuals_squared, indices, max_batch_cells)
      variance[columns] <- colSums(products$squares)
      gap[columns] <- colSums(products$delta)
    } else {
      permuted <- matrix(0, n, length(columns))
      offsets <- rep((seq_along(columns) - 1) * n, each = n)
      permuted[as.vector(indices) + offsets] <- weights
      variance[columns] <- colSums((permuted * residuals)^2)
      gap[columns] <- colSums((permuted - weights) * (permuted + weights) * residuals_squared)
    }
  }
  sigma <- sqrt(variance)
  .check_direct_denominator_scale(sigma)
  list(variance = variance, gap = gap, sigma = sigma)
}
