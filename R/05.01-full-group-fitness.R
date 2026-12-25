# Full-group first moments for generated permutation actions. The group mean
# averages within row orbits, independently of its inference sample or basis.

.make_full_group_average <- function(permutation_group, stratum_structures, n_obs,
                                      stratum_coupling = "synchronized") {
  if (!(permutation_group %in% c("non_overlapping", "cyclic"))) {
    .abort("Full-group ordering requires a generated permutation group. ",
           "Use explicit column averaging for supplied indices.", call. = FALSE)
  }
  .check_scalar_integer(n_obs, "n_obs", lower = 1L)
  n_obs <- as.integer(n_obs)
  orbit_id <- integer(n_obs)
  next_id <- 0L
  covered <- integer(0L)
  components <- list()
  for (stratum in stratum_structures) {
    rows <- as.integer(stratum$row_index)
    if (!length(rows) || anyNA(rows) || any(rows < 1L | rows > n_obs) ||
        anyDuplicated(rows) || any(rows %in% covered)) {
      .abort("Full-group ordering strata must partition the active rows.", call. = FALSE)
    }
    covered <- c(covered, rows)
    if (stratum$n_rand == 0L) next
    width <- stratum$block_size
    count <- stratum$n_blocks
    .check_scalar_integer(width, "full-group orbit width", lower = 1L)
    .check_scalar_integer(count, "full-group orbit count", lower = 1L)
    moving <- as.integer(width * count)
    if (moving > length(rows) || moving != stratum$n_rand) {
      .abort("Full-group ordering metadata has inconsistent randomized rows.", call. = FALSE)
    }
    orbit_id[rows[seq_len(moving)]] <- next_id + rep(seq_len(width), times = count)
    components[[length(components) + 1L]] <- matrix(rows[seq_len(moving)], nrow = width)
    next_id <- next_id + as.integer(width)
  }
  if (!identical(sort(covered), seq_len(n_obs))) {
    .abort("Full-group ordering strata must partition the active rows.", call. = FALSE)
  }
  fixed <- which(orbit_id == 0L)
  orbit_id[fixed] <- next_id + seq_along(fixed)
  orbit_size <- tabulate(orbit_id)
  fixed <- which(orbit_size[orbit_id] == 1L)
  if (stratum_coupling == "synchronized" && length(components) > 1L) {
    if (length(unique(vapply(components, ncol, integer(1L)))) != 1L) {
      .abort("Synchronized full-group components must have aligned actions.", call. = FALSE)
    }
    # Shared labels must be combined before taking quadratic moments.
    components <- list(do.call(rbind, components))
  }
  list(orbit_id = orbit_id, orbit_size = orbit_size, n_obs = n_obs,
       fixed_rows = fixed, permutation_group = permutation_group,
       components = components, stratum_coupling = stratum_coupling)
}

# R_G x = |G|^-1 sum_g P_g x. Singleton orbits retain their exact input value.
.apply_full_group_average <- function(values, group_average) {
  values <- as.matrix(values)
  if (nrow(values) != group_average$n_obs) {
    .abort("Full-group averages require the active observation rows.", call. = FALSE)
  }
  totals <- rowsum(values, group_average$orbit_id, reorder = TRUE)
  means <- totals / group_average$orbit_size
  # Usually rowsum is the fast path. A finite orbit mean can nevertheless have
  # an overflowing unscaled sum. Recompute only those entries at unit scale;
  # dividing every input up front would instead underflow tiny finite means.
  unresolved <- which(!is.finite(means), arr.ind = TRUE)
  if (nrow(unresolved)) {
    for (j in seq_len(nrow(unresolved))) {
      orbit <- unresolved[j, 1L]
      column <- unresolved[j, 2L]
      entries <- values[group_average$orbit_id == orbit, column]
      scale <- max(abs(entries))
      means[orbit, column] <- scale * mean(entries / scale)
    }
  }
  result <- means[group_average$orbit_id, , drop = FALSE]
  dimnames(result) <- dimnames(values)
  result
}

# Fit the nuisance design on all rows before restricting the score to the
# fixed positions. A permutation contrast on these positions would be zero.
.compute_ordering_fixed_fitness <- function(inputs, fixed_rows, objective) {
  adjusted <- .compute_ordering_adjusted_z(
    inputs$z_full, inputs$x2_full, inputs$permutation_basis_indices_full,
    inputs$nonpermuted_cols
  )
  score <- crossprod(adjusted[fixed_rows, , drop = FALSE],
                     inputs$x1_full[fixed_rows, , drop = FALSE])
  value <- if (objective == "quadratic") sum(score^2) else as.numeric(score)
  if (length(value) != 1L) {
    .abort("The full-group slope-gap objective requires scalar score inputs.", call. = FALSE)
  }
  if (!is.finite(value)) {
    .abort("The fixed ordering score overflowed. Rescale the design.", call. = FALSE)
  }
  value
}

# Average raw scalar slope gap, including identity with gap zero. Both the
# nuisance adjustment and the gap use only positions moved by the group.
.compute_full_group_slope_fitness <- function(x1, x2, z,
                                               permutation_basis_indices,
                                               nonpermuted_cols,
                                               group_average) {
  if (ncol(x1) != 1L || ncol(z) != 1L) {
    .abort("The full-group slope-gap objective requires scalar score inputs.", call. = FALSE)
  }
  active <- which(group_average$orbit_size[group_average$orbit_id] > 1L)
  if (!length(active)) return(0)
  adjusted_z <- .compute_ordering_adjusted_z(
    z, x2, permutation_basis_indices, nonpermuted_cols, active
  )
  gap <- (x1 - .apply_full_group_average(x1, group_average))[active, , drop = FALSE]
  value <- as.numeric(crossprod(adjusted_z, gap))
  if (!is.finite(value)) {
    .abort("The full-group slope-gap objective overflowed. Rescale the design.", call. = FALSE)
  }
  value
}

# Scalar-target IV uses the squared Euclidean instrument-score norm even with
# one instrument. The all-group mean requires second moments, not the square
# of the mean score. Independent component variances add; shared labels were
# combined when constructing group_average$components.
.compute_full_group_quadratic_fitness <- function(x1, x2, z,
                                                   permutation_basis_indices,
                                                   nonpermuted_cols,
                                                   group_average) {
  if (ncol(x1) != 1L) {
    .abort("Full-group IV ordering requires a single variable of interest.", call. = FALSE)
  }
  active <- which(group_average$orbit_size[group_average$orbit_id] > 1L)
  if (!length(active)) return(0)
  adjusted <- .compute_ordering_adjusted_z(
    z, x2, permutation_basis_indices, nonpermuted_cols, active
  )
  full_adjusted <- matrix(0, nrow(x1), ncol(z))
  full_adjusted[active, ] <- adjusted
  identity <- as.numeric(crossprod(adjusted, x1[active, , drop = FALSE]))
  mean_score <- numeric(ncol(z))
  variance <- 0
  for (component in group_average$components) {
    moments <- if (group_average$permutation_group == "non_overlapping") {
      .full_group_symmetric_score_moments(x1, full_adjusted, component)
    } else {
      .full_group_cyclic_score_moments(x1, full_adjusted, component)
    }
    mean_score <- mean_score + moments$mean
    variance <- variance + moments$variance
  }
  # Factored difference preserves close squared-norm gaps better than
  # subtracting two already summed squared norms. No clipping/normalization.
  value <- sum((identity - mean_score) * (identity + mean_score)) - variance
  if (!is.finite(value)) {
    .abort("The full-group quadratic objective overflowed. Rescale the design.", call. = FALSE)
  }
  value
}

# Uniform assignment moments: Var(sum_a H[a, sigma(a)]) equals the squared
# Frobenius norm of double-centered H divided by K-1.
.full_group_symmetric_score_moments <- function(x1, adjusted_z, component) {
  k <- ncol(component)
  x_blocks <- matrix(x1[component, 1L], nrow(component), k)
  mean_score <- numeric(ncol(adjusted_z))
  variance <- 0
  for (j in seq_len(ncol(adjusted_z))) {
    z_blocks <- matrix(adjusted_z[component, j], nrow(component), k)
    assignment <- crossprod(z_blocks, x_blocks)
    mean_score[j] <- sum(assignment) / k
    if (k > 1L) {
      centered <- sweep(assignment, 1L, rowMeans(assignment))
      centered <- sweep(centered, 2L, colMeans(centered))
      variance <- variance + sum(centered^2) / (k - 1L)
    }
  }
  list(mean = mean_score, variance = variance)
}

# The local cyclic group has K shifts. Enumerate its score vectors, not a
# Cartesian product of strata; synchronized rows share each shift here.
.full_group_cyclic_score_moments <- function(x1, adjusted_z, component) {
  k <- ncol(component)
  rows <- as.vector(component)
  scores <- vapply(0L:(k - 1L), function(shift) {
    labels <- (seq_len(k) - shift - 1L) %% k + 1L
    as.numeric(crossprod(adjusted_z[rows, , drop = FALSE],
                         x1[as.vector(component[, labels, drop = FALSE]), , drop = FALSE]))
  }, numeric(ncol(adjusted_z)))
  scores <- matrix(scores, ncol(adjusted_z), k)
  mean_score <- rowMeans(scores)
  list(mean = mean_score, variance = sum((scores - mean_score)^2) / k)
}
