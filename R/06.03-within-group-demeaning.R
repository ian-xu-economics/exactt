# A saturated exact row partition identifies an orthogonal projection without QR.
# This certifies the nuisance subspace, not the rounding of class means or scores.

.comparison_row_class_partition <- function(design) {
  n <- nrow(design)
  if (n == 0L) return(list(classes = integer(0L), representatives = integer(0L)))
  if (ncol(design) == 0L) {
    return(list(classes = rep(1L, n), representatives = 1L))
  }
  # Numeric lexicographic ordering and direct equality retain one-ULP differences;
  # formatted strings or rounded hashes must never define these classes.
  order <- do.call(base::order, c(unname(as.data.frame(design)), list(method = "radix")))
  changed <- c(TRUE, rowSums(
    design[order[-1L], , drop = FALSE] != design[order[-n], , drop = FALSE]
  ) > 0L)
  classes <- integer(n)
  classes[order] <- cumsum(changed)
  list(classes = classes, representatives = order[changed])
}

.comparison_row_class_certificate <- function(design) {
  unavailable <- function(reason) list(certified = FALSE, reason = reason)
  n <- nrow(design)
  columns <- ncol(design)
  # These are resource limits only. Failure or ineligibility keeps the QR path.
  if (n < 2L || columns == 0L || as.double(n) * columns > 262144) {
    return(unavailable("resource_or_shape"))
  }
  partition <- .comparison_row_class_partition(design)
  count <- length(partition$representatives)
  if (count == n || count > columns || count > 64L ||
      as.double(count) * count * columns > 1e6) {
    return(unavailable("resource_or_shape"))
  }
  compressed <- design[partition$representatives, , drop = FALSE]
  for (prime in c(65521, 65537)) {
    residues <- matrix(.comparison_double_residues(compressed, prime),
                       count, columns)
    if (.comparison_modular_rank(residues, prime) == count) {
      # design = H * compressed, where H is the exact class-indicator matrix.
      # Rank modulo an odd prime lower-bounds rational rank; count is also an
      # exact upper bound. Thus col(design) = col(H), without a numerical rank test.
      return(list(certified = TRUE, classes = partition$classes,
                  n_classes = count, prime = prime))
    }
  }
  unavailable("modular_rank_inconclusive")
}


# Center exact stored inputs through a compensated anchor difference. The low
# component retains information lost by ordinary subtraction; final means and
# residuals are still floating point. Direct centering handles overflowing shifts.
.comparison_center_row_class <- function(values) {
  anchor <- min(values)
  high <- values - anchor
  anchor_virtual <- values - high
  values_virtual <- high + anchor_virtual
  anchor_roundoff <- anchor_virtual - anchor
  values_roundoff <- values - values_virtual
  low <- values_roundoff + anchor_roundoff
  if (any(!is.finite(c(high, anchor_virtual, values_virtual,
                       anchor_roundoff, values_roundoff, low)))) {
    return(values - mean(sort(values)))
  }
  # A canonical anchor and reduction order preserve repeated translated
  # profiles even when group actions reorder observations within a class.
  order <- order(high, low, method = "radix")
  (high - mean(high[order])) + (low - mean(low[order]))
}

# Apply only to automatically computed generated-group OLS annihilators.
# The certificate uses every original orbit column, before QR column selection.
.resolve_row_class_annihilation <- function(annihilation, inputs, control) {
  unavailable <- function(reason) {
    annihilation$row_class_projection <- list(applied = FALSE, reason = reason)
    annihilation
  }
  if (!is.null(inputs$z) || !is.null(control$x1_annihilated) ||
      !inputs$permutation_group %in% c("non_overlapping", "cyclic")) {
    return(annihilation)
  }
  rows <- seq_len(inputs$n_obs)
  nuisance <- inputs$X2[rows, , drop = FALSE]
  if (ncol(nuisance) == 0L || .is_intercept_only_matrix(nuisance)) {
    return(unavailable("existing_simple_projection"))
  }
  columns <- as.double(ncol(nuisance) - length(inputs$nonpermuted_cols)) *
    ncol(inputs$basis_indices) + length(inputs$nonpermuted_cols)
  if (as.double(length(rows)) * columns > 262144) {
    return(unavailable("resource_or_shape"))
  }
  # Orbit row classes refine the original design's row classes. A cheap
  # impossibility check avoids materializing the orbit for typical continuous Z.
  original_count <- length(.comparison_row_class_partition(nuisance)$representatives)
  if (original_count == length(rows) || original_count > columns ||
      original_count > 64L || as.double(original_count)^2 * columns > 1e6) {
    return(unavailable("resource_or_shape"))
  }
  design <- .generate_permuted_matrix(
    nuisance, inputs$basis_indices[rows, , drop = FALSE],
    nonpermuted_cols = inputs$nonpermuted_cols, drop_dependent = FALSE
  )
  certificate <- .comparison_row_class_certificate(design)
  if (!certificate$certified) return(unavailable(certificate$reason))

  x <- inputs$X1[rows, , drop = FALSE]
  centered <- x
  for (index in split(seq_len(nrow(x)), certificate$classes)) {
    for (j in seq_len(ncol(x))) {
      centered[index, j] <- .comparison_center_row_class(x[index, j])
    }
  }
  if (any(!is.finite(centered))) {
    .abort("Class-centered nuisance residuals overflowed. Rescale the inputs.",
           call. = FALSE)
  }
  original <- annihilation$x1_annihilated
  if (any(!is.finite(original))) {
    .abort("The numerical nuisance projection is nonfinite despite an exact ",
           "row-class subspace certificate. Rescale the design.",
           call. = FALSE)
  }
  # Scaling first avoids overflow in norm computations. This is a conflict
  # diagnostic, not a tolerance used to decide which rows or scores are equal.
  scale <- max(abs(c(x, original, centered)))
  conflict <- annihilation$nuisance_dimension != certificate$n_classes
  if (scale > 0) {
    bound <- 64 * nrow(x) * .Machine$double.eps *
      max(.comparison_norm(x / scale), .comparison_norm(original / scale))
    conflict <- conflict ||
      .comparison_norm(centered / scale - original / scale) > bound
  }
  if (conflict) {
    .abort("The nuisance projection conflicts with an exact row-class ",
           "subspace certificate. Rescale the design or check its numerical rank.",
           call. = FALSE)
  }
  annihilation$x1_annihilated <- centered
  annihilation$comparison_context$row_class_projection_applied <- TRUE
  annihilation$row_class_projection <- list(
    applied = TRUE, n_classes = certificate$n_classes,
    prime = certificate$prime, subspace_certificate = "exact_stored_binary64",
    residual_arithmetic = "floating_class_centering"
  )
  annihilation
}
