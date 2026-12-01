# Exact nuisance-span certificates. A failed certificate is inconclusive;
# it never proves nonmembership or turns a small gap into zero.

# If g fixes x-z (or x+z), then (g-I)x = (g-I)z (or its negative).
# The nuisance orbit contains both z and gz. Cache equality classes once;
# all-distinct profiles and profiles identical to x cannot add a certificate.
.comparison_nuisance_signatures <- function(x, nuisance) {
  x <- as.numeric(x)
  signatures <- list()
  original <- match(x, x)
  for (j in seq_len(ncol(nuisance))) {
    z <- nuisance[, j]
    if (all(z == z[[1L]])) next
    for (sign in c(1, -1)) {
      signature <- .comparison_exact_difference_signature(x, sign * z)
      if (is.null(signature) || length(unique(signature)) == length(x) ||
          identical(signature, original)) next
      if (any(vapply(signatures, identical, logical(1L), signature))) next
      signatures[[length(signatures) + 1L]] <- signature
    }
  }
  signatures
}

# Error-free TwoDiff represents each subtraction as high + low. Comparing both
# components avoids false equality when rounding hides a small difference.
# Complex numbers are only pairs of doubles here; no complex arithmetic is used.
# Overflow makes this certificate inconclusive, never approximately true.
.comparison_exact_difference_signature <- function(x, z) {
  high <- x - z
  z_virtual <- x - high
  x_virtual <- high + z_virtual
  z_roundoff <- z_virtual - z
  x_roundoff <- x - x_virtual
  low <- x_roundoff + z_roundoff
  if (any(!is.finite(c(high, z_virtual, x_virtual, z_roundoff, x_roundoff, low)))) {
    return(NULL)
  }
  values <- complex(real = high, imaginary = low)
  match(values, values)
}

# If x + g*x is constant and the nuisance span contains constants, its
# invariant orthogonal complement has g*v = -v. TwoDiff tests the exact
# stored-input sum, including its rounding residual, not a tolerance on v.
.comparison_has_constant_sum <- function(x, p) {
  signature <- .comparison_exact_difference_signature(x, -x[p])
  !is.null(signature) && length(unique(signature)) == 1L
}

# An action with constant x + P*x must pair the smallest x with the largest,
# the second smallest with the second largest, and so on, including duplicates.
# Check those exact ordered sums once and cache the required value at each row.
.comparison_constant_complement <- function(x) {
  rows <- order(x)
  reversed <- rev(seq_along(rows))
  if (!.comparison_has_constant_sum(x[rows], reversed)) return(NULL)
  complement <- numeric(length(x))
  complement[rows] <- x[rows[reversed]]
  complement
}

# Return one exact match flag per requested column, in the supplied order.
# Pass column numbers so long profiles can be probed before full columns are copied.
.comparison_matching_columns <- function(values, target, indices,
                                         columns = seq_len(ncol(indices))) {
  n <- nrow(indices)
  candidates <- rep(TRUE, length(columns))
  if (n > 64L) {
    probe <- as.integer(seq.int(1L, n, length.out = 8L))
    sampled <- matrix(values[indices[probe, columns, drop = FALSE]], nrow = length(probe))
    candidates <- colSums(sampled != target[probe]) == 0L
  }
  if (any(candidates)) {
    permuted <- matrix(values[indices[, columns[candidates], drop = FALSE]], nrow = n)
    candidates[candidates] <- colSums(permuted != target) == 0L
  }
  candidates
}

# Compare each residual column's stable Euclidean norm to the projection
# audit bound. Scale columns separately, as in .comparison_norm().
.comparison_norm_exceeds_bound <- function(residuals, bound) {
  if (any(!is.finite(residuals))) return(TRUE)
  rows <- max.col(t(abs(residuals)), ties.method = "first")
  scales <- abs(residuals[cbind(rows, seq_len(ncol(residuals)))])
  scales[scales == 0] <- 1
  relative <- residuals / rep(scales, each = nrow(residuals))
  any(scales * sqrt(colSums(relative^2)) > bound)
}

# Certify same/opposite numerator weights for one batch of forward actions.
# Equality and the norms of P*v +/- v are invariant under applying P inverse.
.direct_batch_symmetries <- function(x, v, indices, permuted_v, context,
                                     columns, bound, complement) {
  same <- colSums(permuted_v != v) == 0L
  opposite <- colSums(permuted_v != -v) == 0L
  nuisance_symmetry <- logical(ncol(indices))
  if (isTRUE(context$numerator_invariant)) {
    if (!is.null(context$fixed_x1_actions)) {
      same <- same | context$fixed_x1_actions[columns]
    }
    check <- which(!opposite)
    opposite[check] <- .comparison_matching_columns(x, -x, indices, check)
    if (!is.null(complement)) {
      check <- which(!opposite)
      certified <- check[.comparison_matching_columns(x, complement, indices, check)]
      if (length(certified)) {
        if (.comparison_norm_exceeds_bound(permuted_v[, certified, drop = FALSE] + v, bound)) {
          .abort("The nuisance projection conflicts with an exact opposite-symmetry ",
                 "certificate. Rescale the design or check its numerical rank.",
                 call. = FALSE)
        }
        opposite[certified] <- TRUE
      }
    }
    for (signature in context$nuisance_signatures) {
      check <- which(columns != 1L & !nuisance_symmetry)
      if (!length(check)) break
      nuisance_symmetry[check] <- .comparison_matching_columns(
        signature, signature, indices, check
      )
    }
    if (any(nuisance_symmetry)) {
      residuals <- permuted_v[, nuisance_symmetry, drop = FALSE] - v
      if (.comparison_norm_exceeds_bound(residuals, bound)) {
        .abort("The nuisance projection conflicts with an exact nuisance-symmetry ",
               "certificate. Rescale the design or check its numerical rank.",
               call. = FALSE)
      }
      same[nuisance_symmetry] <- TRUE
    }
  }
  list(same = same, opposite = opposite, nuisance_symmetry = nuisance_symmetry)
}

# One column per movable block. Omit fixed rows and optionally group blocks
# with the same synchronized label across strata.
.permutable_block_indices <- function(inputs, combine_synchronized = TRUE) {
  if (!isTRUE(inputs$permutation_group %in% c("non_overlapping", "cyclic"))) return(list())

  blocks <- lapply(inputs$stratum_structures, function(stratum) {
    if (stratum$n_blocks <= 1L || stratum$block_size == 0L) return(NULL)
    matrix(
      stratum$row_index[seq_len(stratum$block_size * stratum$n_blocks)],
      ncol = stratum$n_blocks
    )
  })
  blocks <- Filter(Negate(is.null), blocks)
  if (combine_synchronized && length(blocks) > 0L &&
      identical(inputs$effective_stratum_coupling, "synchronized")) {
    blocks <- list(do.call(rbind, blocks))
  }
  blocks
}

# Label a block by the first block that matches at every position and in
# every column (one tested regressor for OLS, all excluded instruments for IV).
.block_profile_labels <- function(values, index) {
  labels <- seq_len(ncol(index))
  first <- values[index[1L, ], 1L]
  if (!anyDuplicated(first)) return(labels)
  for (candidates in split(labels, match(first, first))) {
    while (length(candidates) > 1L) {
      reference <- candidates[1L]
      others <- candidates[-1L]
      same <- rep(TRUE, length(others))
      other_rows <- as.vector(index[, others, drop = FALSE])
      for (j in seq_len(ncol(values))) {
        profiles <- matrix(values[other_rows, j], nrow(index))
        same <- same & colSums(profiles != values[index[, reference], j]) == 0L
        if (!any(same)) break
      }
      labels[others[same]] <- reference
      candidates <- others[!same]
    }
  }
  labels
}

# Whole-block actions move corresponding positions together. One row per
# block therefore identifies its destination in each actual permutation.
.fixed_block_actions <- function(values, blocks, indices) {
  if (!length(blocks)) return(NULL)
  values <- as.matrix(values)
  fixed <- rep(TRUE, ncol(indices))
  row_label <- integer(nrow(indices))
  for (index in blocks) {
    labels <- .block_profile_labels(values, index)
    if (all(labels == labels[1L])) next
    first_rows <- index[1L, ]
    row_label[first_rows] <- labels
    for (j in seq_along(first_rows)) {
      candidates <- which(fixed)
      if (length(candidates) == 1L) return(fixed) # Only the identity remains.
      destinations <- indices[first_rows[j], candidates]
      fixed[candidates] <- row_label[destinations] == labels[j]
    }
  }
  fixed
}

# Find saturated block-contrast spaces in the generated symmetric groups.
.comparison_block_certificates <- function(inputs, nuisance,
                                           blocks = .permutable_block_indices(inputs)) {
  empty <- list(blocks = list(), all = FALSE)
  # The full block-contrast rank argument uses all exchanges of blocks.
  if (!identical(inputs$permutation_group, "non_overlapping")) return(empty)

  # B rows need at least B contrast columns. Test this before decoding doubles
  # or constructing contrasts; synchronized strata share one combined space.
  eligible <- vapply(blocks, function(index) {
    as.double(ncol(nuisance)) * (ncol(index) - 1L) >= nrow(index)
  }, logical(1L))
  if (!any(eligible)) return(empty)

  certified <- rep(FALSE, length(blocks))
  # All arithmetic below uses integers smaller than 2^53, even products.
  for (prime in c(65521, 65537)) {
    residues <- matrix(.comparison_double_residues(nuisance, prime),
                       nrow(nuisance), ncol(nuisance))
    for (j in which(eligible & !certified)) {
      index <- blocks[[j]]
      contrasts <- lapply(seq_len(ncol(nuisance)), function(k) {
        values <- matrix(residues[index, k], nrow(index))
        (values[, -1L, drop = FALSE] - values[, 1L]) %% prime
      })
      contrast_matrix <- do.call(cbind, contrasts)
      certified[j] <- .comparison_modular_rank(contrast_matrix, prime) == nrow(index)
    }
    if (all(certified[eligible])) break
  }
  list(blocks = blocks[certified], all = all(certified))
}

# Interpret each binary64 input exactly in an odd-prime field. Decode its
# bytes before subtracting contrasts, avoiding floating-point subtraction.
.comparison_double_residues <- function(x, prime) {
  if (!length(x)) return(numeric(0L))
  bytes <- matrix(as.integer(writeBin(as.double(x), raw(), size = 8L,
                                     endian = "little")), nrow = 8L)
  exponent <- (bytes[8L, ] %% 128) * 16 + bytes[7L, ] %/% 16
  mantissa <- bytes[7L, ] %% 16 + ifelse(exponent == 0, 0, 16)
  for (j in 6L:1L) mantissa <- (mantissa * 256 + bytes[j, ]) %% prime
  power <- ifelse(exponent == 0, -1074, exponent - 1075)
  powers <- unique(power)
  factors <- vapply(powers, function(e) {
    .comparison_modular_power(2, e %% (prime - 1), prime)
  }, numeric(1L))
  sign <- ifelse(bytes[8L, ] >= 128, -1, 1)
  (sign * mantissa * factors[match(power, powers)]) %% prime
}

# Binary exponentiation with exact integer-valued double intermediates.
.comparison_modular_power <- function(base, exponent, prime) {
  value <- 1
  while (exponent > 0) {
    if (exponent %% 2 == 1) value <- (value * base) %% prime
    base <- (base * base) %% prime
    exponent <- exponent %/% 2
  }
  value
}

# A modular rank is a certified lower bound on the rational rank.
.comparison_modular_rank <- function(x, prime) {
  rank <- 0L
  if (nrow(x) == 0L) return(rank)
  for (j in seq_len(ncol(x))) {
    remaining <- seq.int(rank + 1L, nrow(x))
    pivot <- remaining[which(x[remaining, j] != 0)[1L]]
    if (is.na(pivot)) next
    rank <- rank + 1L
    x[c(rank, pivot), ] <- x[c(pivot, rank), , drop = FALSE]
    inverse <- .comparison_modular_power(x[rank, j], prime - 2, prime)
    x[rank, ] <- (x[rank, ] * inverse) %% prime
    if (rank == nrow(x)) return(rank)
    remaining <- seq.int(rank + 1L, nrow(x))
    x[remaining, ] <- (x[remaining, , drop = FALSE] -
      outer(x[remaining, j], x[rank, ])) %% prime
  }
  rank
}
