# Unsynchronized multi-stratum permutations
#
# This file combines local stratum permutations freely. Full permutations use
# Cartesian-product tuples, and the proof-based basis contains the identity plus
# one-stratum-at-a-time deviations. Use 03.01-permutation-indices.R for shared row-index tools.

# Decode one-based Cartesian-product row ids into one-based component indices.
.decode_cartesian_indices <- function(index, dimensions) {
  if (!is.numeric(index) ||
      length(index) < 1L ||
      anyNA(index) ||
      any(!is.finite(index)) ||
      any(index != floor(index)) ||
      any(index < 1L)) {
    .abort(
      "`index` must contain positive integer Cartesian-product ids.",
      call. = FALSE
    )
  }

  if (!is.numeric(dimensions) ||
      length(dimensions) < 1L ||
      anyNA(dimensions) ||
      any(!is.finite(dimensions)) ||
      any(dimensions != floor(dimensions)) ||
      any(dimensions < 1L)) {
    .abort("`dimensions` must contain positive integer sizes.", call. = FALSE)
  }

  index <- as.integer(index)
  dimensions <- as.integer(dimensions)
  max_index <- prod(as.double(dimensions))
  if (any(index > max_index)) {
    .abort("`index` contains ids outside the Cartesian product.", call. = FALSE)
  }

  out <- matrix(
    NA_integer_,
    nrow = length(index),
    ncol = length(dimensions)
  )
  remaining <- index - 1L

  for (dimension_index in seq_along(dimensions)) {
    out[, dimension_index] <- as.integer(
      remaining %% dimensions[[dimension_index]] + 1L
    )
    remaining <- remaining %/% dimensions[[dimension_index]]
  }

  out
}

# Stitch local stratum permutation matrices using Cartesian-product tuples.
.stitch_unsynchronized_stratum_permutation_indices <- function(
    stratum_permutation_indices,
    n_obs,
    n_perms = NULL
) {
  row_sets <- .validate_stratum_index_matrices(
    stratum_indices = stratum_permutation_indices,
    n_obs = n_obs,
    name = "stratum_permutation_indices"
  )
  local_n_perms <- vapply(
    stratum_permutation_indices,
    ncol,
    integer(1L)
  )
  total_n_perms <- prod(as.double(local_n_perms))
  if (!is.finite(total_n_perms)) {
    .abort(
      "Too many Cartesian-product stratum permutations.",
      call. = FALSE
    )
  }
  can_index_total <- total_n_perms <= .Machine$integer.max

  if (is.null(n_perms)) {
    if (!can_index_total) {
      .abort(
        "Too many Cartesian-product stratum permutations to enumerate.",
        call. = FALSE
      )
    }
    total_n_perms <- as.integer(total_n_perms)
    n_perms <- total_n_perms
    tuple_indices <- .decode_cartesian_indices(
      index = seq_len(n_perms),
      dimensions = local_n_perms
    )
  } else if (can_index_total) {
    .check_scalar_integer(n_perms, "n_perms", lower = 1L)
    total_n_perms <- as.integer(total_n_perms)
    n_perms <- min(as.integer(n_perms), total_n_perms)
    tuple_ids <- if (n_perms == total_n_perms) {
      seq_len(total_n_perms)
    } else {
      c(
        1L,
        sample(
          seq.int(2L, total_n_perms),
          n_perms - 1L,
          replace = FALSE
        )
      )
    }
    tuple_indices <- .decode_cartesian_indices(
      index = tuple_ids,
      dimensions = local_n_perms
    )
  } else {
    .check_scalar_integer(n_perms, "n_perms", lower = 1L)
    n_perms <- as.integer(n_perms)
    tuple_indices <- .sample_cartesian_tuple_indices(
      dimensions = local_n_perms,
      n_tuples = n_perms
    )
  }

  out <- matrix(
    seq_len(as.integer(n_obs)),
    nrow = as.integer(n_obs),
    ncol = n_perms
  )
  for (stratum_index in seq_along(stratum_permutation_indices)) {
    stratum_rows <- row_sets[[stratum_index]]
    out[stratum_rows, ] <- stratum_permutation_indices[[stratum_index]][
      ,
      tuple_indices[, stratum_index],
      drop = FALSE
    ]
  }

  list(
    permutation_indices = out,
    tuple_indices = tuple_indices,
    n_perms = n_perms,
    total_n_perms = total_n_perms
  )
}

# Sample Cartesian-product tuple components without enumerating the product.
.sample_cartesian_tuple_indices <- function(dimensions, n_tuples) {
  if (!is.numeric(dimensions) ||
      length(dimensions) < 1L ||
      anyNA(dimensions) ||
      any(!is.finite(dimensions)) ||
      any(dimensions != floor(dimensions)) ||
      any(dimensions < 1L) ||
      any(dimensions > .Machine$integer.max)) {
    .abort("`dimensions` must contain positive integer sizes.", call. = FALSE)
  }
  .check_scalar_integer(n_tuples, "n_tuples", lower = 1L)

  dimensions <- as.integer(dimensions)
  n_tuples <- as.integer(n_tuples)
  out <- matrix(1L, nrow = n_tuples, ncol = length(dimensions))
  if (n_tuples == 1L) {
    return(out)
  }

  seen <- paste(out[1L, ], collapse = "\r")
  filled <- 1L
  while (filled < n_tuples) {
    remaining <- n_tuples - filled
    batch_size <- min(max(2L * remaining, 100L), 100000L)
    candidates <- vapply(
      dimensions,
      function(size) sample.int(size, batch_size, replace = TRUE),
      integer(batch_size)
    )
    candidates <- matrix(candidates, nrow = batch_size)
    candidate_keys <- apply(candidates, 1L, paste, collapse = "\r")
    keep <- !(candidate_keys %in% seen) & !duplicated(candidate_keys)
    if (!any(keep)) {
      next
    }

    keep_index <- which(keep)
    take_index <- keep_index[seq_len(min(length(keep_index), remaining))]
    output_rows <- seq.int(filled + 1L, length.out = length(take_index))
    out[output_rows, ] <- candidates[take_index, , drop = FALSE]
    seen <- c(seen, candidate_keys[take_index])
    filled <- filled + length(take_index)
  }

  out
}

# Stitch the identity plus one-stratum-at-a-time basis deviations.
.stitch_unsynchronized_stratum_basis_indices <- function(
    stratum_basis_indices,
    n_obs
) {
  row_sets <- .validate_stratum_index_matrices(
    stratum_indices = stratum_basis_indices,
    n_obs = n_obs,
    name = "stratum_basis_indices"
  )
  local_n_basis <- vapply(
    stratum_basis_indices,
    ncol,
    integer(1L)
  )
  n_basis <- as.integer(1L + sum(local_n_basis - 1L))
  out <- matrix(
    seq_len(as.integer(n_obs)),
    nrow = as.integer(n_obs),
    ncol = n_basis
  )

  output_col <- 2L
  for (stratum_index in seq_along(stratum_basis_indices)) {
    local_basis <- stratum_basis_indices[[stratum_index]]
    if (ncol(local_basis) <= 1L) {
      next
    }

    stratum_rows <- row_sets[[stratum_index]]
    local_cols <- seq.int(2L, ncol(local_basis))
    output_cols <- seq.int(output_col, length.out = length(local_cols))
    out[stratum_rows, output_cols] <- local_basis[
      ,
      local_cols,
      drop = FALSE
    ]
    output_col <- output_col + length(local_cols)
  }

  out
}
