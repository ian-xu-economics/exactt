# Shared row-index tools for both permutation methods.
# Translate block orders into row indices, keep fixed rows unchanged,
# and assemble or check row-index matrices. No block-order enumeration here.

# Block index construction ----------------------------------------------------

# Build row indices for complete blocks.
.generate_block_index_matrix <- function(n_rand, n_blocks) {
  .check_scalar_integer(n_blocks, "n_blocks", lower = 1L)
  .check_scalar_integer(n_rand, "n_rand", lower = 1L)

  if (n_rand %% n_blocks != 0) {
    .abort("`n_rand` must be divisible by `n_blocks`.",
         call. = FALSE)
  }

  matrix(1:n_rand, ncol = n_blocks)

}

# Count rows with non-identity randomization support in a block design.
.count_design_randomized_observations <- function(n_rand, n_blocks) {
  .check_scalar_integer(n_rand, "n_rand", lower = 0L)
  .check_scalar_integer(n_blocks, "n_blocks", lower = 1L)

  if (as.integer(n_blocks) <= 1L) {
    return(0L)
  }

  as.integer(n_rand)
}

# Validate fixed row indices appended after complete-block permutations.
.check_remainder_indices <- function(n_remainder_indices) {
  if (length(n_remainder_indices) > 0L &&
      (!is.numeric(n_remainder_indices) ||
       anyNA(n_remainder_indices) ||
       any(!is.finite(n_remainder_indices)) ||
       any(n_remainder_indices != floor(n_remainder_indices)) ||
       any(n_remainder_indices < 1L) ||
       any(n_remainder_indices > .Machine$integer.max))) {
    .abort("`n_remainder_indices` must contain positive integer indices.",
         call. = FALSE)
  }

  invisible(TRUE)
}

# Append fixed remainder rows unchanged to every generated index column.
.append_remainder_indices <- function(index_matrix,
                                      n_remainder_indices = integer(0L)) {
  .check_remainder_indices(n_remainder_indices)

  if (length(n_remainder_indices) == 0L) {
    return(index_matrix)
  }

  rbind(
    index_matrix,
    matrix(
      n_remainder_indices,
      nrow = length(n_remainder_indices),
      ncol = ncol(index_matrix)
    )
  )
}

#' Build a block-permuted design matrix
#'
#' @param input_matrix Numeric matrix to permute.
#' @param permutation_indices Integer matrix of row indices.
#' @param nonpermuted_cols Columns to append unchanged.
#' @param drop_dependent If `TRUE`, remove linearly dependent columns.
#'
#' @return A matrix whose columns contain the requested block-permuted copies.
#'
#' @details
#' Each permuted column is expanded across the columns of `permutation_indices`.
#' Nonpermuted columns are appended once and kept in the original row order.
#'
#' @noRd
.generate_permuted_matrix <- function(input_matrix,
                                      permutation_indices,
                                      nonpermuted_cols = integer(0L),
                                      drop_dependent = TRUE) {
  design <- .assemble_permuted_columns(input_matrix, permutation_indices,
                                      nonpermuted_cols, drop_dependent)
  if (drop_dependent) .drop_dependent_columns(design) else design
}

# Assemble each regressor's permuted columns and append the fixed columns.
# The caller can use the combined design's QR for column selection or residuals.
.assemble_permuted_columns <- function(input_matrix, permutation_indices,
                                      nonpermuted_cols, drop_dependent = TRUE,
                                      rows = NULL) {
  if (!is.matrix(input_matrix)) {
    .abort("`input_matrix` must be a matrix.", call. = FALSE)
  }
  if (!is.logical(drop_dependent) ||
      length(drop_dependent) != 1L ||
      is.na(drop_dependent)) {
    .abort("`drop_dependent` must be a single TRUE/FALSE value.",
         call. = FALSE)
  }
  # Basis indices refer to the original positions even when the score uses
  # only moving rows. Select rows before dropping dependent design columns.
  if (is.null(rows)) {
    rows <- seq_len(nrow(input_matrix))
  } else {
    permutation_indices <- permutation_indices[rows, , drop = FALSE]
  }
  if (ncol(input_matrix) == 0L) return(input_matrix[rows, , drop = FALSE])

  permuted_cols <- setdiff(seq_len(ncol(input_matrix)), nonpermuted_cols)

  permuted_list <- lapply(
    permuted_cols,
    function(j) {
      permuted_j <- matrix(
        input_matrix[, j][permutation_indices],
        nrow = length(rows)
      )

      if (drop_dependent) {
        .drop_dependent_columns(permuted_j)
      } else {
        permuted_j
      }
    }
  )

  permuted_matrix <- do.call(cbind, permuted_list)

  if (length(nonpermuted_cols) > 0L) {
    permuted_matrix <- cbind(
      permuted_matrix,
      input_matrix[rows, nonpermuted_cols, drop = FALSE]
    )
  }

  permuted_matrix
}

# Shared row-index validation and expansion -----------------------------------

# Vectorize block-level permutations into row-level permutations.
.make_permutation_indices <- function(block_index_matrix,
                                      block_permutation_indices) {
  .check_block_index_matrix(block_index_matrix)
  out <- block_index_matrix[, t(block_permutation_indices), drop = FALSE]

  dim(out) <- c(
    nrow(block_index_matrix) * ncol(block_permutation_indices),
    nrow(block_permutation_indices)
  )

  out
}

# Validate stratum-level row-index matrices before stitching.
.validate_stratum_index_matrices <- function(stratum_indices, n_obs, name) {
  if (!is.list(stratum_indices) || length(stratum_indices) < 1L) {
    .abort("`", name, "` must be a non-empty list of index matrices.",
         call. = FALSE)
  }
  .check_scalar_integer(n_obs, "n_obs", lower = 1L)
  n_obs <- as.integer(n_obs)

  row_sets <- vector("list", length(stratum_indices))
  for (stratum_index in seq_along(stratum_indices)) {
    index_matrix <- stratum_indices[[stratum_index]]
    if (!is.matrix(index_matrix) ||
        !is.numeric(index_matrix) ||
        nrow(index_matrix) < 1L ||
        ncol(index_matrix) < 1L ||
        anyNA(index_matrix) ||
        any(!is.finite(index_matrix)) ||
        any(index_matrix != floor(index_matrix)) ||
        any(index_matrix < 1L) ||
        any(index_matrix > n_obs)) {
      .abort(
        "`", name, "` must contain non-empty positive-integer matrices.",
        call. = FALSE
      )
    }

    stratum_rows <- as.integer(index_matrix[, 1L])
    if (anyDuplicated(stratum_rows) > 0L) {
      .abort("Each stratum must contain unique row indices.", call. = FALSE)
    }
    row_sets[[stratum_index]] <- stratum_rows
  }

  all_rows <- unlist(row_sets, use.names = FALSE)
  if (anyDuplicated(all_rows) > 0L) {
    .abort("Stratum row indices must not overlap.", call. = FALSE)
  }
  missing_rows <- setdiff(seq_len(n_obs), all_rows)
  if (length(missing_rows) > 0L) {
    .abort("Stratum row indices must cover all observations.", call. = FALSE)
  }

  invisible(row_sets)
}

# Verify that fixed remainder rows receive the identity action in every column.
.check_fixed_remainder_indices <- function(index_matrix,
                                           remainder_indices,
                                           name) {
  .check_remainder_indices(remainder_indices)
  if (length(remainder_indices) == 0L) {
    return(invisible(TRUE))
  }

  expected <- matrix(
    as.integer(remainder_indices),
    nrow = length(remainder_indices),
    ncol = ncol(index_matrix)
  )
  actual <- index_matrix[remainder_indices, , drop = FALSE]
  if (!identical(unname(actual), expected)) {
    .abort(
      "`", name, "` must apply the identity permutation to remainder rows.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

# Per-stratum Monte Carlo counts include the identity action. Independent
# identity-augmented uniform subsets are combined as a FULL Cartesian grid.
# Under product-group invariance, conditional on each translated subset, the
# observed group coordinate is uniform in that subset; consequently its rank
# on the product grid is super-uniform with inclusive ties. We deliberately
# prohibit a second global cap so the requested local counts remain exact.

# Return validated counts, or NULL to preserve the old joint-sampling path.
.resolve_stratum_counts <- function(strata, available, coupling, n_perms, n_obs) {
  supplied <- vapply(strata, function(stratum) !is.null(stratum$n_perms), logical(1L))
  if (!any(supplied)) return(NULL)
  if (!all(supplied)) {
    .abort("Supply `n_perms` for every stratum or for none of them.", call. = FALSE)
  }
  if (!is.null(n_perms)) {
    .abort("Use either `block_config$n_perms` or `control$n_perms`, not both.",
           call. = FALSE)
  }
  counts <- vapply(strata, function(stratum) {
    .check_scalar_integer(stratum$n_perms, "block_config$n_perms", lower = 1L)
    as.integer(stratum$n_perms)
  }, integer(1L))
  if (any(counts > available)) {
    .abort("Each `block_config$n_perms` must not exceed its stratum's full group size.",
           call. = FALSE)
  }
  if (identical(coupling, "synchronized") && length(unique(counts)) != 1L) {
    .abort("All synchronized strata must have the same `n_perms`.", call. = FALSE)
  }
  joint_count <- if (identical(coupling, "synchronized")) counts[[1L]] else
    prod(as.double(counts))
  if (!is.finite(joint_count) || joint_count > .Machine$integer.max ||
      as.double(n_obs) * joint_count > .Machine$integer.max) {
    .abort("The Cartesian product of per-stratum counts is too large to store. ",
           "Reduce local counts or use only `control$n_perms` for joint sampling.",
           call. = FALSE)
  }
  counts
}

# Sample local matrices without changing basis_indices. Synchronized action
# labels are selected once, not independently within each stratum.
.sample_stratum_permutation_matrices <- function(strata, stratum_structures,
                                                  stratum_coupling, n_perms,
                                                  n_obs) {
  available <- vapply(stratum_structures, function(x) ncol(x$permutation_indices), integer(1L))
  counts <- .resolve_stratum_counts(strata, available, stratum_coupling, n_perms, n_obs)
  if (is.null(counts)) {
    return(list(stratum_structures = stratum_structures, n_perms = n_perms,
                total_n_perms = NULL))
  }
  synchronized <- identical(stratum_coupling, "synchronized")
  if (synchronized && length(unique(available)) != 1L) {
    .abort("Synchronized strata must have aligned full permutation counts.", call. = FALSE)
  }
  shared <- if (synchronized)
    .select_synchronized_permutation_columns(available[[1L]], counts[[1L]]) else NULL
  for (i in seq_along(stratum_structures)) {
    selected <- if (synchronized) shared else
      .select_synchronized_permutation_columns(available[[i]], counts[[i]])
    stratum_structures[[i]]$permutation_indices <-
      stratum_structures[[i]]$permutation_indices[, selected, drop = FALSE]
    stratum_structures[[i]]$n_perms_requested <- counts[[i]]
    stratum_structures[[i]]$n_perms <- counts[[i]]
    stratum_structures[[i]]$total_n_perms <- available[[i]]
  }
  list(stratum_structures = stratum_structures, n_perms = NULL,
       total_n_perms = if (synchronized) available[[1L]] else prod(as.double(available)))
}

# Expose requested/effective local counts only for the explicit count workflow.
