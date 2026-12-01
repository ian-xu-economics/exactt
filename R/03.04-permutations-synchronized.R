# Synchronized multi-stratum permutations
#
# This file lifts one shared block-label permutation to every stratum at once.
# Full permutation columns and recursive basis columns are aligned across
# strata. Each stratum's remainder observations retain the identity action.
# Use 03.01-permutation-indices.R for shared row-index tools.

# Select shared permutation columns once, retaining the identity first.
.select_synchronized_permutation_columns <- function(n_available,
                                                     n_perms = NULL) {
  .check_scalar_integer(n_available, "n_available", lower = 1L)
  n_available <- as.integer(n_available)
  if (is.null(n_perms)) {
    return(seq_len(n_available))
  }

  .check_scalar_integer(n_perms, "n_perms", lower = 1L)
  n_perms <- min(as.integer(n_perms), n_available)
  if (n_perms == n_available) {
    return(seq_len(n_available))
  }
  if (n_perms == 1L) {
    return(1L)
  }

  c(
    1L,
    sample(
      seq.int(2L, n_available),
      n_perms - 1L,
      replace = FALSE
    )
  )
}

# Validate aligned local matrices and return their common column count.
.validate_synchronized_stratum_columns <- function(stratum_indices, name) {
  local_n_columns <- vapply(stratum_indices, ncol, integer(1L))
  if (length(unique(local_n_columns)) != 1L) {
    .abort(
      "All synchronized strata must have the same number of `",
      name,
      "` columns.",
      call. = FALSE
    )
  }

  local_n_columns[[1L]]
}

# Stitch the same full-permutation column across every stratum.
.stitch_synchronized_stratum_permutation_indices <- function(
    stratum_permutation_indices,
    n_obs,
    n_perms = NULL
) {
  row_sets <- .validate_stratum_index_matrices(
    stratum_indices = stratum_permutation_indices,
    n_obs = n_obs,
    name = "stratum_permutation_indices"
  )
  total_n_perms <- .validate_synchronized_stratum_columns(
    stratum_indices = stratum_permutation_indices,
    name = "permutation"
  )
  selected_columns <- .select_synchronized_permutation_columns(
    n_available = total_n_perms,
    n_perms = n_perms
  )

  out <- matrix(
    seq_len(as.integer(n_obs)),
    nrow = as.integer(n_obs),
    ncol = length(selected_columns)
  )
  for (stratum_index in seq_along(stratum_permutation_indices)) {
    stratum_rows <- row_sets[[stratum_index]]
    local_indices <- stratum_permutation_indices[[stratum_index]]
    if (any(!(local_indices %in% stratum_rows))) {
      .abort(
        "Synchronized permutation indices must map rows within each stratum.",
        call. = FALSE
      )
    }
    out[stratum_rows, ] <- local_indices[
      ,
      selected_columns,
      drop = FALSE
    ]
  }

  list(
    permutation_indices = out,
    selected_columns = selected_columns,
    n_perms = as.integer(length(selected_columns)),
    total_n_perms = as.integer(total_n_perms)
  )
}

# Stitch the same recursive basis column across every stratum.
.stitch_synchronized_stratum_basis_indices <- function(
    stratum_basis_indices,
    n_obs
) {
  row_sets <- .validate_stratum_index_matrices(
    stratum_indices = stratum_basis_indices,
    n_obs = n_obs,
    name = "stratum_basis_indices"
  )
  n_basis <- .validate_synchronized_stratum_columns(
    stratum_indices = stratum_basis_indices,
    name = "basis"
  )

  out <- matrix(
    seq_len(as.integer(n_obs)),
    nrow = as.integer(n_obs),
    ncol = n_basis
  )
  for (stratum_index in seq_along(stratum_basis_indices)) {
    stratum_rows <- row_sets[[stratum_index]]
    local_basis <- stratum_basis_indices[[stratum_index]]
    if (any(!(local_basis %in% stratum_rows))) {
      .abort(
        "Synchronized basis indices must map rows within each stratum.",
        call. = FALSE
      )
    }
    out[stratum_rows, ] <- local_basis
  }

  out
}
