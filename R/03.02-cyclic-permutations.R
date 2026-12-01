# Cyclic block permutations
#
# Each successive action shifts the ordered sequence of `n_blocks` blocks
# one whole block to the right.

# Enumerate identity plus every right shift of K ordered block labels.
.generate_cyclic_block_permutation_indices <- function(n_blocks) {
  .check_scalar_integer(n_blocks, "n_blocks", lower = 1L)
  n_blocks <- as.integer(n_blocks)

  t(vapply(
    0L:(n_blocks - 1L),
    function(shift) {
      (seq_len(n_blocks) - shift - 1L) %% n_blocks + 1L
    },
    integer(n_blocks)
  ))
}

# Construct the cyclic action and basis matrices for one stratum.
.construct_cyclic_stratum_permutation_structure <- function(stratum) {
  row_index <- as.integer(stratum$row_index)
  n_blocks <- as.integer(stratum$n_blocks)
  if (n_blocks > length(row_index)) {
    .abort(
      "`n_blocks` must be less than or equal to the stratum size.",
      call. = FALSE
    )
  }

  n_block_rows <- as.integer(floor(length(row_index) / n_blocks) * n_blocks)
  randomized_rows <- row_index[seq_len(n_block_rows)]
  operational_remainder_indices <- if (n_block_rows < length(row_index)) {
    row_index[seq.int(n_block_rows + 1L, length(row_index))]
  } else {
    integer(0L)
  }
  block_index_matrix <- matrix(randomized_rows, ncol = n_blocks)
  n_rand <- .count_design_randomized_observations(
    n_rand = n_block_rows,
    n_blocks = n_blocks
  )
  n_remainder_indices <- if (n_blocks == 1L) {
    row_index
  } else {
    operational_remainder_indices
  }
  block_permutation_indices <-
    .generate_cyclic_block_permutation_indices(n_blocks)
  permutation_indices <- .append_remainder_indices(
    index_matrix = .make_permutation_indices(
      block_index_matrix = block_index_matrix,
      block_permutation_indices = block_permutation_indices
    ),
    n_remainder_indices = operational_remainder_indices
  )

  list(
    stratum = stratum$stratum,
    row_index = row_index,
    n_blocks = n_blocks,
    n_rand = n_rand,
    n_randomized = n_rand,
    n_remainder_indices = n_remainder_indices,
    operational_remainder_indices = operational_remainder_indices,
    block_size = nrow(block_index_matrix),
    n_cyclic_shifts = n_blocks,
    block_index_matrix = block_index_matrix,
    permutation_indices = permutation_indices,
    basis_indices = permutation_indices
  )
}

# Validate the tested model-matrix column and record its observed values.
# The values are diagnostic only; the cyclic actions depend on the blocks.
.cyclic_tested_covariate_values <- function(X1) {
  if (!is.matrix(X1) ||
      !is.numeric(X1) ||
      ncol(X1) != 1L ||
      nrow(X1) < 2L ||
      anyNA(X1) ||
      any(!is.finite(X1))) {
    .abort(
      "`permutation_group = \"cyclic\"` requires a finite numeric tested ",
      "model-matrix column.",
      call. = FALSE
    )
  }

  sort(unique(as.numeric(X1[, 1L])))
}
