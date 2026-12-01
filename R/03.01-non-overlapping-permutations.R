# Non-overlapping block permutations allow all block orders.
# This file owns block-order enumeration, its nuisance-basis orders,
# template caching, and the construction of local indices for a stratum.

# Construct all local permutation objects for one resolved stratum.
.construct_stratum_permutation_structure <- function(stratum,
                                                     permutation_cache,
                                                     algorithm,
                                                     synchronized = FALSE) {
  row_index <- as.integer(stratum$row_index)
  n_blocks <- as.integer(stratum$n_blocks)
  if (n_blocks > length(row_index)) {
    if (isTRUE(synchronized)) {
      return(.construct_synchronized_remainder_stratum_structure(
        stratum = stratum,
        permutation_cache = permutation_cache,
        algorithm = algorithm
      ))
    }
    .abort(
      "`n_blocks` must be less than or equal to the stratum size.",
      call. = FALSE
    )
  }

  n_block_rows <- as.integer(floor(length(row_index) / n_blocks) * n_blocks)
  n_rand <- .count_design_randomized_observations(
    n_rand = n_block_rows,
    n_blocks = n_blocks
  )
  randomized_rows <- row_index[seq_len(n_block_rows)]
  operational_remainder_indices <- if (n_block_rows < length(row_index)) {
    row_index[seq.int(n_block_rows + 1L, length(row_index))]
  } else {
    integer(0L)
  }
  n_remainder_indices <- if (n_blocks == 1L) {
    row_index
  } else {
    operational_remainder_indices
  }
  block_index_matrix <- matrix(randomized_rows, ncol = n_blocks)

  block_permutation_indices <- .get_cached_block_permutation_indices(
    n_blocks = n_blocks,
    permutation_cache = permutation_cache,
    algorithm = algorithm
  )
  block_permutation_basis_indices <- .get_cached_block_permutation_basis_indices(
    n_blocks = n_blocks,
    permutation_cache = permutation_cache
  )
  permutation_indices <- .append_remainder_indices(
    index_matrix = .make_permutation_indices(
      block_index_matrix = block_index_matrix,
      block_permutation_indices = block_permutation_indices
    ),
    n_remainder_indices = operational_remainder_indices
  )
  basis_indices <- .append_remainder_indices(
    index_matrix = .make_permutation_indices(
      block_index_matrix = block_index_matrix,
      block_permutation_indices = t(block_permutation_basis_indices)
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
    block_index_matrix = block_index_matrix,
    permutation_indices = permutation_indices,
    basis_indices = basis_indices
  )
}

# Represent an undersized synchronized stratum by fixed identity actions.
.construct_synchronized_remainder_stratum_structure <- function(
    stratum,
    permutation_cache,
    algorithm
) {
  row_index <- as.integer(stratum$row_index)
  n_blocks <- as.integer(stratum$n_blocks)
  block_permutation_indices <- .get_cached_block_permutation_indices(
    n_blocks = n_blocks,
    permutation_cache = permutation_cache,
    algorithm = algorithm
  )
  block_permutation_basis_indices <-
    .get_cached_block_permutation_basis_indices(
      n_blocks = n_blocks,
      permutation_cache = permutation_cache
    )
  permutation_indices <- matrix(
    rep.int(row_index, times = nrow(block_permutation_indices)),
    nrow = length(row_index),
    ncol = nrow(block_permutation_indices)
  )
  basis_indices <- matrix(
    rep.int(row_index, times = ncol(block_permutation_basis_indices)),
    nrow = length(row_index),
    ncol = ncol(block_permutation_basis_indices)
  )

  list(
    stratum = stratum$stratum,
    row_index = row_index,
    n_blocks = n_blocks,
    n_rand = 0L,
    n_randomized = 0L,
    n_remainder_indices = row_index,
    operational_remainder_indices = row_index,
    block_size = 0L,
    block_index_matrix = matrix(
      integer(0L),
      nrow = 0L,
      ncol = n_blocks
    ),
    permutation_indices = permutation_indices,
    basis_indices = basis_indices
  )
}

# Permutation cache -----------------------------------------------------------

# Create a per-call cache for reusable block-label permutation templates.
.new_permutation_cache <- function(
    algorithm = c("auto", "RcppAlgos", "heap")
) {
  algorithm <- match.arg(algorithm)

  cache <- list(
    algorithm = algorithm,
    block_permutation_basis_indices = new.env(parent = emptyenv()),
    block_permutation_indices = new.env(parent = emptyenv())
  )
  class(cache) <- "exactt_permutation_cache"
  cache
}

.check_permutation_cache <- function(permutation_cache) {
  required_names <- c(
    "algorithm",
    "block_permutation_basis_indices",
    "block_permutation_indices"
  )

  if (!inherits(permutation_cache, "exactt_permutation_cache") ||
      !is.list(permutation_cache) ||
      !all(required_names %in% names(permutation_cache)) ||
      !is.environment(permutation_cache$block_permutation_basis_indices) ||
      !is.environment(permutation_cache$block_permutation_indices)) {
    .abort(
      "`permutation_cache` must be created with `.new_permutation_cache()`.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.check_permutation_cache_algorithm <- function(
    permutation_cache,
    algorithm = c("auto", "RcppAlgos", "heap")
) {
  .check_permutation_cache(permutation_cache)
  algorithm <- match.arg(algorithm)

  if (!identical(permutation_cache$algorithm, algorithm)) {
    .abort(
      "`permutation_algorithm` must be consistent within a permutation cache.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.permutation_cache_key <- function(n_blocks) {
  .check_scalar_integer(n_blocks, "n_blocks", lower = 1L)
  as.character(as.integer(n_blocks))
}

.get_cached_block_permutation_basis_indices <- function(n_blocks,
                                                        permutation_cache) {
  .check_permutation_cache(permutation_cache)
  key <- .permutation_cache_key(n_blocks)

  if (!exists(
    key,
    envir = permutation_cache$block_permutation_basis_indices,
    inherits = FALSE
  )) {
    assign(
      key,
      .generate_block_permutation_basis_indices(as.integer(n_blocks)),
      envir = permutation_cache$block_permutation_basis_indices
    )
  }

  get(
    key,
    envir = permutation_cache$block_permutation_basis_indices,
    inherits = FALSE
  )
}

.cache_block_permutation_basis_indices <- function(n_blocks,
                                                   permutation_cache) {
  n_blocks <- unique(n_blocks)

  for (n_block in n_blocks) {
    .get_cached_block_permutation_basis_indices(
      n_blocks = n_block,
      permutation_cache = permutation_cache
    )
  }

  invisible(permutation_cache)
}

.get_cached_block_permutation_indices <- function(n_blocks,
                                                  permutation_cache,
                                                  algorithm = NULL) {
  .check_permutation_cache(permutation_cache)
  if (!is.null(algorithm)) {
    .check_permutation_cache_algorithm(permutation_cache, algorithm)
  }
  key <- .permutation_cache_key(n_blocks)

  if (!exists(
    key,
    envir = permutation_cache$block_permutation_indices,
    inherits = FALSE
  )) {
    assign(
      key,
      .generate_block_permutation_indices(
        n_blocks = as.integer(n_blocks),
        algorithm = permutation_cache$algorithm
      ),
      envir = permutation_cache$block_permutation_indices
    )
  }

  get(
    key,
    envir = permutation_cache$block_permutation_indices,
    inherits = FALSE
  )
}

.cache_block_permutation_indices <- function(n_blocks,
                                             permutation_cache,
                                             algorithm = NULL) {
  n_blocks <- unique(n_blocks)

  for (n_block in n_blocks) {
    .get_cached_block_permutation_indices(
      n_blocks = n_block,
      permutation_cache = permutation_cache,
      algorithm = algorithm
    )
  }

  invisible(permutation_cache)
}

# Block-label basis -----------------------------------------------------------

#' Create block-permutation basis indices
#'
#' @description
#' Builds the deterministic basis used to enumerate block permutations. Each
#' column is a permutation of the block labels `1:n_blocks`; the collection has
#' `n_blocks * (n_blocks - 2) + 2` columns.
#'
#' @param n_blocks Integer scalar. The number of blocks in the permutation
#'   basis. Must be at least 1.
#'
#' @return An integer matrix with `n_blocks` rows and
#'   `n_blocks * (n_blocks - 2) + 2` columns. Each column contains one
#'   permutation of `1:n_blocks`.
#'
#' @keywords internal
#' @noRd
.generate_block_permutation_basis_indices <- function(n_blocks) {
  .check_scalar_integer(n_blocks, "n_blocks", lower = 1L)

  n_blocks <- as.integer(n_blocks)

  if (n_blocks == 1L) {
    return(matrix(1L, nrow = 1L))
  }

  if (n_blocks == 2L) {
    return(matrix(c(1L, 2L, 2L, 1L), nrow = 2L))
  }

  # A_B: keep block 1 first and lift the basis for blocks 2:n_blocks.
  basis_a <- rbind(
    1L,
    .generate_block_permutation_basis_indices(n_blocks - 1L) + 1L
  )

  # B_B: put block 2 first and insert block 1 in every remaining position.
  second_block_basis_tail <- matrix(
    NA_integer_,
    nrow = n_blocks - 1L,
    ncol = n_blocks - 1L
  )
  diag(second_block_basis_tail) <- 1L
  second_block_basis_tail[is.na(second_block_basis_tail)] <- rep(
    seq.int(3L, n_blocks),
    length.out = sum(is.na(second_block_basis_tail))
  )
  basis_b <- rbind(2L, second_block_basis_tail)

  # C_B: put each block 3:n_blocks first and retain natural order afterward.
  basis_c <- vapply(
    seq.int(3L, n_blocks),
    function(block) {
      c(block, seq_len(n_blocks)[-block])
    },
    integer(n_blocks)
  )

  cbind(basis_a, basis_b, basis_c)
}

# Row-level basis expansion ---------------------------------------------------

#' Construct basis indices for the block-permuted design
#'
#' @description
#' Creates the index matrix used to build the block-permuted `GX` design. Each
#' column is formed by ordering the columns of `block_index_matrix` according to
#' one block-permutation basis column, vectorizing the reordered block indices,
#' and appending `n_remainder_indices`.
#'
#' @param block_index_matrix Integer matrix. Columns represent blocks and rows
#'   represent the indices within each block.
#' @param n_remainder_indices Integer vector. Indices not assigned to any block;
#'   these are appended unchanged to every basis column. May be empty.
#'
#' @return An integer matrix. Each column contains one basis index vector for the
#'   block-permuted design.
#'
#' @keywords internal
#' @noRd
.generate_permutation_basis_indices <- function(block_index_matrix) {
  .generate_basis_indices(block_index_matrix, integer(0L))
}

# Append remainder rows after the block-permuted basis rows.
.generate_basis_indices <- function(block_index_matrix,
                                    n_remainder_indices = integer(0L),
                                    permutation_cache = NULL) {
  .check_block_index_matrix(block_index_matrix)
  .check_remainder_indices(n_remainder_indices)

  block_permutation_basis_indices <- if (is.null(permutation_cache)) {
    .generate_block_permutation_basis_indices(ncol(block_index_matrix))
  } else {
    .get_cached_block_permutation_basis_indices(
      n_blocks = ncol(block_index_matrix),
      permutation_cache = permutation_cache
    )
  }

  basis_indices <- .make_permutation_indices(
    block_index_matrix,
    t(block_permutation_basis_indices)
  )

  .append_remainder_indices(
    index_matrix = basis_indices,
    n_remainder_indices = n_remainder_indices
  )
}

# Enumerate all permutations of block labels.
.generate_block_permutation_indices <- function(
    n_blocks,
    algorithm = c("auto", "RcppAlgos", "heap")
) {
  .check_scalar_integer(n_blocks, "n_blocks", lower = 1L)
  n_blocks <- as.integer(n_blocks)
  algorithm <- match.arg(algorithm)

  has_rcppalgos <- requireNamespace("RcppAlgos", quietly = TRUE)

  if (algorithm == "RcppAlgos" && !has_rcppalgos) {
    .abort(
      "Package `RcppAlgos` is required when `algorithm = \"RcppAlgos\"`.",
      call. = FALSE
    )
  }

  if (algorithm == "RcppAlgos" ||
      (algorithm == "auto" && has_rcppalgos)) {
    return(RcppAlgos::permuteGeneral(
      v = seq_len(n_blocks),
      m = n_blocks
    ))
  }

  .generate_block_permutation_indices_heap(n_blocks)
}

#' Construct block permutation indices using Heap's Algorithm
#'
#' @noRd
.generate_block_permutation_indices_heap <- function(n_blocks) {
  n_perms <- prod(seq_len(n_blocks))

  if (!is.finite(n_perms) || n_perms > .Machine$integer.max) {
    .abort("Too many block permutations to store in a matrix.", call. = FALSE)
  }

  out <- matrix(
    NA_integer_,
    nrow = n_perms,
    ncol = n_blocks
  )

  current <- seq_len(n_blocks)
  counters <- integer(n_blocks)

  out[1L, ] <- current

  if (n_blocks == 1L) {
    return(out)
  }

  row <- 2L
  i <- 1L

  while (i <= n_blocks) {
    if (counters[i] < i - 1L) {
      if ((i - 1L) %% 2L == 0L) {
        swap_index <- 1L
      } else {
        swap_index <- counters[i] + 1L
      }

      tmp <- current[swap_index]
      current[swap_index] <- current[i]
      current[i] <- tmp

      out[row, ] <- current
      row <- row + 1L

      counters[i] <- counters[i] + 1L
      i <- 1L
    } else {
      counters[i] <- 0L
      i <- i + 1L
    }
  }

  out
}

#' Generate row permutation indices
#'
#' @param block_index_matrix Integer matrix with one block per column.
#' @param n_perms Optional number of permutations to keep.
#' @param algorithm Permutation-enumeration algorithm.
#' @param n_remainder_indices Integer vector of fixed indices to append to
#'   every permutation column.
#'
#' @return An integer matrix with one permutation per column.
#'
#' @details
#' The identity permutation is always retained as the first column. If
#' `n_perms` is smaller than the full permutation count, remaining columns are
#' sampled without replacement from non-identity permutations. Any
#' `n_remainder_indices` are appended unchanged to every column after the
#' complete-block rows.
#'
#' @noRd
.generate_permutation_indices <- function(block_index_matrix,
                                          n_perms = NULL,
                                          algorithm = c("auto", "RcppAlgos", "heap"),
                                          n_remainder_indices = integer(0L),
                                          permutation_cache = NULL) {
  algorithm_missing <- missing(algorithm)
  .check_block_index_matrix(block_index_matrix)
  .check_remainder_indices(n_remainder_indices)
  if (!is.null(n_perms)) {
    .check_scalar_integer(n_perms, "n_perms", lower = 1L)
    n_perms <- as.integer(n_perms)
  }

  n_blocks <- ncol(block_index_matrix)

  block_permutation_indices <- if (is.null(permutation_cache)) {
    algorithm <- match.arg(algorithm)
    .generate_block_permutation_indices(
      n_blocks,
      algorithm
    )
  } else {
    .check_permutation_cache(permutation_cache)
    algorithm <- if (algorithm_missing) {
      permutation_cache$algorithm
    } else {
      match.arg(algorithm)
    }
    .get_cached_block_permutation_indices(
      n_blocks = n_blocks,
      permutation_cache = permutation_cache,
      algorithm = algorithm
    )
  }

  if (!is.null(n_perms) && n_perms < nrow(block_permutation_indices)) {
    sampled_rows <- c(
      1L,
      sample(
        seq.int(2L, nrow(block_permutation_indices)),
        n_perms - 1L,
        replace = FALSE
      )
    )
    block_permutation_indices <- block_permutation_indices[
      sampled_rows,
      ,
      drop = FALSE
    ]
  }

  permutation_indices <- .make_permutation_indices(
    block_index_matrix,
    block_permutation_indices
  )

  .append_remainder_indices(
    index_matrix = permutation_indices,
    n_remainder_indices = n_remainder_indices
  )
}
