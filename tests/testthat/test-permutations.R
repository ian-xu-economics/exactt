test_that("block-permutation basis matches base cases", {
  expect_identical(
    exactt:::.generate_block_permutation_basis_indices(1L),
    matrix(1L, nrow = 1L)
  )
  expect_identical(
    exactt:::.generate_block_permutation_basis_indices(2L),
    matrix(c(1L, 2L, 2L, 1L), nrow = 2L)
  )
})

test_that("block-permutation basis matches known recursive cases", {
  expect_identical(
    exactt:::.generate_block_permutation_basis_indices(3L),
    matrix(
      c(
        1L, 2L, 3L,
        1L, 3L, 2L,
        2L, 1L, 3L,
        2L, 3L, 1L,
        3L, 1L, 2L
      ),
      nrow = 3L
    )
  )

  expect_identical(
    exactt:::.generate_block_permutation_basis_indices(4L),
    matrix(
      c(
        1L, 2L, 3L, 4L,
        1L, 2L, 4L, 3L,
        1L, 3L, 2L, 4L,
        1L, 3L, 4L, 2L,
        1L, 4L, 2L, 3L,
        2L, 1L, 3L, 4L,
        2L, 3L, 1L, 4L,
        2L, 3L, 4L, 1L,
        3L, 1L, 2L, 4L,
        4L, 1L, 2L, 3L
      ),
      nrow = 4L
    )
  )
})

test_that("block-permutation basis has the expected dimensions and columns", {
  for (n_blocks in 1L:7L) {
    basis_indices <- exactt:::.generate_block_permutation_basis_indices(n_blocks)

    expect_equal(nrow(basis_indices), n_blocks)
    expect_equal(ncol(basis_indices), n_blocks * (n_blocks - 2L) + 2L)
    expect_true(all(basis_indices >= 1L & basis_indices <= n_blocks))
    expect_true(all(apply(
      basis_indices,
      2L,
      function(column) identical(sort(column), seq_len(n_blocks))
    )))
  }
})

test_that("block-permutation basis validates n_blocks", {
  expect_error(
    exactt:::.generate_block_permutation_basis_indices(0L),
    "`n_blocks` must be a single integer"
  )
  expect_error(
    exactt:::.generate_block_permutation_basis_indices(2.5),
    "`n_blocks` must be a single integer"
  )
  expect_error(
    exactt:::.generate_block_permutation_basis_indices(c(2L, 3L)),
    "`n_blocks` must be a single integer"
  )
  expect_error(
    exactt:::.generate_block_permutation_basis_indices(NA_integer_),
    "`n_blocks` must be a single integer"
  )
  expect_error(
    exactt:::.generate_block_permutation_basis_indices(Inf),
    "`n_blocks` must be a single integer"
  )
  expect_error(
    exactt:::.generate_block_permutation_basis_indices("2"),
    "`n_blocks` must be a single integer"
  )
})

test_that("permutation cache stores block-label templates by n_blocks", {
  cache <- exactt:::.new_permutation_cache(algorithm = "heap")

  exactt:::.cache_block_permutation_basis_indices(
    n_blocks = c(2L, 3L, 3L),
    permutation_cache = cache
  )
  exactt:::.cache_block_permutation_indices(
    n_blocks = c(2L, 3L, 3L),
    permutation_cache = cache,
    algorithm = "heap"
  )
  basis_indices <- exactt:::.get_cached_block_permutation_basis_indices(
    n_blocks = 3L,
    permutation_cache = cache
  )
  block_permutation_indices <- exactt:::.get_cached_block_permutation_indices(
    n_blocks = 3L,
    permutation_cache = cache,
    algorithm = "heap"
  )

  expect_s3_class(cache, "exactt_permutation_cache")
  expect_identical(cache$algorithm, "heap")
  expect_true(exists(
    "2",
    envir = cache$block_permutation_basis_indices,
    inherits = FALSE
  ))
  expect_true(exists(
    "3",
    envir = cache$block_permutation_basis_indices,
    inherits = FALSE
  ))
  expect_true(exists(
    "2",
    envir = cache$block_permutation_indices,
    inherits = FALSE
  ))
  expect_true(exists(
    "3",
    envir = cache$block_permutation_indices,
    inherits = FALSE
  ))
  expect_identical(
    exactt:::.get_cached_block_permutation_basis_indices(3L, cache),
    basis_indices
  )
  expect_identical(
    exactt:::.get_cached_block_permutation_indices(3L, cache),
    block_permutation_indices
  )
})

test_that("permutation cache enforces one permutation algorithm", {
  cache <- exactt:::.new_permutation_cache(algorithm = "heap")

  expect_error(
    exactt:::.get_cached_block_permutation_indices(
      n_blocks = 3L,
      permutation_cache = cache,
      algorithm = "auto"
    ),
    "`permutation_algorithm` must be consistent within a permutation cache"
  )
})

test_that("basis indices follow the block-permutation basis ordering", {
  block_index_matrix <- matrix(
    c(11L, 12L, 21L, 22L, 31L, 32L),
    nrow = 2L
  )

  expect_identical(
    exactt:::.generate_basis_indices(block_index_matrix, 99L),
    matrix(
      c(
        11L, 12L, 21L, 22L, 31L, 32L, 99L,
        11L, 12L, 31L, 32L, 21L, 22L, 99L,
        21L, 22L, 11L, 12L, 31L, 32L, 99L,
        21L, 22L, 31L, 32L, 11L, 12L, 99L,
        31L, 32L, 11L, 12L, 21L, 22L, 99L
      ),
      nrow = 7L
    )
  )
})

test_that("basis indices support empty remainder and one-block inputs", {
  expect_identical(
    exactt:::.generate_basis_indices(
      matrix(c(1L, 2L, 3L, 4L), nrow = 2L),
      integer(0L)
    ),
    matrix(
      c(
        1L, 2L, 3L, 4L,
        3L, 4L, 1L, 2L
      ),
      nrow = 4L
    )
  )

  expect_identical(
    exactt:::.generate_basis_indices(matrix(c(4L, 5L), ncol = 1L), 6L),
    matrix(c(4L, 5L, 6L), ncol = 1L)
  )
})

test_that("basis indices validate inputs", {
  expect_error(
    exactt:::.generate_basis_indices(c(1L, 2L), integer(0L)),
    "`block_index_matrix` must be a non-empty matrix"
  )
  expect_error(
    exactt:::.generate_basis_indices(matrix(integer(0L), nrow = 0L), integer(0L)),
    "`block_index_matrix` must be a non-empty matrix"
  )
  expect_error(
    exactt:::.generate_basis_indices(matrix(c(1L, NA_integer_), nrow = 1L), 3L),
    "`block_index_matrix` must contain positive integer indices"
  )
  expect_error(
    exactt:::.generate_basis_indices(matrix(c(1, 2.5), nrow = 1L), 3L),
    "`block_index_matrix` must contain positive integer indices"
  )
  expect_error(
    exactt:::.generate_basis_indices(matrix(c(1L, 2L), nrow = 1L), NA_integer_),
    "`n_remainder_indices` must contain positive integer indices"
  )
  expect_error(
    exactt:::.generate_basis_indices(matrix(c(1L, 2L), nrow = 1L), 0L),
    "`n_remainder_indices` must contain positive integer indices"
  )
})

test_that("permutation indices use all permutations when n_perms reaches factorial", {
  block_index_matrix <- matrix(
    c(11L, 12L, 21L, 22L, 31L, 32L),
    nrow = 2L
  )
  permutation_cache <- exactt:::.new_permutation_cache(algorithm = "heap")
  expected <- exactt:::.make_permutation_indices(
    block_index_matrix,
    exactt:::.generate_block_permutation_indices(3L, algorithm = "heap")
  )

  expect_identical(
    exactt:::.generate_permutation_indices(
      block_index_matrix,
      n_perms = 6L,
      algorithm = "heap"
    ),
    expected
  )
  expect_identical(
    exactt:::.generate_permutation_indices(
      block_index_matrix,
      n_perms = 6L,
      permutation_cache = permutation_cache
    ),
    expected
  )
  expect_identical(
    exactt:::.generate_permutation_indices(
      block_index_matrix,
      n_perms = 7L,
      algorithm = "heap"
    ),
    expected
  )
})

test_that("permutation indices append remainder rows unchanged", {
  block_index_matrix <- matrix(c(11L, 12L, 21L, 22L), nrow = 2L)

  expect_identical(
    exactt:::.generate_permutation_indices(
      block_index_matrix,
      n_perms = 2L,
      algorithm = "heap",
      n_remainder_indices = c(99L, 100L)
    ),
    matrix(
      c(
        11L, 12L, 21L, 22L, 99L, 100L,
        21L, 22L, 11L, 12L, 99L, 100L
      ),
      nrow = 6L
    )
  )
})

test_that("permutation indices sample rows with identity first", {
  block_index_matrix <- matrix(seq_len(8L), nrow = 2L)

  set.seed(20260504)
  permutation_indices <- exactt:::.generate_permutation_indices(
    block_index_matrix,
    n_perms = 5L,
    algorithm = "heap"
  )

  expect_equal(ncol(permutation_indices), 5L)
  expect_identical(permutation_indices[, 1L], as.vector(block_index_matrix))
  expect_equal(
    length(unique(apply(permutation_indices, 2L, paste, collapse = ","))),
    5L
  )
})

test_that("permutation indices validate remainder inputs", {
  block_index_matrix <- matrix(c(1L, 2L), nrow = 1L)

  expect_error(
    exactt:::.generate_permutation_indices(
      block_index_matrix,
      algorithm = "heap",
      n_remainder_indices = NA_integer_
    ),
    "`n_remainder_indices` must contain positive integer indices"
  )
  expect_error(
    exactt:::.generate_permutation_indices(
      block_index_matrix,
      algorithm = "heap",
      n_remainder_indices = 0L
    ),
    "`n_remainder_indices` must contain positive integer indices"
  )
})

test_that("permuted matrix can preserve dependent permutation columns", {
  input_matrix <- matrix(c(1, 1), ncol = 1L)
  permutation_indices <- matrix(c(1L, 2L, 2L, 1L), nrow = 2L)

  permuted_matrix <- exactt:::.generate_permuted_matrix(
    input_matrix = input_matrix,
    permutation_indices = permutation_indices,
    drop_dependent = FALSE
  )

  expect_equal(ncol(permuted_matrix), ncol(permutation_indices))
  expect_identical(
    permuted_matrix,
    matrix(c(1, 1, 1, 1), nrow = 2L)
  )
})

test_that("permuted matrix validates drop_dependent", {
  expect_error(
    exactt:::.generate_permuted_matrix(
      input_matrix = matrix(seq_len(4L), ncol = 1L),
      permutation_indices = matrix(seq_len(4L), ncol = 1L),
      drop_dependent = NA
    ),
    "`drop_dependent` must be a single TRUE/FALSE value"
  )
})

test_that("stratum permutation indices stitch by Cartesian product", {
  stratum_permutation_indices <- list(
    matrix(c(1L, 3L, 3L, 1L), nrow = 2L),
    matrix(c(2L, 4L, 4L, 2L), nrow = 2L)
  )

  stitched <- exactt:::.stitch_unsynchronized_stratum_permutation_indices(
    stratum_permutation_indices = stratum_permutation_indices,
    n_obs = 4L
  )

  expect_identical(stitched$n_perms, 4L)
  expect_identical(stitched$total_n_perms, 4L)
  expect_identical(
    stitched$tuple_indices,
    matrix(c(1L, 2L, 1L, 2L, 1L, 1L, 2L, 2L), nrow = 4L)
  )
  expect_identical(
    stitched$permutation_indices,
    matrix(
      c(
        1L, 2L, 3L, 4L,
        3L, 2L, 1L, 4L,
        1L, 4L, 3L, 2L,
        3L, 4L, 1L, 2L
      ),
      nrow = 4L
    )
  )
})

test_that("stratum basis indices stitch by baseline plus one-stratum deviations", {
  stratum_basis_indices <- list(
    matrix(c(1L, 3L, 3L, 1L), nrow = 2L),
    matrix(c(2L, 4L, 4L, 2L), nrow = 2L)
  )

  stitched <- exactt:::.stitch_unsynchronized_stratum_basis_indices(
    stratum_basis_indices = stratum_basis_indices,
    n_obs = 4L
  )

  expect_identical(
    stitched,
    matrix(
      c(
        1L, 2L, 3L, 4L,
        3L, 2L, 1L, 4L,
        1L, 4L, 3L, 2L
      ),
      nrow = 4L
    )
  )
})

test_that("stratum stitching preserves non-contiguous rows and fixed remainders", {
  stratum_permutation_indices <- list(
    matrix(c(1L, 5L, 3L, 5L, 1L, 3L), nrow = 3L),
    matrix(c(2L, 6L, 4L, 6L, 2L, 4L), nrow = 3L)
  )

  stitched <- exactt:::.stitch_unsynchronized_stratum_permutation_indices(
    stratum_permutation_indices = stratum_permutation_indices,
    n_obs = 6L
  )

  expect_identical(
    stitched$permutation_indices,
    matrix(
      c(
        1L, 2L, 3L, 4L, 5L, 6L,
        5L, 2L, 3L, 4L, 1L, 6L,
        1L, 6L, 3L, 4L, 5L, 2L,
        5L, 6L, 3L, 4L, 1L, 2L
      ),
      nrow = 6L
    )
  )
})

test_that("stratum permutation stitching samples Cartesian-product tuples", {
  stratum_permutation_indices <- list(
    matrix(c(1L, 3L, 3L, 1L), nrow = 2L),
    matrix(c(2L, 4L, 4L, 2L), nrow = 2L)
  )

  set.seed(20260615)
  stitched <- exactt:::.stitch_unsynchronized_stratum_permutation_indices(
    stratum_permutation_indices = stratum_permutation_indices,
    n_obs = 4L,
    n_perms = 3L
  )

  expect_identical(ncol(stitched$permutation_indices), 3L)
  expect_identical(stitched$permutation_indices[, 1L], seq_len(4L))
  expect_equal(
    length(unique(apply(stitched$permutation_indices, 2L, paste, collapse = ","))),
    3L
  )
})

test_that("synchronized stratum indices align one shared permutation", {
  stratum_indices <- list(
    matrix(c(1L, 3L, 3L, 1L), nrow = 2L),
    matrix(c(2L, 4L, 4L, 2L), nrow = 2L)
  )

  stitched <- exactt:::.stitch_synchronized_stratum_permutation_indices(
    stratum_permutation_indices = stratum_indices,
    n_obs = 4L
  )
  basis <- exactt:::.stitch_synchronized_stratum_basis_indices(
    stratum_basis_indices = stratum_indices,
    n_obs = 4L
  )
  expected <- matrix(
    c(
      1L, 2L, 3L, 4L,
      3L, 4L, 1L, 2L
    ),
    nrow = 4L
  )

  expect_identical(stitched$permutation_indices, expected)
  expect_identical(basis, expected)
  expect_identical(stitched$n_perms, 2L)
  expect_identical(stitched$total_n_perms, 2L)
  expect_identical(stitched$selected_columns, 1L:2L)
})

test_that("synchronized basis supports unequal block sizes and fixed remainders", {
  cache <- exactt:::.new_permutation_cache(algorithm = "heap")
  strata <- list(
    list(stratum = "a", row_index = 1L:7L, n_blocks = 3L),
    list(stratum = "b", row_index = 8L:11L, n_blocks = 3L)
  )
  structures <- lapply(
    strata,
    exactt:::.construct_stratum_permutation_structure,
    permutation_cache = cache,
    algorithm = "heap"
  )
  permutations <- exactt:::.stitch_synchronized_stratum_permutation_indices(
    stratum_permutation_indices = lapply(structures, `[[`, "permutation_indices"),
    n_obs = 11L
  )
  basis <- exactt:::.stitch_synchronized_stratum_basis_indices(
    stratum_basis_indices = lapply(structures, `[[`, "basis_indices"),
    n_obs = 11L
  )

  expect_identical(dim(permutations$permutation_indices), c(11L, 6L))
  expect_identical(dim(basis), c(11L, 5L))
  expect_identical(
    permutations$permutation_indices[c(7L, 11L), ],
    matrix(c(7L, 11L), nrow = 2L, ncol = 6L)
  )
  expect_identical(
    basis[c(7L, 11L), ],
    matrix(c(7L, 11L), nrow = 2L, ncol = 5L)
  )
  expect_identical(basis[1L:7L, ], structures[[1L]]$basis_indices)
  expect_identical(basis[8L:11L, ], structures[[2L]]$basis_indices)

  x <- seq_len(11L)^2
  full_design <- matrix(
    x[permutations$permutation_indices],
    nrow = 11L
  )
  basis_design <- matrix(x[basis], nrow = 11L)
  expect_identical(qr(basis_design)$rank, 5L)
  expect_identical(
    qr(cbind(basis_design, full_design))$rank,
    qr(basis_design)$rank
  )
})

test_that("undersized synchronized strata use aligned identity actions", {
  structure <- exactt:::.construct_stratum_permutation_structure(
    stratum = list(
      stratum = "small",
      row_index = 99L:100L,
      n_blocks = 5L
    ),
    permutation_cache = exactt:::.new_permutation_cache("heap"),
    algorithm = "heap",
    synchronized = TRUE
  )

  expect_identical(structure$n_rand, 0L)
  expect_identical(structure$n_randomized, 0L)
  expect_identical(structure$n_remainder_indices, 99L:100L)
  expect_identical(structure$block_size, 0L)
  expect_identical(dim(structure$block_index_matrix), c(0L, 5L))
  expect_identical(dim(structure$permutation_indices), c(2L, 120L))
  expect_identical(dim(structure$basis_indices), c(2L, 17L))
  expect_identical(
    structure$permutation_indices,
    matrix(99L:100L, nrow = 2L, ncol = 120L)
  )
  expect_identical(
    structure$basis_indices,
    matrix(99L:100L, nrow = 2L, ncol = 17L)
  )
})

test_that("synchronized stratum stitching requires aligned columns", {
  expect_error(
    exactt:::.stitch_synchronized_stratum_permutation_indices(
      stratum_permutation_indices = list(
        matrix(c(1L, 2L, 2L, 1L), nrow = 2L),
        matrix(c(3L, 4L), nrow = 2L)
      ),
      n_obs = 4L
    ),
    "same number of `permutation` columns"
  )
})
