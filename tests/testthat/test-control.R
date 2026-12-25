test_that("exactt_control accepts positive non-integer root tolerance", {
  control <- exactt_control(
    n_perms = 1L,
    denominator_root_tolerance = 0.25
  )

  expect_identical(control$n_perms, 1L)
  expect_identical(control$denominator, "pivotal")
  expect_identical(control$permutation_algorithm, "auto")
  expect_identical(control$ordering_constant_weight, 0)
  expect_identical(control$denominator_root_tolerance, 0.25)
  expect_true(control$canonical_ordering)
  expect_false(control$return_permutation_matrices)
  expect_false(control$return_permuted_data)
  expect_false(control$return_canonical_ordering)
})

test_that("exactt_control leaves n_perms unset by default", {
  control <- exactt_control()

  expect_null(control$n_perms)
  expect_false("block_config" %in% names(control))
  expect_identical(control$parallel_type, "auto")
})

test_that("max_batch_cells accepts positive integers", {
  expect_identical(exactt_control()$max_batch_cells, 50L * 262144L)
  expect_identical(exactt_control(max_batch_cells = 37)$max_batch_cells, 37L)
  for (invalid in list(0, -1, 1.25, Inf, NA_real_, NULL, TRUE, "2", c(1, 2), 2^31)) {
    expect_error(exactt_control(max_batch_cells = invalid), "max_batch_cells")
  }
})

test_that("exactt_control rejects block_config as an unused argument", {
  expect_error(
    exactt_control(block_config = data.frame(n_blocks = 2L)),
    "unused argument"
  )
})

test_that("exactt_control validates return_permuted_data", {
  control <- exactt_control(return_permuted_data = TRUE)

  expect_true(control$return_permuted_data)
  expect_error(
    exactt_control(return_permuted_data = NA),
    "`return_permuted_data` must be a single TRUE/FALSE value"
  )
})

test_that("exactt_control validates return_permutation_matrices", {
  control <- exactt_control(return_permutation_matrices = TRUE)

  expect_true(control$return_permutation_matrices)
  expect_error(
    exactt_control(return_permutation_matrices = NA),
    "`return_permutation_matrices` must be a single TRUE/FALSE value"
  )
})

test_that("exactt_control validates return_canonical_ordering", {
  control <- exactt_control(return_canonical_ordering = TRUE)

  expect_true(control$return_canonical_ordering)
  expect_error(
    exactt_control(return_canonical_ordering = NA),
    "`return_canonical_ordering` must be a single TRUE/FALSE value"
  )
})

test_that("exactt_control validates canonical_ordering", {
  control <- exactt_control(canonical_ordering = FALSE)

  expect_false(control$canonical_ordering)
  expect_error(
    exactt_control(canonical_ordering = NA),
    "`canonical_ordering` must be a single TRUE/FALSE value"
  )
})

test_that("exactt_control validates ordering constant weight", {
  control <- exactt_control(ordering_constant_weight = 0.25)

  expect_identical(control$ordering_constant_weight, 0.25)
  expect_error(
    exactt_control(ordering_constant_weight = -0.1),
    "`ordering_constant_weight` must be a single finite numeric scalar"
  )
  expect_error(
    exactt_control(ordering_constant_weight = 1.1),
    "`ordering_constant_weight` must be a single finite numeric scalar"
  )
  expect_error(
    exactt_control(ordering_constant_weight = NA_real_),
    "`ordering_constant_weight` must be a single finite numeric scalar"
  )
})

test_that("exactt_control validates parameter parallel cluster type", {
  psock_control <- exactt_control(parallel_type = "PSOCK")
  fork_control <- exactt_control(parallel_type = "FORK")

  expect_identical(psock_control$parallel_type, "PSOCK")
  expect_identical(fork_control$parallel_type, "FORK")
  expect_error(
    exactt_control(parallel_type = "missing"),
    "'arg' should be one of"
  )
})

test_that("exactt_control validates parameter-level parallel settings", {
  expect_identical(exactt_control()$parallel, FALSE)
  expect_identical(exactt_control(parallel = FALSE)$parallel, FALSE)
  expect_identical(exactt_control(parallel = TRUE)$parallel, TRUE)
  expect_identical(exactt_control(parallel = 1)$parallel, 1L)
  expect_identical(exactt_control(parallel = 2L)$parallel, 2L)
  for (invalid in list(NULL, NA, 0, -1, 1.5, Inf, 2^31, c(1, 2), "2")) {
    expect_error(exactt_control(parallel = invalid),
                 "`parallel` must be FALSE, TRUE, a positive integer worker count, or a parallel cluster")
  }
})

test_that("exactt_control rejects zero root tolerance", {
  expect_error(
    exactt_control(n_perms = 1L, denominator_root_tolerance = 0),
    paste(
      "`denominator_root_tolerance` must be a single finite numeric scalar",
      "greater than 0"
    )
  )
})

test_that("exactt_control requires permutation and basis indices together", {
  indices <- matrix(seq_len(4L), ncol = 1L)

  expect_error(
    exactt_control(permutation_indices = indices),
    paste(
      "`permutation_indices` and `basis_indices` must either both be supplied",
      "or both be NULL"
    )
  )
  expect_error(
    exactt_control(basis_indices = indices),
    paste(
      "`permutation_indices` and `basis_indices` must either both be supplied",
      "or both be NULL"
    )
  )
  expect_error(
    exactt_control(
      n_perms = 2L,
      permutation_indices = indices,
      basis_indices = indices
    ),
    "`n_perms` must equal `ncol\\(permutation_indices\\)`"
  )

  control <- exactt_control(
    n_perms = 1L,
    permutation_indices = indices,
    basis_indices = indices
  )

  expect_identical(control$n_perms, 1L)
  expect_identical(control$permutation_indices, indices)
  expect_identical(control$basis_indices, indices)
})

test_that("exactt rejects incomplete index pairs in edited controls", {
  for (field in c("permutation_indices", "basis_indices")) {
    control <- exactt_control()
    control[[field]] <- matrix(seq_len(nrow(mtcars)))
    expect_error(exactt(mpg ~ wt, mtcars, control = control),
                 "permutation_indices.*basis_indices.*both be supplied")
  }
})

test_that("exactt_control validates precomputed permutation indices", {
  expect_error(
    exactt_control(
      permutation_indices = c(1L, 2L),
      basis_indices = matrix(c(1L, 2L), ncol = 1L)
    ),
    "`permutation_indices` must be a non-empty numeric matrix"
  )

  expect_error(
    exactt_control(
      permutation_indices = matrix(c(1L, 2L, NA_integer_), ncol = 1L),
      basis_indices = matrix(c(1L, 2L, 3L), ncol = 1L)
    ),
    "`permutation_indices` must contain positive integer indices"
  )

  expect_error(
    exactt_control(
      permutation_indices = matrix(c(1L, 2L, 5L), ncol = 1L),
      basis_indices = matrix(c(1L, 2L, 3L), ncol = 1L)
    ),
    "between 1 and `nrow\\(permutation_indices\\)`"
  )
})

test_that("exactt_control validates precomputed basis indices", {
  expect_error(
    exactt_control(
      permutation_indices = matrix(seq_len(4L), ncol = 1L),
      basis_indices = matrix(seq_len(3L), ncol = 1L)
    ),
    "`basis_indices` must have at least as many rows"
  )

  expect_error(
    exactt_control(
      permutation_indices = matrix(seq_len(4L), ncol = 1L),
      basis_indices = matrix(c(1L, 2L, 3L, 5L, 5L), ncol = 1L)
    ),
    "must refer only to used rows"
  )

  control <- exactt_control(
    permutation_indices = matrix(seq_len(4L), ncol = 1L),
    basis_indices = matrix(c(1L, 2L, 3L, 4L, 5L), ncol = 1L)
  )

  expect_equal(nrow(control$basis_indices), 5L)
})
