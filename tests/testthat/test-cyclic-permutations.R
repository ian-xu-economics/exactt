test_that("cyclic block actions shift one whole block to the right", {
  expect_identical(
    exactt:::.generate_cyclic_block_permutation_indices(4L),
    matrix(
      c(
        1L, 2L, 3L, 4L,
        4L, 1L, 2L, 3L,
        3L, 4L, 1L, 2L,
        2L, 3L, 4L, 1L
      ),
      nrow = 4L,
      byrow = TRUE
    )
  )
})

test_that("cyclic strata use n_blocks as the permutation units", {
  structure <- exactt:::.construct_cyclic_stratum_permutation_structure(
    list(stratum = ".all", row_index = 1L:10L, n_blocks = 4L)
  )

  expect_identical(
    structure$block_index_matrix,
    matrix(1L:8L, ncol = 4L)
  )
  expect_identical(structure$block_size, 2L)
  expect_identical(structure$n_cyclic_shifts, 4L)
  expect_identical(structure$n_rand, 8L)
  expect_identical(structure$n_randomized, 8L)
  expect_identical(structure$n_remainder_indices, 9L:10L)
  expect_identical(dim(structure$permutation_indices), c(10L, 4L))
  expect_identical(
    structure$permutation_indices[, 2L],
    c(7L, 8L, 1L, 2L, 3L, 4L, 5L, 6L, 9L, 10L)
  )
  expect_identical(
    structure$basis_indices,
    structure$permutation_indices
  )

})

test_that("a single cyclic block fixes every row", {
  structure <- exactt:::.construct_cyclic_stratum_permutation_structure(
    list(stratum = ".all", row_index = 1L:5L, n_blocks = 1L)
  )

  expect_identical(structure$block_size, 5L)
  expect_identical(structure$n_cyclic_shifts, 1L)
  expect_identical(structure$n_randomized, 0L)
  expect_identical(structure$n_remainder_indices, 1L:5L)
  expect_identical(structure$permutation_indices, matrix(1L:5L, ncol = 1L))
  expect_identical(structure$basis_indices, structure$permutation_indices)
})

test_that("n_blocks determines cyclic group cardinality", {
  X1 <- matrix(rep(c(0, 1), 6L), ncol = 1L)
  make_cyclic <- function(n_blocks) {
    exactt:::.construct_cyclic_permutation_structure(
      X1 = X1,
      strata = list(list(
        stratum = ".all",
        row_index = 1L:12L,
        n_blocks = n_blocks
      )),
      stratum_coupling = "unsynchronized",
      n_perms = NULL,
      n_obs = 12L
    )
  }

  three_blocks <- make_cyclic(3L)
  four_blocks <- make_cyclic(4L)

  expect_identical(three_blocks$n_perms, 3L)
  expect_identical(three_blocks$total_n_perms, 3L)
  expect_identical(
    three_blocks$stratum_structures[[1L]]$block_size,
    4L
  )
  expect_identical(four_blocks$n_perms, 4L)
  expect_identical(four_blocks$total_n_perms, 4L)
  expect_identical(
    four_blocks$stratum_structures[[1L]]$block_size,
    3L
  )
})

test_that("cyclic sampling retains identity and the full orbit basis", {
  X1 <- matrix(rep(c(0, 1), 6L), ncol = 1L)
  set.seed(20260730)
  cyclic <- exactt:::.construct_cyclic_permutation_structure(
    X1 = X1,
    strata = list(list(
      stratum = ".all",
      row_index = 1L:12L,
      n_blocks = 6L
    )),
    stratum_coupling = "unsynchronized",
    n_perms = 3L,
    n_obs = 12L
  )

  expect_identical(cyclic$n_perms, 3L)
  expect_identical(cyclic$total_n_perms, 6L)
  expect_identical(cyclic$permutation_indices[, 1L], 1L:12L)
  expect_identical(dim(cyclic$basis_indices), c(12L, 6L))
  expect_identical(cyclic$basis_indices[, 1L], 1L:12L)
  expect_equal(
    length(unique(apply(
      cyclic$permutation_indices,
      2L,
      paste,
      collapse = ","
    ))),
    3L
  )
})

test_that("synchronized cyclic strata share one block shift", {
  X1 <- matrix(rep(c(0, 1), 8L), ncol = 1L)
  strata <- list(
    list(stratum = "a", row_index = 1L:8L, n_blocks = 4L),
    list(stratum = "b", row_index = 9L:16L, n_blocks = 4L)
  )

  synchronized <- exactt:::.construct_cyclic_permutation_structure(
    X1 = X1,
    strata = strata,
    stratum_coupling = "synchronized",
    n_perms = NULL,
    n_obs = 16L
  )

  expect_identical(synchronized$n_perms, 4L)
  expect_identical(synchronized$total_n_perms, 4L)
  expect_identical(synchronized$common_n_blocks, 4L)
  expect_identical(dim(synchronized$basis_indices), c(16L, 4L))
  expect_identical(
    synchronized$permutation_indices[1L:8L, 2L],
    c(7L, 8L, 1L, 2L, 3L, 4L, 5L, 6L)
  )
  expect_identical(
    synchronized$permutation_indices[9L:16L, 2L],
    c(15L, 16L, 9L, 10L, 11L, 12L, 13L, 14L)
  )
})

test_that("synchronized strata rotate whole blocks of different lengths", {
  X1 <- matrix(rep(c(0, 1), 20L), ncol = 1L)
  strata <- list(
    list(stratum = "a", row_index = 1L:16L, n_blocks = 2L),
    list(stratum = "b", row_index = 17L:40L, n_blocks = 2L)
  )
  cyclic <- exactt:::.construct_cyclic_permutation_structure(
    X1 = X1,
    strata = strata,
    stratum_coupling = "synchronized",
    n_perms = NULL,
    n_obs = 40L
  )

  expect_identical(cyclic$total_n_perms, 2L)
  expect_identical(cyclic$permutation_indices,
                   cbind(1L:40L, c(9L:16L, 1L:8L, 29L:40L, 17L:28L)))
})

test_that("unsynchronized cyclic strata combine block shifts freely", {
  X1 <- matrix(rep(c(0, 1), 8L), ncol = 1L)
  strata <- list(
    list(stratum = "a", row_index = 1L:8L, n_blocks = 4L),
    list(stratum = "b", row_index = 9L:16L, n_blocks = 4L)
  )

  unsynchronized <- exactt:::.construct_cyclic_permutation_structure(
    X1 = X1,
    strata = strata,
    stratum_coupling = "unsynchronized",
    n_perms = NULL,
    n_obs = 16L
  )

  expect_identical(unsynchronized$n_perms, 16L)
  expect_identical(unsynchronized$total_n_perms, 16L)
  expect_null(unsynchronized$common_n_blocks)
  expect_identical(dim(unsynchronized$basis_indices), c(16L, 7L))
  expect_identical(
    unsynchronized$permutation_indices[1L:8L, 2L],
    c(7L, 8L, 1L, 2L, 3L, 4L, 5L, 6L)
  )
  expect_identical(
    unsynchronized$permutation_indices[9L:16L, 2L],
    9L:16L
  )
  expect_identical(
    unsynchronized$permutation_indices[1L:8L, 5L],
    1L:8L
  )
  expect_identical(
    unsynchronized$permutation_indices[9L:16L, 5L],
    c(15L, 16L, 9L, 10L, 11L, 12L, 13L, 14L)
  )
})

test_that("unsynchronized cyclic strata may use different block counts", {
  X1 <- matrix(rep(c(0, 1), 7L), ncol = 1L)
  strata <- list(
    list(stratum = "a", row_index = 1L:6L, n_blocks = 3L),
    list(stratum = "b", row_index = 7L:14L, n_blocks = 4L)
  )

  cyclic <- exactt:::.construct_cyclic_permutation_structure(
    X1 = X1,
    strata = strata,
    stratum_coupling = "unsynchronized",
    n_perms = NULL,
    n_obs = 14L
  )

  expect_identical(cyclic$n_perms, 12L)
  expect_identical(cyclic$total_n_perms, 12L)
  expect_identical(dim(cyclic$basis_indices), c(14L, 6L))

  expect_error(
    exactt:::.construct_cyclic_permutation_structure(
      X1 = X1,
      strata = strata,
      stratum_coupling = "synchronized",
      n_perms = NULL,
      n_obs = 14L
    ),
    "same `n_blocks`"
  )
})

test_that("cyclic blocks leave incomplete-block remainders fixed", {
  X1 <- matrix(rep(c(0, 1), length.out = 19L), ncol = 1L)
  strata <- list(
    list(stratum = "a", row_index = 1L:10L, n_blocks = 4L),
    list(stratum = "b", row_index = 11L:19L, n_blocks = 4L)
  )
  cyclic <- exactt:::.construct_cyclic_permutation_structure(
    X1 = X1,
    strata = strata,
    stratum_coupling = "synchronized",
    n_perms = NULL,
    n_obs = 19L
  )

  expect_identical(cyclic$n_remainder_indices, c(9L, 10L, 19L))
  expect_identical(
    cyclic$permutation_indices[c(9L, 10L, 19L), ],
    matrix(
      rep(c(9L, 10L, 19L), cyclic$n_perms),
      nrow = 3L
    )
  )
  expect_identical(
    cyclic$basis_indices[c(9L, 10L, 19L), ],
    matrix(
      rep(c(9L, 10L, 19L), ncol(cyclic$basis_indices)),
      nrow = 3L
    )
  )
})

test_that("cyclic basis spans the full block-shift orbit", {
  X1 <- matrix(rep(c(0, 1), 8L), ncol = 1L)
  cyclic <- exactt:::.construct_cyclic_permutation_structure(
    X1 = X1,
    strata = list(
      list(stratum = "a", row_index = 1L:8L, n_blocks = 4L),
      list(stratum = "b", row_index = 9L:16L, n_blocks = 4L)
    ),
    stratum_coupling = "unsynchronized",
    n_perms = NULL,
    n_obs = 16L
  )
  Z <- cbind(
    z1 = c(1, 4, 2, 7, 3, 9, 6, 8, 5, 11, 10, 14, 12, 16, 13, 15),
    z2 = c(8, 1, 5, 2, 6, 3, 9, 4, 15, 12, 16, 10, 14, 11, 13, 7)
  )
  full_orbit <- exactt:::.generate_permuted_matrix(
    input_matrix = Z,
    permutation_indices = cyclic$permutation_indices,
    drop_dependent = FALSE
  )
  basis_orbit <- exactt:::.generate_permuted_matrix(
    input_matrix = Z,
    permutation_indices = cyclic$basis_indices,
    drop_dependent = FALSE
  )

  expect_identical(
    qr(cbind(basis_orbit, full_orbit))$rank,
    qr(basis_orbit)$rank
  )
})

test_that("cyclic singleton blocks retain the full cyclic orbit", {
  X1 <- matrix(c(rep(0, 56L), rep(1, 56L)), ncol = 1L)
  cyclic <- exactt:::.construct_cyclic_permutation_structure(
    X1 = X1,
    strata = list(list(
      stratum = ".all",
      row_index = seq_len(112L),
      n_blocks = 112L
    )),
    stratum_coupling = "unsynchronized",
    n_perms = NULL,
    n_obs = 112L
  )

  expect_identical(cyclic$total_n_perms, 112L)
  expect_identical(dim(cyclic$basis_indices), c(112L, 112L))
  tested_covariate_images <- apply(
    cyclic$permutation_indices,
    2L,
    function(index) paste(X1[index, 1L], collapse = ",")
  )
  expect_identical(length(unique(tested_covariate_images)), 112L)

  set.seed(20260730)
  Z <- matrix(rnorm(112L), ncol = 1L)
  orbit <- exactt:::.generate_permuted_matrix(
    input_matrix = Z,
    permutation_indices = cyclic$basis_indices,
    drop_dependent = FALSE
  )
  expect_identical(qr(orbit)$rank, 112L)
})

test_that("exactt reports cyclic blocks selected by n_blocks", {
  data <- data.frame(
    y = c(1, 4, 2, 7, 3, 9, 6, 8),
    d = c(0, 0, 0, 1, 1, 1, 1, 1),
    x = c(8, 1, 5, 2, 6, 3, 9, 4)
  )

  fit <- exactt(
    y ~ d + x,
    data = data,
    parameter = "d",
    n_blocks = 4L,
    permutation_group = "cyclic",
    optimization = "none",
    studentize = FALSE
  )
  structure <- fit$results$d$diagnostics$permutation_structure

  expect_identical(fit$permutation_group, "cyclic")
  expect_identical(structure$permutation_group, "cyclic")
  expect_identical(structure$n_perms, 4L)
  expect_identical(structure$total_n_perms, 4L)
  expect_identical(structure$n_randomized, 8L)
  expect_identical(structure$permutation_algorithm, "cyclic_block_shift")
  expect_identical(unname(structure$n_blocks), 4L)
  expect_identical(structure$strata[[1L]]$n_blocks, 4L)
  expect_identical(structure$strata[[1L]]$block_size, 2L)
  expect_identical(structure$strata[[1L]]$n_cyclic_shifts, 4L)
  expect_identical(structure$n_remainder_indices, integer(0L))
  expect_false("coordinate_sizes" %in% names(structure))
})

test_that("exactt rejects the retired cyclic shift argument", {
  expect_error(exactt(y ~ d, cyclic_shift_size = 1L), "unused argument")
})

test_that("cyclic matrices can be reused with original n_blocks metadata", {
  set.seed(20260731)
  data <- data.frame(
    y = rnorm(200L),
    d = c(rep(0, 100L), rep(1, 100L)),
    z = rnorm(200L)
  )
  generated <- exactt(
    y ~ d + z,
    data = data,
    parameter = "d",
    n_blocks = 100L,
    permutation_group = "cyclic",
    optimization = "none",
    studentize = FALSE,
    control = exactt_control(return_permutation_matrices = TRUE)
  )
  generated_structure <-
    generated$results$d$diagnostics$permutation_structure
  precomputed_control <- exactt_control(
    permutation_indices = generated_structure$permutation_indices,
    basis_indices = generated_structure$basis_indices
  )

  warm_default_group <- exactt(
    y ~ d + z,
    data = data,
    parameter = "d",
    n_blocks = 100L,
    optimization = "none",
    studentize = FALSE,
    control = precomputed_control
  )
  warm_cyclic_group <- exactt(
    y ~ d + z,
    data = data,
    parameter = "d",
    n_blocks = 100L,
    permutation_group = "cyclic",
    optimization = "none",
    studentize = FALSE,
    control = precomputed_control
  )

  expect_equal(
    warm_default_group$results$d$p_value,
    generated$results$d$p_value
  )
  expect_equal(
    warm_cyclic_group$results$d$p_value,
    generated$results$d$p_value
  )
  expect_identical(
    warm_cyclic_group$results$d$diagnostics$permutation_structure$permutation_group,
    "precomputed"
  )
})

test_that("cyclic block_config controls each stratum block count", {
  data <- data.frame(
    y = c(1, 3, 2, 6, 4, 8, 5, 7, 9, 11, 10, 14, 12, 16),
    d = rep(c(0, 1), 7L),
    school = c(rep("a", 6L), rep("b", 8L))
  )
  block_config <- data.frame(
    school = c("a", "b"),
    n_blocks = c(3L, 4L)
  )

  fit <- exactt(
    y ~ d + school,
    data = data,
    parameter = "d",
    block_config = block_config,
    permutation_group = "cyclic",
    stratum_coupling = "unsynchronized",
    optimization = "none",
    studentize = FALSE
  )
  structure <- fit$results$d$diagnostics$permutation_structure

  expect_identical(structure$total_n_perms, 12L)
  expect_identical(unname(structure$n_blocks), c(3L, 4L))
  expect_identical(
    vapply(structure$strata, `[[`, integer(1L), "n_blocks"),
    c(3L, 4L)
  )
})

test_that("cyclic inference uses whole-block rotations for a continuous covariate", {
  rows <- seq_len(13L)
  data <- data.frame(x = sqrt(rows), y = sin(rows) + rows / 5)
  indices <- cbind(rows, c(9:12, 1:8, 13L), c(5:12, 1:4, 13L))
  control <- exactt_control(
    canonical_ordering = FALSE, return_permutation_matrices = TRUE
  )
  fit <- exactt(y ~ x, data, parameter = "x", n_blocks = 3L,
    permutation_group = "cyclic", optimization = "none",
    studentize = FALSE, control = control)
  result <- fit$results$x
  structure <- result$diagnostics$permutation_structure
  expect_identical(structure$permutation_indices, unname(indices))
  expect_identical(structure$basis_indices, unname(indices))
  expect_identical(structure$level_values, data$x)
  expect_identical(structure$n_remainder_indices, 13L)

  supplied <- exactt(y ~ x, data, parameter = "x", n_blocks = 3L,
    optimization = "none", studentize = FALSE, control = exactt_control(
      canonical_ordering = FALSE, permutation_indices = unname(indices),
      basis_indices = unname(indices)
    ))
  expect_equal(result$pvalue_curve, supplied$results$x$pvalue_curve)
  expect_equal(result$confidence_interval, supplied$results$x$confidence_interval)
})

test_that("cyclic ordering can cross positional strata while fitness uses their rotations", {
  data <- data.frame(
    x = c(2, 1, 5, 7, 3, 9, 6, 4, 8, 0),
    y = c(1, 5, 3, 9, 4, 6, 2, 7, 0, 8)
  )
  config <- data.frame(n_observations = c(4L, 6L), n_blocks = c(2L, 3L))
  # Swap observations across the boundary between positions 4 and 5.
  candidate <- c(1:3, 5L, 4L, 6:10)
  control <- exactt_control(n_perms = 2L, canonical_ordering = FALSE,
    optimization_params = list(suggestions = candidate, popSize = 10L,
      maxiter = 1L, seed = 19L, monitor = FALSE))
  fit <- exactt(y ~ x, data, parameter = "x", block_config = config,
    permutation_group = "cyclic", optimization = "advanced",
    studentize = FALSE, control = control)
  ga <- fit$results$x$diagnostics$ordering$result
  expect_true(any(apply(ga@population, 1L, function(rows) all(rows == candidate))))

  # Enumerate each pair of shifts of the two- and three-block strata.
  first <- list(1:4, c(3:4, 1:2))
  second <- list(5:10, c(9:10, 5:8), c(7:10, 5:6))
  expected <- apply(ga@population, 1L, function(rows) {
    x <- data$x[rows]
    scores <- vapply(first, function(a) {
      vapply(second, function(b) sum(x * (x - x[c(a, b)])), numeric(1L))
    }, numeric(3L))
    mean(scores)
  })
  expect_equal(ga@fitness, expected)
})

test_that("cyclic inference does not require both covariate values in each stratum", {
  data <- data.frame(
    y = c(1, 3, 2, 6, 4, 8, 9, 3),
    d = c(0, 0, 0, 0, 0, 1, 1, 1),
    school = rep(c("a", "b"), each = 4L)
  )
  block_config <- data.frame(school = c("a", "b"), n_blocks = c(2L, 2L))
  fit <- exactt(y ~ d + school, data, parameter = "d",
    block_config = block_config, permutation_group = "cyclic",
    optimization = "none", studentize = FALSE, control = exactt_control(
      canonical_ordering = FALSE, return_permutation_matrices = TRUE
    ))
  structure <- fit$results$d$diagnostics$permutation_structure
  expect_identical(structure$level_values, c(0, 1))
  expect_identical(structure$permutation_indices,
    cbind(1:8, c(3:4, 1:2, 7:8, 5:6)))
})

test_that("cyclic input validation still rejects non-finite design values", {
  expect_error(exactt:::.cyclic_tested_covariate_values(matrix(c(0, Inf))),
    "requires a finite numeric tested model-matrix column", fixed = TRUE)
})
