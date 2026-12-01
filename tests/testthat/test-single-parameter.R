test_that("single-parameter driver connects statistic, p-value, and inference layers", {
  data <- data.frame(
    y = c(1, 3, 2, 5),
    d = c(0, 1, 0, 1)
  )
  control <- exactt_control(n_perms = 2L, parallel_type = "PSOCK")
  global <- exactt:::.global_setup(
    formula = y ~ d,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    n_perms = control$n_perms,
    control = control
  )

  result <- exactt:::.single_parameter(
    global = global,
    parameter = "d",
    alpha = 0.05,
    alternative = "two_sided",
    studentize = FALSE,
    optimization = "none",
    control = control
  )

  expect_s3_class(result, "exactt_parameter")
  expect_identical(result$parameter, "d")
  expect_named(result$pvalue_curve, c("beta0.start", "beta0.end", "pvals"))
  expect_named(result$statistic, c("type", "b", "m", "integer_numerator", "comparison",
                                   "comparison_tolerance"), ignore.order = TRUE)
  expect_named(result$confidence_interval, c("lower_bound", "upper_bound"))
  expect_equal(
    unname(result$estimate),
    unname(stats::coef(stats::lm(y ~ d, data))[["d"]])
  )
  expect_equal(result$p_value, exactt:::.evaluate_pvalue_curve(
    result$pvalue_curve,
    beta0 = 0
  ))
  expect_equal(result$summary[1L, "Estimate"], unname(result$estimate))
  expect_equal(result$degrees_freedom, 3L)
  expect_equal(result$diagnostics$nuisance_dimension, 1L)
  expect_false("degrees_freedom" %in% names(result$diagnostics))
  expect_length(intersect(names(result$diagnostics),
                          names(result$diagnostics$permutation_structure)), 0L)
  expect_false(result$diagnostics$ordering$applied)
})

test_that("permutation matrices can be returned and reused", {
  data <- data.frame(
    y = c(1, 3, 2, 5, 4, 7, 6, 8),
    d = rep(0:1, each = 4L),
    x = c(2, 5, 1, 6, 3, 8, 4, 7)
  )

  set.seed(4)
  fit <- exactt(
    y ~ d + x,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    permutation_group = "cyclic",
    studentize = FALSE,
    optimization = "none",
    control = exactt_control(
      n_perms = 2L,
      permutation_algorithm = "heap",
      return_permutation_matrices = TRUE
    )
  )

  structure <- fit$results$d$diagnostics$permutation_structure
  expect_true(is.matrix(structure$permutation_indices))
  expect_true(is.matrix(structure$basis_indices))
  expect_identical(
    ncol(structure$permutation_indices),
    structure$n_perms
  )

  warm_fit <- exactt(
    y ~ d + x,
    data = data,
    parameter = "d",
    studentize = FALSE,
    optimization = "none",
    control = exactt_control(
      permutation_indices = structure$permutation_indices,
      basis_indices = structure$basis_indices,
      return_permutation_matrices = TRUE
    )
  )
  warm_structure <- warm_fit$results$d$diagnostics$permutation_structure

  expect_identical(
    warm_structure$permutation_indices,
    structure$permutation_indices
  )
  expect_identical(warm_structure$basis_indices, structure$basis_indices)
  expect_equal(warm_fit$results$d$p_value, fit$results$d$p_value)

  compact_fit <- exactt(
    y ~ d + x,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    permutation_group = "cyclic",
    studentize = FALSE,
    optimization = "none",
    control = exactt_control(
      n_perms = 2L,
      permutation_algorithm = "heap"
    )
  )
  compact_structure <-
    compact_fit$results$d$diagnostics$permutation_structure

  expect_false("permutation_indices" %in% names(compact_structure))
  expect_false("basis_indices" %in% names(compact_structure))
})

test_that("single-parameter driver uses precomputed x1 annihilation", {
  data <- data.frame(
    y = c(1, 3, 2, 5),
    d = c(0, 1, 0, 1)
  )
  x1_annihilated <- matrix(c(-0.5, 0.5, -0.5, 0.5), ncol = 1L)
  control <- exactt_control(
    n_perms = 2L,
    x1_annihilated = x1_annihilated
  )
  global <- exactt:::.global_setup(
    formula = y ~ d,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    n_perms = control$n_perms,
    control = control
  )

  result <- exactt:::.single_parameter(
    global = global,
    parameter = "d",
    alpha = 0.05,
    alternative = "two_sided",
    studentize = FALSE,
    optimization = "none",
    control = control
  )

  expect_equal(result$diagnostics$x1_annihilated, x1_annihilated)
})

test_that("single-parameter driver accepts full-length precomputed x1 annihilation", {
  data <- data.frame(
    y = c(1, 3, 2, 5, 7),
    d = c(0, 1, 0, 1, 0)
  )
  x1_annihilated <- matrix(c(-0.5, 0.5, -0.5, 0.5, 99), ncol = 1L)
  control <- exactt_control(
    n_perms = 2L,
    x1_annihilated = x1_annihilated
  )
  global <- exactt:::.global_setup(
    formula = y ~ d,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    n_perms = control$n_perms,
    control = control
  )

  result <- exactt:::.single_parameter(
    global = global,
    parameter = "d",
    alpha = 0.05,
    alternative = "two_sided",
    studentize = FALSE,
    optimization = "none",
    control = control
  )

  expect_equal(
    result$diagnostics$x1_annihilated,
    x1_annihilated
  )
})

test_that("exactt accepts full-row precomputed indices with remainder rows", {
  data <- data.frame(
    y = c(1, 3, 2, 5, 4, 7, 6),
    d = c(0, 1, 0, 1, 0, 1, 0),
    x = seq_len(7L)
  )
  block_index_matrix <- exactt:::.generate_block_index_matrix(
    n_rand = 5L,
    n_blocks = 5L
  )
  permutation_indices <- exactt:::.generate_permutation_indices(
    block_index_matrix,
    n_perms = 2L,
    algorithm = "heap",
    n_remainder_indices = 6L:7L
  )
  basis_indices <- exactt:::.generate_basis_indices(
    block_index_matrix,
    n_remainder_indices = 6L:7L
  )

  result <- exactt(
    y ~ d + x,
    data = data,
    parameter = "d",
    studentize = FALSE,
    optimization = "none",
    control = exactt_control(
      permutation_indices = permutation_indices,
      basis_indices = basis_indices
    )
  )

  expect_s3_class(result, "exactt")
  expect_identical(result$global$n_rand, 5L)
  permutation_structure <- result$results$d$diagnostics$permutation_structure
  expect_identical(permutation_structure$n_rand, 5L)
  expect_identical(permutation_structure$n_obs, 7L)
  expect_false(permutation_structure$is_stratified)
  expect_identical(permutation_structure$n_remainder_indices, 6L:7L)
  expect_identical(
    permutation_structure$strata[[1L]]$n_remainder_indices,
    6L:7L
  )
  expect_true(is.finite(result$results$d$p_value))
})

test_that("single-parameter driver uses generated fixed remainder rows", {
  data <- data.frame(
    y = c(1, 3, 2, 5, 4),
    d = c(0, 1, 0, 1, 0),
    x = c(1, 2, 4, 8, 16)
  )
  control <- exactt_control(n_perms = 2L)
  global <- exactt:::.global_setup(
    formula = y ~ d + x,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    n_perms = control$n_perms,
    control = control
  )

  result <- exactt:::.single_parameter(
    global = global,
    parameter = "d",
    alpha = 0.05,
    alternative = "two_sided",
    studentize = FALSE,
    optimization = "none",
    control = control
  )

  permutation_structure <- result$diagnostics$permutation_structure
  expect_identical(permutation_structure$n_rand, 4L)
  expect_identical(permutation_structure$n_obs, 5L)
  expect_equal(nrow(result$diagnostics$x1_annihilated), 5L)
  inputs <- exactt:::.prepare_single_parameter_inputs(
    global = global,
    parameter = "d",
    control = control
  )
  expect_identical(inputs$permutation_indices[5L, ], c(5L, 5L))
  expect_identical(permutation_structure$n_remainder_indices, 5L)
  expect_identical(
    permutation_structure$strata[[1L]]$n_remainder_indices,
    5L
  )
  expect_true(is.finite(result$p_value))
})

test_that("single-parameter permutation structure stitches strata", {
  data <- data.frame(
    y = seq_len(6L),
    d = c(0, 1, 0, 1, 0, 1),
    school = c("a", "a", "a", "b", "b", "b")
  )
  block_config <- data.frame(
    school = c("a", "b"),
    n_blocks = c(2L, 2L)
  )
  control <- exactt_control()
  global <- exactt:::.global_setup(
    formula = y ~ d + school,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    block_config = block_config,
    stratum_coupling = "unsynchronized",
    n_perms = control$n_perms,
    control = control
  )

  inputs <- exactt:::.prepare_single_parameter_inputs(
    global = global,
    parameter = "d",
    control = control
  )

  expect_true(inputs$is_stratified)
  expect_identical(inputs$effective_stratum_coupling, "unsynchronized")
  expect_null(inputs$block_index_matrix)
  expect_identical(inputs$n_perms, 4L)
  expect_identical(inputs$n_rand, 4L)
  expect_identical(inputs$n_obs, 6L)
  expect_identical(inputs$n_remainder_indices, c(3L, 6L))
  expect_identical(inputs$stratum_summary$n_blocks, c(2L, 2L))
  expect_identical(inputs$stratum_summary$n_rand, c(2L, 2L))
  expect_identical(inputs$stratum_summary$n_remainder, c(1L, 1L))
  expect_true(inputs$permutation_structure$is_stratified)
  expect_identical(inputs$permutation_structure$n_remainder_indices, c(3L, 6L))
  expect_identical(
    lapply(inputs$permutation_structure$strata, `[[`, "n_remainder_indices"),
    list(3L, 6L)
  )
  expect_identical(
    lapply(inputs$permutation_structure$strata, `[[`, "row_index"),
    list(1L:3L, 4L:6L)
  )
  expect_identical(
    inputs$permutation_indices,
    matrix(
      c(
        1L, 2L, 3L, 4L, 5L, 6L,
        2L, 1L, 3L, 4L, 5L, 6L,
        1L, 2L, 3L, 5L, 4L, 6L,
        2L, 1L, 3L, 5L, 4L, 6L
      ),
      nrow = 6L
    )
  )
  expect_identical(
    inputs$basis_indices,
    matrix(
      c(
        1L, 2L, 3L, 4L, 5L, 6L,
        2L, 1L, 3L, 4L, 5L, 6L,
        1L, 2L, 3L, 5L, 4L, 6L
      ),
      nrow = 6L
    )
  )
})

test_that("abstract strata partition canonical positions without constraining ordering", {
  set.seed(731)
  data <- data.frame(
    y = rnorm(35L),
    x1 = rnorm(35L),
    x2 = rnorm(35L)
  )
  block_config <- data.frame(
    n_observations = c(15L, 20L),
    n_blocks = c(3L, 4L)
  )
  control <- exactt_control(
    n_perms = 10L,
    permutation_algorithm = "heap"
  )
  global <- exactt:::.global_setup(
    formula = y ~ x1 + x2,
    data = data,
    parameter = "x1",
    n_blocks = NULL,
    block_config = block_config,
    stratum_coupling = "unsynchronized",
    n_perms = control$n_perms,
    control = control,
    optimization = "none"
  )
  inputs <- exactt:::.prepare_single_parameter_inputs(
    global = global,
    parameter = "x1",
    control = control
  )

  expect_true(global$canonical_ordering$applied)
  expect_false(identical(
    global$canonical_ordering$row_order,
    seq_len(nrow(data))
  ))
  expect_identical(global$canonical_ordering$stratum_columns, character(0L))
  expect_identical(colnames(global$X), c("(Intercept)", "x1", "x2"))
  expect_true(inputs$is_stratified)
  expect_identical(inputs$stratum_type, "abstract")
  expect_identical(
    inputs$stratum_row_indices,
    list(1L:15L, 16L:35L)
  )
  expect_null(inputs$ordering_stratum_row_indices)
  expect_identical(inputs$stratum_summary$n_observations, c(15L, 20L))
  expect_identical(inputs$stratum_summary$n_blocks, c(3L, 4L))
  expect_identical(inputs$stratum_summary$stratum_type, c("abstract", "abstract"))
  expect_identical(inputs$n_remainder_indices, integer(0L))
  expect_identical(inputs$total_n_perms, 144L)
  expect_identical(inputs$n_perms, 10L)

  fit <- exactt(
    y ~ x1 + x2,
    data = data,
    parameter = "x1",
    block_config = block_config,
    stratum_coupling = "unsynchronized",
    optimization = "basic",
    studentize = FALSE,
    control = control
  )
  row_order <- fit$results$x1$diagnostics$ordering$row_order
  expect_true(fit$results$x1$diagnostics$ordering$applied)
  expect_true(
    any(row_order[1L:15L] > 15L) ||
      any(row_order[16L:35L] <= 15L)
  )
})

test_that("abstract stratum sizes must cover the fitted sample", {
  data <- data.frame(
    y = seq_len(8L),
    x1 = seq_len(8L) / 10,
    x2 = c(2, 7, 1, 8, 3, 6, 4, 5)
  )
  block_config <- data.frame(
    n_observations = c(3L, 4L),
    n_blocks = c(3L, 2L)
  )

  expect_error(
    exactt(
      y ~ x1 + x2,
      data = data,
      parameter = "x1",
      block_config = block_config,
      optimization = "none",
      studentize = FALSE,
      control = exactt_control(n_perms = 2L)
    ),
    "must sum to the fitted sample size \\(8\\)"
  )
})

test_that("single-parameter synchronized permutations move all strata together", {
  data <- data.frame(
    y = seq_len(6L),
    d = c(0, 1, 0, 1, 0, 1),
    school = c("a", "a", "a", "b", "b", "b")
  )
  block_config <- data.frame(
    school = c("a", "b"),
    n_blocks = c(2L, 2L)
  )
  control <- exactt_control(permutation_algorithm = "heap")
  global <- exactt:::.global_setup(
    formula = y ~ d + school,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    block_config = block_config,
    stratum_coupling = "synchronized",
    n_perms = control$n_perms,
    control = control
  )
  inputs <- exactt:::.prepare_single_parameter_inputs(
    global = global,
    parameter = "d",
    control = control
  )
  expected <- matrix(
    c(
      1L, 2L, 3L, 4L, 5L, 6L,
      2L, 1L, 3L, 5L, 4L, 6L
    ),
    nrow = 6L
  )

  expect_identical(inputs$permutation_indices, expected)
  expect_identical(inputs$basis_indices, expected)
  expect_identical(inputs$n_perms, 2L)
  expect_identical(inputs$total_n_perms, 2L)
  expect_identical(inputs$requested_stratum_coupling, "synchronized")
  expect_identical(inputs$effective_stratum_coupling, "synchronized")
  expect_identical(inputs$common_n_blocks, 2L)
  expect_identical(inputs$combined_block_size, 2L)
  expect_identical(
    inputs$permutation_indices[c(3L, 6L), ],
    matrix(c(3L, 6L), nrow = 2L, ncol = 2L)
  )

  fit <- exactt(
    y ~ d + school,
    data = data,
    parameter = "d",
    block_config = block_config,
    stratum_coupling = "synchronized",
    optimization = "none",
    studentize = FALSE,
    control = control
  )
  expect_identical(fit$stratum_coupling, "synchronized")
  expect_identical(
    fit$results$d$diagnostics$permutation_structure$effective_stratum_coupling,
    "synchronized"
  )
})

test_that("undersized synchronized strata remain fixed remainders", {
  set.seed(20260825)
  sample_sizes <- c(49L, 49L, 2L)
  data <- data.frame(
    y = rnorm(sum(sample_sizes)),
    x1 = c(
      rnorm(49L, mean = 0),
      rnorm(49L, mean = 1),
      rnorm(2L, mean = 2)
    ),
    x2 = rep(0:2, times = sample_sizes)
  )
  block_config <- data.frame(
    x2 = 0:2,
    n_blocks = rep(5L, 3L)
  )
  control <- exactt_control(permutation_algorithm = "heap")
  global <- exactt:::.global_setup(
    formula = y ~ x1 + x2,
    data = data,
    parameter = "x1",
    n_blocks = NULL,
    block_config = block_config,
    stratum_coupling = "synchronized",
    n_perms = control$n_perms,
    control = control
  )
  inputs <- exactt:::.prepare_single_parameter_inputs(
    global = global,
    parameter = "x1",
    control = control
  )
  remainder_stratum_rows <- inputs$stratum_row_indices[[3L]]

  expect_identical(inputs$stratum_summary$n_blocks, rep(5L, 3L))
  expect_identical(inputs$stratum_summary$block_size, c(9L, 9L, 0L))
  expect_identical(inputs$stratum_summary$n_rand, c(45L, 45L, 0L))
  expect_identical(inputs$stratum_summary$n_remainder, c(4L, 4L, 2L))
  expect_identical(inputs$n_rand, 90L)
  expect_identical(length(inputs$n_remainder_indices), 10L)
  expect_identical(inputs$n_perms, 120L)
  expect_identical(inputs$total_n_perms, 120L)
  expect_identical(inputs$common_n_blocks, 5L)
  expect_identical(inputs$combined_block_size, 18L)
  expect_true(all(remainder_stratum_rows %in% inputs$n_remainder_indices))
  expect_identical(
    inputs$permutation_indices[remainder_stratum_rows, , drop = FALSE],
    matrix(remainder_stratum_rows, nrow = 2L, ncol = 120L)
  )
  expect_identical(
    inputs$basis_indices[remainder_stratum_rows, , drop = FALSE],
    matrix(remainder_stratum_rows, nrow = 2L, ncol = 17L)
  )

  fit <- exactt(
    y ~ x1 + x2,
    data = data,
    parameter = "x1",
    block_config = block_config,
    stratum_coupling = "synchronized",
    optimization = "none",
    studentize = FALSE,
    control = control
  )
  expect_s3_class(fit, "exactt")
  expect_true(is.finite(fit$results$x1$p_value))
})

test_that("abstract synchronized strata may be remainder-only", {
  data <- data.frame(
    y = c(1, 4, 2, 8, 5, 7, 3, 6),
    x1 = seq_len(8L) / 10,
    x2 = c(2, 7, 1, 8, 3, 6, 4, 5)
  )
  block_config <- data.frame(
    n_observations = c(6L, 2L),
    n_blocks = c(3L, 3L)
  )
  control <- exactt_control(permutation_algorithm = "heap")
  global <- exactt:::.global_setup(
    formula = y ~ x1 + x2,
    data = data,
    parameter = "x1",
    n_blocks = NULL,
    block_config = block_config,
    stratum_coupling = "synchronized",
    n_perms = control$n_perms,
    control = control,
    optimization = "none"
  )
  inputs <- exactt:::.prepare_single_parameter_inputs(
    global = global,
    parameter = "x1",
    control = control
  )

  expect_identical(inputs$stratum_summary$block_size, c(2L, 0L))
  expect_identical(inputs$stratum_summary$n_rand, c(6L, 0L))
  expect_identical(inputs$n_remainder_indices, 7L:8L)
  expect_identical(dim(inputs$permutation_indices), c(8L, 6L))
  expect_identical(dim(inputs$basis_indices), c(8L, 5L))
  expect_identical(
    inputs$permutation_indices[7L:8L, , drop = FALSE],
    matrix(7L:8L, nrow = 2L, ncol = 6L)
  )
})

test_that("synchronized block_config requires a common block count", {
  data <- data.frame(
    y = seq_len(12L),
    d = rep(c(0, 1), 6L),
    school = rep(c("a", "b"), each = 6L)
  )
  block_config <- data.frame(
    school = c("a", "b"),
    n_blocks = c(2L, 3L)
  )

  expect_error(
    exactt(
      y ~ d + school,
      data = data,
      parameter = "d",
      block_config = block_config,
      stratum_coupling = "synchronized",
      optimization = "none",
      studentize = FALSE,
      control = exactt_control(permutation_algorithm = "heap")
    ),
    "All strata must have the same `n_blocks`"
  )
})

test_that("synchronized request without strata uses unstratified annihilation", {
  data <- data.frame(
    y = c(1, 3, 2, 5, 4, 7),
    d = c(0, 1, 0, 1, 0, 1),
    x = c(1, 2, 4, 8, 16, 32)
  )
  control <- exactt_control(
    n_perms = 2L,
    permutation_algorithm = "heap"
  )
  make_inputs <- function(stratum_coupling) {
    global <- exactt:::.global_setup(
      formula = y ~ d + x,
      data = data,
      parameter = "d",
      n_blocks = 2L,
      stratum_coupling = stratum_coupling,
      n_perms = control$n_perms,
      control = control
    )
    exactt:::.prepare_single_parameter_inputs(global, "d", control)
  }
  unsynchronized <- make_inputs("unsynchronized")
  synchronized <- make_inputs("synchronized")

  expect_identical(
    synchronized$effective_stratum_coupling,
    "unstratified"
  )
  expect_identical(
    synchronized$permutation_indices,
    unsynchronized$permutation_indices
  )
  expect_identical(synchronized$basis_indices, unsynchronized$basis_indices)
  expect_equal(
    exactt:::.resolve_single_parameter_annihilation(synchronized, control)$x1_annihilated,
    exactt:::.resolve_single_parameter_annihilation(unsynchronized, control)$x1_annihilated
  )
})

test_that("stratified block_config can be supplied by parameter name", {
  data <- data.frame(
    y = seq_len(6L),
    d = c(0, 1, 0, 1, 0, 1),
    x = c(1, 1, 2, 2, 3, 3),
    school = c("a", "a", "a", "b", "b", "b")
  )
  block_config <- list(
    d = data.frame(school = c("a", "b"), n_blocks = c(2L, 2L))
  )
  control <- exactt_control(n_perms = 2L)
  global <- exactt:::.global_setup(
    formula = y ~ d + x + school,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    block_config = block_config,
    n_perms = control$n_perms,
    control = control
  )

  inputs <- exactt:::.prepare_single_parameter_inputs(
    global = global,
    parameter = "d",
    control = control
  )

  expect_true(inputs$is_stratified)
  expect_identical(ncol(inputs$permutation_indices), 2L)
  expect_identical(inputs$permutation_indices[, 1L], seq_len(6L))
})

test_that("exactt uses stratified permutation structures in non-optimized fits", {
  data <- data.frame(
    y = c(1, 3, 2, 5, 4, 7),
    d = c(0, 1, 0, 1, 0, 1),
    school = c("a", "a", "a", "b", "b", "b")
  )
  block_config <- data.frame(
    school = c("a", "b"),
    n_blocks = c(2L, 2L)
  )
  control <- exactt_control(n_perms = 2L)

  fit <- exactt(
    formula = y ~ d + school,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    block_config = block_config,
    optimization = "none",
    studentize = FALSE,
    control = control
  )

  expect_s3_class(fit, "exactt")
  permutation_structure <- fit$results$d$diagnostics$permutation_structure
  expect_equal(permutation_structure$n_blocks, c(2L, 2L))
  expect_true(permutation_structure$is_stratified)
  expect_identical(permutation_structure$n_remainder_indices, c(3L, 6L))
  expect_identical(
    lapply(permutation_structure$strata, `[[`, "n_remainder_indices"),
    list(3L, 6L)
  )
  expect_true(is.finite(fit$results$d$p_value))
})

test_that("ordering optimization preserves stratified block_config membership", {
  data <- data.frame(
    y = seq_len(6L),
    d = c(0, 1, 0, 1, 0, 1),
    school = c("a", "a", "a", "b", "b", "b")
  )
  block_config <- data.frame(
    school = c("a", "b"),
    n_blocks = c(2L, 2L)
  )
  control <- exactt_control(n_perms = 2L)

  fit <- suppressWarnings(exactt(
    formula = y ~ d + school,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    block_config = block_config,
    optimization = "basic",
    studentize = FALSE,
    control = control
  ))
  row_order <- fit$results$d$diagnostics$ordering$row_order

  expect_true(fit$results$d$diagnostics$permutation_structure$is_stratified)
  expect_true(fit$results$d$diagnostics$ordering$applied)
  expect_identical(sort(row_order[1L:3L]), 1L:3L)
  expect_identical(sort(row_order[4L:6L]), 4L:6L)
  expect_true(is.finite(fit$results$d$p_value))
})

test_that("single-parameter driver computes annihilated x1 against secondary design", {
  data <- data.frame(
    y = c(1, 2, 4, 6, 7, 9),
    d = c(0, 1, 0, 1, 0, 1),
    x = c(1, 1, 2, 2, 3, 3)
  )
  control <- exactt_control(n_perms = 2L, parallel_type = "PSOCK")
  global <- exactt:::.global_setup(
    formula = y ~ d + x,
    data = data,
    parameter = "d",
    n_blocks = 3L,
    n_perms = control$n_perms,
    control = control
  )

  result <- exactt:::.single_parameter(
    global = global,
    parameter = "d",
    alpha = 0.05,
    alternative = "less",
    studentize = FALSE,
    optimization = "none",
    control = control
  )

  expect_equal(nrow(result$diagnostics$x1_annihilated), global$n_obs)
  expect_equal(ncol(result$diagnostics$x1_annihilated), 1L)
  expect_true(all(is.finite(result$diagnostics$x1_annihilated)))
})

test_that("single-parameter driver supports beta-dependent denominators", {
  set.seed(1)
  n <- 12L
  data <- data.frame(
    d = rep(c(0, 1), n / 2L),
    x = rnorm(n)
  )
  data$y <- 1 + 0.5 * data$d + 0.3 * data$x + rnorm(n)

  for (denominator in c("annihilate_x1", "keep_x1")) {
    control <- exactt_control(
      n_perms = 3L,
      denominator = denominator
    )
    global <- exactt:::.global_setup(
      formula = y ~ d + x,
      data = data,
      parameter = "d",
      n_blocks = 3L,
      n_perms = control$n_perms,
      control = control
    )

    result <- exactt:::.single_parameter(
      global = global,
      parameter = "d",
      alpha = 0.05,
      alternative = "two_sided",
      studentize = TRUE,
      optimization = "none",
      control = control
    )

    expect_identical(result$statistic$type, "rational")
    expect_named(result$pvalue_curve, c("beta0.start", "beta0.end", "pvals"))
    expect_true(all(result$pvalue_curve$pvals >= 0))
    expect_true(all(result$pvalue_curve$pvals <= 1))
  }
})

test_that("single-parameter driver can invoke ordering optimization", {
  data <- data.frame(
    y = c(1, 3, 2, 5),
    d = c(0, 1, 0, 1)
  )
  control <- exactt_control(
    n_perms = 2L,
    optimization_params = list(
      maxiter = 1L,
      popSize = 4L,
      monitor = FALSE,
      seed = 1L
    )
  )
  global <- exactt:::.global_setup(
    formula = y ~ d,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    n_perms = control$n_perms,
    control = control
  )

  result <- expect_message(
    suppressWarnings(
      exactt:::.single_parameter(
        global = global,
        parameter = "d",
        alpha = 0.05,
        alternative = "two_sided",
        studentize = FALSE,
        optimization = "basic",
        control = control
      )
    ),
    NA
  )

  expect_true(result$diagnostics$ordering$applied)
  expect_equal(
    sort(result$diagnostics$ordering$row_order),
    seq_len(global$n_original)
  )
})

test_that("single-parameter driver reports only advanced ordering optimization", {
  data <- data.frame(
    y = c(1, 3, 2, 5),
    d = c(0, 1, 0, 1)
  )
  control <- exactt_control(
    n_perms = 2L,
    optimization_params = list(
      maxiter = 1L,
      popSize = 10L,
      monitor = FALSE,
      seed = 1L
    )
  )
  global <- exactt:::.global_setup(
    formula = y ~ d,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    n_perms = control$n_perms,
    control = control
  )

  expect_message(
    exactt:::.single_parameter(
      global = global,
      parameter = "d",
      alpha = 0.05,
      alternative = "two_sided",
      studentize = FALSE,
      optimization = "advanced",
      control = control
    ),
    "Optimizing ordering"
  )
})

test_that("exactt uses the single-parameter driver for non-optimized calls", {
  data <- data.frame(
    y = c(1, 3, 2, 5),
    d = c(0, 1, 0, 1)
  )

  fit <- exactt(
    formula = y ~ d,
    data = data,
    parameter = "d",
    alpha = 0.05,
    n_blocks = 2L,
    studentize = FALSE,
    optimization = "none",
    control = exactt_control(n_perms = 2L)
  )

  expect_s3_class(fit, "exactt")
  expect_named(fit$results, "d")
  expect_s3_class(fit$results$d, "exactt_parameter")
  expect_named(fit$results$d$pvalue_curve, c("beta0.start", "beta0.end", "pvals"))
  expect_null(fit$results$d$row_permuted_data)
})

test_that("exactt can return row-permuted model-frame data", {
  data <- data.frame(
    y = c(1, 3, 2, 5),
    d = c(0, 1, 0, 1)
  )

  fit <- exactt(
    formula = y ~ d,
    data = data,
    parameter = "d",
    alpha = 0.05,
    n_blocks = 2L,
    studentize = FALSE,
    optimization = "none",
    control = exactt_control(
      n_perms = 2L,
      return_permuted_data = TRUE,
      return_canonical_ordering = TRUE
    )
  )

  expect_s3_class(fit$results$d, "exactt_parameter")
  expect_equal(
    fit$results$d$row_permuted_data,
    stats::model.frame(y ~ d, data = data)[fit$global$canonical_row_order, ]
  )
})

test_that("exactt accepts control as the third positional argument", {
  data <- data.frame(
    y = c(1, 3, 2, 5),
    d = c(0, 1, 0, 1)
  )

  fit <- exactt(
    y ~ d,
    data = data,
    exactt_control(
      n_perms = 2L,
      return_permuted_data = TRUE,
      return_canonical_ordering = TRUE
    ),
    n_blocks = 2L,
    studentize = FALSE,
    optimization = "none"
  )

  expect_s3_class(fit, "exactt")
  expect_named(fit$results, "d")
  expect_equal(
    fit$results$d$row_permuted_data,
    stats::model.frame(y ~ d, data = data)[fit$global$canonical_row_order, ]
  )
})

test_that("returned row-permuted data follows the parameter row order", {
  data <- data.frame(
    y = c(1, 3, 2, 5),
    d = c(0, 1, 0, 1)
  )
  control <- exactt_control(n_perms = 2L, return_permuted_data = TRUE)
  global <- exactt:::.global_setup(
    formula = y ~ d,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    n_perms = control$n_perms,
    control = control
  )
  inputs <- exactt:::.prepare_single_parameter_inputs(
    global = global,
    parameter = "d",
    control = control
  )
  row_order <- c(2L, 1L, 4L, 3L)
  ordered_inputs <- exactt:::.apply_single_parameter_ordering(
    inputs = inputs,
    row_order = row_order
  )

  expect_equal(
    exactt:::.make_single_parameter_row_permuted_data(
      ordered_inputs = ordered_inputs,
      control = control
    ),
    global$model_frame[row_order, , drop = FALSE]
  )
})

test_that("optimized fit applies the GA solution to row-aligned data", {
  data <- data.frame(
    y = c(1, 3, 2, 5, 4, 7),
    d = c(0, 1, 0, 1, 0, 1),
    x = c(2, 1, 3, 2, 4, 3)
  )
  control <- exactt_control(
    n_perms = 2L,
    optimization_params = list(
      popSize = 10L,
      monitor = FALSE,
      seed = 1L
    ),
    return_permuted_data = TRUE,
    return_canonical_ordering = TRUE
  )
  fit <- suppressWarnings(exactt(
    formula = y ~ d + x,
    data = data,
    parameter = "d",
    alpha = 0.05,
    n_blocks = 2L,
    studentize = FALSE,
    optimization = "basic",
    control = control
  ))
  result <- fit$results$d

  global <- exactt:::.global_setup(
    formula = y ~ d + x,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    n_perms = control$n_perms,
    control = control,
    optimization = "basic"
  )
  solution <- as.integer(result$diagnostics$ordering$result@solution[1L, ])
  canonical_row_order <- global$canonical_ordering$row_order
  input_row_order <- canonical_row_order[solution]

  expect_identical(fit$global$canonical_row_order, canonical_row_order)
  expect_identical(
    result$diagnostics$ordering$canonical_row_order,
    canonical_row_order
  )
  expect_identical(result$diagnostics$ordering$row_order, solution)
  expect_identical(result$diagnostics$ordering$input_row_order, input_row_order)
  expect_equal(
    result$row_permuted_data,
    global$model_frame[solution, , drop = FALSE]
  )
  expect_equal(
    result$row_permuted_data,
    stats::model.frame(y ~ d + x, data = data)[input_row_order, , drop = FALSE]
  )
})

test_that("disabling canonical ordering leaves basic optimization enabled", {
  data <- data.frame(
    y = c(1, 3, 2, 5, 4, 7),
    d = c(0, 1, 0, 1, 0, 1),
    x = c(2, 1, 3, 2, 4, 3)
  )
  control <- exactt_control(
    n_perms = 2L,
    canonical_ordering = FALSE,
    optimization_params = list(
      popSize = 10L,
      monitor = FALSE,
      seed = 1L
    ),
    return_canonical_ordering = TRUE
  )

  fit <- suppressWarnings(exactt(
    formula = y ~ d + x,
    data = data,
    parameter = "d",
    alpha = 0.05,
    n_blocks = 2L,
    studentize = FALSE,
    optimization = "basic",
    control = control
  ))

  expect_false(fit$global$used_canonical_ordering)
  expect_identical(fit$global$canonical_ordering_method, "none")
  expect_identical(fit$global$canonical_row_order, seq_len(nrow(data)))
  expect_true(fit$results$d$diagnostics$ordering$applied)
  expect_identical(fit$results$d$diagnostics$ordering$method, "basic")
  expect_s4_class(fit$results$d$diagnostics$ordering$result, "ga")
  expect_identical(
    fit$results$d$diagnostics$ordering$canonical_row_order,
    seq_len(nrow(data))
  )
  expect_identical(
    fit$results$d$diagnostics$ordering$input_row_order,
    fit$results$d$diagnostics$ordering$row_order
  )
})

test_that("exactt can parallelize over parameters", {
  testthat::skip_on_cran()

  data <- data.frame(
    y = c(1, 3, 2, 5),
    d = c(0, 1, 0, 1),
    x = c(0, 0, 1, 1)
  )
  control <- exactt_control(n_perms = 2L, parallel_type = "PSOCK")

  sequential_fit <- exactt(
    formula = y ~ d + x,
    data = data,
    parameter = NULL,
    alpha = 0.05,
    n_blocks = 2L,
    studentize = FALSE,
    optimization = "none",
    parallel = FALSE,
    control = control
  )
  parallel_fit <- exactt(
    formula = y ~ d + x,
    data = data,
    parameter = NULL,
    alpha = 0.05,
    n_blocks = 2L,
    studentize = FALSE,
    optimization = "none",
    parallel = 2L,
    control = control
  )

  expect_true(parallel_fit$parallel$enabled)
  expect_identical(parallel_fit$parallel$n_workers, 2L)
  expect_identical(parallel_fit$parallel$type, "PSOCK")
  expect_equal(
    summary(parallel_fit)$summary,
    summary(sequential_fit)$summary,
    ignore_attr = TRUE
  )
})

test_that("parameter parallel settings choose platform cluster types", {
  expect_identical(
    exactt:::.resolve_exactt_parallel_cluster_type("PSOCK"),
    "PSOCK"
  )

  if (.Platform$OS.type == "windows") {
    expect_identical(
      exactt:::.resolve_exactt_parallel_cluster_type("auto"),
      "PSOCK"
    )
    expect_error(
      exactt:::.resolve_exactt_parallel_cluster_type("FORK"),
      "not available on Windows"
    )
  } else {
    expect_identical(
      exactt:::.resolve_exactt_parallel_cluster_type("auto"),
      "FORK"
    )
    expect_identical(
      exactt:::.resolve_exactt_parallel_cluster_type("FORK"),
      "FORK"
    )
  }
})

test_that("parameter parallel rejects nested GA parallel requests", {
  control <- exactt_control(
    optimization_params = list(parallel = TRUE)
  )

  expect_error(
    exactt:::.check_exactt_parallel_layers(
      parallel = 2L,
      n_parameters = 2L,
      optimization = "basic",
      control = control
    ),
    "Choose one parallel layer"
  )

  one_worker_control <- exactt_control(
    optimization_params = list(parallel = 1L)
  )
  expect_error(
    exactt:::.check_exactt_parallel_layers(
      parallel = 2L,
      n_parameters = 2L,
      optimization = "basic",
      control = one_worker_control
    ),
    "Choose one parallel layer"
  )

  expect_silent(
    exactt:::.check_exactt_parallel_layers(
      parallel = FALSE,
      n_parameters = 2L,
      optimization = "basic",
      control = control
    )
  )

  serial_controls <- list(
    exactt_control(),
    exactt_control(optimization_params = list(parallel = FALSE)),
    exactt_control(optimization_params = list(parallel = 0L))
  )

  for (serial_control in serial_controls) {
    expect_silent(
      exactt:::.check_exactt_parallel_layers(
        parallel = 2L,
        n_parameters = 2L,
        optimization = "basic",
        control = serial_control
      )
    )
  }
})

test_that("single-parameter driver supports IV endogenous parameters", {
  data <- data.frame(
    y = c(1, 3, 2, 5, 4, 7, 6, 9),
    d = rep(c(0, 1), 4L),
    x = seq(-1, 1, length.out = 8L),
    z = c(0.1, 1.7, 0.3, 1.2, 0.8, 2.2, 1.1, 2.8)
  )
  control <- exactt_control(n_perms = 2L)
  global <- exactt:::.global_setup(
    formula = y ~ d + x | z + x,
    data = data,
    parameter = "d",
    n_blocks = 4L,
    n_perms = control$n_perms,
    control = control
  )

  result <- exactt:::.single_parameter(
    global = global,
    parameter = "d",
    alpha = 0.05,
    alternative = "two_sided",
    studentize = FALSE,
    optimization = "none",
    control = control
  )

  expect_identical(result$statistic$type, "quadratic")
  expect_null(result$diagnostics$x1_annihilated)
  expect_equal(nrow(result$diagnostics$z_annihilated), global$n_obs)
  expect_equal(ncol(result$diagnostics$z_annihilated), 1L)
  expect_named(result$pvalue_curve, c("beta0.start", "beta0.end", "pvals"))
})

test_that("IV projects all instruments with the QR that retains a small orbit direction", {
  set.seed(172)
  n <- 16L
  block_mean <- rep(c(1, rep(0, 7)), 2L)
  direction <- c(0, 1, rep(0, 6), 0, -1, rep(0, 6))
  nuisance <- block_mean + 2^-26 * direction
  z1 <- 2 * direction + rnorm(n)
  z2 <- rnorm(n)
  x <- z1 + z2 + rnorm(n)
  data <- data.frame(y = 0.2 * x + rnorm(n), x, nuisance, z1, z2)

  # The block swap negates only the small direction. The rescaled basis spans
  # the same nuisance space and gives an independent, well-conditioned reference.
  instruments <- as.matrix(data[c("z1", "z2")])
  expected <- qr.resid(qr(cbind(1, block_mean, direction)), instruments)
  for (studentize in c(FALSE, TRUE)) {
    fit <- exactt(y ~ x + nuisance | z1 + z2 + nuisance, data, parameter = "x",
                  n_blocks = 2L, optimization = "none", studentize = studentize,
                  control = exactt_control(canonical_ordering = FALSE))
    result <- fit$results$x
    actual <- result$diagnostics$z_annihilated
    expect_equal(unname(actual), unname(expected), tolerance = 1e-7)
    expect_identical(colnames(actual), colnames(instruments))
    expect_identical(result$diagnostics$nuisance_dimension, 3L)
    expect_identical(result$degrees_freedom, n - 3L)
  }
})

test_that("single-parameter driver rejects one-sided IV requests", {
  data <- data.frame(
    y = c(1, 3, 2, 5, 4, 7, 6, 9),
    d = rep(c(0, 1), 4L),
    x = seq(-1, 1, length.out = 8L),
    z = c(0.1, 1.7, 0.3, 1.2, 0.8, 2.2, 1.1, 2.8)
  )
  control <- exactt_control(n_perms = 2L)
  global <- exactt:::.global_setup(
    formula = y ~ d + x | z + x,
    data = data,
    parameter = "d",
    n_blocks = 4L,
    n_perms = control$n_perms,
    control = control
  )

  expect_error(
    exactt:::.single_parameter(
      global = global,
      parameter = "d",
      alpha = 0.05,
      alternative = "less",
      studentize = FALSE,
      optimization = "none",
      control = control
    ),
    "supports only `alternative = \"two_sided\"`"
  )
})

test_that("the annihilation engine assembles and factors GX2 once for OLS and IV", {
  set.seed(182L)
  data <- data.frame(y = rnorm(24L), x = rnorm(24L), w = rnorm(24L), z = rnorm(24L))
  count <- c(builds = 0L, factors = 0L)
  assemble <- exactt:::.assemble_permuted_columns
  factor <- exactt:::.comparison_design_projector
  local_mocked_bindings(
    .assemble_permuted_columns = function(...) {
      count[["builds"]] <<- count[["builds"]] + 1L
      assemble(...)
    },
    .comparison_design_projector = function(...) {
      count[["factors"]] <<- count[["factors"]] + 1L
      factor(...)
    },
    .package = "exactt"
  )
  # No GA, studentizer, or certifiable integer or row-class fixture here.
  for (formula in list(y ~ x + w, y ~ x + w | z + w)) {
    count[] <- 0L
    fit <- exactt(formula, data, parameter = "x", n_blocks = 3L,
      optimization = "none", studentize = FALSE)
    expect_identical(count, c(builds = 1L, factors = 1L))
    expect_true(is.finite(fit$results$x$p_value))
  }
})
