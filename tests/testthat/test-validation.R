test_that("scalar numeric validation supports inclusive lower bounds", {
  expect_silent(
    exactt:::.check_scalar_numeric(0, "x", lower = 0)
  )
  expect_silent(
    exactt:::.check_scalar_numeric(0.5, "x", lower = 0)
  )
  expect_error(
    exactt:::.check_scalar_numeric(-0.1, "x", lower = 0),
    "`x` must be a single finite numeric scalar greater than or equal to 0"
  )
})

test_that("scalar numeric validation supports strict lower bounds", {
  expect_silent(
    exactt:::.check_scalar_numeric(0.5, "x", lower = 0, lower_inclusive = FALSE)
  )
  expect_error(
    exactt:::.check_scalar_numeric(0, "x", lower = 0, lower_inclusive = FALSE),
    "`x` must be a single finite numeric scalar greater than 0"
  )
})

test_that("scalar numeric validation supports upper bounds", {
  expect_silent(
    exactt:::.check_scalar_numeric(1, "x", upper = 1)
  )
  expect_error(
    exactt:::.check_scalar_numeric(1, "x", upper = 1, upper_inclusive = FALSE),
    "`x` must be a single finite numeric scalar less than 1"
  )
  expect_error(
    exactt:::.check_scalar_numeric(
      1,
      "x",
      lower = 0,
      upper = 1,
      upper_inclusive = FALSE
    ),
    paste(
      "`x` must be a single finite numeric scalar greater than or equal to 0",
      "and less than 1"
    )
  )
})

test_that("scalar numeric validation rejects non-scalar and non-finite values", {
  expect_error(
    exactt:::.check_scalar_numeric(c(1, 2), "x"),
    "`x` must be a single finite numeric scalar"
  )
  expect_error(
    exactt:::.check_scalar_numeric(NA_real_, "x"),
    "`x` must be a single finite numeric scalar"
  )
  expect_error(
    exactt:::.check_scalar_numeric(Inf, "x"),
    "`x` must be a single finite numeric scalar"
  )
  expect_error(
    exactt:::.check_scalar_numeric("1", "x"),
    "`x` must be a single finite numeric scalar"
  )
})

test_that("exactt input validation returns normalized inputs", {
  data <- data.frame(
    y = c(1, 2, 4, 8),
    d = c(0, 1, 0, 1),
    school = c("a", "a", "b", "b")
  )
  control <- exactt_control(n_perms = 7L)

  inputs <- exactt:::.validate_exactt_inputs(
    formula = y ~ d,
    data = data,
    parameter = c("d", "d"),
    alpha = 0.05,
    alternative = "less",
    n_blocks = 2,
    studentize = TRUE,
    optimization = "none",
    control = control
  )

  expect_identical(inputs$parameter, "d")
  expect_identical(inputs$n_blocks, 2L)
  expect_null(inputs$block_config)
  expect_identical(inputs$permutation_group, "non_overlapping")
  expect_null(inputs$stratum_coupling)
  expect_identical(inputs$n_perms, 7L)
  expect_identical(inputs$alternative, "less")
  expect_identical(inputs$optimization, "none")
  expect_identical(inputs$parallel, FALSE)
})

test_that("exactt input validation handles synchronized and precomputed requests", {
  data <- data.frame(y = 1:4, d = c(0, 1, 0, 1))
  synchronized <- exactt:::.validate_exactt_inputs(
    formula = y ~ d,
    data = data,
    parameter = "d",
    alpha = 0.05,
    alternative = "two_sided",
    n_blocks = 2L,
    stratum_coupling = "synchronized",
    studentize = TRUE,
    optimization = "none",
    control = exactt_control()
  )
  expect_identical(synchronized$stratum_coupling, "synchronized")

  indices <- matrix(seq_len(4L), ncol = 1L)
  precomputed_control <- exactt_control(
    permutation_indices = indices,
    basis_indices = indices
  )
  precomputed <- exactt:::.validate_exactt_inputs(
    formula = y ~ d,
    data = data,
    parameter = "d",
    alpha = 0.05,
    alternative = "two_sided",
    n_blocks = NULL,
    stratum_coupling = "synchronized",
    studentize = TRUE,
    optimization = "none",
    control = precomputed_control
  )
  expect_identical(precomputed$stratum_coupling, "synchronized")
})

test_that("exactt input validation normalizes nondefault group requests", {
  data <- data.frame(y = 1:4, d = c(0, 0, 1, 1))
  for (permutation_group in
       "cyclic") {
    inputs <- exactt:::.validate_exactt_inputs(
      formula = y ~ d,
      data = data,
      parameter = "d",
      alpha = 0.05,
      alternative = "two_sided",
      n_blocks = NULL,
      permutation_group = permutation_group,
      stratum_coupling = "unsynchronized",
      studentize = TRUE,
      optimization = "none",
      control = exactt_control()
    )

    expect_identical(inputs$permutation_group, permutation_group)
    expect_identical(inputs$stratum_coupling, "unsynchronized")
  }

  indices <- matrix(seq_len(4L), ncol = 1L)
  for (permutation_group in
       "cyclic") {
    precomputed <- exactt:::.validate_exactt_inputs(
      formula = y ~ d,
      data = data,
      parameter = "d",
      alpha = 0.05,
      alternative = "two_sided",
      n_blocks = NULL,
      permutation_group = permutation_group,
      studentize = TRUE,
      optimization = "none",
      control = exactt_control(
        permutation_indices = indices,
        basis_indices = indices
      )
    )
    expect_identical(precomputed$permutation_group, permutation_group)
  }
})

test_that("retired permutation groups are rejected", {
  for (permutation_group in c("global_cyclic", "symmetric")) {
    expect_error(
      exactt(
        y ~ d,
        data = data.frame(y = 1:4, d = c(0, 0, 1, 1)),
        parameter = "d",
        n_blocks = 2L,
        permutation_group = permutation_group,
        optimization = "none",
        studentize = FALSE
      ),
      "'arg' should be one of"
    )
  }
})

test_that("exactt input validation accepts block_config shapes", {
  data <- data.frame(y = 1:4, d = c(0, 1, 0, 1))
  control <- exactt_control()
  block_config <- data.frame(stratum = c("a", "b"), n_blocks = c(2L, 3L))
  list_block_config <- list(
    d = data.frame(stratum = c("a", "b"), n_blocks = c(2L, 3L))
  )
  abstract_block_config <- data.frame(
    n_observations = c(2L, 2L),
    n_blocks = c(2L, 2L)
  )

  data_frame_inputs <- exactt:::.validate_exactt_inputs(
    formula = y ~ d,
    data = data,
    parameter = "d",
    alpha = 0.05,
    alternative = "two_sided",
    n_blocks = 2L,
    block_config = block_config,
    studentize = TRUE,
    optimization = "none",
    control = control
  )
  list_inputs <- exactt:::.validate_exactt_inputs(
    formula = y ~ d,
    data = data,
    parameter = "d",
    alpha = 0.05,
    alternative = "two_sided",
    n_blocks = 2L,
    block_config = list_block_config,
    studentize = TRUE,
    optimization = "none",
    control = control
  )
  abstract_inputs <- exactt:::.validate_exactt_inputs(
    formula = y ~ d,
    data = data,
    parameter = "d",
    alpha = 0.05,
    alternative = "two_sided",
    n_blocks = 2L,
    block_config = abstract_block_config,
    studentize = TRUE,
    optimization = "none",
    control = control
  )

  expect_identical(data_frame_inputs$block_config, block_config)
  expect_identical(list_inputs$block_config, list_block_config)
  expect_identical(abstract_inputs$block_config, abstract_block_config)
})

test_that("exactt input validation rejects invalid block_config shapes", {
  data <- data.frame(y = 1:4, d = c(0, 1, 0, 1))
  control <- exactt_control()
  validate <- function(block_config) {
    exactt:::.validate_exactt_inputs(
      formula = y ~ d,
      data = data,
      parameter = "d",
      alpha = 0.05,
      alternative = "two_sided",
      n_blocks = 2L,
      block_config = block_config,
      studentize = TRUE,
      optimization = "none",
      control = control
    )
  }

  expect_error(
    validate(data.frame(stratum = "a", n_blocks = 2L,
                        permutation_algorithm = "heap")),
    "`permutation_algorithm` must be set once in `exactt_control\\(\\)`"
  )
  expect_error(
    validate(list(n_blocks = 2L)),
    "Every `block_config` list element must be a data.frame"
  )
  expect_error(
    validate(list(data.frame(n_blocks = 2L))),
    "`block_config` list names must be non-empty"
  )
  expect_error(
    validate(list(d = data.frame(n_blocks = 2L),
                  d = data.frame(n_blocks = 2L))),
    "`block_config` list names must be non-empty"
  )
  expect_error(
    validate(data.frame(stratum = "a")),
    "`block_config` must contain a column named `n_blocks`"
  )
  expect_error(
    validate(data.frame(n_blocks = c(1L, NA_integer_))),
    "`block_config\\$n_blocks` must contain positive integers"
  )
  expect_error(
    validate(data.frame(n_blocks = c(1L, 1.5))),
    "`block_config\\$n_blocks` must contain positive integers"
  )
  expect_error(
    validate(data.frame(
      n_observations = c(2L, NA_integer_),
      n_blocks = c(1L, 1L)
    )),
    "`block_config\\$n_observations` must contain positive integers"
  )
  expect_error(
    validate(data.frame(
      school = c("a", "b"),
      n_observations = c(2L, 2L),
      n_blocks = c(1L, 1L)
    )),
    "may contain only `n_observations` and `n_blocks`"
  )
  expect_error(
    validate(data.frame(
      n_observations = c(2L, 2L),
      n_blocks = c(3L, 1L)
    )),
    "`n_blocks` must be less than or equal to"
  )
})

test_that("abstract block_config currently requires non-overlapping groups", {
  data <- data.frame(y = 1:4, d = c(0, 0, 1, 1))
  block_config <- data.frame(
    n_observations = c(2L, 2L),
    n_blocks = c(2L, 2L)
  )

  expect_error(
    exactt:::.validate_exactt_inputs(
      formula = y ~ d,
      data = data,
      parameter = "d",
      alpha = 0.05,
      alternative = "two_sided",
      n_blocks = 2L,
      block_config = block_config,
      permutation_group = "cyclic",
      studentize = TRUE,
      optimization = "none",
      control = exactt_control()
    ),
    "can currently only be used"
  )
})

test_that("exactt input validation preserves default n_perms", {
  data <- data.frame(y = 1:4, d = c(0, 1, 0, 1))
  control <- exactt_control()

  inputs <- exactt:::.validate_exactt_inputs(
    formula = y ~ d,
    data = data,
    parameter = "d",
    alpha = 0.05,
    alternative = "two_sided",
    n_blocks = 2L,
    studentize = TRUE,
    optimization = "none",
    control = control
  )

  expect_null(inputs$n_perms)
})

test_that("exactt input validation allows omitted or NULL data", {
  control <- exactt_control()

  omitted <- exactt:::.validate_exactt_inputs(
    formula = y ~ d,
    data = NULL,
    parameter = "d",
    alpha = 0.05,
    alternative = "two_sided",
    n_blocks = 2L,
    studentize = TRUE,
    optimization = "none",
    control = control,
    data_missing = TRUE
  )
  explicit_null <- exactt:::.validate_exactt_inputs(
    formula = y ~ d,
    data = NULL,
    parameter = "d",
    alpha = 0.05,
    alternative = "two_sided",
    n_blocks = 2L,
    studentize = TRUE,
    optimization = "none",
    control = control
  )

  expect_null(omitted$data)
  expect_null(explicit_null$data)
})

test_that("exactt input validation allows omitted or NULL parameter", {
  data <- data.frame(y = 1:4, d = c(0, 1, 0, 1))
  control <- exactt_control(n_perms = 3L)

  omitted <- exactt:::.validate_exactt_inputs(
    formula = y ~ d,
    data = data,
    parameter = NULL,
    alpha = 0.05,
    alternative = "two_sided",
    n_blocks = 1L,
    studentize = TRUE,
    optimization = "none",
    control = control,
    parameter_missing = TRUE
  )
  explicit_null <- exactt:::.validate_exactt_inputs(
    formula = y ~ d,
    data = data,
    parameter = NULL,
    alpha = 0.05,
    alternative = "two_sided",
    n_blocks = 1L,
    studentize = TRUE,
    optimization = "none",
    control = control
  )

  expect_null(omitted$parameter)
  expect_null(explicit_null$parameter)
})

test_that("exactt input validation catches missing required inputs", {
  data <- data.frame(y = 1:3, d = c(0, 1, 0))
  control <- exactt_control(n_perms = 3L)

  expect_error(
    exactt:::.validate_exactt_inputs(
      formula = NULL,
      data = data,
      parameter = "d",
      alpha = 0.05,
      alternative = "two_sided",
      n_blocks = 1L,
      studentize = TRUE,
      optimization = "basic",
      control = control,
      formula_missing = TRUE
    ),
    "`formula` must be supplied"
  )

  expect_error(
    exactt:::.validate_exactt_inputs(
      formula = y ~ d,
      data = data,
      parameter = "d",
      alpha = 0,
      alternative = "two_sided",
      n_blocks = 1L,
      studentize = TRUE,
      optimization = "basic",
      control = control
    ),
    "`alpha` must be a single finite numeric scalar greater than 0 and less than 1"
  )

  expect_error(
    exactt:::.validate_exactt_inputs(
      formula = y ~ d,
      data = data,
      parameter = integer(0L),
      alpha = 0.05,
      alternative = "two_sided",
      n_blocks = 1L,
      studentize = TRUE,
      optimization = "basic",
      control = control
    ),
    "`parameter` must be NULL or a non-empty character vector"
  )
})

test_that("exactt input validation requires no optimization with precomputed x1", {
  data <- data.frame(y = 1:4, d = c(0, 1, 0, 1))
  control <- exactt_control(
    x1_annihilated = matrix(c(-0.5, 0.5, -0.5, 0.5), ncol = 1L)
  )

  expect_error(
    exactt:::.validate_exactt_inputs(
      formula = y ~ d,
      data = data,
      parameter = "d",
      alpha = 0.05,
      alternative = "two_sided",
      n_blocks = 2L,
      studentize = FALSE,
      optimization = "basic",
      control = control
    ),
    "`optimization` must be \"none\""
  )

  inputs <- exactt:::.validate_exactt_inputs(
    formula = y ~ d,
    data = data,
    parameter = "d",
    alpha = 0.05,
    alternative = "two_sided",
    n_blocks = 2L,
    studentize = FALSE,
    optimization = "none",
    control = control
  )

  expect_identical(inputs$optimization, "none")
})

test_that("supplying numerator weights requires an unstudentized test", {
  data <- data.frame(y = c(1, 2, 4, 8), x = c(0, 1, 0, 1))
  for (rule in c("pivotal", "annihilate_x1", "keep_x1")) {
    control <- exactt_control(x1_annihilated = c(1, 2, -2, -1),
                              denominator = rule)
    expect_error(exactt(y ~ x, data, n_blocks = 2L, optimization = "none",
                        studentize = TRUE, control = control),
                 "Set `studentize = FALSE` when supplying weights", fixed = TRUE)
  }
  # The default studentize = TRUE also reports how to run with supplied weights.
  control <- exactt_control(x1_annihilated = data$x - mean(data$x))
  expect_error(exactt(y ~ x, data, n_blocks = 2L, control = control),
               "Set `studentize = FALSE` when supplying weights", fixed = TRUE)
})

test_that("unstudentized OLS uses the supplied weights in each permutation score", {
  data <- data.frame(y = c(1, 2, 4, 8), x = c(0, 1, 0, 1))
  weights <- c(1, 2, -2, -1)
  swap <- c(3L, 4L, 1L, 2L)
  indices <- cbind(seq_len(4L), swap)
  null_outcome <- data$y - 0.5 * data$x
  expected <- c(sum(weights * null_outcome), sum(weights * null_outcome[swap]))
  fit <- exactt(y ~ x, data, parameter = "x", n_blocks = 2L, studentize = FALSE,
    optimization = "none", alternative = "greater",
    control = exactt_control(x1_annihilated = weights,
      permutation_indices = indices, basis_indices = indices, canonical_ordering = FALSE))
  expect_equal(as.numeric(as.matrix(randomization_distribution(fit, 0.5)$x)), expected)
})

test_that("exactt input validation normalizes parameter parallel settings", {
  expect_identical(
    exactt:::.validate_exactt_parameter_parallel(FALSE),
    FALSE
  )
  expect_identical(
    exactt:::.validate_exactt_parameter_parallel(TRUE),
    TRUE
  )
  expect_identical(
    exactt:::.validate_exactt_parameter_parallel(2),
    2L
  )
  expect_error(
    exactt:::.validate_exactt_parameter_parallel(0),
    "`parallel` must be FALSE, TRUE, a positive integer worker count, or a parallel cluster"
  )
})

test_that("x1_annihilated validation checks user-supplied shape", {
  expect_error(
    exactt:::.validate_x1_annihilated(
      x1_annihilated = matrix(1:4, ncol = 2L),
      X1 = matrix(1:2, ncol = 1L)
    ),
    "`x1_annihilated` must have exactly one column"
  )

  expect_error(
    exactt:::.validate_x1_annihilated(
      x1_annihilated = matrix(1:3, ncol = 1L),
      X1 = matrix(1:2, ncol = 1L)
    ),
    "`x1_annihilated` must have the same number of rows as `X1`"
  )

  expect_error(
    exactt:::.validate_x1_annihilated(
      x1_annihilated = c(1, NA),
      X1 = matrix(1:2, ncol = 1L)
    ),
    "`x1_annihilated` must contain only finite values"
  )

  x1_annihilated <- exactt:::.validate_x1_annihilated(
    x1_annihilated = 1:3,
    X1 = matrix(1:3, ncol = 1L)
  )

  expect_identical(dim(x1_annihilated), c(3L, 1L))
})
