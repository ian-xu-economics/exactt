# Two strata with twelve observations each and a binary regressor.
.synchronized_default_data <- function() {
  data.frame(
    y = c(2, 6, 1, 7, 3, 9, 5, 0, 8, 4, 11, 10,
          6, 3, 9, 2, 8, 1, 11, 5, 10, 4, 7, 0),
    d = rep(c(0, 1, 0, 0, 1, 1, 0, 1, 1, 0, 0, 1), 2L),
    school = rep(c("a", "b"), each = 12L)
  )
}

test_that("equal block counts default to synchronized permutations in both groups", {
  data <- .synchronized_default_data()
  for (group in c("non_overlapping", "cyclic")) {
    arguments <- list(
      formula = y ~ d + school,
      data = data,
      parameter = "d",
      block_config = data.frame(school = c("a", "b"), n_blocks = 3L),
      permutation_group = group,
      studentize = FALSE,
      optimization = "none",
      control = exactt_control(
        canonical_ordering = FALSE,
        permutation_algorithm = "heap",
        return_permutation_matrices = TRUE
      )
    )
    default <- do.call(exactt, arguments)
    synchronized <- do.call(exactt, c(arguments, list(stratum_coupling = "synchronized")))
    independent <- do.call(exactt, c(arguments, list(stratum_coupling = "unsynchronized")))
    result <- default$results$d
    structure <- result$diagnostics$permutation_structure
    indices <- structure$permutation_indices
    local_count <- if (group == "cyclic") 3L else 6L

    expect_identical(default$stratum_coupling, "synchronized")
    expect_identical(structure$requested_stratum_coupling, "synchronized")
    expect_identical(structure$effective_stratum_coupling, "synchronized")
    expect_identical(result, synchronized$results$d)
    expect_identical(structure$n_perms, local_count)
    expect_equal(structure$total_n_perms, local_count)
    expect_identical(indices[1:12, ], indices[13:24, ] - 12L)
    expect_identical(indices[, 1L], 1:24)
    expect_identical(structure$stratum_summary$n_blocks, c(3L, 3L))

    independent_structure <- independent$results$d$diagnostics$permutation_structure
    independent_indices <- independent_structure$permutation_indices
    expect_identical(independent$stratum_coupling, "unsynchronized")
    expect_identical(independent_structure$n_perms, as.integer(local_count^2L))
    expect_equal(independent_structure$total_n_perms, local_count^2L)
    expect_true(any(independent_indices[1:12, ] != independent_indices[13:24, ] - 12L))
    expect_identical(independent_structure$stratum_summary$n_blocks, c(3L, 3L))
  }
})

test_that("unequal block counts default to independent permutations in both groups", {
  data <- .synchronized_default_data()
  arguments <- list(
    formula = y ~ d + school, data = data, parameter = "d",
    block_config = data.frame(school = c("a", "b"), n_blocks = c(2L, 3L)),
    studentize = FALSE, optimization = "none",
    control = exactt_control(canonical_ordering = FALSE,
                             return_permutation_matrices = TRUE)
  )
  for (group in c("non_overlapping", "cyclic")) {
    arguments$permutation_group <- group
    default <- do.call(exactt, arguments)
    forwarded <- do.call(exactt, c(arguments, list(stratum_coupling = NULL)))
    independent <- do.call(exactt, c(arguments, list(stratum_coupling = "unsynchronized")))
    structure <- default$results$d$diagnostics$permutation_structure
    expected_count <- if (group == "cyclic") 6L else 12L

    expect_identical(default$stratum_coupling, "unsynchronized")
    expect_identical(structure$requested_stratum_coupling, "unsynchronized")
    expect_identical(structure$effective_stratum_coupling, "unsynchronized")
    expect_identical(structure$stratum_summary$n_blocks, c(2L, 3L))
    expect_identical(structure$n_perms, expected_count)
    expect_equal(structure$total_n_perms, expected_count)
    expect_identical(forwarded$results$d, default$results$d)
    expect_identical(default$results$d, independent$results$d)
    expect_error(do.call(exactt, c(arguments, list(stratum_coupling = "synchronized"))),
                 "same.*n_blocks")
  }
})

test_that("default coupling follows each parameter's block configuration", {
  data <- .synchronized_default_data()
  data$x <- seq_len(nrow(data))
  fit <- exactt(
    y ~ d + x + school, data, parameter = c("d", "x"),
    block_config = list(
      x = data.frame(n_observations = c(12L, 12L), n_blocks = c(2L, 3L)),
      d = data.frame(school = c("a", "b"), n_blocks = 3L)
    ),
    studentize = FALSE, optimization = "none",
    control = exactt_control(canonical_ordering = FALSE)
  )
  d <- fit$results$d$diagnostics$permutation_structure
  x <- fit$results$x$diagnostics$permutation_structure
  expect_identical(fit$stratum_coupling, c(d = "synchronized", x = "unsynchronized"))
  expect_identical(d$effective_stratum_coupling, "synchronized")
  expect_identical(d$n_perms, 6L)
  expect_identical(x$effective_stratum_coupling, "unsynchronized")
  expect_identical(x$n_perms, 12L)
})

test_that("equal block counts still require equal synchronized permutation budgets", {
  config <- data.frame(school = c("a", "b"), n_blocks = 3L, n_perms = c(2L, 3L))
  expect_error(exactt(y ~ d + school, .synchronized_default_data(), parameter = "d",
                     block_config = config, studentize = FALSE, optimization = "none"),
               "same.*n_perms")
})

test_that("unstratified defaults retain their scheduled blocks and full action count", {
  data <- .synchronized_default_data()
  arguments <- list(
    formula = y ~ d, data = data, parameter = "d",
    studentize = FALSE, optimization = "none",
    control = exactt_control(canonical_ordering = FALSE,
                            return_permutation_matrices = TRUE)
  )
  default <- do.call(exactt, arguments)
  independent <- do.call(exactt, c(arguments, list(stratum_coupling = "unsynchronized")))
  expect_identical(default$global$n_blocks, 5L)
  structure <- default$results$d$diagnostics$permutation_structure
  expect_identical(structure$n_perms, 120L)
  expect_identical(structure$effective_stratum_coupling, "unstratified")
  expect_identical(default$results$d$pvalue_curve, independent$results$d$pvalue_curve)
  expect_identical(default$results$d$confidence_interval, independent$results$d$confidence_interval)
  expect_identical(structure$permutation_indices,
                   independent$results$d$diagnostics$permutation_structure$permutation_indices)
})

test_that("automatic block-count thresholds are unchanged by the coupling default", {
  thresholds <- c(400L, 1000L, 1850L, 3000L, 4500L, 6000L)
  expected_at <- 6L:11L
  for (model_columns in c(0L, 1L, 4L)) {
    sizes <- thresholds * if (model_columns == 4L) 2L else 1L
    at <- vapply(sizes, function(n) {
      exactt:::.resolve_global_n_blocks(NULL, n, model_columns)
    }, integer(1L))
    below <- vapply(sizes - 1L, function(n) {
      exactt:::.resolve_global_n_blocks(NULL, n, model_columns)
    }, integer(1L))
    expect_identical(at, expected_at)
    expect_identical(below, expected_at - 1L)
  }
  expect_identical(exactt:::.resolve_global_n_blocks(3L, 9000L, 4L), 3L)
})
