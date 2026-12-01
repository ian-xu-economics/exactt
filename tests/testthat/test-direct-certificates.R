test_that("symmetry probes fully verify survivors in the requested column order", {
  for (n in c(64L, 65L)) {
    rows <- seq_len(n)
    values <- as.numeric(rows)
    values[3L] <- values[2L]
    # Rows 2 through 4 fall between probe rows. Swapping equal values is a
    # genuine match; swapping unequal values there passes only the probe.
    equal_swap <- hidden_mismatch <- probe_mismatch <- rows
    equal_swap[2:3] <- 3:2
    hidden_mismatch[c(2L, 4L)] <- c(4L, 2L)
    probe_mismatch[1:2] <- 2:1
    indices <- cbind(rows, hidden_mismatch, equal_swap, probe_mismatch)
    match_columns <- function(columns) {
      exactt:::.comparison_matching_columns(values, values, indices, columns)
    }
    expect_identical(match_columns(c(3L, 4L, 2L, 1L)), c(TRUE, FALSE, FALSE, TRUE))
    expect_identical(match_columns(2L), FALSE)
    expect_identical(match_columns(integer()), logical())
  }
})

test_that("impossible block dimensions skip exact arithmetic entirely", {
  testthat::local_mocked_bindings(
    .comparison_double_residues = function(...) stop("Unexpected exact arithmetic"),
    .package = "exactt"
  )
  inputs <- list(
    permutation_group = "non_overlapping", effective_stratum_coupling = "unstratified",
    stratum_structures = list(list(n_blocks = 3L, block_size = 3L, row_index = 1:9))
  )
  empty <- list(blocks = list(), all = FALSE)
  expect_identical(exactt:::.comparison_block_certificates(inputs, matrix(0, 9, 1)),
                   empty)
  expect_identical(exactt:::.comparison_block_certificates(inputs, matrix(0, 9, 0)),
                   empty)

  # Each stratum could qualify on its own, but synchronized actions require
  # four independent directions while this design provides at most two.
  inputs$effective_stratum_coupling <- "synchronized"
  inputs$stratum_structures <- list(
    list(n_blocks = 3L, block_size = 2L, row_index = 1:6),
    list(n_blocks = 3L, block_size = 2L, row_index = 7:12)
  )
  expect_identical(exactt:::.comparison_block_certificates(inputs, matrix(0, 12, 1)),
                   empty)
})

test_that("eligible independent strata still certify when other strata cannot", {
  original_rank <- exactt:::.comparison_modular_rank
  checked_rows <- integer(0L)
  testthat::local_mocked_bindings(
    .comparison_modular_rank = function(x, prime) {
      checked_rows <<- c(checked_rows, nrow(x))
      original_rank(x, prime)
    },
    .package = "exactt"
  )
  inputs <- list(
    permutation_group = "non_overlapping", effective_stratum_coupling = "unsynchronized",
    stratum_structures = list(
      list(n_blocks = 2L, block_size = 1L, row_index = 1:2),
      list(n_blocks = 2L, block_size = 3L, row_index = 3:8)
    )
  )
  result <- exactt:::.comparison_block_certificates(
    inputs, matrix(c(0, 1, rep(0, 6L)), ncol = 1L)
  )
  expect_identical(result$blocks, list(matrix(1:2, ncol = 2L)))
  expect_false(result$all)
  expect_identical(checked_rows, 1L)
})

test_that("exactly enough contrast columns remain eligible", {
  inputs <- list(
    permutation_group = "non_overlapping", effective_stratum_coupling = "unstratified",
    stratum_structures = list(list(n_blocks = 3L, block_size = 2L, row_index = 1:6))
  )
  result <- exactt:::.comparison_block_certificates(
    inputs, matrix(c(0, 0, 1, 0, 0, 1), ncol = 1L)
  )
  expect_true(result$all)
  expect_identical(result$blocks, list(matrix(1:6, ncol = 3L)))
})
