# Compare the labels with the definition gX1 = X1, checking all ordered rows.
.expect_fixed_x1_actions <- function(x, blocks, indices, n_fixed) {
  expected <- vapply(seq_len(ncol(indices)), function(g) {
    all(x[indices[, g]] == x)
  }, logical(1L))
  expect_equal(sum(expected), n_fixed)
  expect_identical(exactt:::.fixed_block_actions(x, blocks, indices), expected)
}

test_that("block labels respect stratum coupling and fixed remainder rows", {
  # The two strata occupy interleaved rows, have unequal block sizes and
  # each has one fixed remainder. Only blocks 1 and 2 match in stratum 1,
  # while only blocks 2 and 3 match in stratum 2.
  blocks <- list(matrix(seq(1L, 11L, 2L), nrow = 2L),
                 matrix(c(seq(2L, 12L, 2L), 13:15), nrow = 3L))
  fixed_rows <- c(16L, 17L)
  x <- numeric(17L)
  x[as.vector(blocks[[1L]])] <- c(1, 2, 1, 2, 0, 2)
  x[as.vector(blocks[[2L]])] <- c(7, 8, 9, 3, 8, 9, 3, 8, 9)
  x[fixed_rows] <- c(-100, 100)
  actions <- exactt:::.generate_block_permutation_indices_heap(3L)
  local_indices <- lapply(seq_along(blocks), function(j) {
    rbind(exactt:::.make_permutation_indices(blocks[[j]], actions), fixed_rows[j])
  })
  independent <- exactt:::.stitch_unsynchronized_stratum_permutation_indices(
    local_indices, length(x))$permutation_indices
  synchronized <- exactt:::.stitch_synchronized_stratum_permutation_indices(
    local_indices, length(x))$permutation_indices
  combined_blocks <- list(do.call(rbind, blocks))
  .expect_fixed_x1_actions(x, blocks, independent, 4L)
  .expect_fixed_x1_actions(x, combined_blocks, synchronized, 1L)

  # Now both strata allow the same swap.
  x[blocks[[2L]][, 1L]] <- x[blocks[[2L]][, 2L]]
  x[blocks[[2L]][, 3L]] <- c(7, 8, 9)
  .expect_fixed_x1_actions(x, combined_blocks, synchronized, 2L)

  # A stratum with no interchangeable X1 profiles can stay fixed while
  # independently permuted identical profiles in the other stratum move.
  x[as.vector(blocks[[1L]])] <- 1:6
  x[as.vector(blocks[[2L]])] <- rep(c(7, 8, 9), 3L)
  .expect_fixed_x1_actions(x, blocks, independent, 6L)
})

test_that("block labels distinguish a last-position change of one double", {
  blocks <- matrix(seq_len(210L), ncol = 3L)
  x <- matrix(rep(1, length(blocks)))
  x[blocks[70L, 3L]] <- 1 + .Machine$double.eps
  indices <- exactt:::.make_permutation_indices(blocks,
    exactt:::.generate_block_permutation_indices_heap(3L))
  .expect_fixed_x1_actions(x, list(blocks), indices, 2L)

  # A sampled set need only include the requested columns in their supplied order.
  sampled <- indices[, c(1L, 5L, 2L), drop = FALSE]
  .expect_fixed_x1_actions(x, list(blocks), sampled, 2L)
  .expect_fixed_x1_actions(x, list(blocks), indices[, 1L, drop = FALSE], 1L)
})

test_that("one-row blocks with distinct profiles admit only the identity", {
  blocks <- matrix(1:3, nrow = 1L)
  x <- c(0, 1, 2)
  indices <- exactt:::.make_permutation_indices(blocks,
    exactt:::.generate_block_permutation_indices_heap(3L))
  .expect_fixed_x1_actions(x, list(blocks), indices, 1L)
  expect_null(exactt:::.fixed_block_actions(x, list(), indices[, 1L, drop = FALSE]))
})
