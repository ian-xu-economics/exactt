test_that("certified randomized counts retain permanent ties and simultaneous crossings", {
  # Identity and one other score coincide. Two further scores cross the
  # identity in opposite directions at zero.
  for (alternative in c("greater", "less")) {
    curve <- .build_certified_affine_curve(c(0, 0, 0, 0), c(0, 0, 1, -1),
                                          0, alternative, randomized = TRUE)
    cells <- attr(curve, "randomization_counts")
    expect_equal(cells$beta0.start, c(-Inf, 0, 0))
    expect_equal(cells$beta0.end, c(0, 0, Inf))
    expect_equal(cells$n_greater, c(1, 0, 1))
    expect_equal(cells$n_equal, c(2, 4, 2))
  }
  identity <- .build_certified_affine_curve(2, 1, 0, "greater", randomized = TRUE)
  expect_identical(attr(identity, "randomization_action_count"), 1L)
  cells <- attr(identity, "randomization_counts")
  expect_equal(cells$n_greater, 0)
  expect_equal(cells$n_equal, 1)
  curve <- .build_certified_affine_curve(c(-2147483647L, 2147483647L), c(0L, 0L),
                                         0, "greater", randomized = TRUE)
  expect_equal(attr(curve, "randomization_counts")$n_greater, 1)
})

test_that("a touching magnitude score adds a tie invisible to inclusive ranks", {
  curve <- .build_certified_affine_curve(c(0, 0), c(0, 1), 0, "two_sided",
                                         randomized = TRUE)
  expect_equal(curve$pvals, 1)
  cells <- attr(curve, "randomization_counts")
  expect_equal(cells$beta0.start, c(-Inf, 0, 0))
  expect_equal(cells$n_greater, c(1, 0, 1))
  expect_equal(cells$n_equal, c(1, 2, 1))
})

test_that("strict certified counts distinguish exact and rounded crossings", {
  for (slope in c(2, 3)) {
    curve <- .build_certified_affine_curve(c(1, 0), c(0, slope), 0, "greater",
                                           randomized = TRUE)
    cells <- attr(curve, "randomization_counts")
    # The double 1/3 lies below the exact crossing; 1/2 is exact.
    expect_equal(cells$beta0.start, c(-Inf, 1 / slope, 1 / slope), tolerance = 0)
    expect_equal(cells$n_greater, c(0, 0, 1))
    expect_equal(cells$n_equal, c(1, if (slope == 2) 2 else 1, 1))
  }
  # Two distinct real roots have the same binary64 floor. One of them
  # equals that floor, so this action ties once at the displayed point.
  n <- 2^27
  curve <- .build_certified_affine_curve(c(-1, -(2 * n - 1)), c(1, 2 * n + 1),
                                         0, "two_sided", randomized = TRUE)
  cells <- attr(curve, "randomization_counts")
  expect_equal(cells$beta0.start, c(-Inf, 1 - 1 / n, 1 - 1 / n), tolerance = 0)
  expect_equal(cells$n_greater, c(1, 0, 1))
  expect_equal(cells$n_equal, c(1, 2, 1))
})

test_that("paired certified OLS attributes equality only to exact signed zeros", {
  for (exact in c(TRUE, FALSE)) {
    boundary <- list(floor = if (exact) 0.5 else 1 / 3, exact = exact)
    for (alternative in c("less", "greater")) {
      cells <- attr(.paired_ols_curve(boundary, alternative, randomized = TRUE),
                    "randomization_counts")
      left <- as.integer(alternative == "less")
      expect_equal(cells$n_greater, c(left, if (exact) 0 else left, 1 - left))
      expect_equal(cells$n_equal, c(1, if (exact) 2 else 1, 1))
    }
    curve <- .paired_ols_curve(boundary, "two_sided", randomized = TRUE)
    expect_identical(attr(curve, "randomization_action_count"), 2L)
    cells <- attr(curve, "randomization_counts")
    expect_equal(cells$n_greater, 0)
    expect_equal(cells$n_equal, 2)
  }
})
