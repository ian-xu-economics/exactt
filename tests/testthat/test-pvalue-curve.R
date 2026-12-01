test_that("one-sided p-value regions match line comparison geometry", {
  statistic <- list(
    type = "line",
    b = c(0, 1),
    m = c(1, 0)
  )

  less_curve <- exactt:::.build_pvalue_curve(
    statistic = statistic,
    alternative = "less"
  )
  greater_curve <- exactt:::.build_pvalue_curve(
    statistic = statistic,
    alternative = "greater"
  )

  expect_equal(
    less_curve,
    data.frame(
      beta0.start = c(-Inf, 1),
      beta0.end = c(1, Inf),
      pvals = c(0.5, 1)
    )
  )
  expect_equal(
    greater_curve,
    data.frame(
      beta0.start = c(-Inf, 1),
      beta0.end = c(1, Inf),
      pvals = c(1, 0.5)
    )
  )
})

test_that("absolute line intersections support two-sided p-values", {
  statistic <- list(
    type = "line",
    b = c(0, 1),
    m = c(1, 1)
  )

  curve <- exactt:::.build_pvalue_curve(
    statistic = statistic,
    alternative = "two_sided"
  )

  expect_equal(
    curve,
    data.frame(
      beta0.start = c(-Inf, -0.5),
      beta0.end = c(-0.5, Inf),
      pvals = c(0.5, 1)
    )
  )
})

test_that("p-value curve removes degenerate regions", {
  statistic <- list(
    type = "line",
    b = c(0, 0),
    m = c(1, 2)
  )

  curve <- exactt:::.build_pvalue_curve(
    statistic = statistic,
    alternative = "less"
  )

  expect_equal(nrow(curve), 2L)
  expect_false(any(curve$beta0.start == curve$beta0.end))
})

test_that("one-sided p-value regions do not double-count same-slope lines", {
  identical_statistic <- list(
    type = "line",
    b = c(2.5, 2.5),
    m = c(-1.5, -1.5)
  )
  dominated_statistic <- list(
    type = "line",
    b = c(2.5, 3),
    m = c(-1.5, -1.5)
  )

  identical_curve <- exactt:::.build_pvalue_curve(
    statistic = identical_statistic,
    alternative = "less"
  )
  dominated_curve <- exactt:::.build_pvalue_curve(
    statistic = dominated_statistic,
    alternative = "less"
  )

  expect_equal(identical_curve$pvals, 1)
  expect_equal(dominated_curve$pvals, 0.5)
  expect_true(all(identical_curve$pvals <= 1))
  expect_true(all(dominated_curve$pvals <= 1))
})

test_that("p-value curve consumes statistic engine line objects", {
  y <- matrix(c(1, 3, 2, 5), ncol = 1L)
  X1 <- matrix(c(0, 1, 0, 1), ncol = 1L)
  X2 <- matrix(numeric(0L), nrow = 4L, ncol = 0L)
  x1_annihilated <- matrix(c(-0.5, 0.5, -0.5, 0.5), ncol = 1L)
  permutation_indices <- matrix(
    c(1L, 2L, 3L, 4L, 3L, 4L, 1L, 2L),
    nrow = 4L
  )

  statistic <- exactt:::.compute_statistic_engine(
    y = y,
    X1 = X1,
    X2 = X2,
    permutation_indices = permutation_indices,
    basis_indices = permutation_indices,
    x1_annihilated = x1_annihilated,
    studentize = FALSE,
    denominator = "pivotal",
    alternative = "two_sided",
    control = exactt_control()
  )
  curve <- exactt:::.build_pvalue_curve(
    statistic = statistic,
    alternative = "two_sided"
  )

  expect_named(curve, c("beta0.start", "beta0.end", "pvals"))
  expect_true(all(curve$pvals >= 0 & curve$pvals <= 1))
  expect_equal(curve$beta0.start[[1L]], -Inf)
  expect_equal(curve$beta0.end[[nrow(curve)]], Inf)
})

test_that("rational p-value curves use interval representatives", {
  statistic <- direct_rational_fixture(
    numerator = data.frame(
      m = c(1, 0),
      b = c(0, 1),
      check.names = FALSE
    ),
    denominator = matrix(
      c(1, 0, 0, 1, 0, 0),
      nrow = 3L
    )
  )

  curve <- exactt:::.build_pvalue_curve(
    statistic = statistic,
    alternative = "less"
  )

  expect_equal(
    curve,
    data.frame(
      beta0.start = c(-Inf, 1),
      beta0.end = c(1, Inf),
      pvals = c(0.5, 1)
    )
  )
})

test_that("rational p-value curves support beta-dependent denominators", {
  statistic <- direct_rational_fixture(
    numerator = data.frame(
      m = c(1, 0),
      b = c(0, 1),
      check.names = FALSE
    ),
    denominator = matrix(
      c(1, 0, 0, 1, 0, 1),
      nrow = 3L
    )
  )

  curve <- exactt:::.build_pvalue_curve(
    statistic = statistic,
    alternative = "two_sided"
  )
  expected_root <- sqrt((sqrt(5) - 1) / 2)

  expect_equal(curve$beta0.start, c(-Inf, -expected_root, expected_root))
  expect_equal(curve$beta0.end, c(-expected_root, expected_root, Inf))
  expect_equal(curve$pvals, c(0.5, 1, 0.5))
})

test_that("quadratic p-value curves use event sweeps", {
  statistic <- list(
    type = "quadratic",
    a = c(0, 1),
    b = c(0, 0),
    c = c(0, -1),
    root_tolerance = 1e-8
  )

  curve <- exactt:::.build_pvalue_curve(
    statistic = statistic,
    alternative = "two_sided"
  )

  expect_equal(
    curve,
    data.frame(
      beta0.start = c(-Inf, -1, 1),
      beta0.end = c(-1, 1, Inf),
      pvals = c(1, 0.5, 1)
    )
  )
})

test_that("quadratic p-value curves preserve double-root singleton ties", {
  statistic <- list(
    type = "quadratic",
    a = c(0, -1),
    b = c(0, 0),
    c = c(0, 0),
    root_tolerance = 1e-8
  )

  curve <- exactt:::.build_pvalue_curve(
    statistic = statistic,
    alternative = "two_sided"
  )

  expect_equal(
    curve,
    data.frame(
      beta0.start = c(-Inf, 0, 0),
      beta0.end = c(0, 0, Inf),
      pvals = c(0.5, 1, 0.5)
    )
  )
})

test_that("p-value curve rejects malformed statistic objects", {
  expect_error(
    exactt:::.check_rational_statistic(list(type = "rational")),
    "`statistic\\$numerator`"
  )

  expect_error(
    exactt:::.build_pvalue_curve(
      statistic = list(type = "line", b = c(1, Inf), m = c(1, 2)),
      alternative = "less"
    ),
    "`statistic\\$b` and `statistic\\$m`"
  )
})
