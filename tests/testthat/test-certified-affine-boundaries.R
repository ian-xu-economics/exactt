test_that("adjacent doubles handle signs, zero and exponent boundaries", {
  next_double <- exactt:::.certified_next_double
  smallest <- .Machine$double.xmin * .Machine$double.eps
  expect_identical(next_double(0, 1L), smallest)
  expect_identical(next_double(0, -1L), -smallest)
  expect_identical(next_double(smallest, -1L), 0)
  expect_equal(next_double(1, 1L), 1 + .Machine$double.eps, tolerance = 0)
  expect_equal(next_double(1, -1L), 1 - .Machine$double.eps / 2, tolerance = 0)
  expect_equal(next_double(-1, 1L), -1 + .Machine$double.eps / 2, tolerance = 0)
  expect_identical(next_double(.Machine$double.xmax, 1L), Inf)
  expect_identical(next_double(Inf, -1L), .Machine$double.xmax)
  expect_error(next_double(1, 0L), "Invalid adjacent-double")
})

test_that("a rounded cutoff endpoint is not incorrectly made an inclusive tie", {
  tolerance <- 100 * .Machine$double.eps
  # Exact crossing: (1-tolerance)/5 = 1125899906842599/5629499534213120.
  # The two literals below bracket it in binary64; neither equals the root.
  below <- as.numeric("0x1.99999999998f9p-3")
  above <- as.numeric("0x1.99999999998fap-3")
  expect_identical(exactt:::.certified_next_double(below), above)
  curve <- exactt:::.build_certified_affine_curve(
    c(1, 0), c(0, 5), tolerance, "greater"
  )
  expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(below, above)), c(.5, 1),
               tolerance = 0)
  points <- attr(curve, "boundary_rank_counts")
  expect_equal(points$beta, below, tolerance = 0)
  expect_equal(points$rank, 1)
  interval <- exactt:::.extract_confidence_interval(curve, .5)
  expect_equal(interval$lower_bound, below, tolerance = 0)
  expect_identical(interval$upper_bound, Inf)
})

test_that("two-sided cutoff roots preserve asymmetric finite endpoint closure", {
  below <- as.numeric("0x1.99999999998f9p-3")
  above <- as.numeric("0x1.99999999998fap-3")
  curve <- exactt:::.build_certified_affine_curve(
    c(1, 0), c(0, 5), 100 * .Machine$double.eps, "two_sided"
  )
  expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(-above, -below, below, above)),
               c(1, .5, .5, 1), tolerance = 0)
  intervals <- exactt:::.extract_confidence_interval(curve, .5)
  expect_equal(nrow(intervals), 2L)
  expect_equal(intervals$lower_bound, c(-Inf, below), tolerance = 0)
  expect_equal(intervals$upper_bound, c(-above, Inf), tolerance = 0)
})

test_that("strict certified curves distinguish rational and representable crossings", {
  floor_third <- 1 / 3
  above_third <- exactt:::.certified_next_double(floor_third)
  curve <- exactt:::.build_certified_affine_curve(c(1, 0), c(0, 3), 0, "greater")
  expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(floor_third, above_third)),
               c(.5, 1), tolerance = 0)
  expect_identical(exactt:::.extract_confidence_interval(curve, .5)$lower_bound, floor_third)
  represented <- exactt:::.build_certified_affine_curve(c(1, 0), c(0, 2), 0, "greater")
  expect_equal(exactt:::.evaluate_pvalue_curve(represented, .5), 1, tolerance = 0)
  expect_identical(exactt:::.extract_confidence_interval(represented, .5)$lower_bound, .5)
})

test_that("simultaneous certified events retain exact singletons and empty-grid gaps", {
  singleton <- exactt:::.build_certified_affine_curve(c(0, 0), c(1, 0), 0, "two_sided")
  expect_equal(exactt:::.evaluate_pvalue_curve(singleton, c(-1, 0, 1)), c(.5, 1, .5),
               tolerance = 0)
  interval <- exactt:::.extract_confidence_interval(singleton, .5)
  expect_equal(interval$lower_bound, 0)
  expect_equal(interval$upper_bound, 0)
  # The two rational crossings (n-1)/n and n/(n+1) lie in one binary64 cell.
  # Their real gap contains no representable beta, so no finite query rejects.
  n <- 2^27
  collapsed <- exactt:::.build_certified_affine_curve(
    c(-1, -(2 * n - 1)), c(1, 2 * n + 1), 0, "two_sided"
  )
  first_root <- 1 - 1 / n
  queries <- c(exactt:::.certified_next_double(first_root, -1L), first_root,
               exactt:::.certified_next_double(first_root))
  expect_equal(exactt:::.evaluate_pvalue_curve(collapsed, queries), rep(1, 3),
               tolerance = 0)
})

test_that("certified factors handle extreme finite nulls without unsafe products", {
  curve <- exactt:::.build_certified_affine_curve(
    c(0, 1), c(1, 0), 100 * .Machine$double.eps, "two_sided"
  )
  tiny <- .Machine$double.xmin * .Machine$double.eps
  queries <- c(-.Machine$double.xmax, -tiny, 0, tiny, .Machine$double.xmax)
  expect_equal(exactt:::.evaluate_pvalue_curve(curve, queries), c(.5, 1, 1, 1, .5),
               tolerance = 0)
  factor <- exactt:::.certified_affine_factor(c(1, 1))
  expect_equal(vapply(queries, function(beta) exactt:::.certified_affine_sign(factor, beta),
                     numeric(1L)), c(-1, 1, 1, 1, 1))
})

test_that("original-data nuisance boundary ranks use the exact cutoff", {
  constant <- c(-138, -114, -318, -294)
  coefficient <- c(-345, -273, -145, -73)
  curve <- exactt:::.build_certified_affine_curve(
    constant, coefficient, 100 * .Machine$double.eps, "two_sided"
  )
  # Independent rational projection: identity and second action differ in
  # absolute value by 2.1094e-15 at the first query, below the 4.9583e-15 cutoff.
  probes <- c(-0.4077669902912622, -0.4077669902912621, -0.40776699029126207)
  expect_equal(exactt:::.evaluate_pvalue_curve(curve, probes), rep(1, 3), tolerance = 0)
  intervals <- exactt:::.extract_confidence_interval(curve, .8)
  for (value in probes) {
    expect_true(any(intervals$lower_bound <= value & value <= intervals$upper_bound))
  }
})

test_that("certified affine scope checks preserve generic fallback", {
  expect_null(exactt:::.build_certified_affine_curve(c(.5, 1), c(0, 1), 0, "greater"))
  expect_null(exactt:::.build_certified_affine_curve(c(0, 2^49), c(0, 1), 0, "greater"))
  expect_null(exactt:::.build_certified_affine_curve(c(1, 1), c(0, 1), 2^-400, "greater"))
  expect_null(exactt:::.build_certified_affine_curve(c(0, 1), 1, 0, "greater"))
  expect_null(exactt:::.build_certified_affine_curve(c(0, Inf), c(0, 1), 0, "greater"))
  constant <- exactt:::.build_certified_affine_curve(0, 0, 0, "greater")
  expect_equal(dim(constant), c(1L, 3L))
  expect_equal(nrow(attr(constant, "boundary_rank_counts")), 0L)
  expect_equal(exactt:::.evaluate_pvalue_curve(constant, c(-1, 0, 1)), rep(1, 3))
})

test_that("tiny positive cutoffs preserve their certified binary64 comparisons", {
  for (tau in c(2^-201, 2^-300)) {
    curve <- .build_certified_affine_curve(c(1, 1), c(0, 1), tau, "greater")
    beta <- c(.certified_next_double(-tau, -1L), -tau, .certified_next_double(-tau, 1L))
    expect_equal(.evaluate_pvalue_curve(curve, beta), c(.5, 1, 1), tolerance = 0)
  }
  tiny <- .Machine$double.xmin * .Machine$double.eps
  curve <- .build_certified_affine_curve(c(1, 2), c(1, 3), tiny, "greater")
  expect_equal(attr(curve, "certified_action_count"), 2)
  beta <- c(.certified_next_double(-.5, -1L), -.5, .certified_next_double(-.5, 1L))
  expect_equal(.evaluate_pvalue_curve(curve, beta), c(.5, 1, 1), tolerance = 0)
  # An arbitrarily small positive cutoff can move a root away from zero:
  # the previous sign-separation argument does not apply to this pair.
  expect_null(.build_certified_affine_curve(c(1, 1), c(0, 1), tiny, "greater"))
})
