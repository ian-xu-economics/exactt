test_that("constant denominator comparisons preserve close affine roots", {
  # Exact dyadic inputs: NI=beta-1, Ng=2*beta-2+e, DI=1, Dg=2.
  # Expanding Ng^2-2*NI^2 loses e^2 from its constant coefficient.
  # The exact crossings are 1-e/(2-sqrt(2)) and 1-e/(2+sqrt(2)).
  e <- 2^-30
  comparison <- direct_line_fixture(c(-1, -2 + e), c(1, 2))
  comparison$denominator_type <- "polynomial"
  comparison$denominator[, 2L] <- c(2, 0, 0)
  comparison$denominator_delta[, 2L] <- c(1, 0, 0)
  comparison$denominator_factor[, 2L] <- c(sqrt(2), 0, 0)
  roots <- sort(1 - e / c(2 - sqrt(2), 2 + sqrt(2)))
  expect_equal(exactt:::.direct_rational_comparison_roots(comparison, 2L),
               roots, tolerance = 1e-16)
  beta <- c(1 - 2 * e, 1 - e, 1 - e / 2, 1, 1 + e)
  expected <- list(greater = c(.5, 1, 1, 1, 1),
                   less = c(1, .5, .5, .5, .5),
                   two_sided = c(1, .5, .5, 1, 1))
  for (tail in names(expected)) {
    curve <- exactt:::.build_direct_pvalue_curve(comparison, tail)
    expect_equal(exactt:::.evaluate_pvalue_curve(curve, beta), expected[[tail]])
    expect_equal(exactt:::.evaluate_direct_pvalue(comparison, beta, tail),
                 expected[[tail]])
    if (tail == "less") {
      # Neither the opposite-sign squared root nor a numerator-zero branch
      # point is a one-sided equality or an isolated accepted point.
      expect_false(any(curve$beta0.start == curve$beta0.end))
      expect_equal(exactt:::.evaluate_pvalue_curve(curve, roots[[2L]]), .5)
    }
  }
})

test_that("underflow cannot silently remove comparison coefficients", {
  expect_error(exactt:::.direct_polynomial_product(c(1e-200, 1), c(1e-200, 1)),
               "product underflowed")
  expect_error(exactt:::.direct_checked_product(2^-1022, .5), "subnormal")
  expect_equal(exactt:::.direct_checked_product(c(0, 1), c(1e-300, 0)), c(0, 0))
  expect_error(exactt:::.direct_weighted_quadratic(c(1e-200, 0), c(0, 1)),
               "product underflowed")
  expect_error(exactt:::.direct_polynomial_product(c(1e200, 1), c(1e200, 1)),
               "product overflowed")
})

test_that("extreme response scales fail explicitly in affected modes", {
  for (exponent in c(-400, 400)) {
    data <- direct_comparison_data()
    data$y <- data$y * 2^exponent
    for (denominator in c("keep_x1", "annihilate_x1")) {
      for (alternative in c("greater", "less", "two_sided")) {
        expect_error(exactt(y ~ x + z, data = data, parameter = "x", n_blocks = 3L,
          optimization = "none", studentize = TRUE, alternative = alternative,
          control = exactt_control(denominator = denominator, canonical_ordering = FALSE)),
          "(underflowed|overflowed)")
      }
    }
  }
})

test_that("supported scales agree with independently computed rational ranks", {
  # Exact ranks from dev/numerical-edge-audit.py, not another R statistic path.
  # Independent Fraction Gram-Schmidt/full-orbit ranks: nuisance 6, pivotal 11,
  # annihilate-X1 7. The denominator rules legitimately give different ranks.
  counts <- list(
    none = list(greater = c(1, 1, 1, 4, 6), less = c(6, 6, 6, 3, 1),
                two_sided = c(1, 1, 2, 3, 1)),
    pivotal = list(greater = c(1, 1, 1, 4, 6), less = c(6, 6, 6, 3, 1),
                   two_sided = c(1, 2, 3, 3, 1)),
    keep_x1 = list(greater = c(1, 2, 1, 4, 6), less = c(6, 5, 6, 3, 1),
                   two_sided = c(1, 2, 2, 3, 1)),
    annihilate_x1 = list(greater = c(1, 1, 1, 4, 6), less = c(6, 6, 6, 3, 1),
                         two_sided = c(1, 1, 2, 3, 1)))
  for (exponent in c(-200, 0, 200)) {
    data <- direct_comparison_data()
    data$y <- data$y * 2^exponent
    for (mode in names(counts)) {
      for (alternative in names(counts[[mode]])) {
        fit <- exactt(y ~ x + z, data = data, parameter = "x", n_blocks = 3L,
          optimization = "none", studentize = mode != "none",
          alternative = alternative, control = exactt_control(
            canonical_ordering = FALSE,
            denominator = if (mode == "none") "pivotal" else mode))
        result <- fit$results$x
        beta <- c(-10, -1, 0, 1, 10) * 2^exponent
        expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, beta),
                     counts[[mode]][[alternative]] / 6)
        expect_equal(exactt:::.evaluate_direct_pvalue(result$statistic$comparison,
                     beta, alternative), counts[[mode]][[alternative]] / 6)
      }
    }
  }
})

test_that("root audit covers analytic simple and unresolved repeated roots", {
  expect_equal(exactt:::.direct_polynomial_roots(c(6, -7, 0, 1), 1e-8),
               c(-3, 1, 2), tolerance = 1e-14)
  expect_equal(exactt:::.direct_polynomial_roots(c(4, 0, -5, 0, 1), 1e-8),
               c(-2, -1, 1, 2), tolerance = 1e-14)
  expect_equal(exactt:::.direct_polynomial_roots(c(-2, 0, -1, 0, 1), 1e-8),
               c(-sqrt(2), sqrt(2)), tolerance = 1e-14)
  expect_error(exactt:::.direct_polynomial_roots(c(2, -3, 0, 1), 1e-8),
               "unresolved repeated")
  # The subnormal-range rejection is intentional even when a higher-precision
  # solver could recover the roots. It is not classified as an incorrect fit.
  expect_error(exactt:::.direct_polynomial_roots(c(-2^-120, 0, -1, 0, 1), 1e-8),
               "underflowed")
})
