test_that("direct affine curves use inclusive counts at all crossings", {
  b <- c(0, 0, 0, 1, -1)
  m <- c(0, 1, -1, 0, 0)
  comparison <- direct_line_fixture(b, m)
  beta <- c(-2, 0, 2)
  values <- b + outer(m, beta)
  for (alternative in c("greater", "less", "two_sided")) {
    curve <- exactt:::.build_direct_pvalue_curve(comparison, alternative)
    expect_equal(exactt:::.evaluate_pvalue_curve(curve, beta),
                 unname(direct_oracle_pvalue(values, alternative)))
    if (alternative != "two_sided") {
      expect_true(any(curve$beta0.start == 0 & curve$beta0.end == 0))
      ci <- exactt:::.extract_confidence_interval(curve, 0.7)
      expect_equal(ci$lower_bound, 0)
      expect_equal(ci$upper_bound, 0)
      expect_gt(exactt:::.evaluate_pvalue_curve(curve, 0), .7)
    }
  }
})

test_that("pivotal crossings give the documented relative tails for positive and negative scores", {
  b <- c(0, -2, 1, 0, 3, -1)
  m <- c(1, 0, -1, 0, 1, -2)
  sigma <- c(1, 2, 1, 1, 2, 1)
  comparison <- direct_line_fixture(b, m)
  comparison$version <- 2L
  comparison$denominator_type <- "numeric"
  comparison$denominator_factor[1L, ] <- sigma
  adjustment <- outer(comparison$identity, sigma / sigma[1L] - 1)
  comparison$minus <- comparison$minus - adjustment
  comparison$plus <- comparison$plus + adjustment
  beta <- seq(-8, 8, by = 0.25)
  scores <- (b + outer(m, beta)) / sigma
  for (tau in c(0, 100 * .Machine$double.eps, 0.25, 0.875)) {
    comparison$comparison_tolerance <- tau
    for (alternative in c("greater", "less", "two_sided")) {
      expected <- apply(scores, 2L, function(tg) {
        t0 <- tg[1L]
        delta <- tau * pmax(abs(tg), abs(t0))
        mean(switch(alternative, greater = tg >= t0 - delta,
                    less = tg <= t0 + delta, two_sided = abs(tg) >= abs(t0) - delta))
      })
      curve <- exactt:::.build_pvalue_curve(list(comparison = comparison), alternative)
      expect_equal(exactt:::.evaluate_pvalue_curve(curve, beta), unname(expected))
      expect_equal(exactt:::.evaluate_direct_pvalue(comparison, beta, alternative), unname(expected))
    }
  }
})

test_that("pivotal curves count a shared crossing and the identity alone", {
  comparison <- direct_line_fixture(c(0, 0), c(1, 0))
  comparison$version <- 2L
  comparison$comparison_tolerance <- 0
  curve <- exactt:::.build_direct_pvalue_curve(comparison, "two_sided")
  expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(-1, 0, 1)), c(0.5, 1, 0.5))

  comparison <- direct_line_fixture(2, -1)
  comparison$version <- 2L
  comparison$comparison_tolerance <- 100 * .Machine$double.eps
  curve <- exactt:::.build_direct_pvalue_curve(comparison, "less")
  expect_equal(curve, data.frame(beta0.start = -Inf, beta0.end = Inf, pvals = 1))
})

test_that("batched affine events match exact counts at roots and interiors", {
  set.seed(20261017)
  beta <- seq(-8, 8, by = 0.25)
  for (i in seq_len(20L)) {
    b <- sample(-3:3, 40L, replace = TRUE)
    m <- sample(-1:1, 40L, replace = TRUE)
    comparison <- direct_line_fixture(b, m)
    values <- b + outer(m, beta)
    for (alternative in c("greater", "less", "two_sided")) {
      curve <- exactt:::.build_direct_pvalue_curve(comparison, alternative)
      expect_equal(exactt:::.evaluate_pvalue_curve(curve, beta),
                   unname(direct_oracle_pvalue(values, alternative)))
    }
  }
})

test_that("permanent absolute ties need no roots of their other factor", {
  comparison <- direct_line_fixture(c(1e200, -1e200), c(1e-200, -1e-200))
  expect_equal(exactt:::.build_direct_pvalue_curve(comparison, "two_sided")$pvals, 1)
  expect_error(exactt:::.build_direct_pvalue_curve(comparison, "greater"),
               "outside the finite numeric range")
})

test_that("close distinct crossings and tiny leading terms are retained", {
  comparison <- direct_line_fixture(c(0, -1, -(1 + 2^-40)), c(0, 1, 1))
  curve <- exactt:::.build_direct_pvalue_curve(comparison, "greater")
  expect_equal(curve$beta0.end[1:2], c(1, 1 + 2^-40), tolerance = 0)
  expect_identical(exactt:::.direct_polynomial_roots(c(1, -2^-80), 1e-8), 2^80)
  roots <- exactt:::.direct_polynomial_roots(c(1, -1e8, 1), 1e-8)
  expect_equal(roots, c(1e-8, 1e8))
})

test_that("absolute comparisons include isolated tangencies and opposite lines", {
  comparison <- direct_line_fixture(c(0, 0), c(1, 0))
  curve <- exactt:::.build_direct_pvalue_curve(comparison, "two_sided")
  expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(-1, 0, 1)), c(0.5, 1, 0.5))
  opposite <- direct_line_fixture(c(1, -1), c(-2, 2))
  expect_equal(exactt:::.build_direct_pvalue_curve(opposite, "two_sided")$pvals, 1)
})

test_that("unstudentized curves preserve the established tail directions", {
  for (alternative in c("greater", "less")) {
    fit <- fit_direct_example(alternative = alternative)
    curve <- fit$results$x$pvalue_curve
    if (alternative == "greater") expect_true(all(diff(curve$pvals) >= 0))
    else expect_true(all(diff(curve$pvals) <= 0))
    expected <- direct_oracle_pvalue(direct_ols_oracle(
      fit, c(-3, 0, 2), FALSE, "pivotal"
    ), alternative)
    expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(-3, 0, 2)),
                 unname(expected))
  }
})

test_that("rational tangencies count equality at the isolated null value", {
  comparison <- direct_line_fixture(c(1, 1), c(0, 0))
  comparison$denominator_type <- "polynomial"
  comparison$denominator_rule <- "annihilate_x1"
  comparison$comparison_tolerance <- 0
  comparison$denominator[, 2L] <- c(1, 0, 1)
  comparison$denominator_delta[, 2L] <- c(0, 0, 1)
  comparison$denominator_factor[, 2L] <- c(1, 0, 1)
  statistic <- list(type = "rational", comparison = comparison, comparison_tolerance = 0)
  for (alternative in c("greater", "two_sided")) {
    curve <- exactt:::.build_pvalue_curve(statistic, alternative)
    expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(-1, 0, 1)),
                 c(0.5, 1, 0.5))
  }
})

test_that("annihilate_x1 compares the statistics inside bounded intervals", {
  # T_Id = 1 and T_g = 2 / sqrt(1 + beta^2). Zero is inside a bounded
  # interval for every tail and cutoff below, and is never a candidate root.
  comparison <- direct_line_fixture(c(1, 2), c(0, 0))
  comparison$denominator_type <- "polynomial"
  comparison$denominator_rule <- "annihilate_x1"
  comparison$denominator[, 2L] <- c(1, 0, 1)
  comparison$denominator_delta[, 2L] <- c(0, 0, 1)
  comparison$denominator_factor[, 2L] <- c(1, 0, 1)
  active <- exactt:::.tolerance_pair_active
  probes <- numeric()
  local_mocked_bindings(.tolerance_pair_active = function(pair, beta, ...) {
    probes <<- c(probes, beta)
    active(pair, beta, ...)
  }, .package = "exactt")
  for (tolerance in c(0, 100 * .Machine$double.eps)) {
    comparison$comparison_tolerance <- tolerance
    statistic <- list(type = "rational", comparison = comparison,
                      comparison_tolerance = tolerance)
    for (alternative in c("greater", "less", "two_sided")) {
      probes <- numeric()
      curve <- exactt:::.build_pvalue_curve(statistic, alternative)
      expect_true(any(abs(probes) < 1e-12))
      expected <- if (alternative == "less") c(1, .5, 1) else c(.5, 1, .5)
      expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(-3, 0, 3)), expected)
    }
  }
  probes <- numeric()
  fit_direct_example(TRUE, denominator = "annihilate_x1")
  expect_gt(length(probes), 0L)
  probes <- numeric()
  fit_direct_example(TRUE, denominator = "keep_x1")
  expect_length(probes, 0L)
})

test_that("bounded midpoints stay inside the interval across the double range", {
  step <- .Machine$double.xmin * .Machine$double.eps
  largest <- .Machine$double.xmax
  roots <- c(-largest, -largest / 2, -step, 0, 2 * step, largest / 2, largest)
  midpoints <- exactt:::.direct_bounded_midpoints(roots)
  expect_identical(which(is.na(midpoints)), 3L)
  expect_identical(midpoints[4L], step)
  interior <- !is.na(midpoints)
  expect_true(all(midpoints[interior] > head(roots, -1L)[interior]))
  expect_true(all(midpoints[interior] < tail(roots, -1L)[interior]))
})

test_that("annihilate_x1 preserves an open interval between adjacent doubles", {
  eps <- .Machine$double.eps
  # Equal scales give differences 2(beta - 1) and sums 4(beta - (1 + eps)).
  # Both endpoints count, but their product is negative strictly between them.
  comparison <- direct_line_fixture(c(-1 - 2 * eps, -3 - 2 * eps), c(1, 3))
  comparison$denominator_type <- "polynomial"
  comparison$denominator_rule <- "annihilate_x1"
  for (tolerance in c(0, 100 * eps)) {
    comparison$comparison_tolerance <- tolerance
    statistic <- list(type = "rational", comparison = comparison,
                      comparison_tolerance = tolerance)
    curve <- exactt:::.build_pvalue_curve(statistic, "two_sided")
    expect_identical(curve$beta0.start, c(-Inf, 1, 1 + eps))
    expect_identical(curve$beta0.end, c(1, 1 + eps, Inf))
    expect_identical(curve$pvals, c(1, .5, 1))
    expect_identical(exactt:::.evaluate_pvalue_curve(curve, c(1, 1 + eps)), c(1, 1))
  }
})

test_that("studentization is allowed to produce a nonmonotone one-sided curve", {
  comparison <- direct_line_fixture(c(1, 2), c(0, 0))
  comparison$denominator_type <- "polynomial"
  comparison$denominator[, 2L] <- c(1, 0, 1)
  comparison$denominator_delta[, 2L] <- c(0, 0, 1)
  comparison$denominator_factor[, 2L] <- c(1, 0, 1)
  curve <- exactt:::.build_direct_pvalue_curve(comparison, "greater")
  expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(-3, 0, 3)), c(0.5, 1, 0.5))
})


test_that("quadratic roots preserve nonzero tangencies without approximate ties", {
  for (root in c(1, 2, 3, 5, 7, 100)) {
    expect_equal(exactt:::.direct_polynomial_roots(
      c(root^2, -2 * root, 1), 1e-8), root, tolerance = 0)
  }
  # A genuine small negative discriminant must not become an artificial tie.
  expect_length(exactt:::.direct_polynomial_roots(c(1 + 2^-50, -2, 1), 1e-8), 0L)
  roots <- exactt:::.direct_polynomial_roots(c(1 - 2^-50, -2, 1), 1e-8)
  expect_equal(roots, c(1 - 2^-25, 1 + 2^-25), tolerance = 0)
  roots <- exactt:::.direct_polynomial_roots(c(1e-12, -1e308, 1), 1e-8)
  expect_length(roots, 2L)
  expect_true(all(is.finite(roots)))
  expect_equal(roots[[2L]] / 1e308, 1, tolerance = 1e-14)
  expect_gt(roots[[1L]], 0)
})

test_that("rational curves retain isolated nonzero equality points", {
  # T_I = 1 and T_g = 1 / sqrt(1 + (beta - 2)^2). The two statistics
  # tie only at beta=2. This independent analytic oracle detects a lost root.
  comparison <- direct_line_fixture(c(1, 1), c(0, 0))
  comparison$denominator_type <- "polynomial"
  comparison$denominator[, 2L] <- c(5, -4, 1)
  comparison$denominator_delta[, 2L] <- c(4, -4, 1)
  comparison$denominator_factor[, 2L] <- c(sqrt(5), -2 / sqrt(5), 1 / sqrt(5))
  beta <- c(0, 1, 2, 3, 4)
  for (alternative in c("greater", "two_sided", "less")) {
    curve <- exactt:::.build_direct_pvalue_curve(comparison, alternative)
    expected <- if (alternative == "less") rep(1, 5) else c(.5, .5, 1, .5, .5)
    expect_equal(exactt:::.evaluate_pvalue_curve(curve, beta), expected)
    expect_equal(exactt:::.evaluate_direct_pvalue(comparison, beta, alternative),
                 expected)
    if (alternative != "less") {
      ci <- exactt:::.extract_confidence_interval(curve, .7)
      expect_equal(c(ci$lower_bound, ci$upper_bound), c(2, 2))
      expect_gt(exactt:::.evaluate_pvalue_curve(curve, 2), .7)
    }
  }
})


test_that("unrepresentable rational intervals fail instead of using an endpoint", {
  expect_error(exactt:::.direct_interval_representatives(
    c(1, 1 + .Machine$double.eps)), "no representable interior point")
  roots <- c(1, 1 + 2^-40)
  representatives <- exactt:::.direct_interval_representatives(roots)
  expect_gt(representatives[[2L]], roots[[1L]])
  expect_lt(representatives[[2L]], roots[[2L]])
})


test_that("nonzero roots cannot silently underflow to zero", {
  expect_error(exactt:::.direct_polynomial_roots(c(1e-300, 1e300), 1e-8),
               "underflowed to zero")
})


test_that("affine curves reject crossings below the numeric range", {
  comparison <- direct_line_fixture(c(0, 1e-300), c(0, 1e300))
  expect_error(exactt:::.build_direct_pvalue_curve(comparison, "greater"),
               "underflowed to zero")
})


test_that("structural quartic factors preserve zero-numerator singleton ties", {
  # T_I=beta-r, T_g=0, D_I=1, D_g=1+(beta-r)^2. Expanding H into
  # a quartic previously lost r=3 and split r=1 into two false singletons.
  for (root in c(1, 2, 3, 5, 7, 10)) {
    comparison <- direct_line_fixture(c(-root, 0), c(1, 0))
    comparison$denominator_type <- "polynomial"
    comparison$denominator[, 2L] <- c(1 + root^2, -2 * root, 1)
    comparison$denominator_delta[, 2L] <- c(root^2, -2 * root, 1)
    comparison$denominator_factor[, 2L] <-
      c(sqrt(1 + root^2), -root / sqrt(1 + root^2), 1 / sqrt(1 + root^2))
    beta <- root + c(-1, 0, 1)
    for (alternative in c("two_sided", "greater", "less")) {
      expected <- switch(alternative, two_sided = c(.5, 1, .5),
                          greater = c(1, 1, .5), less = c(.5, 1, 1))
      curve <- exactt:::.build_direct_pvalue_curve(comparison, alternative)
      expect_equal(exactt:::.evaluate_pvalue_curve(curve, beta), expected)
      expect_equal(exactt:::.evaluate_direct_pvalue(comparison, beta, alternative),
                   expected)
      if (alternative == "two_sided") {
        intervals <- exactt:::.extract_confidence_interval(curve, .7)
        expect_equal(c(intervals$lower_bound, intervals$upper_bound), rep(root, 2))
      }
    }
  }
})

test_that("identical numerator factors retain both isolated quartic ties", {
  # H=-(beta-1)^2*(beta-3)^2; both singleton ties must survive exactly.
  comparison <- direct_line_fixture(c(-1, -1), c(1, 1))
  comparison$denominator_type <- "polynomial"
  comparison$denominator[, 2L] <- c(10, -6, 1)
  comparison$denominator_delta[, 2L] <- c(9, -6, 1)
  comparison$denominator_factor[, 2L] <- c(sqrt(10), -3 / sqrt(10), 1 / sqrt(10))
  curve <- exactt:::.build_direct_pvalue_curve(comparison, "two_sided")
  beta <- c(0, 1, 2, 3, 4)
  expect_equal(exactt:::.evaluate_pvalue_curve(curve, beta), c(.5, 1, .5, 1, .5))
  intervals <- exactt:::.extract_confidence_interval(curve, .7)
  expect_equal(intervals$lower_bound, c(1, 3))
  expect_equal(intervals$upper_bound, c(1, 3))
})

test_that("unresolved repeated quartic roots fail rather than inventing boundaries", {
  # T_I=beta, T_g=1/sqrt(7-10beta+4beta^2), positive denominator.
  # H=-(beta-1)^2*(4beta^2-2beta-1) has a singleton at beta=1.
  # There is no shared affine numerator factor available to this engine.
  comparison <- direct_line_fixture(c(0, 1), c(1, 0))
  comparison$denominator_type <- "polynomial"
  comparison$denominator[, 2L] <- c(7, -10, 4)
  comparison$denominator_delta[, 2L] <- c(6, -10, 4)
  comparison$denominator_factor[, 2L] <- c(sqrt(7), -5 / sqrt(7), sqrt(3 / 7))
  expect_equal(exactt:::.evaluate_direct_pvalue(comparison, 1, "two_sided"), 1)
  expect_error(exactt:::.build_direct_pvalue_curve(comparison, "two_sided"),
               "unresolved repeated or near-repeated root")
  # A close but genuinely root-free minimum must not be called an exact tie.
  expect_error(exactt:::.direct_polynomial_roots(c(1 + 2^-45, -4, 6, -4, 1), 1e-8),
               "unresolved repeated or near-repeated root")
})
