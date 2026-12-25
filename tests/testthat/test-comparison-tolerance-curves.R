test_that("one-sided annihilate_x1 curves exclude a false quartic tie", {
  x <- c(0, 2, 0, 0, 3, 3)
  y <- c(-3, 3, -2, 1, 2, 0)
  # Exact enumeration of the six block orders gives four inclusions at
  # these three adjacent doubles and five at beta = 1.
  beta <- c(0x1.fffffffffff89p-1, 0x1.fffffffffff8ap-1, 0x1.fffffffffff8bp-1, 1)
  for (direction in c(1, -1)) {
    fit <- exactt(y ~ x, data.frame(x, y = direction * y), parameter = "x", n_blocks = 3,
      studentize = TRUE, optimization = "none", alternative = if (direction == 1) "greater" else "less",
      control = exactt_control(denominator = "annihilate_x1", canonical_ordering = FALSE))
    curve <- fit$results$x$pvalue_curve
    expect_equal(exactt:::.evaluate_pvalue_curve(curve, direction * beta), c(4, 4, 4, 5) / 6,
                 tolerance = 0)
    nearby <- abs(curve$beta0.start - direction) < 1e-12
    expect_false(any(nearby & curve$beta0.start == curve$beta0.end))
    # Both representable sides of the transition must agree with the
    # original signed comparison, independently of the quartic solver.
    crossing <- curve$beta0.start[nearby]
    expect_length(crossing, 1L)
    probes <- c(crossing, .certified_next_double(crossing, -direction))
    tail <- if (direction == 1) "greater" else "less"
    expect_identical(.evaluate_direct_pvalue(fit$results$x$statistic$comparison,
                                              probes, tail), c(5, 4) / 6)
  }
})

test_that("one-sided annihilate_x1 curves retain a repeated-root tie", {
  # With positive scores and tolerance 1/2, the upper-tail comparison
  # is 1/sqrt(1 + beta^2) >= 1. Only beta = 0 qualifies.
  for (direction in c(1, -1)) {
    stat <- direct_rational_fixture(data.frame(b = direction * c(2, 1), m = c(0, 0)),
      cbind(c(1, 0, 0), c(1, 0, 1)), comparison_tolerance = .5)
    stat$comparison$denominator_rule <- "annihilate_x1"
    curve <- exactt:::.build_pvalue_curve(stat, if (direction == 1) "greater" else "less")
    expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(-1, 0, 1)), c(.5, 1, .5))
  }
})

test_that("relative tolerance shifts rational tangencies with inclusive boundaries", {
  for (sign in c(-1, 1)) {
    statistic <- direct_rational_fixture(
    numerator = data.frame(b = sign * c(1, 1), m = c(0, 0)),
      denominator = cbind(c(1, 0, 0), c(5, -4, 1)),
      comparison_tolerance = .2)
    for (alternative in c("greater", "less", "two_sided")) {
      curve <- exactt:::.build_pvalue_curve(statistic, alternative)
      bounded <- alternative == "two_sided" ||
        (sign == 1 && alternative == "greater") || (sign == -1 && alternative == "less")
      expected <- if (bounded) c(.5, 1, 1, 1, .5) else rep(1, 5)
      expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(1, 1.25, 2, 2.75, 3)), expected)
      interval <- exactt:::.extract_confidence_interval(curve, .75)
      expect_equal(interval$lower_bound, if (bounded) 1.25 else -Inf)
      expect_equal(interval$upper_bound, if (bounded) 2.75 else Inf)
    }
  }
})

test_that("relative tolerance signed branches use the identity sign", {
  for (current in c(-1, 1)) {
    statistic <- list(type = "line", b = c(0, current), m = c(1, 0), comparison_tolerance = .2)
    beta <- c(-2, -1.25, -1, -.8, 0, .8, 1, 1.25, 2)
    for (alternative in c("greater", "less", "two_sided")) {
      expected <- switch(alternative,
        greater = current >= beta - .2 * pmax(abs(current), abs(beta)),
        less = current <= beta + .2 * pmax(abs(current), abs(beta)),
        two_sided = abs(current) >= abs(beta) - .2 * pmax(abs(current), abs(beta)))
      expect_equal(exactt:::.evaluate_pvalue_curve(
        exactt:::.build_pvalue_curve(statistic, alternative), beta), (1 + expected) / 2)
    }
  }
})

test_that("the declared default repairs the independently certified six-action tie fixture", {
  x <- c(1, 0, 3, 2, 4, 1, 3, 2, 1, 0, 3, 0)
  y <- c(-1, 0, -1, 0, -1, 0, 1, 0, -1, 0, 0, 0)
  for (denominator in c("pivotal", "annihilate_x1", "keep_x1")) {
    f <- exactt(y ~ x, data.frame(x, y), parameter = "x", n_blocks = 3,
      studentize = TRUE, optimization = "none", control = exactt_control(
        denominator = denominator, canonical_ordering = FALSE))
    expect_equal(f$results$x$p_value, 1, info = denominator)
    if (denominator == "keep_x1") {
      expect_identical(f$results$x$statistic$comparison$diagnostics$integer_keep_x1_zero_audit,
                       "strict_inclusions_preserved_at_zero_only")
    }
  }
})

test_that("relaxed curves agree with independently evaluated final statistics", {
  rows <- seq_len(18L)
  d <- data.frame(x = cos(rows) + rows / 8, z = sin(rows * 2),
                  y = sin(rows) + rows %% 4)
  beta <- c(-3, -.25, 0, .75, 3)
  tolerance <- .03
  for (denominator in c("pivotal", "annihilate_x1", "keep_x1")) {
    for (alternative in c("greater", "less", "two_sided")) {
      f <- exactt(y ~ x + z, d, parameter = "x", n_blocks = 3,
        studentize = TRUE, optimization = "none", alternative = alternative,
        control = exactt_control(denominator = denominator,
          comparison_tolerance = tolerance, canonical_ordering = FALSE))
      values <- as.matrix(randomization_distribution(f, beta)$x)
      expected <- apply(values, 2L, function(v) {
        reference <- v[1L]
        width <- tolerance * pmax(abs(v), abs(reference))
        mean(if (alternative == "less") v <= reference + width else v >= reference - width)
      })
      expect_equal(exactt:::.evaluate_pvalue_curve(f$results$x$pvalue_curve, beta),
                   unname(expected), info = paste(denominator, alternative))
    }
  }
})

test_that("IV quadratic cutoff applies to Q rather than its square", {
  statistic <- list(type = "quadratic", a = c(1, 0), b = c(0, 0), c = c(0, 1),
                    comparison_tolerance = .36, root_tolerance = 1e-8)
  curve <- exactt:::.build_pvalue_curve(statistic, "two_sided")
  # Qg=1 >= .64*beta^2, hence |beta|<=1.25, not 1/.64.
  expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(-2, -1.25, 0, 1.25, 2)),
               c(.5, 1, 1, 1, .5))
})

test_that("translated certified square tangencies retain tiny cutoff widths", {
  for (center in c(2, 100, 1000)) for (tolerance in c(100 * .Machine$double.eps, 1e-20)) {
    statistic <- direct_rational_fixture(
    numerator = data.frame(b = c(1, 1), m = c(0, 0)),
      denominator = cbind(c(1, 0, 0), c(1 + center^2, -2 * center, 1)), comparison_tolerance = tolerance)
    radius <- sqrt(tolerance * (2 - tolerance)) / (1 - tolerance)
    curve <- exactt:::.build_pvalue_curve(statistic, "greater")
    interval <- exactt:::.extract_confidence_interval(curve, .75)
    expect_equal(interval$lower_bound, center - radius, tolerance = 0)
    expect_equal(interval$upper_bound, center + radius, tolerance = 0)
    expect_equal(exactt:::.evaluate_pvalue_curve(curve, center + radius / 2), 1)
  }
})

test_that("unresolved shifted composite IV quadratics fail closed", {
  for (center in c(100, 1000)) {
    statistic <- list(type = "quadratic", a = c(1, 0), b = c(-2 * center, 0),
      c = c(1 + center^2, 1), root_tolerance = 1e-8,
      comparison_tolerance = 100 * .Machine$double.eps)
    expect_error(exactt:::.build_pvalue_curve(statistic, "two_sided"),
                 "unresolved repeated or near-repeated root")
  }
})

test_that("cutoffs close to one retain the small nonzero reference weight", {
  for (tolerance in c(.999, 1 - 1e-10, 1 - .Machine$double.eps / 2)) {
    statistic <- direct_rational_fixture(
    numerator = data.frame(b = c(1, 0), m = c(0, 1)),
      denominator = cbind(c(1, 0, 0), c(1, 0, 1)),
      comparison_tolerance = tolerance)
    retained <- 1 - tolerance
    root <- retained / sqrt(1 - retained^2)
    beta <- c(-2 * root, -root / 2, 0, root / 2, 2 * root)
    for (alternative in c("greater", "less", "two_sided")) {
      curve <- exactt:::.build_pvalue_curve(statistic, alternative)
      current <- beta / sqrt(1 + beta^2)
      expected <- if (alternative == "two_sided") abs(current) >= retained else
        if (alternative == "greater") current >= retained else current <= 1 / retained
      expect_equal(exactt:::.evaluate_pvalue_curve(curve, beta), (1 + expected) / 2)
      pair <- exactt:::.tolerance_pair(statistic, 2L)
      expect_equal(vapply(beta, function(b) exactt:::.tolerance_pair_active(pair, b, alternative),
                          logical(1L)), expected)
    }
  }
})

test_that("default cutoff recovers the independently certified 114-of-120 ranks", {
  x <- c(0, 0, 0, 1, 1, 2, 2, 2, 4, 4)
  y <- c(-1, -1, -1, -1, 0, 0, 0, 1, -1, -1)
  # Independent rational projection oracles give114/120 for each mode below.
  # Pivotal is intentionally excluded: its orbit spans all10 rows and its
  # exact denominator is zero, so it has no valid reference p-value here.
  for (denominator in c("keep_x1", "annihilate_x1")) {
    f <- exactt(y ~ x, data.frame(x, y), parameter = "x", n_blocks = 5,
      studentize = TRUE, optimization = "none", control = exactt_control(
        denominator = denominator, canonical_ordering = FALSE))
    expect_equal(f$results$x$p_value, 114 / 120, info = denominator)
  }
})

test_that("common polynomial denominators retain whole-score symmetry", {
  # Separately scaling 1+5*beta by -t and -2+t can give distinct adjacent
  # binary64 roots despite one mathematically common crossing. The exact
  # equal-denominator/score relation must survive on every platform.
  for (sign in c(-1, 1)) {
    statistic <- direct_rational_fixture(
    numerator = data.frame(b = c(1, sign),
      m = c(5, 5 * sign)), denominator = cbind(c(1, 0, 1), c(1, 0, 1)), comparison_tolerance = 100 * .Machine$double.eps)
    for (alternative in c("greater", "less", "two_sided")) {
      curve <- exactt:::.build_pvalue_curve(statistic, alternative)
      beta <- c(-1, -.2, 0)
      expected <- if (sign == 1 || alternative == "two_sided") c(1, 1, 1) else
        if (alternative == "greater") c(1, 1, .5) else c(.5, 1, 1)
      expect_equal(exactt:::.evaluate_pvalue_curve(curve, beta), expected)
      if (sign == 1 || alternative == "two_sided") expect_equal(curve$pvals, 1)
      pair <- exactt:::.tolerance_pair(statistic, 2L)
      expect_equal(vapply(c(-1, 0), function(b) exactt:::.tolerance_pair_active(pair, b, alternative),
                          logical(1L)), expected[c(1, 3)] == 1)
    }
  }
})
