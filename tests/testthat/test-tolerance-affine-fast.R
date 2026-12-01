# The retained general sign-partition engine is the parity reference. Compare
# complete curves (including endpoint spikes), not only a grid of values.
test_that("vectorized affine cutoff matches complete general curves", {
  set.seed(20261109)
  tolerances <- c(1e-20, 100 * .Machine$double.eps, .2, .75, 1 - .Machine$double.eps / 2)
  for (i in seq_len(40L)) {
    statistic <- list(type = "line", b = rnorm(12L), m = rnorm(12L),
                      comparison_tolerance = tolerances[1L + i %% length(tolerances)])
    # Include exact same/opposite scores, zero scores and constants.
    statistic$b[2:3] <- c(statistic$b[1L], -statistic$b[1L])
    statistic$m[2:3] <- c(statistic$m[1L], -statistic$m[1L])
    statistic$b[4L] <- statistic$m[4L] <- 0
    statistic$m[5L] <- 0
    for (alternative in c("greater", "less", "two_sided")) {
      expect_identical(exactt:::.build_tolerance_pvalue_curve(statistic, alternative),
        exactt:::.build_tolerance_pvalue_curve(statistic, alternative, use_fast = FALSE))
    }
  }
})

test_that("affine fast path preserves singleton, shared and adjacent roots", {
  fixtures <- list(
    list(b = c(0, 0), m = c(1, 2)),
    list(b = c(1, -1, 0), m = c(5, -5, 0)),
    list(b = c(0, -1, -(1 + .Machine$double.eps)), m = c(1, 1, 1)),
    list(b = 1, m = -2)
  )
  for (values in fixtures) for (tolerance in c(1e-20, .2, 1 - .Machine$double.eps / 2)) {
    statistic <- c(list(type = "line", comparison_tolerance = tolerance), values)
    expect_identical(exactt:::.build_tolerance_pvalue_curve(statistic, "two_sided"),
                     exactt:::.build_tolerance_pvalue_curve(statistic, "two_sided", use_fast = FALSE))
  }
})

test_that("public affine fits retain both-backend parity", {
  rows <- seq_len(18L)
  data <- data.frame(x = cos(rows) + rows / 8, z = sin(2 * rows),
                     y = sin(rows) + rows %% 4)
  for (backend in c("R", "Rcpp")) {
    for (studentize in c(FALSE, TRUE)) {
      f <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 3,
        studentize = studentize, optimization = "none",
        control = exactt_control(backend = backend,
                                  denominator = "pivotal", canonical_ordering = FALSE))
      statistic <- f$results$x$statistic
      expect_identical(f$results$x$pvalue_curve,
        exactt:::.build_tolerance_pvalue_curve(statistic, "two_sided", use_fast = FALSE))
      for (alternative in c("greater", "less")) {
        expect_identical(exactt:::.build_pvalue_curve(statistic, alternative),
          exactt:::.build_tolerance_pvalue_curve(statistic, alternative, use_fast = FALSE))
      }
    }
  }
})

test_that("batched signed cutoffs count exact ties at a sign switch and adjacent roots", {
  # At zero all six scores tie. On either side, different slopes pass the cutoff.
  switch_lines <- list(type = "line", b = rep(0, 6L), m = c(1, 1, -1, .25, 4, 0),
                       comparison_tolerance = .25)
  adjacent <- 1 + .Machine$double.eps
  adjacent_lines <- list(type = "line", b = c(0, -1, -adjacent), m = c(0, 1, 1),
                         comparison_tolerance = 100 * .Machine$double.eps)
  local_mocked_bindings(.tolerance_pair_events = function(...) stop("Unexpected scalar path"),
                        .package = "exactt")
  for (alternative in c("greater", "less")) {
    curve <- exactt:::.build_pvalue_curve(switch_lines, alternative)
    expect_identical(curve$pvals[curve$beta0.start == 0 & curve$beta0.end == 0], 1)
    ranks <- if (alternative == "greater") c(5, 6, 3) else c(3, 6, 5)
    expect_identical(exactt:::.evaluate_pvalue_curve(curve, c(-1, 0, 1)), ranks / 6)

    curve <- exactt:::.build_pvalue_curve(adjacent_lines, alternative)
    expect_identical(curve$beta0.start, c(-Inf, 1, adjacent))
    ranks <- if (alternative == "greater") c(1, 2, 3, 3) else c(3, 3, 2, 1)
    expect_identical(exactt:::.evaluate_pvalue_curve(curve, c(0, 1, adjacent, 2)), ranks / 3)
  }
})

test_that("signed curves preserve overflow handling and whole-line ties", {
  # The identity line's root overflows. An exactly equal line is always
  # included, whereas the general sign-partition engine rejects an untied pair.
  statistic <- list(type = "line", b = c(1, 1), m = rep(2^-1074, 2L),
                    comparison_tolerance = .25)
  untied <- statistic
  untied$m[2L] <- 1
  # The current score can also have an unrepresentable root, even when
  # both tolerance-shifted comparisons have representable crossings.
  unsafe_current <- list(type = "line", b = c(0, 1e307), m = c(1, 2^-990),
                         comparison_tolerance = .2)
  for (alternative in c("greater", "less")) {
    for (fast in c(TRUE, FALSE)) {
      expect_identical(exactt:::.build_tolerance_pvalue_curve(statistic, alternative,
                       use_fast = fast)$pvals, 1)
      expect_error(exactt:::.build_tolerance_pvalue_curve(untied, alternative,
                   use_fast = fast), "outside the finite numeric range")
      expect_error(exactt:::.build_tolerance_pvalue_curve(unsafe_current, alternative,
                   use_fast = fast), "outside the finite numeric range")
    }
  }
})

test_that("signed direct cutoff curves use the stored unrounded numerator gap", {
  # Both intercepts round to 2^54, but direct retained their difference of -1/2.
  comparison <- direct_line_fixture(rep(2^54, 2L), c(0, 1))
  comparison$minus[1L, 2L] <- comparison$numerator[1L, 2L] <- -.5
  statistic <- list(type = "line", comparison = comparison, comparison_tolerance = 2^-56)
  beta <- c(0, .25, .75, 1)
  for (alternative in c("greater", "less")) {
    curve <- exactt:::.build_pvalue_curve(statistic, alternative)
    expect_identical(curve, exactt:::.build_tolerance_pvalue_curve(statistic, alternative,
                                                                   use_fast = FALSE))
    expected <- if (alternative == "greater") c(.5, 1, 1, 1) else c(1, 1, 1, .5)
    expect_identical(exactt:::.evaluate_pvalue_curve(curve, beta), expected)
  }
})

test_that("rational and IV cutoff engines remain general fallbacks", {
  rational <- direct_rational_fixture(
    numerator = data.frame(b = c(1, 1), m = c(0, 0)),
    denominator = cbind(c(1, 0, 0), c(5, -4, 1)),
    comparison_tolerance = .2)
  quadratic <- list(type = "quadratic", a = c(1, 0), b = c(0, 0), c = c(0, 1),
    root_tolerance = 1e-8, comparison_tolerance = .2)
  for (statistic in list(rational, quadratic)) {
    expect_identical(exactt:::.build_tolerance_pvalue_curve(statistic, "two_sided"),
      exactt:::.build_tolerance_pvalue_curve(statistic, "two_sided", use_fast = FALSE))
  }
})

test_that("nonfinite batch intermediates retain general fallback behavior", {
  statistic <- list(type = "line", b = c(1e308, 9e307), m = c(0, 0),
                    comparison_tolerance = .2)
  expect_null(exactt:::.tolerance_affine_batch(statistic))
  for (alternative in c("greater", "less", "two_sided")) {
    general <- exactt:::.build_tolerance_pvalue_curve(statistic, alternative, use_fast = FALSE)
    expect_identical(exactt:::.build_tolerance_pvalue_curve(statistic, alternative), general)
    expect_equal(general$pvals, 1)
  }
})
