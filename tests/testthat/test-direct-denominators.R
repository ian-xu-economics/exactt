test_that("all denominator modes agree with independent residualization", {
  beta <- c(-4, -0.7, 0, 0.3, 2, 8)
  for (denominator in c("pivotal", "keep_x1", "annihilate_x1")) {
    for (alternative in c("greater", "less", "two_sided")) {
      fit <- fit_direct_example(TRUE, denominator, alternative)
      result <- fit$results$x
      expected_values <- direct_ols_oracle(fit, beta, TRUE, denominator)
      expected <- direct_oracle_pvalue(expected_values, alternative)
      actual <- exactt:::.evaluate_pvalue_curve(result$pvalue_curve, beta)
      expect_equal(actual, unname(expected), info = paste(denominator, alternative))
      reported <- as.matrix(randomization_distribution(fit, beta)$x)
      if (alternative == "two_sided") expected_values <- abs(expected_values)
      expect_equal(unname(reported), unname(expected_values), tolerance = 1e-10)
      expect_equal(exactt:::.evaluate_direct_pvalue(
        result$statistic$comparison, beta, alternative
      ), actual)
    }
  }
})

test_that("variance gaps agree with separately computed variances on regular data", {
  for (denominator in c("pivotal", "keep_x1", "annihilate_x1")) {
    comparison <- fit_direct_example(TRUE, denominator)$results$x$statistic$comparison
    for (g in seq_len(ncol(comparison$denominator))) {
      expect_equal(comparison$denominator_delta[, g],
                   comparison$denominator[, g] - comparison$denominator[, 1L],
                   tolerance = 1e-10)
    }
    if (denominator != "pivotal") {
      expect_identical(comparison$diagnostics$denominator_invariant, denominator == "keep_x1")
    }
  }
})

test_that("keep_x1 chooses the denominator from the origin of the orbit basis", {
  local_mocked_bindings(.comparison_projection_is_invariant = function(...) {
    stop("Unexpected keep_x1 commutation check")
  }, .package = "exactt")
  generated <- fit_direct_example(TRUE, "keep_x1")
  actions <- generated$results$x$diagnostics$permutation_structure
  supplied <- exactt(y ~ x + z, direct_comparison_data(), parameter = "x", n_blocks = 3L,
    alternative = "greater", optimization = "none", studentize = TRUE,
    control = exactt_control(denominator = "keep_x1", canonical_ordering = FALSE,
      permutation_indices = actions$permutation_indices, basis_indices = actions$basis_indices))

  first <- generated$results$x
  second <- supplied$results$x
  expect_true(first$statistic$comparison$diagnostics$denominator_invariant)
  expect_false(second$statistic$comparison$diagnostics$denominator_invariant)
  expect_identical(first$p_value, second$p_value)
  expect_equal(first$pvalue_curve, second$pvalue_curve, tolerance = 1e-11)
  expect_equal(confint(generated, level = 0.5), confint(supplied, level = 0.5), tolerance = 1e-11)
})

test_that("keep_x1 batches preserve variance-gap coefficients across the batch boundary", {
  n <- 2048L
  rows <- seq_len(n)
  # 129 nonidentity shifts require one full batch of 128 plus a single column.
  indices <- vapply(0:129, function(shift) (rows - 1L + shift) %% n + 1L, integer(n))
  same <- seq_len(ncol(indices)) == 1L
  set.seed(31)
  x <- rnorm(n)
  y <- rnorm(n)
  z <- rnorm(n)
  for (invariant in c(TRUE, FALSE)) {
    nuisance <- cbind("(Intercept)" = rep(1, n))
    if (!invariant) nuisance <- cbind(nuisance, z)
    v <- qr.resid(qr(nuisance), x)
    prepared <- exactt:::.prepare_direct_denominator(y, x, nuisance, v, matrix(rows),
      TRUE, "keep_x1", list(group_invariant = invariant))
    expect_identical(prepared$invariant, invariant)
    compute <- function(limit = 262144L) exactt:::.direct_denominator_columns(
      prepared, y, x, v, indices, same, rep(FALSE, ncol(indices)), limit)
    actual <- native_test_with_backend("R", compute())
    if (exactt:::.native_kernels_available()) {
      expect_identical(native_test_with_backend("Rcpp", compute()), actual)
      expect_identical(native_test_with_backend("Rcpp", compute(exactt_control()$max_batch_cells)),
                       actual)
    }
    expect_identical(dim(actual$delta_squared), c(3L, 130L))
    expect_identical(actual$delta_squared[, 1L], numeric(3L))
    a <- prepared$a
    c <- prepared$c
    for (g in c(2L, 129L, 130L)) {
      p <- indices[, g]
      if (invariant) {
        wg <- v[order(p)]
        gap <- (wg - v) * (wg + v)
        expected <- c(sum(gap * (a * a)), -2 * sum(gap * (a * c)), sum(gap * (c * c)))
      } else {
        da <- qr.resid(prepared$projector$qr, y[p] - y)
        dc <- qr.resid(prepared$projector$qr, x[p] - x)
        expected <- c(sum(v^2 * (da * (2 * a + da))),
          -2 * sum(v^2 * (a * dc + c * da + da * dc)), sum(v^2 * (dc * (2 * c + dc))))
      }
      expect_identical(actual$delta_squared[, g], expected)
    }
  }
})

test_that("keep_x1 batches preserve checked-product errors", {
  v <- c(0, 2^-300)
  a <- rep(2^-300, 2)
  x <- c(1, -1)
  prepared <- list(rule = "keep_x1", invariant = TRUE, a = a, c = x,
                   a_squared = a^2, ac = a * x, c_squared = x^2)
  for (backend in if (exactt:::.native_kernels_available()) c("R", "Rcpp") else "R") {
    expect_error(native_test_with_backend(backend, exactt:::.direct_denominator_batch(
      prepared, a, x, v, matrix(2:1), 2L)), "underflowed")
  }
})

test_that("direct nonpivotal projections retain a small independent orbit direction", {
  data <- data.frame(x = c(2, 5, 1, 0, 4, 3), y = c(1, -1, 2, 4, 3, 1),
                     z = c(0, 1, 2, 0, 1, 2 + 2^-26))
  id <- seq_len(6L)
  swap <- c(4:6, 1:3)
  # These well-scaled columns span exactly the same space as 1, z, and g z.
  nuisance <- cbind(1, (data$z + data$z[swap]) / 2, (data$z - data$z[swap]) * 2^26)
  weights <- qr.resid(qr(nuisance), data$x)
  beta <- c(-3, -1.5, -0.8, 0, 1)
  projector <- exactt:::.comparison_design_projector
  calls <- 0L
  local_mocked_bindings(.comparison_design_projector = function(design) {
    calls <<- calls + 1L
    projector(design)
  }, .package = "exactt")
  for (rule in c("keep_x1", "annihilate_x1")) {
    calls <- 0L
    fit <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 2L, alpha = 0.5,
      alternative = "two_sided", studentize = TRUE, optimization = "none",
      control = exactt_control(denominator = rule,
        canonical_ordering = FALSE, comparison_tolerance = 0))
    expect_identical(calls, if (rule == "keep_x1") 1L else 2L)
    result <- fit$results$x
    expect_identical(result$statistic$comparison$diagnostics$nuisance_rank, 3L)
    expect_equal(as.numeric(result$diagnostics$x1_annihilated), weights, tolerance = 1e-7)
    design <- if (rule == "keep_x1") nuisance else cbind(nuisance, data$x)
    reference <- function(b) vapply(list(id, swap), function(g) {
      outcome <- data$y[g] - b * data$x[g]
      errors <- stats::lm.fit(design, outcome)$residuals
      abs(sum(weights * outcome)) / sqrt(sum((weights * errors)^2))
    }, numeric(1))
    values <- vapply(beta, reference, numeric(2))
    expect_equal(unname(as.matrix(randomization_distribution(fit, beta)$x)), values,
                 tolerance = 1e-7)
    expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, beta),
                 (1 + (values[2L, ] >= values[1L, ])) / 2)
    crossing <- function(interval) stats::uniroot(function(b) diff(reference(b)),
                                                  interval, tol = 1e-12)$root
    expected <- c(crossing(c(-3, -0.8)), crossing(c(-0.8, 0)))
    interval <- result$confidence_interval
    expect_equal(c(interval$lower_bound, interval$upper_bound), expected, tolerance = 1e-7)
  }
})

test_that("direct pivotal permutations use residuals fitted with the supplied basis", {
  data <- data.frame(x = c(0, 1, 0, 0), y = c(0, 0, 1, -1))
  rows <- seq_len(nrow(data))
  cycle <- c(2L, 3L, 1L, 4L)
  indices <- cbind(rows, cycle, order(cycle))
  # The identity-only basis fits y on (1, x). Its residuals equal y exactly.
  # For the forward cycle, fitting the permuted y instead gives variance 1/24.
  weights <- data$x - mean(data$x)
  variance <- vapply(seq_len(ncol(indices)), function(g) {
    sum((weights * data$y[indices[, g]])^2)
  }, numeric(1L))
  expect_identical(variance, c(1/8, 5/8, 1/8))
  fit <- function(backend) exactt(y ~ x, data, parameter = "x", n_blocks = 2L,
    studentize = TRUE, alternative = "greater", optimization = "none",
    control = exactt_control(denominator = "pivotal",
      backend = backend, permutation_indices = indices, basis_indices = matrix(rows),
      canonical_ordering = FALSE, comparison_tolerance = 0))
  check <- function(fit) {
    result <- fit$results$x
    comparison <- result$statistic$comparison
    expect_equal(comparison$denominator[1L, ], variance)
    expect_equal(comparison$denominator_delta[1L, ], variance - variance[1L])
    expect_equal(result$statistic$sigma, sqrt(variance))
    expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, c(-1, -0.5, 0.5)),
                 c(1/3, 2/3, 1))
    # The identity and forward-cycle numerators are -3*beta/4 and 1+beta/4.
    interval <- confint(fit, level = 0.5)$x
    expect_equal(c(interval$lower_bound, interval$upper_bound),
                 c(-4 / (1 + 3 * sqrt(5)), Inf))
  }
  check(fit("R"))
  if (exactt:::.native_kernels_available()) check(fit("Rcpp"))
})

test_that("a comparison projector reuses its final QR for multiple responses", {
  x <- seq_len(8L)
  design <- cbind(1, x, x + 1e-9 * (-1)^x)
  responses <- cbind(y = cos(x), x = sin(x))
  shift <- c(x[-1L], x[1L])
  later <- responses[shift, ] - responses
  projector <- exactt:::.comparison_design_projector(design)
  reference <- qr(design, tol = max(dim(design)) * .Machine$double.eps)
  expect_identical(projector$rank, 3L)
  for (values in list(responses[, 1L, drop = FALSE], responses, later)) {
    expect_identical(exactt:::.comparison_residuals(projector, values),
                     matrix(qr.resid(reference, values), nrow(design)))
  }
  empty <- matrix(numeric(), nrow(design), 0L)
  no_columns <- exactt:::.comparison_design_projector(empty)
  saturated <- exactt:::.comparison_design_projector(diag(nrow(design)))
  expect_identical(exactt:::.comparison_residuals(no_columns, responses), responses)
  expect_true(identical(exactt:::.comparison_residuals(saturated, responses),
                        responses * 0, num.eq = FALSE))
})

test_that("the generated six-row pivotal fit agrees with exact block-swap inference", {
  skip_if_not_installed("gmp")
  data <- data.frame(x = c(0, 1, 2, 0, 1, 2 + 2^-15), y = c(1, -1, 2, 4, 3, 1))
  swap <- c(4:6, 1:3)
  control <- exactt_control(denominator = "pivotal",
    canonical_ordering = FALSE, permutation_algorithm = "heap")
  fit <- function(control) exactt(y ~ x, data, parameter = "x", n_blocks = 2L,
    alternative = "two_sided", studentize = TRUE, optimization = "none", control = control)
  generated <- fit(control)
  result <- generated$results$x
  comparison <- result$statistic$comparison

  indices <- cbind(1:6, swap)
  control$permutation_indices <- indices
  control$basis_indices <- indices
  supplied <- fit(control)
  expect_equal(supplied$results$x$statistic$sigma, result$statistic$sigma)

  # The constant, the centered orbit sum, and the orbit difference are
  # mutually orthogonal. Project onto each using exact rational arithmetic.
  x <- gmp::as.bigq(data$x)
  y <- gmp::as.bigq(data$y)
  weights <- x - sum(x) / 6
  orbit_sum <- weights + weights[swap]
  orbit_difference <- weights - weights[swap]
  residual <- y - sum(y) / 6 - orbit_sum * sum(orbit_sum * y) / sum(orbit_sum^2) -
    orbit_difference * sum(orbit_difference * y) / sum(orbit_difference^2)
  variance <- sum((weights * residual)^2)
  expect_true(sum((weights[swap] * residual)^2) == variance)
  expect_equal(unname(comparison$denominator[1L, ]), rep(as.numeric(variance), 2L))
  expect_lt(abs(comparison$denominator_delta[1L, 2L]),
            64 * .Machine$double.eps * as.numeric(variance))

  # The exact standard errors cancel. Solve both affine comparisons at the
  # package's default tolerance and evaluate the ranks independently.
  k <- 1 - gmp::as.bigq(control$comparison_tolerance)
  b_id <- sum(weights * y)
  b_g <- sum(weights * y[swap])
  m_id <- -sum(weights * x)
  m_g <- -sum(weights * x[swap])
  crossings <- as.numeric(c((b_g - k * b_id) / (k * m_id - m_g),
                            -(b_g + k * b_id) / (m_g + k * m_id)))
  beta <- gmp::as.bigq(c(-33000, -32760, -1, 0))
  p <- (1 + (abs(b_g + m_g * beta) >= k * abs(b_id + m_id * beta))) / 2
  expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, as.numeric(beta)), p)
  expect_equal(result$p_value, p[4L])
  expect_equal(c(result$confidence_interval$lower_bound, result$confidence_interval$upper_bound),
               c(-Inf, Inf))
  interval <- confint(generated, level = 0.5)$x
  # The far crossing divides by the difference of two nearly equal slopes.
  expect_lt(abs(interval$lower_bound - crossings[1L]), 1)
  expect_equal(interval$upper_bound, crossings[2L], tolerance = 1e-12)
})

test_that("direct pivotal scales equal the square roots of their stored variances", {
  # The scaled norm of (2, 3) and sqrt(13) can round to adjacent doubles.
  value <- exactt:::.direct_pivotal_columns(c(2, 3), c(1, 1), matrix(1:2))
  expect_identical(value$variance, 13)
  expect_identical(value$sigma, sqrt(13))

  data <- direct_nuisance_symmetry_data()
  rows <- seq_len(nrow(data))
  data$y <- (rows * (rows + 1L)) %% 11L
  modes <- if (exactt:::.native_kernels_available()) c("R", "auto", "Rcpp") else "R"
  for (supplied in c(FALSE, TRUE)) {
    for (mode in modes) {
      control <- exactt_control(denominator = "pivotal",
        backend = mode, canonical_ordering = FALSE, permutation_algorithm = "heap")
      if (supplied) {
        # These forward shifts extend beyond the supplied identity-only basis.
        control$permutation_indices <- cbind(rows, c(rows[-1L], 1L), c(rows[-(1:2)], 1:2))
        control$basis_indices <- matrix(rows)
      }
      fit <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 3L,
        alternative = "greater", optimization = "none", studentize = TRUE, control = control)
      statistic <- fit$results$x$statistic
      comparison <- statistic$comparison
      expected <- sqrt(comparison$denominator[1L, ])
      expect_identical(comparison$denominator_factor[1L, ], expected)
      expect_identical(statistic$sigma, expected)
      if (mode == "R") reference <- statistic else expect_identical(statistic, reference)
    }
  }
})

test_that("pivotal standard errors must be positive and finite", {
  indices <- cbind(1:3, c(2L, 3L, 1L))
  # The permuted weights have no overlap with the nonzero residual.
  expect_error(exactt:::.direct_pivotal_columns(c(1, 0, 0), c(2, 0, 0), indices),
               "denominator is zero or non-finite")
  expect_error(exactt:::.direct_pivotal_columns(c(1, 1, 1), rep(2^512, 3), indices),
               "denominator is zero or non-finite")
  # A positive standard error is valid even when squaring passes through subnormals.
  small <- exactt:::.direct_pivotal_columns(c(1, 1, 1), rep(2^-520, 3), indices)
  expect_identical(small$sigma, rep(sqrt(3 * 2^-1040), 2))
})

test_that("sign-reversed numerator symmetries preserve studentized absolute ties", {
  data <- data.frame(x = c(-1, 1, 1, -1), y = c(2, 0, 3, 7))
  for (denominator in c("pivotal", "keep_x1", "annihilate_x1")) {
    for (alternative in c("two_sided", "greater", "less")) {
      fit <- exactt(
        y ~ x, data = data, parameter = "x", n_blocks = 2L,
        optimization = "none", studentize = TRUE, alternative = alternative,
        control = exactt_control(denominator = denominator, canonical_ordering = FALSE)
      )
      result <- fit$results$x
      if (denominator != "pivotal") {
        expect_true(result$statistic$comparison$opposite_numerator[[2L]])
      }
      expect_true(all(result$statistic$comparison$denominator_delta == 0))
      if (alternative == "two_sided") expect_equal(result$pvalue_curve$pvals, 1)
      beta <- c(-5, -1.5, 0, 5)
      values <- as.matrix(randomization_distribution(fit, beta)$x)
      expected <- direct_oracle_pvalue(values, alternative)
      expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, beta),
                   unname(expected))
    }
  }
})

test_that("undefined denominators are not silently excluded from counts", {
  expect_error(exactt(
    y ~ x, data = data.frame(y = c(0, 1), x = c(0, 1)), parameter = "x",
    n_blocks = 2L, optimization = "none", studentize = TRUE,
    control = exactt_control()
  ), "denominator is zero")
  fixture <- direct_line_fixture(c(0, 1), c(0, 1))
  fixture$denominator_factor[, 2L] <- c(1, -1, 0)
  expect_error(exactt:::.build_direct_pvalue_curve(fixture, "greater"),
               "vanishes at a null value")
})


test_that("roundoff cannot conceal an exactly singular studentizing denominator", {
  # At beta=2 the identity residual is exactly y-2*x=0. Normalization used
  # to invent a tiny perpendicular component and return p=1 on all reals.
  # One inference action isolates this error from other permutation checks.
  expect_error(exactt(
    y ~ x, data = data.frame(x = 1:12, y = 2 * (1:12)), parameter = "x",
    n_blocks = 3L, optimization = "none", studentize = TRUE,
    control = exactt_control(denominator = "keep_x1",
                              n_perms = 1L, canonical_ordering = FALSE)
  ), "denominator.*(indistinguishable|vanishes)")
  # Near-collinearity is not silently certified as exact collinearity either.
  expect_error(exactt:::.direct_weighted_quadratic(c(1, 2, 3),
    c(1, 2, 3 + 2^-45)), "numerically indistinguishable")
  # Clearly positive-domain quadratics and constant denominators remain usable.
  expect_true(exactt:::.direct_weighted_quadratic(c(1, 0), c(0, 1))$factor[[3L]] > 0)
  expect_equal(exactt:::.direct_weighted_quadratic(c(1, 2), c(0, 0))$factor,
               c(sqrt(5), 0, 0))
})


test_that("the original saturated fixture reports unresolved denominator domain", {
  expect_error(exactt(
    y ~ x + z1 + z2 + z3, data = direct_degenerate_data(), parameter = "x",
    n_blocks = 5L, optimization = "none", studentize = TRUE,
    control = exactt_control(denominator = "keep_x1",
                              canonical_ordering = FALSE)
  ), "numerically indistinguishable")
})
