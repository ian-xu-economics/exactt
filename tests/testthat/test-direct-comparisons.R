test_that("the control has no comparison-method selector and OLS always uses direct", {
  expect_false("comparison_method" %in% names(formals(exactt_control)))
  expect_false("comparison_method" %in% names(exactt_control()))
  expect_error(exactt_control(comparison_method = "legacy"), "unused argument")
  expect_identical(fit_direct_example()$results$x$statistic$comparison$version, 1L)
  expect_identical(fit_direct_example(TRUE)$results$x$statistic$comparison$version, 2L)
})

test_that("numerator gaps preserve their permutation direction and sign", {
  fit <- fit_direct_example()
  result <- fit$results$x
  comparison <- result$statistic$comparison
  indices <- result$diagnostics$permutation_structure$permutation_indices
  v <- as.numeric(result$diagnostics$x1_annihilated)
  y <- model.response(result$row_permuted_data)
  x <- result$row_permuted_data$x
  non_involutions <- 0L
  for (g in seq_len(ncol(indices))) {
    p <- indices[, g]
    inverse <- order(p)
    if (!identical(p, inverse)) non_involutions <- non_involutions + 1L
    expect_equal(unname(comparison$numerator[1L, g]), sum((v[inverse] - v) * y))
    expect_equal(unname(comparison$numerator[2L, g]), sum((v[inverse] - v)^2) / 2)
    expect_equal(unname(comparison$numerator[2L, g]), -sum(v * x[p]) + sum(v * x))
  }
  expect_gt(non_involutions, 0L)
  expect_true(all(comparison$numerator[2L, ] >= 0))
})

test_that("exact block saturation resolves repeated-profile degeneracy", {
  positive_data <- direct_degenerate_data()
  # Preserve the nuisance/design certificate while adding an invariant outcome
  # component that makes the keep-X1 denominator's minimum genuinely positive.
  positive_data$y <- positive_data$y + (seq_len(nrow(positive_data)) %% 6)^2
  for (studentize in c(FALSE, TRUE)) {
    for (denominator in if (studentize) c("keep_x1", "annihilate_x1") else "pivotal") {
      fit <- exactt(
        y ~ x + z1 + z2 + z3, data = positive_data, parameter = "x",
        n_blocks = 5L, optimization = "none", studentize = studentize,
        control = exactt_control(denominator = denominator,
                                  canonical_ordering = FALSE,
                                  return_permutation_matrices = TRUE)
      )
      result <- fit$results$x
      comparison <- result$statistic$comparison
      if (studentize && denominator == "keep_x1") {
        # Independent full-orbit lm.fit residualization, not denominator_factor.
        indices <- result$diagnostics$permutation_structure$permutation_indices
        nuisance <- model.matrix(~ z1 + z2 + z3, positive_data)
        orbit <- do.call(cbind, lapply(seq_len(ncol(nuisance)), function(j) {
          matrix(nuisance[, j][indices], nrow(indices))
        }))
        v <- lm.fit(orbit, positive_data$x)$residuals
        a <- v * lm.fit(orbit, positive_data$y)$residuals
        c <- v * lm.fit(orbit, positive_data$x)$residuals
        minimum <- sum((a - c * sum(a * c) / sum(c^2))^2)
        expect_gt(minimum, 800) # Independently computed minimum is about 882.56.
      }
      expect_true(comparison$diagnostics$block_certificate)
      expect_true(all(comparison$numerator[1:2, ] == 0))
      expect_true(all(comparison$denominator_delta == 0))
      expect_equal(result$pvalue_curve$pvals, 1)
      expect_equal(result$confidence_interval$lower_bound, -Inf)
      expect_equal(result$confidence_interval$upper_bound, Inf)
      values <- as.matrix(randomization_distribution(fit, c(-10, 0, 10))$x)
      expect_true(all(apply(values, 2L, function(x) all(x == x[[1L]]))))
    }
  }
})

test_that("modular certificates interpret binary inputs before subtraction", {
  prime <- 65521
  residues <- exactt:::.comparison_double_residues(c(0, 1, -1, 0.5, 2^-1074), prime)
  expect_equal(residues[1:4], c(0, 1, prime - 1, (prime + 1) / 2))
  expect_equal(residues[[5L]], exactt:::.comparison_modular_power(
    2, (-1074) %% (prime - 1), prime
  ))
  # These doubles differ by exactly one although both have large magnitudes.
  large <- exactt:::.comparison_double_residues(c(2^53 - 1, 2^53 - 2), prime)
  expect_equal((large[[1L]] - large[[2L]]) %% prime, 1)
  expect_equal(exactt:::.comparison_modular_rank(diag(3), prime), 3L)
  expect_equal(exactt:::.comparison_modular_rank(matrix(1, 3, 4), prime), 1L)
})

test_that("nuisance signatures compare exact differences rather than rounded highs", {
  x <- c(1, 1)
  z <- c(0, 2^-54)
  expect_identical(x - z, c(1, 1))
  expect_identical(exactt:::.comparison_exact_difference_signature(x, z), 1:2)
  expect_identical(exactt:::.comparison_exact_difference_signature(
    c(2, 5, 3, 6), c(1, 4, 1, 4)
  ), c(1L, 1L, 3L, 3L))
  expect_null(exactt:::.comparison_exact_difference_signature(
    .Machine$double.xmax, -.Machine$double.xmax
  ))
  # Ordinary continuous designs usually leave no repeated adjusted profiles.
  expect_length(exactt:::.comparison_nuisance_signatures(
    c(1, 4, 9), matrix(c(0.1, 0.2, 0.4), ncol = 1L)
  ), 0L)
})

test_that("nuisance symmetries certify individual permutations without saturation", {
  beta <- c(-3, -0.5, 0, 0.7, 2)
  for (sign in c(1, -1)) {
    data <- direct_nuisance_symmetry_data(sign)
    for (mode in c("none", "keep_x1", "annihilate_x1")) {
      studentize <- mode != "none"
      denominator <- if (studentize) mode else "pivotal"
      for (alternative in c("greater", "less", "two_sided")) {
        fit <- exactt(
          y ~ x + z, data = data, parameter = "x", n_blocks = 3L,
          optimization = "none", studentize = studentize, alternative = alternative,
          control = exactt_control(
            denominator = denominator,
            canonical_ordering = FALSE, return_permutation_matrices = TRUE,
            return_permuted_data = TRUE
          )
        )
        result <- fit$results$x
        comparison <- result$statistic$comparison
        # Enumeration order differs between Heap and RcppAlgos. Identify the
        # known first-two-block swap from its action, independently of the
        # certificate flags whose correctness is under test.
        indices <- result$diagnostics$permutation_structure$permutation_indices
        expected_swap <- c(7:12, 1:6, 13:18)
        swap_column <- which(vapply(seq_len(ncol(indices)), function(g) {
          identical(as.integer(indices[, g]), as.integer(expected_swap))
        }, logical(1L)))
        expect_length(swap_column, 1L)
        expect_false(comparison$diagnostics$block_certificate)
        expect_identical(which(comparison$diagnostics$nuisance_symmetry), swap_column)
        expect_true(all(comparison$numerator[1:2, swap_column] == 0))
        expect_true(all(comparison$denominator_delta[, swap_column] == 0))
        expect_true(any(comparison$numerator[2L, -c(1L, swap_column)] > 0))

        # Independently refit each statistic, imposing only the exact tie proved
        # by this integer fixture to avoid reranking residualization roundoff.
        values <- direct_ols_oracle(fit, beta, studentize, denominator)
        values[swap_column, ] <- values[1L, ]
        expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, beta),
                     unname(direct_oracle_pvalue(values, alternative)))
      }
    }
  }
})

test_that("a structural certificate cannot conceal a conflicting projection", {
  x <- matrix(c(1, 4, 9), ncol = 1L)
  nuisance <- matrix(c(0, 3, 7), ncol = 1L)
  indices <- cbind(1:3, c(2L, 1L, 3L))
  context <- list(numerator_invariant = TRUE, group_invariant = TRUE,
                  block_certificate = FALSE,
                  nuisance_signatures = exactt:::.comparison_nuisance_signatures(
                    x, nuisance
                  ))
  # This deliberately incorrect residual vector violates the exact symmetry
  # of x-z. The engine must reject it rather than silently impose a tie.
  expect_error(exactt:::.compute_direct_statistic_engine(
    matrix(c(2, 0, 5), ncol = 1L), x, nuisance, indices, indices, x,
    studentize = FALSE, denominator = "pivotal",
    control = exactt_control(), context = context
  ), "conflicts with an exact nuisance-symmetry")
})

test_that("small genuine slope gaps retain distant crossings", {
  h <- 2^-40
  fit <- exactt(
    y ~ 0 + x, data = data.frame(y = c(0, 1), x = c(1, 1 + h)),
    parameter = "x", n_blocks = 2L, optimization = "none", studentize = FALSE,
    alternative = "greater",
    control = exactt_control(comparison_tolerance = 0,
                              canonical_ordering = FALSE)
  )
  result <- fit$results$x
  gap <- result$statistic$comparison$numerator[, 2L]
  expect_identical(unname(gap[[2L]]), h^2)
  expect_equal(result$pvalue_curve$beta0.end[[1L]], 1 / h)
  expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, c(0, 2 / h)),
               c(0.5, 1))
  # Independent analytic oracle: delta_N(beta) = -h + beta*h^2.
  # Both reconstructed slopes round to the same double, so inference must
  # retain the separately computed gap rather than subtract reporting fields.
  expect_identical(result$statistic$m[[1L]], result$statistic$m[[2L]])
  beta <- c(0, 1 / h, 2 / h)
  expected <- (1 + as.numeric(-h + beta * h^2 >= 0)) / 2
  expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, beta), expected)
  expect_equal(exactt:::.evaluate_direct_pvalue(
    result$statistic$comparison, beta, "greater"), expected)
})

test_that("direct unstudentized weights retain the independent direction in a near-collinear orbit", {
  data <- data.frame(x = c(2, 5, 1, 0, 4, 3), y = c(1, -1, 2, 4, 3, 1),
                     z = c(0, 1, 2, 0, 1, 2 + 2^-26))
  swap <- c(4:6, 1:3)
  # A well-scaled basis for 1, z, and g z gives independent reference weights.
  design <- cbind(1, (data$z + data$z[swap]) / 2, (data$z - data$z[swap]) * 2^26)
  expected <- stats::lm.fit(design, data$x)$residuals
  fit <- function(weights = NULL) exactt(y ~ x + z, data, parameter = "x", n_blocks = 2L,
    studentize = FALSE, optimization = "none", alternative = "two_sided", alpha = 0.5,
    control = exactt_control(comparison_tolerance = 0,
      canonical_ordering = FALSE, x1_annihilated = weights))
  computed <- fit()
  result <- computed$results$x
  expect_identical(result$statistic$comparison$diagnostics$nuisance_rank, 3L)
  expect_equal(as.numeric(result$diagnostics$x1_annihilated), expected, tolerance = 1e-7)
  beta <- c(-3, -1.5, 0)
  values <- function(w) vapply(beta, function(b) {
    outcome <- data$y - b * data$x
    abs(c(sum(w * outcome), sum(w * outcome[swap])))
  }, numeric(2L))
  expect_equal(unname(as.matrix(randomization_distribution(computed, beta)$x)),
               values(expected), tolerance = 1e-7)
  expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, beta), c(0.5, 1, 0.5))
  interval <- result$confidence_interval
  expect_equal(c(interval$lower_bound, interval$upper_bound), c(-2, -1/3), tolerance = 1e-7)

  custom <- c(1, -2, 3, 1, 4, 0)
  supplied <- fit(matrix(custom))
  expect_identical(as.numeric(supplied$results$x$diagnostics$x1_annihilated), custom)
  expect_equal(unname(as.matrix(randomization_distribution(supplied, beta)$x)), values(custom))
})

test_that("supplied residualized vectors use the defining slope difference", {
  x <- matrix(c(1, 3, 2), ncol = 1L)
  y <- matrix(c(2, 0, 5), ncol = 1L)
  v <- matrix(c(2, -1, 3), ncol = 1L)
  indices <- cbind(1:3, c(2L, 3L, 1L))
  statistic <- exactt:::.compute_statistic_engine(
    y, x, matrix(numeric(0), 3L, 0L), indices, indices, v,
    studentize = FALSE, denominator = "pivotal", alternative = "greater",
    control = exactt_control()
  )
  expect_false(statistic$comparison$diagnostics$numerator_invariant)
  permuted_x <- matrix(as.numeric(x)[indices], nrow(x))
  expect_equal(statistic$m, -as.numeric(crossprod(v, permuted_x)))
  expected <- -sum((v[order(indices[, 2L])] - v) * x)
  expect_equal(unname(statistic$comparison$numerator[2L, 2L]), expected)
})

test_that("direct pivotal slopes use squared gaps with generated or supplied indices", {
  data <- data.frame(
    x = c(2, 5, 1, 0, 4, 3), y = c(1, -1, 2, 4, 3, 1),
    z = c(0, 1, 2, 0, 1, 2 + 2^-26)
  )
  swap <- c(4:6, 1:3)
  indices <- cbind(1:6, swap)
  # The sum and scaled difference span the same nuisance orbit, with the
  # small independent direction now at unit scale for the reference fits.
  z <- data$z
  nuisance <- cbind(1, (z + z[swap]) / 2, (z - z[swap]) * 2^26)
  x <- data$x
  reference_weights <- qr.resid(qr(nuisance), x)
  full <- cbind(nuisance, (x + x[swap]) / 2, (x - x[swap]) / 2)
  residuals <- qr.resid(qr(full), data$y)
  reference_sigma <- sqrt(c(sum((reference_weights * residuals)^2),
                            sum((reference_weights * residuals[swap])^2)))
  fit <- function(indices = NULL, backend = "R") {
    exactt(y ~ x + z, data, parameter = "x", n_blocks = 2L, studentize = TRUE, alpha = 0.5,
      optimization = "none", control = exactt_control(canonical_ordering = FALSE, permutation_algorithm = "heap", backend = backend,
        permutation_indices = indices, basis_indices = indices)
    )$results$x
  }
  local_mocked_bindings(.comparison_projection_is_invariant = function(...) {
    stop("Unexpected pivotal commutation check")
  }, .package = "exactt")
  modes <- if (exactt:::.native_kernels_available()) c("R", "Rcpp") else "R"
  for (mode in modes) {
    generated <- fit(backend = mode)
    weights <- generated$diagnostics$x1_annihilated
    w <- as.numeric(weights)
    squared_gap <- sum((w[swap] - w)^2) / 2
    expect_equal(w, reference_weights, tolerance = 1e-7)
    custom <- fit(indices = indices, backend = mode)
    expect_equal(custom$p_value, generated$p_value, tolerance = 0)
    expect_equal(custom$confidence_interval, generated$confidence_interval, tolerance = 0)
    for (computed in list(generated, custom)) {
      comparison <- computed$statistic$comparison
      expect_identical(comparison$diagnostics$nuisance_rank, 3L)
      expect_equal(computed$statistic$sigma, reference_sigma, tolerance = 1e-7)
      expect_equal(exactt:::.evaluate_pvalue_curve(computed$pvalue_curve, c(-3, -1, 0)),
                   c(0.5, 1, 0.5))
      interval <- computed$confidence_interval
      expect_equal(c(interval$lower_bound, interval$upper_bound), c(-2, -1/3),
                   tolerance = 1e-7)
      expect_equal(unname(comparison$identity[2L]), -sum(w^2), tolerance = 1e-14)
      expect_equal(unname(comparison$numerator[2L, 2L]), squared_gap, tolerance = 1e-14)
      expect_equal(unname(comparison$numerator[4L, 2L]), -sum((w[swap] + w)^2) / 2,
                   tolerance = 1e-14)
    }
  }
})

test_that("the nonpivotal denominator audit detects a noninvariant subspace", {
  projector <- exactt:::.comparison_design_projector(matrix(c(1, 0, 0), 3L))
  expect_true(exactt:::.comparison_projection_is_invariant(
    projector, matrix(1:3, 3L)
  ))
  expect_false(exactt:::.comparison_projection_is_invariant(
    projector, cbind(1:3, c(2L, 3L, 1L))
  ))
})

test_that("projection audits check every action across bounded batches", {
  n <- 60L
  projector <- exactt:::.comparison_design_projector(
    cbind(1, rep(c(-1, 1), n / 2L))
  )
  shift <- c(2:n, 1L)
  basis <- cbind(seq_len(n), matrix(rep(shift, 1200L), nrow = n))
  expect_true(exactt:::.comparison_projection_is_invariant(projector, basis))
  # Only the last action breaks the alternating subspace. It must be audited
  # even though the earlier batches consist entirely of valid cyclic actions.
  basis[, ncol(basis)] <- c(2L, 1L, 3:n)
  expect_false(exactt:::.comparison_projection_is_invariant(projector, basis))
})
