.pivotal_block_draw <- function(n = 20L) {
  set.seed(274)
  data.frame(x = rnorm(n), y = rnorm(n), z1 = rnorm(n), z2 = rnorm(n))
}

.fit_four_pivotal_blocks <- function(data, alternative = "greater", ...) {
  exactt(y ~ x + z1 + z2, data, parameter = "x", n_blocks = 4L,
         studentize = TRUE, alternative = alternative, optimization = "none",
         control = exactt_control(denominator = "pivotal", canonical_ordering = FALSE,
                                  permutation_algorithm = "heap", ...))
}

test_that("full-rank nuisance block contrasts give a flat pivotal p-value of one", {
  data <- .pivotal_block_draw()
  nulls <- c(-1, 0, 1)
  # The four blocks have identical residuals at corresponding positions.
  # Regressing the five position-wise means gives their common values.
  means <- vapply(data, function(x) rowMeans(matrix(x, nrow = 5L)), numeric(5L))
  nuisance <- cbind(1, means[, c("z1", "z2")])
  weights <- qr.resid(qr(nuisance), means[, "x"])
  residuals <- qr.resid(qr(cbind(nuisance, means[, "x"])), means[, "y"])
  sigma <- sqrt(4 * sum((weights * residuals)^2))
  expected <- 4 * (sum(weights * means[, "y"]) - nulls * sum(weights^2)) / sigma

  for (backend in c("R", "Rcpp")) {
    for (tail in c("greater", "less", "two_sided")) {
      fit <- .fit_four_pivotal_blocks(data, tail, backend = backend)
      result <- fit$results$x
      expect_identical(result$p_value, 1)
      expect_identical(result$pvalue_curve$pvals, 1)
      interval <- confint(fit)$x
      expect_equal(c(interval$lower_bound, interval$upper_bound), c(-Inf, Inf))
      scores <- unname(as.matrix(randomization_distribution(fit, nulls)$x))
      expect_equal(scores[1L, ], if (tail == "two_sided") abs(expected) else expected)
      expect_identical(scores, matrix(rep(scores[1L, ], each = 24L), nrow = 24L))
    }
  }
})

test_that("six independent nuisance contrasts support six positions and fixed rows", {
  # Six contrasts exactly span six positions. Regressing on the full orbit
  # with SVD gives an independent reference for the common statistic.
  for (n in c(24L, 25L)) {
    data <- .pivotal_block_draw(n)
    fit <- .fit_four_pivotal_blocks(data, return_permutation_matrices = TRUE)
    result <- fit$results$x
    indices <- result$diagnostics$permutation_structure$permutation_indices
    expect_equal(dim(indices), c(n, 24L))
    if (n == 25L) expect_identical(indices[25L, ], rep(25L, 24L))
    orbit <- function(column) matrix(column[indices], nrow = n)
    nuisance <- cbind(1, orbit(data$z1), orbit(data$z2))
    outcome_design <- cbind(nuisance, orbit(data$x))
    residual <- function(y, design, rank) {
      decomposition <- svd(design, nv = 0L)
      expect_equal(sum(decomposition$d > 1e-8 * decomposition$d[1L]), rank)
      basis <- decomposition$u[, seq_len(rank), drop = FALSE]
      drop(y - basis %*% crossprod(basis, y))
    }
    weights <- residual(data$x, nuisance, 21L)
    errors <- residual(data$y, outcome_design, 22L)
    sigma <- sqrt(sum((weights * errors)^2))
    expect_equal(result$statistic$sigma, rep(sigma, 24L))
    expect_equal(result$statistic$b, rep(sum(weights * data$y) / sigma, 24L))
    expect_equal(result$statistic$m, rep(-sum(weights^2) / sigma, 24L))
    expect_identical(result$pvalue_curve$pvals, 1)
  }
})

test_that("the dimension count alone cannot establish pivotal ties", {
  data <- .pivotal_block_draw()
  # Both regressors repeat across the four blocks: all six contrasts are zero.
  data$z1 <- rep(data$z1[1:5], 4L)
  data$z2 <- rep(data$z2[1:5], 4L)
  fit <- .fit_four_pivotal_blocks(data)
  scores <- randomization_distribution(fit, 0)$x[, 1L]
  expect_equal(sum(scores >= scores[1L]), 22L)
  expect_equal(fit$results$x$p_value, 22 / 24)
})

test_that("a supplied identity-only basis does not inherit full-orbit pivotal ties", {
  data <- .pivotal_block_draw()
  swap <- c(16:20, 6:15, 1:5)
  fit <- .fit_four_pivotal_blocks(data, permutation_indices = cbind(1:20, swap),
                                 basis_indices = matrix(1:20))
  expect_equal(fit$results$x$p_value, 1/2)
})

test_that("full-rank block contrasts still require a defined pivotal statistic", {
  data <- .pivotal_block_draw()
  data$y <- 0
  expect_error(.fit_four_pivotal_blocks(data), "studentizing denominator is zero")
})

.repeated_treatment_data <- function() {
  set.seed(67)
  z <- rnorm(20)
  y <- rnorm(10)
  data.frame(x = rep(c(0, 1, 0, 1, 0), 4L), z = z, y = c(y, -y))
}

test_that("repeated treatment blocks give identical pivotal lines for every tail", {
  data <- .repeated_treatment_data()
  nulls <- c(-1, 0, 1)
  for (backend in c("R", "Rcpp", "auto")) {
    for (tail in c("less", "greater", "two_sided")) {
      fit <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 4L, studentize = TRUE,
        alternative = tail, optimization = "none", control = exactt_control(
          backend = backend, canonical_ordering = FALSE, return_permutation_matrices = TRUE))
      result <- fit$results$x
      expect_identical(result$p_value, 1)
      expect_identical(result$pvalue_curve$pvals, 1)
      expect_equal(confint(fit)$x, data.frame(lower_bound = -Inf, upper_bound = Inf))

      # Treatment repeats, but residuals of y can vary across blocks.
      # Compute the identity scale independently from the full nuisance orbit.
      actions <- result$diagnostics$permutation_structure$permutation_indices
      nuisance <- cbind(1, matrix(data$z[actions], nrow = nrow(data)))
      weights <- qr.resid(qr(nuisance), data$x)
      residuals <- qr.resid(qr(cbind(nuisance, data$x)), data$y)
      sigma <- sqrt(sum((weights * residuals)^2))
      expect_equal(result$statistic$sigma, rep(sigma, 24L))
      scores <- unname(as.matrix(randomization_distribution(fit, nulls)$x))
      expect_identical(scores, matrix(rep(scores[1L, ], each = 24L), nrow = 24L))
    }
  }
})

test_that("pivotal treatment ties use every ordered block of the generated design", {
  data <- .repeated_treatment_data()
  fit <- function(d, ..., optimization = "none", canonical_ordering = FALSE) {
    exactt(y ~ x + z, d, parameter = "x", n_blocks = 4L, studentize = TRUE,
      alternative = "greater", optimization = optimization,
      control = exactt_control(canonical_ordering = canonical_ordering, ...))
  }
  reordered <- fit(data, canonical_ordering = TRUE)
  expect_lt(min(reordered$results$x$pvalue_curve$pvals), 1)
  optimized <- fit(data, optimization = "basic", optimization_params = list(monitor = FALSE))
  expect_lt(min(optimized$results$x$pvalue_curve$pvals), 1)
  # A custom basis with only the identity leaves out other nuisance columns.
  supplied <- fit(data, basis_indices = matrix(1:20),
    permutation_indices = cbind(1:20, c(16:20, 6:15, 1:5)))
  expect_identical(supplied$results$x$p_value, 0.5)
  partial <- data
  partial$x[19L] <- 3
  expect_lt(min(fit(partial)$results$x$pvalue_curve$pvals), 1)
  data$y <- 0
  expect_error(fit(data), "studentizing denominator is zero")
})

test_that("matching pivotal treatment blocks can differ across strata and fixed rows", {
  set.seed(39)
  data <- data.frame(x = c(rep(1:5, 2L), 9, rep(11:16, 2L), -9),
                     y = rnorm(24), z = rnorm(24))
  config <- data.frame(n_observations = c(11L, 13L), n_blocks = c(2L, 2L))
  for (coupling in c("synchronized", "unsynchronized")) {
    fit <- exactt(y ~ x + z, data, parameter = "x", block_config = config,
      stratum_coupling = coupling, studentize = TRUE, optimization = "none",
      control = exactt_control(canonical_ordering = FALSE, comparison_tolerance = 0))
    expect_identical(fit$results$x$pvalue_curve$pvals, 1)
  }
})
