.fit_outcome_in_orbit <- function(data, method = "unstudentized", alternative = "greater", ...) {
  studentize <- method != "unstudentized"
  exactt(y ~ x + z, data, parameter = "x", n_blocks = 4L,
    studentize = studentize, alternative = alternative, optimization = "none",
    control = exactt_control(denominator = if (studentize) method else "pivotal",
      canonical_ordering = FALSE, return_permutation_matrices = TRUE, ...))
}

.outcome_in_orbit_data <- function() {
  set.seed(80)
  x <- rnorm(32)
  z <- rnorm(32)
  data.frame(x = x, z = z, y = z[c(9:16, 1:8, 17:32)])
}

test_that("an outcome in GX2 zeros the intercepts and preserves the slopes", {
  data <- .outcome_in_orbit_data()
  for (alternative in c("greater", "less", "two_sided")) {
    fit <- .fit_outcome_in_orbit(data, alternative = alternative)
    result <- fit$results$x
    indices <- result$diagnostics$permutation_structure$permutation_indices
    design <- cbind(1, matrix(data$z[indices], nrow(data)))
    weights <- qr.resid(qr(design), data$x)
    slopes <- -drop(crossprod(weights, matrix(data$x[indices], nrow(data))))
    scores <- outer(slopes, c(-1, 0, 1))
    if (alternative == "two_sided") scores <- abs(scores)
    ranked <- sweep(scores, 2L, scores[1L, ], if (alternative == "less") "<=" else ">=")

    expect_identical(result$statistic$b, numeric(24L))
    expect_equal(result$statistic$m, slopes)
    expect_equal(unname(as.matrix(randomization_distribution(fit, c(-1, 0, 1))$x)), scores)
    expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, c(-1, 0, 1)),
                 colMeans(ranked))
    expect_identical(result$p_value, 1)
    expect_lt(min(colMeans(ranked)), 1)
  }
})

test_that("all studentizers reject an outcome in GX2 at zero", {
  data <- .outcome_in_orbit_data()
  for (method in c("pivotal", "annihilate_x1", "keep_x1")) {
    expect_error(.fit_outcome_in_orbit(data, method), "0/0.*beta0 = 0.*Adding Y.*rank")
  }
  data$y[1L] <- data$y[1L] + 1e-6
  expect_true(is.finite(.fit_outcome_in_orbit(data, "pivotal")$results$x$p_value))
})

test_that("supplied weights and incomplete nuisance bases retain nonzero intercepts", {
  data <- .outcome_in_orbit_data()
  n <- nrow(data)
  rows <- seq_len(n)
  indices <- cbind(rows, c(9:16, 1:8, 17:32))
  data$y <- data$z

  weights <- qr.resid(qr(cbind(1, data$z)), data$x)
  fit <- .fit_outcome_in_orbit(data, permutation_indices = indices, basis_indices = matrix(rows))
  expected <- c(0, sum(weights * data$y[indices[, 2L]]))
  expect_gt(abs(expected[2L]), 0.1)
  expect_equal(fit$results$x$statistic$b, expected)
  expect_identical(fit$results$x$statistic$b[[1L]], 0)
  expect_equal(unname(randomization_distribution(fit, 0)$x[, 1L]), expected)

  weights <- as.numeric(rows)
  fit <- .fit_outcome_in_orbit(data, x1_annihilated = weights)
  indices <- fit$results$x$diagnostics$permutation_structure$permutation_indices
  expected <- drop(crossprod(weights, matrix(data$y[indices], n)))
  expect_gt(abs(expected[1L]), 0.1)
  expect_equal(fit$results$x$statistic$b, expected)
})
