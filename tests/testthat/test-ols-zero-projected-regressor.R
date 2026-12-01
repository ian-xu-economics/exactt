# The original regression is full rank. Exchanging blocks 1 and 2 of z
# reproduces x, so the nuisance orbit already contains the tested regressor.
.orbit_dependent_data <- function() {
  set.seed(1)
  x <- rnorm(24)
  data.frame(x = x, z = x[c(9:16, 1:8, 17:24)], y = rnorm(24))
}

.fit_orbit_dependent <- function(data, method = "unstudentized", alternative = "two_sided",
                                 formula = y ~ x + z, n_blocks = 3L, ...) {
  studentize <- method != "unstudentized"
  exactt(formula, data, parameter = "x", n_blocks = n_blocks,
    alternative = alternative, studentize = studentize, optimization = "none",
    control = exactt_control(denominator = if (studentize) method else "pivotal",
      canonical_ordering = FALSE, ...))
}

test_that("a dependent tested column gives zero unstudentized scores throughout", {
  data <- .orbit_dependent_data()
  for (alternative in c("two_sided", "greater", "less")) {
    fit <- .fit_orbit_dependent(data, alternative = alternative)
    result <- fit$results$x
    expect_identical(result$p_value, 1)
    expect_identical(result$pvalue_curve$pvals, 1)
    expect_equal(confint(fit)$x, data.frame(lower_bound = -Inf, upper_bound = Inf))
    scores <- unname(as.matrix(randomization_distribution(fit, c(-3, 0, 2))$x))
    expect_identical(scores, matrix(0, 6L, 3L))
  }
})

test_that("all studentizers reject a tested column in the nuisance orbit", {
  data <- .orbit_dependent_data()
  for (method in c("pivotal", "annihilate_x1", "keep_x1")) {
    expect_error(.fit_orbit_dependent(data, method), "0/0.*X1.*rank")
  }
})

test_that("the rank check also applies when nuisance contrasts span the blocks", {
  set.seed(274)
  z1 <- rnorm(20)
  data <- data.frame(z1 = z1, z2 = rnorm(20), y = rnorm(20),
                     x = z1[c(6:10, 1:5, 11:20)])
  fit <- .fit_orbit_dependent(data, formula = y ~ x + z1 + z2, n_blocks = 4L)
  scores <- unname(as.matrix(randomization_distribution(fit, c(0, 1))$x))
  expect_identical(scores, matrix(0, 24L, 2L))
  expect_error(.fit_orbit_dependent(data, "pivotal", formula = y ~ x + z1 + z2,
    n_blocks = 4L), "0/0.*X1.*rank")
})

test_that("QR distinguishes a linear combination from a resolvable new direction", {
  data <- .orbit_dependent_data()
  data$x <- data$x + data$z / 4
  # The dependence is through two orbit columns. The tiny perturbation
  # still leaves the augmented design at numerical rank six.
  data$x[1L] <- data$x[1L] + 2^-51
  fit <- .fit_orbit_dependent(data, return_permutation_matrices = TRUE)
  result <- fit$results$x
  indices <- result$diagnostics$permutation_structure$permutation_indices
  design <- cbind(1, matrix(data$z[indices], nrow(data)))
  tol <- max(dim(cbind(design, data$x))) * .Machine$double.eps
  expect_equal(qr(design, tol = tol)$rank, 6L)
  expect_equal(qr(cbind(design, data$x), tol = tol)$rank, 6L)
  expect_identical(result$pvalue_curve$pvals, 1)

  data$x[1L] <- data$x[1L] + 1e-10
  expect_equal(qr(cbind(design, data$x), tol = tol)$rank, 7L)
  for (method in c("unstudentized", "pivotal", "annihilate_x1", "keep_x1")) {
    fit <- .fit_orbit_dependent(data, method)
    expect_lt(min(fit$results$x$pvalue_curve$pvals), 1)
  }
})

test_that("independently supplied unstudentized weights still define the score", {
  data <- .orbit_dependent_data()
  weights <- seq_len(nrow(data))
  fit <- .fit_orbit_dependent(data, x1_annihilated = weights,
    return_permutation_matrices = TRUE)
  result <- fit$results$x
  indices <- result$diagnostics$permutation_structure$permutation_indices
  expected <- abs(drop(crossprod(weights, matrix(data$y[indices], nrow(data)))))
  scores <- randomization_distribution(fit, 0)$x[, 1L]
  expect_equal(unname(scores), expected)
  expect_equal(result$p_value, mean(expected >= expected[1L]))
  expect_lt(result$p_value, 1)
})
