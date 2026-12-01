test_that("fixed instrument blocks give the identity IV statistic at every null", {
  set.seed(7)
  w <- rnorm(32)
  z <- rep(c(0, 1, 0, 1, 0, 0, 1, 1), 4L)
  x <- z + rnorm(32)
  u <- matrix(sample.int(11, 24, replace = TRUE) - 6, 8L, 3L)
  data <- data.frame(y = c(u, -rowSums(u)), x = x, z = z, w = w)

  for (studentize in c(FALSE, TRUE)) {
    for (backend in c("R", "Rcpp", "auto")) {
      fit <- exactt(y ~ x + w | z + w, data, parameter = "x", n_blocks = 4L,
        studentize = studentize, optimization = "none",
        control = exactt_control(canonical_ordering = FALSE, backend = backend))
      result <- fit$results$x
      expect_identical(result$p_value, 1)
      expect_identical(result$pvalue_curve$pvals, 1)
      expect_equal(confint(fit)$x, data.frame(lower_bound = -Inf, upper_bound = Inf))
      expect_identical(unname(result$statistic$coefficient_gaps), matrix(0, 3L, 24L))
      distribution <- as.matrix(randomization_distribution(fit, c(-3, 0, 2))$x)
      expect_equal(unname(distribution), matrix(rep(distribution[1L, ], each = 24L), nrow = 24L),
                   tolerance = 0)
    }
  }
  data$y <- 0
  expect_error(exactt(y ~ x + w | z + w, data, parameter = "x", n_blocks = 4L,
    studentize = TRUE, optimization = "none", control = exactt_control(canonical_ordering = FALSE)),
    "covariance matrix is singular")
})

test_that("an IV action must preserve every instrument to reuse the identity", {
  set.seed(172)
  z1 <- rep(rnorm(8), 4L)
  pattern <- rnorm(8)
  z2 <- c(pattern, pattern, rnorm(16))
  w <- rnorm(32)
  data <- data.frame(y = rnorm(32), x = z1 + z2 + rnorm(32), z1 = z1, z2 = z2, w = w)
  nulls <- c(-0.9, 0, 2.1)
  for (studentize in c(FALSE, TRUE)) {
    fit <- exactt(y ~ x + w | z1 + z2 + w, data, parameter = "x", n_blocks = 4L,
      studentize = studentize, optimization = "none", control = exactt_control(
        canonical_ordering = FALSE, return_permutation_matrices = TRUE))
    result <- fit$results$x
    indices <- result$diagnostics$permutation_structure$permutation_indices
    fixed <- colSums(matrix(z2[indices], 32L) != z2) == 0L
    expect_equal(sum(fixed), 2L)
    expect_identical(colSums(result$statistic$coefficient_gaps != 0) == 0L, fixed)
    # Direct IV scores from the full group and the two excluded instruments.
    orbit <- function(column) matrix(column[indices], nrow(indices))
    nuisance <- cbind(1, orbit(w))
    instruments <- qr.resid(qr(nuisance), cbind(z1, z2))
    residuals <- qr.resid(qr(cbind(nuisance, orbit(data$x))), data$y)
    expected <- vapply(nulls, function(t) {
      apply(indices, 2L, function(p) {
        moments <- crossprod(instruments, (data$y - t * data$x)[p])
        if (!studentize) return(sum(moments^2))
        covariance <- crossprod(instruments * residuals[p])
        drop(crossprod(moments, solve(covariance, moments)))
      })
    }, numeric(ncol(indices)))
    expect_equal(unname(as.matrix(randomization_distribution(fit, nulls)$x)), unname(expected))
    expected[fixed, ] <- rep(expected[1L, ], each = sum(fixed))
    expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, nulls),
                 unname(colMeans(sweep(expected, 2L, expected[1L, ], ">="))))
  }

  # Under an incomplete user-supplied basis, the raw instrument equality
  # need not survive projection. Compare the actual projected instruments.
  indices <- cbind(1:32, c(9:16, 1:8, 17:32))
  for (studentize in c(FALSE, TRUE)) {
    fit <- exactt(y ~ x + w | z1 + z2 + w, data, parameter = "x",
      studentize = studentize, optimization = "none", control = exactt_control(
        canonical_ordering = FALSE, permutation_indices = indices, basis_indices = indices[, 1L, drop = FALSE]))
    expect_true(any(fit$results$x$statistic$coefficient_gaps[, 2L] != 0))
  }
})
