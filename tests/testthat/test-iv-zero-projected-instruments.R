# The first excluded instrument is a block permutation of w, so GX2 contains it.
.iv_orbit_rank_data <- function() {
  set.seed(9)
  w <- rnorm(32)
  z <- w[c(9:16, 1:8, 17:32)]
  data.frame(w = w, z = z, x = z + rnorm(32), y = rnorm(32))
}

.iv_orbit_rank_fit <- function(data, formula = y ~ x + w | z + w, studentize = FALSE, ...) {
  exactt(formula, data, parameter = "x", n_blocks = 4L, optimization = "none",
         studentize = studentize, control = exactt_control(canonical_ordering = FALSE, ...))
}

test_that("one instrument in GX2 gives zero IV moments at every null", {
  data <- .iv_orbit_rank_data()
  fit <- .iv_orbit_rank_fit(data)
  result <- fit$results$x
  expect_identical(result$p_value, 1)
  expect_identical(result$pvalue_curve$pvals, 1)
  expect_identical(confint(fit)$x, data.frame(lower_bound = -Inf, upper_bound = Inf))
  expect_true(all(result$diagnostics$z_annihilated == 0))
  scores <- as.matrix(randomization_distribution(fit, c(-4, 0, 2))$x)
  expect_identical(unname(scores), matrix(0, 24L, 3L))
  expect_error(.iv_orbit_rank_fit(data, studentize = TRUE), "covariance matrix is singular.*rank by 0")

  data$z2 <- data$w[c(1:8, 17:24, 9:16, 25:32)]
  fit <- .iv_orbit_rank_fit(data, y ~ x + w | z + z2 + w)
  expect_true(all(fit$results$x$diagnostics$z_annihilated == 0))
  expect_identical(fit$results$x$pvalue_curve$pvals, 1)
  expect_error(.iv_orbit_rank_fit(data, y ~ x + w | z + z2 + w, TRUE),
               "covariance matrix is singular.*rank by 0")
})

test_that("unstudentized IV preserves all nonzero instrument coordinates", {
  data <- .iv_orbit_rank_data()
  set.seed(211)
  data$q <- rnorm(nrow(data))
  data$q2 <- 2 * data$q + data$z
  data$x <- data$x + data$q
  nulls <- c(-1, 0, 2)
  one <- .iv_orbit_rank_fit(data, y ~ x + w | q + w)
  reference <- as.matrix(randomization_distribution(one, nulls)$x)

  with_zero <- .iv_orbit_rank_fit(data, y ~ x + w | q + z + w)
  expect_true(all(with_zero$results$x$diagnostics$z_annihilated[, "z"] == 0))
  expect_equal(as.matrix(randomization_distribution(with_zero, nulls)$x), reference)
  expect_equal(with_zero$results$x$pvalue_curve, one$results$x$pvalue_curve)

  # Q q2 = 2 Q q, so adding this nonzero, dependent moment scales the score by five.
  both <- .iv_orbit_rank_fit(data, y ~ x + w | q + q2 + w)
  expect_equal(as.matrix(randomization_distribution(both, nulls)$x), 5 * reference)
  expect_error(.iv_orbit_rank_fit(data, y ~ x + w | q + z + w, TRUE),
               "covariance matrix is singular.*rank by 1")
  expect_error(.iv_orbit_rank_fit(data, y ~ x + w | q + q2 + w, TRUE),
               "covariance matrix is singular.*rank by 1")
})

test_that("IV rank uses the supplied nuisance basis", {
  data <- .iv_orbit_rank_data()
  rows <- seq_len(nrow(data))
  indices <- cbind(rows, c(9:16, 1:8, 17:32))
  fit <- .iv_orbit_rank_fit(data, studentize = TRUE, permutation_indices = indices,
                            basis_indices = matrix(rows))
  weights <- fit$results$x$diagnostics$z_annihilated
  expect_equal(as.numeric(weights), as.numeric(qr.resid(qr(cbind(1, data$w)), data$z)))
  expect_gt(sum(weights^2), 0)
})
