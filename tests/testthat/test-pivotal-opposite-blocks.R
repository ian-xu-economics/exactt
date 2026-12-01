# The first block is all zeros and the second all ones. Swapping them
# negates the projected regressor in a generated orbit with an intercept.
.pivotal_complement_data <- function() {
  set.seed(1)
  z <- rnorm(12L)
  data.frame(x = rep(0:1, each = 6L), z = z, y = z + rep(rnorm(6L), 2L))
}

.fit_pivotal_complement <- function(data, formula = y ~ x + z, n_blocks = 2L,
                                    alternative = "two_sided", ...) {
  exactt(formula, data, parameter = "x", n_blocks = n_blocks, optimization = "none",
         studentize = TRUE, alternative = alternative,
         control = exactt_control(canonical_ordering = FALSE, ...))
}

test_that("two-sided pivotal tests count complementary blocks as absolute ties", {
  data <- .pivotal_complement_data()
  nulls <- c(-10, 0, 0.159375, 10)
  for (backend in c("R", "Rcpp", "auto")) {
    fit <- .fit_pivotal_complement(data, backend = backend)
    result <- fit$results$x
    expect_identical(result$p_value, 1)
    expect_identical(result$pvalue_curve$pvals, 1)
    expect_equal(confint(fit)$x, data.frame(lower_bound = -Inf, upper_bound = Inf))
    statistic <- result$statistic
    signed <- exactt:::.evaluate_direct_randomization_statistic(statistic, nulls)
    expect_identical(signed[2L, ], -signed[1L, ])
    expect_identical(statistic$m[2L], -statistic$m[1L])
    expect_identical(statistic$sigma[2L], statistic$sigma[1L])
    expect_false(statistic$comparison$diagnostics$block_certificate)
    expect_equal(exactt:::.evaluate_direct_pvalue(statistic$comparison, c(-10, 10),
                                                  "greater"), c(0.5, 1))
  }
  signed_fit <- .fit_pivotal_complement(data, alternative = "greater")
  expect_equal(exactt:::.evaluate_pvalue_curve(signed_fit$results$x$pvalue_curve,
                                                c(-10, 10)), c(0.5, 1))
})

test_that("equal and opposite block permutations count separately among varying scores", {
  set.seed(18)
  a <- c(0, 1, 0.75, 0.375, 0.5, 0.125, 0)
  data <- data.frame(x = c(a, a, 1 - a, 1 - a), z = rnorm(28), y = rnorm(28))
  fit <- .fit_pivotal_complement(data, n_blocks = 4L, comparison_tolerance = 0,
                                 return_permutation_matrices = TRUE)
  result <- fit$results$x
  indices <- result$diagnostics$permutation_structure$permutation_indices
  permuted <- matrix(data$x[indices], nrow(data))
  opposite <- which(colSums(permuted != 1 - data$x) == 0L)
  expect_length(opposite, 4L)
  expect_identical(result$statistic$comparison$opposite_columns, opposite)
  expect_length(result$statistic$comparison$tied_columns, 3L)
  scores <- exactt:::.evaluate_direct_randomization_statistic(result$statistic, c(-1, 0, 1))
  expect_identical(scores[opposite, ], matrix(rep(-scores[1L, ], each = 4L), 4L))
  expected <- colMeans(abs(scores) >= rep(abs(scores[1L, ]), each = 24L))
  expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, c(-1, 0, 1)), expected)
  expect_gte(min(result$pvalue_curve$pvals), 8/24)
})

test_that("pivotal complement checks require exact sums and a justified projection", {
  data <- .pivotal_complement_data()
  fit <- .fit_pivotal_complement(data, y ~ x + z - 1)
  expect_null(fit$results$x$statistic$comparison$opposite_columns)
  # A zero sum gives opposite weights even without a fitted intercept.
  centered <- transform(data, x = 2 * x - 1)
  fit <- .fit_pivotal_complement(centered, y ~ x + z - 1)
  expect_identical(fit$results$x$pvalue_curve$pvals, 1)
  expect_identical(fit$results$x$statistic$comparison$opposite_columns, 2L)

  permutation <- cbind(1:12, c(7:12, 1:6))
  fit <- .fit_pivotal_complement(data, permutation_indices = permutation,
                                 basis_indices = matrix(1:12))
  expect_null(fit$results$x$statistic$comparison$opposite_columns)
  data$x[1L] <- 2^-54
  expect_true(all(data$x + data$x[permutation[, 2L]] == 1))
  fit <- .fit_pivotal_complement(data)
  expect_null(fit$results$x$statistic$comparison$opposite_columns)
})
