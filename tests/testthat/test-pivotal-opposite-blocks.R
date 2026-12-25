# The first block is all zeros and the second all ones. Swapping them
# negates the projected regressor in a generated orbit with an intercept.
.pivotal_complement_data <- function() {
  # Freeze the binary64 inputs used to derive the exact numerator and
  # crossing below. A one-bit change in a normal draw can reverse the sign.
  z <- c(-0x1.40be8dcb2f8f7p-1, 0x1.7819fdbd4cf06p-3, -0x1.abd78373ce57ap-1,
          0x1.986452991e538p+0, 0x1.516a7c3ee633p-2, -0x1.a4146e9a60afdp-1,
          0x1.f32099fd33d41p-2, 0x1.7a05b21cb7b8dp-1, 0x1.26ccd035ff319p-1,
         -0x1.38b7bbbda8b07p-2, 0x1.83041735347ecp+0, 0x1.8f3310bbd0c95p-2)
  y <- c(-0x1.3f68e64df7ce6p+0, -0x1.03f9a9551c1eap+1, 0x1.283edd171fa1cp-2,
          0x1.8ce38dbbe823bp+0, 0x1.40d64e14ce06p-2, 0x1.f9508ac7c2e8p-4,
         -0x1.120bc748988cep-3, -0x1.79f3b95385feep+0, 0x1.b361e11aaeadp+0,
         -0x1.66bacf32816fcp-2, 0x1.7edf0baaae738p+0, 0x1.556c0428a0b8cp+0)
  data.frame(x = rep(0:1, each = 6L), z = z, y = y)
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

test_that("paired nuisance projection preserves the sign of a small nonzero OLS numerator", {
  d <- .pivotal_complement_data()
  # The exact rational numerator/denominator from the input dyadics rounds here.
  expected <- -0x1.856b9fdde8acfp-59
  for (s in c(1, -1)) for (pivotal in c(FALSE, TRUE)) {
    dat <- transform(d, y = s * y)
    for (tol in c(0, 100 * .Machine$double.eps)) for (backend in c("R", "Rcpp")) {
      f <- exactt(y ~ x + z, dat, parameter = "x", n_blocks = 2L, optimization = "none",
                  studentize = pivotal, alternative = "greater",
                  control = exactt_control(canonical_ordering = FALSE,
                    backend = backend, comparison_tolerance = tol))
      expect_identical(f$results$x$p_value, if (s == 1) 1 else .5)
      expect_identical(unname(f$results$x$statistic$comparison$identity[[1L]]), s * expected)
    }
  }
  idx <- cbind(seq_len(12L), c(7:12, 1:6))
  # A near complement, an incomplete basis or a dropped odd nuisance direction
  # does not establish the paired projection formula.
  d$x[1L] <- 2^-20
  expect_null(exactt:::.paired_ols_identity(d$x, d$y, cbind(1,d$z), idx, 3L, 0))
  d$x[1L] <- 0
  expect_null(exactt:::.paired_ols_identity(d$x, d$y, cbind(1,d$z), idx[, 1L, drop=FALSE], 3L, 0))
  expect_null(exactt:::.paired_ols_identity(d$x, d$y, cbind(1,d$z), idx, 2L, 0))
})

test_that("fixed and reflected outcomes certify equal pivotal variances", {
  d <- data.frame(x = c(0,1,2,3, 2^-32,1,2,3), y = rep(c(1,4,-2,3), 2L))
  fitted <- function(d) exactt(y ~ x, d, parameter = "x", n_blocks = 2L,
    optimization = "none", alternative = "less",
    control = exactt_control(canonical_ordering = FALSE, comparison_tolerance = 0))$results$x
  out <- fitted(d)
  expect_identical(out$statistic$comparison$denominator_delta[1L,2L], 0)
  expect_equal(exactt:::.evaluate_pvalue_curve(out$pvalue_curve, c(-1,0,1)), c(1,1,.5))
  d$y[5:8] <- 8 - d$y[1:4]
  expect_identical(fitted(d)$statistic$comparison$denominator_delta[1L,2L], 0)
  d$y[5L] <- d$y[5L] + 2^-25
  expect_false(fitted(d)$statistic$comparison$denominator_delta[1L,2L] == 0)
})

test_that("shared pivotal scale preserves the exact side of a paired integer crossing", {
  data <- data.frame(x = rep(0:1, each = 6L), z = c(-2,1,3,-3,2,5,3,-1,2,4,-2,3),
    y = c(1,-3,5,7,-2,3,6,-7,0,4,9,8))
  # The signed numerators are +/- (334 - 195*beta)/66. The middle
  # binary64 is still below the exact rational root, the third is above.
  beta <- c(0x1.b67b67b67b67ap+0, 0x1.b67b67b67b67bp+0, 0x1.b67b67b67b67cp+0)
  for (scale in c(1, 1/8)) for (tolerance in c(0, 100*.Machine$double.eps)) {
    d <- transform(data, x = x*scale, y = y*scale)
    for (tail in c("greater", "less", "two_sided")) {
      fit <- .fit_pivotal_complement(d, alternative = tail, comparison_tolerance = tolerance)
      result <- fit$results$x
      expected <- switch(tail, greater = c(.5,.5,1), less = c(1,1,.5), two_sided = rep(1,3))
      expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve,beta), expected, tolerance = 0)
      expect_true(result$statistic$comparison$diagnostics$paired_common_scale)
      expect_equal(result$statistic$b[1L] * result$statistic$sigma[1L], 167/33*scale^2)
    }
  }
  data$x[1L] <- -1
  fit <- .fit_pivotal_complement(data, alternative = "greater")
  expect_null(fit$results$x$statistic$integer_numerator)
})

test_that("paired exact-numerator curves distinguish adjacent doubles and exact equality", {
  original <- .pivotal_complement_data()
  # These consecutive binary64s bracket the crossing of the unrounded pair.
  grid <- c(-0x1.49966b0ce2994p-60, -0x1.49966b0ce2993p-60)
  for (units in c(1, 1/8)) for (pivotal in c(FALSE, TRUE)) {
    d <- transform(original, x = units*x, y = units*y)
    for (tolerance in c(0, 100*.Machine$double.eps, .625)) for (tail in c("greater", "less", "two_sided")) {
      fit <- exactt(y ~ x + z, d, parameter = "x", n_blocks = 2L, optimization = "none",
        studentize = pivotal, alternative = tail, control = exactt_control(
          canonical_ordering = FALSE, comparison_tolerance = tolerance))
      result <- fit$results$x
      expected <- switch(tail, greater = c(.5,1), less = c(1,.5), two_sided = c(1,1))
      expect_identical(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, grid), expected)
      expect_identical(exactt:::.evaluate_direct_pvalue(result$statistic$comparison, grid, tail), expected)
      expect_identical(result$statistic$comparison$paired_boundary, list(floor = grid[1L], exact = FALSE))
    }
  }
  original$y <- rep(original$y[1:6], 2L)
  for (tail in c("greater", "less")) {
    result <- .fit_pivotal_complement(original, alternative = tail)$results$x
    expect_identical(result$statistic$comparison$paired_boundary, list(floor = 0, exact = TRUE))
    expect_identical(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, 0), 1)
  }
})
