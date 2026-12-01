# Three six-row blocks. Swapping blocks 1 and 2 preserves x, while moving
# block 3 changes x. The nuisance regressor and outcome vary in all blocks.
.partially_matching_blocks <- function() {
  data <- direct_comparison_data()
  data$x <- data$x / 7
  data$x[7:12] <- data$x[1:6]
  data$x[13L] <- data$x[1L]  # The first entry alone cannot identify block 3.
  data
}

test_that("only label-preserving permutations tie in each OLS method", {
  data <- .partially_matching_blocks()
  nulls <- c(-10, -0.3, 0, 0.7, 10)
  for (method in c("unstudentized", "pivotal", "annihilate_x1", "keep_x1")) {
    studentize <- method != "unstudentized"
    denominator <- if (studentize) method else "pivotal"
    for (backend in c("R", "Rcpp")) {
      for (tail in c("greater", "less", "two_sided")) {
        fit <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 3L,
          studentize = studentize, alternative = tail, optimization = "none",
          control = exactt_control(denominator = denominator, backend = backend,
            comparison_tolerance = 0, canonical_ordering = FALSE,
            return_permuted_data = TRUE, return_permutation_matrices = TRUE))
        result <- fit$results$x
        indices <- result$diagnostics$permutation_structure$permutation_indices
        same <- colSums(matrix(data$x[indices], nrow(data)) != data$x) == 0
        expect_equal(sum(same), 2L)
        comparison <- result$statistic$comparison
        expect_identical(colSums(abs(comparison$numerator[1:2, , drop = FALSE])) == 0, same)
        expect_true(all(comparison$denominator_delta[, same] == 0))
        expect_identical(comparison$denominator_factor[, which(same)[2L]],
                         comparison$denominator_factor[, 1L])

        # Fit ordinary regressions at each null, then impose the known exact
        # tie in this reference count to avoid classifying two rounded scores.
        oracle <- direct_ols_oracle(fit, nulls, studentize, denominator)
        expect_equal(oracle[which(same)[2L], ], oracle[1L, ])
        oracle[which(same)[2L], ] <- oracle[1L, ]
        scores <- unname(as.matrix(randomization_distribution(fit, nulls)$x))
        expect_identical(scores[which(same)[2L], ], scores[1L, ])
        expect_equal(scores, if (tail == "two_sided") abs(oracle) else oracle)
        p <- direct_oracle_pvalue(oracle, tail)
        expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, nulls), p)
        expect_true(all(result$pvalue_curve$pvals >= 2 / 6))
        interval <- confint(fit, level = 0.6)$x
        included <- vapply(nulls, function(t) {
          any(interval$lower_bound <= t & t <= interval$upper_bound)
        }, logical(1L))
        expect_identical(included, p > 0.4)
      }
    }
  }
})

test_that("a sampled block swap retains its own place in the permutation count", {
  data <- .partially_matching_blocks()
  set.seed(5)
  fit <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 3L,
    studentize = TRUE, alternative = "greater", optimization = "none",
    control = exactt_control(n_perms = 4L, permutation_algorithm = "heap",
      canonical_ordering = FALSE, comparison_tolerance = 0,
      return_permutation_matrices = TRUE))
  result <- fit$results$x
  indices <- result$diagnostics$permutation_structure$permutation_indices
  same <- colSums(matrix(data$x[indices], nrow(data)) != data$x) == 0
  expect_equal(sum(same), 2L)
  gaps <- result$statistic$comparison$numerator[1:2, , drop = FALSE]
  expect_identical(colSums(abs(gaps)) == 0, same)
  expect_equal(min(result$pvalue_curve$pvals), 2 / 4)
})

test_that("three identical blocks give a flat p-value of one for every OLS method", {
  data <- .partially_matching_blocks()
  data$x[13:18] <- data$x[1:6]
  for (method in c("unstudentized", "pivotal", "annihilate_x1", "keep_x1")) {
    fit <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 3L,
      studentize = method != "unstudentized", optimization = "none",
      control = exactt_control(canonical_ordering = FALSE, comparison_tolerance = 0,
        denominator = if (method == "unstudentized") "pivotal" else method))
    result <- fit$results$x
    expect_identical(result$p_value, 1)
    expect_identical(result$pvalue_curve$pvals, 1)
    expect_equal(confint(fit)$x, data.frame(lower_bound = -Inf, upper_bound = Inf))
  }
})

test_that("matching blocks still require a defined keep_x1 denominator", {
  data <- .partially_matching_blocks()
  data$x[13:18] <- data$x[1:6]
  data$y <- 2 * data$x
  expect_error(exactt(y ~ x, data, parameter = "x", n_blocks = 3L,
    studentize = TRUE, optimization = "none",
    control = exactt_control(denominator = "keep_x1", canonical_ordering = FALSE)),
    "denominator.*(indistinguishable|vanishes)")
})
