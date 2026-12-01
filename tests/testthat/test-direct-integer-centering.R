test_that("bounded integer centering preserves exact opposite ties and ranks", {
  x <- c(0, 0, 0, 1, 1, 2, 2, 2, 4, 4)
  y <- c(-1, -1, -1, -1, 0, 0, 0, 1, -1, -1)
  beta <- c(-1, 0, 1)
  for (alternative in c("greater", "less", "two_sided")) {
    fit <- exactt(y ~ x, data = data.frame(x, y), parameter = "x",
                  n_blocks = 5L, studentize = FALSE, optimization = "none",
                  alternative = alternative,
                  control = exactt_control(backend = "R", canonical_ordering = FALSE,
                    return_permutation_matrices = TRUE))
    result <- fit$results$x
    comparison <- result$statistic$comparison
    indices <- result$diagnostics$permutation_structure$permutation_indices
    weights <- 10 * x - sum(x)
    # Independent integer score oracle, without centered floating residuals.
    scores <- vapply(beta, function(b) {
      colSums(weights * matrix((y - b * x)[indices], nrow = length(x)))
    }, numeric(ncol(indices)))
    expected <- direct_oracle_pvalue(scores, alternative)
    expect_true(comparison$diagnostics$integer_centering_certificate)
    expect_identical(comparison$numerator_scale, 10L)
    expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, beta),
                 unname(expected))
    expect_equal(exactt:::.evaluate_direct_pvalue(comparison, beta, alternative),
                 unname(expected))
    reported_scores <- if (alternative == "two_sided") abs(scores) else scores
    expect_equal(as.matrix(randomization_distribution(fit, beta)$x),
                 reported_scores / 10, ignore_attr = TRUE)
    if (alternative == "two_sided") expect_equal(result$p_value, 0.95)
  }
})

test_that("integer coefficient certificate bounds exact operations and scope", {
  indices <- cbind(1:4, 4:1)
  x <- c(0, 1, 2, 4)
  y <- c(-1, 0, 1, -1)
  value <- exactt:::.direct_integer_centered_coefficients(x, y, indices)
  weights <- 4 * x - sum(x)
  expect_equal(value$identity, c(b = sum(weights * y), m = -sum(weights * x)))
  expect_equal(value$gaps[1:2, 1L], c(delta_b = 0, delta_m = 0))
  expect_null(exactt:::.direct_integer_centered_coefficients(x + 0.25, y, indices))
  expect_null(exactt:::.direct_integer_centered_coefficients(x, y + 0.25, indices))
  expect_null(exactt:::.direct_integer_centered_coefficients(x * 2^48, y, indices))
  expect_null(exactt:::.direct_integer_centered_coefficients(x, y * 2^49, indices))
  expect_null(exactt:::.direct_integer_centered_coefficients(x * 2^26, y, indices))
})

test_that("bounded keep_x1 zero audit detects rather than repairs a wrong tie", {
  x <- c(0, 0, 0, 1, 1, 2, 2, 2, 4, 4)
  y <- c(-1, -1, -1, -1, 0, 0, 0, 1, -1, -1)
  expect_error(exactt(y ~ x, data = data.frame(x, y), parameter = "x",
    n_blocks = 5L, studentize = TRUE, optimization = "none",
    control = exactt_control(denominator = "keep_x1",
      canonical_ordering = FALSE, backend = "R", comparison_tolerance = 0)),
    "exact bounded-integer keep_x1 audit detected an unresolved")
})

test_that("keep_x1 zero audit separates agreement from unsupported inputs", {
  indices <- cbind(1:3, 3:1)
  x <- c(-1, 0, 1)
  y <- c(1, -2, 1)
  # Both exact numerators are zero with positive denominator squares. This
  # fixture audits beta0=0 only and makes no statement about other nulls.
  comparison <- direct_line_fixture(c(0, 0), c(-2, -2))
  expect_identical(exactt:::.audit_integer_keep_x1_zero(comparison, x, y, indices),
                   "agreed_at_zero_only")
  expect_identical(exactt:::.audit_integer_keep_x1_zero(NULL, x + 0.1, y, indices),
                   "unsupported")
  expect_identical(exactt:::.audit_integer_keep_x1_zero(NULL, x * 2^48, y, indices),
                   "unsupported")
  expect_identical(exactt:::.audit_integer_keep_x1_zero(NULL, x * 2^20, y, indices),
                   "unsupported")
})
