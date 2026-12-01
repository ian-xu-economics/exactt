# Four ordered blocks, with the block factor as the excluded instrument.
.iv_block_factor_data <- function() {
  set.seed(172)
  block <- factor(rep(LETTERS[1:4], each = 8L))
  w <- rnorm(32)
  x <- rep(c(1, 1, -1, -1), each = 8L) + rnorm(32)
  data.frame(y = w + rep(rnorm(8), 4L), x = x, w = w, block = block)
}

.iv_block_factor_fit <- function(data, formula = y ~ x + w | block + w, studentize = TRUE, ...) {
  exactt(formula, data, parameter = "x", n_blocks = 4L, studentize = studentize,
         optimization = "none", control = exactt_control(canonical_ordering = FALSE, ...))
}

test_that("all four-block factor permutations give the same pivotal IV statistic", {
  data <- .iv_block_factor_data()
  nulls <- c(-2, 0, 1)
  for (tolerance in c(0, 100 * .Machine$double.eps)) {
    fit <- .iv_block_factor_fit(data, comparison_tolerance = tolerance)
    result <- fit$results$x
    expect_identical(result$p_value, 1)
    expect_identical(result$pvalue_curve$pvals, 1)
    expect_identical(confint(fit)$x, data.frame(lower_bound = -Inf, upper_bound = Inf))
    expect_identical(unname(result$statistic$coefficient_gaps), matrix(0, 3L, 24L))
    scores <- unname(as.matrix(randomization_distribution(fit, nulls)$x))
    expect_identical(scores, matrix(rep(scores[1L, ], each = 24L), nrow = 24L))
    expect_gt(scores[1L, 3L], 1)  # The common statistic is nonzero at t = 1.
  }
  data$y <- 0
  expect_error(.iv_block_factor_fit(data), "covariance matrix is singular")
})

test_that("pivotal IV needs all block contrasts and constant within-block instruments", {
  data <- .iv_block_factor_data()
  # Unstudentized sums of squares depend on the omitted reference block.
  unstudentized <- .iv_block_factor_fit(data, studentize = FALSE)
  # Numeric labels represent just one of the three block contrasts.
  data$label <- as.integer(data$block)
  one_contrast <- .iv_block_factor_fit(data, y ~ x + w | label + w)
  # Changing a single observation keeps the factor's three columns but breaks
  # the agreement between factor levels and permutation blocks.
  data$block[1L] <- "B"
  mixed_block <- .iv_block_factor_fit(data)
  for (fit in list(unstudentized, one_contrast, mixed_block)) {
    scores <- as.numeric(as.matrix(randomization_distribution(fit, 1)$x))
    expect_gt(diff(range(scores)), 1e-6)
  }
})

test_that("incomplete blocks or a different nuisance orbit can change pivotal IV scores", {
  data <- .iv_block_factor_data()
  extra <- data[1L, ]
  extra$y <- 4
  extra$x <- -2
  extra$w <- 1
  with_remainder <- .iv_block_factor_fit(rbind(data, extra))

  # Keep the same three excluded columns while omitting the nuisance intercept.
  for (level in c("B", "C", "D")) data[[level]] <- as.integer(data$block == level)
  no_intercept <- .iv_block_factor_fit(data, y ~ 0 + x + w | 0 + B + C + D + w)

  rows <- seq_len(nrow(data))
  custom_basis <- .iv_block_factor_fit(data, basis_indices = matrix(rows),
    permutation_indices = cbind(rows, c(9:16, 1:8, 17:32)))
  for (fit in list(with_remainder, no_intercept, custom_basis)) {
    scores <- as.numeric(as.matrix(randomization_distribution(fit, 1)$x))
    expect_gt(diff(range(scores)), 1e-6)
  }
})
