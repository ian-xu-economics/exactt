test_that("direct fits support each generated group and stratum coupling", {
  rows <- seq_len(25L)
  data <- data.frame(y = sin(rows) + rows %% 5, x = rep(0:1, length.out = 25L),
                     z = cos(rows * 2), s = rep(c("a", "b"), c(13L, 12L)))
  config <- data.frame(s = c("a", "b"), n_blocks = c(2L, 2L))
  beta <- c(-3, -0.2, 0, 1, 4)
  for (group in c("non_overlapping", "cyclic")) {
    for (coupling in c("synchronized", "unsynchronized")) {
      for (denominator in c("pivotal", "keep_x1", "annihilate_x1")) {
        fit <- exactt(
          y ~ x + z + s, data = data, parameter = "x", block_config = config,
          permutation_group = group, stratum_coupling = coupling,
          studentize = TRUE, optimization = "none", alternative = "greater",
          control = exactt_control(denominator = denominator,
                                    canonical_ordering = FALSE)
        )
        values <- as.matrix(randomization_distribution(fit, beta)$x)
        expected <- apply(values, 2L, function(scores) {
          cutoff <- fit$results$x$statistic$comparison_tolerance * pmax(abs(scores), abs(scores[1L]))
          mean(scores >= scores[1L] - cutoff)
        })
        expect_equal(exactt:::.evaluate_pvalue_curve(fit$results$x$pvalue_curve, beta),
                     unname(expected), info = paste(group, coupling, denominator))
        if (group != "non_overlapping" && denominator != "pivotal") {
          expect_false(fit$results$x$statistic$comparison$diagnostics$block_certificate)
        }
      }
    }
  }
})

test_that("stratified certificates use the full basis even with sampled permutations", {
  data <- rbind(direct_degenerate_data(), direct_degenerate_data())
  data$s <- rep(c("a", "b"), each = 30L)
  for (coupling in c("synchronized", "unsynchronized")) {
    set.seed(20261016)
    fit <- exactt(
      y ~ x + s * (z1 + z2 + z3), data = data, parameter = "x",
      block_config = data.frame(s = c("a", "b"), n_blocks = c(5L, 5L)),
      stratum_coupling = coupling, optimization = "none", studentize = FALSE,
      control = exactt_control(n_perms = 7L,
                                canonical_ordering = FALSE)
    )
    comparison <- fit$results$x$statistic$comparison
    expect_true(comparison$diagnostics$block_certificate)
    expect_equal(ncol(comparison$numerator), 7L)
    expect_equal(fit$results$x$pvalue_curve$pvals, 1)
  }
})

test_that("direct p-values respect changes of units", {
  beta <- c(-3, -0.1, 0, 1, 4)
  data <- direct_comparison_data()
  for (denominator in c("pivotal", "keep_x1", "annihilate_x1")) {
    reference <- fit_direct_example(TRUE, denominator)$results$x$pvalue_curve
    expected <- exactt:::.evaluate_pvalue_curve(reference, beta)
    for (scales in list(c(1e-6, 1e6), c(1e6, 1e-6))) {
      scaled <- data
      scaled$x <- scaled$x * scales[[1L]]
      scaled$y <- scaled$y * scales[[2L]]
      fit <- exactt(
        y ~ x + z, data = scaled, parameter = "x", n_blocks = 3L,
        optimization = "none", studentize = TRUE, alternative = "greater",
        control = exactt_control(denominator = denominator,
                                  canonical_ordering = FALSE)
      )
      expect_equal(exactt:::.evaluate_pvalue_curve(
        fit$results$x$pvalue_curve, beta * scales[[2L]] / scales[[1L]]
      ), expected)
    }
  }
})

test_that("no-intercept formulas keep numerator and denominator projections distinct", {
  data <- direct_comparison_data()
  for (denominator in c("pivotal", "keep_x1", "annihilate_x1")) {
    fit <- exactt(y ~ 0 + x + z, data, parameter = "x", n_blocks = 3L,
      optimization = "none", studentize = TRUE, alternative = "greater",
      control = exactt_control(denominator = denominator, canonical_ordering = FALSE,
        return_permuted_data = TRUE, return_permutation_matrices = TRUE))
    beta <- c(-3, 0, 0.3, 5)
    expected <- direct_ols_oracle(fit, beta, TRUE, denominator)
    expect_equal(unname(as.matrix(randomization_distribution(fit, beta)$x)),
                 unname(expected), tolerance = 1e-10)
  }
})

test_that("identity-only OLS fits have p-value one", {
  fit <- exactt(y ~ x + z, data = direct_comparison_data(), parameter = "x",
                n_blocks = 3L, optimization = "none", studentize = FALSE,
                control = exactt_control(n_perms = 1L))
  expect_equal(fit$results$x$pvalue_curve$pvals, 1)
})

test_that("IV fits retain their quadratic statistics and p-values", {
  rows <- seq_len(20L)
  data <- data.frame(y = sin(rows) + rows / 5, x = cos(rows) + rows / 7,
                     z = rows %% 7, w = rows %% 3)
  # Prior IV fit's pointwise ranks at nulls on both sides of its crossings.
  for (studentize in c(FALSE, TRUE)) {
    fit <- exactt(y ~ x + w | z + w, data = data, parameter = "x", n_blocks = 2L,
      optimization = "none", studentize = studentize,
      control = exactt_control(canonical_ordering = FALSE))
    result <- fit$results$x
    expect_identical(result$statistic$type, "quadratic")
    expect_null(result$statistic$comparison)
    expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, c(-5, -.5, 0)),
                 c(1, .5, 1))
  }
})
