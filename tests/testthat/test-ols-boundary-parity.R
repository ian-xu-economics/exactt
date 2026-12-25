test_that("fixed-action OLS agrees at the same 900 representable nulls", {
  designs <- read.csv(test_path("fixtures", "boundary_designs.csv"))
  probes <- read.csv(test_path("fixtures", "ols_boundary_ranks.csv"))
  expect_equal(nrow(probes), 900L)
  # Original floating ranks describe one QR implementation. Replay those
  # exact binary64 moments separately from fitting the underlying data.
  banks <- dget(test_path("fixtures", "ols_floating_moments.R"))
  cutoffs <- c(0, 100 * .Machine$double.eps, 2^-201, 1/8, 5/8)
  beta <- (probes$hi * 2^26 + probes$lo) * 2^probes$exponent
  for (index in split(seq_len(nrow(probes)), probes$case_id)) {
    s <- probes[index[1L], ]
    bank <- banks[[as.character(s$design)]]
    bank$minus <- bank$numerator[1:2, ]
    bank$plus <- bank$numerator[3:4, ]
    bank$denominator_type <- "constant"
    bank$denominator_factor <- matrix(c(1, 0, 0), 3, 6)
    bank$version <- 1L
    bank$comparison_tolerance <- cutoffs[s$cutoff + 1L]
    replay <- .build_pvalue_curve(list(type = "line", comparison = bank,
      comparison_tolerance = bank$comparison_tolerance), s$tail)
    expect_identical(as.numeric(.evaluate_pvalue_curve(replay, beta[index])),
                     probes$floating_rank[index] / 6, info = paste("floating", s$case_id))
    for (variant in c("integer", "scaled", "ordinary")) {
      input <- designs[designs$design == s$design, ]
      if (variant != "integer") {
        input$x <- input$x / 8
        input$y <- input$y / 8
      }
      # In the ordinary variant, the recorded binary64 perturbation prevents
      # an exact reduction to bounded integers.
      if (variant == "ordinary") input$y <- input$y + input$y_adjustment * 2^-60
      fit <- exactt(y ~ x + z, input, parameter = "x", n_blocks = 3,
                    optimization = "none", studentize = FALSE, alternative = s$tail,
                    control = exactt_control(canonical_ordering = FALSE,
                                             comparison_tolerance = cutoffs[s$cutoff + 1L]))
      # Reference ranks use rational Gram-Schmidt on the intercept and all
      # six permutations of z, then enumerate each score v'P(y - beta*x)
      # with the exact binary cutoff. Nine ranks change under the perturbation.
      expected <- if (variant == "ordinary") probes$perturbed_rank[index] else probes$exact_rank[index]
      value <- .evaluate_pvalue_curve(fit$results$x$pvalue_curve, beta[index])
      expect_identical(as.numeric(value), expected / 6,
                       info = paste("case", s$case_id, variant))
    }
  }
})

test_that("a one-bit outcome perturbation preserves strict and tied ranks", {
  d <- data.frame(x = 0:2, y = c(0, 1 + 2^-52, 2))
  fit <- exactt(y ~ x, d, parameter = "x", n_blocks = 3L, optimization = "none",
    studentize = FALSE, alternative = "greater", control = exactt_control(
      canonical_ordering = FALSE, randomized = TRUE, randomization_seed = 81))
  result <- fit$results$x
  # At beta = 1 the residual is (0, 2^-52, 0). Each weight -1, 0, 1
  # receives the nonzero entry twice. The identity has weight zero.
  cells <- attr(result$pvalue_curve, "randomization_counts")
  point <- cells$beta0.start == 1 & cells$beta0.end == 1
  expect_equal(cells$n_greater[point], 2)
  expect_equal(cells$n_equal[point], 2)
  expect_identical(.evaluate_direct_pvalue(result$statistic$comparison, 1, "greater"), 4/6)
  expect_identical(.evaluate_pvalue_curve(result$pvalue_curve, 1), 4/6)
})
