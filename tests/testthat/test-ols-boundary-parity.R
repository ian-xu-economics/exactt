test_that("fixed-action OLS agrees at the same 900 representable nulls", {
  designs <- read.csv(test_path("fixtures", "boundary_designs.csv"))
  probes <- read.csv(test_path("fixtures", "ols_boundary_ranks.csv"))
  expect_equal(nrow(probes), 900L)
  cutoffs <- c(0, 100 * .Machine$double.eps, 2^-201, 1/8, 5/8)
  beta <- (probes$hi * 2^26 + probes$lo) * 2^probes$exponent
  for (index in split(seq_len(nrow(probes)), probes$case_id)) {
    s <- probes[index[1L], ]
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
      expected <- if (variant == "ordinary") probes$floating_rank[index] else probes$exact_rank[index]
      value <- .evaluate_pvalue_curve(fit$results$x$pvalue_curve, beta[index])
      expect_identical(as.numeric(value), expected / 6,
                       info = paste("case", s$case_id, variant))
    }
  }
})
