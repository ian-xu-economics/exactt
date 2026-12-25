.randomized_reporting_fit <- function(alpha) {
  data <- data.frame(
    y = c(1, 4, 2, 6, 3, 7, 4, 8),
    d = rep(c(0, 1), 4),
    x = rep(1:4, each = 2)
  )
  exactt(
    y ~ d + x, data, parameter = c("d", "x"), alpha = alpha,
    n_blocks = 2L, studentize = FALSE, optimization = "none",
    control = exactt_control(randomized = TRUE, randomization_seed = 123L)
  )
}

test_that("randomized summaries report probabilities, decisions and the shared draw", {
  fit <- .randomized_reporting_fit(alpha = 0.01)
  reported <- summary(fit)

  expect_named(reported$summary, c("Estimate", "Pr(Reject | Data)", "Reject",
                                   "Lower Bound", "Upper Bound", "d.f."))
  expect_identical(reported$summary$Reject, c(FALSE, FALSE))
  expect_named(fit$conditional_rejection_probability_curves, names(fit$results))
  expect_identical(reported$conditional_rejection_probability_curves,
                   fit$conditional_rejection_probability_curves)
  for (parameter in names(fit$results)) {
    result <- fit$results[[parameter]]
    expect_equal(reported$summary[parameter, "Pr(Reject | Data)"],
                 result$conditional_rejection_probability)
    expect_identical(reported$conditional_rejection_probability_curves[[parameter]],
                     result$conditional_rejection_probability_curve)
    expect_identical(reported$confidence_intervals[[parameter]],
                     result$confidence_interval)
    expect_named(result$confidence_interval,
                 c("lower_bound", "upper_bound", "lower_closed", "upper_closed"))
    expect_equal(reported$detailed[[parameter]], result$pvalue_curve,
                 ignore_attr = TRUE)
  }
  printed <- capture.output(print(fit))
  expect_equal(sum(grepl("Randomization draw (U):", printed, fixed = TRUE)), 1L)
  expect_true(any(grepl("Pr(Reject | Data)", printed, fixed = TRUE)))
  expect_true(any(grepl("\\bNo\\b", printed)))
  expect_false(any(grepl("p-value", printed, fixed = TRUE)))

  updated <- summary(fit, alpha = 0.99)
  refit <- .randomized_reporting_fit(alpha = 0.99)
  expect_identical(updated$randomization_draw, fit$randomization_draw)
  expect_identical(updated$summary$Reject, c(TRUE, TRUE))
  expect_identical(updated$summary, summary(refit)$summary)
  expect_identical(updated$conditional_rejection_probability_curves,
                   refit$conditional_rejection_probability_curves)
  expect_identical(updated$confidence_intervals, summary(refit)$confidence_intervals)
  expect_true(any(grepl("\\bYes\\b", capture.output(print(updated)))))
})

test_that("randomized plots shade the realized set at the requested level", {
  fit <- .randomized_reporting_fit(alpha = 0.01)
  shaded <- NULL
  testthat::local_mocked_bindings(
    .shade_randomized_confidence_regions = function(confidence_interval, x_limits, y_limits) {
      shaded <<- confidence_interval
    },
    .shade_confidence_regions = function(...) stop("Unexpected conservative shading"),
    .package = "exactt"
  )
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(plot(fit, alpha = 0.99, variables = "d"), "d")
  expect_identical(shaded, summary(fit, alpha = 0.99)$confidence_intervals$d)
  expect_equal(nrow(shaded), 0L)
})

test_that("randomized plots distinguish open and closed confidence bounds", {
  intervals <- data.frame(
    lower_bound = c(-Inf, 0, 2), upper_bound = c(0, 1, 2),
    lower_closed = c(FALSE, FALSE, TRUE), upper_closed = c(FALSE, TRUE, TRUE)
  )
  result <- list(estimate = 0, confidence_interval = intervals,
                 randomization_draw = 0.5)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::plot(c(-1, 3), c(0, 1), type = "n")
  exactt:::.shade_randomized_confidence_regions(intervals, c(-1, 3), c(0, 1))
  legend <- exactt:::.draw_plot_reference_lines(result, 0.1, c(-1, 3), c(0, 1),
                                                point_estimate = FALSE, ci_bounds = TRUE)
  labels <- as.character(legend$text)
  expect_identical(legend$pch[match("Included endpoint", labels)], 16L)
  expect_identical(legend$pch[match("Excluded endpoint", labels)], 1L)
})
