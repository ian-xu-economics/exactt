.make_reporting_fixture <- function(alpha = 0.05) {
  pvalue_curve <- data.frame(
    beta0.start = c(-Inf, -2, -1, 0, 1),
    beta0.end = c(-2, -1, 0, 1, Inf),
    pvals = c(0.01, 0.30, 0.01, 0.40, 0.01)
  )
  estimate <- c(d = 0.4)
  inference <- exactt:::.build_inference(
    pvalue_curve = pvalue_curve,
    estimate = estimate,
    alpha = alpha
  )
  result <- list(
    parameter = "d",
    estimate = inference$estimate,
    p_value = inference$p_value,
    alpha = inference$alpha,
    confidence_level = inference$confidence_level,
    confidence_interval = inference$confidence_interval,
    confidence_hull = inference$confidence_hull,
    summary = inference$summary,
    degrees_freedom = 3L,
    pvalue_curve = pvalue_curve,
    statistic = list(type = "line", b = c(1, 2), m = c(1, 0)),
    diagnostics = list(degrees_freedom = 3L)
  )
  class(result) <- "exactt_parameter"

  out <- list(
    call = quote(exactt(alpha = 0.05)),
    formula = y ~ d,
    parameter = "d",
    alpha = alpha,
    alternative = "two_sided",
    studentize = FALSE,
    optimization = "none",
    global = list(n_original = 4L, n_rand = 4L, n_obs = 4L),
    results = list(d = result)
  )
  class(out) <- "exactt"
  out
}

test_that("summary.exactt adds reporting components to fitted objects", {
  data <- data.frame(
    y = c(1, 3, 2, 5),
    d = c(0, 1, 0, 1)
  )
  fit <- exactt(
    formula = y ~ d,
    data = data,
    parameter = "d",
    alpha = 0.05,
    n_blocks = 2L,
    studentize = FALSE,
    optimization = "none",
    control = exactt_control(n_perms = 2L)
  )

  reported <- summary(fit)

  expect_s3_class(reported, "exactt")
  expect_equal(
    colnames(reported$summary),
    c("Estimate", "p-value", "Lower Bound", "Upper Bound", "d.f.")
  )
  expect_equal(reported$sample_size, 4L)
  expect_equal(reported$randomized_sample_size, 4L)
  expect_named(reported$detailed, "d")
  expect_named(reported$confidence_intervals, "d")
  expect_named(reported$confidence_intervals$d, c("lower_bound", "upper_bound"))
  expect_identical(reported$results$d$confidence_interval,
                   fit$results$d$confidence_interval)
  expect_equal(reported$summary["d", "Estimate"], unname(fit$results$d$estimate))
  expect_equal(
    reported$detailed$d,
    fit$results$d$pvalue_curve,
    ignore_attr = TRUE
  )
  expect_equal(attr(reported$detailed$d, "parameter"), "d")
})

test_that("summary.exactt reports parameter-specific randomized observations", {
  set.seed(123)
  n <- 48L
  data <- data.frame(
    y = rnorm(n),
    x = rnorm(n),
    female = rep(c(0, 1), each = n / 2L)
  )
  block_config <- data.frame(
    female = c(0, 1),
    n_blocks = c(4L, 4L)
  )

  fit <- exactt(
    y ~ x + female,
    data = data,
    parameter = "x",
    block_config = block_config,
    optimization = "none",
    studentize = FALSE,
    control = exactt_control()
  )
  reported <- summary(fit)
  printed <- capture.output(print(fit))

  # Local block configuration no longer creates an unused pooled five-block
  # group (which used to report 45 rows). Its actual local groups use all 48.
  expect_identical(fit$global$n_rand, 48L)
  expect_null(fit$global$n_blocks)
  expect_identical(
    fit$results$x$diagnostics$permutation_structure$n_rand,
    48L
  )
  # Preserve coverage of the fallback rule for older saved fit objects.
  legacy_fit <- fit
  legacy_fit$global$n_rand <- 45L
  legacy_fit$global$n_randomized <- 45L
  expect_identical(summary(legacy_fit)$randomized_sample_size, 48L)
  expect_identical(reported$randomized_sample_size, 48L)
  expect_true(any(
    grepl("Randomized observations: 48", printed, fixed = TRUE)
  ))
})

test_that("summary.exactt excludes identity-only strata from randomized observations", {
  data <- data.frame(
    y = c(1.0, 2.4, 1.7, 3.0, 4.2, 3.8, 5.1, 4.6),
    d = c(0, 1, 0, 0, 1, 0, 1, 0),
    group = c(rep("identity", 3L), rep("randomized", 5L))
  )
  block_config <- data.frame(
    group = c("identity", "randomized"),
    n_blocks = c(1L, 2L)
  )

  fit <- exactt(
    y ~ d + group,
    data = data,
    parameter = "d",
    block_config = block_config,
    stratum_coupling = "unsynchronized",
    optimization = "none",
    studentize = FALSE,
    control = exactt_control(n_perms = 2L)
  )
  reported <- summary(fit)
  printed <- capture.output(print(fit))
  permutation_structure <- fit$results$d$diagnostics$permutation_structure

  expect_identical(permutation_structure$n_rand, 4L)
  expect_identical(permutation_structure$n_randomized, 4L)
  expect_identical(permutation_structure$n_remainder_indices, c(1L, 2L, 3L, 8L))
  expect_identical(permutation_structure$stratum_summary$n_rand, c(0L, 4L))
  expect_identical(
    permutation_structure$stratum_summary$n_randomized,
    c(0L, 4L)
  )
  expect_identical(permutation_structure$stratum_summary$n_remainder, c(3L, 1L))
  expect_identical(reported$randomized_sample_size, 4L)
  expect_true(any(
    grepl("Randomized observations: 4", printed, fixed = TRUE)
  ))
})

test_that("summary.exactt recomputes confidence sets at a new alpha", {
  fit <- .make_reporting_fixture(alpha = 0.05)

  reported <- summary(fit, alpha = 0.35)

  expect_equal(reported$alpha, 0.35)
  expect_equal(reported$call$alpha, 0.35)
  expect_equal(
    reported$results$d$confidence_interval,
    data.frame(
      lower_bound = 0,
      upper_bound = 1
    )
  )
  expect_equal(reported$summary["d", "Lower Bound"], 0)
  expect_equal(reported$summary["d", "Upper Bound"], 1)
})

test_that("summary.exactt preserves disjoint confidence intervals", {
  fit <- .make_reporting_fixture(alpha = 0.05)

  reported <- summary(fit, alpha = 0.25)

  expect_equal(
    reported$results$d$confidence_interval,
    data.frame(
      lower_bound = c(-2, 0),
      upper_bound = c(-1, 1)
    )
  )
  expect_equal(reported$summary["d", "Lower Bound"], -2)
  expect_equal(reported$summary["d", "Upper Bound"], 1)
  expect_equal(reported$confidence_intervals$d,
               data.frame(lower_bound = c(-2, 0), upper_bound = c(-1, 1)))
  expect_identical(reported$disjoint_confidence_sets, "d")
})

test_that("print.exactt shows the summary table", {
  fit <- .make_reporting_fixture(alpha = 0.05)
  fit$results$d$summary[1L, "Estimate"] <- 0.1234567

  printed <- capture.output(print(fit))

  expect_true(any(grepl("Call:", printed, fixed = TRUE)))
  sample_line <- match("Sample size: 4 | Randomized observations: 4", printed)
  expect_identical(printed[sample_line + 1L],
                   "Significance level: 5% | Confidence level: 95%")
  expect_true(any(grepl("Summary:", printed, fixed = TRUE)))
  expect_true(any(grepl("Estimate", printed, fixed = TRUE)))
  expect_true(any(grepl("p-value", printed, fixed = TRUE)))
  expect_true(any(grepl("d", printed, fixed = TRUE)))
  expect_true(any(grepl("0.12346", printed, fixed = TRUE)))
})

test_that("printed summaries use the requested significance level", {
  fit <- .make_reporting_fixture()
  printed <- capture.output(print(summary(fit, alpha = 0.025)))

  expect_true("Significance level: 2.5% | Confidence level: 97.5%" %in% printed)
})

test_that("print.exactt alerts when confidence sets are disjoint", {
  fit <- .make_reporting_fixture(alpha = 0.05)

  printed <- capture.output(print(fit))

  expect_true(any(grepl("Alert:", printed, fixed = TRUE)))
  expect_true(any(grepl("disjoint for: d", printed, fixed = TRUE)))
  expect_true(any(grepl("convex hull", printed, fixed = TRUE)))
})

test_that("print.exactt omits disjoint alert for connected confidence sets", {
  fit <- summary(.make_reporting_fixture(alpha = 0.05), alpha = 0.35)

  printed <- capture.output(print(fit))

  expect_false(any(grepl("Alert:", printed, fixed = TRUE)))
  expect_identical(fit$disjoint_confidence_sets, character(0))
})

test_that("print.exactt supports custom digits", {
  fit <- .make_reporting_fixture(alpha = 0.05)
  fit$results$d$summary[1L, "Estimate"] <- 0.1234567

  printed <- capture.output(print(fit, digits = 3L))

  expect_true(any(grepl("0.123", printed, fixed = TRUE)))
  expect_false(any(grepl("0.12346", printed, fixed = TRUE)))
})

test_that("plot.exactt draws selected p-value curves", {
  fit <- .make_reporting_fixture(alpha = 0.05)
  plot_file <- tempfile(fileext = ".pdf")
  grDevices::pdf(plot_file)
  on.exit({
    if (grDevices::dev.cur() > 1L) {
      grDevices::dev.off()
    }
  }, add = TRUE)

  plotted <- plot(
    fit,
    variables = "d",
    point_estimate = TRUE,
    ci_bounds = TRUE,
    plot_args = list(xlim = c(-3, 2)),
    legend_args = list(bty = "n")
  )

  expect_identical(plotted, "d")
})

test_that("plot.exactt supports legacy plotting argument names", {
  fit <- .make_reporting_fixture(alpha = 0.05)
  plot_file <- tempfile(fileext = ".pdf")
  grDevices::pdf(plot_file)
  on.exit({
    if (grDevices::dev.cur() > 1L) {
      grDevices::dev.off()
    }
  }, add = TRUE)

  expect_silent(
    plot(
      fit,
      point.estimate = FALSE,
      ci.bounds = FALSE,
      plot.args = list(xlim = c(-3, 2)),
      legend.args = list(bty = "n")
    )
  )
})

test_that("reporting validates unknown plot variables", {
  fit <- .make_reporting_fixture(alpha = 0.05)

  expect_error(
    plot(fit, variables = "missing"),
    "Unknown `variables`"
  )
})
