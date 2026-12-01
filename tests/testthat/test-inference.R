test_that("p-value curve evaluation is upper semicontinuous at breakpoints", {
  pvalue_curve <- data.frame(
    beta0.start = c(-Inf, 0, 1),
    beta0.end = c(0, 1, Inf),
    pvals = c(0.01, 0.20, 0.03)
  )

  expect_equal(
    exactt:::.evaluate_pvalue_curve(
      pvalue_curve = pvalue_curve,
      beta0 = c(-0.5, 0, 0.5, 1)
    ),
    c(0.01, 0.20, 0.20, 0.20)
  )
})

test_that("confidence interval extractor returns disjoint confidence sets", {
  pvalue_curve <- data.frame(
    beta0.start = c(-Inf, -2, -1, 0, 1),
    beta0.end = c(-2, -1, 0, 1, Inf),
    pvals = c(0.01, 0.20, 0.01, 0.30, 0.01)
  )

  confidence_interval <- exactt:::.extract_confidence_interval(
    pvalue_curve = pvalue_curve,
    alpha = 0.05
  )

  expect_equal(
    confidence_interval,
    data.frame(
      lower_bound = c(-2, 0),
      upper_bound = c(-1, 1)
    )
  )
})

test_that("confidence interval extractor preserves unbounded intervals", {
  pvalue_curve <- data.frame(
    beta0.start = c(-Inf, 0),
    beta0.end = c(0, Inf),
    pvals = c(0.20, 0.01)
  )

  confidence_interval <- exactt:::.extract_confidence_interval(
    pvalue_curve = pvalue_curve,
    alpha = 0.05
  )

  expect_equal(
    confidence_interval,
    data.frame(
      lower_bound = -Inf,
      upper_bound = 0
    )
  )
})

test_that("confidence interval extractor uses a strict alpha cutoff", {
  pvalue_curve <- data.frame(
    beta0.start = c(-Inf, 0),
    beta0.end = c(0, Inf),
    pvals = c(0.05, 0.04)
  )

  confidence_interval <- exactt:::.extract_confidence_interval(
    pvalue_curve = pvalue_curve,
    alpha = 0.05
  )

  expect_equal(nrow(confidence_interval), 0L)
})

test_that("inference builder returns summary and full confidence interval", {
  pvalue_curve <- data.frame(
    beta0.start = c(-Inf, -2, -1, 0, 1),
    beta0.end = c(-2, -1, 0, 1, Inf),
    pvals = c(0.01, 0.20, 0.01, 0.30, 0.01)
  )
  estimate <- c(d = 0.4)

  inference <- exactt:::.build_inference(
    pvalue_curve = pvalue_curve,
    estimate = estimate,
    alpha = 0.05,
    null_value = 0
  )

  expect_equal(inference$p_value, 0.30)
  expect_equal(nrow(inference$confidence_interval), 2L)
  expect_equal(
    inference$confidence_hull,
    data.frame(lower_bound = -2, upper_bound = 1)
  )
  expect_equal(
    inference$summary,
    matrix(
      c(0.4, 0.30, -2, 1),
        nrow = 1L,
        dimnames = list(
          "d",
          c("Estimate", "p-value", "Lower Bound", "Upper Bound")
        )
      )
  )
})

test_that("inference rejects malformed p-value curves", {
  expect_error(
    exactt:::.extract_confidence_interval(
      pvalue_curve = data.frame(
        beta0.start = c(-Inf, 1),
        beta0.end = c(0, Inf),
        pvals = c(0.1, 0.2)
      ),
      alpha = 0.05
    ),
    "`pvalue_curve` intervals must be contiguous"
  )

  expect_error(
    exactt:::.evaluate_pvalue_curve(
      pvalue_curve = data.frame(
        beta0.start = c(-Inf, 0),
        beta0.end = c(0, Inf),
        pvals = c(0.1, 1.2)
      ),
      beta0 = 0
    ),
    "p-values between 0 and 1"
  )
})
