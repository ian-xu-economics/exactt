test_that("comparison cutoff defaults to 100 machine epsilons and accepts zero", {
  expect_identical(exactt_control()$comparison_tolerance, 100 * .Machine$double.eps)
  expect_identical(exactt_control(comparison_tolerance = 0L)$comparison_tolerance, 0)
  expect_identical(exactt_control(comparison_tolerance = 0.2)$comparison_tolerance, 0.2)
})

test_that("comparison cutoff rejects invalid scalar values", {
  for (invalid in list(-1, 1, Inf, -Inf, NaN, NA_real_, numeric(), c(0, 0.1),
                       TRUE, "0.1", list(0.1), 0 + 1i)) {
    expect_error(exactt_control(comparison_tolerance = invalid), "comparison_tolerance")
  }
})

test_that("saved controls normalize a retired selector and missing cutoff", {
  control <- exactt_control()
  control$comparison_method <- "legacy"
  control$comparison_tolerance <- NULL
  normalized <- exactt:::.normalize_exactt_control(control)
  expect_false("comparison_method" %in% names(normalized))
  expect_identical(normalized$comparison_tolerance, 100 * .Machine$double.eps)
})

test_that("all ordinary statistic dispatch paths carry the selected cutoff", {
  y <- matrix(c(1, 3, 2, 5), ncol = 1L)
  x <- matrix(c(0, 1, 0, 1), ncol = 1L)
  permutations <- cbind(1:4, c(3L, 4L, 1L, 2L))
  for (iv in c(FALSE, TRUE)) {
    for (denominator in c("pivotal", "annihilate_x1", "keep_x1")) {
      for (studentize in c(FALSE, TRUE)) {
        for (cutoff in c(0, 1e-10)) {
          statistic <- exactt:::.compute_statistic_engine(
            y = y, X1 = x, X2 = matrix(1, 4L, 1L),
            permutation_indices = permutations, basis_indices = permutations,
            x1_annihilated = x - mean(x), studentize = studentize,
            denominator = denominator, alternative = "greater",
            control = exactt_control(comparison_tolerance = cutoff),
            z_annihilated = if (iv) matrix(c(-0.5, 0.5, -0.25, 0.25)) else NULL
          )
          expect_identical(statistic$comparison_tolerance, cutoff)
          if (iv) expect_null(statistic$comparison) else expect_type(statistic$comparison, "list")
          expected_type <- if (iv) "quadratic" else
            if (studentize && denominator != "pivotal") "rational" else "line"
          expect_identical(statistic$type, expected_type)
        }
      }
    }
  }
})
