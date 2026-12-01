test_that("OLS and IV offset formulas give the same inference as an adjusted response", {
  set.seed(823)
  n <- 48L
  data <- data.frame(w = rnorm(n), z1 = rnorm(n), z2 = rnorm(n), off = rnorm(n))
  data$x <- data$z1 + data$z2 / 2 + rnorm(n)
  data$y <- data$off + data$x / 2 + data$w + rnorm(n)

  compare <- function(with_offset, adjusted, studentize, denominator = "pivotal") {
    fit <- function(formula) {
      exactt(formula, data, parameter = c("x", "w"), alpha = 0.25, n_blocks = 3L,
             optimization = "none", studentize = studentize,
             control = exactt_control(denominator = denominator))
    }
    actual <- fit(with_offset)
    expected <- fit(adjusted)
    for (parameter in c("x", "w")) {
      a <- actual$results[[parameter]]
      b <- expected$results[[parameter]]
      expect_identical(a$estimate, b$estimate)
      expect_identical(a$p_value, b$p_value)
      expect_identical(a$pvalue_curve, b$pvalue_curve)
      expect_identical(a$confidence_interval, b$confidence_interval)
    }
    nulls <- c(-1, 0, 0.5, 1)
    expect_identical(randomization_distribution(actual, nulls),
                     randomization_distribution(expected, nulls))
    expect_identical(confint(actual, level = 0.75), confint(expected, level = 0.75))
  }

  compare(y ~ x + w + offset(off), I(y - off) ~ x + w, FALSE)
  for (rule in c("pivotal", "annihilate_x1", "keep_x1")) {
    compare(y ~ x + w + offset(off), I(y - off) ~ x + w, TRUE, rule)
  }
  for (studentize in c(FALSE, TRUE)) {
    compare(y ~ x + w + offset(off) | z1 + z2 + w, I(y - off) ~ x + w | z1 + z2 + w,
            studentize)
  }
})

test_that("combined offsets follow model-frame row selection and are subtracted once", {
  data <- direct_comparison_data()
  data$first <- 2 * data$x
  data$second <- seq_len(nrow(data)) / 4
  data$second[c(2L, 7L)] <- NA_real_
  data$adjusted <- data$y - (data$first + data$second)
  setup <- exactt:::.construct_global_model_matrices
  actual <- setup(y ~ x + offset(first) + offset(second) | z, data)
  expected <- setup(adjusted ~ x | z, data)
  expect_identical(actual$y, expected$y)
  expect_identical(nrow(actual$y), nrow(data) - 2L)
  expect_identical(actual$coefficients, expected$coefficients)
})
