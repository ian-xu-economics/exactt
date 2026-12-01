test_that("OLS reports the setup coefficients without refitting for each parameter", {
  data <- direct_comparison_data()
  setup_coefficients <- stats::coef(ivreg::ivreg(y ~ x + z, data = data))
  for (canonical in c(FALSE, TRUE)) {
    fit <- exactt(y ~ x + z, data = data, parameter = c("z", "x"),
                  n_blocks = 3L, optimization = "none",
                  control = exactt_control(canonical_ordering = canonical))
    for (parameter in c("z", "x")) {
      expect_identical(fit$results[[parameter]]$estimate, setup_coefficients[parameter])
    }
  }
})

test_that("OLS formulas with an offset report the offset-adjusted estimate", {
  data <- direct_comparison_data()
  data$off <- 2 * data$x
  raw_coefficient <- stats::coef(stats::lm(y ~ x + z, data = data))["x"]
  fit <- exactt(y ~ x + z + offset(off), data = data, parameter = "x",
                n_blocks = 3L, optimization = "none")
  expect_equal(fit$results$x$estimate, raw_coefficient - 2)
})

test_that("OLS coefficients use QR and retain names under large scaling", {
  x <- c(0, 0, 0, 1, 1, 2, 2, 2, 4, 4)
  y <- c(1, 3, 2, 8, 7, 12, 9, 11, 18, 20)
  baseline <- NULL
  for (scale in c(1, 2^26, 2^-26)) {
    X <- cbind("(Intercept)" = 1, x = x * scale)
    model <- exactt:::.construct_global_model_matrices(y ~ x, data.frame(y, x = x * scale))
    actual <- model$coefficients
    expected <- stats::lm.fit(X, y, singular.ok = FALSE)$coefficients
    expect_equal(actual, expected)
    expect_identical(names(actual), colnames(X))
    rescaled <- actual * c(1, scale)
    if (is.null(baseline)) baseline <- rescaled
    expect_equal(rescaled, baseline, tolerance = 1e-12)
  }
})

test_that("IV coefficients agree with QR two-stage fits and scaling", {
  set.seed(402)
  z <- rnorm(40)
  w <- rnorm(40)
  x <- 2 * z + w + rnorm(40)
  y <- 3 + 0.5 * x + rnorm(40)
  baseline <- NULL
  for (scale in c(1, 2^26, 2^-26)) {
    X <- cbind("(Intercept)" = 1, x = x * scale)
    Z <- cbind("(Intercept)" = 1, z = z * scale, w = w)
    data <- data.frame(y, x = x * scale, z = z * scale, w)
    actual <- exactt:::.construct_global_model_matrices(y ~ x | z + w, data)$coefficients
    projected <- stats::lm.fit(Z, X, singular.ok = FALSE)$fitted.values
    expected <- stats::lm.fit(projected, y, singular.ok = FALSE)$coefficients
    expect_equal(actual, expected)
    expect_equal(actual, ivreg::ivreg.fit(X, y, Z)$coefficients)
    rescaled <- actual * c(1, scale)
    if (is.null(baseline)) baseline <- rescaled
    expect_equal(rescaled, baseline, tolerance = 1e-12)
    expect_identical(names(actual), colnames(X))
  }
  # The well-conditioned historical normal-equation result is unchanged.
  # Use ordinary scale for this reference, not the deliberately ill-scaled case.
  X <- cbind("(Intercept)" = 1, x = x)
  Z <- cbind("(Intercept)" = 1, z = z, w = w)
  projected <- Z %*% solve(crossprod(Z), crossprod(Z, X))
  old <- solve(crossprod(X, projected), crossprod(projected, y))
  expect_equal(baseline, drop(old))
})

test_that("IV reports the setup fit for endogenous and exogenous parameters", {
  data <- direct_comparison_data()
  data$w <- sin(seq_len(nrow(data)))
  data$x <- data$x + 2 * data$w
  data$off <- 2 * data$x
  for (with_offset in c(FALSE, TRUE)) {
    formula <- if (with_offset) y ~ x + z + offset(off) | w + z else y ~ x + z | w + z
    reference <- if (with_offset) I(y - off) ~ x + z | w + z else y ~ x + z | w + z
    expected <- stats::coef(ivreg::ivreg(reference, data = data))
    for (canonical in c(FALSE, TRUE)) {
      fit <- exactt(formula, data, parameter = c("z", "x"), n_blocks = 3L,
                    optimization = "none", studentize = FALSE,
                    control = exactt_control(canonical_ordering = canonical))
      for (parameter in c("z", "x")) {
        expect_identical(fit$results[[parameter]]$estimate, expected[parameter])
      }
    }
  }
})

test_that("a one-column response matrix gives the same named coefficients as a vector", {
  data <- direct_comparison_data()
  matrix_data <- data
  matrix_data$y <- I(matrix(data$y, ncol = 1L, dimnames = list(NULL, "outcome")))
  for (formula in list(y ~ x, y ~ x | z)) {
    setup <- exactt:::.construct_global_model_matrices
    expected <- setup(formula, data)$coefficients
    expect_identical(setup(formula, matrix_data)$coefficients, expected)
  }
})

test_that("coefficient setup rejects singular regressors and redundant instruments", {
  data <- direct_comparison_data()
  data$duplicate <- data$z
  setup <- exactt:::.construct_global_model_matrices
  expect_error(setup(y ~ x + z + duplicate, data), "regressor matrix must have full column rank")
  expect_error(setup(y ~ x | z + duplicate, data), "instrument matrix must have full column rank")
})

test_that("setup retains an independent OLS column aliased by ivreg", {
  v <- rep(c(-1, 1), 4)
  w <- v + 2^-28 * rep(c(-1, -1, 1, 1), 2)
  data <- data.frame(y = w - v, v, w, off = 2 * v)
  setup <- exactt:::.construct_global_model_matrices
  expect_equal(setup(y ~ v + w, data)$coefficients,
               c("(Intercept)" = 0, v = -1, w = 1), tolerance = 1e-6)
  expect_equal(setup(y ~ v + w + offset(off), data)$coefficients,
               c("(Intercept)" = 0, v = -3, w = 1), tolerance = 1e-6)
})

test_that("IV identification uses the dimensions of the instrument-regressor cross-product", {
  v <- rep(c(-1, 1), 4)
  h <- rep(c(-1, -1, 1, 1), 2)
  z <- v + 2^-14 * h
  # This residual is orthogonal to both instruments. Keeping it small reduces
  # first-stage roundoff while preserving the instrument-regressor cross-product.
  x <- z + 2^-14 * rep(c(-1, 1), each = 4)
  data <- data.frame(y = h, x, v, z)
  fit <- exactt:::.construct_global_model_matrices(y ~ x + v | z + v, data)
  # The former fixed rank tolerance would still reject this identified model.
  expect_identical(qr(crossprod(fit$Z, fit$X), tol = 1e-7)$rank, 2L)
  # The first stage projects x to z. Then h = 2^14 * (z - v).
  expect_equal(fit$coefficients, c("(Intercept)" = 0, x = 2^14, v = -(2^14)),
               tolerance = 1e-8)
})

test_that("IV identification still rejects exactly orthogonal instruments", {
  data <- data.frame(y = 1:4, x = c(-3, -1, 1, 3), z = c(1, -1, -1, 1))
  # A naive rank check on QR-fitted X can mistake roundoff (~1e-16)
  # for an identified second direction. Keep the independent identification gate.
  expect_error(exactt:::.construct_global_model_matrices(y ~ x | z, data),
               "crossprod.*full column rank")
})
