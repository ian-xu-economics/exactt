test_that("parameter expressions follow R formula expansion", {
  data <- data.frame(a = 1:12, b = rep(1:3, 4), c = rep(1:4, each = 3))
  model_terms <- terms(~ a * b * c)
  X <- model.matrix(model_terms, data)
  resolve <- function(parameter) {
    exactt:::.validate_global_parameters(
      parameter, X, attr(model_terms, "term.labels")
    )
  }

  expect_identical(resolve("a*b"), c("a", "b", "a:b"))
  expect_identical(resolve(" b * a "), c("a", "b", "a:b"))
  expect_identical(resolve("b:a"), "a:b")
  expect_identical(resolve("(a * b) * c"), colnames(X)[-1L])
  expect_identical(resolve("c*b*a"), colnames(X)[-1L])
  expect_identical(resolve("a:b:c"), "a:b:c")
  expect_identical(resolve("a*b - a:b"), c("a", "b"))
  expect_identical(resolve(c("a", "b", "a*b", "a:b")), c("a", "b", "a:b"))
  expect_identical(resolve(NULL), colnames(X)[-1L])
})

test_that("factor interaction shorthand resolves to all contrast columns", {
  data <- data.frame(x = 1:12, group = factor(rep(c("A", "B", "C"), 4)))
  model_terms <- terms(~ x * group)
  X <- model.matrix(model_terms, data)
  resolve <- function(parameter) {
    exactt:::.validate_global_parameters(
      parameter, X, attr(model_terms, "term.labels")
    )
  }

  expect_identical(resolve("group * x"),
                   c("x", "groupB", "groupC", "x:groupB", "x:groupC"))
  expect_identical(resolve("group:x"), c("x:groupB", "x:groupC"))
  expect_identical(resolve("x:groupB"), "x:groupB")
})

test_that("interaction matching preserves transformations and literal names", {
  data <- data.frame(x = 1:12, z = rep(1:3, 4), w = rep(1:4, each = 3))
  data[["literal*name"]] <- seq_len(12L) / 2
  model_terms <- terms(~ I(x * z) * w + `literal*name` * z + x * z)
  X <- model.matrix(model_terms, data)
  resolve <- function(parameter) {
    exactt:::.validate_global_parameters(
      parameter, X, attr(model_terms, "term.labels")
    )
  }

  expect_identical(resolve("w * I(x*z)"), c("I(x * z)", "w", "I(x * z):w"))
  expect_identical(resolve("I(x * z)"), "I(x * z)")
  expect_identical(resolve("z * `literal*name`"),
                   c("`literal*name`", "z", "`literal*name`:z"))
  expect_identical(resolve("`literal*name`"), "`literal*name`")
  # R orders this term as z:x because z appears earlier in the formula.
  expect_identical(resolve("x*z"), c("z", "x", "z:x"))

  # An exact matrix-column name containing a star still takes precedence.
  literal_X <- cbind(X, "x*z" = seq_len(nrow(X)))
  expect_identical(
    exactt:::.validate_global_parameters(
      "x*z", literal_X, attr(model_terms, "term.labels")
    ),
    "x*z"
  )
})

test_that("missing interactions and malformed shorthand remain errors", {
  data <- data.frame(x = 1:12, z = rep(1:3, 4))
  model_terms <- terms(~ x + z)
  X <- model.matrix(model_terms, data)
  for (parameter in c("x*z", "x *", "x*z; x", "(x+z)*z")) {
    expect_error(
      exactt:::.validate_global_parameters(
        parameter, X, attr(model_terms, "term.labels")
      ),
      "not model-matrix columns"
    )
  }
  # Even if the interaction exists, absent main effects cannot be skipped.
  interaction_terms <- terms(~ x:z)
  expect_error(
    exactt:::.validate_global_parameters(
      "x*z", model.matrix(interaction_terms, data),
      attr(interaction_terms, "term.labels")
    ),
    "not model-matrix columns"
  )
})

test_that("studentized fits with custom indices accept interaction shorthand", {
  set.seed(284)
  data <- data.frame(x = rnorm(48), z = rnorm(48))
  data$y <- 0.5 * data$x - data$z + data$x * data$z + rnorm(48)
  P <- cbind(seq_len(nrow(data)), rev(seq_len(nrow(data))))
  control <- exactt_control(
    permutation_indices = P,
    basis_indices = P,
    canonical_ordering = FALSE
  )
  fit <- function(parameter) {
    exactt(
      y ~ x + z + x * z,
      data = data,
      parameter = parameter,
      studentize = TRUE,
      optimization = "none",
      control = control
    )
  }
  shorthand <- fit("x*z")
  explicit <- fit(c("x", "z", "x:z"))

  expect_named(shorthand$results, c("x", "z", "x:z"))
  expect_equal(shorthand$results, explicit$results)
  expect_equal(fit(c("x", "z", "x*z"))$results, explicit$results)
  expect_named(fit("x:z")$results, "x:z")
  expect_equal(
    unname(shorthand$results[["x:z"]]$estimate),
    unname(coef(lm(y ~ x * z, data = data))[["x:z"]])
  )
})
