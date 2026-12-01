make_randomization_distribution_object <- function(statistic,
                                                   alternative = "two_sided") {
  structure(
    list(
      alternative = alternative,
      results = list(
        dose = list(statistic = statistic),
        supp = list(statistic = statistic)
      )
    ),
    class = "exactt"
  )
}

test_that("randomization_distribution evaluates two-sided line statistics", {
  object <- make_randomization_distribution_object(
    statistic = list(
      type = "line",
      b = c(1, 2),
      m = c(-1, 0)
    )
  )

  distribution <- randomization_distribution(
    object = object,
    beta0 = c(0, 2),
    variables = "dose"
  )

  expect_named(distribution, "dose")
  expect_equal(
    unname(as.matrix(distribution$dose)),
    matrix(c(1, 2, 1, 2), nrow = 2)
  )
  expect_named(distribution$dose, c("beta.null.0", "beta.null.2"))
})

test_that("randomization_distribution preserves signed one-sided line statistics", {
  object <- make_randomization_distribution_object(
    statistic = list(
      type = "line",
      b = c(1, 2),
      m = c(-1, 0)
    ),
    alternative = "less"
  )

  distribution <- randomization_distribution(
    object = object,
    beta0 = 2,
    variables = 1L
  )

  expect_equal(
    unname(as.matrix(distribution$dose)),
    matrix(c(-1, 2), ncol = 1)
  )
})

test_that("randomization_distribution evaluates rational statistics", {
  object <- make_randomization_distribution_object(
    statistic = list(
      type = "rational",
      numerator = data.frame(m = c(1, 0), b = c(0, 2)),
      denominator = matrix(c(4, 0, 0, 1, 0, 0), nrow = 3),
      root_tolerance = 1e-8
    ),
    alternative = "greater"
  )

  distribution <- randomization_distribution(
    object = object,
    beta0 = 2,
    variables = "dose"
  )

  expect_equal(
    unname(as.matrix(distribution$dose)),
    matrix(c(1, 2), ncol = 1)
  )
})

test_that("randomization_distribution evaluates quadratic statistics", {
  object <- make_randomization_distribution_object(
    statistic = list(
      type = "quadratic",
      a = c(1, 2),
      b = c(0, -1),
      c = c(1, 3),
      root_tolerance = 1e-8
    )
  )

  distribution <- randomization_distribution(
    object = object,
    beta0 = 2,
    variables = "dose"
  )

  expect_equal(
    unname(as.matrix(distribution$dose)),
    matrix(c(5, 9), ncol = 1)
  )
})

test_that("randomization_distribution validates inputs", {
  object <- make_randomization_distribution_object(
    statistic = list(
      type = "line",
      b = c(1, 2),
      m = c(-1, 0)
    )
  )

  expect_error(
    randomization_distribution(object, beta0 = NA_real_),
    "`beta0` must contain finite numeric values",
    fixed = TRUE
  )
  expect_error(
    randomization_distribution(object, beta0 = 0, variables = "missing"),
    "Unknown `variables`: missing",
    fixed = TRUE
  )
})

test_that("stored exact fits still report their original randomization statistics", {
  skip_if_not_installed("gmp")
  # Attributes retained by the earlier exact engine for identity and block swaps.
  score <- list(b = c("1", "-1/2", "1", "-1/2", "-1/2", "-1/2"),
                m = c("-2", "1", "-2", "1", "1", "1"), scale = 3L)
  stored <- list(type = "line", comparison = list(version = 1L, exact = score))
  fit <- make_randomization_distribution_object(stored, "greater")
  expected <- c(1/3, -1/6, 1/3, -1/6, -1/6, -1/6)
  values <- randomization_distribution(fit, c(0, .5, 1), variables = "dose")
  expect_equal(unname(as.matrix(values$dose)), cbind(expected, 0, -expected), tolerance = 0,
               ignore_attr = TRUE)
})
