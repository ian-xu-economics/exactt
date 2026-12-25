test_that("full enumeration advances the caller's RNG only for parameter seeds", {
  set.seed(1)
  # The intercept, wt and hp have distinct sorted values.
  sample.int(.Machine$integer.max, 3L)
  expected <- .Random.seed

  set.seed(1)
  fit <- exactt(mpg ~ wt + hp, mtcars)
  expect_identical(.Random.seed, expected)
  expect_true(fit$results$wt$diagnostics$ordering$applied)

  set.seed(1)
  exactt(mpg ~ wt + hp, mtcars, parameter = "hp", optimization = "none")
  expect_identical(.Random.seed, expected)
})

test_that("default ordering leaves parameter-specific permutation samples unchanged", {
  sample_fit <- function(seed, optimization) {
    set.seed(seed)
    fit <- exactt(mpg ~ wt + hp, mtcars, parameter = c("wt", "hp"),
      optimization = optimization,
      control = exactt_control(n_perms = 10L, return_permutation_matrices = TRUE))
    list(state = .Random.seed, indices = lapply(fit$results, function(result) {
      result$diagnostics$permutation_structure$permutation_indices
    }))
  }

  first <- sample_fit(1, "basic")
  second <- sample_fit(2, "basic")
  expect_false(identical(first$indices$wt, second$indices$wt))
  expect_false(identical(first$indices$hp, second$indices$hp))
  expect_identical(first, sample_fit(1, "none"))
  expect_identical(second, sample_fit(2, "none"))
})

test_that("seeded ordering cleans up on error and when no RNG state exists", {
  set.seed(3)
  before <- .Random.seed
  on.exit(assign(".Random.seed", before, envir = globalenv()), add = TRUE)
  params <- list(type = "permutation", lower = 1L, upper = 5L,
    popSize = 10L, maxiter = 1L, monitor = FALSE, seed = 42L,
    fitness = function(x) stop("fitness failed"))
  expect_error(exactt:::.run_ordering_ga(params), "fitness failed")
  expect_identical(.Random.seed, before)

  params$fitness <- function(x) x[1L]
  rm(".Random.seed", envir = globalenv())
  exactt:::.run_ordering_ga(params)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))

  set.seed(3)
  params["seed"] <- list(NULL)
  exactt:::.run_ordering_ga(params)
  expect_false(identical(.Random.seed, before))
})
