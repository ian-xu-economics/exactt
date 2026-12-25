.ordering_test_full_group <- function(rows, blocks, n_obs) {
  strata <- lapply(rows, function(index) {
    width <- length(index) %/% blocks
    list(row_index = index, n_blocks = blocks, block_size = width,
         n_rand = width * blocks)
  })
  exactt:::.make_full_group_average("non_overlapping", strata, n_obs,
                                  stratum_coupling = "unsynchronized")
}

test_that("ordering optimization params override GA-owned arguments", {
  block_index_matrix <- matrix(1:4, nrow = 2L)
  block_permutation_indices <- matrix(c(1L, 2L, 2L, 1L), nrow = 2L)
  permutation_indices <- exactt:::.make_permutation_indices(
    block_index_matrix,
    block_permutation_indices
  )
  x1 <- matrix(c(1, 2, 4, 7), ncol = 1L)
  x2 <- matrix(numeric(0L), nrow = 4L, ncol = 0L)

  params <- suppressWarnings(
    exactt:::.prepare_ordering_optimization_params(
      optimization = "advanced",
      optimization_params = list(
        type = "real-valued",
        fitness = function(permutation) -1,
        lower = 0,
        upper = 1,
        crossover = "other_crossover",
        maxiter = 3L
      ),
      x1 = x1,
      x2 = x2,
      block_index_matrix = block_index_matrix,
      full_group_average = .ordering_test_full_group(list(1:4), 2L, 4L),
      permutation_indices = permutation_indices,
      n_original = 4L
    )
  )

  expect_identical(params$type, "permutation")
  expect_true(is.function(params$fitness))
  expect_identical(params$lower, rep(1L, 4L))
  expect_identical(params$upper, rep(4L, 4L))
  expect_identical(params$crossover, "gaperm_oxCrossover_R")
  expect_identical(params$maxiter, 3L)
  # For this candidate the identity score is 70 and the swap score is 36.
  expect_equal(params$fitness(c(2L, 1L, 4L, 3L)), 70 - mean(c(70, 36)))
})

test_that("basic ordering optimization uses fixed GA preset", {
  block_index_matrix <- matrix(1:4, nrow = 2L)
  block_permutation_indices <- matrix(c(1L, 2L, 2L, 1L), nrow = 2L)
  permutation_indices <- exactt:::.make_permutation_indices(
    block_index_matrix,
    block_permutation_indices
  )

  params <- exactt:::.prepare_ordering_optimization_params(
    optimization = "basic",
    optimization_params = NULL,
    x1 = matrix(c(1, 2, 4, 7), ncol = 1L),
    x2 = matrix(numeric(0L), nrow = 4L, ncol = 0L),
    block_index_matrix = block_index_matrix,
    full_group_average = .ordering_test_full_group(list(1:4), 2L, 4L),
    permutation_indices = permutation_indices,
    n_original = 4L
  )

  expect_identical(params$maxiter, 10L)
  expect_identical(params$monitor, FALSE)
  expect_identical(params$seed, 31740L)
  expect_identical(params$parallel, FALSE)
})

test_that("advanced ordering optimization gets default GA settings", {
  block_index_matrix <- matrix(1:4, nrow = 2L)
  permutation_indices <- matrix(1:4, ncol = 1L)

  params <- exactt:::.prepare_ordering_optimization_params(
    optimization = "advanced",
    optimization_params = NULL,
    x1 = matrix(c(1, 2, 4, 7), ncol = 1L),
    x2 = matrix(numeric(0L), nrow = 4L, ncol = 0L),
    block_index_matrix = block_index_matrix,
    full_group_average = .ordering_test_full_group(list(1:4), 2L, 4L),
    permutation_indices = permutation_indices,
    n_original = 4L
  )

  expect_identical(params$seed, 31740L)
  expect_identical(params$maxiter, 100L)
  expect_null(params$monitor)
  expect_identical(params$parallel, FALSE)
})

test_that("ordering optimization normalizes default and false GA parallel settings to serial", {
  block_index_matrix <- matrix(1:4, nrow = 2L)
  permutation_indices <- matrix(1:4, ncol = 1L)

  make_params <- function(parallel) {
    exactt:::.prepare_ordering_optimization_params(
      optimization = "advanced",
      optimization_params = list(parallel = parallel),
      x1 = matrix(c(1, 2, 4, 7), ncol = 1L),
      x2 = matrix(numeric(0L), nrow = 4L, ncol = 0L),
      block_index_matrix = block_index_matrix,
      full_group_average = .ordering_test_full_group(list(1:4), 2L, 4L),
      permutation_indices = permutation_indices,
      n_original = 4L
    )
  }

  false_params <- make_params(FALSE)
  zero_params <- make_params(0L)

  expect_identical(false_params$parallel, FALSE)
  expect_identical(zero_params$parallel, FALSE)
})

test_that("ordering optimization preserves explicit GA parallel requests", {
  expect_identical(
    exactt:::.normalize_ordering_optimization_parallel(list(parallel = 1L))$parallel,
    1L
  )
  expect_identical(
    exactt:::.normalize_ordering_optimization_parallel(list(parallel = TRUE))$parallel,
    TRUE
  )
  expect_identical(
    exactt:::.normalize_ordering_optimization_parallel(list(parallel = 2L))$parallel,
    2L
  )
})

test_that("only advanced mode accepts GA overrides", {
  overrides <- list(maxiter = 25L, run = 3L, popSize = 12L, monitor = TRUE,
                    seed = 1L, parallel = 2L, pcrossover = 0.5, pmutation = 0.2)
  params <- function(mode, settings) exactt:::.prepare_ordering_optimization_params(
    optimization = mode, optimization_params = settings,
    x1 = matrix(c(1, 2, 4, 7), ncol = 1L),
    x2 = matrix(numeric(0L), nrow = 4L, ncol = 0L),
    block_index_matrix = matrix(1:4, nrow = 2L),
    full_group_average = .ordering_test_full_group(list(1:4), 2L, 4L),
    permutation_indices = matrix(1:4, ncol = 1L)
  )
  basic <- params("basic", overrides)
  preset <- params("basic", NULL)
  basic$fitness <- preset$fitness <- NULL
  expect_identical(basic, preset)
  expect_identical(params("advanced", overrides)[names(overrides)], overrides)
})

test_that("basic warns once per fit and does not change a reusable control", {
  rows <- 1:12
  data <- data.frame(y = rows^2 %% 23, x = (rows * 7) %% 11, z = (rows * 3) %% 13)
  options <- list(maxiter = 1L, popSize = 12L, seed = 7L, monitor = FALSE)
  control <- exactt_control(optimization_params = options)
  fit <- function(mode, settings) exactt(
    y ~ x + z, data, parameter = c("x", "z"), n_blocks = 3L,
    optimization = mode, studentize = FALSE, control = settings
  )
  baseline <- fit("basic", exactt_control())
  expect_warning(basic <- fit("basic", control), "optimization_params.*ignored.*advanced")
  expect_identical(control$optimization_params, options)
  advanced <- suppressMessages(fit("advanced", control))
  for (term in c("x", "z")) {
    ga <- function(object) object$results[[term]]$diagnostics$ordering$result
    expect_identical(ga(basic)@population, ga(baseline)@population)
    expect_identical(ga(basic)@fitness, ga(baseline)@fitness)
    expect_equal(ga(advanced)@iter, 1L)
    expect_equal(nrow(ga(advanced)@population), 12L)
  }
  expect_silent(fit("none", control))
})

test_that("ordering optimization params warn for ignored GA arguments", {
  block_index_matrix <- matrix(1:4, nrow = 2L)
  block_permutation_indices <- matrix(c(1L, 2L, 2L, 1L), nrow = 2L)
  permutation_indices <- exactt:::.make_permutation_indices(
    block_index_matrix,
    block_permutation_indices
  )

  expect_warning(
    exactt:::.prepare_ordering_optimization_params(
      optimization = "advanced",
      optimization_params = list(type = "real-valued"),
      x1 = matrix(c(1, 2, 4, 7), ncol = 1L),
      x2 = matrix(numeric(0L), nrow = 4L, ncol = 0L),
      block_index_matrix = block_index_matrix,
      full_group_average = .ordering_test_full_group(list(1:4), 2L, 4L),
      permutation_indices = permutation_indices,
      n_original = 4L
    ),
    "Custom 'type' value is ignored"
  )
})

test_that("ordering optimization params leave none optimization unchanged", {
  params <- list(type = "custom", maxiter = 2L)

  expect_identical(
    exactt:::.prepare_ordering_optimization_params(
      optimization = "none",
      optimization_params = params,
      x1 = matrix(1:4, ncol = 1L),
      x2 = matrix(numeric(0L), nrow = 4L, ncol = 0L),
      block_index_matrix = matrix(1:4, nrow = 2L),
      full_group_average = .ordering_test_full_group(list(1:4), 2L, 4L),
      permutation_indices = matrix(1:4, ncol = 1L)
    ),
    params
  )
})

test_that("stratified GA operators preserve stratum membership", {
  context <- exactt:::.make_stratified_ordering_context(
    stratum_row_indices = list(1L:3L, 4L:6L),
    n_original = 6L
  )
  population_function <- exactt:::.make_stratified_ga_population(context)
  mutation_function <- exactt:::.make_stratified_ga_mutation(context)
  crossover_function <- exactt:::.make_stratified_ga_crossover(context)
  ga_object <- GA::ga(
    type = "permutation",
    fitness = function(candidate) 0,
    lower = 1L,
    upper = 6L,
    popSize = 10L,
    maxiter = 1L,
    monitor = FALSE,
    population = population_function,
    mutation = mutation_function,
    crossover = crossover_function,
    seed = 20260615
  )

  apply(
    ga_object@population,
    1L,
    exactt:::.check_stratified_ordering_candidate,
    context = context
  )

  ga_object@population[1L:2L, ] <- rbind(
    c(3L, 1L, 2L, 6L, 4L, 5L),
    c(2L, 3L, 1L, 5L, 6L, 4L)
  )
  mutated <- mutation_function(ga_object, 1L)
  crossed <- crossover_function(ga_object, c(1L, 2L))$children

  expect_silent(exactt:::.check_stratified_ordering_candidate(mutated, context))
  apply(
    crossed,
    1L,
    exactt:::.check_stratified_ordering_candidate,
    context = context
  )
  expect_error(
    exactt:::.check_stratified_ordering_candidate(
      c(1L, 4L, 3L, 2L, 5L, 6L),
      context
    ),
    "permute rows only within strata"
  )
})

test_that("stratified ordering optimization params install custom operators", {
  context <- exactt:::.make_stratified_ordering_context(
    stratum_row_indices = list(1L:3L, 4L:6L),
    n_original = 6L
  )
  permutation_indices <- matrix(
    c(
      1L, 2L, 3L, 4L, 5L, 6L,
      2L, 1L, 3L, 4L, 5L, 6L,
      1L, 2L, 3L, 5L, 4L, 6L
    ),
    nrow = 6L
  )

  params <- exactt:::.prepare_ordering_optimization_params(
    optimization = "basic",
    x1 = matrix(seq_len(6L), ncol = 1L),
    x2 = matrix(numeric(0L), nrow = 6L, ncol = 0L),
    block_index_matrix = NULL,
    full_group_average = .ordering_test_full_group(list(1:3, 4:6), 3L, 6L),
    permutation_indices = permutation_indices,
    n_original = 6L,
    stratified_ordering_context = context
  )

  expect_true(is.function(params$population))
  expect_true(is.function(params$mutation))
  expect_true(is.function(params$crossover))
  expect_true(is.finite(params$fitness(c(2L, 1L, 3L, 5L, 4L, 6L))))
  expect_error(
    exactt:::.prepare_ordering_optimization_params(
      optimization = "advanced",
      optimization_params = list(
        popSize = 4L,
        suggestions = matrix(c(1L, 4L, 3L, 2L, 5L, 6L), nrow = 1L)
      ),
      x1 = matrix(seq_len(6L), ncol = 1L),
      x2 = matrix(numeric(0L), nrow = 6L, ncol = 0L),
      block_index_matrix = NULL,
      full_group_average = .ordering_test_full_group(list(1:3, 4:6), 3L, 6L),
      permutation_indices = permutation_indices,
      n_original = 6L,
      stratified_ordering_context = context
    ),
    "permute rows only within strata"
  )
})

test_that("monolithic fitness function is not exported", {
  expect_false("fitness_function" %in% getNamespaceExports("exactt"))
})
