test_that("seeds follow exact lexicographic ranks of all regressor marginals", {
  X <- cbind(
    later = c(0, 0, 1 + .Machine$double.eps, 1),
    a = c(0, 1, 0, 1),
    "(Intercept)" = rep(1, 4),
    b = c(1, 0, 0, 1),
    nuisance = c(0, 0, 0, 2)
  )
  set.seed(12)
  draws <- sample.int(.Machine$integer.max, 4L)
  state <- .Random.seed
  set.seed(12)
  expect_identical(exactt:::.parameter_seeds(X, colnames(X)),
                   draws[c(3, 2, 4, 2, 1)])
  expect_identical(.Random.seed, state)

  reordered <- X[4:1, 5:1]
  colnames(reordered) <- letters[1:5]
  set.seed(12)
  expect_identical(exactt:::.parameter_seeds(reordered, c("e", "b", "d")),
                   draws[c(3, 2, 2)])

  set.seed(12)
  expect_identical(exactt:::.parameter_seeds(X, c("b", "later", "a")),
                   draws[c(2, 3, 2)])
  expect_identical(.Random.seed, state)

  set.seed(12)
  expect_identical(exactt:::.parameter_seeds(X[, "a", drop = FALSE], "a"),
                   draws[1L])
})

test_that("row order uses the full design while seed ranks use only regressors", {
  # a and b tie as sorted columns but break different row ties. The excluded
  # instruments sort before a and between the intercept and x, respectively.
  data <- data.frame(
    y = (1:12) %% 5, a = rep(c(0, 1, 0, 1), 3), b = rep(c(1, 0, 0, 1), 3),
    x = 11:22, early = rep(c(-1, -1, 0), each = 4), late = 13:2
  )
  set.seed(512)
  before <- .Random.seed
  draws <- sample.int(.Machine$integer.max, 3L)
  after <- .Random.seed
  for (formula in list(y ~ a + b + x, y ~ a + b + x | a + b + early + late)) {
    set.seed(512)
    global <- exactt:::.global_setup(
      formula, data, parameter = c("x", "b", "a"), n_blocks = 3L,
      n_perms = 3L, control = exactt_control(n_perms = 3L)
    )
    expect_identical(.Random.seed, before)
    expected_rows <- if (global$is_iv) {
      with(data, order(early, a, b, late, x))
    } else {
      with(data, order(a, b, x))
    }
    expect_identical(global$canonical_ordering$row_order, expected_rows)
    expect_identical(global$parameter_seed_ranks, c(2L, 1L, 1L, 3L))
    seeds <- exactt:::.parameter_seeds(
      global$X, global$parameter, global$parameter_seed_ranks
    )
    expect_identical(seeds, draws[c(3L, 1L, 1L)])
    expect_identical(.Random.seed, after)
  }
})

test_that("each fit computes column marginals once and only for the needed design", {
  widths <- integer()
  original <- exactt:::.canonical_column_order_by_marginals
  local_mocked_bindings(
    .canonical_column_order_by_marginals = function(X, ...) {
      widths <<- c(widths, ncol(X))
      original(X, ...)
    },
    .package = "exactt"
  )
  fit <- function(formula, config = NULL, enabled = TRUE) {
    set.seed(801)
    exactt(formula, mtcars, n_blocks = 3L, block_config = config,
      studentize = FALSE, optimization = "none",
      control = exactt_control(n_perms = 3L, canonical_ordering = enabled))
    .Random.seed
  }
  iv <- mpg ~ wt + am | drat + am
  state <- fit(mpg ~ wt + am)
  expect_identical(fit(iv), state)
  expect_identical(fit(iv, data.frame(am = 0:1, n_blocks = 3L)), state)
  expect_identical(fit(iv, enabled = FALSE), state)
  # Only drat adds a column to the IV marginal sort. Both the intercept
  # and am already appear in X.
  expect_identical(widths, c(3L, 4L, 3L, 3L))
})

test_that("IV sort reduction preserves full-design row order, seeds and RNG state", {
  formulas <- list(
    mpg ~ wt + hp | drat + hp,
    mpg ~ wt + factor(cyl) | drat + factor(cyl),
    mpg ~ wt + hp | drat + I(-hp)
  )
  control <- exactt_control(n_perms = 7L, permutation_algorithm = "heap")
  for (formula in formulas) {
    model <- exactt:::.construct_global_model_matrices(formula, mtcars)
    full <- cbind(model$X, model$Z)
    columns <- exactt:::.canonical_column_order_by_marginals(full, ncol(model$X))
    rows <- as.integer(do.call(order, as.data.frame(full[, columns$order])))

    set.seed(801)
    before <- .Random.seed
    expected <- exactt:::.parameter_seeds(model$X, "wt", columns$parameter_seed_ranks)
    after <- .Random.seed

    set.seed(801)
    global <- exactt:::.global_setup(
      formula, mtcars, parameter = "wt", n_blocks = 4L,
      n_perms = control$n_perms, control = control
    )
    expect_identical(.Random.seed, before)
    expect_identical(global$canonical_ordering$row_order, rows)
    expect_identical(global$parameter_seed_ranks, columns$parameter_seed_ranks)
    expect_identical(global$Z, exactt:::.subset_matrix_rows_preserving_attributes(model$Z, rows))
    expect_identical(global$Z_excluded, model$Z_excluded[rows, , drop = FALSE])
    seeds <- exactt:::.parameter_seeds(global$X, "wt", global$parameter_seed_ranks)
    expect_identical(seeds, expected)
    expect_identical(.Random.seed, after)
  }
})

test_that("stratified IV fits retain full-design row order, seeds and RNG state", {
  formulas <- list(
    mpg ~ wt + hp + am | drat + hp + am,
    mpg ~ wt + factor(cyl) + am | drat + factor(cyl) + am,
    mpg ~ wt + hp + am | drat + I(-hp) + am
  )
  config <- data.frame(am = 0:1, n_blocks = 4L)
  control <- exactt_control(n_perms = 7L, permutation_algorithm = "heap")
  for (formula in formulas) {
    model <- exactt:::.construct_global_model_matrices(formula, mtcars)
    # Reference order keeps every shared column in the original X, Z order.
    full <- cbind(model$X, model$Z)
    keys <- cbind(am = mtcars$am, full[, colnames(full) != "am", drop = FALSE])
    rows <- do.call(order, as.data.frame(keys))
    parameter <- c("wt", "am")
    set.seed(801)
    before <- .Random.seed
    expected <- exactt:::.parameter_seeds(model$X, parameter)
    after <- .Random.seed

    set.seed(801)
    global <- exactt:::.global_setup(
      formula, mtcars, parameter = parameter, n_blocks = NULL,
      block_config = config, n_perms = control$n_perms, control = control
    )
    expect_identical(.Random.seed, before)
    expect_identical(global$canonical_ordering$row_order, rows)
    expect_identical(global$Z, exactt:::.subset_matrix_rows_preserving_attributes(model$Z, rows))
    seeds <- exactt:::.parameter_seeds(global$X, parameter, global$parameter_seed_ranks)
    expect_identical(seeds, expected)
    expect_identical(.Random.seed, after)
  }
})

# Use a fixed enumeration so the sampled columns can be checked directly.
rng_fit <- function(workers, parameter = c("wt", "hp"),
                    formula = mpg ~ wt + hp + qsec, data = mtcars,
                    canonical = TRUE, type = "PSOCK", n_perms = 7L) {
  set.seed(801)
  fit <- exactt(formula, data, parameter = parameter, n_blocks = 4L,
    studentize = FALSE, optimization = "none",
    control = exactt_control(parallel = workers, parallel_type = type,
      n_perms = n_perms, permutation_algorithm = "heap",
      canonical_ordering = canonical, return_permutation_matrices = TRUE))
  list(enabled = fit$parallel$enabled, state = .Random.seed,
       indices = lapply(fit$results, function(result) {
         result$diagnostics$permutation_structure$permutation_indices
       }))
}

test_that("all sequential fits use seeds from the full regressor matrix", {
  full <- rng_fit(FALSE, n_perms = 24L)
  draw <- function() full$indices$wt[, c(1L, sample(2:24, 6L))]

  # The minima order the columns as (Intercept), wt, qsec, hp.
  set.seed(801)
  seeds <- sample.int(.Machine$integer.max, 4L)
  state <- .Random.seed
  expect_identical(full$state, state)
  set.seed(seeds[2L])
  wt <- draw()
  set.seed(seeds[4L])
  hp <- draw()
  expected <- list(enabled = FALSE, state = state, indices = list(wt = wt, hp = hp))
  expect_identical(rng_fit(FALSE), expected)
  expect_identical(rng_fit(1L), expected)
  for (workers in list(FALSE, TRUE, 1L, 2L)) {
    expect_identical(rng_fit(workers, "hp"),
                     list(enabled = FALSE, state = state, indices = list(hp = hp)))
  }
})

test_that("sampling follows the regressor across equivalent requests and designs", {
  base <- rng_fit(FALSE)
  reversed <- rng_fit(FALSE, c("hp", "wt"), mpg ~ qsec + hp + wt)
  expect_identical(reversed$indices, rev(base$indices))
  renamed <- transform(mtcars, mass = wt, power = hp, response = -mpg)
  for (canonical in c(TRUE, FALSE)) {
    changed <- rng_fit(FALSE, c("mass", "power"), response ~ power + qsec + mass,
                       renamed[32:1, ], canonical)
    expect_identical(unname(changed$indices), unname(base$indices))
    expect_identical(changed$state, base$state)
  }

  # An excluded instrument with a minimum between wt and qsec adds no seed.
  iv <- rng_fit(FALSE, formula = mpg ~ wt + hp + qsec | wt + drat + qsec)
  expect_identical(iv, base)

  tied <- rng_fit(FALSE, c("wt", "other"), mpg ~ wt + other + hp,
                  transform(mtcars, other = rev(wt)), canonical = FALSE)
  expect_identical(tied$indices$wt, tied$indices$other)
  set.seed(801)
  sample.int(.Machine$integer.max, 3L)
  expect_identical(tied$state, .Random.seed)
})

test_that("worker count and cluster type leave sampled indices unchanged", {
  skip_on_cran()
  local <- rng_fit(FALSE)
  automatic <- rng_fit(TRUE)
  expect_identical(automatic$indices, local$indices)
  expect_identical(automatic$state, local$state)
  types <- if (.Platform$OS.type == "windows") "PSOCK" else c("PSOCK", "FORK")
  for (type in types) {
    pair <- rng_fit(2L, type = type)
    expect_true(pair$enabled)
    expect_identical(pair$indices, local$indices)
    expect_identical(pair$state, local$state)
  }
})

test_that("a failed local parameter restores RNG algorithms and state", {
  set.seed(192)
  kind <- RNGkind()
  state <- .Random.seed
  fail <- function(parameter) {
    RNGkind("Super-Duper", "Box-Muller")
    stop("parameter failed")
  }
  expect_error(exactt:::.apply_seeded_parameters("a", 17L, fail, NULL),
               "parameter failed")
  expect_identical(RNGkind(), kind)
  expect_identical(.Random.seed, state)
})

test_that("parallel sampled strata are seeded by parameter and preserve worker RNG", {
  skip_on_cran()
  set.seed(123)
  data <- data.frame(y = rnorm(30), a = rnorm(30), b = rnorm(30))
  cluster <- parallel::makePSOCKcluster(2L)
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterSetRNGStream(cluster, 91)
  worker_state <- function() list(kind = RNGkind(), seed = .Random.seed)
  before <- parallel::clusterCall(cluster, worker_state)
  fit <- function(workers, parameter = c("a", "b")) {
    set.seed(801)
    exactt(y ~ a + b, data, parameter = parameter, n_blocks = 3L,
      block_config = data.frame(n_blocks = 3L, n_perms = 3L),
      studentize = FALSE,
      control = exactt_control(parallel = workers, parallel_type = "PSOCK",
        return_permutation_matrices = TRUE))
  }
  # GA call environments contain the caller's changing local bindings; compare
  # reproducible numerical outputs and random choices rather than environments.
  outcomes <- function(fit) lapply(fit$results, function(result) list(
    p_value = result$p_value, curve = result$pvalue_curve,
    statistic = result$statistic,
    permutations = result$diagnostics$permutation_structure,
    order = result$diagnostics$ordering$row_order
  ))
  original_kind <- RNGkind()
  first <- fit(cluster)
  master_seed <- .Random.seed
  second <- fit(cluster)
  expect_identical(outcomes(first), outcomes(second))
  expect_identical(.Random.seed, master_seed)
  expect_identical(RNGkind(), original_kind)
  expect_identical(parallel::clusterCall(cluster, worker_state), before)
  one_worker <- cluster[1L]
  class(one_worker) <- class(cluster)
  third <- fit(one_worker)
  expect_identical(outcomes(first), outcomes(third))
  # Reverse task order so each coefficient runs on the other worker.
  swapped <- fit(cluster, c("b", "a"))
  expect_identical(outcomes(swapped), rev(outcomes(first)))

  single <- fit(cluster, parameter = "a")
  expect_false(single$parallel$enabled)
  expect_identical(outcomes(single), outcomes(first)["a"])
  expect_identical(.Random.seed, master_seed)
  expect_identical(parallel::clusterCall(cluster, worker_state), before)

  expect_error(exactt:::.apply_seeded_parameters(
    c("a", "b"), c(1L, 2L), function(x) stop("parameter failed"), cluster
  ), "parameter failed")
  expect_identical(parallel::clusterCall(cluster, worker_state), before)
})

test_that("parallel sampling restores workers without an existing RNG seed", {
  skip_on_cran()
  cluster <- parallel::makePSOCKcluster(1L)
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterCall(cluster, function() {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  })
  set.seed(17)
  data <- data.frame(y = rnorm(20), a = rnorm(20), b = rnorm(20))
  exactt(y ~ a + b, data, parameter = c("a", "b"), n_blocks = 3L,
    studentize = FALSE,
    control = exactt_control(n_perms = 3L, parallel = cluster))
  expect_identical(parallel::clusterCall(cluster, function() {
    exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  }), list(FALSE))
})
