test_that("parallel sampled strata are seeded by parameter and preserve worker RNG", {
  skip_on_cran()
  set.seed(123)
  data <- data.frame(y = rnorm(30), a = rnorm(30), b = rnorm(30))
  cluster <- parallel::makePSOCKcluster(2L)
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterSetRNGStream(cluster, 91)
  worker_state <- function() list(kind = RNGkind(), seed = .Random.seed)
  before <- parallel::clusterCall(cluster, worker_state)
  fit <- function(workers) {
    set.seed(801)
    exactt(y ~ a + b, data, parameter = c("a", "b"), n_blocks = 3L,
      block_config = data.frame(n_blocks = 3L, n_perms = 3L),
      parallel = workers, studentize = FALSE,
      control = exactt_control(parallel_type = "PSOCK",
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
    parallel = cluster, studentize = FALSE,
    control = exactt_control(n_perms = 3L))
  expect_identical(parallel::clusterCall(cluster, function() {
    exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  }), list(FALSE))
})
