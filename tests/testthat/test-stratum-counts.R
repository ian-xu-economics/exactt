.count_test_structure <- function(counts = c(2L, 3L), coupling = "unsynchronized",
                                  group = "non_overlapping", global_count = NULL,
                                  abstract = FALSE) {
  data <- data.frame(y = seq_len(24L)^2, d = rep(0:1, 12L),
                     school = rep(c("a", "b"), each = 12L))
  config <- if (abstract) data.frame(n_observations = c(12L, 12L), n_blocks = c(3L, 3L)) else
    data.frame(school = c("a", "b"), n_blocks = c(3L, 3L))
  if (!is.null(counts)) config$n_perms <- counts
  control <- exactt_control(n_perms = global_count, canonical_ordering = FALSE)
  global <- exactt:::.global_setup(y ~ d + school, data = data, parameter = "d",
    n_blocks = 3L, block_config = config, permutation_group = group,
    stratum_coupling = coupling, n_perms = control$n_perms, control = control)
  exactt:::.resolve_single_parameter_permutation_structure(global, "d", control)
}

test_that("local permutation counts retain full bases and Cartesian action grids", {
  for (group in c("non_overlapping", "cyclic")) {
    set.seed(81)
    sampled <- .count_test_structure(group = group)
    full <- .count_test_structure(counts = NULL, group = group)
    expect_identical(sampled$n_perms, 6L)
    expect_equal(sampled$total_n_perms, if (group == "cyclic") 9 else 36)
    expect_identical(sampled$basis_indices, full$basis_indices)
    expect_identical(sampled$permutation_indices[, 1L], 1:24)
    expect_identical(sampled$stratum_summary$n_perms_requested, c(2L, 3L))
    expect_identical(sampled$stratum_summary$n_perms, c(2L, 3L))
    expect_equal(sampled$stratum_summary$total_n_perms,
                 rep(if (group == "cyclic") 3 else 6, 2L))
    for (i in 1:2) {
      rows <- sampled$stratum_row_indices[[i]]
      local <- sampled$permutation_indices[rows, , drop = FALSE]
      expect_equal(ncol(unique(local, MARGIN = 2L)), c(2L, 3L)[i])
      expect_true(all(local %in% rows))
    }
    set.seed(81)
    expect_identical(sampled$permutation_indices,
                     .count_test_structure(group = group)$permutation_indices)
  }
})

test_that("synchronized counts select shared action labels once", {
  for (group in c("non_overlapping", "cyclic")) {
    sampled <- .count_test_structure(c(2L, 2L), "synchronized", group)
    full <- .count_test_structure(NULL, "synchronized", group)
    expect_identical(sampled$n_perms, 2L)
    expect_identical(sampled$basis_indices, full$basis_indices)
    expect_identical(sampled$permutation_indices[1:12, ],
                     sampled$permutation_indices[13:24, ] - 12L)
    expect_error(.count_test_structure(c(2L, 3L), "synchronized", group),
                 "same `n_perms`")
  }
})

test_that("count metadata works for abstract and single identity strata", {
  expect_identical(.count_test_structure(abstract = TRUE)$n_perms, 6L)
  identity <- .count_test_structure(c(1L, 1L))
  expect_identical(identity$permutation_indices, matrix(1:24, ncol = 1L))
  local <- list(list(stratum = "a", row_index = 1:4, n_blocks = 1L, n_perms = 1L))
  cache <- exactt:::.new_permutation_cache()
  structures <- lapply(local, exactt:::.construct_stratum_permutation_structure,
                        permutation_cache = cache, algorithm = "auto")
  sampled <- exactt:::.sample_stratum_permutation_matrices(
    local, structures, "unstratified", NULL, 4L)
  expect_identical(sampled$stratum_structures[[1L]]$permutation_indices,
                   matrix(1:4, ncol = 1L))
})

test_that("count validation rejects malformed or ambiguous budgets", {
  for (count in list(0, -1, 1.5, NA_real_, Inf, "2", 2^32)) {
    expect_error(exactt:::.validate_exactt_block_config_data_frame(
      data.frame(n_blocks = 2L, n_perms = count)), "positive finite integers")
  }
  expect_error(.count_test_structure(c(7L, 2L)), "full group size")
  expect_error(.count_test_structure(global_count = 3L), "not both")
  expect_error(exactt:::.resolve_stratum_counts(
    list(list(n_perms = 1L), list()), c(2L, 2L), "unsynchronized", NULL, 4L),
    "every stratum")
  expect_error(exactt:::.resolve_stratum_counts(
    list(list(n_perms = 50000L), list(n_perms = 50000L)), c(100000L, 100000L),
    "unsynchronized", NULL, 4L), "too large")
  expect_error(exactt:::.validate_stratum_count_controls(
    data.frame(n_blocks = 2L, n_perms = 1L), exactt_control(n_perms = 2L)), "not both")
  expect_error(exactt:::.validate_stratum_count_controls(
    data.frame(n_blocks = 2L, n_perms = 1L), exactt_control(
      permutation_indices = matrix(1:4, ncol = 1L), basis_indices = matrix(1:4, ncol = 1L))),
    "precomputed")
})

test_that("whole-sample and parameter-specific counts pass the public API", {
  set.seed(12)
  data <- data.frame(y = rnorm(40), d = rnorm(40), x = rnorm(40))
  fit <- exactt(y ~ d + x, data, parameter = "d", optimization = "none",
    block_config = data.frame(n_blocks = 3L, n_perms = 2L), studentize = FALSE)
  expect_identical(fit$results$d$diagnostics$permutation_structure$n_perms, 2L)
  fit_list <- exactt(y ~ d + x, data, parameter = c("d", "x"), optimization = "none",
    block_config = list(d = data.frame(n_blocks = 3L, n_perms = 2L),
                        x = data.frame(n_blocks = 3L, n_perms = 3L)), studentize = FALSE)
  expect_identical(fit_list$results$d$diagnostics$permutation_structure$n_perms, 2L)
  expect_identical(fit_list$results$x$diagnostics$permutation_structure$n_perms, 3L)
})

test_that("identity-augmented product grids have valid finite group rank tests", {
  # Enumerate the null orbit and all local size-two subsets in C3 x C3.
  # This checks the Monte Carlo grid law, not asymptotic calibration.
  statistic <- matrix(c(7, 1, 9, 2, 8, 3, 5, 4, 6), nrow = 3L)
  p_values <- numeric(0L)
  for (a in 0:2) for (b in 0:2) for (u in 1:2) for (v in 1:2) {
    grid <- statistic[(a + c(0L, u)) %% 3L + 1L,
                      (b + c(0L, v)) %% 3L + 1L, drop = FALSE]
    p_values <- c(p_values, mean(grid >= statistic[a + 1L, b + 1L]))
  }
  for (alpha in c(0, .25, .5, .75, 1)) {
    expect_lte(mean(p_values <= alpha), alpha + 1e-15)
  }
})

test_that("canonical ordering cannot depend on outcome or its scale", {
  set.seed(712)
  data <- data.frame(y = rnorm(24), d = rep(c(0, 0, 1, 1), 6),
                     x = rep(c(3, 3, 1, 1, 2, 2), 4), school = rep(c("a", "b"), 12))
  control <- exactt_control(n_perms = 2L)
  for (config in list(NULL, data.frame(school = c("a", "b"), n_blocks = 2L))) {
    build <- function(data) exactt:::.global_setup(y ~ d + x + school, data, "d", 2L,
      block_config = config, n_perms = control$n_perms, control = control)
    original <- build(data)
    for (new_y in list(rev(data$y), seq_len(nrow(data)), -1e10 * data$y)) {
      data$y <- new_y
      expect_identical(build(data)$canonical_ordering$row_order,
                       original$canonical_ordering$row_order)
    }
  }
})

test_that("older exactt control objects receive new option defaults", {
  control <- exactt_control(permutation_algorithm = "heap")
  control$permutation_method <- control$permutation_algorithm
  control$permutation_algorithm <- NULL
  control$canonical_ordering <- NULL
  normalized <- exactt:::.normalize_exactt_control(control)
  expect_identical(normalized$permutation_algorithm, "heap")
  expect_true(normalized$canonical_ordering)
})

test_that("GA ordering does not adapt to sampled inference permutations", {
  set.seed(103)
  data <- data.frame(y = rnorm(60), d = rep(0:1, 30), x = rnorm(60),
                     school = rep(c("a", "b"), each = 30))
  control <- exactt_control(canonical_ordering = FALSE,
    optimization_params = list(seed = 765L, maxiter = 2L, popSize = 10L, monitor = FALSE))
  order_for <- function(counts, group) {
    global <- exactt:::.global_setup(y ~ d + x + school, data, "d", 3L,
      block_config = data.frame(school = c("a", "b"), n_blocks = 3L, n_perms = counts),
      permutation_group = group, stratum_coupling = "unsynchronized",
      n_perms = NULL, control = control)
    inputs <- exactt:::.prepare_single_parameter_inputs(global, "d", control)
    exactt:::.run_single_parameter_ordering(inputs, "advanced", control)$ordering$row_order
  }
  for (group in c("non_overlapping", "cyclic")) {
    small <- order_for(c(1L, 2L), group)
    larger <- order_for(c(3L, 3L), group)
    expect_identical(small, larger)
    expect_true(all(small[1:30] %in% 1:30))
    expect_true(all(small[31:60] %in% 31:60))
  }
})

test_that("explicit local blocks never enumerate an unused pooled group", {
  make_global <- function(n, n_blocks, supplied_indices = FALSE) {
    data <- data.frame(y = seq_len(n)^2, d = rep(0:1, length.out = n),
                       school = rep(c("a", "b"), each = n / 2L))
    config <- data.frame(school = c("a", "b"), n_blocks = 2L, n_perms = 2L)
    control <- if (supplied_indices) exactt_control(
      permutation_indices = matrix(seq_len(n), ncol = 1L),
      basis_indices = matrix(seq_len(n), ncol = 1L)) else exactt_control()
    global <- exactt:::.global_setup(y ~ d + school, data, "d", n_blocks,
      block_config = config, stratum_coupling = "unsynchronized",
      n_perms = control$n_perms, control = control)
    list(global = global, control = control)
  }
  # 13! exceeds the ordinary enumeration bound; these local groups have 2! each.
  explicit <- make_global(24L, 13L)
  expect_null(explicit$global$n_blocks)
  expect_identical(ls(explicit$global$permutation_cache$block_permutation_indices), character())
  selected <- exactt:::.resolve_single_parameter_permutation_structure(
    explicit$global, "d", explicit$control)
  expect_identical(selected$n_perms, 4L)
  expect_identical(selected$n_blocks, c(2L, 2L))
  expect_identical(ls(explicit$global$permutation_cache$block_permutation_indices), "2")

  # The old pooled default would select 11 blocks and allocate an 11! template.
  large <- make_global(9000L, NULL)
  expect_null(large$global$n_blocks)
  expect_identical(ls(large$global$permutation_cache$block_permutation_indices), character())
  selected <- exactt:::.resolve_single_parameter_permutation_structure(
    large$global, "d", large$control)
  expect_identical(dim(selected$permutation_indices), c(9000L, 4L))
  expect_identical(ls(large$global$permutation_cache$block_permutation_indices), "2")

  # Supplied matrices retain the original precedence and pooled metadata path.
  supplied <- make_global(24L, 2L, supplied_indices = TRUE)
  expect_identical(supplied$global$n_blocks, 2L)
  expect_identical(supplied$global$n_perms, 1L)
  expect_identical(ls(supplied$global$permutation_cache$block_permutation_indices), character())
})
