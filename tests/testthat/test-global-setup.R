test_that("global setup creates summary dimensions before parameter work", {
  data <- data.frame(
    y = seq_len(20L),
    d = rep(c(0, 1), 10L),
    x = seq_len(20L) / 10
  )
  control <- exactt_control(
    n_perms = 1L,
    permutation_indices = matrix(seq_len(20L), ncol = 1L),
    basis_indices = matrix(seq_len(20L), ncol = 1L)
  )

  global <- exactt:::.global_setup(
    formula = y ~ d + x,
    data = data,
    parameter = "d",
    n_blocks = NULL,
    n_perms = control$n_perms,
    control = control
  )

  expect_identical(global$n_original, 20L)
  expect_identical(global$n_rand, 20L)
  expect_identical(global$n_obs, 20L)
  expect_identical(global$p2, 2L)
  expect_identical(global$p2i, 3L)
  expect_identical(global$n_blocks, 5L)
  expect_false(global$is_iv)
  expect_equal(global$Z, global$X)
  expect_s3_class(global$permutation_cache, "exactt_permutation_cache")
  expect_identical(global$permutation_cache$algorithm, "auto")
  expect_false(exists(
    "5",
    envir = global$permutation_cache$block_permutation_basis_indices,
    inherits = FALSE
  ))
  expect_false(exists(
    "5",
    envir = global$permutation_cache$block_permutation_indices,
    inherits = FALSE
  ))

  expect_identical(global$global_summary$n_original, 20L)
  expect_identical(global$global_summary$n_rand, 20L)
  expect_identical(global$global_summary$n_randomized, 0L)
  expect_identical(global$global_summary$n_obs, 20L)
  expect_identical(global$global_summary$p2, 2L)
  expect_identical(global$global_summary$p2i, 3L)
  expect_identical(global$global_summary$n_instruments, 3L)
  expect_false(global$global_summary$is_iv)
  expect_identical(global$global_summary$n_blocks, 5L)
  expect_identical(global$global_summary$n_perms, 1L)
})

test_that("precomputed indices skip unused block-permutation caches", {
  n_obs <- 200L
  indices <- cbind(
    identity = seq_len(n_obs),
    reverse = rev(seq_len(n_obs))
  )
  control <- exactt_control(
    permutation_indices = indices,
    basis_indices = indices
  )

  expect_no_error(
    global <- exactt:::.global_setup(
      formula = y ~ d + z,
      data = data.frame(
        y = seq_len(n_obs),
        d = rep(0:1, each = n_obs / 2L),
        z = rep(seq_len(n_obs / 2L), 2L)
      ),
      parameter = "d",
      n_blocks = 100L,
      n_perms = control$n_perms,
      control = control
    )
  )

  expect_false(exists(
    "100",
    envir = global$permutation_cache$block_permutation_basis_indices,
    inherits = FALSE
  ))
  expect_false(exists(
    "100",
    envir = global$permutation_cache$block_permutation_indices,
    inherits = FALSE
  ))
})

test_that("global design summary resolves effective permutation count", {
  X <- stats::model.matrix(
    ~ d + x,
    data.frame(d = rep(c(0, 1), 5L), x = seq_len(10L))
  )

  default_summary <- exactt:::.summarize_global_design(
    X = X,
    n_blocks = 5L
  )
  subset_summary <- exactt:::.summarize_global_design(
    X = X,
    n_blocks = 5L,
    n_perms = 7L
  )
  capped_summary <- exactt:::.summarize_global_design(
    X = X,
    n_blocks = 5L,
    n_perms = 1000L
  )

  expect_identical(default_summary$n_perms, 120L)
  expect_identical(subset_summary$n_perms, 7L)
  expect_identical(capped_summary$n_perms, 120L)
})

test_that("global setup canonicalizes row order before optimization", {
  data <- data.frame(
    y = c(30, 10, 20, 40),
    d = c(1, 0, 0, 1),
    x = c(2, 2, 1, 1)
  )
  control <- exactt_control(
    n_perms = 1L,
    permutation_indices = matrix(seq_len(4L), ncol = 1L),
    basis_indices = matrix(seq_len(4L), ncol = 1L)
  )

  global <- exactt:::.global_setup(
    formula = y ~ 0 + d + x,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    n_perms = control$n_perms,
    control = control,
    optimization = "basic"
  )

  expect_identical(global$canonical_ordering$row_order, c(3L, 2L, 4L, 1L))
  expect_true(global$canonical_ordering$applied)
  expect_true(global$global_summary$used_canonical_ordering)
  expect_equal(drop(global$y), data$y[global$canonical_ordering$row_order])
  expect_equal(global$model_frame$y, data$y[global$canonical_ordering$row_order])
  expect_identical(colnames(global$X), c("d", "x"))
  expect_identical(global$parameter, "d")
  expect_identical(attr(global$X, "assign"), c(1L, 2L))
})

test_that("global canonical ordering retains input order for complete design ties", {
  data <- data.frame(
    y = c(30, 10, 20, 40),
    d = c(0, 0, 0, 1),
    x = c(1, 1, 1, 2)
  )
  shuffled_data <- data[c(3L, 1L, 4L, 2L), , drop = FALSE]
  control <- exactt_control(
    n_perms = 1L,
    permutation_indices = matrix(seq_len(4L), ncol = 1L),
    basis_indices = matrix(seq_len(4L), ncol = 1L)
  )

  original_global <- exactt:::.global_setup(
    formula = y ~ 0 + d + x,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    n_perms = control$n_perms,
    control = control,
    optimization = "basic"
  )
  shuffled_global <- exactt:::.global_setup(
    formula = y ~ 0 + d + x,
    data = shuffled_data,
    parameter = "d",
    n_blocks = 2L,
    n_perms = control$n_perms,
    control = control,
    optimization = "basic"
  )

  # Outcome-dependent tie breaking would compromise conditional exchangeability.
  expect_equal(drop(original_global$y), c(30, 10, 20, 40))
  expect_equal(drop(shuffled_global$y), c(20, 30, 10, 40))
  expect_equal(unname(original_global$X), unname(shuffled_global$X))
  expect_identical(original_global$canonical_ordering$row_order, 1:4)
})

test_that("global setup canonicalizes row order without optimization", {
  data <- data.frame(
    y = c(30, 10, 20, 40),
    d = c(1, 0, 0, 1),
    x = c(2, 2, 1, 1)
  )
  control <- exactt_control(
    n_perms = 1L,
    permutation_indices = matrix(seq_len(4L), ncol = 1L),
    basis_indices = matrix(seq_len(4L), ncol = 1L)
  )

  global <- exactt:::.global_setup(
    formula = y ~ 0 + d + x,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    n_perms = control$n_perms,
    control = control,
    optimization = "none"
  )

  expect_identical(global$canonical_ordering$row_order, c(3L, 2L, 4L, 1L))
  expect_true(global$canonical_ordering$applied)
  expect_true(global$global_summary$used_canonical_ordering)
  expect_identical(
    global$canonical_ordering$method,
    "column-marginal lexicographic"
  )
  expect_equal(drop(global$y), data$y[c(3L, 2L, 4L, 1L)])
})

test_that("global setup can retain the input row order", {
  data <- data.frame(
    y = c(30, 10, 20, 40),
    d = c(1, 0, 0, 1),
    x = c(2, 2, 1, 1)
  )
  control <- exactt_control(
    n_perms = 1L,
    permutation_indices = matrix(seq_len(4L), ncol = 1L),
    basis_indices = matrix(seq_len(4L), ncol = 1L),
    canonical_ordering = FALSE,
    return_canonical_ordering = TRUE
  )

  global <- exactt:::.global_setup(
    formula = y ~ 0 + d + x,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    n_perms = control$n_perms,
    control = control,
    optimization = "basic"
  )

  expect_false(global$canonical_ordering$applied)
  expect_identical(global$canonical_ordering$method, "none")
  expect_identical(global$canonical_ordering$row_order, seq_len(nrow(data)))
  expect_identical(global$canonical_ordering$stratum_columns, character(0L))
  expect_false(global$global_summary$used_canonical_ordering)
  expect_identical(global$global_summary$canonical_ordering_method, "none")
  expect_identical(global$global_summary$canonical_row_order, seq_len(nrow(data)))
  expect_equal(drop(global$y), data$y)
  expect_equal(unname(global$X), unname(stats::model.matrix(y ~ 0 + d + x, data)))
  expect_equal(global$model_frame, stats::model.frame(y ~ 0 + d + x, data))
})

test_that("abstract block_config does not condition canonical ordering", {
  data <- data.frame(
    y = c(70, 10, 50, 20, 60, 30, 40),
    d = c(1, 0, 1, 0, 1, 0, 1),
    x = c(4, 1, 3, 2, 2, 4, 1)
  )
  block_config <- data.frame(
    n_observations = c(3L, 4L),
    n_blocks = c(3L, 2L)
  )
  control <- exactt_control(n_perms = 1L)

  pooled <- exactt:::.global_setup(
    formula = y ~ d + x,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    n_perms = control$n_perms,
    control = control,
    optimization = "none"
  )
  abstract <- exactt:::.global_setup(
    formula = y ~ d + x,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    block_config = block_config,
    n_perms = control$n_perms,
    control = control,
    optimization = "none"
  )

  expect_identical(
    abstract$canonical_ordering$row_order,
    pooled$canonical_ordering$row_order
  )
  expect_identical(
    abstract$canonical_ordering$stratum_columns,
    character(0L)
  )
  expect_equal(abstract$X, pooled$X)
  expect_equal(abstract$y, pooled$y)
})

test_that("block_config canonical ordering groups strata without optimization", {
  data <- data.frame(
    y = c(40, 20, 30, 10),
    x = c(2, 2, 1, 1),
    school = c("b", "a", "b", "a")
  )
  block_config <- data.frame(
    school = c("a", "b"),
    n_blocks = c(2L, 2L)
  )
  control <- exactt_control(n_perms = 1L)

  global <- exactt:::.global_setup(
    formula = y ~ x + school,
    data = data,
    parameter = "x",
    n_blocks = 2L,
    block_config = block_config,
    n_perms = control$n_perms,
    control = control,
    optimization = "none"
  )

  expect_identical(global$canonical_ordering$row_order, c(4L, 2L, 3L, 1L))
  expect_true(global$canonical_ordering$applied)
  expect_identical(
    global$canonical_ordering$method,
    "block-config stratified lexicographic"
  )
  expect_identical(global$canonical_ordering$stratum_columns, "school")
  expect_identical(as.character(global$model_frame$school), c("a", "a", "b", "b"))
})

test_that("stratified IV sorting removes shared columns after separating strata", {
  data <- expand.grid(z = 1:0, x = 0:1, w = 0:1, site = 2:1, grade = 2:1)
  # Repeat opposite corners to create complete ties and keep binary counts equal.
  data <- data[c(1L, nrow(data), seq_len(nrow(data))), ]
  model <- list(
    is_iv = TRUE, model_frame = data,
    X = with(data, cbind(x, site, grade, w)),
    Z = with(data, cbind(grade, alias = w, z, site_copy = site, neg = -x))
  )
  frame <- exactt:::.make_global_stratified_canonical_sort_frame(
    model, c("site", "grade")
  )

  # Only alias duplicates a remaining regressor. z has the same marginal
  # as w but breaks ties, and site has already left the regressor matrix.
  expected <- with(data, cbind(site, grade, x, w, z, site, -x))
  expect_identical(unname(as.matrix(frame)), unname(expected))
  expect_identical(exactt:::.canonical_row_order_by_sort_frame(frame),
                   with(data, order(site, grade, x, w, z)))
})

test_that("block_config canonical ordering uses named-list stratum-column union", {
  data <- data.frame(
    y = seq_len(8L),
    d = c(0, 1, 0, 1, 1, 0, 1, 0),
    x = c(4, 2, 3, 1, 6, 5, 8, 7),
    school = c("b", "a", "b", "a", "b", "a", "b", "a"),
    grade = c(2L, 2L, 1L, 1L, 1L, 2L, 2L, 1L)
  )
  block_config <- list(
    d = data.frame(school = c("a", "b"), n_blocks = c(2L, 2L)),
    x = data.frame(grade = c(1L, 2L), n_blocks = c(2L, 2L))
  )
  control <- exactt_control(n_perms = 1L)

  global <- exactt:::.global_setup(
    formula = y ~ d + x + school + grade,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    block_config = block_config,
    n_perms = control$n_perms,
    control = control,
    optimization = "none"
  )

  expect_identical(global$canonical_ordering$stratum_columns, c("school", "grade"))
  expect_identical(
    as.character(global$model_frame$school),
    c("a", "a", "a", "a", "b", "b", "b", "b")
  )
  expect_identical(global$model_frame$grade, c(1L, 1L, 2L, 2L, 1L, 1L, 2L, 2L))
})

test_that("block_config canonical ordering never uses y to break design ties", {
  data <- data.frame(
    y = c(2, 1, 4, 3),
    school = c("a", "a", "b", "b")
  )
  block_config <- data.frame(
    school = c("a", "b"),
    n_blocks = c(2L, 2L)
  )
  control <- exactt_control(n_perms = 1L)

  global <- exactt:::.global_setup(
    formula = y ~ school,
    data = data,
    parameter = "schoolb",
    n_blocks = 2L,
    block_config = block_config,
    n_perms = control$n_perms,
    control = control,
    optimization = "none"
  )

  expect_identical(global$canonical_ordering$row_order, 1:4)
  expect_identical(drop(global$y), data$y)
})

test_that("block_config canonical ordering errors on missing stratum columns", {
  data <- data.frame(
    y = seq_len(4L),
    d = c(0, 1, 0, 1),
    school = c("a", "a", "b", "b")
  )
  block_config <- data.frame(
    school = c("a", "b"),
    n_blocks = c(2L, 2L)
  )
  control <- exactt_control(n_perms = 1L)

  expect_error(
    exactt:::.global_setup(
      formula = y ~ d,
      data = data,
      parameter = "d",
      n_blocks = 2L,
      block_config = block_config,
      n_perms = control$n_perms,
      control = control,
      optimization = "none"
    ),
    "`block_config` contains columns not found in the model frame: school"
  )
})

test_that("block_config accepts syntactic names for transformed stratum terms", {
  data <- data.frame(
    y = seq_len(10L),
    d = rep(c(0, 1), 5L),
    S = rep(seq_len(5L), each = 2L)
  )
  block_config <- data.frame(
    "as.factor(S)" = seq_len(5L),
    n_blocks = rep(2L, 5L)
  )
  control <- exactt_control(n_perms = 1L)

  expect_identical(names(block_config), c("as.factor.S.", "n_blocks"))

  global <- exactt:::.global_setup(
    formula = y ~ d + as.factor(S),
    data = data,
    parameter = "d",
    n_blocks = 2L,
    block_config = block_config,
    n_perms = control$n_perms,
    control = control,
    optimization = "none"
  )
  inputs <- exactt:::.prepare_single_parameter_inputs(
    global = global,
    parameter = "d",
    control = control
  )

  expect_identical(global$canonical_ordering$stratum_columns, "as.factor(S)")
  expect_identical(names(global$block_config), c("as.factor(S)", "n_blocks"))
  expect_identical(
    names(inputs$block_config),
    c("parameter", "stratum", "as.factor(S)", "n_blocks")
  )
  expect_true(inputs$is_stratified)
  expect_identical(length(inputs$stratum_structures), 5L)
})

test_that("global setup defaults parameter to all RHS columns", {
  data <- data.frame(
    y = seq_len(8L),
    d = rep(c(0, 1), 4L),
    x = seq_len(8L) / 10
  )
  control <- exactt_control(
    n_perms = 1L,
    permutation_indices = matrix(seq_len(8L), ncol = 1L),
    basis_indices = matrix(seq_len(8L), ncol = 1L)
  )

  global <- exactt:::.global_setup(
    formula = y ~ d + x,
    data = data,
    parameter = NULL,
    n_blocks = 4L,
    n_perms = control$n_perms,
    control = control
  )

  expect_identical(global$parameter, c("d", "x"))
  expect_identical(global$global_summary$parameter, c("d", "x"))
  expect_identical(global$global_summary$n_parameters, 2L)
})

test_that("global setup resolves transformed term parameters", {
  data <- data.frame(
    y = seq_len(6L),
    dose = rep(c(0.5, 1, 2), each = 2L),
    supp = rep(c("OJ", "VC"), 3L)
  )
  control <- exactt_control(
    n_perms = 1L,
    permutation_indices = matrix(seq_len(6L), ncol = 1L),
    basis_indices = matrix(seq_len(6L), ncol = 1L)
  )

  by_term <- exactt:::.global_setup(
    formula = y ~ as.factor(dose) + supp,
    data = data,
    parameter = "as.factor(dose)",
    n_blocks = 3L,
    n_perms = control$n_perms,
    control = control
  )
  by_factor_column <- exactt:::.global_setup(
    formula = y ~ as.factor(dose) + supp,
    data = data,
    parameter = "as.factor(dose)1",
    n_blocks = 3L,
    n_perms = control$n_perms,
    control = control
  )
  by_factor_and_supp_terms <- exactt:::.global_setup(
    formula = y ~ as.factor(dose) + supp,
    data = data,
    parameter = c("as.factor(dose)", "supp"),
    n_blocks = 3L,
    n_perms = control$n_perms,
    control = control
  )

  expect_identical(
    by_term$parameter,
    c("as.factor(dose)1", "as.factor(dose)2")
  )
  expect_identical(by_factor_column$parameter, "as.factor(dose)1")
  expect_identical(
    by_factor_and_supp_terms$parameter,
    c("as.factor(dose)1", "as.factor(dose)2", "suppVC")
  )
  expect_error(
    exactt:::.global_setup(
      formula = y ~ as.factor(dose) + supp,
      data = data,
      parameter = "dose",
      n_blocks = 3L,
      n_perms = control$n_perms,
      control = control
    ),
    "not model-matrix columns, or formula terms"
  )
})

test_that("exactt accepts formula terms for transformed parameters", {
  data <- data.frame(
    y = seq_len(6L),
    dose = rep(c(0.5, 1, 2), each = 2L),
    supp = rep(c("OJ", "VC"), 3L)
  )

  fit <- exactt(
    formula = y ~ as.factor(dose) + supp,
    data = data,
    parameter = "as.factor(dose)",
    n_blocks = 3L,
    studentize = FALSE,
    optimization = "none",
    control = exactt_control(n_perms = 1L)
  )

  expect_identical(
    fit$parameter,
    c("as.factor(dose)1", "as.factor(dose)2")
  )
  expect_named(fit$results, fit$parameter)
})

test_that("exactt evaluates variables from the formula environment", {
  y <- c(4.0, 5.2, 5.8, 7.1, 8.0, 8.9, 10.2, 11.0)
  dose <- c(0, 1, 0, 1, 2, 2, 3, 3)

  fit <- exactt(
    y ~ dose,
    parameter = "dose",
    n_blocks = 4L,
    studentize = FALSE,
    optimization = "none",
    control = exactt_control(n_perms = 1L)
  )

  expect_identical(fit$parameter, "dose")
  expect_identical(fit$global$n_original, 8L)
  expect_named(fit$results, "dose")
})

test_that("matrix formula terms resolve as parameter groups without data", {
  y <- c(4.0, 5.2, 5.8, 7.1, 8.0, 8.9, 10.2, 11.0)
  X <- cbind(
    dose = c(0, 1, 0, 1, 2, 2, 3, 3),
    vc = c(0, 1, 1, 0, 0, 1, 0, 1)
  )
  control <- exactt_control(
    n_perms = 1L,
    permutation_indices = matrix(seq_len(8L), ncol = 1L),
    basis_indices = matrix(seq_len(8L), ncol = 1L)
  )

  by_term <- exactt:::.global_setup(
    formula = y ~ X,
    data = NULL,
    parameter = "X",
    n_blocks = 4L,
    n_perms = control$n_perms,
    control = control
  )
  by_column <- exactt:::.global_setup(
    formula = y ~ X,
    data = NULL,
    parameter = "Xdose",
    n_blocks = 4L,
    n_perms = control$n_perms,
    control = control
  )
  by_default <- exactt:::.global_setup(
    formula = y ~ X,
    data = NULL,
    parameter = NULL,
    n_blocks = 4L,
    n_perms = control$n_perms,
    control = control
  )

  expect_identical(colnames(by_term$X), c("(Intercept)", "Xdose", "Xvc"))
  expect_identical(by_term$parameter, c("Xdose", "Xvc"))
  expect_identical(by_column$parameter, "Xdose")
  expect_identical(by_default$parameter, c("Xdose", "Xvc"))
})

test_that("global setup resolves protected polynomial terms exactly", {
  data <- data.frame(
    y = seq_len(6L),
    dose = seq_len(6L)
  )
  control <- exactt_control(
    n_perms = 1L,
    permutation_indices = matrix(seq_len(6L), ncol = 1L),
    basis_indices = matrix(seq_len(6L), ncol = 1L)
  )

  global <- exactt:::.global_setup(
    formula = y ~ I(dose^2),
    data = data,
    parameter = "I(dose^2)",
    n_blocks = 3L,
    n_perms = control$n_perms,
    control = control
  )

  expect_identical(global$parameter, "I(dose^2)")
})

test_that("global setup default parameter respects no-intercept formulas", {
  data <- data.frame(
    y = seq_len(6L),
    d = rep(c(0, 1), 3L),
    x = seq_len(6L)
  )
  control <- exactt_control(
    n_perms = 1L,
    permutation_indices = matrix(seq_len(6L), ncol = 1L),
    basis_indices = matrix(seq_len(6L), ncol = 1L)
  )

  global <- exactt:::.global_setup(
    formula = y ~ 0 + d + x,
    data = data,
    parameter = NULL,
    n_blocks = 6L,
    n_perms = control$n_perms,
    control = control
  )

  expect_identical(global$parameter, c("d", "x"))
})

test_that("global setup errors when default parameter has no RHS columns", {
  data <- data.frame(y = seq_len(4L))
  control <- exactt_control(
    n_perms = 1L,
    permutation_indices = matrix(seq_len(4L), ncol = 1L),
    basis_indices = matrix(seq_len(4L), ncol = 1L)
  )

  expect_error(
    exactt:::.global_setup(
      formula = y ~ 1,
      data = data,
      parameter = NULL,
      n_blocks = 4L,
      n_perms = control$n_perms,
      control = control
    ),
    "no non-intercept right-hand-side columns"
  )
})

test_that("global setup counts designs without an intercept", {
  data <- data.frame(
    y = seq_len(6L),
    d = rep(c(0, 1), 3L),
    x = seq_len(6L)
  )
  control <- exactt_control(
    n_perms = 1L,
    permutation_indices = matrix(seq_len(6L), ncol = 1L),
    basis_indices = matrix(seq_len(6L), ncol = 1L)
  )

  global <- exactt:::.global_setup(
    formula = y ~ 0 + d + x,
    data = data,
    parameter = "d",
    n_blocks = 6L,
    n_perms = control$n_perms,
    control = control
  )

  expect_identical(global$p2, 2L)
  expect_identical(global$p2i, 2L)
  expect_identical(global$n_blocks, 6L)
})

test_that("global setup generates block and permutation indices", {
  data <- data.frame(
    y = seq_len(5L),
    d = c(0, 1, 0, 1, 0),
    x = c(1, 2, 4, 8, 16)
  )
  control <- exactt_control(n_perms = 2L)

  global <- exactt:::.global_setup(
    formula = y ~ d + x,
    data = data,
    parameter = "d",
    n_blocks = 2L,
    n_perms = control$n_perms,
    control = control
  )

  expect_identical(global$n_rand, 4L)
  expect_identical(global$n_obs, 5L)
  expect_identical(global$global_summary$n_rand, 4L)
  expect_identical(global$global_summary$n_randomized, 4L)
  expect_identical(global$global_summary$n_obs, 5L)
  expect_identical(global$n_remainder_indices, 5L)
  expect_identical(global$global_summary$n_remainder, 1L)
  expect_identical(global$global_summary$n_remainder_indices, 5L)
  expect_false("block_index_matrix" %in% names(global))
  expect_false("permutation_indices" %in% names(global))
  expect_false("basis_indices" %in% names(global))
  expect_true(exists(
    "2",
    envir = global$permutation_cache$block_permutation_basis_indices,
    inherits = FALSE
  ))
  expect_true(exists(
    "2",
    envir = global$permutation_cache$block_permutation_indices,
    inherits = FALSE
  ))

  inputs <- exactt:::.prepare_single_parameter_inputs(
    global = global,
    parameter = "d",
    control = control
  )
  expect_equal(inputs$block_index_matrix, matrix(seq_len(4L), ncol = 2L))
  expect_identical(dim(inputs$permutation_indices), c(5L, 2L))
  expect_identical(dim(inputs$basis_indices), c(5L, 2L))
  expect_identical(
    inputs$permutation_indices,
    matrix(
      c(
        1L, 2L, 3L, 4L, 5L,
        3L, 4L, 1L, 2L, 5L
      ),
      nrow = 5L
    )
  )
  expect_identical(global$global_summary$n_perms, 2L)
})

test_that("global setup uses full precomputed indices as the observed sample", {
  data <- data.frame(
    y = seq_len(7L),
    d = c(0, 1, 0, 1, 0, 1, 0),
    x = seq_len(7L)
  )
  block_index_matrix <- exactt:::.generate_block_index_matrix(
    n_rand = 5L,
    n_blocks = 5L
  )
  permutation_indices <- exactt:::.generate_permutation_indices(
    block_index_matrix,
    n_perms = 2L,
    algorithm = "heap",
    n_remainder_indices = 6L:7L
  )
  basis_indices <- exactt:::.generate_basis_indices(
    block_index_matrix,
    n_remainder_indices = 6L:7L
  )
  control <- exactt_control(
    permutation_indices = permutation_indices,
    basis_indices = basis_indices
  )

  global <- exactt:::.global_setup(
    formula = y ~ d + x,
    data = data,
    parameter = "d",
    n_blocks = NULL,
    n_perms = control$n_perms,
    control = control
  )

  expect_identical(global$n_original, 7L)
  expect_identical(global$n_rand, 5L)
  expect_identical(global$n_obs, 7L)
  expect_identical(global$n_remainder_indices, 6L:7L)
  expect_identical(global$global_summary$n_rand, 5L)
  expect_identical(global$global_summary$n_remainder_indices, 6L:7L)

  inputs <- exactt:::.prepare_single_parameter_inputs(
    global = global,
    parameter = "d",
    control = control
  )
  expect_identical(dim(inputs$permutation_indices), c(7L, 2L))
  expect_identical(inputs$permutation_indices[6L:7L, ], cbind(6L:7L, 6L:7L))
  expect_identical(inputs$block_index_matrix, matrix(seq_len(5L), ncol = 1L))
})

test_that("global setup appends fixed remainder rows to precomputed prefix indices", {
  data <- data.frame(
    y = seq_len(7L),
    d = c(0, 1, 0, 1, 0, 1, 0),
    x = seq_len(7L)
  )
  block_index_matrix <- exactt:::.generate_block_index_matrix(
    n_rand = 5L,
    n_blocks = 5L
  )
  permutation_indices <- exactt:::.generate_permutation_indices(
    block_index_matrix,
    n_perms = 2L,
    algorithm = "heap"
  )
  basis_indices <- exactt:::.generate_basis_indices(block_index_matrix)
  control <- exactt_control(
    permutation_indices = permutation_indices,
    basis_indices = basis_indices
  )

  global <- exactt:::.global_setup(
    formula = y ~ d + x,
    data = data,
    parameter = "d",
    n_blocks = NULL,
    n_perms = control$n_perms,
    control = control
  )

  expect_identical(global$n_original, 7L)
  expect_identical(global$n_rand, 5L)
  expect_identical(global$n_obs, 7L)
  expect_identical(global$n_remainder_indices, 6L:7L)

  inputs <- exactt:::.prepare_single_parameter_inputs(
    global = global,
    parameter = "d",
    control = control
  )
  expect_identical(dim(inputs$permutation_indices), c(7L, 2L))
  expect_identical(dim(inputs$basis_indices), c(7L, 17L))
  expect_identical(inputs$permutation_indices[6L:7L, ], cbind(6L:7L, 6L:7L))
  expect_identical(inputs$basis_indices[6L:7L, ], matrix(6L:7L, nrow = 2L, ncol = 17L))
})

test_that("global setup rejects precomputed indices longer than the data", {
  data <- data.frame(
    y = seq_len(6L),
    d = rep(c(0, 1), 3L)
  )
  indices <- matrix(seq_len(7L), ncol = 1L)
  control <- exactt_control(
    permutation_indices = indices,
    basis_indices = indices
  )

  expect_error(
    exactt:::.global_setup(
      formula = y ~ d,
      data = data,
      parameter = "d",
      n_blocks = NULL,
      n_perms = control$n_perms,
      control = control
    ),
    "`permutation_indices` must not have more rows"
  )
})

test_that("global setup caps requested permutations at factorial n_blocks", {
  data <- data.frame(
    y = seq_len(6L),
    d = rep(c(0, 1), 3L),
    x = seq_len(6L)
  )
  control <- exactt_control(n_perms = 10L)

  global <- exactt:::.global_setup(
    formula = y ~ d + x,
    data = data,
    parameter = "d",
    n_blocks = 3L,
    n_perms = control$n_perms,
    control = control
  )

  expect_identical(global$n_perms, 6L)
  expect_identical(global$global_summary$n_perms, 6L)

  inputs <- exactt:::.prepare_single_parameter_inputs(
    global = global,
    parameter = "d",
    control = control
  )
  expect_identical(ncol(inputs$permutation_indices), 6L)
})

test_that("global setup constructs instrument matrix for IV formulas", {
  data <- data.frame(
    y = c(1, 3, 2, 5, 4, 7, 6, 9, 8, 11, 10, 13),
    d = rep(c(0, 1), 6L),
    x = seq(-1, 1, length.out = 12L),
    z = c(0.1, 1.7, 0.3, 1.2, 0.8, 2.2, 1.1, 2.8, 1.5, 3.1, 1.9, 3.8)
  )
  control <- exactt_control(
    n_perms = 1L,
    permutation_indices = matrix(seq_len(12L), ncol = 1L),
    basis_indices = matrix(seq_len(12L), ncol = 1L)
  )

  global <- exactt:::.global_setup(
    formula = y ~ d + x | z + x,
    data = data,
    parameter = "d",
    n_blocks = 6L,
    n_perms = control$n_perms,
    control = control
  )

  expect_true(global$is_iv)
  expect_identical(colnames(global$X), c("(Intercept)", "d", "x"))
  expect_identical(colnames(global$Z), c("(Intercept)", "z", "x"))
  expect_identical(colnames(global$Z_excluded), "z")
  expect_identical(global$global_summary$n_instruments, 3L)
  expect_true(global$global_summary$is_iv)
  expect_identical(global$endogenous, "d")
})

test_that("IV ordering removes only observation-by-observation copies of regressors", {
  X <- cbind(d = c(0, 1, 0, 1, 0, 1), x = 1:6, w = c(1, 0, 2, 0, 3, 0))
  Z <- cbind(d = rev(X[, "d"]), alias = X[, "x"], w = X[, "w"], z = c(1, 3, 1, 3, 1, 0))
  Z[1, "w"] <- 1 + .Machine$double.eps

  # d has the same marginal distribution and w differs by just one ULP.
  # Only the renamed x is redundant. Keep the other instruments in Z order.
  expect_identical(exactt:::.iv_sort_design(X, Z),
                   cbind(X, Z[, c("d", "w", "z")]))
})

test_that("IV columns with equal sums and matching probes still require exact equality", {
  # For 61 rows the probes are 1, 5, ..., 61. Swap values between probes
  # so all three columns have the same sum and agree at every probe.
  a <- rep(0:1, c(30L, 31L))
  b <- other <- a
  b[c(2L, 34L)] <- c(1, 0)
  other[c(3L, 35L)] <- c(1, 0)
  X <- cbind(a, b)
  Z <- cbind(other, renamed = b, reversed = rev(a))

  expect_identical(exactt:::.iv_shared_columns(X, Z), c(FALSE, TRUE, FALSE))
  expect_identical(exactt:::.iv_sort_design(X, Z), cbind(X, Z[, c(1L, 3L)]))
  expect_identical(exactt:::.iv_sort_design(X, Z[, 2L, drop = FALSE]), X)
  expect_identical(exactt:::.iv_sort_design(X, Z[, 0L, drop = FALSE]), X)
  expect_identical(exactt:::.iv_sort_design(X[, 0L, drop = FALSE], Z), Z)
})

test_that("both IV ordering paths remove shared columns before binding", {
  # Record the actual inputs to cbind without relying on allocator sizes.
  bound <- list()
  build <- exactt:::.iv_sort_design
  environment(build) <- new.env(parent = environment(build))
  environment(build)$cbind <- function(X, Z) {
    bound[[length(bound) + 1L]] <<- colnames(Z)
    base::cbind(X, Z)
  }
  local_mocked_bindings(.iv_sort_design = build, .package = "exactt")

  model <- exactt:::.construct_global_model_matrices(
    mpg ~ wt + hp + am | drat + hp + qsec + am, mtcars
  )
  set.seed(433)
  before <- .Random.seed
  plain <- exactt:::.make_global_ordering(model, NULL, TRUE)
  stratified <- exactt:::.make_global_ordering(model, data.frame(am = 0:1, n_blocks = 3L), TRUE)
  expect_identical(bound, list(c("drat", "qsec"), c("drat", "qsec")))
  expect_identical(plain$parameter_seed_ranks, stratified$parameter_seed_ranks)
  expect_identical(.Random.seed, before)
})

test_that("transformed exogenous regressors can determine canonical row order", {
  model <- exactt:::.construct_global_model_matrices(mpg ~ wt + hp | drat + I(-hp), mtcars)
  expect_identical(colnames(model$Z_excluded), "drat")
  design <- exactt:::.iv_sort_design(model$X, model$Z)
  expect_identical(colnames(design), c("(Intercept)", "wt", "hp", "drat", "I(-hp)"))

  # The smallest value of -hp precedes every other column minimum.
  ordering <- exactt:::.make_global_ordering(model, NULL, TRUE)
  expect_identical(ordering$canonical_ordering$row_order,
                   with(mtcars, order(-hp, wt, drat)))
})

test_that("global setup rejects underidentified IV formulas", {
  data <- data.frame(
    y = c(1, 3, 2, 5, 4, 7, 6, 9),
    d = rep(c(0, 1), 4L),
    x = seq_len(8L),
    z = c(1, 3, 2, 5, 4, 7, 6, 9)
  )
  control <- exactt_control(
    n_perms = 1L,
    permutation_indices = matrix(seq_len(8L), ncol = 1L),
    basis_indices = matrix(seq_len(8L), ncol = 1L)
  )

  expect_error(
    exactt:::.global_setup(
      formula = y ~ d + x | z,
      data = data,
      parameter = "d",
      n_blocks = 4L,
      n_perms = control$n_perms,
      control = control
    ),
    "instrument matrix must have at least as many columns"
  )
})
