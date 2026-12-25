test_that("GA scores and projects using generated or supplied index pairs", {
  i <- 1:15
  data <- data.frame(y = i^2 %% 23, x = (i * 7) %% 11, w = (i * 3) %% 17,
                     z = (i * 5) %% 13, z2 = (i * 11) %% 19)
  reference <- exactt(y ~ x + w, data, "x", n_blocks = 3L,
    studentize = FALSE, optimization = "none",
    control = exactt_control(return_permutation_matrices = TRUE))
  plan <- reference$results$x$diagnostics$permutation_structure
  # Repeat one nonidentity action to distinguish column means from set means.
  subset <- plan$permutation_indices[, c(1, 4, 4)]
  custom <- cbind(i, rev(i))
  formulas <- list(y ~ x + w, y ~ x + w | z + w, y ~ x + w | z + z2 + w)
  for (j in seq_along(formulas)) for (supplied in c(FALSE, TRUE)) {
    p <- if (supplied) subset
    b <- if (supplied) custom
    control <- exactt_control(permutation_indices = p, basis_indices = b,
      n_perms = if (is.null(p)) 1L else ncol(p), canonical_ordering = FALSE,
      return_permutation_matrices = TRUE,
      optimization_params = list(seed = 43L, popSize = 10L, maxiter = 1L, monitor = FALSE))
    fit <- suppressMessages(exactt(formulas[[j]], data, "x", n_blocks = 3L,
      studentize = FALSE, optimization = "advanced", control = control))
    diagnostics <- fit$results$x$diagnostics
    ga <- diagnostics$ordering$result
    actions <- if (is.null(p)) plan$permutation_indices else p
    basis <- if (is.null(b)) plan$basis_indices else b
    expect_identical(diagnostics$permutation_structure$basis_indices, basis)
    expect_identical(diagnostics$permutation_structure$permutation_indices,
                     if (is.null(p)) actions[, 1L, drop = FALSE] else p)
    expected <- apply(ga@population, 1L, function(q) {
      x <- data$x[q]
      z <- switch(j, x, data$z[q], cbind(data$z[q], data$z2[q]))
      gx2 <- cbind(1, matrix(data$w[q][basis], nrow = length(i)))
      adjusted <- stats::lm.fit(gx2, z)$residuals
      scores <- crossprod(adjusted, matrix(x[actions], nrow = length(i)))
      scores <- if (j == 1L) as.vector(scores) else colSums(scores^2)
      scores[1L] - mean(scores)
    })
    expect_equal(ga@fitness, expected, tolerance = 1e-8)
    if (j == 1L) {
      q <- diagnostics$ordering$row_order
      gx2 <- cbind(1, matrix(data$w[q][basis], nrow = length(i)))
      expect_equal(as.vector(diagnostics$x1_annihilated),
                   as.vector(stats::lm.fit(gx2, data$x[q])$residuals), tolerance = 1e-8)
    }
  }
})

test_that("a supplied subset can reverse the ranking of two orderings", {
  actions <- cbind(1:6, c(3:4, 1:2, 5:6))
  score <- function(order, p) exactt:::.ordering_fitness(
    order, matrix(0:5), matrix(numeric(), 6L, 0L),
    block_index_matrix = NULL, permutation_indices = p)
  a <- c(1, 2, 5, 6, 3, 4)
  b <- c(1, 2, 4, 3, 6, 5)
  full <- exactt:::.generate_permutation_indices(matrix(1:6, ncol = 3L))
  expect_equal(c(score(a, actions), score(b, actions)), c(16, 5))
  expect_equal(c(score(a, full), score(b, full)), c(16, 52/3))
})

test_that("paired inputs reuse stratified and cyclic matrices", {
  data <- data.frame(y = (1:24)^2 %% 17, x = (1:24) %% 7, site = rep(1:2, 12))
  for (group in c("non_overlapping", "cyclic")) for (k in list(c(3, 3), c(3, 4))) {
    run <- function(p = NULL, b = NULL) {
      fit <- exactt(y ~ x + site, data, "x", optimization = "none",
        block_config = data.frame(site = 1:2, n_blocks = k), permutation_group = group,
        studentize = FALSE, control = exactt_control(permutation_indices = p, basis_indices = b,
          canonical_ordering = FALSE, return_permutation_matrices = TRUE))
      fit$results$x$diagnostics$permutation_structure
    }
    all <- run()
    sampled <- run(all$permutation_indices[, 1:2], all$basis_indices)
    expect_identical(sampled$basis_indices, all$basis_indices)
    expect_identical(sampled$permutation_indices, all$permutation_indices[, 1:2])
  }
})

test_that("fixed positions follow the scored actions even when the basis moves them", {
  p <- cbind(1:8, c(3:4, 1:2, 5:8))
  b <- cbind(1:8, 8:1)
  x <- c(0, 2, 4, 1, 3, 7, 6, 5)
  w <- c(1, 3, 2, 4, 9, 3, 5, 4)
  design <- cbind(1, w, rev(w))
  rows <- 1:4
  adjusted <- stats::lm.fit(design[rows, ], x[rows])$residuals
  moving <- sum(adjusted * (x[rows] - rowMeans(matrix(x[p], 8))[rows]))
  fixed <- sum(stats::lm.fit(design, x)$residuals[5:8] * x[5:8])
  score <- function(weight) exactt:::.ordering_fitness(1:8, matrix(x), cbind(1, w),
    block_index_matrix = NULL, nonpermuted_cols = 1L, permutation_indices = p,
    permutation_basis_indices = b, ordering_constant_weight = weight)
  expect_equal(score(0), moving)
  expect_equal(score(1), fixed)
  expect_equal(score(.25), .75 * moving + .25 * fixed)
})

test_that("paired prefix matrices avoid enumerating unused groups", {
  data <- data.frame(y = (1:27)^2 %% 17, x = (1:27) %% 7)
  p <- cbind(1:26, c(3:26, 1:2))
  b <- exactt:::.generate_basis_indices(matrix(1:26, ncol = 13L))
  fit <- exactt(y ~ x, data, "x", n_blocks = 13L, optimization = "none",
    studentize = FALSE, control = exactt_control(permutation_indices = p,
      basis_indices = b, n_perms = 2L, return_permutation_matrices = TRUE))
  st <- fit$results$x$diagnostics$permutation_structure
  expect_equal(st$basis_indices, rbind(b, 27L))
  expect_equal(st$permutation_indices, rbind(p, 27L))
  expect_true(fit$global$used_precomputed_permutation_indices)
  expect_true(fit$global$used_precomputed_basis_indices)
})
