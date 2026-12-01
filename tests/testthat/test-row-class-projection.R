test_that("row-class certificates prove saturation, not approximate row equality", {
  certificate <- exactt:::.comparison_row_class_certificate
  design <- matrix(c(65521, 0, 65521, 0, 0, 1, 0, 1), 4, 2)
  result <- certificate(design)
  expect_true(result$certified)
  expect_identical(result$n_classes, 2L)
  expect_equal(result$prime, 65537)
  expect_identical(result$classes, c(2L, 1L, 2L, 1L))

  deficient <- cbind(1, rep(1:3, each = 2), 2 * rep(1:3, each = 2))
  expect_identical(certificate(deficient)$reason, "modular_rank_inconclusive")
  nearby <- cbind(1, c(1, 1 + .Machine$double.eps, 2, 2))
  classes <- exactt:::.comparison_row_class_partition(nearby)$classes
  expect_false(classes[1L] == classes[2L])
  expect_false(certificate(nearby)$certified)
})

test_that("resource and generic-design gates do not perform exact rank arithmetic", {
  testthat::local_mocked_bindings(
    .comparison_double_residues = function(...) stop("Unexpected exact arithmetic"),
    .package = "exactt"
  )
  certificate <- exactt:::.comparison_row_class_certificate
  expect_false(certificate(matrix(seq_len(100), 10))$certified)
  expect_false(certificate(matrix(0, 1024, 257))$certified)
  expect_false(certificate(cbind(1, rep(seq_len(65), each = 2)))$certified)
})

row_class_nuisance_data <- function() {
  data.frame(
    x = c(0, 1, 3, 2, 4, 0, 1, 5, 2, 0, 3, 4),
    y = c(1, 4, 0, 7, 3, 2, 8, 1, 5, 9, 2, 6),
    z = rep(c(-2, -1), 6)
  )
}

test_that("certified class centering preserves nuisance ties and confidence sets", {
  backends <- c("R", "auto")
  if (exactt:::.native_kernels_available()) backends <- c(backends, "Rcpp")
  beta <- c(0, .1, .2, .25, .3)
  expected_v <- c(rep(c(-.5, .5), 3), 0, 0, rep(c(-.5, .5), 2))
  for (backend in backends) {
    for (tolerance in c(0, 100 * .Machine$double.eps)) {
      for (alternative in c("greater", "less", "two_sided")) {
        info <- paste(backend, tolerance, alternative)
        fit <- exactt(y ~ x + z, row_class_nuisance_data(), parameter = "x",
          n_blocks = 3, studentize = FALSE, optimization = "none",
          alternative = alternative, control = exactt_control(
            backend = backend,
            comparison_tolerance = tolerance, canonical_ordering = TRUE))
        result <- fit$results$x
        expect_identical(as.numeric(result$diagnostics$x1_annihilated),
                         expected_v, info = info)
        certificate <- result$diagnostics$row_class_projection
        expect_true(certificate$applied, info = info)
        expect_identical(certificate$n_classes, 6L, info = info)
        expect_identical(certificate$residual_arithmetic,
                         "floating_class_centering", info = info)
        expected_p <- rep(if (alternative == "less") 1 / 3 else 1, length(beta))
        expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve, beta),
                     expected_p, tolerance = 0, info = info)
        for (alpha in c(.25, .05)) {
          bounds <- exactt:::.extract_confidence_interval(result$pvalue_curve, alpha)
          expect_equal(nrow(bounds), 1L, info = info)
          expect_identical(bounds$lower_bound, -Inf, info = info)
          expect_identical(bounds$upper_bound, Inf, info = info)
        }
      }
    }
  }
})

test_that("row-class adjustment respects supplied annihilators", {
  data <- row_class_nuisance_data()
  supplied <- matrix(seq_len(nrow(data)), ncol = 1)
  fit <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 3,
    studentize = FALSE, optimization = "none", control = exactt_control(
      backend = "R", x1_annihilated = supplied))
  expect_identical(fit$results$x$diagnostics$x1_annihilated, supplied)
  expect_null(fit$results$x$diagnostics$row_class_projection)
})

test_that("row-class adjustment uses the undropped design and fails closed", {
  inputs <- list(
    n_obs = 6L, X1 = matrix(1:6, ncol = 1),
    X2 = cbind(1, rep(1:3, each = 2), 2 * rep(1:3, each = 2)), z = NULL,
    nonpermuted_cols = integer(0L), basis_indices = matrix(1:6, ncol = 1),
    permutation_group = "non_overlapping"
  )
  control <- list(x1_annihilated = NULL)
  deficient <- cbind(1, rep(1:3, each = 2), 2 * rep(1:3, each = 2))
  testthat::local_mocked_bindings(
    .generate_permuted_matrix = function(..., drop_dependent) {
      expect_false(drop_dependent)
      deficient
    },
    .package = "exactt"
  )
  original <- list(x1_annihilated = matrix(1:6, ncol = 1), nuisance_dimension = 2L)
  result <- exactt:::.resolve_row_class_annihilation(original, inputs, control)
  expect_identical(result$x1_annihilated, original$x1_annihilated)
  expect_identical(result$row_class_projection$reason, "modular_rank_inconclusive")

  deficient <- cbind(rep(c(1, 0, 0), each = 2),
                     rep(c(0, 1, 0), each = 2), rep(c(0, 0, 1), each = 2))
  expect_error(exactt:::.resolve_row_class_annihilation(original, inputs, control),
               "row-class subspace certificate")
  original$nuisance_dimension <- 3L
  expect_error(exactt:::.resolve_row_class_annihilation(original, inputs, control),
               "row-class subspace certificate")
})

test_that("compensated class centering retains low subtraction terms and finite ranges", {
  center <- exactt:::.comparison_center_row_class
  expect_identical(center(1e308), 0)
  expect_identical(center(c(1e308, 1e308)), c(0, 0))
  expect_identical(center(c(-1e308, 1e308)), c(-1e308, 1e308))
  expect_identical(center(c(0, 1, 1)), center(c(2, 3, 3)))

  # Exact rational centering rounds to these binary64 values. The middle
  # input's difference from the anchor is 2^53 + 1, whose low component is 1.
  x <- c(-2^53, 1, 2)
  expected <- c(-6004799503160662, 3002399751580330.5, 3002399751580331.5)
  expect_identical(center(x), expected)
  rounded_difference <- x - x[[1L]]
  expect_false(identical(rounded_difference - mean(rounded_difference), expected))
})

test_that("both-prime failures are inconclusive and near-rank conflicts abort", {
  certificate <- exactt:::.comparison_row_class_certificate
  design <- matrix(c(4294049777, 0, 4294049777, 0, 0, 1, 0, 1), 4, 2)
  expect_identical(certificate(design)$reason, "modular_rank_inconclusive")

  design <- cbind(1, c(1, 1, 1 + .Machine$double.eps, 1 + .Machine$double.eps))
  expect_true(certificate(design)$certified)
  inputs <- list(
    n_obs = 4L, X1 = matrix(1:4, ncol = 1), X2 = design, z = NULL,
    nonpermuted_cols = integer(0L), basis_indices = matrix(1:4, ncol = 1),
    permutation_group = "non_overlapping"
  )
  control <- list(x1_annihilated = NULL)
  selected <- exactt:::.drop_dependent_columns(design)
  original <- list(x1_annihilated = qr.resid(qr(selected), inputs$X1), nuisance_dimension = ncol(selected))
  expect_error(exactt:::.resolve_row_class_annihilation(original, inputs, control),
               "row-class subspace certificate")
})

test_that("precomputed permutation and basis contracts bypass row-class adjustment", {
  data <- row_class_nuisance_data()
  generated <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 3,
    studentize = FALSE, optimization = "none", control = exactt_control(
      backend = "R", return_permutation_matrices = TRUE))
  structure <- generated$results$x$diagnostics$permutation_structure
  fit <- exactt(y ~ x + z, data, parameter = "x", studentize = FALSE,
    optimization = "none", control = exactt_control(
      backend = "R",
      permutation_indices = structure$permutation_indices,
      basis_indices = structure$basis_indices))
  expect_null(fit$results$x$diagnostics$row_class_projection)
  expect_identical(fit$results$x$diagnostics$permutation_structure$permutation_group,
                   "precomputed")
})

test_that("translated and reordered thirds preserve numerator ties", {
  fixtures <- list(
    list(data = data.frame(x = c(0, 1, 1, 2, 3, 3),
      y = c(1, 4, 0, 7, 3, 2), z = rep(0:1, each = 3)),
      beta = -7 / 4, canonical = TRUE),
    list(data = data.frame(x = c(1, 2, 3, 3, 0, 5),
      y = c(1, 4, 0, 7, 3, 2), z = c(0, 1, 0, 1, 0, 1)),
      beta = -13 / 14, canonical = FALSE)
  )
  backends <- c("R", "auto")
  if (exactt:::.native_kernels_available()) backends <- c(backends, "Rcpp")
  for (fixture in fixtures) for (backend in backends) {
    for (tolerance in c(0, 100 * .Machine$double.eps)) {
      for (alternative in c("greater", "less", "two_sided")) {
        info <- paste(backend, tolerance, alternative, fixture$canonical)
        fit <- exactt(y ~ x + z, fixture$data, parameter = "x", n_blocks = 2,
          studentize = FALSE, optimization = "none", alternative = alternative,
          control = exactt_control(backend = backend,
            comparison_tolerance = tolerance, canonical_ordering = fixture$canonical))
        result <- fit$results$x
        expect_true(result$diagnostics$row_class_projection$applied, info = info)
        expect_equal(exactt:::.evaluate_pvalue_curve(result$pvalue_curve,
          c(fixture$beta, -10, 0, 10)), rep(1, 4), tolerance = 0, info = info)
        bounds <- exactt:::.extract_confidence_interval(result$pvalue_curve, .75)
        expect_equal(nrow(bounds), 1L, info = info)
        expect_identical(bounds$lower_bound, -Inf, info = info)
        expect_identical(bounds$upper_bound, Inf, info = info)
      }
    }
  }
})
