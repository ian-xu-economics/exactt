# These tests compare the retained R implementation, not an approximate oracle.
# Raw doubles additionally distinguish signed zero and IEEE NaN/NA encodings.
native_test_capture <- function(expression) {
  warnings <- character()
  result <- tryCatch(withCallingHandlers(force(expression), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) list(error = conditionMessage(e), class = class(e)))
  list(result = result, warnings = warnings)
}

native_test_identical <- function(actual, expected) {
  expect_identical(actual, expected)
  if (is.double(actual) && is.double(expected)) {
    expect_identical(writeBin(as.vector(actual), raw()),
                     writeBin(as.vector(expected), raw()))
  }
}

native_test_statistic <- function(b = c(1, -2, 0), m = c(0, 1, -1),
                                  denominator = rbind(c(1, 4, 9), c(0, 0, 0),
                                                      c(1, 2, 3)),
                                  tolerance = 0) {
  list(numerator = data.frame(b = b, m = m), denominator = denominator,
       root_tolerance = tolerance)
}

native_test_outcomes <- function(fit) {
  lapply(fit$results, function(result) list(
    p_value = result$p_value, statistic = result$statistic,
    curve = result$pvalue_curve, confidence_interval = result$confidence_interval,
    order = result$diagnostics$ordering$row_order,
    permutations = result$diagnostics$permutation_structure
  ))
}

# Independently compute each column using the explicitly inverse-permuted weights.
native_test_pivotal_batch_reference <- function(v, a, a_squared, permutations) {
  squares <- delta <- matrix(0, nrow(permutations), ncol(permutations))
  for (g in seq_len(ncol(permutations))) {
    weights <- v[order(permutations[, g])]
    squares[, g] <- (weights * a)^2
    delta[, g] <- (weights - v) * (weights + v) * a_squared
  }
  list(squares = squares, delta = delta)
}

native_test_recursive_identical <- function(actual, expected) {
  expect_identical(actual, expected)
  if (is.double(actual) && is.double(expected)) {
    expect_identical(writeBin(as.vector(actual), raw()),
                     writeBin(as.vector(expected), raw()))
  } else if (is.list(actual) && is.list(expected)) {
    for (i in seq_along(actual)) native_test_recursive_identical(actual[[i]], expected[[i]])
  }
}

test_that("backend control is explicit and validated", {
  expect_identical(exactt_control()$backend, "auto")
  for (mode in c("auto", "R", "Rcpp")) {
    expect_identical(exactt_control(backend = mode)$backend, mode)
  }
  expect_error(exactt_control(backend = "cpp"), "arg")
  expect_error(exactt_control(backend = NA_character_), "arg")
  expect_error(exactt_control(backend = c("R", "Rcpp")), "length 1")
})

test_that("plain double checked products are bit-identical", {
  skip_if_not(exactt:::.native_kernels_available())
  values <- c(-0, 0, -1, 1, 1 + 2^-52, -1 + 2^-53,
              2^-500, 2^500, .Machine$double.xmin, .Machine$double.xmax)
  for (pair in list(list(values, rep(1, length(values))),
                   list(values, -1), list(1, values),
                   list(rep(c(1 / 3, -pi), 64L), rep(c(7, 1 / 13), 64L)),
                   list(c(2^-1022, 2^-1022), c(1, 2)),
                   list(c(0, -0, 0, -0), c(1e-300, 1e-300, -1e-300, -1e-300)))) {
    reference <- exactt:::.direct_checked_product_r(pair[[1L]], pair[[2L]])
    for (mode in c("R", "Rcpp", "auto")) {
      actual <- native_test_with_backend(mode,
        exactt:::.direct_checked_product(pair[[1L]], pair[[2L]]))
      native_test_identical(actual, reference)
    }
  }
})

test_that("private native kernels reject incompatible dimensions", {
  skip_if_not(exactt:::.native_kernels_available())
  expect_error(exactt:::.checked_product_cpp(c(1, 2), c(1, 2, 3)),
               "Invalid kernel dimensions")
  expect_error(exactt:::.rational_eval_cpp(c(1, 2), 1, matrix(1, 1L, 2L), 0, 0),
               "Invalid kernel dimensions")
  expect_error(exactt:::.rational_eval_cpp(c(1, 2), c(1, 2), matrix(1, 1L), 0, 0),
               "Invalid kernel dimensions")
  expect_error(exactt:::.direct_numerator_batch_cpp(c(1, 2), 1, c(1, 2),
               matrix(1:2), FALSE))
  expect_error(exactt:::.direct_numerator_batch_cpp(c(1, 2), c(1, 2), c(1, 2),
               matrix(c(1L, 3L)), TRUE))
})

test_that("native direct numerators preserve symmetry exclusions and recover exact ties", {
  skip_if_not(exactt:::.native_kernels_available())
  x <- c(1, 1, 0, -2, -1, 1)
  y <- c(0.5, 2^56, 1.5, 0, 2^56, 1)
  swap_equal <- c(2L, 1L, 3:6)
  cycle <- c(2L, 3L, 4L, 1L, 5L, 6L)
  indices <- cbind(seq_along(x), swap_equal, cycle)
  observed_columns <- integer()
  recovered <- FALSE
  kernel <- exactt:::.direct_numerator_batch_cpp
  recover_dot <- exactt:::.direct_recovery_dot
  local_mocked_bindings(
    .direct_numerator_batch_cpp = function(x, y, v, permutations, invariant) {
      observed_columns <<- c(observed_columns, as.integer(permutations))
      kernel(x, y, v, permutations, invariant)
    },
    .direct_recovery_dot = function(left, right) {
      # Contrast recovery passes both the high and low term for each row.
      if (nrow(left) == 2L * length(x)) recovered <<- TRUE
      recover_dot(left, right)
    }, .package = "exactt"
  )
  build <- function() exactt:::.direct_comparison_numerators(
    x, y, x, indices, list(numerator_invariant = TRUE), FALSE, NULL)
  reference <- native_test_with_backend("R", build())
  expect_identical(native_test_with_backend("auto", build()), reference)
  expect_identical(observed_columns, integer())
  recovered <- FALSE
  actual <- native_test_with_backend("Rcpp", build())
  expect_identical(observed_columns, cycle)
  expect_true(recovered)
  expect_identical(actual, reference)
  expect_identical(actual$same, c(TRUE, TRUE, FALSE))
  expect_identical(unname(actual$gaps[c("delta_b", "sum_b"), 3L]), c(0, 3))
})

test_that("native direct numerators respect the selected R matrix-product arithmetic", {
  skip_if_not(exactt:::.native_kernels_available())
  old_options <- options("matprod")
  on.exit(options(old_options), add = TRUE)
  set.seed(8214)
  n <- 93L
  x <- rnorm(n)
  y <- rnorm(n)
  weights <- rnorm(n)
  indices <- cbind(seq_len(n), replicate(14L, sample.int(n)))
  for (matrix_product in c("default", "internal", "blas")) {
    options(matprod = matrix_product)
    for (invariant in c(FALSE, TRUE)) {
      v <- if (invariant) x else weights
      build <- function() exactt:::.direct_comparison_numerators(
        x, y, v, indices, list(numerator_invariant = invariant), FALSE, NULL)
      reference <- native_test_with_backend("R", build())
      actual <- native_test_with_backend("Rcpp", build())
      expect_identical(actual, reference)
    }
  }
})

test_that("native direct fits preserve nuisance and opposite symmetry certificates", {
  skip_if_not(exactt:::.native_kernels_available())
  repeated <- data.frame(x = rep(c(10, 10, 12, 14, 14), each = 6L),
                         z = rep(1:6, 5L), y = sin(1:30))
  fit <- function(data, blocks, backend) exactt(
    y ~ x + z, data, parameter = "x", n_blocks = blocks, optimization = "none",
    studentize = FALSE, alternative = "two_sided", control = exactt_control(
      backend = backend, canonical_ordering = FALSE))
  for (blocks in c(3L, 5L)) {
    data <- if (blocks == 3L) direct_nuisance_symmetry_data() else repeated
    reference <- fit(data, blocks, "R")
    actual <- fit(data, blocks, "Rcpp")
    expect_identical(native_test_outcomes(actual), native_test_outcomes(reference))
    comparison <- actual$results$x$statistic$comparison
    if (blocks == 3L) {
      expect_equal(sum(comparison$diagnostics$nuisance_symmetry), 1L)
    } else {
      expect_equal(sum(comparison$same_numerator), 4L)
      expect_equal(sum(comparison$opposite_numerator), 4L)
    }
  }
})

test_that("product fallback preserves types attributes recycling and warnings", {
  skip_if_not(exactt:::.native_kernels_available())
  cases <- list(
    list(1:3, 1:3), list(rep(50000L, 2L), rep(50000L, 2L)),
    list(1:3, c(2, 3, 4)), list(c(TRUE, FALSE), 2),
    list(c(1 + 2i, -2 + 3i), c(2 - 1i, 0 + 1i)),
    list(setNames(c(1, 2), c("a", "b")), 2),
    list(matrix(1:6, 2L, dimnames = list(c("a", "b"), letters[1:3])), 2),
    list(array(as.double(1:8), c(2L, 2L, 2L)), 2),
    list(structure(c(1, 2), units = "custom"), c(3, 4)),
    list(as.difftime(c(1, 2), units = "secs"), 2),
    list(numeric(), 1), list(1, numeric()), list(integer(), integer()),
    list(c(1, 2), c(3, 4, 5, 6)), list(c(1, 2), c(3, 4, 5)),
    list(c("1", "2"), 2), list(list(1, 2), 2)
  )
  for (pair in cases) {
    reference <- native_test_capture(
      exactt:::.direct_checked_product_r(pair[[1L]], pair[[2L]]))
    actual <- native_test_capture(native_test_with_backend("Rcpp",
      exactt:::.direct_checked_product(pair[[1L]], pair[[2L]])))
    expect_identical(actual, reference)
  }
})

test_that("native product failures preserve R messages classes and precedence", {
  skip_if_not(exactt:::.native_kernels_available())
  cases <- list(list(Inf, 1), list(-Inf, 0), list(NaN, 1), list(NA_real_, 1),
                list(.Machine$double.xmax, 2), list(2^-1022, .5),
                list(2^-1022, 2^-1022), list(-2^-1022, .5),
                list(c(2^-1022, Inf), c(.5, 1)),
                list(c(0, 2^-1074), c(2^-1074, 1)))
  for (pair in cases) {
    reference <- native_test_capture(
      exactt:::.direct_checked_product_r(pair[[1L]], pair[[2L]]))
    actual <- native_test_capture(native_test_with_backend("Rcpp",
      exactt:::.direct_checked_product(pair[[1L]], pair[[2L]])))
    expect_identical(actual, reference)
  }
})

test_that("native Horner matrices are bit-identical across degrees and shapes", {
  skip_if_not(exactt:::.native_kernels_available())
  set.seed(122)
  for (n in c(0L, 1L, 3L, 17L)) for (degree in 0:5) {
    denominator <- matrix(runif((degree + 1L) * n, -4, 4), degree + 1L, n)
    statistic <- native_test_statistic(runif(n, -10, 10), runif(n, -10, 10),
                                      denominator)
    for (beta in list(numeric(), 0, c(-3, -1, -0, 0, 1e-15, 1, 3),
                     seq(-2, 2, length.out = 33L))) {
      reference <- exactt:::.eval_rational_statistic_at_r(statistic, beta)
      for (mode in c("R", "Rcpp", "auto")) {
        actual <- native_test_with_backend(mode,
          exactt:::.eval_rational_statistic_at(statistic, beta))
        native_test_identical(actual, reference)
      }
    }
  }
  statistic <- native_test_statistic(1, 2, matrix(numeric(), 0L, 1L))
  native_test_identical(native_test_with_backend("Rcpp",
    exactt:::.eval_rational_statistic_at(statistic, c(0, 1))),
    exactt:::.eval_rational_statistic_at_r(statistic, c(0, 1)))
})

test_that("Horner preserves cutoff poles overflow and unfused arithmetic", {
  skip_if_not(exactt:::.native_kernels_available())
  cases <- list(
    native_test_statistic(c(-0, 0, 1), c(-0, 0, 0), matrix(c(1, 1, 1), 1L)),
    native_test_statistic(c(1, 1, 1), c(1, 1, 1), matrix(c(-1, 0, 1), 1L)),
    native_test_statistic(c(1, 1, 1), c(1, 1, 1),
      matrix(c(1 - 2^-53, 1, 1 + 2^-52), 1L), tolerance = 1),
    native_test_statistic(1, 1, matrix(c(1, 1, 1), 3L)),
    native_test_statistic(1e308, 1e308, matrix(c(1e308, 1e308, 1e308), 3L)),
    native_test_statistic(-1, 1 + 2^-27, matrix(1, 1L)),
    native_test_statistic(1, 0, matrix(c(-1, 1 + 2^-27), 2L))
  )
  for (statistic in cases) {
    for (beta in list(c(-2, -1, -0, 0, 1 - 2^-27, 1, 2),
                     c(-1e308, 1e308), c(2^-1022, 2^-1074))) {
      reference <- exactt:::.eval_rational_statistic_at_r(statistic, beta)
      actual <- native_test_with_backend("Rcpp",
        exactt:::.eval_rational_statistic_at(statistic, beta))
      native_test_identical(actual, reference)
    }
  }
  # An FMA would retain -2^-54, whereas separate R operations return zero.
  statistic <- native_test_statistic(-1, 1 + 2^-27, matrix(1, 1L))
  expect_identical(native_test_with_backend("Rcpp",
    exactt:::.eval_rational_statistic_at(statistic, 1 - 2^-27)), matrix(0, 1L))
})

test_that("rational fallback preserves nonfinite attributed and malformed inputs", {
  skip_if_not(exactt:::.native_kernels_available())
  statistic <- native_test_statistic()
  for (beta in list(c(NA_real_, 0), c(NaN, 0), c(Inf, -Inf, 0), 1:3,
                   c(1 + 1i, 0 + 0i), setNames(c(0, 1), c("a", "b")),
                   matrix(c(0, 1), 1L), structure(c(0, 1), note = "beta"))) {
    expect_identical(native_test_capture(native_test_with_backend("Rcpp",
      exactt:::.eval_rational_statistic_at(statistic, beta))),
      native_test_capture(exactt:::.eval_rational_statistic_at_r(statistic, beta)))
  }
  variants <- list()
  for (tolerance in list(NULL, numeric(), NA_real_, NaN, Inf, c(0, 1))) {
    variant <- statistic; variant$root_tolerance <- tolerance
    variants[[length(variants) + 1L]] <- variant
  }
  for (value in c(NA_real_, NaN, Inf, -Inf)) {
    variant <- statistic; variant$denominator[1L, 1L] <- value
    variants[[length(variants) + 1L]] <- variant
    variant <- statistic; variant$numerator$b[1L] <- value
    variants[[length(variants) + 1L]] <- variant
  }
  variant <- statistic; variant$denominator <- matrix(1, 1L, 2L)
  variants[[length(variants) + 1L]] <- variant
  variant <- statistic; variant$numerator <- data.frame(b = 1:3, m = rep(50000L, 3L))
  variants[[length(variants) + 1L]] <- variant
  variant <- statistic; variant$numerator$b <- as.Date("2026-01-01") + 0:2
  variants[[length(variants) + 1L]] <- variant
  variant <- statistic; variant$numerator$m <- as.Date("2026-01-01") + 0:2
  variants[[length(variants) + 1L]] <- variant
  variant <- statistic; variant$numerator$b <- setNames(c(1, 2, 3), letters[1:3])
  variants[[length(variants) + 1L]] <- variant
  for (variant in variants) for (beta in list(c(0, 1), c(0L, 50000L))) {
    expect_identical(native_test_capture(native_test_with_backend("Rcpp",
      exactt:::.eval_rational_statistic_at(variant, beta))),
      native_test_capture(exactt:::.eval_rational_statistic_at_r(variant, beta)))
  }
})

test_that("deterministic native kernels neither create nor advance RNG state", {
  skip_if_not(exactt:::.native_kernels_available())
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv()) else NULL
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)
  for (seeded in c(FALSE, TRUE)) {
    if (seeded) set.seed(123) else if (exists(".Random.seed", envir = globalenv(),
                                           inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
    before <- if (seeded) get(".Random.seed", envir = globalenv()) else NULL
    kind <- RNGkind()
    native_test_with_backend("Rcpp", {
      exactt:::.direct_checked_product(c(1, 2), 3)
      exactt:::.eval_rational_statistic_at(native_test_statistic(), c(-1, 0, 1))
      exactt:::.pivotal_batch_cpp(c(1, 2, 3), c(2, 3, 4), c(4, 9, 16),
                                 cbind(1:3, c(2L, 3L, 1L)))
    })
    expect_identical(RNGkind(), kind)
    expect_identical(exists(".Random.seed", envir = globalenv(), inherits = FALSE), seeded)
    if (seeded) expect_identical(get(".Random.seed", envir = globalenv()), before)
  }
})

test_that("pivotal batch products match independent R arithmetic", {
  skip_if_not(exactt:::.native_kernels_available())
  set.seed(661802)
  for (n in c(0L, 1L, 3L, 17L)) for (n_perms in c(0L, 1L, 4L)) {
    permutations <- matrix(integer(), n, n_perms)
    if (n > 0L && n_perms > 0L) {
      for (g in seq_len(n_perms)) permutations[, g] <- sample.int(n)
    }
    v <- runif(n, -4, 4)
    a <- runif(n, -3, 3)
    actual <- exactt:::.pivotal_batch_cpp(v, a, a * a, permutations)
    reference <- native_test_pivotal_batch_reference(v, a, a * a, permutations)
    native_test_recursive_identical(actual, reference)
  }
  cases <- list(
    list(v = c(-0, 0, 1), a = c(0, -0, 1)),
    list(v = c(1e-200, 2e-200, 3e-200), a = c(1, 1, 1)),
    list(v = c(1e200, 2e200, 3e200), a = c(1, 1, 1)),
    list(v = c(.25, .5, .75), a = rep(2^-511, 3L)),
    list(v = c(1, 2, 3), a = rep(2^511, 3L)),
    list(v = c(1e-300, 1, 2), a = c(1, 1e-100, 1)),
    list(v = c(1, 1e-10, 2), a = c(2^-500, 1, 1)),
    list(v = c(1, 1e100, 2), a = c(1e100, 1, 1))
  )
  permutations <- cbind(1:3, c(2L, 3L, 1L), c(2L, 1L, 3L))
  for (case in cases) {
    actual <- exactt:::.pivotal_batch_cpp(case$v, case$a, case$a * case$a, permutations)
    reference <- native_test_pivotal_batch_reference(case$v, case$a,
                                                   case$a * case$a, permutations)
    native_test_recursive_identical(actual, reference)
  }
})

test_that("pivotal kernel validates dimensions permutations and bounded allocation", {
  skip_if_not(exactt:::.native_kernels_available())
  for (permutation in list(c(NA_integer_, 2L, 3L), c(0L, 2L, 3L),
                           c(4L, 2L, 3L), c(1L, 1L, 3L))) {
    expect_error(exactt:::.pivotal_batch_cpp(c(1, 2, 3), c(1, 1, 1), c(1, 1, 1),
                                            matrix(permutation, 3L)),
                 "Invalid batch permutation")
  }
  expect_error(exactt:::.pivotal_batch_cpp(c(1, 2), c(1, 1, 1), c(1, 1, 1),
                                          matrix(1:3, 3L)), "Invalid batch dimensions")
  expect_error(exactt:::.pivotal_batch_cpp(rep(1, 1025L), rep(1, 1025L), rep(1, 1025L),
                                          matrix(1L, 1025L, 256L), 262144L),
               "scratch-memory limit")
  expect_error(exactt:::.pivotal_batch_cpp(numeric(), numeric(), numeric(),
                                          matrix(integer(), 0L, 262145L), 262144L),
               "scratch-memory limit")
  # Zero actions return correctly shaped empty arrays without an inverse/seen
  # allocation proportional to this deliberately above-cap observation count.
  values <- rep(1, 262145L)
  empty <- matrix(numeric(), length(values), 0L)
  actual <- exactt:::.pivotal_batch_cpp(values, values, values,
                                        matrix(integer(), length(values), 0L), 262144L)
  native_test_recursive_identical(actual, list(squares = empty, delta = empty))
})

test_that("pivotal native batching applies work thresholds and chunks large fits", {
  skip_if_not(exactt:::.native_kernels_available())
  native <- exactt:::.pivotal_batch_cpp
  cells <- integer()
  local_mocked_bindings(.pivotal_batch_cpp = function(v, a, a2, permutations, max_batch_cells) {
    cells <<- c(cells, length(permutations))
    native(v, a, a2, permutations, max_batch_cells)
  }, .package = "exactt")
  check_chunks <- function(n, actions, mode, expected_cells,
                           limit = exactt_control()$max_batch_cells) {
    rows <- seq_len(n)
    v <- sin(rows)
    residuals <- cos(rows)
    permutations <- vapply(seq_len(actions) - 1L, function(shift) {
      (rows - 1L + shift) %% n + 1L
    }, integer(n))
    cells <<- integer()
    actual <- native_test_with_backend(mode, exactt:::.direct_pivotal_columns(
      v, residuals, permutations, max_batch_cells = limit))
    expect_identical(cells, expected_cells)
    products <- native_test_pivotal_batch_reference(v, residuals, residuals^2, permutations)
    variance <- colSums(products$squares)
    native_test_recursive_identical(actual,
      list(variance = variance, gap = colSums(products$delta), sigma = sqrt(variance)))
  }
  check_chunks(63L, 8L, "auto", integer())
  check_chunks(128L, 7L, "auto", integer())
  check_chunks(64L, 8L, "auto", 64L * 8L)
  check_chunks(1024L, 256L, "Rcpp", 262144L)
  check_chunks(1024L, 257L, "auto", c(262144L, 1024L), limit = 262144L)
  check_chunks(1024L, 257L, "auto", 1024L * 257L)
  # A single long column takes the R path and never exceeds a native batch.
  check_chunks(262145L, 1L, "Rcpp", integer(), limit = 262144L)
})

test_that("exactt passes the requested variance batch limit to both native kernels", {
  skip_if_not(exactt:::.native_kernels_available())
  pivotal <- exactt:::.pivotal_batch_cpp
  keep <- exactt:::.keep_x1_batch_cpp
  sizes <- integer()
  local_mocked_bindings(
    .pivotal_batch_cpp = function(v, a, a2, permutations, max_batch_cells) {
      sizes <<- c(sizes, length(permutations))
      pivotal(v, a, a2, permutations, max_batch_cells)
    },
    .keep_x1_batch_cpp = function(weights, indices, a, c, a2, ac, c2, max_batch_cells) {
      sizes <<- c(sizes, length(indices))
      keep(weights, indices, a, c, a2, ac, c2, max_batch_cells)
    }, .package = "exactt")
  data <- direct_comparison_data()
  n <- nrow(data)
  fit <- function(rule, limit) {
    sizes <<- integer()
    result <- exactt(y ~ x + z, data, parameter = "x", n_blocks = 3L,
      studentize = TRUE, alternative = "two_sided", optimization = "none",
      control = exactt_control(denominator = rule,
        backend = "Rcpp", canonical_ordering = FALSE, max_batch_cells = limit))$results$x
    result[c("statistic", "pvalue_curve", "p_value", "confidence_interval")]
  }
  for (rule in c("pivotal", "keep_x1")) {
    reference <- fit(rule, exactt_control()$max_batch_cells)
    expect_length(sizes, 1L)
    expect_identical(fit(rule, 2L * n), reference)
    expect_gt(length(sizes), 1L)
    expect_true(all(sizes <= 2L * n))
    expect_identical(fit(rule, n - 1L), reference)
    expect_length(sizes, 0L)
  }
  x <- as.numeric(seq_len(n))
  expect_error(keep(x, matrix(seq_len(n)), x, x, x^2, x^2, x^2, n - 1L),
               "scratch-memory limit")
})

test_that("equal rounded pivotal variances can retain a nonzero comparison gap", {
  v <- c(1, 1 + 2^-26)
  a <- c(1, 1 - 2^-40)
  indices <- cbind(1:2, 2:1)
  modes <- if (exactt:::.native_kernels_available()) c("R", "Rcpp") else "R"
  for (mode in modes) {
    values <- native_test_with_backend(mode, exactt:::.direct_pivotal_columns(v, a, indices))
    expect_identical(values$variance[1L], values$variance[2L])
    expect_identical(values$sigma, sqrt(values$variance))
    expect_identical(values$gap[2L], 2^-64)
  }
})

test_that("public pivotal batching matches R and honors the selected backend", {
  skip_if_not(exactt:::.native_kernels_available())
  set.seed(997)
  data <- data.frame(y = rnorm(30L), x = rnorm(30L), z = rnorm(30L))
  fit <- function(backend, tolerance = NULL) exactt(y ~ x + z, data, parameter = "x", n_blocks = 5L,
    studentize = TRUE, optimization = "none", control = exactt_control(
      backend = backend, denominator = "pivotal",
      comparison_tolerance = tolerance, canonical_ordering = FALSE,
      permutation_algorithm = "heap"))
  for (tolerance in c(0, 100 * .Machine$double.eps)) {
    reference <- fit("R", tolerance)
    for (backend in c("R", "auto", "Rcpp")) {
      actual <- fit(backend, tolerance)
      native_test_recursive_identical(native_test_outcomes(actual), native_test_outcomes(reference))
      expect_true(identical(randomization_distribution(actual, c(-1, 0, 2)),
                            randomization_distribution(reference, c(-1, 0, 2)), num.eq = FALSE))
    }
  }
  local_mocked_bindings(.pivotal_batch_cpp = function(...) stop("batch invoked"),
                       .package = "exactt")
  expect_no_error(fit("R"))
  expect_error(fit("Rcpp"), "batch invoked")
  expect_error(fit("auto"), "batch invoked")
  symmetric <- data.frame(x = c(0, 0, 0, 1, 1, 1), z = rep(0:2, 2L),
                          y = c(0, 1, 3, 20, 7, 12))
  expect_error(exactt(y ~ x + z, symmetric, parameter = "x", n_blocks = 2L,
    studentize = TRUE, optimization = "none", control = exactt_control(
      backend = "Rcpp", denominator = "pivotal",
      canonical_ordering = FALSE)), "batch invoked")
})

test_that("PSOCK workers initialize the pivotal batch symbol and respect forced R", {
  skip_on_cran()
  skip_if_not(exactt:::.native_kernels_available())
  cluster <- parallel::makePSOCKcluster(2L)
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  fit <- function(backend) exactt(y ~ x + z, direct_comparison_data(),
    parameter = c("x", "z"), n_blocks = 3L, studentize = TRUE,
    optimization = "none", parallel = cluster, control = exactt_control(
      backend = backend, denominator = "pivotal",
      canonical_ordering = FALSE))
  reference <- fit("R")
  native_test_recursive_identical(native_test_outcomes(fit("Rcpp")),
                                  native_test_outcomes(reference))
  local_mocked_bindings(.pivotal_batch_cpp = function(...) stop("batch worker invoked"),
                       .package = "exactt")
  expect_no_error(fit("R"))
  expect_error(fit("Rcpp"), "batch worker invoked")
})

test_that("R override bypasses kernels and auto dispatches by work size", {
  skip_if_not(exactt:::.native_kernels_available())
  product_calls <- rational_calls <- 0L
  local_mocked_bindings(
    .checked_product_cpp = function(left, right) {
      product_calls <<- product_calls + 1L
      exactt:::.direct_checked_product_r(left, right)
    },
    .rational_eval_cpp = function(b, m, denominator, beta, tolerance) {
      rational_calls <<- rational_calls + 1L
      exactt:::.eval_rational_statistic_at_r(
        native_test_statistic(b, m, denominator, tolerance), beta)
    }, .package = "exactt"
  )
  for (mode in c("R", "auto", "Rcpp")) native_test_with_backend(mode, {
    exactt:::.direct_checked_product(1, 2)
    exactt:::.direct_checked_product(rep(1, 10000L), 2)
    statistic <- native_test_statistic(1, 1, matrix(1, 1L))
    exactt:::.eval_rational_statistic_at(statistic, rep(1, 7L))
    exactt:::.eval_rational_statistic_at(statistic, rep(1, 8L))
    expected <- switch(mode, R = 0L, auto = 1L, Rcpp = 3L)
    expect_identical(product_calls, expected)
    expect_identical(rational_calls, expected)
  })
})

test_that("backend state restores after nested work errors and unavailable DLLs", {
  state <- exactt:::.native_backend_state
  old_mode <- state$mode; old_available <- state$available
  on.exit({ state$mode <- old_mode; state$available <- old_available }, add = TRUE)
  state$mode <- "Rcpp"
  expect_error(exactt:::.single_parameter(NULL, "x", .05, "greater", FALSE,
                                         "none", exactt_control(backend = "R")))
  expect_identical(state$mode, "Rcpp")
  state$available <- FALSE
  expect_error(exactt:::.single_parameter(NULL, "x", .05, "greater", FALSE,
                                         "none", exactt_control(backend = "Rcpp")),
               "Rcpp backend is unavailable")
  expect_identical(state$mode, "Rcpp")
  for (mode in c("R", "auto")) native_test_with_backend(mode, {
    expect_identical(exactt:::.direct_checked_product(rep(1, 100L), 2), rep(2, 100L))
    expect_false(exactt:::.use_native_kernel(100L, 1L))
  })
})

test_that("forced backends give identical public OLS fits and distributions", {
  skip_if_not(exactt:::.native_kernels_available())
  previous_mode <- exactt:::.native_backend_state$mode
  for (mode in c("none", "pivotal", "keep_x1", "annihilate_x1")) {
    for (alternative in c("greater", "less", "two_sided")) {
      fits <- lapply(c("R", "Rcpp"), function(backend) exactt(
        y ~ x + z, direct_comparison_data(), parameter = "x", n_blocks = 3L,
        studentize = mode != "none", optimization = "none", alternative = alternative,
        control = exactt_control(backend = backend,
          denominator = if (mode == "none") "pivotal" else mode,
          canonical_ordering = FALSE)
      ))
      expect_identical(native_test_outcomes(fits[[1L]]), native_test_outcomes(fits[[2L]]))
      expect_identical(randomization_distribution(fits[[1L]], c(-3, 0, 1, 5)),
                       randomization_distribution(fits[[2L]], c(-3, 0, 1, 5)))
      expect_identical(exactt:::.native_backend_state$mode, previous_mode)
    }
  }
})

test_that("queries on older rational fits honor the saved backend and restore it on errors", {
  skip_if_not(exactt:::.native_kernels_available())
  fits <- lapply(c("R", "Rcpp"), function(backend) exactt(
    y ~ x + z, direct_comparison_data(), parameter = "x", n_blocks = 3L,
    studentize = TRUE, optimization = "none", alternative = "greater",
    control = exactt_control(backend = backend, denominator = "keep_x1",
                            canonical_ordering = FALSE)
  ))
  # Earlier rational fits stored the numerator and denominator only.
  fits <- lapply(fits, function(fit) {
    fit$results$x$statistic$denominator <- fit$results$x$statistic$comparison$denominator
    fit$results$x$statistic$comparison <- NULL
    fit
  })
  expect_identical(fits[[1L]]$backend, "R")
  expect_identical(fits[[2L]]$backend, "Rcpp")
  local_mocked_bindings(.rational_eval_cpp = function(...) stop("native query used"),
                       .package = "exactt")
  native_test_with_backend("Rcpp", {
    expect_no_error(randomization_distribution(fits[[1L]], c(-2, 0, 2)))
    expect_identical(exactt:::.native_backend_state$mode, "Rcpp")
    expect_error(randomization_distribution(fits[[2L]], c(-2, 0, 2)),
                 "native query used")
    expect_identical(exactt:::.native_backend_state$mode, "Rcpp")
  })
  old_fit <- fits[[1L]]
  old_fit$backend <- NULL
  expect_error(randomization_distribution(old_fit, c(-2, 0, 2)), "native query used")
})

test_that("worker environments keep independent backend state and R avoids DLL setup", {
  first <- exactt:::.make_exactt_parameter_worker_environment()
  second <- exactt:::.make_exactt_parameter_worker_environment()
  expect_false(identical(first$.native_backend_state, second$.native_backend_state))
  expect_false(identical(first$.native_backend_state, exactt:::.native_backend_state))
  first$.native_backend_state$mode <- "R"
  first$.native_backend_state$dll_path <- tempfile("no-exactt-dll-")
  first$.initialize_native_worker()
  expect_false(first$.native_backend_state$available)
  expect_true(first$.native_backend_state$initialized)
  expect_identical(second$.native_backend_state$mode, "auto")
  expect_false(exists("_exactt_checked_product_cpp", first, inherits = FALSE))
  expect_identical(first$.direct_checked_product(rep(1, 100L), 2), rep(2, 100L))
  expect_error(first$.single_parameter(NULL, "x", .05, "greater", FALSE,
                                     "none", exactt_control(backend = "R")))
  expect_identical(first$.native_backend_state$mode, "R")
})

test_that("PSOCK workers propagate forced backends and preserve caller state", {
  skip_on_cran()
  skip_if_not(exactt:::.native_kernels_available())
  previous_mode <- exactt:::.native_backend_state$mode
  cluster <- parallel::makePSOCKcluster(2L)
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterSetRNGStream(cluster, 921)
  worker_rng <- function() list(kind = RNGkind(), seed = .Random.seed)
  before <- parallel::clusterCall(cluster, worker_rng)
  fits <- lapply(c("R", "Rcpp"), function(backend) {
    set.seed(882)
    exactt(y ~ x + z, direct_comparison_data(), parameter = c("x", "z"),
      n_blocks = 3L, studentize = FALSE, optimization = "none", parallel = cluster,
      control = exactt_control(backend = backend,
        canonical_ordering = FALSE, return_permutation_matrices = TRUE))
  })
  expect_identical(native_test_outcomes(fits[[1L]]), native_test_outcomes(fits[[2L]]))
  expect_identical(parallel::clusterCall(cluster, worker_rng), before)
  expect_identical(exactt:::.native_backend_state$mode, previous_mode)
  # Make accidental native use fail visibly, rather than infer dispatch from
  # numerical agreement between implementations of the same calculation.
  local_mocked_bindings(.pivotal_batch_cpp = function(...) stop("native worker used"),
                       .package = "exactt")
  fit <- function(backend) exactt(
    y ~ x + z, direct_comparison_data(), parameter = c("x", "z"), n_blocks = 3L,
    studentize = TRUE, optimization = "none", parallel = cluster,
    control = exactt_control(backend = backend,
                            canonical_ordering = FALSE)
  )
  expect_no_error(fit("R"))
  expect_error(fit("Rcpp"), "native worker used")
  expect_identical(parallel::clusterCall(cluster, worker_rng), before)
  expect_identical(exactt:::.native_backend_state$mode, previous_mode)
})
