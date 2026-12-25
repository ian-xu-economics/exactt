# Independent small-group constructors used only as an enumeration oracle.
.fitness_reference_permutations <- function(x) {
  if (length(x) == 1L) return(matrix(x, ncol = 1L))
  do.call(cbind, lapply(seq_along(x), function(j) {
    rbind(x[j], .fitness_reference_permutations(x[-j]))
  }))
}

.fitness_reference_stratum <- function(rows, blocks, cyclic = FALSE) {
  width <- length(rows) %/% blocks
  moving <- width * blocks
  if (width == 0L) {
    indices <- matrix(rows, ncol = 1L)
    count <- 1L
  } else if (cyclic) {
    count <- blocks
    indices <- vapply(0:(count - 1L), function(k) {
      rows[(seq_len(moving) - k * width - 1L) %% moving + 1L]
    }, integer(moving))
    if (moving < length(rows)) indices <- rbind(indices,
      matrix(rows[(moving + 1L):length(rows)], ncol = ncol(indices), nrow = length(rows) - moving))
  } else {
    labels <- .fitness_reference_permutations(seq_len(blocks))
    block_rows <- matrix(rows[seq_len(moving)], ncol = blocks)
    indices <- vapply(seq_len(ncol(labels)), function(j) {
      as.integer(block_rows[, labels[, j]])
    }, integer(moving))
    if (moving < length(rows)) indices <- rbind(indices,
      matrix(rows[(moving + 1L):length(rows)], ncol = ncol(indices), nrow = length(rows) - moving))
    count <- ncol(indices)
  }
  list(indices = indices, metadata = list(row_index = rows, n_blocks = blocks,
    block_size = width, n_rand = if (count == 1L) 0L else moving))
}

.fitness_reference_group <- function(strata, synchronized = FALSE, cyclic = FALSE) {
  counts <- vapply(strata, function(s) ncol(s$indices), integer(1L))
  tuples <- if (synchronized) {
    lapply(counts, function(n) if (n == 1L) rep(1L, max(counts)) else seq_len(n))
  } else {
    expand.grid(lapply(counts, seq_len))
  }
  indices <- do.call(rbind, lapply(seq_along(strata), function(j) {
    strata[[j]]$indices[, tuples[[j]], drop = FALSE]
  }))
  list(indices = indices, metadata = lapply(strata, `[[`, "metadata"),
       type = if (cyclic) "cyclic" else "non_overlapping",
       coupling = if (synchronized) "synchronized" else "unsynchronized")
}

.fitness_reference_cases <- function() {
  local <- .fitness_reference_stratum
  group <- .fitness_reference_group
  list(
    symmetric = group(list(local(1:10, 3L))),
    synchronized = group(list(local(1:7, 3L), local(8:18, 3L)), TRUE),
    unsynchronized = group(list(local(1:5, 2L), local(6:12, 3L))),
    cyclic = group(list(local(1:9, 4L, TRUE)), cyclic = TRUE),
    cyclic_synchronized = group(list(local(1:7, 3L, TRUE), local(8:17, 3L, TRUE)), TRUE, TRUE),
    cyclic_unsynchronized = group(list(local(1:7, 3L, TRUE), local(8:17, 3L, TRUE)), FALSE, TRUE),
    remainder_only = group(list(local(1:7, 3L), local(8:9, 3L)), TRUE),
    identity = group(list(local(1:5, 1L))))
}

test_that("generated row-orbit averages equal the complete group average", {
  for (case in .fitness_reference_cases()) {
    n <- nrow(case$indices)
    averaging <- exactt:::.make_full_group_average(case$type, case$metadata, n, case$coupling)
    x <- cbind(seq_len(n)^2, seq_len(n) %% 4L)
    expected <- Reduce(`+`, lapply(seq_len(ncol(case$indices)), function(g) {
      x[case$indices[, g], , drop = FALSE]
    })) / ncol(case$indices)
    actual <- exactt:::.apply_full_group_average(x, averaging)
    expect_equal(unname(actual), unname(expected), tolerance = 1e-14)
    expect_equal(exactt:::.apply_full_group_average(actual, averaging), actual)
    expect_equal(actual[averaging$fixed_rows, , drop = FALSE],
                 x[averaging$fixed_rows, , drop = FALSE])
  }
})

test_that("finite orbit means do not overflow merely because their sums do", {
  case <- .fitness_reference_group(list(.fitness_reference_stratum(1:11, 5L)))
  averaging <- exactt:::.make_full_group_average(case$type, case$metadata, 11L)
  x <- matrix(4e307, 11L, 1L)
  x[11L] <- 2^-1074
  average <- exactt:::.apply_full_group_average(x, averaging)
  expect_identical(average, x)
})

test_that("repeating the same X1 block gives zero OLS and IV ordering scores", {
  x <- matrix(c(rep(c(0.1, 1.7), 5L), 4))
  z <- cbind(1:11, (1:11)^2)
  nuisance <- matrix(1, 11L, 1L, dimnames = list(NULL, "(Intercept)"))
  for (cyclic in c(FALSE, TRUE)) {
    stratum <- .fitness_reference_stratum(1:11, 5L, cyclic)
    case <- .fitness_reference_group(list(stratum), cyclic = cyclic)
    averaging <- exactt:::.make_full_group_average(case$type, case$metadata, 11L)
    expect_equal(exactt:::.compute_full_group_slope_fitness(x, nuisance, x,
      case$indices, integer(0L), averaging), 0)
    expect_equal(exactt:::.compute_full_group_quadratic_fitness(x, nuisance, z,
      case$indices, integer(0L), averaging), 0)
  }
})

test_that("ordering retains nearly dependent nuisance directions when projecting", {
  # Swapping blocks changes only the sign of the small nuisance direction.
  block_mean <- rep(c(1, 0, 0), 2L)
  direction <- c(0, 1, 0, 0, -1, 0)
  residual <- c(0, 0, 1, 0, 0, -1)
  nuisance <- matrix(block_mean + 2^-26 * direction)
  stratum <- .fitness_reference_stratum(1:6, 2L)
  basis <- stratum$indices
  averaging <- exactt:::.make_full_group_average("non_overlapping", list(stratum$metadata), 6L)
  z <- cbind(primary = direction + residual, instrument = block_mean + 2 * residual)
  adjusted <- exactt:::.compute_ordering_adjusted_z(z, nuisance, basis, integer())
  expect_equal(adjusted, cbind(primary = residual, instrument = 2 * residual),
               tolerance = 1e-7)
  x <- z[, "primary", drop = FALSE]
  expect_equal(exactt:::.compute_full_group_slope_fitness(x, nuisance, x, basis,
    integer(), averaging), sum(residual^2), tolerance = 1e-7)
  # The original second fit drops the direction that distinguishes the two columns.
  expanded <- matrix(nuisance[, 1L][basis], nrow = 6L)
  expect_identical(stats::lm.fit(expanded, x)$rank, 1L)
  expect_identical(exactt:::.compute_ordering_adjusted_z(z, nuisance * 0, basis, integer()), z)
})

test_that("full-group slope fitness projects only candidate randomized support", {
  for (case in .fitness_reference_cases()) {
    n <- nrow(case$indices)
    averaging <- exactt:::.make_full_group_average(case$type, case$metadata, n, case$coupling)
    moving <- which(rowSums(case$indices != seq_len(n)) > 0)
    x <- matrix(((seq_len(n) * 7L) %% 19L) - 4L)
    designs <- list(matrix(numeric(0), n, 0L), matrix(1, n, 1L),
                    cbind(1, seq_len(n) %% 3L))
    colnames(designs[[2L]]) <- "(Intercept)"
    for (q in list(seq_len(n), rev(seq_len(n)), c(seq_len(n)[-1L], 1L))) {
      for (nuisance in designs) {
        xq <- x[q, , drop = FALSE]
        zq <- nuisance[q, , drop = FALSE]
        orbit <- if (ncol(zq)) do.call(cbind, lapply(seq_len(ncol(zq)), function(j) {
          matrix(zq[, j][case$indices], nrow = n)[moving, , drop = FALSE]
        })) else zq[moving, , drop = FALSE]
        v <- if (!length(moving)) matrix(numeric(0), 0L, 1L) else if (ncol(orbit))
          stats::lm.fit(orbit, xq[moving, , drop = FALSE])$residuals else xq[moving, , drop = FALSE]
        # Explicit all-group average includes the identity's zero gap.
        expected <- mean(vapply(seq_len(ncol(case$indices)), function(g) {
          sum(v * (xq - xq[case$indices[, g], , drop = FALSE])[moving, , drop = FALSE])
        }, numeric(1L)))
        actual <- exactt:::.compute_full_group_slope_fitness(xq, zq, xq,
          case$indices, integer(0L), averaging)
        expect_equal(actual, expected, tolerance = 1e-9)
      }
    }
  }
})

test_that("all-group means include identity and are not basis averages", {
  case <- .fitness_reference_group(list(.fitness_reference_stratum(1:4, 4L)))
  averaging <- exactt:::.make_full_group_average(case$type, case$metadata, 4L)
  x <- matrix(c(0, 1, 3, 7))
  empty <- matrix(numeric(0), 4L, 0L)
  actual <- exactt:::.compute_full_group_slope_fitness(x, empty, x,
    case$indices, integer(0L), averaging)
  expect_equal(actual, 28.75)
  expect_equal(exactt:::.ordering_fitness(1:4, x, empty,
    block_index_matrix = matrix(1:4, nrow = 1L),
    permutation_basis_indices = case$indices, permutation_indices = case$indices,
    full_group_average = averaging), actual)
  scores <- colSums(as.numeric(x) * matrix(x[case$indices], nrow = 4L))
  expect_equal(actual, scores[1L] - mean(scores))
  expect_false(isTRUE(all.equal(actual, scores[1L] - mean(scores[-1L]))))
  basis <- exactt:::.generate_block_permutation_basis_indices(4L)
  basis_scores <- colSums(as.numeric(x) * matrix(x[basis], nrow = 4L))
  expect_false(isTRUE(all.equal(actual, basis_scores[1L] - mean(basis_scores))))
  expect_false(isTRUE(all.equal(actual, basis_scores[1L] - mean(basis_scores[-1L]))))
  expect_equal(exactt:::.compute_full_group_slope_fitness(2 * x, empty, 2 * x,
    case$indices, integer(0L), averaging), 4 * actual)
})

test_that("single-instrument IV quadratic fitness is sign-invariant and has raw units", {
  case <- .fitness_reference_group(list(.fitness_reference_stratum(1:8, 4L)))
  averaging <- exactt:::.make_full_group_average(case$type, case$metadata, 8L)
  x <- matrix(c(1, 3, 2, -1, 5, 7, 4, 0))
  z <- matrix(c(0, 1, 2, 1, -2, 3, 5, 4))
  empty <- matrix(numeric(0), 8L, 0L)
  score <- function(x, z) exactt:::.compute_full_group_quadratic_fitness(
    x, empty, z, case$indices, integer(0L), averaging)
  expected <- score(x, z)
  expect_equal(score(x, -z), expected)
  expect_equal(score(-x, z), expected)
  expect_equal(score(2 * x, z), 4 * expected)
  expect_equal(score(x, 2 * z), 4 * expected)
})

test_that("IV quadratic full-group means match exhaustive single and multiple instruments", {
  for (case in .fitness_reference_cases()) {
    n <- nrow(case$indices)
    averaging <- exactt:::.make_full_group_average(case$type, case$metadata, n, case$coupling)
    moving <- which(rowSums(case$indices != seq_len(n)) > 0)
    x <- matrix(((seq_len(n) * 7) %% 17) - 4)
    instruments <- cbind(((seq_len(n) * 3) %% 11) - 2, seq_len(n) %% 3,
                         ((seq_len(n) * 5) %% 13) - 6)
    nuisance <- matrix(1, n, 1L, dimnames = list(NULL, "(Intercept)"))
    for (q in list(seq_len(n), rev(seq_len(n)))) for (columns in c(1L, 3L)) {
      xq <- x[q, , drop = FALSE]
      zq <- instruments[q, seq_len(columns), drop = FALSE]
      adjusted <- if (length(moving)) sweep(zq[moving, , drop = FALSE],
        2L, colMeans(zq[moving, , drop = FALSE])) else matrix(numeric(0), 0L, columns)
      scores <- vapply(seq_len(ncol(case$indices)), function(g) {
        sum(crossprod(adjusted, xq[case$indices[moving, g], , drop = FALSE])^2)
      }, numeric(1L))
      expected <- scores[1L] - mean(scores)
      actual <- exactt:::.compute_full_group_quadratic_fitness(xq, nuisance, zq,
        case$indices, integer(0L), averaging)
      expect_equal(actual, expected, tolerance = 1e-9)
    }
  }
})

test_that("fixed positions are excluded from projection as well as scores", {
  case <- .fitness_reference_group(list(.fitness_reference_stratum(1:7, 2L)))
  averaging <- exactt:::.make_full_group_average(case$type, case$metadata, 7L)
  x <- matrix(c(1, 4, -2, 3, 6, 0, 11))
  # Holding this nuisance column fixed deliberately breaks orbit invariance,
  # so full-sample versus moving-only projection can change the contrast.
  nuisance <- matrix(c(0, 1, 2, 0, -1, 3, 4))
  z <- matrix(c(2, 5, 0, 1, -2, 4, 17))
  for (objective in list(exactt:::.compute_full_group_slope_fitness,
                        exactt:::.compute_full_group_quadratic_fitness)) {
    expected <- objective(x, nuisance, z, case$indices, 1L, averaging)
    altered_x <- x; altered_x[7L] <- 1e100
    altered_z <- z; altered_z[7L] <- -1e90
    altered_nuisance <- nuisance; altered_nuisance[7L] <- 1e80
    expect_identical(objective(altered_x, altered_nuisance, altered_z,
      case$indices, 1L, averaging), expected)
  }
})

test_that("public GA selects scalar OLS and quadratic IV objectives explicitly", {
  rows <- 1:15
  data <- data.frame(y = rows^2 %% 23, x = (rows * 7) %% 11,
    w = rep(c(-1, 0, 1), 5L), z = (rows * 3) %% 13, z2 = (rows * 5) %% 17)
  formulas <- list(y ~ x + w, y ~ x + w | z + w, y ~ x + w | z + z2 + w)
  full <- .fitness_reference_group(list(.fitness_reference_stratum(rows, 3L)))$indices
  for (j in seq_along(formulas)) {
    control <- exactt_control(n_perms = 1L, canonical_ordering = FALSE,
      optimization_params = list(seed = 731L, popSize = 10L, maxiter = 1L, monitor = FALSE))
    global <- exactt:::.global_setup(formulas[[j]], data, "x", 3L, n_perms = 1L, control = control)
    inputs <- exactt:::.prepare_single_parameter_inputs(global, "x", control)
    ordered <- suppressMessages(exactt:::.run_single_parameter_ordering(inputs, "advanced", control))
    population <- ordered$ordering$result@population
    expected <- apply(population, 1L, function(q) {
      x <- inputs$X1[q, , drop = FALSE]
      z <- if (j == 1L) x else inputs$z[q, , drop = FALSE]
      nuisance <- inputs$X2[q, , drop = FALSE]
      orbit <- do.call(cbind, lapply(seq_len(ncol(nuisance)), function(k) {
        matrix(nuisance[, k][full], nrow = 15L)
      }))
      adjusted <- stats::lm.fit(orbit, z)$residuals
      scores <- vapply(seq_len(ncol(full)), function(g) {
        score <- crossprod(adjusted, x[full[, g], , drop = FALSE])
        if (j == 1L) as.numeric(score) else sum(score^2)
      }, numeric(1L))
      scores[1L] - mean(scores)
    })
    expect_equal(ordered$ordering$result@fitness, expected, tolerance = 1e-8)
    expect_identical(ncol(inputs$permutation_indices), 1L)
    other_data <- data
    other_data$y <- rev(data$y)
    control$n_perms <- 6L
    other_global <- exactt:::.global_setup(formulas[[j]], other_data, "x", 3L,
      n_perms = 6L, control = control)
    other_inputs <- exactt:::.prepare_single_parameter_inputs(other_global, "x", control)
    other_order <- suppressMessages(exactt:::.run_single_parameter_ordering(
      other_inputs, "advanced", control))
    expect_identical(other_order$ordering$row_order, ordered$ordering$row_order)
    expect_identical(other_order$ordering$result@population, population)
    expect_equal(other_order$ordering$result@fitness, ordered$ordering$result@fitness)
  }
})

test_that("weighted fitness uses a full-sample projection for the fixed score", {
  for (case in .fitness_reference_cases()) {
    n <- nrow(case$indices)
    group <- exactt:::.make_full_group_average(case$type, case$metadata, n, case$coupling)
    moving <- which(rowSums(case$indices != seq_len(n)) > 0)
    fixed <- setdiff(seq_len(n), moving)
    x <- matrix((seq_len(n) * 7) %% 17 - 4)
    nuisance <- cbind(1, seq_len(n) %% 3)
    instruments <- cbind(seq_len(n) %% 5, (seq_len(n) * 3) %% 7)
    for (k in 0:2) {
      z <- if (k == 0L) x else instruments[, seq_len(k), drop = FALSE]
      score <- function(adjusted, values) {
        s <- crossprod(adjusted, values)
        if (k == 0L) as.numeric(s) else sum(s^2)
      }
      # Hold both nuisance columns fixed so that dropping the fixed rows
      # before fitting can materially change the projection.
      full <- as.matrix(stats::lm.fit(nuisance, z)$residuals)
      constant <- score(full[fixed, , drop = FALSE], x[fixed, , drop = FALSE])
      gap <- 0
      if (length(moving)) {
        adjusted <- stats::lm.fit(nuisance[moving, , drop = FALSE],
                                  z[moving, , drop = FALSE])$residuals
        scores <- apply(case$indices, 2L, function(p) {
          score(adjusted, x[p[moving], , drop = FALSE])
        })
        gap <- scores[1L] - mean(scores)
      }
      fitness <- function(w, instruments = z) exactt:::.ordering_fitness(
        seq_len(n), x, nuisance, instruments, nonpermuted_cols = 1:2,
        block_index_matrix = NULL, permutation_basis_indices = case$indices,
        permutation_indices = case$indices, full_group_average = group,
        full_group_objective = if (k == 0L) "slope" else "quadratic",
        ordering_constant_weight = w
      )
      for (w in c(0, 0.25, 1)) {
        expected <- if (length(fixed)) (1 - w) * gap + w * constant else gap
        expect_equal(fitness(w), expected, tolerance = 1e-9)
        if (k > 0L) expect_equal(fitness(w, -z), expected, tolerance = 1e-9)
      }
    }
  }
})

test_that("both GA modes score fixed positions after applying each candidate", {
  rows <- 1:10
  data <- data.frame(y = rows^2 %% 23, x = (rows * 7) %% 11, z = (rows * 3) %% 13)
  full <- .fitness_reference_stratum(rows, 3L)$indices
  for (mode in c("basic", "advanced")) {
    iv <- mode == "advanced"
    fit <- suppressMessages(exactt(
      if (iv) y ~ x | z else y ~ x, data, parameter = "x", n_blocks = 3L,
      studentize = FALSE, optimization = mode,
      control = exactt_control(
        canonical_ordering = FALSE, ordering_constant_weight = 0.25, n_perms = 2L,
        optimization_params = if (mode == "advanced") {
          list(seed = 731L, popSize = 10L, run = 2L, monitor = FALSE)
        }
      )
    ))
    ga <- fit$results$x$diagnostics$ordering$result
    expected <- apply(ga@population, 1L, function(q) {
      x <- data$x[q]
      z <- if (iv) data$z[q] else x
      adjusted <- z[1:9] - mean(z[1:9])
      scores <- apply(full, 2L, function(p) sum(adjusted * x[p[1:9]]))
      fixed <- (z[10L] - mean(z)) * x[10L]
      if (iv) {
        scores <- scores^2
        fixed <- fixed^2
      }
      0.75 * (scores[1L] - mean(scores)) + 0.25 * fixed
    })
    expect_equal(ga@fitness, expected, tolerance = 1e-9)
  }
})

test_that("weights have no effect without fixed positions, even at weight one", {
  case <- .fitness_reference_group(list(.fitness_reference_stratum(1:6, 3L)))
  group <- exactt:::.make_full_group_average(case$type, case$metadata, 6L)
  score <- function(w) exactt:::.ordering_fitness(
    1:6, matrix(1:6), matrix(numeric(), 6L, 0L),
    block_index_matrix = matrix(1:6, ncol = 3L), permutation_indices = case$indices,
    full_group_average = group, ordering_constant_weight = w
  )
  expect_gt(score(0), 0)
  expect_identical(score(0.25), score(0))
  expect_identical(score(1), score(0))
})

test_that("identity-only supplied actions have zero gap and none ignores weights", {
  data <- data.frame(y = c(0, 1, 2, 4, 3, 7), x = c(0, 1, 3, 0, 1, 3))
  indices <- matrix(1:6, ncol = 1L)
  fit <- exactt(y ~ x, data, parameter = "x", n_blocks = 3L,
    studentize = FALSE, optimization = "basic", control = exactt_control(
      permutation_indices = indices, basis_indices = indices))
  expect_identical(fit$results$x$diagnostics$ordering$result@fitnessValue, 0)
  expect_s3_class(exactt(y ~ x, data, parameter = "x", n_blocks = 3L,
    studentize = FALSE, optimization = "none", control = exactt_control(
      permutation_indices = indices, basis_indices = indices,
      ordering_constant_weight = 0.2)), "exactt")
})

test_that("full-group mean metadata rejects unsupported supplied actions", {
  expect_error(exactt:::.make_full_group_average("precomputed", list(), 4L),
               "generated permutation group")
  expect_error(exactt:::.make_full_group_average("non_overlapping", list(), 4L),
               "partition the active rows")
  case <- .fitness_reference_group(list(.fitness_reference_stratum(1:4, 2L)))
  averaging <- exactt:::.make_full_group_average(case$type, case$metadata, 4L)
  expect_equal(exactt:::.ordering_fitness(1:4, matrix(1:4), matrix(numeric(0), 4L, 0L),
    block_index_matrix = matrix(1:4, ncol = 2L), permutation_indices = case$indices), 4)
  expect_error(exactt:::.compute_full_group_slope_fitness(matrix(1:4),
    matrix(numeric(0), 4L, 0L), cbind(1:4, 4:1), case$indices, integer(0L), averaging),
    "scalar score inputs")
})
