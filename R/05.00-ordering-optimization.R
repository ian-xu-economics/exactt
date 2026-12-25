# Generated actions use group moments. Explicit actions use their column mean.
.ordering_fitness <- function(permutation, x1, x2, z = NULL,
                               nonpermuted_cols = integer(0L), block_index_matrix,
                               permutation_basis_indices = NULL, permutation_indices,
                               full_group_average = NULL,
                               full_group_objective = "slope",
                               ordering_constant_weight = 0) {
  context <- .prepare_ordering_fitness_context(
    x1, x2, z, nonpermuted_cols, block_index_matrix,
    permutation_basis_indices, permutation_indices,
    ordering_constant_weight = ordering_constant_weight,
    full_group_average = full_group_average,
    full_group_objective = full_group_objective
  )
  .ordering_fitness_from_context(permutation, context, validate_permutation = TRUE)
}

# The fixed score is constant across group actions for a given candidate.
# Different candidates can put different observations in the fixed positions.
.ordering_fitness_from_context <- function(permutation, context,
                                            validate_permutation = FALSE) {
  if (isTRUE(validate_permutation)) {
    .check_ordering_permutation(permutation, context$n_original)
    if (length(permutation) < context$n_obs) {
      .abort("`permutation` must contain at least the active observation rows.", call. = FALSE)
    }
  }
  inputs <- .apply_ordering_fitness_permutation(context, permutation)
  weight <- context$ordering_constant_weight
  if (weight > 0) {
    fixed <- .compute_ordering_fixed_fitness(
      inputs, context$fixed_rows, context$full_group_objective
    )
    if (weight == 1) return(fixed)
  }
  moving <- if (is.null(context$full_group_average)) {
    .compute_supplied_ordering_fitness(inputs, context)
  } else {
    objective <- if (context$full_group_objective == "quadratic")
      .compute_full_group_quadratic_fitness else .compute_full_group_slope_fitness
    objective(
      x1 = inputs$x1_full, x2 = inputs$x2_full, z = inputs$z_full,
      permutation_basis_indices = inputs$permutation_basis_indices_full,
      nonpermuted_cols = inputs$nonpermuted_cols,
      group_average = context$full_group_average
    )
  }
  if (weight == 0) return(moving)
  (1 - weight) * moving + weight * fixed
}

#' Prepare data used by the ordering fitness function
#'
#' @param x1 Primary regressor matrix.
#' @param x2 Nuisance regressor matrix.
#' @param z Optional instrument matrix. If `NULL`, `x1` is used.
#' @param nonpermuted_cols Columns of `x2` held fixed across permutations.
#' @param block_index_matrix Block index matrix.
#' @param permutation_basis_indices Basis indices for the block-permuted design.
#' @param permutation_indices Permutation indices to score.
#' @param ordering_constant_weight Weight on the fixed-remainder component.
#' @param full_group_average Generated row-orbit and moment metadata.
#' @param full_group_objective `"slope"` for scalar OLS or `"quadratic"` for IV.
#'
#' @return A list of validated matrices, row metadata, and index matrices.
#'
#' @details
#' This context lets the GA fitness function avoid repeated validation and
#' repeated trimming to the effective sample.
#'
#' @noRd
.prepare_ordering_fitness_context <- function(
    x1,
    x2,
    z,
    nonpermuted_cols,
    block_index_matrix,
    permutation_basis_indices,
    permutation_indices,
    ordering_constant_weight = 0,
    full_group_average = NULL,
    full_group_objective = "slope"
) {
  .check_ordering_numeric_matrix(x1, "x1")
  .check_ordering_numeric_matrix(x2, "x2")
  .check_scalar_numeric(
    ordering_constant_weight,
    "ordering_constant_weight",
    lower = 0,
    upper = 1
  )

  if (is.null(full_group_average) && !is.matrix(permutation_indices)) {
    .abort("Ordering needs a generated group or a matrix of permutation indices.",
           call. = FALSE)
  }
  n_obs <- if (is.null(full_group_average)) {
    nrow(permutation_indices)
  } else {
    full_group_average$n_obs
  }
  n_original <- nrow(x1)

  if (n_original < n_obs) {
    .abort("`x1` must have at least `nrow(permutation_indices)` rows.",
         call. = FALSE)
  }

  if (nrow(x2) != n_original) {
    .abort("`x2` must have the same number of rows as `x1`.", call. = FALSE)
  }

  if (is.null(z)) {
    z <- x1
  } else {
    .check_ordering_numeric_matrix(z, "z")

    if (nrow(z) != n_original) {
      .abort("`z` must have the same number of rows as `x1`.", call. = FALSE)
    }
  }
  full_group_objective <- match.arg(full_group_objective, c("slope", "quadratic"))
  if (ncol(x1) != 1L || (full_group_objective == "slope" && ncol(z) != 1L)) {
    .abort("Ordering requires a scalar target and scalar OLS scores.", call. = FALSE)
  }
  active_row_index <- seq_len(n_obs)
  if (!is.null(block_index_matrix)) .check_block_index_matrix(block_index_matrix)
  if (is.null(permutation_basis_indices) && .needs_ordering_secondary_design(x2)) {
    .abort("`permutation_basis_indices` must be supplied for nuisance regressors.",
           call. = FALSE)
  }
  if (!is.null(permutation_basis_indices)) {
    .check_ordering_active_index_matrix(permutation_basis_indices, "basis_indices", n_obs)
    permutation_basis_indices <- permutation_basis_indices[active_row_index, , drop = FALSE]
  }

  fixed_rows <- full_group_average$fixed_rows
  supplied_indices <- NULL
  if (is.null(full_group_average)) {
    .check_ordering_active_index_matrix(permutation_indices, "permutation_indices", n_obs)
    fixed <- .fixed_index_rows(permutation_indices)
    fixed_rows <- which(fixed)
    supplied_indices <- if (any(fixed)) {
      permutation_indices[!fixed, , drop = FALSE]
    } else permutation_indices
  }

  list(
    x1 = x1,
    x2 = x2,
    z = z,
    n_original = n_original,
    n_obs = n_obs,
    active_row_index = active_row_index,
    # Without fixed positions even weight one uses the unscaled moving score.
    ordering_constant_weight = if (length(fixed_rows)) {
      ordering_constant_weight
    } else 0,
    full_group_average = full_group_average,
    full_group_objective = full_group_objective,
    nonpermuted_cols = .resolve_ordering_nonpermuted_cols(
      x2,
      nonpermuted_cols
    ),
    fixed_rows = fixed_rows,
    moving_rows = setdiff(active_row_index, fixed_rows),
    supplied_indices = supplied_indices,
    permutation_basis_indices_full = permutation_basis_indices
  )
}

# Each supplied column has weight 1/m, including repeats. Work in batches so
# a candidate does not require another full n-by-m double matrix.
.compute_supplied_ordering_fitness <- function(inputs, context) {
  indices <- context$supplied_indices
  if (!nrow(indices)) return(0)
  rows <- context$moving_rows
  adjusted <- .compute_ordering_adjusted_z(
    inputs$z_full, inputs$x2_full, inputs$permutation_basis_indices_full,
    inputs$nonpermuted_cols, rows
  )
  x <- inputs$x1_full
  target <- x[rows, , drop = FALSE]
  quadratic <- context$full_group_objective == "quadratic"
  if (quadratic) identity <- as.vector(crossprod(adjusted, target))
  m <- ncol(indices)
  batch <- max(1L, 131072L %/% nrow(indices))
  value <- 0
  for (start in seq.int(1L, m, by = batch)) {
    cols <- seq.int(start, min(m, start + batch - 1L))
    permuted <- matrix(x[as.vector(indices[, cols, drop = FALSE])], nrow(indices))
    if (quadratic) {
      scores <- crossprod(adjusted, permuted)
      value <- value + sum((identity - scores) * (identity + scores)) / m
    } else {
      value <- value + as.numeric(crossprod(adjusted, target - rowMeans(permuted))) *
        (length(cols) / m)
    }
  }
  if (!is.finite(value)) {
    .abort("The supplied permutation objective overflowed. Rescale the design.", call. = FALSE)
  }
  value
}

# Apply a candidate row order to the fitness context.
.apply_ordering_fitness_permutation <- function(context, permutation) {
  active_order <- as.integer(permutation)[context$active_row_index]

  list(
    x1_full = context$x1[active_order, , drop = FALSE],
    x2_full = context$x2[active_order, , drop = FALSE],
    z_full = context$z[active_order, , drop = FALSE],
    nonpermuted_cols = context$nonpermuted_cols,
    permutation_basis_indices_full = context$permutation_basis_indices_full
  )
}

# Close over the context for GA's permutation optimizer.
.make_ordering_fitness_function <- function(context,
                                            stratified_ordering_context = NULL) {
  fitness_env <- new.env(parent = environment(.ordering_fitness_from_context))
  fitness_env$context <- context
  fitness_env$stratified_ordering_context <- stratified_ordering_context

  out <- function(permutation) {
    if (!is.null(stratified_ordering_context)) {
      .check_stratified_ordering_candidate(
        candidate = permutation,
        context = stratified_ordering_context
      )
    }
    .ordering_fitness_from_context(
      permutation = permutation,
      context = context
    )
  }
  environment(out) <- fitness_env
  out
}

.make_stratified_ordering_context <- function(stratum_row_indices, n_original) {
  .check_scalar_integer(n_original, "n_original", lower = 1L)
  n_original <- as.integer(n_original)

  if (!is.list(stratum_row_indices) || length(stratum_row_indices) < 1L) {
    .abort("`stratum_row_indices` must be a non-empty list.", call. = FALSE)
  }

  stratum_positions <- lapply(stratum_row_indices, function(row_index) {
    if (!is.numeric(row_index) ||
        length(row_index) < 1L ||
        anyNA(row_index) ||
        any(!is.finite(row_index)) ||
        any(row_index != floor(row_index)) ||
        any(row_index < 1L) ||
        any(row_index > n_original) ||
        anyDuplicated(row_index) > 0L) {
      .abort(
        "`stratum_row_indices` must contain unique row indices within `n_original`.",
        call. = FALSE
      )
    }

    as.integer(row_index)
  })

  all_positions <- unlist(stratum_positions, use.names = FALSE)
  if (anyDuplicated(all_positions) > 0L ||
      !identical(sort(all_positions), seq_len(n_original))) {
    .abort(
      "`stratum_row_indices` must partition `seq_len(n_original)`.",
      call. = FALSE
    )
  }

  context <- list(
    n_original = n_original,
    stratum_positions = stratum_positions,
    stratum_row_ids = stratum_positions
  )
  class(context) <- "exactt_stratified_ordering_context"
  context
}

.check_stratified_ordering_candidate <- function(candidate, context) {
  .check_stratified_ordering_context(context)
  .check_ordering_permutation(candidate, context$n_original)
  candidate <- as.integer(candidate)

  for (stratum_index in seq_along(context$stratum_positions)) {
    stratum_positions <- context$stratum_positions[[stratum_index]]
    stratum_row_ids <- context$stratum_row_ids[[stratum_index]]
    if (!identical(sort(candidate[stratum_positions]), sort(stratum_row_ids))) {
      .abort(
        "Stratified ordering candidates must permute rows only within strata.",
        call. = FALSE
      )
    }
  }

  invisible(TRUE)
}

.check_stratified_ordering_context <- function(context) {
  if (!inherits(context, "exactt_stratified_ordering_context") ||
      !is.list(context) ||
      !all(c("n_original", "stratum_positions", "stratum_row_ids") %in% names(context))) {
    .abort(
      "`context` must be created with `.make_stratified_ordering_context()`.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.make_stratified_ga_population <- function(context) {
  .check_stratified_ordering_context(context)
  force(context)

  function(object, ...) {
    population <- matrix(
      NA_integer_,
      nrow = object@popSize,
      ncol = context$n_original
    )

    for (population_row in seq_len(object@popSize)) {
      candidate <- integer(context$n_original)
      for (stratum_index in seq_along(context$stratum_positions)) {
        stratum_positions <- context$stratum_positions[[stratum_index]]
        stratum_row_ids <- context$stratum_row_ids[[stratum_index]]
        candidate[stratum_positions] <- sample(
          stratum_row_ids,
          length(stratum_row_ids),
          replace = FALSE
        )
      }
      population[population_row, ] <- candidate
    }

    population
  }
}

.make_stratified_ga_mutation <- function(context) {
  .check_stratified_ordering_context(context)
  force(context)

  function(object, parent) {
    mutate <- as.integer(object@population[parent, ])
    mutable_strata <- which(lengths(context$stratum_positions) >= 2L)
    if (length(mutable_strata) == 0L) {
      return(mutate)
    }

    stratum_index <- sample(mutable_strata, 1L)
    swap_positions <- sample(
      context$stratum_positions[[stratum_index]],
      2L,
      replace = FALSE
    )
    mutate[swap_positions] <- mutate[rev(swap_positions)]
    mutate
  }
}

.make_stratified_ga_crossover <- function(context) {
  .check_stratified_ordering_context(context)
  force(context)

  function(object, parents) {
    parents <- object@population[parents, , drop = FALSE]
    children <- parents

    for (stratum_positions in context$stratum_positions) {
      child_pair <- .ordered_crossover_pair(
        parent_1 = parents[1L, stratum_positions],
        parent_2 = parents[2L, stratum_positions]
      )
      children[1L, stratum_positions] <- child_pair[[1L]]
      children[2L, stratum_positions] <- child_pair[[2L]]
    }

    list(children = children, fitness = rep(NA_real_, 2L))
  }
}

.ordered_crossover_pair <- function(parent_1, parent_2) {
  parent_1 <- as.integer(parent_1)
  parent_2 <- as.integer(parent_2)
  n <- length(parent_1)
  if (n <= 1L) {
    return(list(parent_1, parent_2))
  }

  crossover_points <- sort(sample(seq_len(n), 2L))
  segment <- seq.int(crossover_points[[1L]], crossover_points[[2L]])

  list(
    .ordered_crossover_child(parent_1, parent_2, segment),
    .ordered_crossover_child(parent_2, parent_1, segment)
  )
}

.ordered_crossover_child <- function(anchor_parent, fill_parent, segment) {
  n <- length(anchor_parent)
  child <- rep(NA_integer_, n)
  child[segment] <- anchor_parent[segment]
  fill_values <- fill_parent[!(fill_parent %in% child[segment])]
  fill_positions <- setdiff(seq_len(n), segment)

  if (length(fill_positions) > 0L) {
    child[fill_positions] <- fill_values
  }

  child
}

#' Prepare GA arguments for row-order optimization
#'
#' @importFrom doParallel registerDoParallel
#' @importFrom doRNG registerDoRNG
#'
#' @param optimization Ordering mode.
#' @param optimization_params Optional user-supplied GA settings.
#' @param x1 Primary regressor matrix.
#' @param x2 Nuisance regressor matrix.
#' @param z Optional instrument matrix.
#' @param nonpermuted_cols Columns of `x2` held fixed.
#' @param block_index_matrix Block index matrix.
#' @param permutation_indices Permutation indices to score.
#' @param basis_indices Basis indices for the block-permuted nuisance design.
#' @param ordering_constant_weight Weight on the fixed-remainder component.
#' @param n_original Original sample size.
#'
#' @return A list of arguments passed to `GA::ga()`.
#'
#' @details
#' The optimizer owns GA fields that define the search space and fitness
#' function. Only advanced mode accepts user settings for the GA controls.
#'
#' @noRd
.prepare_ordering_optimization_params <- function(
    optimization,
    optimization_params = NULL,
    x1,
    x2,
    z = NULL,
    nonpermuted_cols = integer(0L),
    block_index_matrix,
    permutation_indices,
    basis_indices = NULL,
    ordering_constant_weight = 0,
    n_original = NULL,
    stratified_ordering_context = NULL,
    full_group_average = NULL,
    full_group_objective = "slope"
) {
  optimization <- match.arg(optimization, c("basic", "none", "advanced"))

  if (optimization == "basic" || is.null(optimization_params)) {
    optimization_params <- list()
  }
  if (!is.list(optimization_params)) {
    .abort("`optimization_params` must be NULL or a list.", call. = FALSE)
  }

  if (optimization %in% c("basic", "advanced")) {
    if (is.null(n_original)) {
      n_original <- nrow(x1)
    }
    .check_scalar_integer(n_original, "n_original", lower = 1L)
    n_original <- as.integer(n_original)

    optimization_params <- .apply_ordering_optimization_defaults(
      optimization = optimization,
      optimization_params = optimization_params
    )

    fitness_context <- .prepare_ordering_fitness_context(
      x1 = x1,
      x2 = x2,
      z = z,
      nonpermuted_cols = nonpermuted_cols,
      block_index_matrix = block_index_matrix,
      permutation_basis_indices = basis_indices,
      permutation_indices = permutation_indices,
      ordering_constant_weight = ordering_constant_weight,
      full_group_average = full_group_average,
      full_group_objective = full_group_objective
    )

    optimization_params$type <- "permutation"
    optimization_params$fitness <- .make_ordering_fitness_function(
      context = fitness_context,
      stratified_ordering_context = stratified_ordering_context
    )
    optimization_params$lower <- rep(1L, n_original)
    optimization_params$upper <- rep(n_original, n_original)
    if (is.null(stratified_ordering_context)) {
      optimization_params$crossover <- "gaperm_oxCrossover_R"
    } else {
      .check_stratified_ordering_context(stratified_ordering_context)
      optimization_params$population <- .make_stratified_ga_population(
        stratified_ordering_context
      )
      optimization_params$mutation <- .make_stratified_ga_mutation(
        stratified_ordering_context
      )
      optimization_params$crossover <- .make_stratified_ga_crossover(
        stratified_ordering_context
      )
      optimization_params <- .validate_stratified_ordering_suggestions(
        optimization_params = optimization_params,
        context = stratified_ordering_context
      )
    }
  }

  optimization_params
}

.validate_stratified_ordering_suggestions <- function(optimization_params,
                                                      context) {
  if (!("suggestions" %in% names(optimization_params)) ||
      is.null(optimization_params$suggestions)) {
    return(optimization_params)
  }

  suggestions <- optimization_params$suggestions
  if (is.vector(suggestions) && !is.list(suggestions)) {
    suggestions <- matrix(suggestions, nrow = 1L)
  }
  if (!is.matrix(suggestions) || ncol(suggestions) != context$n_original) {
    .abort(
      "`suggestions` must be a matrix with one column per ordered row.",
      call. = FALSE
    )
  }

  apply(
    suggestions,
    1L,
    .check_stratified_ordering_candidate,
    context = context
  )
  optimization_params$suggestions <- suggestions
  optimization_params
}

# Apply package-owned defaults for GA optimization modes.
.apply_ordering_optimization_defaults <- function(optimization,
                                                 optimization_params) {
  optimization <- match.arg(optimization, c("basic", "advanced"))

  if (optimization == "basic") {
    return(list(maxiter = 10L, monitor = FALSE, seed = 31740L, parallel = FALSE))
  }

  optimization_params <- .sanitize_ordering_optimization_params(optimization_params)
  if (!("maxiter" %in% names(optimization_params))) {
    optimization_params$maxiter <- 100L
  }

  if (!("seed" %in% names(optimization_params))) {
    optimization_params$seed <- 31740L
  }

  optimization_params <- .normalize_ordering_optimization_parallel(
    optimization_params
  )
  .check_ordering_optimization_parallel_dependencies(optimization_params)

  optimization_params
}

.normalize_ordering_optimization_parallel <- function(optimization_params) {
  if (!("parallel" %in% names(optimization_params)) ||
      is.null(optimization_params$parallel)) {
    optimization_params$parallel <- FALSE
    return(optimization_params)
  }

  parallel <- optimization_params$parallel
  if (.is_serial_ordering_optimization_parallel(parallel)) {
    optimization_params$parallel <- FALSE
  }

  optimization_params
}

.is_serial_ordering_optimization_parallel <- function(parallel) {
  if (is.null(parallel) || identical(parallel, FALSE)) {
    return(TRUE)
  }

  is.numeric(parallel) &&
    length(parallel) == 1L &&
    !is.na(parallel) &&
    is.finite(parallel) &&
    parallel == 0
}

.check_ordering_optimization_parallel_dependencies <- function(optimization_params) {
  parallel <- optimization_params$parallel
  if (.is_serial_ordering_optimization_parallel(parallel)) {
    return(invisible(TRUE))
  }

  if (!requireNamespace("doParallel", quietly = TRUE)) {
    .abort(
      "Package `doParallel` is required for GA ordering optimization.",
      call. = FALSE
    )
  }
  if (!requireNamespace("doRNG", quietly = TRUE)) {
    .abort(
      "Package `doRNG` is required for reproducible GA ordering optimization.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

# Warn about user-supplied GA fields that are owned by ordering optimization.
.sanitize_ordering_optimization_params <- function(optimization_params) {
  if ("type" %in% names(optimization_params)) {
    .warn("Custom 'type' value is ignored in this function.")
    optimization_params$type <- NULL
  }

  if ("fitness" %in% names(optimization_params)) {
    .warn("Custom 'fitness' value is ignored in this function.")
    optimization_params$fitness <- NULL
  }

  if ("lower" %in% names(optimization_params) ||
      "upper" %in% names(optimization_params)) {
    .warn("Custom 'lower' and 'upper' values are ignored in this function.")
    optimization_params$lower <- NULL
    optimization_params$upper <- NULL
  }

  if ("crossover" %in% names(optimization_params) &&
      !identical(optimization_params$crossover, "gaperm_oxCrossover_R")) {
    .warn("'crossover' is restricted to 'gaperm_oxCrossover_R' due to Rcpp issues.")
  }

  optimization_params
}

# Residualize X1 (or the instruments) using the final QR of the nuisance design.
.compute_ordering_adjusted_z <- function(
    z,
    x2,
    permutation_basis_indices,
    nonpermuted_cols,
    rows = NULL
) {
  if (!is.null(rows)) z <- z[rows, , drop = FALSE]
  if (ncol(x2) == 0L) {
    return(z)
  }

  if (.is_intercept_only_matrix(x2)) {
    return(sweep(z, 2L, colMeans(z), check.margin = FALSE))
  }

  design <- .assemble_permuted_columns(x2, permutation_basis_indices, nonpermuted_cols, rows = rows)
  qr.resid(.design_qr(design), z)
}

.needs_ordering_secondary_design <- function(x2) {
  ncol(x2) > 0L && !.is_intercept_only_matrix(x2)
}

.resolve_ordering_nonpermuted_cols <- function(x2, nonpermuted_cols) {
  if (is.null(nonpermuted_cols) || length(nonpermuted_cols) == 0L) {
    return(integer(0L))
  }

  if (is.character(nonpermuted_cols)) {
    if (is.null(colnames(x2))) {
      .abort("`x2` must have column names when `nonpermuted_cols` is character.",
           call. = FALSE)
    }

    out <- match(nonpermuted_cols, colnames(x2))

    if (anyNA(out)) {
      .abort("`nonpermuted_cols` contains unknown column names.", call. = FALSE)
    }

    return(out)
  }

  if (!is.numeric(nonpermuted_cols) ||
      anyNA(nonpermuted_cols) ||
      any(!is.finite(nonpermuted_cols)) ||
      any(nonpermuted_cols != floor(nonpermuted_cols))) {
    .abort("`nonpermuted_cols` must contain integer column positions or names.",
         call. = FALSE)
  }

  out <- as.integer(nonpermuted_cols)

  if (any(out < 1L) || any(out > ncol(x2))) {
    .abort("`nonpermuted_cols` contains column positions outside `x2`.",
         call. = FALSE)
  }

  out
}

.check_ordering_numeric_matrix <- function(x, name) {
  if (!is.matrix(x) || !is.numeric(x)) {
    .abort("`", name, "` must be a numeric matrix.", call. = FALSE)
  }

  if (anyNA(x) || any(!is.finite(x))) {
    .abort("`", name, "` must contain only finite, non-missing values.",
         call. = FALSE)
  }

  invisible(TRUE)
}

.check_ordering_permutation <- function(permutation, n_rows) {
  if (!is.numeric(permutation) ||
      anyNA(permutation) ||
      any(!is.finite(permutation)) ||
      any(permutation != floor(permutation))) {
    .abort("`permutation` must contain integer row indices.", call. = FALSE)
  }

  if (any(permutation < 1L) || any(permutation > n_rows)) {
    .abort("`permutation` contains row indices outside `x1`.", call. = FALSE)
  }

  if (anyDuplicated(permutation) > 0L) {
    .abort("`permutation` must not contain duplicate row indices.",
         call. = FALSE)
  }

  invisible(TRUE)
}

.check_ordering_active_index_matrix <- function(index_matrix, name, n_obs) {
  if (!is.matrix(index_matrix) ||
      !is.numeric(index_matrix) ||
      nrow(index_matrix) < n_obs ||
      ncol(index_matrix) < 1L) {
    .abort(
      "`", name, "` must be a numeric matrix with at least the active observation rows.",
      call. = FALSE
    )
  }

  active_slice <- index_matrix[seq_len(n_obs), , drop = FALSE]
  if (anyNA(active_slice) ||
      any(!is.finite(active_slice)) ||
      any(active_slice != floor(active_slice)) ||
      any(active_slice < 1L) ||
      any(active_slice > n_obs)) {
    .abort(
      "`", name, "` must contain positive integer indices for the active rows.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}
