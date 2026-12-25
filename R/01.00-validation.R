#' Validate arguments passed to `exactt()`
#'
#' @param formula User-supplied model formula, or `NULL` if missing.
#' @param data User-supplied data frame, or `NULL` if omitted.
#' @param parameter User-supplied parameter vector, or `NULL`.
#' @param alpha Significance level.
#' @param alternative Alternative hypothesis.
#' @param n_blocks Requested block count.
#' @param block_config Optional stratum-specific block configuration.
#' @param permutation_group Requested permutation action family.
#' @param stratum_coupling Requested cross-stratum coupling.
#' @param studentize Logical flag for studentization.
#' @param optimization Requested ordering method.
#' @param control Control object from `exactt_control()`.
#' @param formula_missing Whether the caller omitted the formula.
#'
#' @return A normalized list of inputs used by `exactt()`.
#'
#' @details
#' This is the user-facing validation boundary. Downstream functions assume
#' values returned here have the documented type and length.
#'
#' @noRd
.validate_exactt_inputs <- function(
    formula,
    data,
    parameter,
    alpha,
    alternative,
    n_blocks,
    block_config = NULL,
    permutation_group = c(
      "non_overlapping",
      "cyclic"
    ),
    stratum_coupling = NULL,
    studentize,
    optimization,
    control,
    formula_missing = FALSE
) {
  if (formula_missing) {
    .abort("`formula` must be supplied.", call. = FALSE)
  }
  if (!inherits(formula, "formula")) {
    .abort("`formula` must be a formula.", call. = FALSE)
  }

  if (!is.null(data) && !is.data.frame(data)) {
    .abort("`data` must be a data.frame.", call. = FALSE)
  }

  if (!is.null(parameter)) {
    if (!is.character(parameter) || length(parameter) < 1L || anyNA(parameter)) {
      .abort(
        "`parameter` must be NULL or a non-empty character vector.",
        call. = FALSE
      )
    }
    parameter <- unique(parameter)
  }

  .check_scalar_numeric(
    alpha,
    "alpha",
    lower = 0,
    upper = 1,
    lower_inclusive = FALSE,
    upper_inclusive = FALSE
  )

  if (!is.null(n_blocks)) {
    .check_scalar_integer(n_blocks, "n_blocks", lower = 1L)
    n_blocks <- as.integer(n_blocks)
  }
  .validate_exactt_block_config(block_config)
  if (!inherits(control, "exactt_control")) {
    .abort("`control` must be created with `exactt_control()`.", call. = FALSE)
  }
  control <- .resolve_randomized_test_options(control)
  .check_index_pair(control$permutation_indices, control$basis_indices)
  .validate_stratum_count_controls(block_config, control)
  permutation_group <- match.arg(
    permutation_group,
    c(
      "non_overlapping",
      "cyclic"
    )
  )
  if (!is.null(stratum_coupling)) {
    stratum_coupling <- match.arg(stratum_coupling, c("synchronized", "unsynchronized"))
  }

  if (!is.logical(studentize) || length(studentize) != 1L || is.na(studentize)) {
    .abort("`studentize` must be a single TRUE/FALSE value.", call. = FALSE)
  }
  if (studentize && !is.null(control$x1_annihilated)) {
    .abort("Set `studentize = FALSE` when supplying weights via `control$x1_annihilated`.",
           call. = FALSE)
  }

  optimization <- match.arg(optimization, c("basic", "none", "advanced"))
  if (!is.null(control$x1_annihilated) && optimization != "none") {
    .abort(
      "`optimization` must be \"none\" when `control$x1_annihilated` is supplied.",
      call. = FALSE
    )
  }

  # Warn once per fit, before distributing the control to coefficient workers.
  if (optimization == "basic" && length(control$optimization_params)) {
    .warn(paste(
      "`optimization_params` is ignored when `optimization = \"basic\"`.",
      "Use `optimization = \"advanced\"` to customize the genetic algorithm."
    ))
    control$optimization_params <- NULL
  }

  list(
    formula = formula,
    data = data,
    parameter = parameter,
    alpha = alpha,
    alternative = match.arg(alternative, c("two_sided", "less", "greater")),
    n_blocks = n_blocks,
    block_config = block_config,
    permutation_group = permutation_group,
    stratum_coupling = stratum_coupling,
    n_perms = control$n_perms,
    studentize = studentize,
    optimization = optimization,
    control = control
  )
}

.validate_exactt_parameter_parallel <- function(parallel) {
  if (inherits(parallel, "cluster")) {
    return(parallel)
  }

  if (is.logical(parallel) &&
      length(parallel) == 1L &&
      !is.na(parallel)) {
    return(parallel)
  }

  if (is.numeric(parallel) &&
      length(parallel) == 1L &&
      !is.na(parallel) &&
      is.finite(parallel) &&
      parallel == floor(parallel) &&
      parallel >= 1L &&
      parallel <= .Machine$integer.max) {
    return(as.integer(parallel))
  }

  .abort(
    "`parallel` must be FALSE, TRUE, a positive integer worker count, or a parallel cluster.",
    call. = FALSE
  )
}

#' Validate arguments passed to `exactt_control()`
#'
#' @param n_perms Requested number of permutations.
#' @param denominator Denominator rule.
#' @param permutation_algorithm Permutation-enumeration algorithm.
#' @param parallel Parameter-level parallel setting.
#' @param parallel_type Cluster type for package-created workers.
#' @param optimization_params Optional genetic-algorithm settings.
#' @param ordering_constant_weight Weight on the fixed-remainder ordering
#'   fitness component.
#' @param denominator_root_tolerance Positive root tolerance.
#' @param max_batch_cells Maximum observation-by-permutation cells per variance batch.
#' @param x1_annihilated Optional numerator weights for unstudentized OLS tests.
#' @param permutation_indices,basis_indices Optional precomputed index matrices.
#' @param canonical_ordering Logical flag controlling whether input rows are
#'   canonically ordered before permutation construction and optimization.
#' @param return_permutation_matrices Logical flag controlling whether fitted
#'   results retain the permutation and basis index matrices.
#' @param return_permuted_data Logical flag controlling whether fitted results
#'   retain the row-permuted model-frame data.
#' @param return_canonical_ordering Logical flag controlling whether fitted
#'   results retain row-order mappings through canonical and GA ordering.
#' @param randomized Logical flag enabling randomized inference.
#' @param randomization_seed Optional integer seed for the fit-wide uniform draw.
#'
#' @return A normalized list used to build an `"exactt_control"` object.
#'
#' @details
#' This function enforces paired precomputed index inputs and normalizes options
#' before they are stored in the control object.
#'
#' @noRd
.validate_exactt_control_inputs <- function(
    n_perms,
    denominator,
    permutation_algorithm,
    parallel,
    parallel_type,
    optimization_params,
    ordering_constant_weight,
    denominator_root_tolerance,
    x1_annihilated,
    permutation_indices,
    basis_indices,
    canonical_ordering,
    return_permutation_matrices,
    return_permuted_data,
    return_canonical_ordering,
    backend = c("auto", "R", "Rcpp"),
    comparison_tolerance = NULL,
    max_batch_cells,
    randomized = FALSE,
    randomization_seed = NULL
) {
  .check_scalar_integer(max_batch_cells, "max_batch_cells", lower = 1L)
  if (!is.null(n_perms)) {
    .check_scalar_integer(n_perms, "n_perms", lower = 1L)
    n_perms <- as.integer(n_perms)
  }

  if (!is.logical(canonical_ordering) ||
      length(canonical_ordering) != 1L ||
      is.na(canonical_ordering)) {
    .abort(
      "`canonical_ordering` must be a single TRUE/FALSE value.",
      call. = FALSE
    )
  }

  if (!is.logical(return_permutation_matrices) ||
      length(return_permutation_matrices) != 1L ||
      is.na(return_permutation_matrices)) {
    .abort(
      "`return_permutation_matrices` must be a single TRUE/FALSE value.",
      call. = FALSE
    )
  }

  if (!is.logical(return_permuted_data) ||
      length(return_permuted_data) != 1L ||
      is.na(return_permuted_data)) {
    .abort(
      "`return_permuted_data` must be a single TRUE/FALSE value.",
      call. = FALSE
    )
  }

  if (!is.logical(return_canonical_ordering) ||
      length(return_canonical_ordering) != 1L ||
      is.na(return_canonical_ordering)) {
    .abort(
      "`return_canonical_ordering` must be a single TRUE/FALSE value.",
      call. = FALSE
    )
  }

  .check_scalar_numeric(
    ordering_constant_weight,
    "ordering_constant_weight",
    lower = 0,
    upper = 1
  )

  .check_scalar_numeric(
    denominator_root_tolerance,
    "denominator_root_tolerance",
    lower = 0,
    lower_inclusive = FALSE
  )

  .validate_precomputed_index_matrices(
    permutation_indices = permutation_indices,
    basis_indices = basis_indices
  )

  n_permutation_indices <- ncol(permutation_indices)
  if (!is.null(n_perms) &&
      !is.null(permutation_indices) &&
      (is.null(n_permutation_indices) || n_perms != n_permutation_indices)) {
    .abort(
      "`n_perms` must equal `ncol(permutation_indices)` when `permutation_indices` is supplied.",
      call. = FALSE
    )
  }

  control <- list(
    n_perms = n_perms,
    randomized = randomized,
    randomization_seed = randomization_seed,
    comparison_tolerance = comparison_tolerance,
    backend = match.arg(backend, c("auto", "R", "Rcpp")),
    denominator = match.arg(
      denominator,
      c("pivotal", "annihilate_x1", "keep_x1")
    ),
    permutation_algorithm = match.arg(
      permutation_algorithm,
      c("auto", "RcppAlgos", "heap")
    ),
    parallel = .validate_exactt_parameter_parallel(parallel),
    parallel_type = match.arg(
      parallel_type,
      c("auto", "PSOCK", "FORK")
    ),
    optimization_params = optimization_params,
    ordering_constant_weight = ordering_constant_weight,
    denominator_root_tolerance = denominator_root_tolerance,
    max_batch_cells = as.integer(max_batch_cells),
    x1_annihilated = x1_annihilated,
    permutation_indices = permutation_indices,
    basis_indices = basis_indices,
    canonical_ordering = canonical_ordering,
    return_permutation_matrices = return_permutation_matrices,
    return_permuted_data = return_permuted_data,
    return_canonical_ordering = return_canonical_ordering
  )
  .resolve_randomized_test_options(control)
}

# Resolve these together since the default comparison rule depends on the test.
.resolve_randomized_test_options <- function(control) {
  if (!("randomized" %in% names(control))) control$randomized <- FALSE
  .check_logical_scalar(control$randomized, "randomized")
  if (!is.null(control$randomization_seed)) {
    .check_scalar_integer(control$randomization_seed, "randomization_seed",
                          lower = -.Machine$integer.max)
    control$randomization_seed <- as.integer(control$randomization_seed)
  }
  if (control$randomized && is.null(control$comparison_tolerance)) {
    control$comparison_tolerance <- 0
  }
  control$comparison_tolerance <- .resolve_comparison_tolerance(control$comparison_tolerance)
  if (control$randomized && control$comparison_tolerance > 0) {
    .abort("Randomized inference requires `comparison_tolerance = 0` so that ",
           "only equal computed statistics are counted as ties.", call. = FALSE)
  }
  control
}

# Also check saved or edited controls at fit time without rescanning matrices.
.check_index_pair <- function(permutation_indices, basis_indices) {
  if (xor(is.null(permutation_indices), is.null(basis_indices))) {
    .abort(
      "`permutation_indices` and `basis_indices` must either both be supplied or both be NULL.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Validate user-supplied permutation and basis indices before computation.
.validate_precomputed_index_matrices <- function(permutation_indices,
                                                basis_indices) {
  .check_index_pair(permutation_indices, basis_indices)
  if (is.null(permutation_indices)) {
    return(invisible(TRUE))
  }

  .check_precomputed_index_matrix(
    permutation_indices,
    "permutation_indices"
  )
  .check_precomputed_index_matrix(
    basis_indices,
    "basis_indices"
  )

  n_index_rows <- nrow(permutation_indices)
  if (any(permutation_indices > n_index_rows)) {
    .abort(
      "`permutation_indices` must contain indices between 1 and `nrow(permutation_indices)`.",
      call. = FALSE
    )
  }

  if (nrow(basis_indices) < n_index_rows) {
    .abort(
      "`basis_indices` must have at least as many rows as `permutation_indices`.",
      call. = FALSE
    )
  }

  basis_used_rows <- basis_indices[seq_len(n_index_rows), , drop = FALSE]
  if (any(basis_used_rows > n_index_rows)) {
    .abort(
      "`basis_indices` must refer only to used rows in its first `nrow(permutation_indices)` rows.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

# Check one precomputed index matrix for positive integer-like entries.
.check_precomputed_index_matrix <- function(index_matrix, name) {
  if (!is.matrix(index_matrix) ||
      !is.numeric(index_matrix) ||
      nrow(index_matrix) < 1L ||
      ncol(index_matrix) < 1L) {
    .abort("`", name, "` must be a non-empty numeric matrix.", call. = FALSE)
  }

  if (anyNA(index_matrix) ||
      any(!is.finite(index_matrix)) ||
      any(index_matrix != floor(index_matrix)) ||
      any(index_matrix < 1L) ||
      any(index_matrix > .Machine$integer.max)) {
    .abort(
      "`", name, "` must contain positive integer indices.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

# Validate a precomputed annihilated primary regressor against its source.
.validate_x1_annihilated <- function(x1_annihilated, X1) {
  x1_annihilated <- .as_numeric_matrix(
    x1_annihilated,
    "x1_annihilated"
  )

  if (ncol(x1_annihilated) != 1L) {
    .abort("`x1_annihilated` must have exactly one column.", call. = FALSE)
  }

  if (nrow(x1_annihilated) != nrow(X1)) {
    .abort(
      "`x1_annihilated` must have the same number of rows as `X1`.",
      call. = FALSE
    )
  }

  x1_annihilated
}

# Validate optional stratum-specific block counts.
.validate_exactt_block_config <- function(block_config) {
  if (is.null(block_config)) {
    return(invisible(TRUE))
  }

  if (is.data.frame(block_config)) {
    .validate_exactt_block_config_data_frame(block_config)
    return(invisible(TRUE))
  }

  if (!is.list(block_config)) {
    .abort(
      "`block_config` must be NULL, a data.frame, or a named list of data.frames.",
      call. = FALSE
    )
  }

  block_config_names <- names(block_config)
  if (is.null(block_config_names) ||
      length(block_config_names) != length(block_config) ||
      anyNA(block_config_names) ||
      any(block_config_names == "") ||
      anyDuplicated(block_config_names) > 0L) {
    .abort(
      "`block_config` list names must be non-empty, non-missing, and unique.",
      call. = FALSE
    )
  }

  for (config_name in block_config_names) {
    if (!is.data.frame(block_config[[config_name]])) {
      .abort("Every `block_config` list element must be a data.frame.",
           call. = FALSE)
    }
    .validate_exactt_block_config_data_frame(block_config[[config_name]])
  }

  invisible(TRUE)
}

.validate_exactt_block_config_data_frame <- function(block_config) {
  if ("permutation_algorithm" %in% names(block_config)) {
    .abort(
      "`permutation_algorithm` must be set once in `exactt_control()`, not inside `block_config`.",
      call. = FALSE
    )
  }

  if (!("n_blocks" %in% names(block_config))) {
    .abort(
      "`block_config` must contain a column named `n_blocks`.",
      call. = FALSE
    )
  }

  if (anyNA(block_config$n_blocks) ||
      !is.numeric(block_config$n_blocks) ||
      any(block_config$n_blocks <= 0) ||
      any(block_config$n_blocks != as.integer(block_config$n_blocks))) {
    .abort(
      "`block_config$n_blocks` must contain positive integers.",
      call. = FALSE
    )
  }

  if ("n_perms" %in% names(block_config)) {
    counts <- block_config$n_perms
    if (!is.numeric(counts) || anyNA(counts) ||
        any(!is.finite(counts)) || any(counts < 1) ||
        any(counts != floor(counts)) || any(counts > .Machine$integer.max)) {
      .abort("`block_config$n_perms` must contain positive finite integers.",
             call. = FALSE)
    }
  }

  if ("n_observations" %in% names(block_config)) {
    abstract_extra_columns <- setdiff(
      names(block_config),
      c("n_observations", "n_blocks", "n_perms")
    )
    if (length(abstract_extra_columns) > 0L) {
      .abort(
        "An abstract `block_config` may contain only `n_observations` ",
        "and `n_blocks`, with optional `n_perms`.",
        call. = FALSE
      )
    }
    if (anyNA(block_config$n_observations) ||
        !is.numeric(block_config$n_observations) ||
        any(block_config$n_observations <= 0) ||
        any(block_config$n_observations !=
            as.integer(block_config$n_observations))) {
      .abort(
        "`block_config$n_observations` must contain positive integers.",
        call. = FALSE
      )
    }
    if (any(block_config$n_blocks > block_config$n_observations)) {
      .abort(
        "Each abstract stratum's `n_blocks` must be less than or equal to ",
        "its `n_observations`.",
        call. = FALSE
      )
    }
  }

  invisible(TRUE)
}

# Convert vectors to numeric matrices and enforce finite values.
.as_numeric_matrix <- function(x, name, allow_zero_columns = FALSE) {
  if (is.null(x)) {
    .abort("`", name, "` must be a numeric matrix.", call. = FALSE)
  }

  if (!is.matrix(x)) {
    x <- matrix(x, ncol = 1L)
  }

  if (!is.numeric(x)) {
    .abort("`", name, "` must be a numeric matrix.", call. = FALSE)
  }

  if (nrow(x) < 1L ||
      ncol(x) < as.integer(!allow_zero_columns)) {
    .abort("`", name, "` must have at least one row",
         if (allow_zero_columns) "." else " and one column.",
         call. = FALSE)
  }

  if (anyNA(x) || any(!is.finite(x))) {
    .abort("`", name, "` must contain only finite values.", call. = FALSE)
  }

  x
}

# Check integer-like scalar inputs.
.check_scalar_integer <- function(x, name, lower = NULL, upper = .Machine$integer.max) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) ||
      !is.finite(x) || x != floor(x) ||
      x > upper || (!is.null(lower) && x < lower)) {
    .abort(
      "`", name, "` must be a single integer",
      if (!is.null(lower)) paste0(" greater than or equal to ", lower) else "",
      ".",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

# Check finite scalar numeric inputs with optional bounds.
.check_scalar_numeric <- function(x,
                                  name,
                                  lower = NULL,
                                  upper = NULL,
                                  lower_inclusive = TRUE,
                                  upper_inclusive = TRUE) {
  if (!is.logical(lower_inclusive) ||
      length(lower_inclusive) != 1L ||
      is.na(lower_inclusive)) {
    .abort("`lower_inclusive` must be a single TRUE/FALSE value.",
         call. = FALSE)
  }

  if (!is.logical(upper_inclusive) ||
      length(upper_inclusive) != 1L ||
      is.na(upper_inclusive)) {
    .abort("`upper_inclusive` must be a single TRUE/FALSE value.",
         call. = FALSE)
  }

  if (!is.null(lower)) {
    .check_scalar_numeric_bound(lower, "lower")
  }
  if (!is.null(upper)) {
    .check_scalar_numeric_bound(upper, "upper")
  }

  valid_scalar <- is.numeric(x) &&
    length(x) == 1L &&
    !is.na(x) &&
    is.finite(x)

  lower_failed <- valid_scalar &&
    !is.null(lower) &&
    (if (lower_inclusive) x < lower else x <= lower)
  upper_failed <- valid_scalar &&
    !is.null(upper) &&
    (if (upper_inclusive) x > upper else x >= upper)

  if (!valid_scalar ||
      lower_failed ||
      upper_failed) {
    .abort(
      "`", name, "` must be a single finite numeric scalar",
      .format_scalar_numeric_bounds(
        lower = lower,
        upper = upper,
        lower_inclusive = lower_inclusive,
        upper_inclusive = upper_inclusive
      ),
      ".",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

# Check that a bound supplied to scalar numeric validation is finite.
.check_scalar_numeric_bound <- function(x, name) {
  if (!is.numeric(x) ||
      length(x) != 1L ||
      is.na(x) ||
      !is.finite(x)) {
    .abort("`", name, "` must be a single finite numeric scalar.",
         call. = FALSE)
  }

  invisible(TRUE)
}

# Format scalar numeric bounds for validation messages.
.format_scalar_numeric_bounds <- function(lower,
                                          upper,
                                          lower_inclusive,
                                          upper_inclusive) {
  bounds <- character(0L)

  if (!is.null(lower)) {
    bounds <- c(
      bounds,
      paste(
        if (lower_inclusive) "greater than or equal to" else "greater than",
        lower
      )
    )
  }

  if (!is.null(upper)) {
    bounds <- c(
      bounds,
      paste(
        if (upper_inclusive) "less than or equal to" else "less than",
        upper
      )
    )
  }

  if (length(bounds) == 0L) {
    return("")
  }

  paste0(" ", paste(bounds, collapse = " and "))
}

# Check block-index matrices used throughout permutation code.
.check_block_index_matrix <- function(block_index_matrix) {
  if (!is.matrix(block_index_matrix) ||
      nrow(block_index_matrix) < 1L ||
      ncol(block_index_matrix) < 1L) {
    .abort("`block_index_matrix` must be a non-empty matrix.", call. = FALSE)
  }

  if (!is.numeric(block_index_matrix) ||
      anyNA(block_index_matrix) ||
      any(!is.finite(block_index_matrix)) ||
      any(block_index_matrix != floor(block_index_matrix)) ||
      any(block_index_matrix < 1L) ||
      any(block_index_matrix > .Machine$integer.max)) {
    .abort("`block_index_matrix` must contain positive integer indices.",
         call. = FALSE)
  }

  invisible(TRUE)
}

# Resolve the default and validate the shared OLS and IV comparison cutoff.
.resolve_comparison_tolerance <- function(comparison_tolerance) {
  if (is.null(comparison_tolerance)) {
    return(100 * .Machine$double.eps)
  }
  if (is.complex(comparison_tolerance)) {
    .abort("`comparison_tolerance` must be a single finite numeric scalar in [0, 1).",
           call. = FALSE)
  }
  .check_scalar_numeric(comparison_tolerance, "comparison_tolerance",
                        lower = 0, upper = 1, upper_inclusive = FALSE)
  as.numeric(comparison_tolerance)
}

.block_config_has_stratum_counts <- function(block_config) {
  if (is.null(block_config)) return(FALSE)
  configs <- if (is.data.frame(block_config)) list(block_config) else block_config
  any(vapply(configs, function(config) "n_perms" %in% names(config), logical(1L)))
}

.validate_stratum_count_controls <- function(block_config, control) {
  if (!.block_config_has_stratum_counts(block_config)) return(invisible(TRUE))
  if (!is.null(control$n_perms)) {
    .abort("Use either `block_config$n_perms` or `control$n_perms`, not both. ",
           "Per-stratum counts evaluate the full Cartesian product.", call. = FALSE)
  }
  if (!is.null(control$permutation_indices)) {
    .abort("`block_config$n_perms` cannot be used with precomputed permutation indices.",
           call. = FALSE)
  }
  invisible(TRUE)
}
