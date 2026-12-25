#' Compute inference for one parameter
#'
#' @param global Global setup object from `.global_setup()`.
#' @param parameter Model-matrix column name to test.
#' @param alpha Significance level.
#' @param alternative Alternative hypothesis.
#' @param studentize If `TRUE`, use a studentized statistic.
#' @param optimization Row-ordering method.
#' @param control Control object from `exactt_control()`.
#'
#' @return An `"exactt_parameter"` object.
#'
#' @details
#' This function is the parameter-level driver. It prepares the parameter's
#' primary and nuisance designs, applies optional ordering, residualizes the
#' relevant regressors or instruments, builds the statistic, inverts the
#' p-value curve, and packages diagnostics.
#'
#' @noRd
.single_parameter <- function(
    global,
    parameter,
    alpha,
    alternative,
    studentize,
    optimization,
    control
) {
  previous_backend <- .native_backend_state$mode
  .native_backend_state$mode <- if (is.null(control$backend)) "auto" else control$backend
  on.exit({ .native_backend_state$mode <- previous_backend }, add = TRUE)
  .initialize_native_worker()
  if (.native_backend_state$mode == "Rcpp" && !.native_kernels_available()) {
    .abort("The Rcpp backend is unavailable; use backend = \"R\".", call. = FALSE)
  }
  inputs <- .prepare_single_parameter_inputs(
    global = global,
    parameter = parameter,
    control = control
  )
  .check_single_parameter_supported(
    inputs = inputs,
    control = control,
    alternative = alternative
  )

  ordered_inputs <- .run_single_parameter_ordering(
    inputs = inputs,
    optimization = optimization,
    control = control
  )

  annihilation <- .resolve_single_parameter_annihilation(
    inputs = ordered_inputs,
    control = control,
    studentize = studentize
  )
  x1_annihilated <- annihilation$x1_annihilated
  z_annihilated <- annihilation$z_annihilated
  degrees_freedom <- .compute_single_parameter_degrees_freedom(
    n_obs = ordered_inputs$n_obs,
    nuisance_dimension = annihilation$nuisance_dimension
  )

  statistic <- .compute_statistic_engine(
    y = ordered_inputs$y,
    X1 = ordered_inputs$X1,
    X2 = ordered_inputs$X2,
    permutation_indices = ordered_inputs$permutation_indices,
    basis_indices = ordered_inputs$basis_indices,
    x1_annihilated = x1_annihilated,
    z_annihilated = z_annihilated,
    studentize = studentize,
    denominator = control$denominator,
    alternative = alternative,
    control = control,
    comparison_context = annihilation$comparison_context
  )

  adjusted_comparison <- .prepare_statistic_comparison(statistic, alternative)
  pvalue_curve <- .build_pvalue_curve(
    statistic = statistic,
    alternative = alternative,
    prepared = adjusted_comparison,
    randomized = isTRUE(control$randomized)
  )

  inference <- .build_inference(
    pvalue_curve = pvalue_curve,
    estimate = inputs$estimate,
    alpha = alpha,
    null_value = 0,
    randomization_draw = control[["randomization_draw"]]
  )

  result <- .make_single_parameter_result(
    inputs = inputs,
    ordered_inputs = ordered_inputs,
    x1_annihilated = x1_annihilated,
    z_annihilated = z_annihilated,
    degrees_freedom = degrees_freedom,
    nuisance_dimension = annihilation$nuisance_dimension,
    statistic = statistic,
    pvalue_curve = pvalue_curve,
    inference = inference,
    control = control
  )
  result$diagnostics$statistic_comparisons <- .statistic_comparison_diagnostics(
    statistic, adjusted_comparison, pvalue_curve
  )
  if (!is.null(annihilation$row_class_projection)) {
    result$diagnostics$row_class_projection <- annihilation$row_class_projection
  }
  result
}

# Collect all objects needed by the parameter-specific modules.
.prepare_single_parameter_inputs <- function(global, parameter, control) {
  .check_single_parameter_global(global)

  parameter_index <- match(parameter, colnames(global$X))
  if (is.na(parameter_index)) {
    .abort(
      "`parameter` must be a column name in the global regressor matrix.",
      call. = FALSE
    )
  }

  X1 <- global$X[, parameter_index, drop = FALSE]
  X2 <- global$X[, -parameter_index, drop = FALSE]
  attr(X2, "assign") <- attr(global$X, "assign")[-parameter_index]
  permutation_structure <- .resolve_single_parameter_permutation_structure(
    global = global,
    parameter = parameter,
    control = control
  )

  list(
    parameter = parameter,
    parameter_index = parameter_index,
    estimate = global$coefficients[parameter_index],
    is_iv = global$is_iv,
    endogenous = global$endogenous,
    exogenous = global$exogenous,
    y = global$y,
    X1 = X1,
    X2 = X2,
    model_frame = global$model_frame,
    z = .single_parameter_instrument_matrix(global, parameter),
    nonpermuted_cols = .resolve_nonpermuted_cols(X2),
    permutation_structure = .make_single_parameter_permutation_structure_summary(
      permutation_structure = permutation_structure,
      return_permutation_matrices = control$return_permutation_matrices
    ),
    block_config = permutation_structure$block_config,
    stratum_summary = permutation_structure$stratum_summary,
    stratum_structures = permutation_structure$stratum_structures,
    stratum_row_indices = permutation_structure$stratum_row_indices,
    ordering_stratum_row_indices =
      permutation_structure$ordering_stratum_row_indices,
    is_stratified = permutation_structure$is_stratified,
    stratum_type = permutation_structure$stratum_type,
    permutation_group = permutation_structure$permutation_group,
    requested_stratum_coupling =
      permutation_structure$requested_stratum_coupling,
    effective_stratum_coupling =
      permutation_structure$effective_stratum_coupling,
    permutation_algorithm = permutation_structure$permutation_algorithm,
    block_index_matrix = permutation_structure$block_index_matrix,
    permutation_indices = permutation_structure$permutation_indices,
    basis_indices = permutation_structure$basis_indices,
    n_original = global$n_original,
    n_blocks = permutation_structure$n_blocks,
    n_perms = permutation_structure$n_perms,
    total_n_perms = permutation_structure$total_n_perms,
    common_n_blocks = permutation_structure$common_n_blocks,
    combined_block_size = permutation_structure$combined_block_size,
    n_rand = permutation_structure$n_rand,
    n_randomized = permutation_structure$n_randomized,
    n_obs = permutation_structure$n_obs,
    n_remainder_indices = permutation_structure$n_remainder_indices,
    canonical_row_order = global$canonical_ordering$row_order,
    ordering = list(
      applied = FALSE,
      method = "none",
      row_order = seq_len(global$n_original),
      result = NULL
    )
  )
}

# Check the minimal global object contract.
.check_single_parameter_global <- function(global) {
  required_names <- c(
    "y",
    "X",
    "Z",
    "coefficients",
    "Z_excluded",
    "model_frame",
    "is_iv",
    "endogenous",
    "exogenous",
    "n_original",
    "n_blocks",
    "n_blocks_requested",
    "n_perms",
    "n_perms_requested",
    "n_rand",
    "n_randomized",
    "n_obs",
    "n_remainder_indices",
    "permutation_cache",
    "block_config",
    "permutation_group",
    "stratum_coupling",
    "canonical_ordering"
  )

  if (!is.list(global) || !all(required_names %in% names(global))) {
    .abort("`global` must be an object created by `.global_setup()`.",
         call. = FALSE)
  }

  invisible(TRUE)
}

# Enforce currently supported IV branches.
.check_single_parameter_supported <- function(inputs,
                                              control,
                                              alternative) {
  if (!is.null(inputs$z) && alternative != "two_sided") {
    .abort(
      "IV single-parameter inference currently supports only `alternative = \"two_sided\"`.",
      call. = FALSE
    )
  }

  if (!is.null(inputs$z) && control$denominator != "pivotal") {
    .abort(
      "IV single-parameter inference currently requires `denominator = \"pivotal\"`.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

# Return excluded instruments when the tested parameter is endogenous.
.single_parameter_instrument_matrix <- function(global, parameter) {
  if (!global$is_iv || !(parameter %in% global$endogenous)) {
    return(NULL)
  }

  global$Z_excluded
}

# Apply GA ordering when requested.
.run_single_parameter_ordering <- function(inputs, optimization, control) {
  optimization <- match.arg(optimization, c("basic", "none", "advanced"))
  if (optimization == "none") {
    return(inputs)
  }
  # Sampling generated actions for inference never changes the GA objective.
  supplied <- !is.null(control$permutation_indices)
  full_group_average <- if (!supplied) {
    .make_full_group_average(
      inputs$permutation_group, inputs$stratum_structures, inputs$n_obs,
      inputs$effective_stratum_coupling
    )
  }
  stratified_ordering_context <- if (
    !is.null(inputs$ordering_stratum_row_indices)
  ) {
    .make_stratified_ordering_context(
      stratum_row_indices = inputs$ordering_stratum_row_indices,
      n_original = inputs$n_original
    )
  } else {
    NULL
  }

  optimization_params <- .prepare_ordering_optimization_params(
    optimization = optimization,
    optimization_params = control$optimization_params,
    x1 = inputs$X1,
    x2 = inputs$X2,
    z = inputs$z,
    nonpermuted_cols = inputs$nonpermuted_cols,
    block_index_matrix = inputs$block_index_matrix,
    permutation_indices = if (supplied) inputs$permutation_indices else NULL,
    basis_indices = inputs$basis_indices,
    ordering_constant_weight = control$ordering_constant_weight,
    n_original = inputs$n_original,
    stratified_ordering_context = stratified_ordering_context,
    full_group_average = full_group_average,
    full_group_objective = if (is.null(inputs$z)) "slope" else "quadratic"
  )

  if (optimization == "advanced") {
    .alert_success(
      paste0("Optimizing ordering for `", inputs$parameter, "`.")
    )
  }
  optimization_result <- .run_ordering_ga(optimization_params)
  row_order <- as.integer(optimization_result@solution[1L, ])
  if (!is.null(stratified_ordering_context)) {
    .check_stratified_ordering_candidate(
      candidate = row_order,
      context = stratified_ordering_context
    )
  }

  out <- .apply_single_parameter_ordering(
    inputs = inputs,
    row_order = row_order
  )
  out$ordering <- list(
    applied = TRUE,
    method = optimization,
    row_order = row_order,
    result = optimization_result
  )
  out
}

# GA calls set.seed() when given a seed. Keep that seed local to the search
# so the next coefficient samples from the caller's permutation stream.
.run_ordering_ga <- function(optimization_params) {
  if (!is.null(optimization_params$seed)) {
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
    on.exit({
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = globalenv())
      } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
        rm(".Random.seed", envir = globalenv())
      }
    }, add = TRUE)
  }
  do.call(GA::ga, optimization_params)
}

# Reorder row-aligned parameter inputs.
.apply_single_parameter_ordering <- function(inputs, row_order) {
  out <- inputs
  out$y <- inputs$y[row_order, , drop = FALSE]
  out$X1 <- inputs$X1[row_order, , drop = FALSE]
  out$X2 <- inputs$X2[row_order, , drop = FALSE]
  out$model_frame <- inputs$model_frame[row_order, , drop = FALSE]
  attr(out$X2, "assign") <- attr(inputs$X2, "assign")

  if (!is.null(inputs$z)) {
    out$z <- inputs$z[row_order, , drop = FALSE]
  }

  out
}

# Compute the degrees of freedom used in summaries.
.compute_single_parameter_degrees_freedom <- function(n_obs,
                                                      nuisance_dimension) {
  as.integer(n_obs - nuisance_dimension)
}

# Assemble the stored result for one parameter.
.make_single_parameter_result <- function(inputs,
                                          ordered_inputs,
                                          x1_annihilated,
                                          z_annihilated,
                                          degrees_freedom,
                                          nuisance_dimension,
                                          statistic,
                                          pvalue_curve,
                                          inference,
                                          control) {
  ordering <- .make_single_parameter_ordering_diagnostics(
    inputs = inputs,
    ordered_inputs = ordered_inputs,
    control = control
  )

  out <- list(
    parameter = inputs$parameter,
    estimate = inference$estimate,
    p_value = inference$p_value,
    alpha = inference$alpha,
    confidence_level = inference$confidence_level,
    confidence_interval = inference$confidence_interval,
    confidence_hull = inference$confidence_hull,
    summary = inference$summary,
    degrees_freedom = degrees_freedom,
    pvalue_curve = pvalue_curve,
    statistic = statistic,
    diagnostics = list(
      parameter_index = inputs$parameter_index,
      x1_annihilated = x1_annihilated,
      z_annihilated = z_annihilated,
      nuisance_dimension = nuisance_dimension,
      ordering = ordering,
      permutation_structure = inputs$permutation_structure,
      n_original = inputs$n_original
    )
  )

  if (!is.null(inference$randomization_draw)) {
    out$randomization_draw <- inference$randomization_draw
    out$conditional_rejection_probability <- inference$conditional_rejection_probability
    out$conditional_rejection_probability_curve <- inference$conditional_rejection_probability_curve
    out$reject <- inference$reject
  }

  row_permuted_data <- .make_single_parameter_row_permuted_data(
    ordered_inputs = ordered_inputs,
    control = control
  )
  if (!is.null(row_permuted_data)) {
    out$row_permuted_data <- row_permuted_data
  }

  class(out) <- "exactt_parameter"
  out
}

# Add optional row-order maps to parameter diagnostics.
.make_single_parameter_ordering_diagnostics <- function(inputs,
                                                        ordered_inputs,
                                                        control) {
  ordering <- ordered_inputs$ordering
  if (!isTRUE(control$return_canonical_ordering)) {
    return(ordering)
  }

  canonical_row_order <- inputs$canonical_row_order
  ordering$canonical_row_order <- canonical_row_order
  ordering$input_row_order <- canonical_row_order[ordering$row_order]
  ordering
}

# Return row-permuted model-frame data only when explicitly requested.
.make_single_parameter_row_permuted_data <- function(ordered_inputs, control) {
  if (!isTRUE(control$return_permuted_data)) {
    return(NULL)
  }

  ordered_inputs$model_frame
}
