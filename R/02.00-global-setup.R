#' Build shared model and permutation state
#'
#' @param formula Valid model formula.
#' @param data Optional data frame used to evaluate `formula`.
#' @param parameter Normalized parameter request, or `NULL`.
#' @param n_blocks Requested block count, or `NULL`.
#' @param block_config Optional normalized block configuration.
#' @param permutation_group Requested permutation action family.
#' @param stratum_coupling Requested cross-stratum coupling.
#' @param n_perms Requested permutation count, or `NULL`.
#' @param control Control object from `exactt_control()`.
#' @param optimization Ordering mode requested by `exactt()`.
#'
#' @return A list containing model matrices, block structure, permutation
#'   indices, basis indices, resolved parameters, seed ranks, and a compact
#'   summary.
#'
#' @details
#' This function performs all work that is common across parameters. Later
#' stages assume the returned matrices are finite, full rank where required,
#' and row-aligned.
#'
#' @noRd
.global_setup <- function(
    formula,
    data,
    parameter,
    n_blocks,
    block_config = NULL,
    permutation_group = "non_overlapping",
    stratum_coupling = NULL,
    n_perms,
    control,
    optimization = "none"
) {
  .check_global_control(control)
  n_blocks_requested <- n_blocks
  optimization <- match.arg(optimization, c("basic", "none", "advanced"))
  permutation_cache <- .new_permutation_cache(
    algorithm = control$permutation_algorithm
  )

  model_components <- .construct_global_model_matrices(
    formula = formula,
    data = data
  )
  block_config <- .normalize_block_config_stratum_names(
    block_config = block_config,
    model_frame_names = names(model_components$model_frame)
  )
  ordering <- .make_global_ordering(
    model_components = model_components,
    block_config = block_config,
    enabled = isTRUE(control$canonical_ordering)
  )
  canonical_ordering <- ordering$canonical_ordering
  model_components <- .apply_global_canonical_ordering(
    model_components = model_components,
    canonical_ordering = canonical_ordering
  )

  parameter <- .validate_global_parameters(
    parameter = parameter,
    X = model_components$X,
    term_labels = model_components$term_labels
  )
  if (is.null(stratum_coupling)) {
    stratum_coupling <- if (is.null(control$permutation_indices)) {
      .default_stratum_coupling(block_config, parameter)
    } else {
      "synchronized"
    }
  }

  design_summary <- .summarize_global_design(
    X = model_components$X,
    n_blocks = n_blocks,
    n_perms = n_perms,
    permutation_indices = control$permutation_indices,
    permutation_group = permutation_group,
    block_config = block_config
  )

  permutation_summary <- if (
    (permutation_group != "non_overlapping" || !is.null(block_config)) &&
    is.null(control$permutation_indices)
  ) {
    list(
      n_rand = design_summary$n_original,
      n_randomized = design_summary$n_original,
      n_obs = design_summary$n_original,
      n_remainder_indices = integer(0L),
      n_perms = design_summary$n_perms
    )
  } else {
    .summarize_global_permutation_structure(
      n_original = design_summary$n_original,
      n_blocks = design_summary$n_blocks,
      n_perms = design_summary$n_perms,
      permutation_indices = control$permutation_indices,
      basis_indices = control$basis_indices
    )
  }
  if (permutation_group == "non_overlapping" &&
      is.null(block_config) && is.null(control$permutation_indices)) {
    .cache_block_permutation_basis_indices(
      n_blocks = design_summary$n_blocks,
      permutation_cache = permutation_cache
    )
    .cache_block_permutation_indices(
      n_blocks = design_summary$n_blocks,
      permutation_cache = permutation_cache,
      algorithm = control$permutation_algorithm
    )
  }

  global_summary <- .make_global_summary(
    parameter = parameter,
    n_original = design_summary$n_original,
    n_rand = permutation_summary$n_rand,
    n_randomized = permutation_summary$n_randomized,
    n_obs = permutation_summary$n_obs,
    n_remainder_indices = permutation_summary$n_remainder_indices,
    p2 = design_summary$p2,
    p2i = design_summary$p2i,
    n_instruments = ncol(model_components$Z),
    is_iv = model_components$is_iv,
    n_blocks = design_summary$n_blocks,
    n_perms = permutation_summary$n_perms,
    permutation_group = permutation_group,
    stratum_coupling = stratum_coupling,
    canonical_ordering = canonical_ordering,
    control = control
  )

  .make_global_setup_object(
    model_components = model_components,
    parameter = parameter,
    parameter_seed_ranks = ordering$parameter_seed_ranks,
    design_summary = design_summary,
    permutation_summary = permutation_summary,
    canonical_ordering = canonical_ordering,
    global_summary = global_summary,
    permutation_cache = permutation_cache,
    block_config = block_config,
    n_blocks_requested = n_blocks_requested,
    permutation_group = permutation_group,
    stratum_coupling = stratum_coupling
  )
}

# Return a shared coupling mode, or one named mode per coefficient when they differ.
.default_stratum_coupling <- function(block_config, parameter) {
  configs <- if (is.null(block_config) || is.data.frame(block_config)) {
    list(block_config)
  } else {
    block_config[parameter]
  }
  modes <- vapply(configs, function(config) {
    if (length(unique(config$n_blocks)) > 1L) "unsynchronized" else "synchronized"
  }, character(1L))
  if (length(unique(modes)) == 1L) modes[[1L]] else stats::setNames(modes, parameter)
}

.check_global_control <- function(control) {
  if (!inherits(control, "exactt_control")) {
    .abort(
      "`control` must be created with `exactt_control()`.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

# Resolve requested parameters to model-matrix column names.
.validate_global_parameters <- function(parameter, X, term_labels = NULL) {
  if (is.null(parameter)) {
    return(.default_global_parameters(X))
  }

  parameter <- unique(parameter)
  resolved_parameter <- lapply(
    parameter,
    .resolve_global_parameter,
    design_matrix = X,
    term_labels = term_labels
  )
  missing_parameter <- parameter[lengths(resolved_parameter) == 0L]

  if (length(missing_parameter) > 0L) {
    .abort(
      sprintf(
        paste(
          "The following `parameter` values are not model-matrix columns,",
          "or formula terms: %s"
        ),
        paste(missing_parameter, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  unique(unlist(resolved_parameter, use.names = FALSE))
}

# Match one requested parameter to a column name or formula term.
.resolve_global_parameter <- function(parameter, design_matrix, term_labels) {
  if (parameter %in% colnames(design_matrix)) {
    return(parameter)
  }

  assign <- attr(design_matrix, "assign")
  if (is.null(assign) || is.null(term_labels)) {
    return(character(0L))
  }

  requested_terms <- .expand_parameter_terms(parameter)
  if (length(requested_terms) == 0L) {
    return(character(0L))
  }
  term_indices <- lapply(requested_terms, function(requested_term) {
    which(vapply(
      term_labels,
      .parameter_matches_term,
      logical(1L),
      parameter = requested_term
    ))
  })
  # Never silently omit a main effect or interaction absent from the model.
  if (any(lengths(term_indices) == 0L)) {
    return(character(0L))
  }
  term_index <- unique(unlist(term_indices, use.names = FALSE))

  colnames(design_matrix)[assign %in% term_index]
}

# Use R's formula expansion without evaluating the variables or transformations.
.expand_parameter_terms <- function(parameter) {
  tryCatch({
    parsed <- parse(text = parameter, keep.source = FALSE)
    if (length(parsed) != 1L) {
      return(character(0L))
    }
    formula <- stats::as.formula(call("~", parsed[[1L]]), env = baseenv())
    attr(stats::terms(formula), "term.labels")
  }, error = function(e) character(0L))
}

# Match exact terms first, then interactions with equivalent variable order.
.parameter_matches_term <- function(term_label, parameter) {
  if (identical(term_label, parameter)) {
    return(TRUE)
  }

  parameter_components <- .interaction_term_components(parameter)
  length(parameter_components) > 1L &&
    identical(parameter_components, .interaction_term_components(term_label))
}

# Parse interaction operators without changing stars inside transformations
# (e.g. I(x*z)) or backticked variable names, and without evaluating any code.
.interaction_term_components <- function(term) {
  parsed <- tryCatch(parse(text = term, keep.source = FALSE),
                     error = function(e) NULL)
  if (length(parsed) != 1L) {
    return(character(0L))
  }

  collect <- function(expr) {
    if (is.call(expr) && identical(expr[[1L]], as.name("("))) {
      return(collect(expr[[2L]]))
    }
    if (is.call(expr) && length(expr) == 3L &&
        identical(expr[[1L]], as.name(":"))) {
      return(c(collect(expr[[2L]]), collect(expr[[3L]])))
    }

    paste(deparse(expr, width.cutoff = 500L), collapse = "")
  }

  sort(unique(collect(parsed[[1L]])))
}

# Use every non-intercept regressor when no parameter is supplied.
.default_global_parameters <- function(X) {
  assign <- attr(X, "assign")
  if (!is.null(assign)) {
    parameter <- colnames(X)[assign != 0L]
  } else {
    parameter <- setdiff(colnames(X), "(Intercept)")
  }

  if (length(parameter) == 0L) {
    .abort(
      "`parameter` was not supplied, but the model has no non-intercept right-hand-side columns.",
      call. = FALSE
    )
  }

  parameter
}

# Summarize dimensions needed before block and permutation construction.
.summarize_global_design <- function(X,
                                     n_blocks,
                                     n_perms = NULL,
                                     permutation_indices = NULL,
                                     permutation_group = "non_overlapping",
                                     block_config = NULL) {
  n_perms_requested <- if (is.null(n_perms)) NULL else as.integer(n_perms)
  n_original <- nrow(X)
  p2i <- ncol(X)
  p2 <- p2i - as.integer(.has_model_intercept(X))
  # Explicit local configurations completely determine parameter-level blocks.
  # Do not resolve, enumerate, or even factorial-check an unused pooled group.
  has_local_config <- !is.null(block_config) && is.null(permutation_indices)
  default_blocks <- is.null(n_blocks)
  n_blocks <- if (has_local_config) NULL else .resolve_global_n_blocks(
    n_blocks = n_blocks,
    n_original = n_original,
    p2 = p2
  )
  # A supplied action matrix can describe a sample smaller than the default K.
  if (!is.null(permutation_indices) && default_blocks) {
    n_blocks <- min(n_blocks, n_original)
  }
  n_perms <- if (!has_local_config &&
                 (permutation_group == "non_overlapping" ||
                  !is.null(permutation_indices))) {
    .resolve_global_n_perms(
      n_perms = n_perms,
      n_blocks = n_blocks,
      permutation_indices = permutation_indices
    )
  } else {
    n_perms_requested
  }

  list(
    n_original = n_original,
    p2 = p2,
    p2i = p2i,
    n_blocks = n_blocks,
    n_perms = n_perms,
    n_perms_requested = n_perms_requested
  )
}

# Summarize the default permutation shape without building row-level matrices.
.summarize_global_permutation_structure <- function(n_original,
                                                    n_blocks,
                                                    n_perms,
                                                    permutation_indices = NULL,
                                                    basis_indices = NULL) {
  if (n_blocks > n_original) {
    .abort("`n_blocks` must be less than or equal to the number of observations.",
         call. = FALSE)
  }

  if (!is.null(permutation_indices)) {
    n_index_rows <- nrow(permutation_indices)
    if (n_index_rows > n_original) {
      .abort(
        "`permutation_indices` must not have more rows than the number of observations.",
        call. = FALSE
      )
    }

    n_rand <- .infer_precomputed_n_rand(
      permutation_indices = permutation_indices,
      basis_indices = basis_indices,
      n_original = n_original
    )
    n_randomized <- .infer_precomputed_n_randomized(
      permutation_indices = permutation_indices,
      basis_indices = basis_indices
    )
    n_remainder_indices <- .make_global_remainder_indices(
      n_rand = n_rand,
      n_original = n_original
    )

    return(list(
      n_rand = n_rand,
      n_randomized = n_randomized,
      n_obs = if (n_index_rows == n_rand) {
        n_original
      } else {
        n_index_rows
      },
      n_remainder_indices = n_remainder_indices,
      n_perms = as.integer(n_perms)
    ))
  }

  n_rand <- as.integer(floor(n_original / n_blocks) * n_blocks)
  n_randomized <- .count_design_randomized_observations(
    n_rand = n_rand,
    n_blocks = n_blocks
  )
  n_remainder_indices <- .make_global_remainder_indices(
    n_rand = n_rand,
    n_original = n_original
  )

  list(
    n_rand = n_rand,
    n_randomized = n_randomized,
    n_obs = n_original,
    n_remainder_indices = n_remainder_indices,
    n_perms = as.integer(n_perms)
  )
}

# Split rows into randomized complete blocks and a possible fixed remainder.
.construct_global_block_structure <- function(n_original,
                                              n_blocks,
                                              permutation_indices = NULL,
                                              basis_indices = NULL) {
  if (n_blocks > n_original) {
    .abort("`n_blocks` must be less than or equal to the number of observations.",
         call. = FALSE)
  }

  if (!is.null(permutation_indices)) {
    n_index_rows <- nrow(permutation_indices)
    if (n_index_rows > n_original) {
      .abort(
        "`permutation_indices` must not have more rows than the number of observations.",
        call. = FALSE
      )
    }
    n_rand <- .infer_precomputed_n_rand(
      permutation_indices = permutation_indices,
      basis_indices = basis_indices,
      n_original = n_original
    )
    n_randomized <- .infer_precomputed_n_randomized(
      permutation_indices = permutation_indices,
      basis_indices = basis_indices
    )

    return(list(
      n_rand = n_rand,
      n_randomized = n_randomized,
      n_remainder_indices = .make_global_remainder_indices(
        n_rand = n_rand,
        n_original = n_original
      ),
      block_index_matrix = .make_precomputed_block_index_matrix(
        n_rand = n_rand
      )
    ))
  }

  n_rand <- as.integer(floor(n_original / n_blocks) * n_blocks)
  n_randomized <- .count_design_randomized_observations(
    n_rand = n_rand,
    n_blocks = n_blocks
  )

  list(
    n_rand = n_rand,
    n_randomized = n_randomized,
    n_remainder_indices = .make_global_remainder_indices(
      n_rand = n_rand,
      n_original = n_original
    ),
    block_index_matrix = .generate_block_index_matrix(
      n_rand = n_rand,
      n_blocks = n_blocks
    )
  )
}

# Infer a randomized prefix from full precomputed matrices with a fixed tail.
.infer_precomputed_n_rand <- function(permutation_indices,
                                      basis_indices,
                                      n_original) {
  n_index_rows <- nrow(permutation_indices)
  if (n_index_rows < n_original ||
      is.null(basis_indices) ||
      nrow(basis_indices) < n_index_rows) {
    return(n_index_rows)
  }

  fixed_rows <- .fixed_index_rows(permutation_indices) &
    .fixed_index_rows(basis_indices[seq_len(n_index_rows), , drop = FALSE])
  randomized_rows <- which(!fixed_rows)

  if (length(randomized_rows) == 0L) {
    return(n_index_rows)
  }

  max(randomized_rows)
}

# Count rows that are not fixed under supplied precomputed indices.
.infer_precomputed_n_randomized <- function(permutation_indices,
                                           basis_indices = NULL) {
  n_index_rows <- nrow(permutation_indices)
  fixed_rows <- .fixed_index_rows(permutation_indices)
  if (!is.null(basis_indices) && nrow(basis_indices) >= n_index_rows) {
    fixed_rows <- fixed_rows &
      .fixed_index_rows(basis_indices[seq_len(n_index_rows), , drop = FALSE])
  }

  as.integer(sum(!fixed_rows))
}

# Identify rows that are fixed at their row position across all columns.
.fixed_index_rows <- function(index_matrix) {
  vapply(
    seq_len(nrow(index_matrix)),
    function(row) all(index_matrix[row, ] == row),
    logical(1L)
  )
}

.make_global_remainder_indices <- function(n_rand, n_original) {
  if (n_rand < n_original) {
    seq.int(n_rand + 1L, n_original)
  } else {
    integer(0L)
  }
}

.make_precomputed_block_index_matrix <- function(n_rand) {
  # Precomputed index matrices define the randomization directly; this matrix
  # preserves the row-count contract for downstream validation.
  matrix(seq_len(n_rand), ncol = 1L)
}

# Resolve generated or precomputed permutation and basis indices.
.construct_global_indices <- function(block_structure,
                                      n_perms,
                                      control,
                                      permutation_cache = NULL) {
  permutation_indices <- control$permutation_indices
  if (is.null(permutation_indices)) {
    permutation_indices <- .generate_permutation_indices(
      block_index_matrix = block_structure$block_index_matrix,
      n_perms = n_perms,
      algorithm = control$permutation_algorithm,
      n_remainder_indices = block_structure$n_remainder_indices,
      permutation_cache = permutation_cache
    )
  } else {
    permutation_indices <- .append_global_remainder_indices(
      index_matrix = permutation_indices,
      n_rand = block_structure$n_rand,
      n_remainder_indices = block_structure$n_remainder_indices,
      name = "permutation_indices"
    )
  }

  basis_indices <- control$basis_indices
  if (is.null(basis_indices)) {
    basis_indices <- .generate_basis_indices(
      block_index_matrix = block_structure$block_index_matrix,
      n_remainder_indices = block_structure$n_remainder_indices,
      permutation_cache = permutation_cache
    )
  } else {
    basis_indices <- .append_global_remainder_indices(
      index_matrix = basis_indices,
      n_rand = block_structure$n_rand,
      n_remainder_indices = block_structure$n_remainder_indices,
      name = "basis_indices"
    )
  }

  list(
    permutation_indices = permutation_indices,
    basis_indices = basis_indices,
    n_perms = ncol(permutation_indices)
  )
}

# Append fixed remainder rows to precomputed index matrices when the supplied
# matrices only cover the randomized prefix.
.append_global_remainder_indices <- function(index_matrix,
                                             n_rand,
                                             n_remainder_indices,
                                             name) {
  if (length(n_remainder_indices) == 0L) {
    return(index_matrix)
  }

  n_expected <- n_rand + length(n_remainder_indices)
  if (nrow(index_matrix) == n_expected) {
    return(index_matrix)
  }

  if (nrow(index_matrix) != n_rand) {
    .abort(
      "`", name, "` must have either `n_rand` rows or one row per observation.",
      call. = FALSE
    )
  }

  .append_remainder_indices(
    index_matrix = index_matrix,
    n_remainder_indices = n_remainder_indices
  )
}

# Assemble the global setup object consumed by parameter-level code.
.make_global_setup_object <- function(model_components,
                                      parameter,
                                      parameter_seed_ranks,
                                      design_summary,
                                      permutation_summary,
                                      canonical_ordering,
                                      global_summary,
                                      permutation_cache,
                                      block_config,
                                      n_blocks_requested,
                                      permutation_group,
                                      stratum_coupling) {
  list(
    y = model_components$y,
    X = model_components$X,
    Z = model_components$Z,
    Z_excluded = model_components$Z_excluded,
    coefficients = model_components$coefficients,
    model_frame = model_components$model_frame,
    term_labels = model_components$term_labels,
    is_iv = model_components$is_iv,
    endogenous = model_components$endogenous,
    exogenous = model_components$exogenous,
    parameter = parameter,
    parameter_seed_ranks = parameter_seed_ranks,
    n_original = design_summary$n_original,
    p2 = design_summary$p2,
    p2i = design_summary$p2i,
    n_blocks = design_summary$n_blocks,
    n_blocks_requested = n_blocks_requested,
    n_perms = permutation_summary$n_perms,
    n_perms_requested = design_summary$n_perms_requested,
    n_rand = permutation_summary$n_rand,
    n_randomized = permutation_summary$n_randomized,
    n_obs = permutation_summary$n_obs,
    n_remainder_indices = permutation_summary$n_remainder_indices,
    global_summary = global_summary,
    permutation_cache = permutation_cache,
    block_config = block_config,
    permutation_group = permutation_group,
    stratum_coupling = stratum_coupling,
    canonical_ordering = canonical_ordering
  )
}

# Row permutations preserve column marginals, so seed ranks can be computed
# before reordering the observations. Stratified IV fits use Z in the
# stratum-led row sort below, so their marginal sort needs only X.
.make_global_ordering <- function(model_components, block_config, enabled) {
  stratum_columns <- if (enabled) {
    .extract_block_config_stratum_columns(block_config)
  } else {
    character(0L)
  }
  design <- model_components$X
  if (enabled && length(stratum_columns) == 0L && model_components$is_iv) {
    design <- .iv_sort_design(design, model_components$Z)
  }
  columns <- .canonical_column_order_by_marginals(design, ncol(model_components$X))

  if (!enabled) {
    method <- "none"
    row_order <- seq_len(nrow(design))
  } else if (length(stratum_columns) > 0L) {
    # Substantive strata lead this sort. Abstract strata are positional.
    method <- "block-config stratified lexicographic"
    .check_global_canonical_stratum_columns(
      stratum_columns = stratum_columns,
      model_frame = model_components$model_frame
    )
    row_order <- .canonical_row_order_by_sort_frame(
      .make_global_stratified_canonical_sort_frame(model_components, stratum_columns)
    )
  } else {
    method <- "column-marginal lexicographic"
    row_order <- .canonical_row_order_by_sort_frame(
      as.data.frame(design[, columns$order, drop = FALSE])
    )
  }

  list(
    parameter_seed_ranks = columns$parameter_seed_ranks,
    canonical_ordering = list(
      applied = enabled,
      method = method,
      row_order = row_order,
      stratum_columns = stratum_columns
    )
  )
}

.extract_block_config_stratum_columns <- function(block_config) {
  if (is.null(block_config)) {
    return(character(0L))
  }

  config_list <- if (is.data.frame(block_config)) {
    list(block_config)
  } else if (is.list(block_config)) {
    block_config
  } else {
    return(character(0L))
  }

  stratum_columns <- character(0L)
  for (config in config_list) {
    if (!is.data.frame(config)) {
      next
    }
    stratum_columns <- c(
      stratum_columns,
      setdiff(names(config), c("n_blocks", "n_observations", "n_perms"))
    )
  }

  unique(stratum_columns)
}

.normalize_block_config_stratum_names <- function(block_config,
                                                  model_frame_names) {
  if (is.null(block_config)) {
    return(NULL)
  }

  if (is.data.frame(block_config)) {
    return(.normalize_block_config_data_frame_stratum_names(
      block_config = block_config,
      model_frame_names = model_frame_names
    ))
  }

  if (!is.list(block_config)) {
    return(block_config)
  }

  for (config_name in names(block_config)) {
    if (is.data.frame(block_config[[config_name]])) {
      normalized_config <- .normalize_block_config_data_frame_stratum_names(
        block_config = block_config[[config_name]],
        model_frame_names = model_frame_names
      )
      block_config[[config_name]] <- normalized_config
    }
  }

  block_config
}

.normalize_block_config_data_frame_stratum_names <- function(block_config,
                                                             model_frame_names) {
  stratum_cols <- setdiff(
    names(block_config),
    c("n_blocks", "n_observations", "n_perms")
  )
  if (length(stratum_cols) == 0L) {
    return(block_config)
  }

  normalized_cols <- vapply(
    stratum_cols,
    .normalize_block_config_stratum_name,
    character(1L),
    model_frame_names = model_frame_names
  )
  stratum_col_positions <- match(stratum_cols, names(block_config))
  names(block_config)[stratum_col_positions] <- normalized_cols

  block_config
}

.normalize_block_config_stratum_name <- function(stratum_col,
                                                 model_frame_names) {
  if (stratum_col %in% model_frame_names) {
    return(stratum_col)
  }

  syntactic_model_frame_names <- make.names(model_frame_names)
  matched_names <- model_frame_names[syntactic_model_frame_names == stratum_col]
  if (length(matched_names) == 1L) {
    return(matched_names)
  }

  stratum_col
}

.check_global_canonical_stratum_columns <- function(stratum_columns,
                                                    model_frame) {
  missing_columns <- setdiff(stratum_columns, names(model_frame))
  if (length(missing_columns) > 0L) {
    .abort(
      "`block_config` contains columns not found in the model frame: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.make_global_stratified_canonical_sort_frame <- function(model_components,
                                                         stratum_columns) {
  stratum_frame <- model_components$model_frame[
    ,
    stratum_columns,
    drop = FALSE
  ]

  design_frame <- .make_global_design_sort_frame(
    X = model_components$X,
    Z = if (isTRUE(model_components$is_iv)) model_components$Z else NULL,
    stratum_columns = stratum_columns
  )
  # Ordering must be measurable from the conditioned-on design, not outcome.
  # Complete design ties retain their original row order.
  cbind(stratum_frame, design_frame)
}

.make_global_design_sort_frame <- function(X,
                                           Z = NULL,
                                           stratum_columns = character(0L)) {
  # The model-frame strata already lead the sort. Compare instruments only
  # with regressors that remain in the design after removing these keys.
  without_strata <- function(x) {
    remove <- colnames(x) %in% stratum_columns
    if (!any(remove)) return(x)
    x[, !remove, drop = FALSE]
  }
  design <- without_strata(X)
  if (!is.null(Z)) {
    design <- .iv_sort_design(design, without_strata(Z))
  }

  design_frame <- as.data.frame(design)
  names(design_frame) <- paste0(
    ".exactt_design_", seq_along(design_frame), recycle0 = TRUE
  )
  design_frame
}

.canonical_row_order_by_sort_frame <- function(sort_frame) {
  if (!is.data.frame(sort_frame) || nrow(sort_frame) < 1L) {
    .abort("`sort_frame` must be a non-empty data.frame.", call. = FALSE)
  }

  as.integer(do.call(order, sort_frame))
}

# Bind only instruments that add a row sort key. A transformed regressor can
# break row ties even when ivreg omits it from Z_excluded.
.iv_sort_design <- function(X, Z) {
  if (ncol(Z) == 0L) return(X)
  if (ncol(X) == 0L) return(Z)

  shared <- .iv_shared_columns(X, Z)
  if (all(shared)) return(X)
  if (any(shared)) Z <- Z[, !shared, drop = FALSE]
  cbind(X, Z)
}

# Sums and evenly spaced observations only rule out candidates. A match
# requires exact equality in observation order, including unprobed rows.
.iv_shared_columns <- function(X, Z) {
  x_sums <- colSums(X)
  z_sums <- colSums(Z)
  probe <- round(seq.int(1L, nrow(X), length.out = min(16L, nrow(X))))

  vapply(seq_len(ncol(Z)), function(j) {
    candidates <- which(x_sums == z_sums[j])
    if (length(candidates) > 1L) {
      # Balanced indicators often have the same sum.
      for (row in probe) {
        candidates <- candidates[X[row, candidates] == Z[row, j]]
        if (length(candidates) <= 1L) break
      }
    }
    if (length(candidates) == 0L) return(FALSE)

    z <- Z[, j]
    for (i in candidates) {
      if (all(X[, i] == z)) return(TRUE)
    }
    FALSE
  }, logical(1L))
}

.canonical_column_order_by_marginals <- function(X, n_regressors = ncol(X)) {
  sorted_columns <- vapply(
    seq_len(ncol(X)),
    function(j) sort(X[, j]),
    numeric(nrow(X))
  )
  # Drop observation names and keep a matrix even for one observation.
  dim(sorted_columns) <- dim(X)
  signatures <- as.data.frame(t(sorted_columns))
  column_order <- as.integer(do.call(order, signatures))

  # Keep the full stable order for the row sort. Filter out appended IV
  # columns before counting distinct signatures so they never consume seeds.
  regressor_order <- column_order[column_order <= n_regressors]
  changed <- vapply(seq_len(n_regressors - 1L), function(i) {
    left <- regressor_order[i]
    right <- regressor_order[i + 1L]
    any(sorted_columns[, left] != sorted_columns[, right])
  }, logical(1L))
  ranks <- integer(n_regressors)
  ranks[regressor_order] <- cumsum(c(TRUE, changed))
  list(order = column_order, parameter_seed_ranks = ranks)
}

.apply_global_canonical_ordering <- function(model_components,
                                             canonical_ordering) {
  if (!isTRUE(canonical_ordering$applied)) {
    return(model_components)
  }

  row_order <- canonical_ordering$row_order
  model_components$y <- .subset_matrix_rows_preserving_attributes(
    model_components$y,
    row_order
  )
  model_components$X <- .subset_matrix_rows_preserving_attributes(
    model_components$X,
    row_order
  )
  model_components$Z <- .subset_matrix_rows_preserving_attributes(
    model_components$Z,
    row_order
  )
  if (!is.null(model_components$Z_excluded)) {
    model_components$Z_excluded <- .subset_matrix_rows_preserving_attributes(
      model_components$Z_excluded,
      row_order
    )
  }
  model_components$model_frame <- model_components$model_frame[
    row_order,
    ,
    drop = FALSE
  ]

  model_components
}

.subset_matrix_rows_preserving_attributes <- function(x, row_order) {
  x_attributes <- attributes(x)
  out <- x[row_order, , drop = FALSE]
  preserved_attributes <- setdiff(names(x_attributes), c("dim", "dimnames"))

  for (attribute_name in preserved_attributes) {
    attr(out, attribute_name) <- x_attributes[[attribute_name]]
  }

  out
}

#' Construct model matrices for OLS or IV formulas
#'
#' @param formula Valid linear or IV formula.
#' @param data Optional data frame used to evaluate the formula.
#'
#' @return A list containing `y`, `X`, `Z`, optional excluded instruments,
#'   named point estimates, model metadata, and IV flags.
#'
#' @details
#' The package fits linear and IV formulas using `ivreg`.
#' Downstream code assumes the returned matrices are numeric, finite, row
#' aligned, and have valid column names.
#'
#' @noRd
.construct_global_model_matrices <- function(formula, data) {
  ivreg_object <- tryCatch(
    suppressWarnings(
      ivreg::ivreg(
        formula = formula,
        data = data,
        model = TRUE,
        x = TRUE,
        y = TRUE
      )
    ),
    error = function(error) {
      .abort(
        "`formula` and optional `data` must define a valid linear or instrumental-variables model: ",
        conditionMessage(error),
        call. = FALSE
      )
    }
  )

  # ivreg fits with the model-frame offset but stores the original response.
  # Pass the adjusted response to all subsequent projections and permutations.
  response <- ivreg_object$y
  if (!is.null(ivreg_object$offset)) {
    response <- response - ivreg_object$offset
  }
  y <- .as_global_numeric_matrix(response, "outcome")
  X <- .as_global_numeric_matrix(ivreg_object$x$regressors, "regressor matrix")

  if (is.null(colnames(X))) {
    .abort("The regressor matrix must have column names.", call. = FALSE)
  }

  is_iv <- !is.null(ivreg_object$x$instruments)
  if (is_iv) {
    Z <- .as_global_numeric_matrix(
      ivreg_object$x$instruments,
      "instrument matrix"
    )

    if (is.null(colnames(Z))) {
      .abort("The instrument matrix must have column names.", call. = FALSE)
    }

    excluded_instrument_names <- .global_model_variable_names(
      ivreg_object$instruments
    )
    Z_excluded <- .as_global_numeric_matrix(
      ivreg_object$x$instruments[, excluded_instrument_names, drop = FALSE],
      "excluded instrument matrix"
    )
  } else {
    Z <- X
    Z_excluded <- NULL
  }

  regressor_qr <- .check_global_model_matrices(
    y = y,
    X = X,
    Z = Z,
    first_stage_rank = ivreg_object$rank1,
    second_stage_rank = ivreg_object$rank
  )

  # An OLS column retained by the setup QR can be aliased in ivreg's fit.
  coefficients <- if (!is_iv && ivreg_object$rank < ncol(X)) {
    qr.coef(regressor_qr, response)
  } else {
    stats::coef(ivreg_object)
  }

  list(
    y = y,
    X = X,
    Z = Z,
    Z_excluded = Z_excluded,
    coefficients = coefficients,
    model_frame = ivreg_object$model,
    term_labels = attr(ivreg_object$terms$regressors, "term.labels"),
    is_iv = is_iv,
    endogenous = .global_model_variable_names(ivreg_object$endogenous),
    exogenous = .global_model_variable_names(ivreg_object$exogenous)
  )
}

# Coerce model output to a finite numeric matrix.
.as_global_numeric_matrix <- function(x, name) {
  if (is.null(x)) {
    .abort("The ", name, " could not be constructed.", call. = FALSE)
  }

  if (!is.matrix(x)) {
    x <- matrix(x, ncol = 1L)
  }

  if (!is.numeric(x)) {
    .abort("The ", name, " must be numeric.", call. = FALSE)
  }

  if (nrow(x) < 1L || ncol(x) < 1L) {
    .abort("The ", name, " must be a non-empty matrix.", call. = FALSE)
  }

  if (anyNA(x) || any(!is.finite(x))) {
    .abort("The ", name, " must contain only finite, non-missing values.",
         call. = FALSE)
  }

  x
}

# Check row alignment and model ranks. Return the validated QR of X for OLS reuse.
.check_global_model_matrices <- function(y, X, Z, first_stage_rank, second_stage_rank) {
  if (nrow(y) != nrow(X)) {
    .abort("The outcome and regressor matrix must have the same number of rows.",
         call. = FALSE)
  }

  if (nrow(Z) != nrow(X)) {
    .abort("The instrument matrix must have the same number of rows as the regressor matrix.",
         call. = FALSE)
  }

  regressor_qr <- .design_qr(X)
  if (regressor_qr$rank < ncol(X)) {
    .abort("The regressor matrix must have full column rank.", call. = FALSE)
  }

  if (!is.null(first_stage_rank)) {
    .check_instrument_matrix_identification(X, Z, first_stage_rank, second_stage_rank)
  }

  invisible(regressor_qr)
}

# Enforce the rank conditions needed for IV coefficient estimates.
.check_instrument_matrix_identification <- function(X, Z, first_stage_rank, second_stage_rank) {
  if (ncol(Z) < ncol(X)) {
    .abort(
      "The instrument matrix must have at least as many columns as the regressor matrix.",
      call. = FALSE
    )
  }

  if (first_stage_rank < ncol(Z)) {
    .abort(
      "The instrument matrix must have full column rank.",
      call. = FALSE
    )
  }

  if (.design_qr(crossprod(Z, X))$rank < ncol(X)) {
    .abort(
      "`crossprod(Z, X)` must have full column rank for the IV model to be identified.",
      call. = FALSE
    )
  }

  if (second_stage_rank < ncol(X)) {
    .abort("The projected regressor matrix must have full column rank.", call. = FALSE)
  }

  invisible(TRUE)
}

# Extract variable names from ivreg metadata.
.global_model_variable_names <- function(x) {
  if (is.null(x)) {
    return(character(0L))
  }

  names(x)
}

# Detect intercept columns using model-matrix metadata when available.
.has_model_intercept <- function(X) {
  assign <- attr(X, "assign")
  if (!is.null(assign)) {
    return(any(assign == 0L))
  }

  "(Intercept)" %in% colnames(X)
}

# Choose the default block count from sample size and model dimension.
.resolve_global_n_blocks <- function(n_blocks, n_original, p2) {
  if (!is.null(n_blocks)) {
    .check_scalar_integer(n_blocks, "n_blocks", lower = 1L)
    return(as.integer(n_blocks))
  }

  p2_for_blocks <- max(p2, 1L)
  size_scale <- sqrt(p2_for_blocks)

  if (n_original < 400 * size_scale) {
    5L
  } else if (n_original < 1000 * size_scale) {
    6L
  } else if (n_original < 1850 * size_scale) {
    7L
  } else if (n_original < 3000 * size_scale) {
    8L
  } else if (n_original < 4500 * size_scale) {
    9L
  } else if (n_original < 6000 * size_scale) {
    10L
  } else {
    11L
  }
}

# Cap requested permutations by the number of block permutations.
.resolve_global_n_perms <- function(n_perms,
                                    n_blocks,
                                    permutation_indices = NULL) {
  if (!is.null(permutation_indices)) {
    return(as.integer(ncol(permutation_indices)))
  }

  possible_n_perms <- factorial(n_blocks)
  if (!is.finite(possible_n_perms) ||
      possible_n_perms > .Machine$integer.max) {
    .abort(
      "`factorial(n_blocks)` is too large to enumerate as permutation indices.",
      call. = FALSE
    )
  }
  possible_n_perms <- as.integer(possible_n_perms)

  if (is.null(n_perms)) {
    return(possible_n_perms)
  }

  .check_scalar_integer(n_perms, "n_perms", lower = 1L)
  min(as.integer(n_perms), possible_n_perms)
}

# Build a compact summary retained in fitted objects.
.make_global_summary <- function(parameter,
                                 n_original,
                                 n_rand,
                                 n_randomized,
                                 n_obs,
                                 n_remainder_indices,
                                 p2,
                                 p2i,
                                 n_instruments,
                                 is_iv,
                                 n_blocks,
                                 n_perms,
                                 permutation_group,
                                 stratum_coupling,
                                 canonical_ordering,
                                 control) {
  out <- list(
    n_original = n_original,
    n_rand = n_rand,
    n_randomized = n_randomized,
    n_obs = n_obs,
    n_remainder = length(n_remainder_indices),
    n_remainder_indices = n_remainder_indices,
    n_parameters = length(parameter),
    parameter = parameter,
    p2 = p2,
    p2i = p2i,
    n_instruments = n_instruments,
    is_iv = is_iv,
    n_blocks = n_blocks,
    n_perms = n_perms,
    permutation_group = permutation_group,
    requested_stratum_coupling = stratum_coupling,
    permutation_algorithm = control$permutation_algorithm,
    denominator = control$denominator,
    used_canonical_ordering = isTRUE(canonical_ordering$applied),
    canonical_ordering_method = canonical_ordering$method,
    used_precomputed_permutation_indices = !is.null(control$permutation_indices),
    used_precomputed_basis_indices = !is.null(control$basis_indices),
    used_precomputed_x1_annihilated = !is.null(control$x1_annihilated)
  )

  if (isTRUE(control$return_canonical_ordering)) {
    out$canonical_row_order <- canonical_ordering$row_order
  }

  out
}

# Resolve columns that should stay fixed across block permutations.
.resolve_nonpermuted_cols <- function(input_matrix,
                                      nonpermuted_terms = NULL,
                                      term_labels = NULL,
                                      include_intercept = TRUE) {
  assign <- attr(input_matrix, "assign")

  if (is.null(nonpermuted_terms)) {
    if (include_intercept && !is.null(assign)) {
      return(which(assign == 0L))
    }

    return(integer(0L))
  }

  if (is.null(assign)) {
    .abort("`input_matrix` must have an `assign` attribute.", call. = FALSE)
  }

  if (is.null(term_labels)) {
    .abort("`term_labels` must be supplied.", call. = FALSE)
  }

  missing_terms <- setdiff(nonpermuted_terms, term_labels)

  if (length(missing_terms) > 0L) {
    .abort(
      "Unknown terms in `nonpermuted_terms`: ",
      paste(missing_terms, collapse = ", "),
      call. = FALSE
    )
  }

  nonpermuted_term_ids <- match(nonpermuted_terms, term_labels)

  nonpermuted_cols <- which(assign %in% nonpermuted_term_ids)

  if (include_intercept) {
    nonpermuted_cols <- union(which(assign == 0L), nonpermuted_cols)
  }

  sort(nonpermuted_cols)
}
