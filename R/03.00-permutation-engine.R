# Resolve the randomization plan for one coefficient, including the actions
# used for inference and the separate indices used for the nuisance basis.

# Resolve and construct the row-level permutation objects for one parameter.
.resolve_single_parameter_permutation_structure <- function(global,
                                                            parameter,
                                                            control) {
  if (length(global$stratum_coupling) > 1L) {
    global$stratum_coupling <- global$stratum_coupling[[parameter]]
  }
  if (!is.null(control$permutation_indices)) {
    result <- .resolve_precomputed_single_parameter_permutation_structure(
      global = global,
      parameter = parameter,
      control = control
    )
    if (!is.null(global$block_config)) {
      config <- .resolve_single_parameter_block_config(global, parameter)
      if (isTRUE(config$preserve_ordering_membership) && length(config$strata) > 1L) {
        result$ordering_stratum_row_indices <- lapply(config$strata, `[[`, "row_index")
      }
    }
    return(result)
  }

  block_config <- .resolve_single_parameter_block_config(
    global = global,
    parameter = parameter
  )
  if (global$permutation_group == "cyclic") {
    return(.resolve_cyclic_single_parameter_permutation_structure(
      global = global,
      parameter = parameter,
      block_config = block_config
    ))
  }
  strata <- block_config$strata
  is_stratified <- length(strata) > 1L
  requested_stratum_coupling <- global$stratum_coupling
  effective_stratum_coupling <- if (is_stratified) {
    requested_stratum_coupling
  } else {
    "unstratified"
  }
  common_n_blocks <- if (effective_stratum_coupling == "synchronized") {
    .validate_synchronized_strata(strata)
  } else {
    NULL
  }
  stratum_structures <- lapply(
    strata,
    .construct_stratum_permutation_structure,
    permutation_cache = global$permutation_cache,
    algorithm = control$permutation_algorithm,
    synchronized = effective_stratum_coupling == "synchronized"
  )
  stitched <- .sample_and_stitch_stratum_indices(
    strata = strata,
    stratum_structures = stratum_structures,
    stratum_coupling = effective_stratum_coupling,
    n_perms = global$n_perms_requested,
    n_obs = global$n_original
  )
  stratum_structures <- stitched$stratum_structures
  stitched_permutations <- stitched$permutations
  basis_indices <- stitched$basis_indices
  stratum_summary <- .make_stratum_permutation_summary(
    parameter = parameter,
    stratum_structures = stratum_structures
  )
  stratum_summary <- .add_stratum_count_summary(stratum_summary, stratum_structures)
  stratum_summary$stratum_type <- block_config$stratum_type
  remainder_indices <- sort(unlist(
    lapply(stratum_structures, function(stratum) {
      stratum$n_remainder_indices
    }),
    use.names = FALSE
  ))
  .check_fixed_remainder_indices(
    index_matrix = stitched_permutations$permutation_indices,
    remainder_indices = remainder_indices,
    name = "permutation_indices"
  )
  .check_fixed_remainder_indices(
    index_matrix = basis_indices,
    remainder_indices = remainder_indices,
    name = "basis_indices"
  )

  list(
    parameter = parameter,
    block_config = block_config$config,
    stratum_summary = stratum_summary,
    stratum_structures =
      .summarize_stratum_permutation_structures(stratum_structures),
    stratum_row_indices = lapply(
      stratum_structures,
      function(stratum) stratum$row_index
    ),
    ordering_stratum_row_indices = if (
      is_stratified && isTRUE(block_config$preserve_ordering_membership)
    ) {
      lapply(stratum_structures, function(stratum) stratum$row_index)
    } else {
      NULL
    },
    is_stratified = is_stratified,
    stratum_type = block_config$stratum_type,
    permutation_group = "non_overlapping",
    requested_stratum_coupling = requested_stratum_coupling,
    effective_stratum_coupling = effective_stratum_coupling,
    permutation_algorithm = control$permutation_algorithm,
    n_blocks = stratum_summary$n_blocks,
    n_perms = stitched_permutations$n_perms,
    total_n_perms = stitched_permutations$total_n_perms,
    common_n_blocks = common_n_blocks,
    combined_block_size = if (
      effective_stratum_coupling == "synchronized"
    ) {
      as.integer(sum(stratum_summary$block_size))
    } else {
      NULL
    },
    n_rand = sum(stratum_summary$n_rand),
    n_randomized = sum(stratum_summary$n_randomized),
    n_obs = nrow(stitched_permutations$permutation_indices),
    n_remainder_indices = remainder_indices,
    block_index_matrix = if (length(stratum_structures) == 1L) {
      stratum_structures[[1L]]$block_index_matrix
    } else {
      NULL
    },
    permutation_indices = stitched_permutations$permutation_indices,
    basis_indices = basis_indices
  )
}

# Resolve the whole-block cyclic group for one tested parameter.
.resolve_cyclic_single_parameter_permutation_structure <- function(
    global,
    parameter,
    block_config
) {
  parameter_index <- match(parameter, colnames(global$X))
  X1 <- global$X[, parameter_index, drop = FALSE]
  cyclic <- .construct_cyclic_permutation_structure(
    X1 = X1,
    strata = block_config$strata,
    stratum_coupling = global$stratum_coupling,
    n_perms = global$n_perms_requested,
    n_obs = global$n_original
  )
  stratum_summary <- .make_stratum_permutation_summary(
    parameter = parameter,
    stratum_structures = cyclic$stratum_structures
  )
  stratum_summary <- .add_stratum_count_summary(
    stratum_summary, cyclic$stratum_structures
  )
  stratum_summary$stratum_type <- block_config$stratum_type
  is_stratified <- length(cyclic$stratum_structures) > 1L
  stratum_row_indices <- lapply(cyclic$stratum_structures, `[[`, "row_index")

  list(
    parameter = parameter,
    block_config = block_config$config,
    stratum_summary = stratum_summary,
    stratum_structures = .summarize_stratum_permutation_structures(
      cyclic$stratum_structures
    ),
    stratum_row_indices = stratum_row_indices,
    ordering_stratum_row_indices = if (
      is_stratified && isTRUE(block_config$preserve_ordering_membership)
    ) {
      stratum_row_indices
    } else {
      NULL
    },
    is_stratified = is_stratified,
    stratum_type = block_config$stratum_type,
    permutation_group = "cyclic",
    requested_stratum_coupling = global$stratum_coupling,
    effective_stratum_coupling =
      cyclic$effective_stratum_coupling,
    permutation_algorithm = "cyclic_block_shift",
    n_blocks = stratum_summary$n_blocks,
    n_perms = cyclic$n_perms,
    total_n_perms = cyclic$total_n_perms,
    n_cyclic_shifts = cyclic$n_cyclic_shifts,
    common_n_blocks = cyclic$common_n_blocks,
    combined_block_size = if (
      identical(cyclic$effective_stratum_coupling, "synchronized")
    ) {
      as.integer(sum(stratum_summary$block_size))
    } else {
      NULL
    },
    n_rand = as.integer(sum(stratum_summary$n_rand)),
    n_randomized = as.integer(sum(stratum_summary$n_randomized)),
    n_obs = global$n_original,
    n_remainder_indices = cyclic$n_remainder_indices,
    block_index_matrix = if (
      length(cyclic$stratum_structures) == 1L
    ) {
      cyclic$stratum_structures[[1L]]$block_index_matrix
    } else {
      NULL
    },
    permutation_indices = cyclic$permutation_indices,
    basis_indices = cyclic$basis_indices,
    level_values = cyclic$level_values
  )
}

# Construct the parameter-level whole-block cyclic permutation structure.
.construct_cyclic_permutation_structure <- function(
    X1,
    strata,
    stratum_coupling,
    n_perms,
    n_obs
) {
  level_values <- .cyclic_tested_covariate_values(X1)

  is_stratified <- length(strata) > 1L
  effective_stratum_coupling <- if (is_stratified) {
    stratum_coupling
  } else {
    "unstratified"
  }
  common_n_blocks <- if (effective_stratum_coupling == "synchronized") {
    .validate_synchronized_strata(strata)
  } else {
    NULL
  }
  stratum_structures <- lapply(strata, .construct_cyclic_stratum_permutation_structure)
  stitched <- .sample_and_stitch_stratum_indices(
    strata = strata,
    stratum_structures = stratum_structures,
    stratum_coupling = effective_stratum_coupling,
    n_perms = n_perms,
    n_obs = n_obs
  )
  stratum_structures <- stitched$stratum_structures
  stitched_permutations <- stitched$permutations
  basis_indices <- stitched$basis_indices
  remainder_indices <- sort(as.integer(unlist(
    lapply(stratum_structures, `[[`, "n_remainder_indices"),
    use.names = FALSE
  )))
  .check_fixed_remainder_indices(
    index_matrix = stitched_permutations$permutation_indices,
    remainder_indices = remainder_indices,
    name = "permutation_indices"
  )
  .check_fixed_remainder_indices(
    index_matrix = basis_indices,
    remainder_indices = remainder_indices,
    name = "basis_indices"
  )

  list(
    level_values = level_values,
    stratum_structures = stratum_structures,
    effective_stratum_coupling = effective_stratum_coupling,
    common_n_blocks = common_n_blocks,
    n_perms = stitched_permutations$n_perms,
    total_n_perms = stitched_permutations$total_n_perms,
    n_cyclic_shifts = vapply(
      stratum_structures,
      `[[`,
      integer(1L),
      "n_cyclic_shifts"
    ),
    permutation_indices = stitched_permutations$permutation_indices,
    basis_indices = basis_indices,
    n_remainder_indices = remainder_indices
  )
}

# Sample local actions and combine action and basis indices for either method.
.sample_and_stitch_stratum_indices <- function(
    strata, stratum_structures, stratum_coupling, n_perms, n_obs
) {
  sampling <- .sample_stratum_permutation_matrices(
    strata = strata,
    stratum_structures = stratum_structures,
    stratum_coupling = stratum_coupling,
    n_perms = n_perms,
    n_obs = n_obs
  )
  stratum_structures <- sampling$stratum_structures
  stratum_permutation_indices <- lapply(
    stratum_structures,
    `[[`,
    "permutation_indices"
  )
  stratum_basis_indices <- lapply(
    stratum_structures,
    `[[`,
    "basis_indices"
  )
  stitched_permutations <- if (
    stratum_coupling == "synchronized"
  ) {
    .stitch_synchronized_stratum_permutation_indices(
      stratum_permutation_indices = stratum_permutation_indices,
      n_obs = n_obs,
      n_perms = sampling$n_perms
    )
  } else {
    .stitch_unsynchronized_stratum_permutation_indices(
      stratum_permutation_indices = stratum_permutation_indices,
      n_obs = n_obs,
      n_perms = sampling$n_perms
    )
  }
  if (!is.null(sampling$total_n_perms)) {
    stitched_permutations$total_n_perms <- sampling$total_n_perms
  }
  basis_indices <- if (stratum_coupling == "synchronized") {
    .stitch_synchronized_stratum_basis_indices(
      stratum_basis_indices = stratum_basis_indices,
      n_obs = n_obs
    )
  } else {
    .stitch_unsynchronized_stratum_basis_indices(
      stratum_basis_indices = stratum_basis_indices,
      n_obs = n_obs
    )
  }
  list(
    stratum_structures = stratum_structures,
    permutations = stitched_permutations,
    basis_indices = basis_indices
  )
}

# Preserve legacy precomputed permutation matrices as a whole-sample structure.
.resolve_precomputed_single_parameter_permutation_structure <- function(global,
                                                                        parameter,
                                                                        control) {
  block_structure <- .construct_global_block_structure(
    n_original = global$n_original,
    n_blocks = global$n_blocks,
    permutation_indices = control$permutation_indices,
    basis_indices = control$basis_indices
  )
  indices <- .construct_global_indices(
    block_structure = block_structure,
    n_perms = global$n_perms,
    control = control,
    permutation_cache = global$permutation_cache
  )
  block_config <- data.frame(
    parameter = parameter,
    stratum = ".precomputed",
    n_observations = nrow(indices$permutation_indices),
    n_blocks = ncol(block_structure$block_index_matrix),
    stringsAsFactors = FALSE
  )

  list(
    parameter = parameter,
    block_config = block_config,
    stratum_row_indices = list(seq_len(nrow(indices$permutation_indices))),
    ordering_stratum_row_indices = NULL,
    stratum_structures = list(list(
      stratum = ".precomputed",
      row_index = seq_len(nrow(indices$permutation_indices)),
      n_blocks = ncol(block_structure$block_index_matrix),
      block_size = nrow(block_structure$block_index_matrix),
      n_rand = block_structure$n_rand,
      n_randomized = block_structure$n_randomized,
      n_remainder = length(block_structure$n_remainder_indices),
      n_remainder_indices = block_structure$n_remainder_indices
    )),
    stratum_summary = data.frame(
      parameter = parameter,
      stratum = ".precomputed",
      n_observations = nrow(indices$permutation_indices),
      n_blocks = ncol(block_structure$block_index_matrix),
      block_size = nrow(block_structure$block_index_matrix),
      n_rand = block_structure$n_rand,
      n_randomized = block_structure$n_randomized,
      n_remainder = length(block_structure$n_remainder_indices),
      stringsAsFactors = FALSE
    ),
    is_stratified = FALSE,
    stratum_type = "precomputed",
    permutation_group = "precomputed",
    requested_stratum_coupling = global$stratum_coupling,
    effective_stratum_coupling = "precomputed",
    permutation_algorithm = control$permutation_algorithm,
    n_blocks = ncol(block_structure$block_index_matrix),
    n_perms = indices$n_perms,
    total_n_perms = indices$n_perms,
    common_n_blocks = NULL,
    combined_block_size = NULL,
    n_rand = block_structure$n_rand,
    n_randomized = block_structure$n_randomized,
    n_obs = nrow(indices$permutation_indices),
    n_remainder_indices = block_structure$n_remainder_indices,
    block_index_matrix = block_structure$block_index_matrix,
    permutation_indices = indices$permutation_indices,
    basis_indices = indices$basis_indices
  )
}

# Resolve the current whole-sample or user-supplied strata for one parameter.
.resolve_single_parameter_block_config_base <- function(global, parameter) {
  block_config <- global$block_config
  if (is.null(block_config)) {
    return(.make_single_parameter_default_block_config(global, parameter))
  }

  if (is.list(block_config) && !is.data.frame(block_config)) {
    if (!(parameter %in% names(block_config))) {
      .abort(
        "`block_config` must contain a data.frame named for each requested parameter.",
        call. = FALSE
      )
    }
    block_config <- block_config[[parameter]]
  }

  .make_single_parameter_block_config_from_data_frame(
    global = global,
    parameter = parameter,
    block_config = block_config
  )
}

.make_single_parameter_default_block_config <- function(global, parameter) {
  config <- data.frame(
    parameter = parameter,
    stratum = ".all",
    n_blocks = global$n_blocks,
    stringsAsFactors = FALSE
  )

  list(
    config = config,
    strata = list(list(
      stratum = ".all",
      row_index = seq_len(global$n_original),
      n_blocks = global$n_blocks
    )),
    stratum_type = "whole_sample",
    preserve_ordering_membership = FALSE
  )
}

.make_single_parameter_block_config_from_data_frame <- function(global,
                                                               parameter,
                                                               block_config) {
  if (!is.data.frame(block_config)) {
    .abort("`block_config` must be a data.frame.", call. = FALSE)
  }
  if (!("n_blocks" %in% names(block_config))) {
    .abort("`block_config` must contain a column named `n_blocks`.",
         call. = FALSE)
  }
  if (nrow(block_config) < 1L) {
    .abort("`block_config` must contain at least one stratum row.",
         call. = FALSE)
  }

  if ("n_observations" %in% names(block_config)) {
    return(.make_single_parameter_abstract_block_config(
      global = global,
      parameter = parameter,
      block_config = block_config
    ))
  }

  stratum_cols <- setdiff(names(block_config), c("n_blocks", "n_perms"))
  if (length(stratum_cols) == 0L) {
    if (nrow(block_config) != 1L) {
      .abort(
        "A whole-sample `block_config` must contain exactly one row.",
        call. = FALSE
      )
    }

    n_blocks <- .as_block_config_n_blocks(block_config$n_blocks[[1L]])
    config <- data.frame(
      parameter = parameter,
      stratum = ".all",
      n_blocks = n_blocks,
      stringsAsFactors = FALSE
    )

    return(list(
      config = config,
      strata = list(list(
        stratum = ".all",
        row_index = seq_len(global$n_original),
        n_blocks = n_blocks
      )),
      stratum_type = "whole_sample",
      preserve_ordering_membership = FALSE
    ))
  }

  missing_cols <- setdiff(stratum_cols, names(global$model_frame))
  if (length(missing_cols) > 0L) {
    .abort(
      "`block_config` contains columns not found in the model frame: ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }

  coverage <- integer(global$n_original)
  strata <- vector("list", nrow(block_config))
  stratum_names <- character(nrow(block_config))
  for (config_row in seq_len(nrow(block_config))) {
    row_match <- rep(TRUE, global$n_original)
    for (stratum_col in stratum_cols) {
      row_match <- row_match &
        global$model_frame[[stratum_col]] == block_config[[stratum_col]][[config_row]]
    }
    row_index <- which(row_match)
    if (length(row_index) == 0L) {
      .abort("Each `block_config` row must match at least one observation.",
           call. = FALSE)
    }

    coverage[row_index] <- coverage[row_index] + 1L
    stratum_names[[config_row]] <- paste(
      paste(stratum_cols, block_config[config_row, stratum_cols, drop = TRUE],
            sep = "=", recycle0 = TRUE),
      collapse = ","
    )
    strata[[config_row]] <- list(
      stratum = stratum_names[[config_row]],
      row_index = row_index,
      n_blocks = .as_block_config_n_blocks(block_config$n_blocks[[config_row]])
    )
  }

  if (any(coverage == 0L)) {
    .abort("`block_config` must include every observed stratum.", call. = FALSE)
  }
  if (any(coverage > 1L)) {
    .abort("`block_config` strata must not overlap.", call. = FALSE)
  }

  config <- block_config
  config$parameter <- parameter
  config$stratum <- stratum_names
  config <- config[, c("parameter", "stratum", names(block_config)), drop = FALSE]

  list(
    config = config,
    strata = strata,
    stratum_type = "substantive",
    preserve_ordering_membership = TRUE
  )
}

# Resolve abstract strata as consecutive positions after canonical ordering.
.make_single_parameter_abstract_block_config <- function(global,
                                                         parameter,
                                                         block_config) {
  n_observations <- as.integer(block_config$n_observations)
  if (sum(as.double(n_observations)) != global$n_original) {
    .abort(
      "Abstract `block_config$n_observations` must sum to the fitted sample size ",
      "(", global$n_original, ").",
      call. = FALSE
    )
  }

  n_blocks <- vapply(
    block_config$n_blocks,
    .as_block_config_n_blocks,
    integer(1L)
  )
  allow_synchronized_remainder_strata <-
    identical(global$stratum_coupling, "synchronized") &&
    length(n_observations) > 1L
  if (any(n_blocks > n_observations) &&
      !allow_synchronized_remainder_strata) {
    .abort(
      "Each abstract stratum's `n_blocks` must be less than or equal to ",
      "its `n_observations`.",
      call. = FALSE
    )
  }

  stratum_names <- paste0(".abstract_", seq_along(n_observations))
  stratum_ends <- cumsum(n_observations)
  stratum_starts <- c(1L, utils::head(stratum_ends, -1L) + 1L)
  strata <- lapply(seq_along(n_observations), function(stratum_index) {
    list(
      stratum = stratum_names[[stratum_index]],
      row_index = seq.int(
        stratum_starts[[stratum_index]],
        stratum_ends[[stratum_index]]
      ),
      n_blocks = n_blocks[[stratum_index]]
    )
  })

  config <- block_config
  config$parameter <- parameter
  config$stratum <- stratum_names
  config <- config[, c("parameter", "stratum", names(block_config)), drop = FALSE]

  list(
    config = config,
    strata = strata,
    stratum_type = "abstract",
    preserve_ordering_membership = FALSE
  )
}

.as_block_config_n_blocks <- function(n_blocks) {
  .check_scalar_integer(n_blocks, "n_blocks", lower = 1L)
  as.integer(n_blocks)
}

# Synchronized strata share one block-label permutation, so their block counts
# must agree even though their block sizes and fixed remainders may differ.
.validate_synchronized_strata <- function(strata) {
  n_blocks <- vapply(
    strata,
    function(stratum) as.integer(stratum$n_blocks),
    integer(1L)
  )
  if (length(unique(n_blocks)) != 1L) {
    .abort(
      paste(
        "All strata must have the same `n_blocks` when",
        "`stratum_coupling = \"synchronized\"`."
      ),
      call. = FALSE
    )
  }

  n_blocks[[1L]]
}

# Build the compact parameter-level permutation structure stored in diagnostics.
.make_single_parameter_permutation_structure_summary <- function(
    permutation_structure,
    return_permutation_matrices = FALSE
) {
  out <- list(
    parameter = permutation_structure$parameter,
    block_config = permutation_structure$block_config,
    stratum_summary = permutation_structure$stratum_summary,
    strata = permutation_structure$stratum_structures,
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
    n_blocks = permutation_structure$n_blocks,
    n_perms = permutation_structure$n_perms,
    total_n_perms = permutation_structure$total_n_perms,
    common_n_blocks = permutation_structure$common_n_blocks,
    combined_block_size = permutation_structure$combined_block_size,
    n_rand = permutation_structure$n_rand,
    n_randomized = permutation_structure$n_randomized,
    n_obs = permutation_structure$n_obs,
    n_remainder_indices = permutation_structure$n_remainder_indices
  )

  if (isTRUE(return_permutation_matrices)) {
    out$permutation_indices <- permutation_structure$permutation_indices
    out$basis_indices <- permutation_structure$basis_indices
  }

  if (identical(permutation_structure$permutation_group, "cyclic")) {
    out$level_values <- permutation_structure$level_values
    out$n_cyclic_shifts <- permutation_structure$n_cyclic_shifts
  }
  out
}

# Resolve ordinary/abstract strata first; count metadata never defines a stratum.
.resolve_single_parameter_block_config <- function(global, parameter) {
  result <- .resolve_single_parameter_block_config_base(global, parameter)
  config <- global$block_config
  if (is.null(config)) return(result)
  if (!is.data.frame(config)) config <- config[[parameter]]
  if (!("n_perms" %in% names(config))) return(result)
  .validate_exactt_block_config_data_frame(config)
  if (!is.null(global$n_perms_requested)) {
    .abort("Use either `block_config$n_perms` or `control$n_perms`, not both.",
           call. = FALSE)
  }
  counts <- as.integer(config$n_perms)
  result$config$n_perms <- counts
  for (i in seq_along(result$strata)) result$strata[[i]]$n_perms <- counts[[i]]
  result
}

# Summarize resolved strata in a table suitable for diagnostics.
.make_stratum_permutation_summary <- function(parameter, stratum_structures) {
  do.call(
    rbind,
    lapply(stratum_structures, function(stratum) {
      out <- data.frame(
        parameter = parameter,
        stratum = stratum$stratum,
        n_observations = length(stratum$row_index),
        n_blocks = stratum$n_blocks,
        block_size = stratum$block_size,
        n_rand = stratum$n_rand,
        n_randomized = stratum$n_randomized,
        n_remainder = length(stratum$n_remainder_indices),
        stringsAsFactors = FALSE
      )
      out$n_cyclic_shifts <- stratum$n_cyclic_shifts
      out
    })
  )
}

# Keep diagnostics compact by omitting local permutation matrices.
.summarize_stratum_permutation_structures <- function(stratum_structures) {
  lapply(stratum_structures, function(stratum) {
    out <- list(
      stratum = stratum$stratum,
      row_index = stratum$row_index,
      n_blocks = stratum$n_blocks,
      block_size = stratum$block_size,
      n_rand = stratum$n_rand,
      n_randomized = stratum$n_randomized,
      n_remainder = length(stratum$n_remainder_indices),
      n_remainder_indices = stratum$n_remainder_indices
    )
    out$n_cyclic_shifts <- stratum$n_cyclic_shifts
    out
  })
}

.add_stratum_count_summary <- function(summary, stratum_structures) {
  if (!all(vapply(stratum_structures, function(x) !is.null(x$n_perms), logical(1L)))) {
    return(summary)
  }
  summary$n_perms_requested <- vapply(stratum_structures, `[[`, integer(1L), "n_perms_requested")
  summary$n_perms <- vapply(stratum_structures, `[[`, integer(1L), "n_perms")
  summary$total_n_perms <- vapply(stratum_structures, function(x) as.double(x$total_n_perms), numeric(1L))
  summary
}
