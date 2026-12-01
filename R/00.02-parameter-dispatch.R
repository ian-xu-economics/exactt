# Run the requested coefficients against the shared fit. This module owns
# dispatch, worker lifetime, and parallel seeds, not statistical inference.

#' Compute results for all requested parameters
#'
#' @param global Global setup object from `.global_setup()`.
#' @param alpha Significance level.
#' @param alternative Alternative hypothesis.
#' @param studentize If `TRUE`, use a studentized statistic.
#' @param optimization Row-ordering method.
#' @param parallel Parameter-level parallel setting.
#' @param control Control object from `exactt_control()`.
#'
#' @return A named list of `"exactt_parameter"` objects. Attribute
#'   `"parameter_parallel"` records the parallel configuration used.
#'
#' @details
#' The same worker function is used for sequential and parallel execution. For
#' package-created clusters, required internal functions and data are exported
#' before `parallel::parLapply()` runs.
#'
#' @noRd
.compute_parameter_results <- function(global,
                                       alpha,
                                       alternative,
                                       studentize,
                                       optimization,
                                       parallel,
                                       control) {
  parameter <- global$parameter
  .check_exactt_parallel_layers(
    parallel = parallel,
    n_parameters = length(parameter),
    optimization = optimization,
    control = control
  )
  parallel_type <- control$parallel_type
  if (is.null(parallel_type)) {
    parallel_type <- "auto"
  }
  parallel_config <- .resolve_exactt_parameter_parallel(
    parallel = parallel,
    n_parameters = length(parameter),
    parallel_type = parallel_type
  )

  if (!parallel_config$enabled) {
    results <- lapply(parameter, function(current_parameter) {
      .single_parameter(
        global = global,
        parameter = current_parameter,
        alpha = alpha,
        alternative = alternative,
        studentize = studentize,
        optimization = optimization,
        control = control
      )
    })
    names(results) <- parameter
    attr(results, "parameter_parallel") <- parallel_config$summary
    return(results)
  }

  cluster <- parallel_config$cluster
  if (isTRUE(parallel_config$stop_cluster)) {
    on.exit(parallel::stopCluster(cluster), add = TRUE)
  }
  worker <- .make_exactt_parameter_parallel_worker(
    global = global,
    alpha = alpha,
    alternative = alternative,
    studentize = studentize,
    optimization = optimization,
    control = control
  )

  # Assign randomness to parameters, not worker scheduling. Serial execution
  # retains its existing RNG sequence; parallel runs use these master-drawn
  # seeds with the master's RNG kinds, independently of cluster size/type.
  parameter_seeds <- sample.int(.Machine$integer.max, length(parameter))
  rng_kind <- RNGkind()
  seeded_worker <- function(index, parameter, seeds, rng_kind, worker) {
    old_kind <- RNGkind()
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    old_seed <- if (had_seed) get(".Random.seed", envir = globalenv()) else NULL
    on.exit({
      do.call(RNGkind, as.list(old_kind))
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = globalenv())
      } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
        rm(".Random.seed", envir = globalenv())
      }
    }, add = TRUE)
    do.call(RNGkind, as.list(rng_kind))
    set.seed(seeds[[index]])
    worker(parameter[[index]])
  }
  environment(seeded_worker) <- baseenv()
  results <- parallel::parLapply(
    cluster, seq_along(parameter), seeded_worker,
    parameter = parameter, seeds = parameter_seeds,
    rng_kind = rng_kind, worker = worker
  )
  names(results) <- parameter
  attr(results, "parameter_parallel") <- parallel_config$summary
  results
}

# Resolve the parameter-level parallel plan.
.resolve_exactt_parameter_parallel <- function(parallel,
                                                n_parameters,
                                                parallel_type = "auto") {
  if (n_parameters <= 1L || identical(parallel, FALSE)) {
    return(.make_parameter_parallel_config(
      enabled = FALSE,
      requested = parallel,
      n_workers = 1L,
      cluster_type = "none",
      cluster = NULL,
      stop_cluster = FALSE
    ))
  }

  if (inherits(parallel, "cluster")) {
    return(.make_parameter_parallel_config(
      enabled = TRUE,
      requested = "cluster",
      n_workers = length(parallel),
      cluster_type = "user-supplied",
      cluster = parallel,
      stop_cluster = FALSE
    ))
  }

  n_workers <- .resolve_exactt_parameter_worker_count(
    parallel = parallel,
    n_parameters = n_parameters
  )
  if (n_workers <= 1L) {
    return(.make_parameter_parallel_config(
      enabled = FALSE,
      requested = parallel,
      n_workers = 1L,
      cluster_type = "none",
      cluster = NULL,
      stop_cluster = FALSE
    ))
  }

  cluster_type <- .resolve_exactt_parallel_cluster_type(parallel_type)
  cluster <- parallel::makeCluster(n_workers, type = cluster_type)
  .make_parameter_parallel_config(
    enabled = TRUE,
    requested = parallel,
    n_workers = n_workers,
    cluster_type = cluster_type,
    cluster = cluster,
    stop_cluster = TRUE
  )
}

# Bound the worker count by the number of parameters.
.resolve_exactt_parameter_worker_count <- function(parallel, n_parameters) {
  if (identical(parallel, TRUE)) {
    detected_cores <- parallel::detectCores(logical = TRUE)
    if (is.na(detected_cores) || detected_cores < 1L) {
      return(1L)
    }

    return(min(as.integer(detected_cores), n_parameters))
  }

  min(as.integer(parallel), n_parameters)
}

# Resolve platform-safe cluster type.
.resolve_exactt_parallel_cluster_type <- function(parallel_type) {
  parallel_type <- match.arg(parallel_type, c("auto", "PSOCK", "FORK"))

  if (parallel_type == "auto") {
    if (.Platform$OS.type == "windows") {
      return("PSOCK")
    }

    return("FORK")
  }

  if (parallel_type == "FORK" && .Platform$OS.type == "windows") {
    .abort("`parallel_type = \"FORK\"` is not available on Windows.",
         call. = FALSE)
  }

  parallel_type
}

# Store both operational cluster state and fitted-object summary fields.
.make_parameter_parallel_config <- function(enabled,
                                            requested,
                                            n_workers,
                                            cluster_type,
                                            cluster,
                                            stop_cluster) {
  list(
    enabled = enabled,
    cluster = cluster,
    stop_cluster = stop_cluster,
    summary = list(
      enabled = enabled,
      requested = requested,
      n_workers = as.integer(n_workers),
      type = cluster_type
    )
  )
}

# Reject nested parameter-level and GA-level parallelism.
.check_exactt_parallel_layers <- function(parallel,
                                           n_parameters,
                                           optimization,
                                           control) {
  if (n_parameters <= 1L ||
      identical(parallel, FALSE) ||
      identical(optimization, "none") ||
      !.optimization_params_use_parallel(control$optimization_params)) {
    return(invisible(TRUE))
  }

  .abort(
    paste(
      "Parameter-level `parallel` cannot be used together with",
      "`control$optimization_params$parallel`.",
      "Choose one parallel layer to avoid nested parallel workers."
    ),
    call. = FALSE
  )
}

# Detect whether GA options request their own parallel layer.
.optimization_params_use_parallel <- function(optimization_params) {
  if (is.null(optimization_params) ||
      !("parallel" %in% names(optimization_params))) {
    return(FALSE)
  }

  !.is_serial_ordering_optimization_parallel(optimization_params$parallel)
}

# Create a self-contained worker for parameter-level parallel execution.
.make_exactt_parameter_parallel_worker <- function(global,
                                                   alpha,
                                                   alternative,
                                                   studentize,
                                                   optimization,
                                                   control) {
  worker_env <- .make_exactt_parameter_worker_environment()
  worker_env$global <- global
  worker_env$alpha <- alpha
  worker_env$alternative <- alternative
  worker_env$studentize <- studentize
  worker_env$optimization <- optimization
  worker_env$control <- control

  worker <- function(current_parameter) {
    .single_parameter(
      global = global,
      parameter = current_parameter,
      alpha = alpha,
      alternative = alternative,
      studentize = studentize,
      optimization = optimization,
      control = control
    )
  }
  environment(worker) <- worker_env
  worker
}

# Copy internal functions into a private environment for PSOCK workers.
.make_exactt_parameter_worker_environment <- function() {
  namespace <- environment(.single_parameter)
  worker_env <- new.env(parent = baseenv())
  worker_env$.native_backend_state <- new.env(parent = emptyenv())
  worker_env$.native_backend_state$mode <- "auto"
  worker_env$.native_backend_state$available <- NULL
  worker_env$.native_backend_state$worker <- TRUE
  worker_env$.native_backend_state$initialized <- FALSE
  dlls <- getLoadedDLLs()
  worker_env$.native_backend_state$dll_path <- if ("exactt" %in% names(dlls)) {
    dlls[["exactt"]][["path"]]
  } else NULL
  object_names <- ls(envir = namespace, all.names = TRUE)
  function_names <- object_names[
    startsWith(object_names, ".") &
      vapply(
        object_names,
        function(object_name) {
          is.function(get(object_name, envir = namespace))
        },
        logical(1L)
      )
  ]

  for (function_name in function_names) {
    object <- get(function_name, envir = namespace)
    if (!is.primitive(object)) {
      environment(object) <- worker_env
    }
    assign(function_name, object, envir = worker_env)
  }

  worker_env
}
