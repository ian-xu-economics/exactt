#' Evaluate randomization statistics
#'
#' `randomization_distribution()` evaluates the observed and randomized test
#' statistics from a fitted [exactt()] object at selected null values.
#'
#' @param object An object returned by [exactt()].
#' @param beta0 Numeric vector of null values.
#' @param variables Optional parameter names or positions. If `NULL`, all
#'   fitted parameters are used.
#'
#' @return
#' A named list of data frames, one per selected parameter. Rows are
#' permutations; columns are null values. The first row is the identity
#' permutation. Values are reported in the original statistic units.
#' The fit uses its stored comparisons to compute p-values and confidence sets.
#'
#' @examples
#' df <- data.frame(
#'   y = c(1.0, 2.1, 1.9, 3.2, 3.1, 4.4, 4.0, 5.2),
#'   d = rep(c(0, 1), 4),
#'   x = rep(1:4, each = 2)
#' )
#'
#' \dontrun{
#' fit <- exactt(
#'   y ~ d + x,
#'   data = df,
#'   parameter = "d",
#'   n_blocks = 2,
#'   optimization = "none",
#'   control = exactt_control(n_perms = 1)
#' )
#'
#' randomization_distribution(fit, beta0 = c(0, 1))
#' }
#'
#' @export
randomization_distribution <- function(object, beta0, variables = NULL) {
  .check_randomization_distribution_object(object)
  previous_backend <- .native_backend_state$mode
  .native_backend_state$mode <- if (is.null(object$backend)) "auto" else object$backend
  on.exit({ .native_backend_state$mode <- previous_backend }, add = TRUE)
  if (.native_backend_state$mode == "Rcpp" && !.native_kernels_available()) {
    .abort("The Rcpp backend is unavailable; use a fit with backend = \"R\".", call. = FALSE)
  }
  beta0 <- .check_randomization_distribution_beta0(beta0)
  parameter_names <- .resolve_randomization_distribution_parameters(
    object = object,
    variables = variables
  )
  alternative <- .resolve_randomization_distribution_alternative(object)

  out <- lapply(
    parameter_names,
    function(parameter) {
      values <- .evaluate_randomization_distribution_statistic(
        statistic = object$results[[parameter]]$statistic,
        beta0 = beta0,
        alternative = alternative
      )
      colnames(values) <- paste0("beta.null.", beta0)

      data.frame(values, check.names = FALSE)
    }
  )
  names(out) <- parameter_names
  out
}

# Validate that a fitted object contains stored statistic objects.
.check_randomization_distribution_object <- function(object) {
  if (!inherits(object, "exactt") ||
      !is.list(object) ||
      !is.list(object$results) ||
      length(object$results) < 1L) {
    .abort("`object` must be a non-empty `exactt` object.",
                   call. = FALSE)
  }

  missing_statistics <- names(object$results)[
    !vapply(
      object$results,
      function(result) is.list(result) && is.list(result$statistic),
      logical(1L)
    )
  ]
  if (length(missing_statistics) > 0L) {
    .abort(
      "`object` must contain parameter-level statistic objects.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

# Normalize null values for randomization-distribution output.
.check_randomization_distribution_beta0 <- function(beta0) {
  if (!is.numeric(beta0) ||
      length(beta0) < 1L ||
      anyNA(beta0) ||
      any(!is.finite(beta0))) {
    .abort("`beta0` must contain finite numeric values.",
                   call. = FALSE)
  }

  as.numeric(beta0)
}

# Resolve selected parameters by name or position.
.resolve_randomization_distribution_parameters <- function(object, variables) {
  parameter_names <- names(object$results)

  if (is.null(variables)) {
    return(parameter_names)
  }

  if (is.character(variables)) {
    missing_variables <- setdiff(variables, parameter_names)
    if (length(missing_variables) > 0L) {
      .abort(
        "Unknown `variables`: ",
        paste(missing_variables, collapse = ", "),
        call. = FALSE
      )
    }

    return(variables)
  }

  if (is.numeric(variables) &&
      length(variables) > 0L &&
      all(is.finite(variables)) &&
      all(variables == floor(variables)) &&
      all(variables >= 1L) &&
      all(variables <= length(parameter_names))) {
    return(parameter_names[as.integer(variables)])
  }

  .abort(
    "`variables` must be NULL, parameter names, or parameter positions.",
    call. = FALSE
  )
}

# Use two-sided output for older objects without an alternative field.
.resolve_randomization_distribution_alternative <- function(object) {
  alternative <- object$alternative
  if (is.null(alternative)) {
    return("two_sided")
  }

  match.arg(alternative, c("two_sided", "less", "greater"))
}

# Dispatch randomization-statistic evaluation by statistic type.
.evaluate_randomization_distribution_statistic <- function(statistic,
                                                           beta0,
                                                           alternative) {
  if (!is.null(statistic[["comparison"]])) {
    values <- .evaluate_direct_randomization_statistic(statistic, beta0)
  } else if (is.list(statistic) && identical(statistic$type, "line")) {
    values <- .evaluate_line_randomization_statistic(statistic, beta0)
  } else if (is.list(statistic) && identical(statistic$type, "rational")) {
    values <- .evaluate_rational_randomization_statistic(statistic, beta0)
  } else if (is.list(statistic) && identical(statistic$type, "quadratic")) {
    return(.evaluate_quadratic_randomization_statistic(statistic, beta0))
  } else {
    .abort(
      "`statistic` must be a line, rational, or quadratic statistic object.",
      call. = FALSE
    )
  }

  if (alternative == "two_sided") {
    values <- abs(values)
  }

  values
}

# Evaluate affine randomization statistics.
.evaluate_line_randomization_statistic <- function(statistic, beta0) {
  .check_line_statistic(statistic)

  matrix(
    statistic$b,
    nrow = length(statistic$b),
    ncol = length(beta0)
  ) + outer(statistic$m, beta0)
}

# Evaluate rational randomization statistics.
.evaluate_rational_randomization_statistic <- function(statistic, beta0) {
  if (is.null(statistic$root_tolerance)) {
    statistic$root_tolerance <- 1e-8
  }
  .check_rational_statistic(statistic)

  t(.eval_rational_statistic_at(
    statistic = statistic,
    beta0 = beta0
  ))
}

# Evaluate quadratic randomization statistics.
.evaluate_quadratic_randomization_statistic <- function(statistic, beta0) {
  .check_quadratic_statistic(statistic)

  matrix(
    statistic$c,
    nrow = length(statistic$c),
    ncol = length(beta0)
  ) +
    outer(statistic$b, beta0) +
    outer(statistic$a, beta0^2)
}
