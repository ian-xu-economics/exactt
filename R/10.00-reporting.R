#' Summarize an exact test fit
#'
#' `summary()` reports estimates, confidence-set bounds, and degrees of
#' freedom for an [exactt()] fit. Conservative tests report the p-value.
#' Randomized tests report the conditional rejection probability and the
#' decision for the zero null using the fitted uniform draw.
#'
#' If `alpha` is supplied, confidence sets and randomized decisions are
#' recomputed at that level using the original draw. The
#' printed lower and upper bounds are the convex hull of the confidence set.
#' Full, possibly disjoint confidence sets remain in the parameter results.
#'
#' @param object An object returned by [exactt()].
#' @param alpha Optional significance level. Must be a single number between 0
#'   and 1.
#' @param ... Unused.
#'
#' @return
#' The input object with added summary components: `summary`, `detailed`,
#' `confidence_intervals`, `sample_size`, and `randomized_sample_size`.
#' Each data frame in `confidence_intervals` reports `lower_bound` and
#' `upper_bound`, with one row per confidence-set component.
#' Randomized fits also report `lower_closed` and `upper_closed` to indicate
#' endpoint inclusion. Their named `conditional_rejection_probability_curves`
#' list gives the rejection probability at the requested level on each open
#' interval and at each breakpoint. The `detailed` list contains the
#' conventional p-value curves for both test modes.
#' For fits with parameter-specific permutation structures,
#' `randomized_sample_size` is resolved from the parameter results.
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
#' summary(fit)
#' summary(fit, alpha = 0.10)
#' }
#'
#' @method summary exactt
#' @export
summary.exactt <- function(object, alpha = NULL, ...) {
  .check_exactt_report_object(object)

  if (!is.null(alpha)) {
    .check_scalar_numeric(
      alpha,
      "alpha",
      lower = 0,
      upper = 1,
      lower_inclusive = FALSE,
      upper_inclusive = FALSE
    )
    object$alpha <- alpha
    object$call$alpha <- alpha
    object$results <- lapply(
      object$results,
      .update_parameter_result_alpha,
      alpha = alpha
    )
  }

  .add_exactt_reporting_components(object)
}

#' Print an exact test fit
#'
#' `print()` displays the matched call, sample sizes, significance and
#' confidence levels, and the summary table for an [exactt()] fit.
#' For randomized fits it prints the shared uniform draw and reports
#' the realized decision as Yes or No for each coefficient.
#'
#' @param x An object returned by [exactt()].
#' @param digits Number of digits used to round the summary table.
#' @param ... Unused.
#'
#' @return Invisibly, `x`.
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
#' print(fit)
#' }
#'
#' @method print exactt
#' @export
print.exactt <- function(x, digits = 5L, ...) {
  .check_scalar_integer(digits, "digits", lower = 0L)
  object <- summary.exactt(x)

  cat("Call:\n")
  print(object$call)
  .print_exactt_sample_summary(object)
  cat(
    "Significance level: ", 100 * object$alpha,
    "% | Confidence level: ", 100 * (1 - object$alpha), "%\n",
    sep = ""
  )
  if (!is.null(object$randomization_draw)) {
    cat("Randomization draw (U): ",
        format(object$randomization_draw, digits = 17L), "\n", sep = "")
  }
  cat("\nSummary:\n")
  if (is.null(object$randomization_draw)) {
    print.default(
      round(object$summary, digits = as.integer(digits)),
      print.gap = 2L,
      quote = FALSE
    )
  } else {
    display <- object$summary
    numeric_columns <- vapply(display, is.numeric, logical(1L))
    display[numeric_columns] <- lapply(display[numeric_columns], round, digits)
    display$Reject <- ifelse(display$Reject, "Yes", "No")
    print(display, right = TRUE)
  }
  .print_disjoint_confidence_set_alert(object$disjoint_confidence_sets)

  invisible(x)
}

# Validate fitted objects before reporting methods read result components.
.check_exactt_report_object <- function(object) {
  if (!inherits(object, "exactt") ||
      !is.list(object) ||
      !is.list(object$results) ||
      length(object$results) < 1L) {
    .abort("`object` must be a non-empty `exactt` object.", call. = FALSE)
  }

  invisible(TRUE)
}

#' Add reporting components to a fitted object
#'
#' @param object An `"exactt"` object.
#'
#' @return The input object with summary tables, detailed p-value curves,
#'   confidence intervals, sample sizes, and disjoint-set flags.
#'
#' @details
#' This function centralizes the derived components used by `summary()`,
#' `print()`, and `plot()` so those methods share the same reporting contract.
#'
#' @noRd
.add_exactt_reporting_components <- function(object) {
  object$summary <- .make_exactt_summary_table(object$results)
  object$detailed <- .make_exactt_detailed_curves(object$results)
  interval_columns <- c("lower_bound", "upper_bound")
  if (!is.null(object$randomization_draw)) {
    interval_columns <- c(interval_columns, "lower_closed", "upper_closed")
    object$conditional_rejection_probability_curves <- lapply(
      object$results, "[[", "conditional_rejection_probability_curve"
    )
  }
  object$confidence_intervals <- lapply(object$results, function(result) {
    result$confidence_interval[interval_columns]
  })
  object$disjoint_confidence_sets <- .find_disjoint_confidence_sets(
    object$confidence_intervals
  )
  object$sample_size <- .extract_exactt_global_scalar(
    object = object,
    name = "n_original"
  )
  object$randomized_sample_size <- .resolve_exactt_randomized_sample_size(
    object
  )

  object
}

# Extract one scalar from the stored global summary.
.extract_exactt_global_scalar <- function(object, name) {
  if (!is.list(object$global) ||
      is.null(object$global[[name]]) ||
      length(object$global[[name]]) != 1L) {
    return(NA_integer_)
  }

  object$global[[name]]
}

# Prefer parameter-level permutation structures over legacy global `n_rand`.
.resolve_exactt_randomized_sample_size <- function(object) {
  parameter_sizes <- .extract_parameter_randomized_sample_sizes(object$results)
  if (length(parameter_sizes) > 0L) {
    unique_sizes <- unique(as.integer(parameter_sizes))
    if (length(unique_sizes) == 1L) {
      return(unique_sizes)
    }

    return(parameter_sizes)
  }

  global_randomized <- .extract_exactt_global_scalar(
    object = object,
    name = "n_randomized"
  )
  if (!is.na(global_randomized)) {
    return(global_randomized)
  }

  .extract_exactt_global_scalar(
    object = object,
    name = "n_rand"
  )
}

# Extract per-parameter randomized row counts from current result diagnostics.
.extract_parameter_randomized_sample_sizes <- function(results) {
  out <- vapply(
    results,
    function(result) {
      permutation_structure <- result$diagnostics$permutation_structure
      if (is.null(permutation_structure)) {
        return(NA_integer_)
      }

      randomized_size <- .extract_permutation_structure_randomized_size(
        permutation_structure
      )
      if (length(randomized_size) != 1L || is.na(randomized_size)) {
        return(NA_integer_)
      }

      as.integer(randomized_size)
    },
    integer(1L)
  )

  out[!is.na(out)]
}

# Prefer actual randomized-support counts, falling back for older fitted objects.
.extract_permutation_structure_randomized_size <- function(permutation_structure) {
  if (!is.null(permutation_structure$n_randomized) &&
      length(permutation_structure$n_randomized) == 1L) {
    return(permutation_structure$n_randomized)
  }

  if (!is.null(permutation_structure$n_rand) &&
      length(permutation_structure$n_rand) == 1L) {
    return(permutation_structure$n_rand)
  }

  NA_integer_
}

# Print original and randomized sample sizes.
.print_exactt_sample_summary <- function(object) {
  randomized_sample_size <- .format_exactt_randomized_sample_size(
    object$randomized_sample_size
  )
  cat(
    "\nSample size: ",
    object$sample_size,
    " | Randomized observations: ",
    randomized_sample_size,
    "\n",
    sep = ""
  )

  invisible(NULL)
}

# Format one or more randomized sample sizes for printing.
.format_exactt_randomized_sample_size <- function(randomized_sample_size) {
  if (length(randomized_sample_size) == 0L) {
    return(NA_integer_)
  }

  if (length(randomized_sample_size) == 1L ||
      is.null(names(randomized_sample_size))) {
    return(paste(randomized_sample_size, collapse = ", "))
  }

  paste(
    paste0(names(randomized_sample_size), "=", randomized_sample_size),
    collapse = ", "
  )
}

# Identify parameters whose confidence set has more than one component.
.find_disjoint_confidence_sets <- function(confidence_intervals) {
  names(confidence_intervals)[
    vapply(
      confidence_intervals,
      function(confidence_interval) nrow(confidence_interval) > 1L,
      logical(1L)
    )
  ]
}

# Warn users when printed bounds are convex hulls.
.print_disjoint_confidence_set_alert <- function(parameter_names) {
  if (length(parameter_names) == 0L) {
    return(invisible(NULL))
  }

  cat(
    "\nAlert:\n",
    "Confidence sets are disjoint for: ",
    paste(parameter_names, collapse = ", "),
    ".\n",
    "The printed lower and upper bounds are the convex hull of each confidence set.\n",
    sep = ""
  )

  invisible(NULL)
}

# Recompute one parameter result at a new alpha level.
.update_parameter_result_alpha <- function(result, alpha) {
  inference <- .build_inference(
    pvalue_curve = result$pvalue_curve,
    estimate = result$estimate,
    alpha = alpha,
    null_value = 0,
    randomization_draw = result$randomization_draw
  )

  inference$estimate <- NULL
  inference$null_value <- NULL
  result[names(inference)] <- inference
  result
}

# Build the displayed parameter summary table.
.make_exactt_summary_table <- function(results) {
  summary_rows <- lapply(
    results,
    function(result) {
      out <- .add_degrees_freedom_to_summary(
        summary = result$summary,
        degrees_freedom = .resolve_result_degrees_freedom(result)
      )
      rownames(out) <- result$parameter
      out
    }
  )

  do.call(rbind, summary_rows)
}

# Append or replace the degrees-of-freedom column.
.add_degrees_freedom_to_summary <- function(summary, degrees_freedom) {
  if ("Reject" %in% colnames(summary)) {
    summary[["d.f."]] <- degrees_freedom
    return(summary)
  }
  if ("d.f." %in% colnames(summary)) {
    summary[, "d.f."] <- degrees_freedom
    return(summary[
      ,
      c("Estimate", "p-value", "Lower Bound", "Upper Bound", "d.f."),
      drop = FALSE
    ])
  }

  cbind(
    summary[, c("Estimate", "p-value", "Lower Bound", "Upper Bound"),
            drop = FALSE],
    "d.f." = degrees_freedom
  )
}

# Read degrees of freedom from current or legacy result shapes.
.resolve_result_degrees_freedom <- function(result) {
  if (!is.null(result$degrees_freedom) &&
      length(result$degrees_freedom) == 1L) {
    return(result$degrees_freedom)
  }

  if (is.list(result$diagnostics) &&
      !is.null(result$diagnostics$degrees_freedom) &&
      length(result$diagnostics$degrees_freedom) == 1L) {
    return(result$diagnostics$degrees_freedom)
  }

  NA_real_
}

# Collect p-value curves with parameter labels.
.make_exactt_detailed_curves <- function(results) {
  lapply(
    results,
    function(result) {
      out <- result$pvalue_curve
      attr(out, "parameter") <- result$parameter
      out
    }
  )
}
