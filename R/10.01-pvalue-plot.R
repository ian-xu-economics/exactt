#' Plot p-value curves
#'
#' `plot()` draws the exact p-value curve for one or more parameters in an
#' [exactt()] fit. Shaded regions mark the confidence set for the chosen
#' `alpha`.
#' Randomized fits show the conventional p-value curve and shade the
#' confidence set obtained with the fitted uniform draw. Filled and open
#' circles on the significance-level line show included and excluded finite
#' endpoints when `ci_bounds = TRUE`.
#'
#' @param x An object returned by [exactt()].
#' @param alpha Optional significance level for the plot. If `NULL`, the fit's
#'   stored `alpha` is used.
#' @param variables Optional parameter names or positions. If `NULL`, all fitted
#'   parameters are plotted.
#' @param point_estimate If `TRUE`, show the point estimate.
#' @param ci_bounds If `TRUE`, show finite confidence-set bounds.
#' @param plot_args Named list passed to [graphics::plot()].
#' @param legend_args Named list passed to [graphics::legend()].
#' @param axis_args Named list passed to [graphics::axis()].
#' @param ... Legacy plotting arguments: `point.estimate`, `ci.bounds`,
#'   `plot.args`, `legend.args`, and `axis.args`.
#'
#' @return Invisibly, the plotted parameter names.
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
#' plot(fit)
#' }
#'
#' @importFrom graphics abline arrows axis legend par plot rect segments
#' @importFrom grDevices rgb
#' @importFrom utils modifyList
#'
#' @method plot exactt
#' @export
plot.exactt <- function(x,
                         alpha = NULL,
                         variables = NULL,
                         point_estimate = TRUE,
                         ci_bounds = TRUE,
                         plot_args = list(),
                         legend_args = list(),
                         axis_args = list(),
                         ...) {
  .check_exactt_report_object(x)
  legacy_args <- list(...)
  point_estimate <- .resolve_legacy_plot_arg(
    legacy_args,
    "point.estimate",
    point_estimate
  )
  ci_bounds <- .resolve_legacy_plot_arg(
    legacy_args,
    "ci.bounds",
    ci_bounds
  )
  plot_args <- .resolve_legacy_plot_arg(
    legacy_args,
    "plot.args",
    plot_args
  )
  legend_args <- .resolve_legacy_plot_arg(
    legacy_args,
    "legend.args",
    legend_args
  )
  axis_args <- .resolve_legacy_plot_arg(
    legacy_args,
    "axis.args",
    axis_args
  )

  .check_logical_scalar(point_estimate, "point_estimate")
  .check_logical_scalar(ci_bounds, "ci_bounds")
  .check_named_list(plot_args, "plot_args")
  .check_named_list(legend_args, "legend_args")
  .check_named_list(axis_args, "axis_args")

  object <- summary.exactt(x, alpha = alpha)
  parameter_names <- .resolve_plot_parameters(
    object = object,
    variables = variables
  )

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old_par), add = TRUE)

  for (parameter in parameter_names) {
    .plot_single_pvalue_curve(
      result = object$results[[parameter]],
      alpha = object$alpha,
      point_estimate = point_estimate,
      ci_bounds = ci_bounds,
      plot_args = plot_args,
      legend_args = legend_args,
      axis_args = axis_args
    )
  }

  invisible(parameter_names)
}

# Prefer legacy plotting names only when supplied.
.resolve_legacy_plot_arg <- function(args, legacy_name, current_value) {
  if (legacy_name %in% names(args)) {
    return(args[[legacy_name]])
  }

  current_value
}

# Check TRUE/FALSE plotting controls.
.check_logical_scalar <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    .abort("`", name, "` must be a single TRUE/FALSE value.", call. = FALSE)
  }

  invisible(TRUE)
}

# Check named list arguments passed through to graphics calls.
.check_named_list <- function(x, name) {
  if (!is.list(x)) {
    .abort("`", name, "` must be a list.", call. = FALSE)
  }

  if (length(x) > 0L && is.null(names(x))) {
    .abort("`", name, "` must be a named list.", call. = FALSE)
  }

  invisible(TRUE)
}

# Resolve plotted parameters by name or position.
.resolve_plot_parameters <- function(object, variables) {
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

#' Draw one exact p-value curve
#'
#' @param result One `"exactt_parameter"` result.
#' @param alpha Significance level used for shading.
#' @param point_estimate If `TRUE`, draw the estimate reference line.
#' @param ci_bounds If `TRUE`, draw finite confidence-set bounds.
#' @param plot_args,legend_args,axis_args Named graphics argument lists.
#'
#' @return Invisibly, `NULL`.
#'
#' @details
#' The function clips unbounded curve intervals to the plotting range, draws
#' confidence shading, then overlays reference lines, axes, and a legend.
#'
#' @noRd
.plot_single_pvalue_curve <- function(result,
                                      alpha,
                                      point_estimate,
                                      ci_bounds,
                                      plot_args,
                                      legend_args,
                                      axis_args) {
  curve <- result$pvalue_curve
  x_limits <- .resolve_plot_x_limits(
    curve = curve,
    estimate = result$estimate,
    confidence_interval = result$confidence_interval,
    plot_args = plot_args
  )
  y_limits <- .resolve_plot_y_limits(plot_args)
  randomized <- !is.null(result$randomization_draw)
  plot_data <- .clip_pvalue_curve(
    curve = curve,
    x_limits = x_limits
  )

  graphics::par(mar = c(4.5, 4.5, 1, 1))
  plot_defaults <- list(
    x = x_limits,
    y = y_limits,
    type = "n",
    xlim = x_limits,
    ylim = y_limits,
    xlab = as.expression(bquote(beta[.(result$parameter)]^0)),
    ylab = if (randomized) "Conservative p-value" else "P-value",
    xaxt = "n",
    yaxt = "n",
    cex.axis = 1,
    cex.lab = 1.4,
    family = "Helvetica"
  )
  do.call(
    graphics::plot,
    utils::modifyList(plot_defaults, plot_args)
  )

  .draw_pvalue_grid(x_limits, y_limits)
  if (randomized) {
    .shade_randomized_confidence_regions(
      result$confidence_interval, x_limits, y_limits
    )
  } else {
    .shade_confidence_regions(plot_data, alpha, y_limits)
  }
  .draw_pvalue_segments(plot_data)
  .draw_unbounded_curve_arrows(
    curve = curve,
    plot_data = plot_data,
    x_limits = x_limits
  )

  legend_parts <- .draw_plot_reference_lines(
    result = result,
    alpha = alpha,
    x_limits = x_limits,
    y_limits = y_limits,
    point_estimate = point_estimate,
    ci_bounds = ci_bounds
  )
  .draw_plot_axes(x_limits, y_limits, axis_args)
  .draw_plot_legend(
    plot_data = plot_data,
    x_limits = x_limits,
    y_limits = y_limits,
    legend_parts = legend_parts,
    legend_args = legend_args
  )
}

# Choose x limits from finite curve, estimate, and confidence-set values.
.resolve_plot_x_limits <- function(curve,
                                   estimate,
                                   confidence_interval,
                                   plot_args) {
  if (!is.null(plot_args$xlim)) {
    return(plot_args$xlim)
  }

  finite_x <- c(
    curve$beta0.start,
    curve$beta0.end,
    estimate,
    confidence_interval$lower_bound,
    confidence_interval$upper_bound
  )
  finite_x <- finite_x[is.finite(finite_x)]

  if (length(finite_x) == 0L) {
    return(c(-1, 1))
  }

  if (length(unique(finite_x)) == 1L) {
    center <- finite_x[[1L]]
    return(center + c(-1, 1))
  }

  out <- range(finite_x)
  extension <- 0.05 * diff(out)
  out + c(-extension, extension)
}

# Use caller-supplied y limits or the p-value scale.
.resolve_plot_y_limits <- function(plot_args) {
  if (!is.null(plot_args$ylim)) {
    return(plot_args$ylim)
  }

  c(0, 1)
}

# Clip curve intervals to the visible plotting range.
.clip_pvalue_curve <- function(curve, x_limits) {
  out <- curve
  out$plot_start <- pmax(out$beta0.start, x_limits[[1L]])
  out$plot_end <- pmin(out$beta0.end, x_limits[[2L]])
  out$plot_start[!is.finite(out$plot_start)] <- x_limits[[1L]]
  out$plot_end[!is.finite(out$plot_end)] <- x_limits[[2L]]
  out
}

# Draw light reference grid lines.
.draw_pvalue_grid <- function(x_limits, y_limits) {
  graphics::abline(
    h = seq(y_limits[[1L]], y_limits[[2L]], length.out = 11L),
    col = "gray90",
    lty = "dotted",
    lwd = 0.75
  )
  graphics::abline(
    v = pretty(x_limits, n = 8L),
    col = "gray90",
    lty = "dotted",
    lwd = 0.75
  )
}

# Shade accepted intervals above alpha.
.shade_confidence_regions <- function(plot_data, alpha, y_limits) {
  accepted <- which(.exact_curve_above_alpha(plot_data, plot_data$pvals, alpha))
  if (length(accepted) == 0L) {
    return(invisible(TRUE))
  }

  for (i in accepted) {
    if (plot_data$plot_end[[i]] <= plot_data$plot_start[[i]]) {
      next
    }

    graphics::rect(
      xleft = plot_data$plot_start[[i]],
      xright = plot_data$plot_end[[i]],
      ybottom = max(alpha, y_limits[[1L]]),
      ytop = min(plot_data$pvals[[i]], y_limits[[2L]]),
      col = grDevices::rgb(0, 1, 0, alpha = 0.3),
      border = NA
    )
  }

  invisible(TRUE)
}

# Shade the realized confidence-set components across the plotting height.
.shade_randomized_confidence_regions <- function(confidence_interval, x_limits, y_limits) {
  left <- pmax(confidence_interval$lower_bound, x_limits[[1L]])
  right <- pmin(confidence_interval$upper_bound, x_limits[[2L]])
  visible <- left < right
  if (any(visible)) {
    graphics::rect(
      xleft = left[visible], xright = right[visible],
      ybottom = y_limits[[1L]], ytop = y_limits[[2L]],
      col = grDevices::rgb(0, 0.65, 0, alpha = 0.15), border = NA
    )
  }
}

# Draw horizontal p-value segments.
.draw_pvalue_segments <- function(plot_data) {
  for (i in seq_len(nrow(plot_data))) {
    if (plot_data$plot_end[[i]] <= plot_data$plot_start[[i]]) {
      next
    }

    graphics::segments(
      x0 = plot_data$plot_start[[i]],
      x1 = plot_data$plot_end[[i]],
      y0 = plot_data$pvals[[i]],
      y1 = plot_data$pvals[[i]],
      col = "black",
      lwd = 1.25
    )
  }
}

# Mark unbounded first and last intervals with arrows.
.draw_unbounded_curve_arrows <- function(curve, plot_data, x_limits) {
  if (nrow(plot_data) == 0L) {
    return(invisible(TRUE))
  }

  if (is.infinite(curve$beta0.start[[1L]]) &&
      plot_data$plot_end[[1L]] > plot_data$plot_start[[1L]]) {
    graphics::arrows(
      x0 = plot_data$plot_start[[1L]],
      y0 = plot_data$pvals[[1L]],
      x1 = plot_data$plot_end[[1L]],
      y1 = plot_data$pvals[[1L]],
      col = "black",
      lwd = 1.1,
      length = 0.05,
      angle = 30,
      code = 1L
    )
  }

  last <- nrow(plot_data)
  if (is.infinite(curve$beta0.end[[last]]) &&
      plot_data$plot_start[[last]] < x_limits[[2L]] &&
      plot_data$plot_end[[last]] > plot_data$plot_start[[last]]) {
    graphics::arrows(
      x0 = plot_data$plot_start[[last]],
      y0 = plot_data$pvals[[last]],
      x1 = plot_data$plot_end[[last]],
      y1 = plot_data$pvals[[last]],
      col = "black",
      lwd = 1.1,
      length = 0.05,
      angle = 30,
      code = 2L
    )
  }

  invisible(TRUE)
}

# Draw alpha, point-estimate, and confidence-bound reference lines.
.draw_plot_reference_lines <- function(result,
                                       alpha,
                                       x_limits,
                                       y_limits,
                                       point_estimate,
                                       ci_bounds) {
  legend_text <- expression(alpha)
  legend_col <- "orange"
  legend_lty <- "dashed"

  graphics::abline(h = alpha, col = "orange", lty = "dashed", lwd = 0.75)

  if (point_estimate && .inside_range(result$estimate, x_limits)) {
    graphics::abline(
      v = result$estimate,
      col = "red",
      lty = "dashed",
      lwd = 0.75
    )
    legend_text <- c(legend_text, expression(hat(beta)))
    legend_col <- c(legend_col, "red")
    legend_lty <- c(legend_lty, "dashed")
  }

  finite_ci_bounds <- .finite_confidence_bounds(result$confidence_interval)
  finite_ci_bounds <- finite_ci_bounds[
    finite_ci_bounds >= x_limits[[1L]] &
      finite_ci_bounds <= x_limits[[2L]]
  ]
  if (ci_bounds && length(finite_ci_bounds) > 0L) {
    graphics::abline(
      v = finite_ci_bounds,
      col = "cornflowerblue",
      lty = "dashed",
      lwd = 0.75
    )
    if (is.null(result$randomization_draw)) {
      legend_text <- c(legend_text, "CI bounds")
      legend_col <- c(legend_col, "cornflowerblue")
      legend_lty <- c(legend_lty, "dashed")
    }
  }

  parts <- list(
    text = legend_text,
    col = legend_col,
    lty = legend_lty
  )
  if (!is.null(result$randomization_draw)) {
    parts$pch <- c(rep(NA_integer_, length(parts$text)), 15L)
    parts$text <- c(parts$text, "Randomized confidence set")
    parts$col <- c(parts$col, grDevices::rgb(0, 0.65, 0, alpha = 0.15))
    parts$lty <- c(parts$lty, "blank")
    if (ci_bounds && length(finite_ci_bounds)) {
      interval <- result$confidence_interval
      closed <- finite_ci_bounds %in% c(interval$lower_bound[interval$lower_closed],
                                        interval$upper_bound[interval$upper_closed])
      graphics::points(
        finite_ci_bounds, rep(alpha, length(closed)), pch = 21,
        col = "cornflowerblue", bg = ifelse(closed, "cornflowerblue", "white")
      )
      endpoint_types <- unique(closed)
      parts$text <- c(parts$text, ifelse(endpoint_types, "Included endpoint",
                                         "Excluded endpoint"))
      parts$col <- c(parts$col, rep("cornflowerblue", length(endpoint_types)))
      parts$lty <- c(parts$lty, rep("dashed", length(endpoint_types)))
      parts$pch <- c(parts$pch, ifelse(endpoint_types, 16L, 1L))
    }
  }
  parts
}

# Check whether a finite scalar lies in a range.
.inside_range <- function(x, range) {
  is.finite(x) && x >= range[[1L]] && x <= range[[2L]]
}

# Return finite lower and upper confidence-set endpoints.
.finite_confidence_bounds <- function(confidence_interval) {
  bounds <- c(
    confidence_interval$lower_bound,
    confidence_interval$upper_bound
  )
  sort(unique(bounds[is.finite(bounds)]))
}

# Draw customized base graphics axes.
.draw_plot_axes <- function(x_limits, y_limits, axis_args) {
  axis_defaults <- list(cex.axis = 1, family = "Helvetica")
  axis_params <- utils::modifyList(axis_defaults, axis_args)

  do.call(
    graphics::axis,
    c(
      list(side = 1, at = pretty(x_limits, n = 8L), labels = TRUE, las = 1),
      axis_params
    )
  )
  do.call(
    graphics::axis,
    c(
      list(
        side = 2,
        at = seq(y_limits[[1L]], y_limits[[2L]], length.out = 11L),
        labels = FALSE,
        tck = -0.02
      ),
      axis_params
    )
  )
  do.call(
    graphics::axis,
    c(
      list(
        side = 2,
        at = seq(y_limits[[1L]], y_limits[[2L]], length.out = 6L),
        labels = seq(y_limits[[1L]], y_limits[[2L]], length.out = 6L)
      ),
      axis_params
    )
  )
}

# Draw the plot legend using automatic placement by default.
.draw_plot_legend <- function(plot_data,
                              x_limits,
                              y_limits,
                              legend_parts,
                              legend_args) {
  legend_defaults <- list(
    x = .choose_legend_position(
      plot_data = plot_data,
      x_limits = x_limits,
      y_limits = y_limits
    ),
    inset = c(0.025, 0.025),
    legend = legend_parts$text,
    col = legend_parts$col,
    lty = legend_parts$lty,
    cex = 0.9,
    bty = "o"
  )
  if (!is.null(legend_parts$pch)) legend_defaults$pch <- legend_parts$pch

  do.call(
    graphics::legend,
    utils::modifyList(legend_defaults, legend_args)
  )
}

# Choose the less crowded upper plot corner.
.choose_legend_position <- function(plot_data, x_limits, y_limits) {
  x_mid <- mean(x_limits)
  y_mid <- mean(y_limits)

  left_region <- c(x_limits[[1L]], x_mid, y_mid, y_limits[[2L]])
  right_region <- c(x_mid, x_limits[[2L]], y_mid, y_limits[[2L]])

  if (.count_curve_overlaps(left_region, plot_data) <=
      .count_curve_overlaps(right_region, plot_data)) {
    return("topleft")
  }

  "topright"
}

# Count curve segments overlapping a candidate legend region.
.count_curve_overlaps <- function(region, plot_data) {
  x_min <- region[[1L]]
  x_max <- region[[2L]]
  y_min <- region[[3L]]
  y_max <- region[[4L]]

  sum(
    plot_data$pvals >= y_min &
      plot_data$pvals <= y_max &
      plot_data$plot_start <= x_max &
      plot_data$plot_end >= x_min
  )
}
