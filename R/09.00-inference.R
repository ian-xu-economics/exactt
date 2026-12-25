#' Build inference from a p-value curve
#'
#' @param pvalue_curve P-value curve from `.build_pvalue_curve()`.
#' @param estimate Point estimate for the tested parameter.
#' @param alpha Significance level.
#' @param null_value Null value used for the displayed p-value.
#' @param randomization_draw Optional uniform variate shared by the full fit.
#'
#' @return A list with the estimate, p-value, confidence set, confidence hull,
#'   and one-row summary.
#'
#' @details
#' Confidence sets use the strict rule `p(beta0) > alpha`; this matches the
#' package tests and preserves upper semicontinuity at breakpoints.
#'
#' @noRd
.build_inference <- function(pvalue_curve,
                             estimate,
                             alpha,
                             null_value = 0,
                             randomization_draw = NULL) {
  .check_scalar_numeric(
    estimate,
    "estimate"
  )
  .check_scalar_numeric(
    alpha,
    "alpha",
    lower = 0,
    upper = 1,
    lower_inclusive = FALSE,
    upper_inclusive = FALSE
  )
  .check_scalar_numeric(
    null_value,
    "null_value"
  )

  if (!is.null(randomization_draw)) {
    return(.build_randomized_inference(pvalue_curve, estimate, alpha, null_value,
                                        randomization_draw))
  }
  confidence_interval <- .extract_confidence_interval(
    pvalue_curve = pvalue_curve,
    alpha = alpha
  )
  p_value <- .evaluate_pvalue_curve(
    pvalue_curve = pvalue_curve,
    beta0 = null_value
  )

  list(
    estimate = estimate,
    alpha = alpha,
    confidence_level = 1 - alpha,
    null_value = null_value,
    p_value = p_value,
    confidence_interval = confidence_interval,
    confidence_hull = .confidence_interval_hull(confidence_interval),
    summary = .make_inference_summary(
      estimate = estimate,
      p_value = p_value,
      confidence_interval = confidence_interval
    )
  )
}

#' Extract the confidence set from a p-value curve
#'
#' @param pvalue_curve P-value curve data frame.
#' @param alpha Significance level.
#'
#' @return A data frame of possibly disjoint confidence intervals.
#'
#' @details
#' Each row gives the bounds of one connected component. The p-value curve
#' records the decision at a finite endpoint. Empty sets have zero rows.
#'
#' @noRd
.extract_confidence_interval <- function(pvalue_curve, alpha) {
  pvalue_curve <- .check_pvalue_curve(pvalue_curve)
  .check_scalar_numeric(
    alpha,
    "alpha",
    lower = 0,
    upper = 1,
    lower_inclusive = FALSE,
    upper_inclusive = FALSE
  )

  if (!is.null(attr(pvalue_curve, "boundary_rank_counts", exact = TRUE))) {
    return(.extract_certified_confidence_interval(pvalue_curve, alpha))
  }

  accepted <- .exact_curve_above_alpha(pvalue_curve, pvalue_curve$pvals, alpha)
  lower <- pvalue_curve$beta0.start[accepted]
  upper <- pvalue_curve$beta0.end[accepted]
  if (!length(lower)) return(data.frame(lower_bound = lower, upper_bound = upper))

  # Ordinary curves include a shared endpoint whenever either side accepts.
  separated <- lower[-1L] > upper[-length(upper)]
  data.frame(lower_bound = lower[c(TRUE, separated)],
             upper_bound = upper[c(separated, TRUE)])
}

# Read the certified curve in order: open interval, boundary point, open
# interval, and so on. Each run of accepted cells is one connected component.
.extract_certified_confidence_interval <- function(pvalue_curve, alpha) {
  points <- attr(pvalue_curve, "boundary_rank_counts", exact = TRUE)
  count <- attr(pvalue_curve, "certified_action_count", exact = TRUE)
  open_intervals <- pvalue_curve$beta0.start < pvalue_curve$beta0.end
  accepted <- logical(2L * nrow(points) + 1L)
  interval_cells <- seq.int(1L, length(accepted), by = 2L)
  accepted[interval_cells] <- .exact_curve_above_alpha(
    pvalue_curve, pvalue_curve$pvals[open_intervals], alpha
  )
  accepted[interval_cells[-1L] - 1L] <- .certified_rank_above_alpha(points$rank, count, alpha)

  # An accepted point alone has equal lower and upper bounds. A rejected
  # point between accepted intervals ends one component and starts another.
  limits <- c(-Inf, rep(points$beta, each = 2L), Inf)
  transitions <- diff(c(FALSE, accepted, FALSE))
  data.frame(lower_bound = limits[transitions == 1L],
             upper_bound = limits[transitions == -1L])
}

# Return the convex hull of a possibly disjoint confidence set.
.confidence_interval_hull <- function(confidence_interval) {
  if (nrow(confidence_interval) == 0L) {
    return(data.frame(
      lower_bound = NA_real_,
      upper_bound = NA_real_,
      check.names = FALSE
    ))
  }

  data.frame(
    lower_bound = min(confidence_interval$lower_bound),
    upper_bound = max(confidence_interval$upper_bound),
    check.names = FALSE
  )
}

# Build the one-row summary stored in parameter results.
.make_inference_summary <- function(estimate,
                                    p_value,
                                    confidence_interval) {
  hull <- .confidence_interval_hull(confidence_interval)
  estimate_name <- names(estimate)
  parameter_name <- if (length(estimate_name) > 0L) estimate_name[[1L]] else NULL
  if (is.null(parameter_name) || !nzchar(parameter_name)) {
    parameter_name <- NULL
  }

  matrix(
    data = c(
      estimate,
      p_value,
      hull$lower_bound,
      hull$upper_bound
    ),
    nrow = 1L,
    ncol = 4L,
    dimnames = list(
      parameter_name,
      c("Estimate", "p-value", "Lower Bound", "Upper Bound")
    )
  )
}
