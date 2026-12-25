# Assemble piecewise-constant p-values from breakpoints and counts.
.make_pvalue_curve <- function(breakpoints, counts, n_perms) {
  out <- data.frame(
    beta0.start = c(-Inf, breakpoints),
    beta0.end = c(breakpoints, Inf),
    pvals = counts / n_perms,
    check.names = FALSE
  )

  out <- out[out$beta0.start != out$beta0.end, , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Evaluate a p-value curve at null values
#'
#' @param pvalue_curve P-value curve data frame.
#' @param beta0 Numeric null values.
#'
#' @return Numeric vector of p-values, one per null value.
#'
#' @details
#' Ordinary curves assign breakpoints the largest touching p-value. Certified
#' affine curves instead retain the rank at each stored boundary coordinate:
#' rounding an exact crossing does not make the rounded double an equality.
#'
#' @noRd
.evaluate_pvalue_curve <- function(pvalue_curve, beta0) {
  pvalue_curve <- .check_pvalue_curve(pvalue_curve)

  if (!is.numeric(beta0) ||
      length(beta0) < 1L ||
      anyNA(beta0) ||
      any(!is.finite(beta0))) {
    .abort("`beta0` must contain finite numeric values.", call. = FALSE)
  }

  boundary_counts <- attr(pvalue_curve, "boundary_rank_counts", exact = TRUE)
  certified_count <- attr(pvalue_curve, "certified_action_count", exact = TRUE)
  vapply(
    beta0,
    function(current_beta0) {
      if (!is.null(boundary_counts)) {
        boundary_index <- match(current_beta0, boundary_counts$beta)
        if (!is.na(boundary_index)) {
          return(boundary_counts$rank[[boundary_index]] / certified_count)
        }
      }
      containing_regions <- current_beta0 >= pvalue_curve$beta0.start &
        current_beta0 <= pvalue_curve$beta0.end

      if (!any(containing_regions)) {
        .abort("`pvalue_curve` must cover every requested `beta0` value.",
             call. = FALSE)
      }

      max(pvalue_curve$pvals[containing_regions])
    },
    numeric(1L)
  )
}

# Validate and normalize the p-value curve data frame.
.check_pvalue_curve <- function(pvalue_curve) {
  required_names <- c("beta0.start", "beta0.end", "pvals")

  if (!is.data.frame(pvalue_curve) ||
      !all(required_names %in% names(pvalue_curve))) {
    .abort(
      "`pvalue_curve` must be a data.frame with columns `beta0.start`, `beta0.end`, and `pvals`.",
      call. = FALSE
    )
  }

  exact_action_count <- attr(pvalue_curve, "exact_action_count", exact = TRUE)
  exact_roots <- attr(pvalue_curve, "exact_roots", exact = TRUE)
  exact_rank_counts <- attr(pvalue_curve, "exact_rank_counts", exact = TRUE)
  certified_action_count <- attr(pvalue_curve, "certified_action_count", exact = TRUE)
  boundary_rank_counts <- attr(pvalue_curve, "boundary_rank_counts", exact = TRUE)
  pvalue_curve <- pvalue_curve[, required_names, drop = FALSE]
  if (!is.null(exact_action_count)) {
    if (length(exact_action_count) != 1L || !is.finite(exact_action_count) ||
        exact_action_count < 1 || exact_action_count > 10000 ||
        exact_action_count != trunc(exact_action_count)) {
      .abort("Invalid exact action-count metadata.", call. = FALSE)
    }
    attr(pvalue_curve, "exact_action_count") <- exact_action_count
    if (length(exact_rank_counts) != nrow(pvalue_curve) ||
        any(!is.finite(exact_rank_counts)) || any(exact_rank_counts != trunc(exact_rank_counts)) ||
        any(exact_rank_counts < 0 | exact_rank_counts > exact_action_count) ||
        any(exact_rank_counts / exact_action_count != pvalue_curve$pvals)) {
      .abort("Invalid exact rank-count metadata.", call. = FALSE)
    }
    attr(pvalue_curve, "exact_rank_counts") <- exact_rank_counts
    attr(pvalue_curve, "exact_roots") <- exact_roots
  }
  if (nrow(pvalue_curve) < 1L ||
      !is.numeric(pvalue_curve$beta0.start) ||
      !is.numeric(pvalue_curve$beta0.end) ||
      !is.numeric(pvalue_curve$pvals) ||
      anyNA(pvalue_curve$beta0.start) ||
      anyNA(pvalue_curve$beta0.end) ||
      anyNA(pvalue_curve$pvals) ||
      any(is.nan(pvalue_curve$beta0.start)) ||
      any(is.nan(pvalue_curve$beta0.end)) ||
      any(!is.finite(pvalue_curve$pvals)) ||
      any(pvalue_curve$pvals < 0 | pvalue_curve$pvals > 1) ||
      any(pvalue_curve$beta0.start > pvalue_curve$beta0.end)) {
    .abort(
      "`pvalue_curve` must contain ordered numeric intervals and p-values between 0 and 1.",
      call. = FALSE
    )
  }

  if (!is.infinite(pvalue_curve$beta0.start[[1L]]) ||
      pvalue_curve$beta0.start[[1L]] > 0 ||
      !is.infinite(pvalue_curve$beta0.end[[nrow(pvalue_curve)]]) ||
      pvalue_curve$beta0.end[[nrow(pvalue_curve)]] < 0) {
    .abort("`pvalue_curve` must cover the full real line.", call. = FALSE)
  }

  if (nrow(pvalue_curve) > 1L) {
    contiguous <- pvalue_curve$beta0.end[-nrow(pvalue_curve)] ==
      pvalue_curve$beta0.start[-1L]
    if (!all(contiguous)) {
      .abort("`pvalue_curve` intervals must be contiguous.", call. = FALSE)
    }
  }

  # Certified affine curves distinguish a rounded display coordinate from an
  # exact equality. Every finite boundary has its own authoritative rank.
  if (!is.null(certified_action_count) || !is.null(boundary_rank_counts)) {
    count <- certified_action_count
    boundaries <- sort(unique(c(pvalue_curve$beta0.start, pvalue_curve$beta0.end)))
    boundaries <- boundaries[is.finite(boundaries)]
    valid_count <- is.numeric(count) && length(count) == 1L &&
      is.finite(count) && count >= 1 && count <= 2^47 && count == trunc(count)
    valid_points <- is.data.frame(boundary_rank_counts) &&
      identical(names(boundary_rank_counts), c("beta", "rank")) &&
      is.numeric(boundary_rank_counts$beta) && is.numeric(boundary_rank_counts$rank)
    if (!valid_count || !valid_points) {
      .abort("Invalid certified affine boundary metadata.", call. = FALSE)
    }
    ranks <- boundary_rank_counts$rank
    interval_ranks <- round(pvalue_curve$pvals * count)
    if (!identical(as.numeric(boundary_rank_counts$beta), boundaries) ||
        length(ranks) != length(boundaries) || any(!is.finite(ranks)) ||
        any(ranks != trunc(ranks)) || any(ranks < 0 | ranks > count) ||
        any(interval_ranks / count != pvalue_curve$pvals)) {
      .abort("Invalid certified affine boundary ranks.", call. = FALSE)
    }
    attr(pvalue_curve, "certified_action_count") <- count
    attr(pvalue_curve, "boundary_rank_counts") <- boundary_rank_counts
  }

  rownames(pvalue_curve) <- NULL
  pvalue_curve
}

# Alternate open intervals and individual boundary points. A crossing can
# change the strict rank without changing the inclusive p-value at all.
.randomization_counts <- function(roots, greater, equal, point_greater, point_equal) {
  limits <- c(-Inf, rep(roots, each = 2L), Inf)
  intervals <- seq.int(1L, length(limits) - 1L, by = 2L)
  n_greater <- n_equal <- numeric(length(limits) - 1L)
  n_greater[intervals] <- greater
  n_greater[-intervals] <- point_greater
  n_equal[intervals] <- equal
  n_equal[-intervals] <- point_equal
  if (any(n_greater < 0 | n_equal < 1)) {
    .abort("Invalid permutation ranks for the randomized test.", call. = FALSE)
  }
  data.frame(beta0.start = limits[-length(limits)], beta0.end = limits[-1L],
             n_greater = n_greater, n_equal = n_equal)
}

# With zero comparison tolerance each event is one equality for one
# permutation at a root. Permanent ties include the identity permutation.
.tolerance_events_curve <- function(initial, events, count, permanent_ties = NULL) {
  if (is.null(events) || !nrow(events)) {
    curve <- .make_pvalue_curve(numeric(), initial, count)
    if (!is.null(permanent_ties)) {
      attr(curve, "randomization_action_count") <- count
      attr(curve, "randomization_counts") <- .randomization_counts(
        numeric(), initial - permanent_ties, permanent_ties, numeric(), numeric())
    }
    return(curve)
  }
  roots <- sort(unique(events$root))
  groups <- match(events$root, roots)
  changes <- rowsum(events$delta, groups, reorder = FALSE)
  extras <- rowsum(events$extra, groups, reorder = FALSE)
  deltas <- corrections <- numeric(length(roots))
  deltas[as.integer(rownames(changes))] <- changes[, 1L]
  corrections[as.integer(rownames(extras))] <- extras[, 1L]
  counts <- cumsum(c(initial, deltas))
  point_counts <- counts[-1L] + corrections
  curve <- .make_pvalue_curve(roots, counts, count)
  spikes <- point_counts > pmax(counts[-length(counts)], counts[-1L])
  if (any(spikes)) {
    curve <- rbind(curve, data.frame(beta0.start = roots[spikes], beta0.end = roots[spikes],
                                   pvals = point_counts[spikes] / count))
    curve <- curve[order(curve$beta0.start, curve$beta0.end), , drop = FALSE]
  }
  curve <- .check_pvalue_curve(curve)
  if (!is.null(permanent_ties)) {
    point_equal <- permanent_ties + tabulate(groups, nbins = length(roots))
    attr(curve, "randomization_action_count") <- count
    attr(curve, "randomization_counts") <- .randomization_counts(
      roots, counts - permanent_ties, permanent_ties,
      point_counts - point_equal, point_equal)
  }
  curve
}

# Read the squared-denominator polynomial from a current or previously saved fit.
.rational_denominator_coefficients <- function(statistic) {
  denominator <- statistic[["comparison"]][["denominator"]]
  if (is.null(denominator)) statistic[["denominator"]] else denominator
}

# Evaluate rational coefficients from saved fits that predate direct comparisons.
.eval_rational_statistic_at_r <- function(statistic, beta0) {
  numerator <- statistic$numerator
  denominator <- .rational_denominator_coefficients(statistic)
  root_tolerance <- statistic$root_tolerance

  out <- matrix(
    NA_real_,
    nrow = length(beta0),
    ncol = nrow(numerator)
  )

  for (j in seq_len(nrow(numerator))) {
    denominator_value <- .poly_eval(denominator[, j], beta0)
    valid_denominator <- denominator_value > root_tolerance
    out[valid_denominator, j] <- (
      numerator$b[[j]] + numerator$m[[j]] * beta0[valid_denominator]
    ) / sqrt(denominator_value[valid_denominator])
  }

  out
}

# Validate affine statistic objects.
.check_line_statistic <- function(statistic) {
  if (!is.list(statistic) || !identical(statistic$type, "line")) {
    .abort("`statistic` must be a line statistic object.", call. = FALSE)
  }

  if (!is.numeric(statistic$b) ||
      !is.numeric(statistic$m) ||
      length(statistic$b) < 1L ||
      length(statistic$b) != length(statistic$m) ||
      anyNA(statistic$b) ||
      anyNA(statistic$m) ||
      any(!is.finite(statistic$b)) ||
      any(!is.finite(statistic$m))) {
    .abort(
      "`statistic$b` and `statistic$m` must be finite numeric vectors with equal positive length.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

# Validate rational statistic objects.
.check_rational_statistic <- function(statistic) {
  if (!is.list(statistic) || !identical(statistic$type, "rational")) {
    .abort("`statistic` must be a rational statistic object.", call. = FALSE)
  }

  if (!is.data.frame(statistic$numerator) ||
      !all(c("m", "b") %in% names(statistic$numerator)) ||
      !is.numeric(statistic$numerator$m) ||
      !is.numeric(statistic$numerator$b) ||
      nrow(statistic$numerator) < 1L ||
      anyNA(statistic$numerator$m) ||
      anyNA(statistic$numerator$b) ||
      any(!is.finite(statistic$numerator$m)) ||
      any(!is.finite(statistic$numerator$b))) {
    .abort(
      "`statistic$numerator` must contain finite numeric `m` and `b` columns.",
      call. = FALSE
    )
  }

  denominator <- .rational_denominator_coefficients(statistic)
  if (!is.matrix(denominator) ||
      !is.numeric(denominator) ||
      nrow(denominator) != 3L ||
      ncol(denominator) != nrow(statistic$numerator) ||
      anyNA(denominator) ||
      any(!is.finite(denominator))) {
    .abort(
      "The squared-denominator coefficients must form a finite numeric matrix with three rows and one column per permutation.",
      call. = FALSE
    )
  }

  if (is.null(statistic$root_tolerance)) {
    statistic$root_tolerance <- 1e-8
  }
  .check_scalar_numeric(
    statistic$root_tolerance,
    "statistic$root_tolerance",
    lower = 0,
    lower_inclusive = FALSE
  )

  invisible(TRUE)
}

# Validate quadratic statistic objects.
.check_quadratic_statistic <- function(statistic) {
  if (!is.list(statistic) || !identical(statistic$type, "quadratic")) {
    .abort("`statistic` must be a quadratic statistic object.", call. = FALSE)
  }

  if (!is.numeric(statistic$a) ||
      !is.numeric(statistic$b) ||
      !is.numeric(statistic$c) ||
      length(statistic$a) < 1L ||
      length(statistic$a) != length(statistic$b) ||
      length(statistic$a) != length(statistic$c) ||
      anyNA(statistic$a) ||
      anyNA(statistic$b) ||
      anyNA(statistic$c) ||
      any(!is.finite(statistic$a)) ||
      any(!is.finite(statistic$b)) ||
      any(!is.finite(statistic$c))) {
    .abort(
      "`statistic$a`, `statistic$b`, and `statistic$c` must be finite numeric vectors with equal positive length.",
      call. = FALSE
    )
  }
  gaps <- statistic[["coefficient_gaps"]]
  if (!is.null(gaps) &&
      (!is.numeric(gaps) || !identical(dim(gaps), c(3L, length(statistic$a))) ||
       any(!is.finite(gaps)) || any(gaps[, 1L] != 0))) {
    .abort("IV coefficient gaps must have three finite rows, one column per permutation, and zero identity gaps.",
           call. = FALSE)
  }

  .check_scalar_numeric(
    statistic$root_tolerance,
    "statistic$root_tolerance",
    lower = 0,
    lower_inclusive = FALSE
  )

  invisible(TRUE)
}
