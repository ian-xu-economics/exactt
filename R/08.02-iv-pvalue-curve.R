# Route the IV quadratic, preserving the studentized comparison path.
.build_iv_pvalue_curve <- function(statistic, alternative, prepared = NULL) {
  if (is.null(statistic$root_tolerance)) statistic$root_tolerance <- 1e-8
  .check_quadratic_statistic(statistic)
  if (isTRUE(statistic[["studentized"]]) && !is.null(statistic[["coefficient_gaps"]])) {
    return(.build_pivotal_iv_curve(statistic, prepared))
  }
  if (!is.null(statistic$comparison_tolerance) && statistic$comparison_tolerance > 0) {
    return(.build_tolerance_pvalue_curve(statistic, alternative, prepared = prepared))
  }
  if (!is.null(prepared) && !is.null(prepared$coefficients)) {
    statistic$coefficient_gaps <- prepared$coefficients
  }
  .build_quadratic_pvalue_curve(statistic)
}

# Pivotal IV scores are nonnegative. Each action counts wherever its shifted
# quadratic gap T_g - (1-tolerance)*T_Id is nonnegative, including every root.
.build_pivotal_iv_curve <- function(statistic, prepared = NULL) {
  count <- length(statistic$a)
  initial <- 1L
  events <- vector("list", count)
  for (g in seq_len(count)[-1L]) {
    if (is.null(prepared)) {
      pair <- .tolerance_pair(statistic, g)
      coefficients <- pair$minus_a
      same <- pair$score_relation == "same"
    } else {
      coefficients <- prepared$coefficients[, g]
      same <- prepared$same[[g]]
    }
    if (same) {
      initial <- initial + 1L
      next
    }
    # Only exact zero coefficients can reduce the degree of the stored gap.
    partition <- .tolerance_factor_partition(coefficients, statistic$root_tolerance)
    roots <- sort(partition$roots)
    active <- vapply(c(roots, Inf), function(right) {
      .tolerance_partition_sign(partition, right) >= 0
    }, logical(1L))
    initial <- initial + active[1L]
    if (length(roots)) {
      # A double root can count at the point even when neither side counts.
      changes <- data.frame(root = roots, delta = diff(as.integer(active)),
                            extra = as.integer(!active[-1L]))
      events[[g]] <- changes[changes$delta != 0L | changes$extra != 0L, , drop = FALSE]
    }
  }
  .tolerance_events_curve(initial, do.call(rbind, events), count)
}

#' Build a quadratic p-value curve
#'
#' @param statistic A `"quadratic"` statistic object.
#'
#' @return A p-value curve data frame.
#'
#' @details
#' Quadratic statistics are handled by a sweep over roots where each
#' comparison changes sign. Double-root ties are added as singleton spike rows.
#'
#' @noRd
.build_quadratic_pvalue_curve <- function(statistic) {
  events <- .compute_quadratic_sweep_events(statistic)
  breakpoints <- .unique_sorted_finite_roots(
    c(events$events$root, events$spikes$root),
    tolerance = statistic$root_tolerance
  )
  deltas <- .sum_events_at_breakpoints(
    events = events$events,
    breakpoints = breakpoints,
    tolerance = statistic$root_tolerance
  )
  counts <- cumsum(c(events$initial_count, deltas))

  curve <- .make_pvalue_curve(
    breakpoints = breakpoints,
    counts = counts,
    n_perms = length(statistic$a)
  )

  # Every action that exits at a breakpoint still counts exactly there.
  # Add tangencies too, then emit a point row only when neither side suffices.
  departures <- events$events[events$events$delta < 0L, , drop = FALSE]
  departures$delta <- -departures$delta
  point_only <- data.frame(root = events$spikes$root, delta = events$spikes$count)
  point_extras <- .sum_events_at_breakpoints(
    rbind(departures, point_only), breakpoints, statistic$root_tolerance
  )
  point_counts <- pmin(counts[-1L] + point_extras, length(statistic$a))
  spikes <- point_counts > pmax(counts[-length(counts)], counts[-1L])
  if (any(spikes)) {
    curve <- rbind(curve, data.frame(beta0.start = breakpoints[spikes],
      beta0.end = breakpoints[spikes], pvals = point_counts[spikes] / length(statistic$a)))
    curve <- curve[order(curve$beta0.start, curve$beta0.end), , drop = FALSE]
    rownames(curve) <- NULL
  }
  curve
}

# Compute sweep events for all non-identity quadratic comparisons.
.compute_quadratic_sweep_events <- function(statistic) {
  initial_count <- 1L
  events <- .empty_quadratic_events()
  spikes <- .empty_quadratic_spikes()

  if (length(statistic$a) == 1L) {
    return(list(
      initial_count = initial_count,
      events = events,
      spikes = spikes
    ))
  }

  gaps <- statistic[["coefficient_gaps"]]
  if (is.null(gaps)) {
    # Older saved IV statistics store only the score levels.
    levels <- rbind(statistic$c, statistic$b, statistic$a)
    gaps <- levels - levels[, 1L]
  }
  for (g in seq.int(2L, length(statistic$a))) {
    comparison <- .quadratic_comparison_sweep_events(
      a = gaps[3L, g],
      b = gaps[2L, g],
      c = gaps[1L, g],
      tolerance = statistic$root_tolerance
    )
    initial_count <- initial_count + comparison$initial_active
    events <- rbind(events, comparison$events)
    spikes <- rbind(spikes, comparison$spikes)
  }

  rownames(events) <- NULL
  rownames(spikes) <- NULL
  list(
    initial_count = initial_count,
    events = events,
    spikes = spikes
  )
}

# Convert one quadratic comparison into sweep events and singleton spikes.
.quadratic_comparison_sweep_events <- function(a, b, c, tolerance) {
  if (abs(a) <= tolerance) {
    return(.linear_comparison_sweep_events(
      b = b,
      c = c,
      tolerance = tolerance
    ))
  }

  discriminant <- b^2 - 4 * a * c
  if (discriminant < -tolerance) {
    return(.make_comparison_sweep_result(initial_active = as.integer(a > 0)))
  }

  if (abs(discriminant) <= tolerance) {
    root <- -b / (2 * a)
    return(.make_comparison_sweep_result(
      initial_active = as.integer(a > 0),
      spikes = if (a < 0) {
        data.frame(root = root, count = 1L, check.names = FALSE)
      } else {
        .empty_quadratic_spikes()
      }
    ))
  }

  roots <- sort(c(
    (-b - sqrt(discriminant)) / (2 * a),
    (-b + sqrt(discriminant)) / (2 * a)
  ))

  if (a > 0) {
    return(.make_comparison_sweep_result(
      initial_active = 1L,
      events = data.frame(
        root = roots,
        delta = c(-1L, 1L),
        check.names = FALSE
      )
    ))
  }

  .make_comparison_sweep_result(
    initial_active = 0L,
    events = data.frame(
      root = roots,
      delta = c(1L, -1L),
      check.names = FALSE
    )
  )
}

# Convert a nearly linear comparison into sweep events.
.linear_comparison_sweep_events <- function(b, c, tolerance) {
  if (abs(b) <= tolerance) {
    return(.make_comparison_sweep_result(
      initial_active = as.integer(c >= -tolerance)
    ))
  }

  root <- -c / b
  if (b > 0) {
    return(.make_comparison_sweep_result(
      initial_active = 0L,
      events = data.frame(root = root, delta = 1L, check.names = FALSE)
    ))
  }

  .make_comparison_sweep_result(
    initial_active = 1L,
    events = data.frame(root = root, delta = -1L, check.names = FALSE)
  )
}

# Store one comparison's initial state, events, and spikes.
.make_comparison_sweep_result <- function(initial_active,
                                          events = .empty_quadratic_events(),
                                          spikes = .empty_quadratic_spikes()) {
  list(
    initial_active = as.integer(initial_active),
    events = events,
    spikes = spikes
  )
}

# Empty event table for quadratic sweeps.
.empty_quadratic_events <- function() {
  data.frame(
    root = numeric(0L),
    delta = integer(0L),
    check.names = FALSE
  )
}

# Empty singleton-spike table for quadratic sweeps.
.empty_quadratic_spikes <- function() {
  data.frame(
    root = numeric(0L),
    count = integer(0L),
    check.names = FALSE
  )
}

# Sum sweep deltas at each unique breakpoint.
.sum_events_at_breakpoints <- function(events,
                                       breakpoints,
                                       tolerance) {
  if (length(breakpoints) == 0L) {
    return(integer(0L))
  }
  if (nrow(events) == 0L) {
    return(integer(length(breakpoints)))
  }

  vapply(
    breakpoints,
    function(root) {
      sum(events$delta[abs(events$root - root) <= tolerance])
    },
    integer(1L)
  )
}
