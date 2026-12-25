# Route the IV quadratic, preserving the studentized comparison path.
.build_iv_pvalue_curve <- function(statistic, alternative, prepared = NULL, randomized = FALSE) {
  if (is.null(statistic$root_tolerance)) statistic$root_tolerance <- 1e-8
  .check_quadratic_statistic(statistic)
  if (isTRUE(statistic[["studentized"]]) && !is.null(statistic[["coefficient_gaps"]])) {
    return(.sweep_iv_quadratic_gaps(statistic, prepared, randomized))
  }
  if (!is.null(statistic$comparison_tolerance) && statistic$comparison_tolerance > 0) {
    return(.build_tolerance_pvalue_curve(statistic, alternative, prepared = prepared,
                                         randomized = randomized))
  }
  gaps <- prepared[["coefficients"]]
  if (is.null(gaps)) gaps <- statistic[["coefficient_gaps"]]
  if (is.null(gaps)) {
    # Older saved IV statistics store only the score levels.
    levels <- rbind(statistic$c, statistic$b, statistic$a)
    gaps <- levels - levels[, 1L]
  }
  .sweep_iv_quadratic_gaps(statistic, list(
    coefficients = gaps, same = colSums(gaps != 0) == 0
  ), randomized)
}

# Both IV quadratic paths count nonnegative gaps, including ties at roots.
.sweep_iv_quadratic_gaps <- function(statistic, prepared = NULL, randomized = FALSE) {
  count <- length(statistic$a)
  initial <- 1L
  permanent_ties <- 1L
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
      permanent_ties <- permanent_ties + 1L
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
      # In randomized inference a tangency on the positive side still adds
      # one tie at the root, even when the inclusive rank stays constant.
      if (!randomized) changes <- changes[changes$delta != 0L | changes$extra != 0L, , drop = FALSE]
      events[[g]] <- changes
    }
  }
  .tolerance_events_curve(initial, do.call(rbind, events), count,
                          permanent_ties = if (randomized) permanent_ties)
}
