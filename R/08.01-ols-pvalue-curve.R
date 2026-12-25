# Route OLS comparisons, regardless of the chosen studentizer.
.build_ols_pvalue_curve <- function(statistic, alternative, prepared = NULL, randomized = FALSE) {
  comparison <- statistic[["comparison"]]
  if (!is.null(comparison$expanded_numerator)) {
    bank <- if (is.null(prepared)) comparison$expanded_numerator else prepared$coefficients
    tolerance <- if (is.null(prepared)) comparison$comparison_tolerance else prepared$tolerance
    pairs <- lapply(seq_along(bank$b)[-1L], function(g) {
      .certified_affine_pair_events(.expanded_affine_pair(bank, g, tolerance, alternative),
                                    randomized)
    })
    return(.certified_affine_sweep(pairs, randomized))
  }
  if (!is.null(comparison$paired_boundary)) {
    return(.paired_ols_curve(comparison$paired_boundary, alternative, randomized))
  }
  if (identical(comparison$version, 2L)) {
    return(.build_pivotal_pvalue_curve(comparison, alternative, prepared, randomized))
  }
  if (!is.null(comparison)) {
    if (!is.null(statistic$comparison_tolerance) && statistic$comparison_tolerance > 0) {
      return(.build_tolerance_pvalue_curve(statistic, alternative, prepared = prepared))
    }
    return(.build_direct_pvalue_curve(comparison, alternative, prepared, randomized))
  }
  # Bounded integer projections (and saved line objects) can be affine.
  .check_line_statistic(statistic)
  if (is.null(statistic$comparison_tolerance)) statistic$comparison_tolerance <- 0
  .build_tolerance_pvalue_curve(statistic, alternative, prepared = prepared, randomized = randomized)
}

# P-value curves for the direct engine, with affine events shared by the
# cutoff engine. Each permutation contributes events and inclusive tie counts.

.build_direct_pvalue_curve <- function(comparison, alternative, prepared = NULL, randomized = FALSE) {
  if (identical(comparison$version, 2L)) {
    return(.build_pivotal_pvalue_curve(comparison, alternative, prepared, randomized))
  }
  if (!is.null(comparison[["integer_numerator"]])) {
    certificate <- if (is.null(prepared)) comparison$integer_numerator else
      prepared$coefficients
    tolerance <- if (is.null(prepared)) comparison$comparison_tolerance else
      prepared$tolerance
    curve <- .build_certified_affine_curve(certificate$b, certificate$m,
      tolerance, alternative, randomized)
    if (!is.null(curve)) return(curve)
    return(.build_tolerance_pvalue_curve(list(type = "line", b = certificate$b,
      m = certificate$m, comparison_tolerance = comparison$comparison_tolerance),
      alternative, randomized = randomized))
  }
  if (!identical(comparison$version, 1L)) {
    .abort("Unsupported direct-comparison object version.", call. = FALSE)
  }
  if (identical(comparison$denominator_rule, "annihilate_x1") ||
      (randomized && comparison$denominator_type == "polynomial")) {
    return(.build_tolerance_pvalue_curve(list(type = "rational", comparison = comparison,
      comparison_tolerance = comparison$comparison_tolerance), alternative,
      prepared = prepared, randomized = randomized))
  }
  n_perms <- ncol(comparison$numerator)
  .check_direct_denominator_domain(comparison)
  if (comparison$denominator_type == "polynomial") {
    if (!is.null(prepared)) comparison <- .adjusted_rational_statistic(prepared)$comparison
    pairs <- lapply(seq_len(n_perms)[-1L], function(g) {
      .direct_rational_pair_events(comparison, g, alternative)
    })
    initial <- 1L + sum(vapply(pairs, function(pair) pair$initial, integer(1L)))
    events <- do.call(rbind, lapply(pairs, function(pair) pair$events))
    return(.tolerance_events_curve(initial, events, n_perms))
  }
  coefficients <- if (is.null(prepared)) comparison else prepared$coefficients
  batch <- .direct_line_events(coefficients$minus[, -1L, drop = FALSE],
                               coefficients$plus[, -1L, drop = FALSE], alternative)
  .tolerance_events_curve(1L + batch$initial, batch$events, n_perms,
                          if (randomized) 1L + batch$tied)
}

.empty_direct_events <- function() {
  data.frame(root = numeric(0L), delta = integer(0L), extra = integer(0L))
}

# Each affine comparison has at most two roots. Compute their directions in
# vectors, allocating one event frame for the whole group instead of per root.
# Equal roots in one comparison are tangencies; close distinct roots stay apart.
.direct_line_events <- function(minus, plus, alternative) {
  tied <- colSums(minus != 0) == 0
  if (alternative == "two_sided") tied <- tied | colSums(plus != 0) == 0
  first <- .direct_affine_factor(if (alternative == "less") -minus else minus, !tied)
  second <- if (alternative == "two_sided") .direct_affine_factor(plus, !tied) else
    list(left_sign = rep(1, ncol(minus)), root = rep(Inf, ncol(minus)))
  state <- as.integer(first$left_sign * second$left_sign >= 0)
  state[tied] <- 1L
  coincident <- first$root == second$root
  emit_first <- !tied & is.finite(first$root)
  emit_second <- !tied & is.finite(second$root) & !coincident

  # Crossing the first distinct root flips the state; crossing the second
  # returns it to the initial state. A double root does not flip it.
  after_first <- ifelse(first$root < second$root, 1L - state, state)
  after_second <- ifelse(second$root < first$root, 1L - state, state)
  delta_first <- ifelse(coincident, 0L,
                         ifelse(first$root < second$root, 1L, -1L) * (1L - 2L * state))
  delta_second <- ifelse(second$root < first$root, 1L, -1L) * (1L - 2L * state)
  events <- data.frame(
    root = c(first$root[emit_first], second$root[emit_second]),
    delta = c(delta_first[emit_first], delta_second[emit_second]),
    extra = c(1L - after_first[emit_first], 1L - after_second[emit_second])
  )
  list(initial = sum(state), events = events, tied = sum(tied))
}

# Inf denotes a constant factor with no crossing, never a finite root rounded
# out of range. Such overflows still raise the direct engine's explicit error.
.direct_affine_factor <- function(coefficients, active, fallback = FALSE) {
  moving <- coefficients[2L, ] != 0
  left_sign <- sign(coefficients[1L, ])
  left_sign[moving] <- -sign(coefficients[2L, moving])
  moving <- moving & active
  roots <- rep(Inf, ncol(coefficients))
  crossings <- -coefficients[1L, moving] / coefficients[2L, moving]
  underflow <- any(crossings == 0 & coefficients[1L, moving] != 0)
  if (fallback && (any(!is.finite(crossings)) || underflow)) return(NULL)
  roots[moving] <- .check_direct_roots(crossings)
  if (underflow) {
    .abort("A nonzero comparison root underflowed to zero. Rescale the inputs.",
           call. = FALSE)
  }
  list(left_sign = left_sign, root = roots)
}

# Singular studentizing scales have no valid permutation rank. Do not silently
# drop them from a count with the original number of permutations as divisor.
.check_direct_denominator_domain <- function(comparison) {
  factors <- comparison$denominator_factor
  invalid <- which(factors[1L, ] == 0 | (factors[2L, ] != 0 & factors[3L, ] == 0))
  if (length(invalid)) {
    .abort("Studentizing denominator for permutation ", invalid[[1L]],
           " vanishes at a null value. Its p-value curve is undefined.",
           call. = FALSE)
  }
  invisible(TRUE)
}

# Enumerate only this pair's polynomial and sign-branch events, keeping curve
# construction linear in the number of permutations apart from root sorting.
.direct_rational_pair_events <- function(comparison, g, alternative) {
  tolerance <- comparison$root_tolerance
  comparison_roots <- .direct_rational_comparison_roots(comparison, g)
  roots <- comparison_roots
  if (alternative != "two_sided") {
    # Necessary when the squared difference is identically zero, e.g. T_g=-T_I.
    roots <- c(roots,
      .direct_polynomial_roots(comparison$identity, tolerance),
      .direct_polynomial_roots(
        comparison$identity + comparison$numerator[1:2, g], tolerance
      ))
  }
  roots <- sort(unique(roots))
  representatives <- .direct_interval_representatives(roots)
  states <- vapply(representatives, function(beta) {
    as.integer(.direct_pair_active(comparison, g, beta, alternative))
  }, integer(1L))
  if (!length(roots)) {
    return(list(initial = states[[1L]], events = .empty_direct_events()))
  }
  points <- vapply(roots, function(beta) {
    as.integer(.direct_pair_active(comparison, g, beta, alternative,
                                   at_root = beta %in% comparison_roots))
  }, integer(1L))
  # On a positive-denominator domain the comparisons are continuous, so an
  # inclusive crossing belongs whenever either adjacent open interval does.
  points <- pmax(points, states[-length(states)], states[-1L])
  events <- data.frame(root = roots, delta = diff(states),
                       extra = points - states[-1L])
  events <- events[events$delta != 0L | events$extra != 0L, , drop = FALSE]
  list(initial = states[[1L]], events = events)
}

.direct_rational_comparison_roots <- function(comparison, g) {
  factors <- .direct_rational_comparison_factors(comparison, g)
  roots <- lapply(factors, .direct_polynomial_roots, tolerance = comparison$root_tolerance)
  sort(unique(unlist(roots, use.names = FALSE)))
}

# Stable pairwise ranking. Root tolerance is used only to validate candidate
# equality points, never to flatten an interval of small nonzero differences.
.direct_pair_active <- function(comparison, g, beta, alternative,
                                at_root = FALSE) {
  if (!is.null(comparison$expanded_numerator)) {
    pair <- .expanded_affine_pair(comparison$expanded_numerator, g,
                                  comparison$comparison_tolerance, alternative)
    return(as.logical(.certified_affine_pair_active(pair, beta)))
  }
  if (!is.null(comparison[["integer_numerator"]])) {
    certificate <- comparison$integer_numerator
    tolerance <- comparison$comparison_tolerance
    cutoff <- .certified_affine_cutoff(certificate$b, certificate$m, tolerance, alternative)
    if (!is.na(cutoff)) {
      pair <- .certified_affine_pair(c(certificate$b[[1L]], certificate$m[[1L]]),
        c(certificate$b[[g]], certificate$m[[g]]), cutoff, alternative)
      return(as.logical(.certified_affine_pair_active(pair, beta)))
    }
    statistic <- list(type = "line", b = certificate$b, m = certificate$m,
                      comparison_tolerance = comparison$comparison_tolerance)
    return(.tolerance_pair_active(.tolerance_pair(statistic, g), beta, alternative))
  }
  if (!is.null(comparison$comparison_tolerance) && comparison$comparison_tolerance > 0) {
    statistic <- list(type = if (comparison$denominator_type == "polynomial") "rational" else "line",
                      comparison = comparison, comparison_tolerance = comparison$comparison_tolerance)
    return(.tolerance_pair_active(.tolerance_pair(statistic, g), beta, alternative))
  }
  if (comparison$denominator_type != "polynomial") {
    minus <- .direct_polynomial_sign(comparison$minus[, g], beta)
    if (alternative == "greater") return(minus >= 0)
    if (alternative == "less") return(minus <= 0)
    plus <- .direct_polynomial_sign(comparison$plus[, g], beta)
    return(minus * plus >= 0)
  }
  sigma <- .direct_denominator_scale(comparison$denominator_factor[, g], beta)
  sigma_identity <- .direct_denominator_scale(
    comparison$denominator_factor[, 1L], beta
  )
  .check_direct_denominator_scale(c(sigma, sigma_identity))
  relative_gap <- .poly_eval(comparison$denominator_delta[, g], beta) /
    (sigma + sigma_identity) / sigma_identity
  identity <- .poly_eval(comparison$identity, beta)
  gap <- comparison$numerator[1:2, g]
  total <- comparison$numerator[3:4, g]
  adjustment <- identity * relative_gap
  minus <- .poly_eval(gap, beta) - adjustment
  plus <- .poly_eval(total, beta) + adjustment
  if (at_root) {
    # Squaring also produces roots of T_g + T_I. Such an opposite-sign
    # crossing is not a one-sided equality, even when cancellation makes the
    # nonzero difference small relative to its affine coefficient terms.
    numerator_g <- identity + .poly_eval(gap, beta)
    same_sign <- sign(identity) == sign(numerator_g)
    opposite_sign <- sign(identity) == -sign(numerator_g)
    minus_scale <- sum(abs(c(gap[[1L]], beta * gap[[2L]], adjustment)))
    plus_scale <- sum(abs(c(total[[1L]], beta * total[[2L]], adjustment)))
    if (same_sign && abs(minus) <= comparison$root_tolerance * minus_scale) minus <- 0
    if (opposite_sign && abs(plus) <= comparison$root_tolerance * plus_scale) plus <- 0
  }
  if (!is.finite(minus) || !is.finite(plus)) {
    .abort("Direct statistic comparison overflowed. Rescale the inputs.",
           call. = FALSE)
  }
  switch(alternative,
         greater = minus >= 0,
         less = minus <= 0,
         two_sided = sign(minus) * sign(plus) >= 0)
}

# Pointwise evaluator used to audit the curve against its authoritative gaps.
.evaluate_direct_pvalue <- function(comparison, beta0, alternative) {
  if (!is.null(comparison$paired_boundary)) {
    return(.evaluate_pvalue_curve(.paired_ols_curve(comparison$paired_boundary, alternative), beta0))
  }
  if (identical(comparison$version, 2L) && !is.null(comparison[["integer_numerator"]])) {
    return(.evaluate_pvalue_curve(.build_pivotal_pvalue_curve(comparison, alternative), beta0))
  }
  if (identical(comparison$version, 2L)) {
    if (isTRUE(comparison$diagnostics$block_certificate)) return(rep(1, length(beta0)))
    lines <- .pivotal_comparison_lines(comparison, alternative)
    tied <- ncol(comparison$minus) - ncol(lines$first)
    return(vapply(beta0, function(beta) {
      first <- lines$first[1L, ] + beta * lines$first[2L, ]
      second <- lines$second[1L, ] + beta * lines$second[2L, ]
      (tied + sum(.pivotal_in_tail(first, second, alternative))) / ncol(comparison$minus)
    }, numeric(1L)))
  }
  vapply(beta0, function(beta) {
    active <- vapply(seq_len(ncol(comparison$numerator))[-1L], function(g) {
      .direct_pair_active(comparison, g, beta, alternative)
    }, logical(1L))
    (1 + sum(active)) / ncol(comparison$numerator)
  }, numeric(1L))
}

# For a signed tail, Tg is compared with the smaller (greater tail) or larger
# (less tail) of (1-tau)*T_Id and T_Id/(1-tau). Either inequality suffices.
# For a two-sided tail, the difference and sum must have the same sign or tie.
.pivotal_in_tail <- function(first, second, alternative) {
  switch(alternative,
    greater = first >= 0 | second >= 0,
    less = first <= 0 | second <= 0,
    two_sided = sign(first) * sign(second) >= 0)
}

# A moving line crosses zero at -intercept/slope and then changes sign.
# A constant line keeps its sign throughout, with Inf denoting no crossing.
.pivotal_line_crossings <- function(lines) {
  slope <- lines[2L, ]
  moving <- slope != 0
  roots <- rep(Inf, length(slope))
  roots[moving] <- -lines[1L, moving] / slope[moving]
  left <- sign(lines[1L, ])
  left[moving] <- -sign(slope[moving])
  list(root = roots, left = left)
}

# Count each permutation to the left, between, and to the right of its two
# crossings. At a crossing either tail rule includes the permutation itself.
.build_pivotal_pvalue_curve <- function(comparison, alternative, prepared = NULL, randomized = FALSE) {
  certificate <- comparison[["integer_numerator"]]
  if (!is.null(certificate) && isTRUE(comparison$diagnostics$paired_common_scale)) {
    return(.build_certified_affine_curve(certificate$b, certificate$m,
      comparison$comparison_tolerance, alternative, randomized))
  }
  if (isTRUE(comparison$diagnostics$block_certificate)) {
    count <- ncol(comparison$minus)
    return(.tolerance_events_curve(count, NULL, count, if (randomized) count))
  }
  lines <- if (is.null(prepared)) .pivotal_comparison_lines(comparison, alternative) else
    prepared$coefficients
  if (randomized) {
    # The prepared bank excludes the identity and any certified score ties.
    count <- ncol(comparison$minus)
    known <- count - ncol(lines$first)
    batch <- .direct_line_events(lines$first, lines$second, alternative)
    return(.tolerance_events_curve(known + batch$initial, batch$events,
                                   count, known + batch$tied))
  }
  first <- .pivotal_line_crossings(lines$first)
  second <- .pivotal_line_crossings(lines$second)
  lower <- pmin(first$root, second$root)
  upper <- pmax(first$root, second$root)

  first_right <- ifelse(is.finite(first$root), -first$left, first$left)
  second_right <- ifelse(is.finite(second$root), -second$left, second$left)
  left <- .pivotal_in_tail(first$left, second$left, alternative)
  middle <- .pivotal_in_tail(ifelse(first$root == lower, first_right, first$left),
                            ifelse(second$root == lower, second_right, second$left),
                            alternative)
  right <- .pivotal_in_tail(first_right, second_right, alternative)

  # A shared zero contributes one inclusive crossing. Every known identity tie counts.
  has_lower <- is.finite(lower)
  has_upper <- is.finite(upper) & upper != lower
  events <- data.frame(root = c(lower[has_lower], upper[has_upper]),
    delta = c((middle - left)[has_lower], (right - middle)[has_upper]),
    extra = as.integer(c(!middle[has_lower], !right[has_upper])))
  events <- events[events$delta != 0L | events$extra != 0L, , drop = FALSE]
  count <- ncol(comparison$minus)
  .tolerance_events_curve(count - ncol(lines$first) + sum(left), events, count)
}
