# Stable shifted residuals, never a near-zero coefficient clipping rule.
.tolerance_pair_active <- function(pair, beta, alternative) {
  if (identical(pair$score_relation, "same") ||
      (alternative == "two_sided" && identical(pair$score_relation, "opposite"))) return(TRUE)
  if (identical(pair$score_relation, "opposite")) {
    value <- .direct_polynomial_sign(-pair$identity, beta)
    return(if (alternative == "greater") value >= 0 else value <= 0)
  }
  identity_sign <- .direct_polynomial_sign(pair$identity, beta)
  family <- if (alternative == "two_sided" ||
      (alternative == "greater" && identity_sign >= 0) ||
      (alternative == "less" && identity_sign <= 0)) "a" else "b"
  if (pair$line) {
    minus <- .direct_polynomial_sign(pair[[paste0("minus_", family)]], beta)
    plus <- .direct_polynomial_sign(pair[[paste0("plus_", family)]], beta)
  } else {
    sigma0 <- .direct_denominator_scale(pair$f0, beta)
    delta_value <- if (!is.null(pair$square_delta))
      pair$square_delta$leading * (beta - pair$square_delta$root)^2 else
      .poly_eval(pair$delta, beta)
    sigmag <- .direct_denominator_scale(pair$fg, beta)
    .check_direct_denominator_scale(c(sigma0, sigmag))
    relative <- delta_value / (sigmag + sigma0) / sigma0
    identity <- .poly_eval(pair$identity, beta)
    gap <- .poly_eval(pair$gap, beta)
    total <- .poly_eval(pair$total, beta)
    current <- .poly_eval(pair$current, beta)
    adjustment <- identity * relative
    if (family == "a") {
      shift <- pair$tolerance * identity * (1 + relative)
      minus <- gap - adjustment + shift
      plus <- total + adjustment - shift
    } else {
      shift <- pair$tolerance * current
      minus <- gap - adjustment - shift
      plus <- total + adjustment - shift
    }
    if (pair$tolerance > .5) {
      retained <- 1 - pair$tolerance
      reference <- identity * (1 + relative)
      if (family == "a") {
        minus <- current - retained * reference
        plus <- current + retained * reference
      } else {
        minus <- retained * current - reference
        plus <- retained * current + reference
      }
    }
    if (any(!is.finite(c(minus, plus)))) {
      .abort("Relative statistic comparison overflowed; rescale the inputs.", call. = FALSE)
    }
  }
  switch(alternative, greater = minus >= 0, less = minus <= 0,
         two_sided = sign(minus) * sign(plus) >= 0)
}

# Find roots of the factorized cutoff equations prepared by module 07.
.tolerance_rational_partitions <- function(pair, family) {
  lapply(.adjust_rational_comparison(pair, family), function(factor) {
    if (!is.null(factor$center)) {
      roots <- factor$center + c(-factor$half_width, factor$half_width)
      if (any(!is.finite(roots)) || roots[1L] >= roots[2L]) {
        .abort("The cutoff-expanded interval cannot be represented at this scale; rescale or use higher precision.", call. = FALSE)
      }
      return(list(roots = roots, multiplicities = c(1L, 1L), leading = -1))
    }
    .tolerance_factor_partition(factor$coefficients, pair$root_tolerance, factor$composite)
  })
}

# Return one interior double per bounded interval, or NA for adjacent doubles.
.direct_bounded_midpoints <- function(roots) {
  lower <- roots[-length(roots)]
  upper <- roots[-1L]
  middle <- (lower + upper) / 2
  overflow <- is.infinite(middle)
  middle[overflow] <- lower[overflow] / 2 + upper[overflow] / 2
  middle[middle <= lower | middle >= upper] <- NA_real_
  middle
}

# Squaring and expanding a signed comparison can shift a quartic root
# by several ulps. Bracket isolated transitions with the original signed
# inequality and use the included double, since curve endpoints are closed.
.refine_signed_crossings <- function(events, pair, alternative) {
  roots <- events$root
  for (i in which(events$delta != 0)) {
    root <- roots[i]
    radius <- 128 * .Machine$double.eps * abs(root)
    if (radius == 0 || abs(root) > sqrt(.Machine$double.xmax) ||
        any(abs(roots[-i] - root) <= 2 * radius)) next
    step <- sign(events$delta[i]) * radius
    inside <- root + step
    outside <- root - step
    if (!.tolerance_pair_active(pair, inside, alternative) ||
        .tolerance_pair_active(pair, outside, alternative)) next
    repeat {
      mid <- outside + (inside - outside) / 2
      if (mid == outside || mid == inside) break
      if (.tolerance_pair_active(pair, mid, alternative)) inside <- mid else outside <- mid
    }
    events$root[i] <- inside
  }
  events
}

.tolerance_pair_events <- function(pair, alternative, midpoint_first = FALSE,
                                   randomized = FALSE) {
  # Equal squared scores throughout the domain imply either equal scores
  # or opposite scores. In a signed tail only the former are permanent ties.
  if (randomized && !pair$line &&
      any(vapply(pair$strict_factors, function(x) all(x == 0), logical(1L)))) {
    leading <- function(x) sign(utils::tail(.direct_polynomial_trim(x), 1L))
    pair$score_relation <- if (leading(pair$current) == leading(pair$identity)) "same" else "opposite"
  }
  if (identical(pair$score_relation, "same") ||
      (alternative == "two_sided" && identical(pair$score_relation, "opposite"))) {
    return(list(initial = 1L, events = .empty_direct_events(), tied = 1L))
  }
  if (identical(pair$score_relation, "opposite")) {
    # A positive common denominator leaves the sign rule dependent only on
    # the identity numerator, with a single shared root representation.
    pair$line <- TRUE
    pair$minus_a <- pair$minus_b <- -pair$identity
  }
  factor <- function(x, composite = FALSE) .tolerance_factor_partition(x, pair$root_tolerance, composite)
  identity <- factor(pair$identity)
  current <- factor(pair$current)
  if (pair$line) {
    composite <- !identical(pair$score_relation, "opposite")
    a <- list(factor(pair$minus_a, composite))
    if (alternative == "two_sided") a <- c(a, list(factor(pair$plus_a, TRUE)))
    b <- if (alternative == "two_sided") list() else list(factor(pair$minus_b, composite))
  } else if (!is.null(pair$strict_factors)) {
    a <- lapply(pair$strict_factors, factor)
    b <- a
  } else {
    a <- .tolerance_rational_partitions(pair, "a")
    b <- if (alternative == "two_sided") list() else .tolerance_rational_partitions(pair, "b")
  }
  all_factors <- c(a, b, if (alternative != "two_sided") list(identity, current))
  roots <- sort(unique(unlist(lapply(all_factors, function(x) x$roots))))
  sign_of <- function(parts, location, point) prod(vapply(parts, .tolerance_partition_sign,
    numeric(1L), location = location, point = point))
  active <- function(location, point = FALSE) {
    identity_sign <- .tolerance_partition_sign(identity, location, point)
    family_a <- alternative == "two_sided" ||
      (alternative == "greater" && identity_sign >= 0) ||
      (alternative == "less" && identity_sign <= 0)
    shifted <- sign_of(if (family_a) a else b, location, point)
    if (alternative == "two_sided") return(as.integer(shifted >= 0))
    if (pair$line) return(as.integer(if (alternative == "greater") shifted >= 0 else shifted <= 0))
    current_sign <- .tolerance_partition_sign(current, location, point)
    if (alternative == "greater") {
      if (family_a) return(as.integer(current_sign >= 0 && shifted >= 0))
      return(as.integer(current_sign >= 0 || shifted <= 0))
    }
    if (family_a) return(as.integer(current_sign <= 0 && shifted >= 0))
    as.integer(current_sign <= 0 || shifted <= 0)
  }
  if (midpoint_first && length(roots) > 1L) {
    middle <- .direct_bounded_midpoints(roots)
    interior <- !is.na(middle)
    bounded <- integer(length(middle))
    bounded[interior] <- vapply(middle[interior], function(beta) {
      .tolerance_pair_active(pair, beta, alternative)
    }, logical(1L))
    bounded[!interior] <- vapply(roots[-1L][!interior], active, integer(1L))
    states <- c(active(roots[1L]), bounded, active(Inf))
  } else {
    states <- vapply(c(roots, Inf), active, integer(1L))
  }
  if (!length(roots)) return(list(initial = states[1L], events = .empty_direct_events(), tied = 0L))
  points <- vapply(roots, active, integer(1L), point = TRUE)
  adjacent <- pmax(states[-length(states)], states[-1L])
  if (midpoint_first && !pair$line && pair$tolerance > 0 && alternative != "two_sided") {
    # A simple signed crossing cannot admit only its root. Check the
    # original inequality there, preserving repeated roots and numerator zeros.
    for (i in which(points > adjacent)) {
      root <- roots[i]
      identity_sign <- .tolerance_partition_sign(identity, root, point = TRUE)
      if (identity_sign == 0 || .tolerance_partition_sign(current, root, point = TRUE) == 0) next
      parts <- if ((alternative == "greater") == (identity_sign > 0)) a else b
      multiplicity <- sum(vapply(parts, function(part) {
        sum(part$multiplicities[part$roots == root])
      }, numeric(1L)))
      if (multiplicity == 1L) points[i] <- .tolerance_pair_active(pair, root, alternative)
    }
  }
  points <- pmax(points, adjacent)
  events <- data.frame(root = roots, delta = diff(states), extra = points - states[-1L])
  keep <- events$delta != 0 | events$extra != 0
  if (randomized) {
    # Preserve tangencies from above. Squared comparisons can also vanish
    # at opposite signs, which are irrelevant for a one-sided test.
    ties <- vapply(roots, function(root) {
      if (sign_of(a, root, TRUE) != 0) return(FALSE)
      pair$line || alternative == "two_sided" ||
        .tolerance_partition_sign(identity, root, TRUE) ==
        .tolerance_partition_sign(current, root, TRUE)
    }, logical(1L))
    keep <- keep | ties
  }
  events <- events[keep, , drop = FALSE]
  if (midpoint_first && !pair$line && pair$tolerance > 0 && alternative != "two_sided") {
    events <- .refine_signed_crossings(events, pair, alternative)
  }
  list(initial = states[1L], events = events, tied = 0L)
}

.build_tolerance_pvalue_curve <- function(statistic, alternative, use_fast = TRUE,
                                          prepared = NULL, randomized = FALSE) {
  if (!is.null(statistic[["integer_numerator"]])) {
    certificate <- if (is.null(prepared)) statistic$integer_numerator else
      prepared$coefficients
    tolerance <- if (is.null(prepared)) statistic$comparison_tolerance else
      prepared$tolerance
    curve <- .build_certified_affine_curve(certificate$b, certificate$m,
      tolerance, alternative, randomized)
    if (!is.null(curve)) return(curve)
  }
  statistic <- .integer_numerator_statistic(statistic)
  if (!is.null(prepared) && identical(prepared$representation, "rational")) {
    statistic <- .adjusted_rational_statistic(prepared)
  }
  comparison <- statistic[["comparison"]]
  if (!is.null(comparison)) .check_direct_denominator_domain(comparison)
  if (statistic$type == "quadratic") alternative <- "greater"
  count <- if (is.null(comparison)) length(statistic$b) else ncol(comparison$numerator)
  affine <- statistic$type == "line" &&
    (is.null(comparison) || comparison$denominator_type %in% c("constant", "numeric"))
  if (use_fast && affine) {
    batch <- if (!is.null(prepared) && identical(prepared$representation, "affine"))
      prepared$coefficients else .tolerance_affine_batch(statistic, alternative)
    if (!is.null(batch)) {
      events <- if (!is.null(batch$minus_b)) {
        .tolerance_signed_line_events(batch, alternative)
      } else {
        .direct_line_events(batch$minus[, -1L, drop = FALSE],
                            batch$plus[, -1L, drop = FALSE], alternative)
      }
      if (!is.null(events)) {
        if (randomized) {
          return(.tolerance_events_curve(1L + events$initial, events$events,
                                         count, 1L + events$tied))
        }
        events$events <- events$events[events$events$delta != 0 | events$events$extra != 0, , drop = FALSE]
        return(.tolerance_events_curve(1L + events$initial, events$events, count))
      }
    }
  }
  midpoint_first <- identical(comparison$denominator_rule, "annihilate_x1")
  pairs <- lapply(seq_len(count)[-1L], function(g) {
    pair <- if (!is.null(prepared) && identical(prepared$representation, "quadratic") &&
                !is.null(prepared$current)) .adjusted_quadratic_pair(prepared, g) else
      .tolerance_pair(statistic, g)
    if (randomized && !pair$line && is.null(pair$strict_factors)) {
      pair$strict_factors <- .direct_rational_comparison_factors(comparison, g)
    }
    .tolerance_pair_events(pair, alternative, midpoint_first, randomized)
  })
  initial <- 1L + sum(vapply(pairs, function(x) x$initial, integer(1L)))
  events <- do.call(rbind, lapply(pairs, function(x) x$events))
  permanent_ties <- if (randomized) 1L + sum(vapply(pairs, `[[`, integer(1L), "tied"))
  .tolerance_events_curve(initial, events, count, permanent_ties)
}

# For greater, use A = current - (1-tau)*reference where the identity is
# nonnegative, and B = (1-tau)*current - reference elsewhere. Negating all
# three lines gives the corresponding less test. At the identity root use A
# and include ties from either neighboring interval, as in the scalar sweep.
.tolerance_signed_line_events <- function(batch, alternative) {
  columns <- which(!batch$tied[-1L]) + 1L
  tied_count <- length(batch$tied) - 1L - length(columns)
  if (!length(columns)) return(list(initial = tied_count, events = .empty_direct_events()))

  # Orient both tails as nonnegative comparisons. Keep the generic builder's
  # range checks on the current score, even though its root cannot change an
  # affine comparison by itself. Replay unsafe roots in per-permutation order.
  direction <- if (alternative == "greater") 1 else -1
  factor <- function(lines) .direct_affine_factor(direction * lines, TRUE, fallback = TRUE)
  identity <- factor(matrix(batch$identity, 2L))
  a <- factor(batch$minus_a[, columns, drop = FALSE])
  b <- factor(batch$minus_b[, columns, drop = FALSE])
  if (is.null(identity) || is.null(a) || is.null(b) ||
      is.null(factor(batch$current[, columns, drop = FALSE]))) return(NULL)

  split_root <- identity$root
  use_a_left <- identity$left_sign >= 0
  left <- if (use_a_left) a else b
  right <- if (use_a_left) b else a
  from_left <- left$root < split_root
  from_right <- is.finite(right$root) & right$root > split_root
  roots <- c(left$root[from_left], right$root[from_right])
  descending <- c(left$left_sign[from_left], right$left_sign[from_right]) > 0
  delta <- 1L - 2L * descending
  extra <- as.integer(descending)

  if (is.finite(split_root)) {
    # Crossing a factor's root flips its state. Strict/inclusive comparisons
    # below distinguish the intervals immediately before and after the split.
    before <- xor(left$left_sign >= 0, left$root < split_root)
    after <- xor(right$left_sign >= 0, right$root <= split_root)
    at <- a$root == split_root | xor(a$left_sign >= 0, a$root < split_root)
    roots <- c(roots, split_root)
    delta <- c(delta, sum(after) - sum(before))
    extra <- c(extra, sum((before | at) & !after))
  }
  roots[roots == 0] <- 0
  list(initial = tied_count + sum(left$left_sign >= 0),
       events = data.frame(root = roots, delta = delta, extra = extra))
}
