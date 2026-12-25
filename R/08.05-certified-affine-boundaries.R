# Exact finite-binary64 decisions for bounded integer affine score banks.
# Error-free expansions retain the cutoff products; displayed breakpoints are
# the greatest binary64 values no larger than their exact rational crossings.
# Thus bounds approximate real crossings, while their point metadata preserves
# the documented decision rule at every representable finite null value.

# TwoSum and grow-expansion use nonoverlapping components, smallest first.
.certified_two_sum <- function(left, right) {
  value <- left + right
  if (!is.finite(value)) {
    .abort("Certified affine addition overflowed. Rescale the inputs.", call. = FALSE)
  }
  right_virtual <- value - left
  error <- (left - (value - right_virtual)) + (right - right_virtual)
  c(error, value)
}

.certified_expansion_add <- function(expansion, value) {
  output <- numeric(0L)
  carry <- value
  for (component in expansion) {
    pair <- .certified_two_sum(carry, component)
    if (pair[[1L]] != 0) output <- c(output, pair[[1L]])
    carry <- pair[[2L]]
  }
  if (carry != 0 || !length(output)) output <- c(output, carry)
  output
}

.certified_expansion_sum <- function(values) {
  output <- 0
  for (value in values) output <- .certified_expansion_add(output, value)
  output
}

# These bounds keep every Dekker partial product and its error normal. They
# are wider than the ranges reached by the bounded certificate below.
.certified_product <- function(left, right) {
  if (left == 0 || right == 0) return(c(0, 0))
  if (any(!is.finite(c(left, right))) ||
      any(abs(c(left, right)) < 2^-450 | abs(c(left, right)) > 2^450)) {
    .abort("Certified affine product is outside its safe range. Rescale the inputs.",
           call. = FALSE)
  }
  pair <- .direct_two_product(left, right)
  c(pair[[2L]], pair[[1L]])
}

.certified_expansion_scale <- function(expansion, multiplier) {
  output <- 0
  for (component in expansion) {
    for (value in .certified_product(component, multiplier)) {
      output <- .certified_expansion_add(output, value)
    }
  }
  output
}

.certified_expansion_sign <- function(expansion) {
  sign(expansion[[length(expansion)]])
}

# Exact sign of an affine expansion at a finite stored binary64 beta. A wide
# exponent separation proves dominance before any dangerous beta product.
.certified_affine_sign <- function(factor, beta) {
  constant_sign <- .certified_expansion_sign(factor$constant)
  slope_sign <- .certified_expansion_sign(factor$slope)
  if (beta == 0 || slope_sign == 0) return(constant_sign)
  product_sign <- sign(beta) * slope_sign
  if (constant_sign == 0 || constant_sign == product_sign) return(product_sign)
  constant_top <- abs(factor$constant[[length(factor$constant)]])
  slope_top <- abs(factor$slope[[length(factor$slope)]])
  log_ratio <- log2(abs(beta)) + log2(slope_top) - log2(constant_top)
  # Each nonoverlapping expansion lies within a factor of two of its top
  # component. A factor of sixteen therefore leaves a strict dominance gap.
  if (log_ratio > 4) return(product_sign)
  if (log_ratio < -4) return(constant_sign)
  value <- factor$constant
  for (component in .certified_expansion_scale(factor$slope, beta)) {
    value <- .certified_expansion_add(value, component)
  }
  .certified_expansion_sign(value)
}

# Adjacent binary64 values, without dependencies or assumptions about host endian.
.certified_next_double <- function(value, direction = 1L) {
  if (length(value) != 1L || is.na(value) || !direction %in% c(-1L, 1L)) {
    .abort("Invalid adjacent-double request.", call. = FALSE)
  }
  if (is.infinite(value)) {
    return(if (sign(value) == direction) value else sign(value) * .Machine$double.xmax)
  }
  if (value == 0) return(direction * .Machine$double.xmin * .Machine$double.eps)
  bytes <- as.integer(writeBin(value, raw(), size = 8L, endian = "little"))
  increment <- if (sign(value) == direction) 1L else -1L
  for (index in seq_len(8L)) {
    next_byte <- bytes[[index]] + increment
    bytes[[index]] <- next_byte %% 256L
    if (next_byte >= 0 && next_byte < 256L) break
  }
  readBin(as.raw(bytes), what = "double", n = 1L, size = 8L, endian = "little")
}

# Return the exact root if representable, otherwise its lower binary64 neighbor.
# The initial division is only an approximation; exact signs certify the bracket.
.certified_affine_root_floor <- function(factor) {
  slope_sign <- .certified_expansion_sign(factor$slope)
  if (slope_sign == 0) return(numeric(0L))
  if (.certified_expansion_sign(factor$constant) == 0) return(0)
  candidate <- -sum(factor$constant) / sum(factor$slope)
  if (!is.finite(candidate) || candidate == 0) {
    .abort("Certified affine root is outside its representable range.", call. = FALSE)
  }
  location <- .certified_affine_sign(factor, candidate) * slope_sign
  if (location == 0) return(candidate)
  direction <- if (location < 0) 1L else -1L
  previous <- candidate
  for (step in seq_len(16L)) {
    candidate <- .certified_next_double(previous, direction)
    next_location <- .certified_affine_sign(factor, candidate) * slope_sign
    if (next_location == 0) return(candidate)
    if (next_location != location) return(min(previous, candidate))
    previous <- candidate
  }
  .abort("Certified affine root could not be bracketed safely.", call. = FALSE)
}

# Form integer base + multiplier * integer adjustment without rounding the sum.
.certified_affine_factor <- function(base, adjustment = c(0, 0), multiplier = 0) {
  list(constant = .certified_expansion_sum(c(base[[1L]],
         .certified_product(multiplier, adjustment[[1L]]))),
       slope = .certified_expansion_sum(c(base[[2L]],
         .certified_product(multiplier, adjustment[[2L]]))))
}

.certified_affine_pair <- function(identity, current, tolerance, alternative) {
  first <- .certified_affine_factor(current - identity, identity, tolerance)
  second <- if (alternative == "two_sided") {
    .certified_affine_factor(current + identity, identity, -tolerance)
  } else .certified_affine_factor(current - identity, current, -tolerance)
  list(first = first, second = second,
       identity = .certified_affine_factor(identity), alternative = alternative)
}

# As above, but retain the low terms of weighted outcomes through both the
# subtraction and the relative cutoff. Integer slope sums are still exact.
.expanded_affine_pair <- function(bank, g, tolerance, alternative) {
  b <- bank$b
  m <- bank$m
  factor <- function(direction, ref, cutoff) {
    list(constant = .certified_expansion_sum(c(b[[g]], direction * b[[1L]],
           .certified_expansion_scale(b[[ref]], cutoff))),
         slope = .certified_expansion_sum(c(m[g] + direction * m[1L],
           .certified_product(m[ref], cutoff))))
  }
  list(first = factor(-1, 1L, tolerance),
       second = if (alternative == "two_sided") factor(1, 1L, -tolerance) else
         factor(-1, g, -tolerance),
       identity = list(constant = b[[1L]], slope = m[1L]), alternative = alternative)
}

.certified_affine_pair_sign <- function(pair, beta) {
  first <- .certified_affine_sign(pair$first, beta)
  if (pair$alternative == "two_sided") {
    return(as.integer(first * .certified_affine_sign(pair$second, beta)))
  }
  identity <- .certified_affine_sign(pair$identity, beta)
  if (pair$alternative == "greater") {
    selected <- if (identity >= 0) first else .certified_affine_sign(pair$second, beta)
    return(as.integer(selected))
  }
  selected <- if (identity <= 0) first else .certified_affine_sign(pair$second, beta)
  as.integer(-selected)
}

.certified_affine_pair_active <- function(pair, beta) {
  as.integer(.certified_affine_pair_sign(pair, beta) >= 0L)
}

# Local candidates are at most three coordinates per pair. Adjacent coordinates
# have no finite binary64 interior; the left point supplies a consistent empty
# cell value, while explicit point metadata remains authoritative at both ends.
.certified_affine_pair_events <- function(pair, randomized = FALSE) {
  roots <- c(.certified_affine_root_floor(pair$first),
             .certified_affine_root_floor(pair$second))
  if (pair$alternative != "two_sided") {
    roots <- c(roots, .certified_affine_root_floor(pair$identity))
  }
  roots <- sort(unique(roots))
  if (!length(roots)) {
    state <- .certified_affine_pair_sign(pair, 0)
    return(list(initial = as.integer(state >= 0L), initial_equal = as.integer(state == 0L),
                events = .empty_direct_events()))
  }
  point_sign <- vapply(roots, function(beta) .certified_affine_pair_sign(pair, beta), integer(1L))
  representatives <- c(roots[[1L]] - max(1, abs(roots[[1L]])),
                       numeric(max(0L, length(roots) - 1L)),
                       roots[[length(roots)]] + max(1, abs(roots[[length(roots)]])))
  if (length(roots) > 1L) {
    for (index in seq_len(length(roots) - 1L)) {
      midpoint <- roots[[index]] + (roots[[index + 1L]] - roots[[index]]) / 2
      if (midpoint <= roots[[index]]) midpoint <- .certified_next_double(roots[[index]], 1L)
      if (midpoint >= roots[[index + 1L]]) midpoint <- roots[[index]]
      representatives[[index + 1L]] <- midpoint
    }
  }
  signs <- vapply(representatives, function(beta) .certified_affine_pair_sign(pair, beta), integer(1L))
  states <- as.integer(signs >= 0L)
  events <- data.frame(root = roots, delta = diff(states), extra = (point_sign >= 0L) - states[-1L])
  keep <- events$delta != 0L | events$extra != 0L
  if (randomized) {
    equal <- as.integer(signs == 0L)
    events$equal_delta <- diff(equal)
    events$equal_extra <- (point_sign == 0L) - equal[-1L]
    keep <- keep | events$equal_delta != 0L | events$equal_extra != 0L
  }
  list(initial = states[[1L]], initial_equal = as.integer(signs[[1L]] == 0L),
       events = events[keep, , drop = FALSE])
}

# For 0 < tau < 2^-300, the same binary64 decisions follow at 2^-300
# unless the cutoff can move a zero crossing away from zero or infinity.
# Each factor is a+b*beta + tau*(c+d*beta). If a,b are nonzero integers,
# |a+b*beta| dominates the adjustment outside [2^-51,2^51] in |beta|.
# Inside, every beta is a multiple of 2^-103, while |c+d*beta| < 2^100.
# Hence a nonzero ordinary factor keeps its sign and at an exact zero
# the adjustment's sign is independent of the positive cutoff magnitude.
.certified_affine_cutoff <- function(constant, coefficient, tolerance, alternative) {
  minimum <- 2^-300
  if (tolerance == 0 || tolerance >= minimum) return(tolerance)
  unsafe <- function(a, b, c, d) {
    any((a == 0 & b != 0 & c != 0) | (a != 0 & b == 0 & d != 0))
  }
  difference_b <- constant - constant[1L]
  difference_m <- coefficient - coefficient[1L]
  if (unsafe(difference_b, difference_m, constant[1L], coefficient[1L]))
    return(NA_real_)
  if (alternative == "two_sided") {
    if (unsafe(constant + constant[1L], coefficient + coefficient[1L],
               constant[1L], coefficient[1L])) return(NA_real_)
  } else if (unsafe(difference_b, difference_m, constant, coefficient)) return(NA_real_)
  minimum
}

# NULL means outside this bounded certificate, so callers retain generic paths.
# The event sweep is O(G log G), not a scan of all actions at every breakpoint.
.build_certified_affine_curve <- function(constant, coefficient, tolerance, alternative,
                                          randomized = FALSE) {
  if (!is.numeric(constant) || !is.numeric(coefficient) ||
      length(constant) != length(coefficient) || !length(constant) ||
      any(!is.finite(c(constant, coefficient))) ||
      any(c(constant, coefficient) != trunc(c(constant, coefficient))) ||
      any(abs(c(constant, coefficient)) > 2^48) ||
      length(tolerance) != 1L || !is.finite(tolerance) || tolerance < 0 || tolerance >= 1) return(NULL)
  alternative <- match.arg(alternative, c("two_sided", "less", "greater"))
  if (randomized && tolerance != 0) {
    .abort("Randomized ranks require zero comparison tolerance.", call. = FALSE)
  }
  # The certified range allows sums and differences exceeding R's integer range.
  constant <- as.double(constant)
  coefficient <- as.double(coefficient)
  tolerance <- .certified_affine_cutoff(constant, coefficient, tolerance, alternative)
  if (is.na(tolerance)) return(NULL)
  count <- length(constant)
  identity <- c(constant[[1L]], coefficient[[1L]])
  pairs <- lapply(seq_len(count)[-1L], function(index) {
    .certified_affine_pair_events(.certified_affine_pair(
      identity, c(constant[[index]], coefficient[[index]]), tolerance, alternative), randomized)
  })
  .certified_affine_sweep(pairs, randomized)
}

.certified_affine_sweep <- function(pairs, randomized) {
  count <- length(pairs) + 1L
  initial <- 1L + sum(vapply(pairs, function(pair) pair$initial, integer(1L)))
  if (randomized) {
    equal <- 1L + sum(vapply(pairs, function(pair) pair$initial_equal, integer(1L)))
    point_equal <- integer()
  }
  events <- do.call(rbind, lapply(pairs, function(pair) pair$events))
  roots <- numeric()
  counts <- initial
  point_counts <- integer()
  if (is.null(events) || !nrow(events)) {
    keep <- logical()
  } else {
    roots <- sort(unique(events$root))
    groups <- match(events$root, roots)
    totals <- rowsum(events[, -1L, drop = FALSE], groups)
    counts <- cumsum(c(as.double(initial), totals$delta))
    point_counts <- counts[-1L] + totals$extra
    keep <- counts[-length(counts)] != counts[-1L] | point_counts != counts[-1L]
    if (randomized) {
      equal <- cumsum(c(as.double(equal), totals$equal_delta))
      point_equal <- equal[-1L] + totals$equal_extra
    }
  }
  curve <- .make_pvalue_curve(roots[keep], c(initial, counts[-1L][keep]), count)
  attr(curve, "boundary_rank_counts") <- data.frame(beta = roots[keep], rank = point_counts[keep])
  attr(curve, "certified_action_count") <- count
  curve <- .check_pvalue_curve(curve)
  if (randomized) {
    attr(curve, "randomization_action_count") <- count
    attr(curve, "randomization_counts") <- .randomization_counts(
      roots, counts - equal, equal, point_counts - point_equal, point_equal)
  }
  curve
}

# For opposite scores with one valid positive denominator, every supported
# cutoff gives the same signed decision. The identity decreases through zero.
.paired_ols_curve <- function(boundary, alternative, randomized = FALSE) {
  if (alternative == "two_sided") {
    curve <- .make_pvalue_curve(numeric(), 2L, 2L)
    points <- data.frame(beta = numeric(), rank = integer())
  } else {
    left <- if (alternative == "greater") 1L else 2L
    curve <- .make_pvalue_curve(boundary$floor, c(left, 3L - left), 2L)
    points <- data.frame(beta = boundary$floor, rank = if (boundary$exact) 2L else left)
  }
  attr(curve, "boundary_rank_counts") <- points
  attr(curve, "certified_action_count") <- 2L
  curve <- .check_pvalue_curve(curve)
  if (randomized) {
    # Opposite scores always tie in magnitude; for signed tests they can
    # tie only at an exactly representable zero of the identity line.
    if (alternative == "two_sided") {
      counts <- .randomization_counts(numeric(), 0L, 2L, integer(), integer())
    } else {
      point_equal <- if (boundary$exact) 2L else 1L
      counts <- .randomization_counts(boundary$floor, c(left - 1L, 2L - left),
        c(1L, 1L), points$rank - point_equal, point_equal)
    }
    attr(curve, "randomization_action_count") <- 2L
    attr(curve, "randomization_counts") <- counts
  }
  curve
}

# Use authoritative stored integer counts, not rounded displayed p-values,
# to compare exact rank fractions with the supplied binary64 alpha.
.exact_curve_above_alpha <- function(pvalue_curve, values, alpha) {
  certified_count <- attr(pvalue_curve, "certified_action_count", exact = TRUE)
  if (!is.null(certified_count)) {
    return(.certified_rank_above_alpha(round(values * certified_count),
                                      certified_count, alpha))
  }
  # Earlier exact fits stored rank counts under these attribute names.
  count <- attr(pvalue_curve, "exact_action_count", exact = TRUE)
  if (is.null(count)) return(values > alpha)
  ranks <- attr(pvalue_curve, "exact_rank_counts", exact = TRUE)
  positions <- match(values, pvalue_curve$pvals)
  if (is.null(ranks) || anyNA(positions)) .abort("Missing exact rank-count metadata.", call. = FALSE)
  .certified_rank_above_alpha(ranks[positions], count, alpha)
}

# Compare exact integer ranks with the stored binary64 alpha without GMP.
# The count is bounded by curve validation. Only a product rounded onto an
# integer can obscure the comparison; its error-free low part resolves that tie.
.certified_rank_above_alpha <- function(ranks, count, alpha) {
  threshold <- .direct_two_product(count, alpha)
  ranks > threshold[[1L]] |
    (ranks == threshold[[1L]] & threshold[[2L]] < 0)
}
