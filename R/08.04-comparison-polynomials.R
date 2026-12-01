# Polynomial arithmetic for the direct OLS statistic comparisons.

# Remove exact trailing zeros only: a tiny leading coefficient can imply a
# genuine distant crossing and must not be removed by a root tolerance.
.direct_polynomial_trim <- function(coefficients) {
  last <- utils::tail(which(coefficients != 0), 1L)
  if (!length(last)) return(0)
  coefficients[seq_len(last)]
}

# Evaluate a polynomial's sign without overflowing at large null values.
.direct_polynomial_sign <- function(coefficients, beta) {
  coefficients <- .direct_polynomial_trim(coefficients)
  scale <- max(abs(coefficients))
  if (scale == 0) return(0)
  coefficients <- coefficients / scale
  if (abs(beta) <= 1) return(sign(.poly_eval(coefficients, beta)))
  degree <- length(coefficients) - 1L
  sign(.poly_eval(rev(coefficients), 1 / beta)) * sign(beta)^degree
}

# Stable real roots for degrees up to four, with variable scaling for polyroot.
# The tolerance concerns root locations, never equality of statistic gaps.
.direct_polynomial_roots <- function(coefficients, tolerance) {
  coefficients <- .direct_polynomial_trim(coefficients)
  if (length(coefficients) <= 1L) return(numeric(0L))
  if (any(!is.finite(coefficients))) {
    .abort("Comparison polynomial overflowed. Rescale the inputs.", call. = FALSE)
  }
  if (coefficients[[1L]] == 0) {
    return(sort(unique(c(0, .direct_polynomial_roots(coefficients[-1L], tolerance)))))
  }
  if (length(coefficients) == 2L) {
    root <- -coefficients[[1L]] / coefficients[[2L]]
    if (root == 0) {
      .abort("A nonzero comparison root underflowed to zero. Rescale the inputs.",
             call. = FALSE)
    }
    return(.check_direct_roots(root))
  }

  degree <- length(coefficients) - 1L
  if (degree == 2L) return(.direct_quadratic_roots(coefficients))
  log_scale <- (log(abs(coefficients[[1L]])) -
                  log(abs(coefficients[[degree + 1L]]))) / degree
  powers <- 0:degree
  log_coefficients <- log(abs(coefficients)) + powers * log_scale
  scaled <- sign(coefficients) * exp(log_coefficients - max(log_coefficients))
  if (any(scaled == 0 & coefficients != 0)) {
    .abort("Comparison polynomial scaling underflowed. Rescale the inputs.",
           call. = FALSE)
  }
  .check_direct_polynomial_root_condition(scaled)
  roots <- polyroot(scaled)
  roots <- Re(roots[abs(Im(roots)) <= tolerance * pmax(1, abs(Re(roots)))])
  roots <- roots * exp(log_scale)
  if (any(roots == 0)) {
    .abort("A nonzero comparison root underflowed to zero. Rescale the inputs.",
           call. = FALSE)
  }
  # Newton refinement is bounded and stops if it cannot reduce the residual.
  derivative <- coefficients[-1L] * seq_len(degree)
  for (i in seq_along(roots)) {
    for (iteration in seq_len(3L)) {
      value <- .poly_eval(coefficients, roots[[i]])
      slope <- .poly_eval(derivative, roots[[i]])
      candidate <- roots[[i]] - value / slope
      if (!is.finite(candidate) || !is.finite(value) || slope == 0 ||
          abs(.poly_eval(coefficients, candidate)) >= abs(value)) break
      roots[[i]] <- candidate
    }
  }
  sort(unique(.check_direct_roots(roots)))
}

# A floating quartic solver can split a multiple real root or lose it as a
# complex pair. If a near-real stationary point is indistinguishable from a
# zero at arithmetic error scale, fail closed instead of creating/missing a
# singleton. This is a numerical ambiguity guard, not an exact root certificate.
.check_direct_polynomial_root_condition <- function(coefficients) {
  degree <- length(coefficients) - 1L
  critical <- polyroot(coefficients[-1L] * seq_len(degree))
  near_real <- abs(Im(critical)) <=
    32 * .Machine$double.eps^(1 / degree) * pmax(1, abs(Re(critical)))
  for (point in Re(critical[near_real])) {
    if (!is.finite(point)) next
    # Reciprocal evaluation bounds powers and avoids overflow far from zero.
    if (abs(point) > 1) {
      terms <- rev(coefficients) * (1 / point)^(0:degree)
    } else {
      terms <- coefficients * point^(0:degree)
    }
    bound <- 128 * .Machine$double.eps * sum(abs(terms))
    if (abs(sum(terms)) <= bound) {
      .abort("A higher-degree comparison polynomial has an unresolved repeated ",
             "or near-repeated root. The direct curve cannot certify its ",
             "boundary in double precision; use higher-precision validation.",
             call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Split a bounded product into a rounded value and its rounding error.
# Inputs here are power-of-two-scaled quadratic coefficients (absolute value
# at most four), so Dekker splitting cannot overflow. Subnormal terms can lose
# relative accuracy; the solver rejects an unresolved all-underflow case.
.direct_two_product <- function(x, y) {
  product <- x * y
  split <- 134217729
  x_split <- split * x
  x_high <- x_split - (x_split - x)
  x_low <- x - x_high
  y_split <- split * y
  y_high <- y_split - (y_split - y)
  y_low <- y - y_high
  error <- ((x_high * y_high - product) + x_high * y_low +
              x_low * y_high) + x_low * y_low
  c(product, error)
}

# Preserve exact binary coefficient relations when locating quadratic roots.
# Log/exp rescaling can turn (beta - 2)^2 into a polynomial with a negative
# discriminant and silently lose an isolated equality. Binary scaling and a
# compensated discriminant avoid that change without clipping small negatives.
.direct_quadratic_roots <- function(coefficients) {
  exponent <- min(1023, floor(log2(max(abs(coefficients)))))
  scaled <- coefficients / 2^exponent
  if (any(scaled == 0 & coefficients != 0)) {
    .abort("Quadratic coefficient scaling underflowed. Rescale the inputs.",
           call. = FALSE)
  }
  c <- scaled[[1L]]
  b <- scaled[[2L]]
  a <- scaled[[3L]]
  square <- .direct_two_product(b, b)
  cross <- .direct_two_product(2 * a, 2 * c)
  high <- square[[1L]] - cross[[1L]]
  virtual <- square[[1L]] - high
  low <- (square[[1L]] - (high + virtual)) +
    (virtual - cross[[1L]]) + square[[2L]] - cross[[2L]]
  discriminant <- high + low
  if (discriminant == 0 && square[[1L]] == 0 && cross[[1L]] == 0 &&
      (b != 0 || (a != 0 && c != 0))) {
    .abort("Quadratic discriminant underflowed. Rescale the inputs.", call. = FALSE)
  }
  if (discriminant < 0) return(numeric(0L))
  if (discriminant == 0) {
    return(.check_direct_roots(-b / (2 * a)))
  }
  q <- -0.5 * (b + if (b >= 0) sqrt(discriminant) else -sqrt(discriminant))
  roots <- c(q / a, c / q)
  if (any(roots == 0)) {
    .abort("A nonzero comparison root underflowed to zero. Rescale the inputs.",
           call. = FALSE)
  }
  sort(unique(.check_direct_roots(roots)))
}

# An unrepresentable crossing is not a parallel comparison.
.check_direct_roots <- function(roots) {
  if (any(!is.finite(roots))) {
    .abort("A direct-comparison crossing is outside the finite numeric range. ",
           "Rescale the tested regressor.", call. = FALSE)
  }
  roots
}

# Representatives avoid midpoint overflow and a unit step that rounds away.
.direct_interval_representatives <- function(roots) {
  if (!length(roots)) return(0)
  left <- roots[[1L]] - max(1, abs(roots[[1L]]) / 2)
  last <- utils::tail(roots, 1L)
  right <- last + max(1, abs(last) / 2)
  if (!is.finite(left)) left <- -.Machine$double.xmax
  if (!is.finite(right)) right <- .Machine$double.xmax
  middle <- if (length(roots) > 1L) roots[-length(roots)] / 2 + roots[-1L] / 2 else
    numeric(0L)
  if (left >= roots[[1L]] || right <= last ||
      (length(middle) && any(middle <= roots[-length(roots)] |
                              middle >= roots[-1L]))) {
    .abort("Distinct comparison roots have no representable interior point. ",
           "The floating-point curve cannot resolve this interval; rescale ",
           "the tested regressor or use higher precision.", call. = FALSE)
  }
  c(left, middle, right)
}

# Difference-first quartic for squared studentized-statistic comparisons.
.direct_pair_polynomial <- function(comparison, g) {
  identity <- comparison$identity
  gap <- comparison$numerator[1:2, g]
  total <- comparison$numerator[3:4, g]
  .poly_subtract(
    .direct_polynomial_product(comparison$denominator[, 1L],
                               .direct_polynomial_product(gap, total)),
    .direct_polynomial_product(.direct_polynomial_product(identity, identity),
                   comparison$denominator_delta[, g])
  )
}

# Do not let an unrepresentable nonzero product become an exact coefficient
# zero or a low-precision subnormal. This is conservative rejection, not a
# change in statistical normalization. Zero operands remain exactly zero.
.direct_checked_product_r <- function(left, right) {
  product <- left * right
  if (any(!is.finite(product))) {
    .abort("Direct comparison product overflowed. Rescale the inputs.", call. = FALSE)
  }
  if (any(left != 0 & right != 0 & abs(product) < .Machine$double.xmin)) {
    .abort("Direct comparison product underflowed or entered the subnormal ",
           "range. Rescale the inputs; a reliable curve cannot be computed ",
           "at this scale in double precision.", call. = FALSE)
  }
  product
}

# Products are checked before accumulation so disappearing low-order quartic
# coefficients cannot introduce artificial zero roots.
.direct_polynomial_product <- function(left, right) {
  result <- numeric(length(left) + length(right) - 1L)
  for (j in seq_along(left)) {
    positions <- j + seq_along(right) - 1L
    result[positions] <- result[positions] +
      .direct_checked_product(left[[j]], right)
  }
  if (any(!is.finite(result))) {
    .abort("Comparison polynomial overflowed. Rescale the inputs.", call. = FALSE)
  }
  result
}

# A compensated discriminant distinguishes an exact stored quadratic square
# from two roots that merely round to the same numeric value.
.tolerance_square_factor <- function(coefficients) {
  coefficients <- .direct_polynomial_trim(coefficients)
  if (length(coefficients) != 3L) return(NULL)
  exponent <- min(1023, floor(log2(max(abs(coefficients)))))
  scaled <- coefficients / 2^exponent
  square <- .direct_two_product(scaled[2L], scaled[2L])
  cross <- .direct_two_product(2 * scaled[3L], 2 * scaled[1L])
  high <- square[1L] - cross[1L]
  virtual <- square[1L] - high
  low <- (square[1L] - (high + virtual)) + (virtual - cross[1L]) + square[2L] - cross[2L]
  if (high + low != 0) return(NULL)
  root <- .direct_quadratic_roots(coefficients)
  list(root = root, leading = coefficients[3L])
}

# Sign partitions retain root multiplicity, avoiding unrepresentable numeric
# midpoints between adjacent boundaries. Composite near-double quadratics fail
# closed unless a separate structural factorization preserves their shift.
.tolerance_factor_partition <- function(coefficients, root_tolerance, composite = FALSE) {
  coefficients <- .direct_polynomial_trim(coefficients)
  degree <- length(coefficients) - 1L
  if (degree == 0L) return(list(roots = numeric(0L), multiplicities = integer(0L),
                                leading = sign(coefficients[1L])))
  zeros <- which(coefficients != 0)[1L] - 1L
  if (zeros > 0L) {
    remaining <- .tolerance_factor_partition(coefficients[-seq_len(zeros)], root_tolerance, composite)
    return(list(roots = c(0, remaining$roots), multiplicities = c(zeros, remaining$multiplicities),
                leading = remaining$leading))
  }
  if (composite && degree == 2L) {
    .check_direct_polynomial_root_condition(coefficients / max(abs(coefficients)))
  }
  roots <- .direct_polynomial_roots(coefficients, root_tolerance)
  multiplicities <- rep(1L, length(roots))
  if (degree == 2L && length(roots) == 1L) {
    if (is.null(.tolerance_square_factor(coefficients))) {
      .abort("Two distinct comparison roots cannot be represented separately; rescale or use higher precision.", call. = FALSE)
    }
    multiplicities[] <- 2L
  }
  list(roots = roots, multiplicities = multiplicities, leading = sign(utils::tail(coefficients, 1L)))
}

.tolerance_partition_sign <- function(partition, location, point = FALSE) {
  if (point && any(partition$roots == location)) return(0)
  right <- if (point) partition$roots > location else partition$roots >= location
  partition$leading * (-1)^sum(partition$multiplicities[right])
}

# Deduplicate finite roots within tolerance.
.unique_sorted_finite_roots <- function(roots, tolerance) {
  roots <- roots[is.finite(roots) & !is.nan(roots)]
  if (length(roots) == 0L) {
    return(numeric(0L))
  }

  roots <- sort(roots)
  out <- roots[[1L]]
  for (root in roots[-1L]) {
    if (abs(root - out[[length(out)]]) > tolerance) {
      out <- c(out, root)
    }
  }

  out
}

# Pad polynomial coefficients to a fixed length.
.poly_pad <- function(coefs, n) {
  c(coefs, rep(0, n - length(coefs)))
}

# Subtract polynomials stored in ascending coefficient order.
.poly_subtract <- function(left, right) {
  n <- max(length(left), length(right))
  .poly_pad(left, n) - .poly_pad(right, n)
}

# Evaluate an ascending-order polynomial by Horner's rule.
.poly_eval <- function(coefs, x) {
  out <- rep(0, length(x))
  for (i in rev(seq_along(coefs))) {
    out <- out * x + coefs[[i]]
  }

  out
}
