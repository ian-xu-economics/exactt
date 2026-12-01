# Limit each observation-by-action temporary to 256 KiB of doubles, or one
# action when the input vector alone is larger.
.direct_batch_size <- function(n) max(1L, 32768L %/% n)

# Sum cancellation-prone columns by binary exponent bands. The integer
# digits in each band, including carries, sum exactly even when R has no
# wider long double. Work across all affected permutations at once.
.direct_compensated_sums <- function(terms) {
  invalid <- colSums(!is.finite(terms)) > 0
  terms[, invalid] <- 0
  bits <- 51L - ceiling(log2(nrow(terms)))
  digits <- list()
  exponents <- integer()
  largest <- max(abs(terms))
  while (largest > 0) {
    exponent <- max(-1074L, floor(log2(largest)) - bits + 1L)
    unit <- 2^exponent
    part <- trunc(terms / unit)
    digits[[length(digits) + 1L]] <- colSums(part)
    exponents <- c(exponents, exponent)
    terms <- terms - part * unit
    largest <- max(abs(terms))
  }

  # Carry into higher bands before rounding. Otherwise a large positive
  # band and a large negative band can obscure a much smaller exact residue.
  result <- numeric(ncol(terms))
  for (i in rev(seq_along(digits))) {
    current <- digits[[i]]
    if (i > 1L) {
      ratio <- 2^(exponents[i] - exponents[i - 1L])
      carry <- round(current * ratio)
      if (any(carry != 0)) {
        digits[[i - 1L]] <- digits[[i - 1L]] + carry
        current <- current - carry / ratio
      }
    }
    unit <- 2^exponents[i]
    term <- current * unit
    overflow <- is.infinite(term)
    updated <- result + term
    if (any(overflow)) {
      # Rounding a high band alone can overflow before a negative lower band
      # brings the complete sum back into the representable range.
      updated[overflow] <- 2 * (result[overflow] / 2 + (current[overflow] / 2) * unit)
    }
    result <- updated
  }
  result[invalid] <- NaN
  result
}

# Retain product roundoff in a cancellation-prone dot product. Move powers of
# two between its factors if needed to keep the Dekker split from overflowing.
.direct_recovery_dot <- function(left, right) {
  n <- nrow(left)
  right <- matrix(right, n, ncol(left))
  left[right == 0] <- 0
  # Near the top of the range the Dekker high product alone can overflow.
  large_product <- is.finite(left) & is.finite(right) & abs(left * right) > 2^995
  left[large_product] <- left[large_product] / 2
  shift <- (abs(right) > 2^995) - (abs(left) > 2^995)
  if (any(shift != 0L, na.rm = TRUE)) {
    scale <- 2^(28 * shift)
    left <- left * scale
    right <- right / scale
  }
  product <- .direct_two_product(left, right)
  if (any(large_product)) {
    restore <- rep(large_product, 2L)
    product[restore] <- 2 * product[restore]
  }
  cells <- seq_along(left)
  .direct_compensated_sums(rbind(matrix(product[cells], n),
                                 matrix(product[length(left) + cells], n)))
}

# Recompute when cancellation can cost roughly half the significant digits
# of a dot product. This selects arithmetic only, never a comparison rule.
.direct_recovery_fraction <- function(n) sqrt((n + 2) * .Machine$double.eps)

# Screen ordinary columns with a uniform upper bound on their absolute
# product sums before measuring conditioning for individual actions.
.direct_dot_error_bound <- function(v, values) {
  bound <- (2 * .direct_recovery_fraction(length(v)) * max(abs(values))) * sum(abs(v))
  if (is.nan(bound)) Inf else bound
}

# Use the same compensated reduction for an ill-conditioned identity score:
# certified same/opposite columns use this score directly.
.direct_identity_dot <- function(v, values) {
  terms <- v * values
  result <- sum(terms)
  magnitude <- sum(abs(terms))
  if (is.finite(result) && (magnitude == 0 ||
      abs(result) > .direct_recovery_fraction(length(v)) * magnitude)) return(result)
  .direct_recovery_dot(matrix(v), values)
}

# Recover the requested columns only. Scatter forward indices to obtain P'v
# (P and P' differ on cycles). Retain the low part of the chosen contrast as
# well: permuting the weights first can itself round away a small addend.
.direct_recover_contrast <- function(v, values, indices, sign, result, contrast, bound) {
  suspects <- which(!is.finite(result) | abs(result) <= bound)
  if (!length(suspects)) return(result)
  # The native batch has already reduced its contrasts. Rebuild just the
  # suspect columns in that case, retaining their rounded high parts.
  suspect_contrast <- if (is.null(contrast)) {
    permuted <- matrix(values[indices[, suspects, drop = FALSE]], nrow = length(v))
    if (sign == 1L) permuted + values else permuted - values
  } else contrast[, suspects, drop = FALSE]
  magnitude <- as.numeric(crossprod(abs(v), abs(suspect_contrast)))
  error <- .direct_recovery_fraction(length(v)) * magnitude
  recover <- !is.finite(magnitude) | !is.finite(result[suspects]) |
    (magnitude > 0 & abs(result[suspects]) <= error)
  if (!any(recover)) return(result)

  recover <- which(recover)
  columns <- suspects[recover]
  p <- indices[, columns, drop = FALSE]
  n <- length(v)
  adjoint <- matrix(0, n, length(columns))
  adjoint[as.vector(p) + rep((seq_along(columns) - 1) * n, each = n)] <- v
  signed_v <- if (sign == 1L) v else -v
  sum_v <- adjoint + signed_v
  adjoint_magnitude <- as.numeric(crossprod(abs(values), abs(sum_v)))

  # Prefer the better-conditioned orientation. In particular, a nearly fixed
  # outcome can make the data contrast far smaller than the weight contrast.
  use_data <- is.finite(magnitude[recover]) &
    (!is.finite(adjoint_magnitude) | magnitude[recover] < adjoint_magnitude)
  for (data_first in c(FALSE, TRUE)) {
    select <- which(use_data == data_first)
    if (!length(select)) next
    if (data_first) {
      left <- matrix(values[p[, select, drop = FALSE]], n)
      right <- if (sign == 1L) values else -values
      high <- suspect_contrast[, recover[select], drop = FALSE]
      multiplier <- v
    } else {
      left <- adjoint[, select, drop = FALSE]
      right <- signed_v
      high <- sum_v[, select, drop = FALSE]
      multiplier <- values
    }
    virtual <- high - left
    low <- (left - (high - virtual)) + (right - virtual)
    overflow <- !is.finite(high) | !is.finite(low)
    if (any(overflow)) {
      # Even the inverse contrast can overflow before a small or zero weight
      # is applied. Halve only the affected pair and double its multiplier.
      right <- matrix(right, n, ncol(left))
      multiplier <- matrix(multiplier, n, ncol(left))
      a <- left[overflow] / 2
      b <- right[overflow] / 2
      high[overflow] <- a + b
      virtual <- high[overflow] - a
      low[overflow] <- (a - (high[overflow] - virtual)) + (b - virtual)
      multiplier[overflow] <- 2 * multiplier[overflow]
    }
    multiplier <- matrix(multiplier, n, length(select))
    result[columns[select]] <- .direct_recovery_dot(
      rbind(high, low), rbind(multiplier, multiplier)
    )
  }
  result
}

# Two rows contain v'(P-I)values and v'(P+I)values, in that order.
.direct_data_contrasts <- function(v, values, indices, bound = NULL) {
  permuted <- matrix(values[indices], nrow = length(v))
  difference <- permuted - values
  total <- permuted + values
  minus <- as.numeric(crossprod(v, difference))
  plus <- as.numeric(crossprod(v, total))
  if (!is.null(bound)) {
    minus <- .direct_recover_contrast(v, values, indices, -1L, minus, difference, bound)
    plus <- .direct_recover_contrast(v, values, indices, 1L, plus, total, bound)
  }
  rbind(minus, plus, deparse.level = 0L)
}
