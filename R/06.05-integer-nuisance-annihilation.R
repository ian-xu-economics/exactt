# Bounded fraction-free projection for integer unstudentized OLS inputs.
# Every accepted arithmetic operation is an integer operation below 2^50;
# failure of a resource or arithmetic bound leaves the floating engine intact.

.integer_projection_gcd <- function(values) {
  values <- abs(values[values != 0])
  if (!length(values)) return(1)
  divisor <- values[[1L]]
  for (value in values[-1L]) {
    while (value != 0) {
      remainder <- divisor - floor(divisor / value) * value
      divisor <- value
      value <- remainder
    }
    if (divisor == 1) break
  }
  divisor
}

# Return an exact integer dot product or NULL when its absolute-sum bound fails.
.integer_projection_dot <- function(left, right) {
  if (length(left) * max(abs(left), 0) * max(abs(right), 0) > 2^50) return(NULL)
  sum(left * right)
}

# Eliminate one integer orthogonal direction without dividing. The result is
# norm(direction) times the orthogonal residual, with no numerical rank test.
.integer_projection_step <- function(values, direction) {
  squared_norm <- .integer_projection_dot(direction, direction)
  inner_product <- .integer_projection_dot(direction, values)
  if (is.null(squared_norm) || is.null(inner_product) || squared_norm == 0 ||
      squared_norm * max(abs(values), 0) +
        abs(inner_product) * max(abs(direction), 0) > 2^50) return(NULL)
  list(values = squared_norm * values - inner_product * direction,
       scale = squared_norm)
}

.integer_orthogonal_projection <- function(design, x) {
  orthogonal <- list()
  for (column in seq_len(ncol(design))) {
    candidate <- design[, column]
    for (direction in orthogonal) {
      step <- .integer_projection_step(candidate, direction)
      if (is.null(step)) return(NULL)
      candidate <- step$values
      candidate <- candidate / .integer_projection_gcd(candidate)
    }
    if (any(candidate != 0)) {
      candidate <- candidate / .integer_projection_gcd(candidate)
      if (length(orthogonal) >= 8L) return(NULL)
      orthogonal[[length(orthogonal) + 1L]] <- candidate
    }
  }

  weights <- x
  scale <- 1
  for (direction in orthogonal) {
    step <- .integer_projection_step(weights, direction)
    if (is.null(step) || scale * step$scale > 2^50) return(NULL)
    weights <- step$values
    scale <- scale * step$scale
    divisor <- .integer_projection_gcd(c(weights, scale))
    weights <- weights / divisor
    scale <- scale / divisor
  }
  list(weights = weights, scale = scale, rank = length(orthogonal))
}

# An alternative integer elimination when orthogonal directions grow too large.
# Row operations on Z'Z | Z'x use reduced integer multipliers. Free coefficients
# may be set to zero, since every solution gives the same fitted projection.
.integer_gram_projection <- function(design, x) {
  k <- ncol(design)
  limit <- 2^50
  if (!k || nrow(design) * max(abs(design)) * max(abs(c(design, x))) > limit)
    return(NULL)
  gram <- crossprod(design, cbind(design, x))
  primitive <- function(row) row / .integer_projection_gcd(row)
  for (i in seq_len(k)) gram[i, ] <- primitive(gram[i, ])
  pivots <- integer()
  for (j in seq_len(k)) {
    next_row <- length(pivots) + 1L
    candidates <- which(seq_len(k) >= next_row & gram[, j] != 0)
    if (!length(candidates)) next
    if (next_row > 8L) return(NULL)
    pivot <- candidates[which.min(abs(gram[candidates, j]))]
    gram[c(next_row, pivot), ] <- gram[c(pivot, next_row), , drop = FALSE]
    row <- gram[next_row, ]
    for (i in which(seq_len(k) != next_row & gram[, j] != 0)) {
      divisor <- .integer_projection_gcd(c(row[j], gram[i, j]))
      a <- row[j] / divisor
      b <- gram[i, j] / divisor
      if (abs(a) * max(abs(gram[i, ])) + abs(b) * max(abs(row)) > limit)
        return(NULL)
      gram[i, ] <- primitive(a * gram[i, ] - b * row)
    }
    pivots <- c(pivots, j)
  }
  scale <- 1
  numerator <- denominator <- numeric(length(pivots))
  for (i in seq_along(pivots)) {
    diagonal <- gram[i, pivots[i]]
    rhs <- gram[i, k + 1L]
    divisor <- .integer_projection_gcd(c(diagonal, rhs))
    numerator[i] <- sign(diagonal) * rhs / divisor
    denominator[i] <- abs(diagonal) / divisor
    factor <- denominator[i] / .integer_projection_gcd(c(scale, denominator[i]))
    if (scale * factor > limit) return(NULL)
    scale <- scale * factor
  }
  multipliers <- numerator * (scale / denominator)
  if (any(abs(multipliers) > limit) ||
      scale * max(abs(x)) + length(pivots) * max(abs(design)) *
          max(0, abs(multipliers)) > limit) return(NULL)
  weights <- x * scale
  if (length(pivots))
    weights <- weights - as.numeric(design[, pivots, drop = FALSE] %*% multipliers)
  divisor <- .integer_projection_gcd(c(scale, weights))
  list(weights = weights / divisor, scale = scale / divisor, rank = length(pivots))
}

# Find the smallest power of two that lifts both vectors to integers. The same
# 48-bit limit bounds the denominator and the resulting integer coordinates.
.integer_input_scale <- function(values) {
  if (all(values == trunc(values))) return(1)
  scaled <- values * 2^48
  if (any(scaled != trunc(scaled))) return(NULL)
  low <- 0L
  high <- 48L
  while (high - low > 1L) {
    mid <- (low + high) %/% 2L
    scaled <- values * 2^mid
    if (all(scaled == trunc(scaled))) high <- mid else low <- mid
  }
  multiplier <- 2^high
  if (max(abs(values)) * multiplier > 2^48) return(NULL)
  multiplier
}

# The supplied basis defines the nuisance span. Generated bases retain the full
# orbit even when inference samples actions; expert bases keep their stipulated
# span, without a group-validity claim. Integer scores share a positive scale.
.integer_nuisance_coefficients <- function(x, y, nuisance, basis, indices) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  n <- length(x)
  if (n < 1L || n > 128L || length(y) != n || nrow(nuisance) != n ||
      nrow(basis) != n || nrow(indices) != n ||
      as.double(ncol(nuisance)) * ncol(basis) > 1024 ||
      any(!is.finite(c(x, y, nuisance))) ||
      any(nuisance != trunc(nuisance)) ||
      max(abs(c(x, y, nuisance)), 0) > 2^48) return(NULL)
  input_scale <- .integer_input_scale(c(x, y))
  if (is.null(input_scale)) return(NULL)
  x <- x * input_scale
  y <- y * input_scale
  design <- if (ncol(nuisance)) .generate_permuted_matrix(
    nuisance, basis, drop_dependent = FALSE
  ) else matrix(numeric(0L), n, 0L)
  # Duplicate original integer columns need no repeated fraction-free work.
  if (ncol(design)) design <- t(unique(t(design)))
  if (ncol(design) > 128L) return(NULL)
  projection <- .integer_orthogonal_projection(design, x)
  if (is.null(projection)) projection <- .integer_gram_projection(design, x)
  if (is.null(projection)) return(NULL)
  weights <- projection$weights
  scale <- projection$scale
  # The additional margin certifies coefficient sums/differences used by the
  # direct engine, as well as the dot products themselves, in any reduction order.
  if (2 * n * max(abs(weights), 0) * max(abs(c(x, y)), 0) > 2^48) return(NULL)
  scores <- .direct_integer_weighted_coefficients(x, y, weights, indices)
  intercept <- scores$identity[[1L]] + scores$gaps[1L, ]
  slope <- scores$identity[[2L]] + scores$gaps[2L, ]
  score_divisor <- .integer_projection_gcd(c(intercept, slope))
  # Each score is a product of a weight and a data value. Restore one
  # factor of input_scale for each, but only one for the projected residual.
  scores$scale <- scale * input_scale^2
  list(b = intercept / score_divisor, m = slope / score_divisor,
       scale = scores$scale / score_divisor, weights = weights,
       projection_scale = scale * input_scale, nuisance_rank = projection$rank,
       direct_scores = scores)
}

# A positive common pivotal scale cancels from every comparison. Otherwise
# this numerator certificate applies only to unstudentized inference. Custom bases certify only the stipulated projection, not a group.
.resolve_integer_nuisance_coefficients <- function(y, x, nuisance, basis,
                                                  indices, annihilated,
                                                  studentize, control,
                                                  automatic_projection = FALSE,
                                                  nuisance_rank = NULL,
                                                  common_pivotal_scale = FALSE) {
  if (!isTRUE(automatic_projection) || (studentize && !common_pivotal_scale) ||
      !is.null(control$x1_annihilated) || ncol(x) != 1L) return(NULL)
  certificate <- .integer_nuisance_coefficients(x, y, nuisance, basis, indices)
  if (is.null(certificate)) return(NULL)
  if (!is.null(nuisance_rank) && certificate$nuisance_rank != nuisance_rank) {
    .abort("The nuisance projection conflicts with a bounded exact integer ",
           "projection. Rescale the design or check its numerical rank.",
           call. = FALSE)
  }
  exact_residual <- certificate$weights / certificate$projection_scale
  scale <- max(abs(c(x, annihilated, exact_residual)), 0)
  if (scale > 0) {
    bound <- 64 * nrow(x) * .Machine$double.eps *
      max(.comparison_norm(x / scale), .comparison_norm(annihilated / scale))
    if (.comparison_norm(exact_residual / scale - annihilated / scale) > bound) {
      .abort("The nuisance projection conflicts with a bounded exact integer ",
             "projection. Rescale the design or check its numerical rank.",
             call. = FALSE)
    }
  }
  certificate
}

# A finely resolved outcome can preclude joint integer scaling even when
# the regressor and its projection are small rationals. Reuse the checked
# projection with X as both operands, then sum each weighted Y exactly.
.expanded_ols_numerator <- function(y, x, nuisance, basis, indices, annihilated,
                                    control, rank, tolerance) {
  # Bound work and exponent range for the expansion products. Nonzero outcome
  # terms are multiples of 2^-76. A nonzero cutoff is a multiple of 2^-276.
  if (length(indices) > 8192L || nrow(x) > 128L ||
      (tolerance > 0 && tolerance < 2^-224) ||
      any(abs(y) > 2^24 | (y != 0 & abs(y) < 2^-24)) ||
      !is.null(.integer_input_scale(c(x, y)))) return(NULL)
  lift <- .integer_input_scale(x)
  if (is.null(lift) || lift > 2^24) return(NULL)
  projected <- .resolve_integer_nuisance_coefficients(
    x, x, nuisance, basis, indices, annihilated, FALSE, control, TRUE, rank)
  if (is.null(projected)) return(NULL)
  weights <- projected$weights
  y <- as.numeric(y) * lift
  x <- as.numeric(x) * lift
  # Products with lifted X and all their partial sums are exact by the
  # integer projection bound. Keep every low component of the intercept.
  actions <- seq_len(ncol(indices))
  b <- lapply(actions, function(g) {
    terms <- Map(.certified_product, weights, y[indices[, g]])
    .certified_expansion_sum(unlist(terms, use.names = FALSE))
  })
  m <- vapply(actions, function(g) -sum(weights * x[indices[, g]]), numeric(1L))
  list(b = b, m = m, scale = projected$projection_scale * lift)
}

# Inference may use a positive common integer score scale while reporting keeps
# the original statistic units. The bounded certificate has no studentizer.
.integer_numerator_statistic <- function(statistic) {
  certificate <- statistic[["integer_numerator"]]
  if (is.null(certificate)) return(statistic)
  list(type = "line", b = certificate$b, m = certificate$m,
       comparison = NULL, comparison_tolerance = statistic$comparison_tolerance)
}
