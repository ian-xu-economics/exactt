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
      any(c(x, y, nuisance) != trunc(c(x, y, nuisance))) ||
      max(abs(c(x, y, nuisance)), 0) > 2^48) return(NULL)
  design <- if (ncol(nuisance)) .generate_permuted_matrix(
    nuisance, basis, drop_dependent = FALSE
  ) else matrix(numeric(0L), n, 0L)
  # Duplicate original integer columns need no repeated fraction-free work.
  if (ncol(design)) design <- t(unique(t(design)))
  if (ncol(design) > 128L) return(NULL)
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
  # The additional margin certifies coefficient sums/differences used by the
  # direct engine, as well as the dot products themselves, in any reduction order.
  if (2 * n * max(abs(weights), 0) * max(abs(c(x, y)), 0) > 2^48) return(NULL)
  scores <- .direct_integer_weighted_coefficients(x, y, weights, indices)
  intercept <- scores$identity[[1L]] + scores$gaps[1L, ]
  slope <- scores$identity[[2L]] + scores$gaps[2L, ]
  score_divisor <- .integer_projection_gcd(c(intercept, slope))
  list(b = intercept / score_divisor, m = slope / score_divisor,
       scale = scale / score_divisor, weights = weights,
       projection_scale = scale, nuisance_rank = length(orthogonal), direct_scores = scores)
}

# Keep supplied annihilators and studentized statistics outside this arithmetic
# certificate. Custom bases certify only the stipulated projection, not a group.
.resolve_integer_nuisance_coefficients <- function(y, x, nuisance, basis,
                                                  indices, annihilated,
                                                  studentize, control,
                                                  automatic_projection = FALSE,
                                                  nuisance_rank = NULL) {
  if (!isTRUE(automatic_projection) || studentize ||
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

# Inference may use a positive common integer score scale while reporting keeps
# the original statistic units. The bounded certificate has no studentizer.
.integer_numerator_statistic <- function(statistic) {
  certificate <- statistic[["integer_numerator"]]
  if (is.null(certificate)) return(statistic)
  list(type = "line", b = certificate$b, m = certificate$m,
       comparison = NULL, comparison_tolerance = statistic$comparison_tolerance)
}
