# If a two-action group swaps x with c-x, its residual lies in the odd
# subspace. With one varying nuisance column z, the odd nuisance space
# is spanned by the paired differences q of z. For paired differences
# h of x and t of y, the identity intercept is
# ((h't)(q'q) - (h'q)(q't)) / (2 q'q). Replacing t with h gives -m.
.paired_ols_identity <- function(x, y, nuisance, basis, rank, intercept, with_boundary = FALSE) {
  n <- length(x)
  if (n > 128L || ncol(basis) != 2L || ncol(nuisance) != 2L) return(NULL)
  constant <- vapply(seq_len(2L), function(j) all(nuisance[, j] == nuisance[1L, j]), logical(1L))
  if (sum(constant) != 1L || nuisance[1L, constant] == 0) return(NULL)
  z <- nuisance[, !constant]
  # Each input uses dyadic units at least 2^-76. Degree-four products,
  # bounded reductions and quotient comparisons remain in the expansion range.
  values <- abs(c(x, y, z))
  if (any(values > 2^24 | (values != 0 & values < 2^-24))) return(NULL)
  # This bound selects when to spend effort on exact calculation; it never
  # declares a near-zero score tied.
  if (abs(intercept) > 64 * n^2 * .Machine$double.eps * max(abs(x)) * max(abs(y))) return(NULL)
  p <- basis[, 2L]
  rows <- seq_len(n)
  if (any(basis[, 1L] != rows) || any(p[p] != rows) || all(p == rows) ||
      !.comparison_has_constant_sum(x, p) || all(z[p] == z)) return(NULL)
  # The odd column is independent of the even columns (1, z+Pz).
  if (rank != 3L - as.integer(.comparison_has_constant_sum(z, p))) return(NULL)

  product <- function(a, b) {
    total <- 0
    for (v in b) for (term in .certified_expansion_scale(a, v)) {
      total <- .certified_expansion_add(total, term)
    }
    total
  }
  dot <- function(a, b) .certified_expansion_sum(unlist(Map(product, a, b), use.names = FALSE))
  first <- which(rows < p)
  difference <- function(a) Map(.certified_two_sum, a[first], -a[p[first]])

  h <- difference(x)
  q <- difference(z)
  t <- difference(y)
  qq <- dot(q, q)
  hq <- dot(h, q)
  slope <- .certified_expansion_sum(c(product(dot(h, h), qq), -product(hq, hq)))
  b <- .certified_expansion_sum(c(product(dot(h, t), qq), -product(hq, dot(q, t))))
  identity <- c(b = .paired_ols_quotient(b, 2 * qq), m = -.paired_ols_quotient(slope, 2 * qq))
  if (!with_boundary) return(identity)
  boundary <- NULL
  if (.certified_expansion_sign(slope) > 0) {
    # Both score coefficients have denominator 2*q'q. Compare their exact
    # numerators before converting the crossing to its binary64 floor.
    factor <- list(constant = b, slope = -slope)
    floor <- .certified_affine_root_floor(factor)
    boundary <- list(floor = floor, exact = .certified_affine_sign(factor, floor) == 0)
  }
  list(identity = identity, boundary = boundary)
}

# Round a ratio of expansions using exact comparisons at adjacent-double
# midpoints. A halfway value uses binary64 round-to-nearest-even.
.paired_ols_quotient <- function(numerator, denominator) {
  candidate <- sum(numerator) / sum(denominator)
  repeat {
    remainder <- .certified_expansion_sum(c(numerator, -.certified_expansion_scale(denominator, candidate)))
    direction <- .certified_expansion_sign(remainder)
    if (direction == 0) return(candidate)
    neighbor <- .certified_next_double(candidate, direction)
    step <- neighbor - candidate
    side <- .certified_expansion_sign(.certified_expansion_sum(c(
      2 * remainder, -.certified_expansion_scale(denominator, step)
    )))
    if (side == 0) return(candidate + step / 2)
    if (side != direction) return(candidate)
    candidate <- neighbor
  }
}
