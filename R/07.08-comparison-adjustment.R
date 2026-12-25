# Prepare the cutoff comparison and preserve the original statistic object.
# Affine banks store the actual inputs to the sweep; rational comparisons
# keep their factorized operands and materialize one action at a time.
.prepare_statistic_comparison <- function(statistic, alternative) {
  comparison <- statistic[["comparison"]]
  tolerance <- statistic[["comparison_tolerance"]]
  if (is.null(tolerance)) tolerance <- comparison$comparison_tolerance
  if (is.null(tolerance)) tolerance <- 0
  adjusted <- list(alternative = alternative, tolerance = tolerance,
                   retained = 1 - tolerance)
  if (!is.null(comparison$expanded_numerator)) {
    adjusted$representation <- "expanded_affine"
    adjusted$coefficients <- comparison$expanded_numerator
    return(adjusted)
  }
  certificate <- statistic[["integer_numerator"]]
  if (is.null(certificate)) certificate <- comparison[["integer_numerator"]]
  if (!is.null(certificate)) {
    adjusted$representation <- "certified_affine"
    # Keep coefficient and tolerance operands separate for exact evaluation.
    adjusted$coefficients <- certificate[c("b", "m", "scale")]
    affine <- list(type = "line", b = certificate$b, m = certificate$m,
                   comparison_tolerance = tolerance)
    # Rounded display only: the certified sweep consumes the exact operands.
    adjusted$display_coefficients <- .tolerance_affine_batch(affine, alternative)
    return(adjusted)
  }
  if (!is.null(comparison$paired_boundary)) {
    adjusted$representation <- "certified_paired"
    adjusted$boundary <- comparison$paired_boundary
    return(adjusted)
  }
  if (identical(comparison$version, 2L)) {
    adjusted$representation <- "pivotal_affine"
    if (!isTRUE(comparison$diagnostics$block_certificate)) {
      adjusted$coefficients <- .pivotal_comparison_lines(comparison, alternative)
    }
    adjusted$always_count <- c(1L, comparison$tied_columns,
      if (alternative == "two_sided") comparison$opposite_columns)
    if (isTRUE(comparison$diagnostics$block_certificate)) {
      adjusted$always_count <- seq_len(ncol(comparison$minus))
    }
    return(adjusted)
  }
  if (identical(statistic$type, "quadratic")) {
    adjusted$representation <- "quadratic"
    adjusted$alternative <- "greater"
    if (tolerance > 0 || isTRUE(statistic[["studentized"]])) {
      current <- rbind(statistic$c, statistic$b, statistic$a)
      reference <- matrix(current[, 1L], nrow = 3L, ncol = ncol(current))
      gaps <- statistic[["coefficient_gaps"]]
      if (is.null(gaps)) gaps <- current - reference
      shifted <- if (tolerance <= .5) gaps + tolerance * reference else
        if (is.null(statistic[["coefficient_gaps"]])) current - (1 - tolerance) * reference else
          (1 - tolerance) * gaps + tolerance * current
      adjusted$coefficients <- shifted
      rownames(adjusted$coefficients) <- c("intercept", "linear", "quadratic")
      adjusted$same <- colSums(gaps != 0) == 0
      adjusted$reference <- current[, 1L]
      adjusted$current <- current
      adjusted$root_tolerance <- if (is.null(statistic$root_tolerance)) 1e-8 else
        statistic$root_tolerance
    } else {
      adjusted$coefficients <- statistic[["coefficient_gaps"]]
    }
    return(adjusted)
  }
  if (identical(comparison$denominator_type, "polynomial")) {
    adjusted$representation <- "rational"
    adjusted$coefficients <- comparison[c("identity", "numerator", "denominator",
      "denominator_delta", "denominator_factor", "root_tolerance", "denominator_rule")]
    adjusted$squared_correction <- tolerance * (2 - tolerance)
    return(adjusted)
  }
  adjusted$representation <- "affine"
  adjusted$coefficients <- if (!is.null(comparison) && tolerance == 0) {
    comparison[c("minus", "plus")]
  } else {
    .tolerance_affine_batch(statistic, alternative)
  }
  adjusted
}

# The curve consumes the very same rational operands exposed in diagnostics.
.adjusted_rational_statistic <- function(prepared) {
  comparison <- prepared$coefficients
  comparison$denominator_type <- "polynomial"
  comparison$comparison_tolerance <- prepared$tolerance
  list(type = "rational", comparison = comparison,
       comparison_tolerance = prepared$tolerance)
}

# IV scores are nonnegative: only the shifted difference is used for rank.
.adjusted_quadratic_pair <- function(prepared, g) {
  current <- prepared$current[, g]
  identity <- prepared$reference
  list(identity = identity, current = current, line = TRUE,
       minus_a = prepared$coefficients[, g], minus_b = prepared$coefficients[, g],
       root_tolerance = prepared$root_tolerance,
       score_relation = if (prepared$same[[g]]) "same" else
         if (all(current + identity == 0)) "opposite" else "none")
}

# A comparison's inputs and the curve's point counts are separately auditable.
.statistic_comparison_diagnostics <- function(statistic, adjusted, curve) {
  list(unadjusted = statistic,
       adjusted = adjusted,
       boundary_rank_counts = attr(curve, "boundary_rank_counts", exact = TRUE))
}

# Relative final-statistic cutoff. This changes the decision rule; it does not
# declare nearby coefficients equal or certify floating projection arithmetic.
.tolerance_poly_add <- function(left, right) {
  .poly_pad(left, max(length(left), length(right))) +
    .poly_pad(right, max(length(left), length(right)))
}

# Common pair representation, retaining direct differences when available.
.tolerance_pair <- function(statistic, g) {
  statistic <- .integer_numerator_statistic(statistic)
  comparison <- statistic[["comparison"]]
  tolerance <- statistic$comparison_tolerance
  if (is.null(tolerance)) tolerance <- comparison$comparison_tolerance
  if (is.null(tolerance)) tolerance <- 0
  root_tolerance <- statistic$root_tolerance
  if (is.null(root_tolerance)) root_tolerance <- 1e-8
  if (!is.null(comparison)) {
    identity <- comparison$identity
    gap <- comparison$numerator[1:2, g]
    total <- comparison$numerator[3:4, g]
    current <- identity + gap
    denominator <- comparison$denominator
    factors <- comparison$denominator_factor
    delta <- comparison$denominator_delta[, g]
    line <- comparison$denominator_type != "polynomial"
    root_tolerance <- comparison$root_tolerance
    if (line) {
      minus <- comparison$minus[, g]
      plus <- comparison$plus[, g]
      reference <- identity * (factors[1L, g] / factors[1L, 1L])
    }
  } else if (statistic$type %in% c("line", "quadratic")) {
    if (statistic$type == "quadratic") {
      identity <- c(statistic$c[[1L]], statistic$b[[1L]], statistic$a[[1L]])
      current <- c(statistic$c[[g]], statistic$b[[g]], statistic$a[[g]])
    } else {
      identity <- c(statistic$b[[1L]], statistic$m[[1L]])
      current <- c(statistic$b[[g]], statistic$m[[g]])
    }
    gap <- if (is.null(statistic[["coefficient_gaps"]])) current - identity else
      statistic$coefficient_gaps[, g]
    total <- current + identity
    line <- TRUE
    minus <- gap
    plus <- total
    reference <- identity
    denominator <- factors <- delta <- NULL
  } else .abort("Unsupported statistic for relative comparison cutoff.", call. = FALSE)
  out <- list(identity = identity, current = current, gap = gap, total = total,
    line = line, tolerance = tolerance, root_tolerance = root_tolerance,
    d0 = if (is.null(denominator)) NULL else denominator[, 1L],
    dg = if (is.null(denominator)) NULL else denominator[, g], delta = delta,
    f0 = if (is.null(factors)) NULL else factors[, 1L],
    fg = if (is.null(factors)) NULL else factors[, g])
  if (line) {
    out$minus_a <- minus + tolerance * reference
    out$plus_a <- plus - tolerance * reference
    out$minus_b <- minus - tolerance * current
    out$plus_b <- plus - tolerance * current
    if (tolerance > .5) {
      retained <- 1 - tolerance
      out$plus_a <- current + retained * reference
      out$plus_b <- retained * current + reference
      if (!is.null(statistic[["coefficient_gaps"]])) {
        out$minus_a <- retained * gap + tolerance * current
        out$minus_b <- retained * gap - tolerance * reference
      } else {
        out$minus_a <- current - retained * reference
        out$minus_b <- retained * current - reference
      }
    }
  }
  # An exact equal-denominator certificate preserves whole-score symmetry
  # even when the common denominator depends on beta. Do not round separate
  # scalar multiples of the same numerator into distinct crossing locations.
  out$score_relation <- if (line && all(minus == 0)) "same" else
    if (line && all(plus == 0)) "opposite" else
    if (!line && all(delta == 0) && all(gap == 0)) "same" else
    if (!line && all(delta == 0) && all(total == 0)) "opposite" else "none"
  if (!line && all(out$d0[-1L] == 0)) out$square_delta <- .tolerance_square_factor(delta)
  if (identical(comparison$denominator_rule, "annihilate_x1") && tolerance == 0) {
    out$strict_factors <- .direct_rational_comparison_factors(comparison, g)
  }
  out
}

# Each column is a permutation still to compare. In its numerator units, reference
# is (sigma_g / sigma_Id) times the identity line and current is the g line.
.pivotal_comparison_lines <- function(comparison, alternative) {
  tied <- c(1L, comparison$tied_columns,
            if (alternative == "two_sided") comparison$opposite_columns)
  columns <- seq_len(ncol(comparison$minus))[-tied]
  minus <- comparison$minus[, columns, drop = FALSE]
  if (alternative == "two_sided") plus <- comparison$plus[, columns, drop = FALSE]
  tau <- comparison$comparison_tolerance
  if (tau == 0 || !length(columns)) {
    return(list(first = minus, second = if (alternative == "two_sided") plus else minus))
  }
  sigma <- comparison$denominator_factor[1L, ]
  reference <- outer(comparison$identity, sigma[columns] / sigma[1L])
  current <- sweep(comparison$numerator[1:2, columns, drop = FALSE], 1L, comparison$identity, "+")

  # For small cutoffs, shift the directly calculated difference and sum.
  # For large cutoffs use the small retained multiplier on the original lines.
  if (tau <= 0.5) {
    first <- minus + tau * reference
    second <- if (alternative == "two_sided") plus - tau * reference else minus - tau * current
  } else {
    retained <- 1 - tau
    first <- current - retained * reference
    second <- if (alternative == "two_sided") current + retained * reference else
      retained * current - reference
  }
  list(first = first, second = second)
}

# Vectorized affine factors for constant/numeric studentizers. Signed tails
# at positive tolerance need both shifted differences and the identity sign.
.tolerance_affine_batch <- function(statistic, alternative = "two_sided") {
  tolerance <- statistic$comparison_tolerance
  comparison <- statistic[["comparison"]]
  if (!is.null(comparison)) {
    if (is.null(tolerance)) tolerance <- comparison$comparison_tolerance
    identity <- comparison$identity
    current <- sweep(comparison$numerator[1:2, , drop = FALSE], 1L, identity, "+")
    ratio <- comparison$denominator_factor[1L, ] / comparison$denominator_factor[1L, 1L]
    reference <- outer(identity, ratio)
    minus <- comparison$minus
    plus <- comparison$plus
  } else {
    current <- rbind(statistic$b, statistic$m)
    identity <- current[, 1L]
    reference <- matrix(identity, nrow = 2L, ncol = ncol(current))
    minus <- current - reference
    plus <- current + reference
  }
  tied <- colSums(minus != 0) == 0
  retained <- 1 - tolerance
  shifted_minus <- if (tolerance <= .5) minus + tolerance * reference else current - retained * reference
  if (alternative != "two_sided" && tolerance > 0) {
    if (any(!is.finite(c(identity, current, minus, plus)))) return(NULL)
    minus_b <- if (tolerance <= .5) minus - tolerance * current else retained * current - reference
    # A certified opposite score compares by the sign of the identity alone.
    opposite <- !tied & colSums(plus != 0) == 0
    shifted_minus[, opposite] <- minus_b[, opposite] <- -identity
    if (any(!is.finite(c(shifted_minus[, !tied], minus_b[, !tied])))) return(NULL)
    return(list(identity = identity, current = current, tied = tied,
                minus_a = shifted_minus, minus_b = minus_b))
  }
  if (alternative == "two_sided") tied <- tied | colSums(plus != 0) == 0
  shifted_plus <- if (tolerance <= .5) plus - tolerance * reference else current + retained * reference
  # Exact whole-score symmetry is not two independently rounded crossings.
  shifted_minus[, tied] <- 0
  shifted_plus[, tied] <- 0
  if (any(!is.finite(c(shifted_minus, shifted_plus)))) {
    # Finite final scores can have overflowing unused sums. Preserve the
    # established general-path behavior rather than add a fast-only failure.
    return(NULL)
  }
  list(minus = shifted_minus, plus = shifted_plus)
}

# Preserve exact affine/quadratic factors before forming a quartic. These
# branches use exact stored coefficient identities, not proximity tolerances.
# All denominator scales have already passed the positive-domain check.
.direct_rational_comparison_factors <- function(comparison, g) {
  identity <- comparison$identity
  gap <- comparison$numerator[1:2, g]
  total <- comparison$numerator[3:4, g]
  delta <- comparison$denominator_delta[, g]
  # A polynomial representation need not actually depend on beta. Preserve
  # the affine statistic comparisons instead of expanding nearly coincident
  # roots into a quadratic whose constant coefficient can lose their gap.
  if (all(comparison$denominator[2:3, c(1L, g)] == 0)) {
    sigma_identity <- comparison$denominator_factor[1L, 1L]
    sigma <- comparison$denominator_factor[1L, g]
    relative_gap <- delta[[1L]] / (sigma + sigma_identity) / sigma_identity
    adjustment <- identity * relative_gap
    return(list(gap - adjustment, total + adjustment))
  }
  if (all(delta == 0) || all(identity == 0)) {
    return(list(gap, total))
  }
  if (all(gap == 0) || all(total == 0)) {
    return(list(identity, identity, -delta))
  }
  # N_g is identically zero only when both independently stored difference
  # and sum representations certify the same exact relation.
  if (all(gap == -identity) && all(total == identity)) {
    return(list(-1, identity, identity))
  }
  polynomial <- .direct_polynomial_trim(.direct_pair_polynomial(comparison, g))
  # The compensated quadratic solver certifies the discriminant of its stored
  # coefficients, not coefficients already rounded by a composite product.
  # Reject an unresolved near-double composite quadratic, while retaining the
  # earlier explicitly factored branches and their exact singleton ties.
  if (length(polynomial) == 3L) {
    .check_direct_polynomial_root_condition(polynomial / max(abs(polynomial)))
  }
  list(polynomial)
}

.adjust_rational_comparison <- function(pair, family) {
  t <- pair$tolerance
  correction <- t * (2 - t)
  factor <- function(x, composite = FALSE) list(coefficients = x, composite = composite)
  if (all(pair$delta == 0)) {
    if (family == "a") return(list(factor(pair$gap + t * pair$identity),
                                     factor(pair$total - t * pair$identity)))
    return(list(factor(pair$gap - t * pair$current), factor(pair$total - t * pair$current)))
  }
  if (all(pair$identity == 0)) return(list(factor(pair$current), factor(pair$current)))
  if (all(pair$current == 0)) return(list(factor(-1), factor(pair$identity), factor(pair$identity)))
  if (all(pair$gap == 0) || all(pair$total == 0)) {
    identity <- factor(pair$identity)
    square <- pair$square_delta
    if (!is.null(square) && square$leading > 0 && pair$d0[1L] > 0) {
      # Dg=D0+A(beta-center)^2. Keep the small cutoff displacement before
      # polynomial expansion; translating the center cannot erase the width.
      if (family == "a") {
        width <- sqrt(correction * pair$d0[1L] / ((1 - t)^2 * square$leading))
        shifted <- list(center = square$root, half_width = width)
      } else shifted <- factor(-1)
      return(list(identity, identity, shifted))
    }
    quadratic <- if (family == "a") correction * pair$dg - pair$delta else
      -pair$delta - correction * pair$d0
    if (t > .5) quadratic <- if (family == "a") pair$d0 - (1 - t)^2 * pair$dg else
      (1 - t)^2 * pair$d0 - pair$dg
    return(list(identity, identity, factor(quadratic, TRUE)))
  }
  strict <- .poly_subtract(
    .direct_polynomial_product(pair$d0, .direct_polynomial_product(pair$gap, pair$total)),
    .direct_polynomial_product(pair$delta, .direct_polynomial_product(pair$identity, pair$identity)))
  adjustment <- if (family == "a") .direct_polynomial_product(pair$dg,
    .direct_polynomial_product(pair$identity, pair$identity)) else
    -.direct_polynomial_product(pair$d0, .direct_polynomial_product(pair$current, pair$current))
  polynomial <- .tolerance_poly_add(strict, correction * adjustment)
  if (t > .5) {
    current_squared <- .direct_polynomial_product(pair$d0,
      .direct_polynomial_product(pair$current, pair$current))
    identity_squared <- .direct_polynomial_product(pair$dg,
      .direct_polynomial_product(pair$identity, pair$identity))
    polynomial <- if (family == "a") .poly_subtract(current_squared, (1 - t)^2 * identity_squared) else
      .poly_subtract((1 - t)^2 * current_squared, identity_squared)
  }
  list(factor(polynomial, TRUE))
}
