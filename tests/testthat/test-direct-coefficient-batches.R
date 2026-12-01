# Construct an unstudentized statistic from prepared inputs, with an identity
# first column and either supplied weights or the known projection in context.
.direct_test_coefficients <- function(x, y, v, indices, context = NULL,
                                      alternative = "two_sided") {
  nuisance <- if (isTRUE(context$integer_centering_eligible)) {
    matrix(1, length(x), 1L)
  } else matrix(numeric(), length(x), 0L)
  build <- function() exactt:::.compute_statistic_engine(
    y = matrix(y), X1 = matrix(x), X2 = nuisance,
    permutation_indices = indices, basis_indices = indices[, 1L, drop = FALSE],
    x1_annihilated = matrix(v), studentize = FALSE, denominator = "pivotal",
    alternative = alternative, comparison_context = context,
    control = exactt_control(comparison_tolerance = 0)
  )
  reference <- native_test_with_backend("R", build())
  if (exactt:::.native_kernels_available()) {
    expect_identical(native_test_with_backend("Rcpp", build()), reference)
  }
  reference
}

test_that("pivotal numerator differences and sums give the permutation lines", {
  x <- c(1, 4, 2, 0)
  y <- c(2, 5, 3, 7)
  indices <- cbind(1:4, c(2L, 3L, 1L, 4L), c(3L, 1L, 2L, 4L))
  for (computed_weights in c(TRUE, FALSE)) {
    v <- if (computed_weights) x - mean(x) else c(1, -2, 0.5, 3)
    lines <- apply(indices, 2L, function(p) c(sum(v * y[p]), -sum(v * x[p])))
    for (two_sided in c(FALSE, TRUE)) {
      expected <- lines - lines[, 1L]
      if (two_sided) expected <- rbind(expected, lines + lines[, 1L])
      fit <- function() exactt:::.direct_pivotal_numerators(
        x, y, v, indices, computed_weights, two_sided = two_sided
      )
      result <- native_test_with_backend("R", fit())
      expect_identical(unname(result$identity), lines[, 1L])
      expect_identical(unname(result$gaps), expected)
      if (exactt:::.native_kernels_available()) {
        expect_identical(native_test_with_backend("Rcpp", fit()), result)
      }
    }
  }
})

test_that("one-sided pivotal fits use only differences and preserve four-row fit inference", {
  fit <- function(alternative, backend) {
    exactt(y ~ x + z, direct_comparison_data(), parameter = "x", n_blocks = 3L,
      optimization = "none", studentize = TRUE, alternative = alternative, alpha = 0.4,
      control = exactt_control(denominator = "pivotal",
                               canonical_ordering = FALSE, backend = backend))$results$x
  }
  backends <- if (exactt:::.native_kernels_available()) c("R", "Rcpp") else "R"
  for (backend in backends) {
    two_sided <- fit("two_sided", backend)$statistic
    full <- two_sided$comparison
    expect_identical(rownames(full$numerator), c("delta_b", "delta_m", "sum_b", "sum_m"))
    expect_equal(dim(full$plus), dim(full$minus))
    for (alternative in c("less", "greater")) {
      result <- fit(alternative, backend)
      statistic <- result$statistic
      expect_identical(statistic$comparison$numerator, full$numerator[1:2, , drop = FALSE])
      expect_null(statistic$comparison$plus)
      expect_identical(statistic[c("b", "m", "sigma")], two_sided[c("b", "m", "sigma")])
      # Earlier one-sided fits stored all four rows. Their complete curves,
      # including ties at a crossing, are the reference for the compact fits.
      curve <- exactt:::.build_direct_pvalue_curve(full, alternative)
      expect_identical(result$pvalue_curve, curve)
      expect_identical(result$p_value, exactt:::.evaluate_pvalue_curve(curve, 0))
      expect_identical(result$confidence_interval, exactt:::.extract_confidence_interval(curve, 0.4))
    }
  }
})

test_that("cancellation preserves the exact intercept tie in each alternative", {
  v <- x <- c(1, 1, 0, -2, -1, 1)
  y <- c(0.5, 2^56, 1.5, 0, 2^56, 1)
  p <- c(2L, 3L, 4L, 1L, 5L, 6L)
  # Swapping the two equal large observations makes a distinct action with
  # the same intercept, so two columns need recovery in the same batch.
  other_p <- c(5L, 3L, 4L, 1L, 2L, 6L)
  indices <- cbind(seq_along(v), p, other_p)

  # Exact integer oracle for this dyadic fixture. Accumulate the coefficient
  # of 2^56 and the remaining half units separately in small signed integers.
  twice_intercepts <- apply(indices, 2L, function(rows) {
    values <- y[rows]
    large <- values == 2^56
    expect_identical(sum(as.integer(v[large])), 0L)
    sum(as.integer(v[!large]) * as.integer(2 * values[!large]))
  })
  expect_identical(unname(twice_intercepts), rep(3L, 3L))
  intercepts <- unname(twice_intercepts / 2)
  slopes <- -colSums(v * matrix(x[indices], nrow = length(x)))
  beta <- c(-1, 0, 1)
  scores <- intercepts + outer(slopes, beta)
  for (alternative in c("greater", "less", "two_sided")) {
    statistic <- .direct_test_coefficients(x, y, v, indices, alternative = alternative)
    comparison <- statistic$comparison
    expect_identical(statistic$b, intercepts)
    expect_identical(unname(comparison$minus[1L, ]), intercepts - intercepts[1L])
    expect_identical(unname(comparison$plus[1L, ]), intercepts + intercepts[1L])
    expect_identical(exactt:::.evaluate_direct_pvalue(comparison, beta, alternative),
                     unname(direct_oracle_pvalue(scores, alternative)))
  }

  # Transposing v'P y gives y'P'v with the same exact intercepts.
  # Here weight-first addition can round away a term that data-first keeps.
  inverse_indices <- cbind(seq_along(v), order(p), order(other_p))
  transposed <- .direct_test_coefficients(x, v, y, inverse_indices)
  expect_identical(transposed$b, intercepts)
  expect_identical(unname(transposed$comparison$numerator[c(1L, 3L), ]),
                   matrix(c(0, 3), 2L, 3L))
})

test_that("finite weighted sums and differences survive overflow in observations", {
  magnitude <- 2^1023
  x <- y <- c(1, 1, -1, 0) * magnitude
  v <- c(1, -2, 4, 2) / 8
  p <- c(2L, 3L, 1L, 4L)
  expect_true(any(is.infinite(y[p] + y)))
  expect_true(any(is.infinite(y[p] - y)))
  comparison <- .direct_test_coefficients(x, y, v, cbind(1:4, p))$comparison
  # In units of 2^1023 / 8 the two intercepts are -5 and 7, and m = -b.
  expect_identical(unname(comparison$identity) / magnitude, c(-5, 5) / 8)
  expect_identical(unname(comparison$numerator[, 2L]) / magnitude,
                   c(12, -12, 2, -2) / 8)
})

test_that("overflow in a partial sum preserves a subnormal intercept", {
  magnitude <- 2^1023
  y <- c(rep(magnitude, 4L), rep(-magnitude, 4L), 2^-1071)
  v <- c(rep(1 / 2, 8L), 1 / 8)
  p <- c(2:9, 1L)
  statistic <- .direct_test_coefficients(1:9, y, v, cbind(1:9, p))
  # The first four products total 2^1024, then cancel exactly against the
  # next four. The identity's ninth product is the smallest positive double.
  expect_identical(statistic$b[[1L]], 2^-1074)
  expect_identical(unname(statistic$comparison$plus[1L, 1L]), 2^-1073)
  # Under p, one positive large observation gets weight 1/8 instead of 1/2.
  # The ninth observation's contribution rounds away in each large contrast.
  expect_identical(unname(statistic$comparison$numerator[c(1L, 3L), 2L]),
                   rep((-3 / 8) * magnitude, 2L))
})

test_that("near symmetries retain tiny slope differences and sums", {
  h <- 2^-40
  x <- c(1, 1 + h)
  statistic <- .direct_test_coefficients(
    x, c(0, 1), x, cbind(1:2, 2:1), context = list(numerator_invariant = TRUE)
  )
  expect_false(statistic$comparison$same_numerator[[2L]])
  expect_identical(unname(statistic$comparison$minus[2L, 2L]), h^2)

  x <- c(1, -1 + h)
  statistic <- .direct_test_coefficients(
    x, c(0, 1), x, cbind(1:2, 2:1), context = list(numerator_invariant = TRUE)
  )
  # No nuisance columns, so v = x. Both entries of Px+x are exactly h.
  expect_false(statistic$comparison$opposite_numerator[[2L]])
  expect_identical(unname(statistic$comparison$plus[2L, 2L]), -h^2)
})

test_that("recovery retains low bits across multiple exponent bands", {
  tiny <- 2^-70
  large <- -2^80
  v <- c(tiny, -.5, tiny, 2^50, 1.5, tiny, tiny, large)
  y <- c(tiny, -2^-40, 1.5, 1.5, large, large, 1.5, tiny)
  p <- c(5L, 2L, 4L, 3L, 1L, 8L, 6L, 7L)
  statistic <- .direct_test_coefficients(rep(0, 8L), y, v, cbind(1:8, p))
  # Rows 1 and 6 cancel. Rows 5, 7 and 8 contribute
  # 1.5*(tiny-large) + tiny*(large-1.5) + large*(1.5-tiny), exactly zero.
  expect_identical(unname(statistic$comparison$minus[1L, 2L]), 0)

  # The true product 1*xmax is finite even when a split product's high
  # component rounds out of range. The two large terms cancel exactly.
  v <- c(1, 1, .5)
  y <- c(.Machine$double.xmax, -.Machine$double.xmax, 2)
  statistic <- .direct_test_coefficients(1:3, y, v, cbind(1:3, c(2L, 1L, 3L)))
  expect_identical(statistic$b, c(1, 1))
})

test_that("a singleton final batch keeps integer and supplied-weight contrasts aligned", {
  # The first 128 rotations fill the 32768-cell batch. The final column
  # is a distinct non-self-inverse rotation, including after a batch split.
  n <- 256L
  rows <- seq_len(n)
  indices <- (outer(rows - 1L, c(0:127, 129L), "+") %% n) + 1L
  x <- (rows * 17L) %% 37L - 18L
  y <- (rows * 11L) %% 19L - 7L
  for (centered in c(FALSE, TRUE)) {
    if (centered) {
      weights <- n * x - sum(x)
      v <- weights / n
      context <- list(numerator_invariant = TRUE, integer_centering_eligible = TRUE)
    } else {
      weights <- v <- ((rows * 3L) %% 13L - 5L) / 8
      context <- NULL
    }
    statistic <- .direct_test_coefficients(x, y, v, indices, context)
    comparison <- statistic$comparison
    lines <- vapply(seq_len(ncol(indices)), function(g) {
      p <- indices[, g]
      c(sum(weights * y[p]), -sum(weights * x[p]))
    }, numeric(2L))
    # All scores and intermediate sums in this oracle are small dyadics.
    expected <- unname(rbind(lines - lines[, 1L], lines + lines[, 1L]))
    expect_identical(comparison$diagnostics$integer_centering_certificate, centered)
    expect_equal(unname(comparison$numerator), expected, tolerance = 0)
    expect_equal(rbind(statistic$b, statistic$m), lines / comparison$numerator_scale,
                 ignore_attr = TRUE, tolerance = 0)
  }
})
