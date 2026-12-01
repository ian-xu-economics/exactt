# Deterministic designs and independent pointwise oracles for direct OLS.
direct_comparison_data <- function() {
  data.frame(
    y = c(2, -1, 5, 0, 4, 3, 1, 7, -3, 6, 2, -4, 8, 1, 3, -2, 5, 4),
    x = c(1, 4, -2, 3, -1, 2, -2, 0, 5, 1, 3, -4, 2, 6, -1, 0, 4, 3),
    z = c(0, 2, 1, -1, 3, 2, 1, -2, 4, 0, 2, 1, -1, 3, 0, 2, -2, 4)
  )
}

direct_degenerate_data <- function() {
  z1 <- z2 <- matrix(0, 6L, 5L)
  for (k in 2:5) z1[k - 1L, k] <- 1
  z2[5L, 2L] <- z2[6L, 3L] <- 1
  rows <- seq_len(30L)
  data.frame(y = (rows * 7 %% 19) / 3, x = (rows * 13 %% 17) / 5,
             z1 = as.vector(z1), z2 = as.vector(z2),
             z3 = rep(c(1, 1, 0, 0, 1, 0), 5L))
}

# Only the swap of the first two blocks fixes x - sign*z. The nuisance block
# contrasts are not saturated, so the rest of the group has distinct slopes.
direct_nuisance_symmetry_data <- function(sign = 1) {
  z <- c(1, 4, 2, 7, 3, 9, 8, 2, 5, 0, 6, 3, 4, 9, 1, 6, 2, 8)
  w <- c(rep(c(0, 1, 2, 0, 1, 3), 2L), c(2, 0, 1, 3, 4, 0))
  data.frame(y = sin(1:18) + (1:18) %% 5, x = sign * z + w, z = z)
}

fit_direct_example <- function(studentize = FALSE, denominator = "pivotal",
                                alternative = "greater") {
  exactt(
    y ~ x + z, data = direct_comparison_data(), parameter = "x", n_blocks = 3L,
    optimization = "none", studentize = studentize, alternative = alternative,
    control = exactt_control(
      denominator = denominator,
      canonical_ordering = FALSE, return_permuted_data = TRUE,
      return_permutation_matrices = TRUE
    )
  )
}

# Evaluate each statistic from OLS residuals without using comparison coefficients.
direct_ols_oracle <- function(fit, beta, studentize, denominator) {
  result <- fit$results$x
  frame <- result$row_permuted_data
  design <- model.matrix(fit$formula, frame)
  x <- design[, "x"]
  y <- model.response(frame)
  nuisance <- design[, colnames(design) != "x", drop = FALSE]
  permutation_structure <- result$diagnostics$permutation_structure
  indices <- permutation_structure$permutation_indices
  basis <- permutation_structure$basis_indices
  orbit <- function(values) {
    do.call(cbind, lapply(seq_len(ncol(values)), function(j) {
      matrix(values[, j][basis], nrow(basis))
    }))
  }
  nuisance_orbit <- orbit(nuisance)
  residual <- function(design, values) lm.fit(design, values)$residuals
  v <- as.numeric(residual(nuisance_orbit, x))
  denominator_design <- switch(denominator,
    pivotal = cbind(1, nuisance_orbit, orbit(matrix(x, ncol = 1L))),
    keep_x1 = cbind(1, nuisance_orbit),
    annihilate_x1 = cbind(1, nuisance_orbit, x)
  )
  if (studentize && denominator == "pivotal") {
    pivotal_residuals <- residual(denominator_design, y)
  }
  vapply(beta, function(b) {
    vapply(seq_len(ncol(indices)), function(g) {
      p <- indices[, g]
      numerator <- sum(v * (y[p] - b * x[p]))
      if (!studentize) return(numerator)
      errors <- if (denominator == "pivotal") {
        pivotal_residuals[p]
      } else {
        residual(denominator_design, y[p] - b * x[p])
      }
      numerator / sqrt(sum(v^2 * errors^2))
    }, numeric(1L))
  }, numeric(ncol(indices)))
}

direct_oracle_pvalue <- function(values, alternative) {
  apply(values, 2L, function(x) {
    switch(alternative, greater = mean(x >= x[[1L]]),
           less = mean(x <= x[[1L]]), two_sided = mean(abs(x) >= abs(x[[1L]])))
  })
}

# Exact small affine fixtures exercise the curve representation independently
# of the residualization engine, including arbitrary signs of slope gaps.
direct_line_fixture <- function(b, m) {
  identity <- c(b[[1L]], m[[1L]])
  numerator <- rbind(b - b[[1L]], m - m[[1L]], b + b[[1L]], m + m[[1L]])
  list(version = 1L, identity = identity, numerator = numerator,
       minus = numerator[1:2, , drop = FALSE],
       plus = numerator[3:4, , drop = FALSE],
       denominator_type = "constant", root_tolerance = 1e-8,
       denominator = matrix(rep(c(1, 0, 0), length(b)), 3L),
       denominator_delta = matrix(0, 3L, length(b)),
       denominator_factor = matrix(rep(c(1, 0, 0), length(b)), 3L))
}

# Construct direct comparison coefficients for hand-specified, positive
# quadratic variances D(t) = constant + linear*t + quadratic*t^2.
direct_rational_fixture <- function(numerator, denominator, comparison_tolerance = 0) {
  comparison <- direct_line_fixture(numerator$b, numerator$m)
  scales <- sqrt(denominator[1L, ])
  along <- denominator[2L, ] / (2 * scales)
  comparison$denominator <- denominator
  comparison$denominator_delta <- sweep(denominator, 1L, denominator[, 1L])
  comparison$denominator_factor <- rbind(scales, along, sqrt(denominator[3L, ] - along^2))
  comparison$denominator_type <- "polynomial"
  comparison$denominator_rule <- "keep_x1"
  comparison$comparison_tolerance <- comparison_tolerance
  list(type = "rational", numerator = numerator,
       root_tolerance = comparison$root_tolerance, comparison = comparison,
       comparison_tolerance = comparison_tolerance)
}
