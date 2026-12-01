# Independent scope, scaling and exact-rank review of the narrow certificate.
integer_review_permutations <- function(n) {
  rows <- as.matrix(expand.grid(rep(list(seq_len(n)), n)))
  rows <- rows[apply(rows, 1L, function(p) length(unique(p)) == n), , drop = FALSE]
  identity <- which(apply(rows, 1L, function(p) identical(as.integer(p), seq_len(n))))
  t(rows[c(identity, setdiff(seq_len(nrow(rows)), identity)), , drop = FALSE])
}

integer_review_fit <- function(data, backend = "R", formula = y ~ x,
                               studentize = FALSE, extra = list()) {
  control <- do.call(exactt_control, c(list(backend = backend,
    canonical_ordering = FALSE), extra))
  exactt(formula, data, parameter = "x", n_blocks = 5L,
    studentize = studentize, optimization = "none", control = control)
}

test_that("integer contrast bounds cover typed inputs and every integer operation", {
  indices <- cbind(1:2, 2:1)
  # n*x exceeds 32-bit integer range, although the exact centered weights are
  # just -1 and 1. The helper must operate in binary64, not integer arithmetic.
  value <- exactt:::.direct_integer_centered_coefficients(
    c(2147483646L, 2147483647L), c(0L, 1L), indices)
  expect_identical(value$identity, c(b = 1, m = -1))
  expect_identical(unname(value$gaps[, 2L]), c(-2, 2, 0, 0))
  boundary <- 2^24
  expect_type(exactt:::.direct_integer_centered_coefficients(
    c(0, boundary), c(0, boundary), indices), "list")
  expect_null(exactt:::.direct_integer_centered_coefficients(
    c(0, boundary + 1), c(0, boundary + 1), indices))
  expect_type(exactt:::.direct_integer_centered_coefficients(
    rep(2^47, 2L), c(0, 1), indices), "list")
  expect_null(exactt:::.direct_integer_centered_coefficients(
    rep(2^47 + 1, 2L), c(0, 1), indices))
  for (bad in list(c(0, NA_real_), c(0, NaN), c(0, Inf), c(0, .5))) {
    expect_null(exactt:::.direct_integer_centered_coefficients(bad, c(0, 1), indices))
    expect_null(exactt:::.direct_integer_centered_coefficients(c(0, 1), bad, indices))
  }
})

test_that("integer comparison roots retain affine shifts and binary unit changes", {
  data <- data.frame(x = c(0, 0, 0, 1, 1, 2, 2, 2, 4, 4),
                     y = c(-1, -1, -1, -1, 0, 0, 0, 1, -1, -1))
  original <- integer_review_fit(data)
  shifted <- data; shifted$x <- shifted$x + 7; shifted$y <- shifted$y - 5
  translated <- integer_review_fit(shifted)
  expect_identical(translated$results$x$pvalue_curve, original$results$x$pvalue_curve)
  expect_identical(translated$results$x$statistic$comparison$minus,
                   original$results$x$statistic$comparison$minus)
  expect_identical(translated$results$x$statistic$comparison$plus,
                   original$results$x$statistic$comparison$plus)
  scaled <- data; scaled$x <- 2 * scaled$x; scaled$y <- 4 * scaled$y
  units <- integer_review_fit(scaled)
  expected <- original$results$x$pvalue_curve
  expected$beta0.start <- 2 * expected$beta0.start
  expected$beta0.end <- 2 * expected$beta0.end
  boundary_counts <- attr(expected, "boundary_rank_counts")
  if (!is.null(boundary_counts)) {
    boundary_counts$beta <- 2 * boundary_counts$beta
    attr(expected, "boundary_rank_counts") <- boundary_counts
  }
  expect_identical(units$results$x$pvalue_curve, expected)
  beta <- c(-2, -1, -.5, 0, .5, 1, 2)
  expect_identical(as.matrix(randomization_distribution(units, 2 * beta)$x),
                   `colnames<-`(8 * as.matrix(randomization_distribution(original, beta)$x),
                                paste0("beta.null.", 2 * beta)))
  compiled <- integer_review_fit(data, backend = "Rcpp")
  expect_identical(compiled$results$x$statistic, original$results$x$statistic)
  expect_identical(compiled$results$x$pvalue_curve, original$results$x$pvalue_curve)
})

test_that("integer certification excludes expert overrides and unsupported designs", {
  data <- data.frame(x = c(0, 0, 0, 1, 1, 2, 2, 2, 4, 4),
                     y = c(-1, -1, -1, -1, 0, 0, 0, 1, -1, -1), z = 1:10)
  alternatives <- list(
    integer_review_fit(transform(data, x = x + .25)),
    integer_review_fit(transform(data, y = y + .25)),
    integer_review_fit(transform(data, y = y * 2^46)),
    integer_review_fit(data, formula = y ~ 0 + x),
    integer_review_fit(data, formula = y ~ x + z),
    integer_review_fit(data, extra = list(x1_annihilated = matrix(data$x - mean(data$x)))),
    integer_review_fit(data, extra = list(permutation_indices = cbind(1:10, 10:1),
                                        basis_indices = cbind(1:10, 10:1)))
  )
  for (fit in alternatives) {
    comparison <- fit$results$x$statistic$comparison
    expect_false(comparison$diagnostics$integer_centering_certificate)
    expect_identical(comparison$numerator_scale, 1)
    expect_identical(comparison$diagnostics$integer_keep_x1_zero_audit, "unsupported")
  }
})

test_that("keep_x1 integer audit has correct signed and inclusive rank logic", {
  indices <- integer_review_permutations(3L)
  x <- c(-1, 0, 1)
  # Include positive, negative, and zero identity statistics. Denominators are
  # strictly positive for every action in every one of these fixtures.
  outcomes <- list(c(-2, 0, 3), c(2, 0, -3), c(1, -2, 1))
  for (y in outcomes) {
    w <- 3 * x - sum(x); r <- 3 * y - sum(y)
    score <- colSums(w * matrix(y[indices], 3L))
    variance <- colSums(w^2 * matrix(r[indices]^2, 3L))
    cross <- score^2 * variance[1L] - score[1L]^2 * variance
    stopifnot(all(variance > 0), max(abs(cross)) < 2^53)
    # Different signs order directly. Equal signs compare squared magnitudes,
    # reversing that order for negative values, without computing square roots.
    direction <- ifelse(sign(score) == sign(score[1L]), sign(score) * sign(cross),
                        sign(score - score[1L]))
    oracle <- list(greater = direction >= 0, less = direction <= 0, two_sided = cross >= 0)
    for (tail in names(oracle)) for (g in 2:ncol(indices)) {
      check <- function(flip = FALSE) {
        local_mocked_bindings(.direct_pair_active = function(comparison, g0, beta, alternative) {
          value <- oracle[[alternative]][g0]
          if (flip && alternative == tail && g0 == g) !value else value
        }, .package = "exactt")
        exactt:::.audit_integer_keep_x1_zero(NULL, x, y, indices)
      }
      expect_identical(check(), "agreed_at_zero_only")
      expect_error(check(TRUE), "exact bounded-integer keep_x1 audit detected")
    }
  }
})

test_that("keep_x1 guard bounds do not become an unconditional failure", {
  indices <- cbind(1:2, 2:1)
  local_mocked_bindings(.direct_pair_active = function(comparison, g, beta, alternative) {
    switch(alternative, greater = FALSE, less = TRUE, two_sided = TRUE)
  }, .package = "exactt")
  # The exact cross-product bound is 2^(1 + 8*k): k=6 is supported, k=7 is not.
  expect_identical(exactt:::.audit_integer_keep_x1_zero(NULL,
    c(0, 2^6), c(0, 2^6), indices), "agreed_at_zero_only")
  expect_identical(exactt:::.audit_integer_keep_x1_zero(NULL,
    c(0, 2^7), c(0, 2^7), indices), "unsupported")
  expect_identical(exactt:::.audit_integer_keep_x1_zero(NULL,
    c(0, 1), c(1, 1), indices), "unsupported")
  expect_identical(exactt:::.audit_integer_keep_x1_zero(NULL,
    c(0, 1), c(0, .5), indices), "unsupported")
})

test_that("both backends fail closed on the proven studentized counterexample", {
  data <- data.frame(x = c(0, 0, 0, 1, 1, 2, 2, 2, 4, 4),
                     y = c(-1, -1, -1, -1, 0, 0, 0, 1, -1, -1))
  for (backend in c("R", "Rcpp")) {
    expect_error(integer_review_fit(data, backend = backend, studentize = TRUE,
                                    extra = list(denominator = "keep_x1",
                                                 comparison_tolerance = 0)),
                 "exact bounded-integer keep_x1 audit detected")
  }
})
