randomized_lines <- function(b, m = numeric(length(b)), alternative = "greater") {
  exactt:::.build_pvalue_curve(list(type = "line", b = b, m = m), alternative,
                               randomized = TRUE)
}

test_that("the 24 permutation example gives the required probabilities and size", {
  for (ties in 1:2) {
    # Re-label every group member as the observed one, including both
    # members of any tie at the critical value.
    for (above in 0:3) {
      bank <- c(rep(0, ties), seq_len(above), -seq_len(24 - ties - above))
      expected <- if (ties == 1L) c(1, 1, .4, 0) else c(1, .7, .2, 0)
      fit <- exactt:::.build_inference(randomized_lines(bank), 0, .1, randomization_draw = .3)
      expect_equal(fit$conditional_rejection_probability, expected[above + 1L])
      expect_identical(fit$reject, expected[above + 1L] >= .3)
      expect_equal(fit$p_value, (above + ties) / 24)
      probabilities <- vapply(seq_along(bank), function(i) {
        curve <- randomized_lines(c(bank[i], bank[-i]))
        exactt:::.build_inference(curve, 0, .1, randomization_draw = .3)$conditional_rejection_probability
      }, numeric(1L))
      expect_equal(mean(probabilities), .1)
    }
  }
})

test_that("one uniform draw selects all randomized steps and their endpoints", {
  b <- c(0, 0, 1, 0, -1, rep(-3, 19))
  curve <- randomized_lines(b, c(0, 0, 1, 1, 1, rep(0, 19)))
  invert <- function(u) exactt:::.build_inference(curve, 0, .1, randomization_draw = u)
  cells <- invert(.3)$conditional_rejection_probability_curve
  expect_equal(cells$n_equal, c(2, 3, 2, 3, 2, 3, 2))
  expect_equal(cells$n_greater, c(0, 0, 1, 1, 2, 2, 3))
  expect_equal(cells$conditional_rejection_probability,
               c(1, .8, .7, 1.4 / 3, .2, .4 / 3, 0))
  ci <- function(u) invert(u)$confidence_interval
  expect_equal(ci(.9)$lower_bound, -1)
  expect_equal(ci(.1)$lower_bound, 1)
  expect_equal(ci(.3), data.frame(lower_bound = 0, upper_bound = Inf,
                                   lower_closed = FALSE, upper_closed = FALSE))
  expect_equal(ci(.5), data.frame(lower_bound = 0, upper_bound = Inf,
                                   lower_closed = TRUE, upper_closed = FALSE))
  expect_true(invert(.3)$reject)
  expect_false(invert(.5)$reject)
})

test_that("point decisions retain gaps, singletons, empty and unbounded sets", {
  ci <- function(m, u) {
    curve <- randomized_lines(c(0, 0), m, "two_sided")
    exactt:::.build_inference(curve, 0, .25, randomization_draw = u)$confidence_interval
  }
  expect_equal(ci(c(0, 1), .1), data.frame(lower_bound = c(-Inf, 0), upper_bound = c(0, Inf),
                                            lower_closed = FALSE, upper_closed = FALSE))
  expect_equal(ci(c(1, 0), .35), data.frame(lower_bound = 0, upper_bound = 0,
                                            lower_closed = TRUE, upper_closed = TRUE))
  expect_equal(nrow(ci(c(1, -1), .25)), 0L)
  expect_equal(ci(c(1, -1), .3), data.frame(lower_bound = -Inf, upper_bound = Inf,
                                             lower_closed = FALSE, upper_closed = FALSE))
})

test_that("the exact draw comparison resolves ties at a rounded cutoff", {
  # The R double for 1/6 is just below the exact fraction (0 + .5) / 3.
  fit <- exactt:::.build_inference(randomized_lines(c(2, 1, 0)), 0, 1 / 6,
                                   randomization_draw = .5)
  expect_false(fit$reject)
  # This draw equals the exact product of 24 and the R double for .1, minus 2.
  fit <- exactt:::.build_inference(randomized_lines(c(0, 1, 2, -1:-21)), 0, .1,
                                   randomization_draw = .40000000000000013)
  expect_true(fit$reject)
})

test_that("probability lookup and reinversion agree with realized membership", {
  fit <- exactt(mpg ~ wt, mtcars, parameter = "wt", n_blocks = 4L, alpha = .1,
                studentize = FALSE, optimization = "none",
                control = exactt_control(randomized = TRUE, randomization_seed = 123L))
  state <- .Random.seed
  cells <- fit$conditional_rejection_probability_curves$wt
  points <- which(cells$beta0.start == cells$beta0.end)
  beta <- c(0, rev(cells$beta0.start[points]), -4, -4, 0)
  prob <- conditional_rejection_probability(fit, beta, parm = 1L)$wt
  expect_equal(prob[1L], fit$results$wt$conditional_rejection_probability)
  expect_equal(prob[1L + seq_along(points)], rev(cells$conditional_rejection_probability[points]))
  expect_equal(tail(prob, 3L), prob[c(length(prob) - 1L, length(prob) - 1L, 1L)])
  for (alpha in c(.1, .25, .5)) {
    ci <- confint(fit, level = 1 - alpha)$wt
    updated <- summary(fit, alpha = alpha)
    expect_identical(ci, updated$confidence_intervals$wt)
    expect_identical(updated$randomization_draw, fit$randomization_draw)
    prob <- conditional_rejection_probability(fit, beta, parm = "wt", alpha = alpha)$wt
    expect_identical(prob, conditional_rejection_probability(updated, beta)$wt)
    included <- vapply(beta, function(x) with(ci, any(
      (x > lower_bound | (lower_closed & x == lower_bound)) &
      (x < upper_bound | (upper_closed & x == upper_bound))
    )), logical(1L))
    expect_identical(included, prob < fit$randomization_draw)
  }
  expect_identical(.Random.seed, state)
  expect_error(conditional_rejection_probability(fit, Inf), "beta0")
  expect_error(conditional_rejection_probability(fit, 0, alpha = 1), "alpha")
  expect_error(conditional_rejection_probability(fit, 0, parm = "missing"), "Unknown")
  default <- exactt(mpg ~ wt, mtcars, n_blocks = 4L, optimization = "none")
  expect_error(conditional_rejection_probability(default, 0), "randomized = TRUE")
})

test_that("randomized OLS curves agree with permutation counts in both signed tails and magnitude", {
  set.seed(8427)
  d <- data.frame(w = rnorm(200), x = rnorm(200), y = rnorm(200))
  beta <- seq(-.4, .4, length.out = 41)
  for (method in c("unstudentized", "pivotal", "keep_x1", "annihilate_x1")) {
    for (alternative in c("two_sided", "less", "greater")) {
      fit <- exactt(y ~ x + w, d, parameter = "x", n_blocks = 4L, alpha = .1,
                    alternative = alternative, studentize = method != "unstudentized",
                    optimization = "none", control = exactt_control(randomized = TRUE,
                      denominator = if (method == "unstudentized") "pivotal" else method))
      scores <- as.matrix(randomization_distribution(fit, beta)$x)
      if (alternative == "less") scores <- -scores
      g <- colSums(sweep(scores, 2L, scores[1L, ], ">"))
      e <- colSums(sweep(scores, 2L, scores[1L, ], "=="))
      expect_equal(conditional_rejection_probability(fit, beta)$x, pmin(1, pmax(0, (2.4 - g) / e)))
      expect_equal(exactt:::.evaluate_pvalue_curve(fit$results$x$pvalue_curve, beta),
                   unname((g + e) / 24))
    }
  }
})

test_that("signed rational tests ignore opposite-score touches and retain exact ties", {
  # At zero the scores are 1, 1, -1, 1. Off zero their magnitudes are
  # 1/sqrt(1+beta^2), 1, 1, and 1/sqrt(1+beta^2), respectively.
  statistic <- direct_rational_fixture(
    data.frame(b = c(1, 1, -1, 2), m = rep(0, 4)),
    rbind(c(1, 1, 1, 4), 0, c(1, 0, 0, 4))
  )
  for (rule in c("keep_x1", "annihilate_x1")) {
    statistic$comparison$denominator_rule <- rule
    for (alternative in c("less", "greater", "two_sided")) {
      curve <- exactt:::.build_pvalue_curve(statistic, alternative, randomized = TRUE)
      counts <- attr(curve, "randomization_counts")
      expect_equal(counts$n_equal, c(2, if (alternative == "two_sided") 4 else 3, 2))
      expect_equal(counts$n_greater, switch(alternative, greater = c(1, 0, 1),
                                           less = c(1, 1, 1), two_sided = c(2, 0, 2)))
    }
  }
})
