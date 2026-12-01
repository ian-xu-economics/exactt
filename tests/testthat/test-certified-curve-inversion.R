# These curves distinguish open interval ranks from the rank at the displayed
# crossing, independently of projection and root construction.
.boundary_test_curve <- function(interval_ranks, point_rank, count = 4) {
  curve <- exactt:::.make_pvalue_curve(0, interval_ranks, count)
  attr(curve, "certified_action_count") <- count
  attr(curve, "boundary_rank_counts") <- data.frame(beta = 0, rank = point_rank)
  curve
}

test_that("rounded crossings use their authoritative point ranks", {
  curve <- .boundary_test_curve(c(2, 3), 2)
  expect_equal(exactt:::.evaluate_pvalue_curve(curve, c(-1, 0, 1)),
               c(.5, .5, .75), tolerance = 0)
  interval <- exactt:::.extract_confidence_interval(curve, .6)
  expect_equal(interval, data.frame(lower_bound = 0, upper_bound = Inf))
  expect_identical(attr(exactt:::.check_pvalue_curve(curve), "boundary_rank_counts"),
                   attr(curve, "boundary_rank_counts"))
})

test_that("confidence inversion preserves excluded points and isolated points", {
  gap_curve <- .boundary_test_curve(c(3, 3), 1)
  gap <- exactt:::.extract_confidence_interval(gap_curve, .5)
  expect_equal(gap, data.frame(lower_bound = c(-Inf, 0), upper_bound = c(0, Inf)))
  expect_equal(exactt:::.evaluate_pvalue_curve(gap_curve, c(-1, 0, 1)), c(.75, .25, .75))
  singleton_curve <- .boundary_test_curve(c(1, 1), 3)
  singleton <- exactt:::.extract_confidence_interval(singleton_curve, .5)
  expect_equal(singleton, data.frame(lower_bound = 0, upper_bound = 0))
  expect_equal(exactt:::.evaluate_pvalue_curve(singleton_curve, c(-1, 0, 1)), c(.25, .75, .25))
  joined <- exactt:::.extract_confidence_interval(.boundary_test_curve(c(3, 3), 3), .5)
  expect_equal(joined, data.frame(lower_bound = -Inf, upper_bound = Inf))
  expect_equal(nrow(exactt:::.extract_confidence_interval(
    .boundary_test_curve(c(1, 1), 1), .5)), 0L)
})

test_that("certified rank inversion compares stored alpha without rounding p", {
  curve <- exactt:::.make_pvalue_curve(numeric(), 1, 3)
  attr(curve, "certified_action_count") <- 3
  attr(curve, "boundary_rank_counts") <- data.frame(beta = numeric(), rank = numeric())
  # The stored binary64 value 1/3 is strictly smaller than rational 1/3.
  expect_equal(nrow(exactt:::.extract_confidence_interval(curve, 1 / 3)), 1L)
  expect_equal(nrow(exactt:::.extract_confidence_interval(
    curve, 1 / 3 + .Machine$double.eps)), 0L)
  expect_identical(exactt:::.certified_rank_above_alpha(c(0, 1, 2, 3), 3, 1 / 3),
                   c(FALSE, TRUE, TRUE, TRUE))
  expect_identical(exactt:::.certified_rank_above_alpha(c(1, 2, 3), 4, .5),
                   c(FALSE, FALSE, TRUE))
})

test_that("malformed certified boundary metadata fails explicitly", {
  curve <- .boundary_test_curve(c(2, 3), 2)
  bad <- curve
  attr(bad, "certified_action_count") <- Inf
  expect_error(exactt:::.check_pvalue_curve(bad), "Invalid certified")
  bad <- curve
  attr(bad, "boundary_rank_counts") <- data.frame(beta = 1, rank = 2)
  expect_error(exactt:::.check_pvalue_curve(bad), "Invalid certified")
  bad <- curve
  attr(bad, "boundary_rank_counts") <- data.frame(beta = 0, rank = 2.5)
  expect_error(exactt:::.check_pvalue_curve(bad), "Invalid certified")
  bad <- curve
  attr(bad, "boundary_rank_counts") <- NULL
  expect_error(exactt:::.check_pvalue_curve(bad), "Invalid certified")
})
