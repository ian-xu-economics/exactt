test_that("randomized inference uses exact ties and validates its controls", {
  expect_false(exactt_control()$randomized)
  expect_null(exactt_control()$randomization_seed)
  expect_identical(exactt_control(randomized = TRUE)$comparison_tolerance, 0)
  expect_identical(exactt_control(randomized = TRUE,
                                 comparison_tolerance = NULL)$comparison_tolerance, 0)
  expect_identical(exactt_control(randomized = TRUE, comparison_tolerance = 0L,
                                 randomization_seed = 0)$randomization_seed, 0L)
  expect_error(exactt_control(randomized = TRUE, comparison_tolerance = .Machine$double.eps),
               "comparison_tolerance = 0")
  for (invalid in list(NULL, NA, 1L, "TRUE", c(TRUE, FALSE))) {
    expect_error(exactt_control(randomized = invalid), "randomized")
  }
  for (invalid in list(NA_real_, 1.5, Inf, c(1, 2), "1", TRUE, 2^31)) {
    expect_error(exactt_control(randomization_seed = invalid), "randomization_seed")
  }
  edited <- exactt_control()
  edited$randomized <- TRUE
  expect_error(exactt(mpg ~ wt, mtcars, control = edited), "comparison_tolerance = 0")

  old_control <- exactt_control()
  old_control[c("randomized", "randomization_seed")] <- NULL
  old_fit <- exactt(mpg ~ wt, mtcars, n_blocks = 2L, studentize = FALSE,
                    optimization = "none", control = old_control)
  expect_null(old_fit$randomization_draw)
  expect_identical(old_fit$results$wt$statistic$comparison_tolerance,
                   old_control$comparison_tolerance)
})

randomized_control_fit <- function(randomized, seed = NULL, workers = FALSE,
                                   parameter = c("wt", "hp")) {
  exactt(mpg ~ wt + hp, mtcars, parameter = parameter, n_blocks = 4L,
         studentize = FALSE, optimization = "none",
         control = exactt_control(randomized = randomized, randomization_seed = seed,
                                  comparison_tolerance = 0, n_perms = 7L,
                                  permutation_algorithm = "heap", backend = "R",
                                  return_permutation_matrices = TRUE,
                                  parallel = workers, parallel_type = "PSOCK"))
}

test_that("one fit-wide draw follows permutation seeds and replays independently", {
  set.seed(84)
  expected_seeded_draw <- stats::runif(1L)

  set.seed(241)
  conservative <- randomized_control_fit(FALSE)
  state_after_seeds <- .Random.seed
  expected_unseeded_draw <- stats::runif(1L)
  state_after_draw <- .Random.seed
  expect_null(conservative$randomization_draw)

  set.seed(241)
  unseeded <- randomized_control_fit(TRUE)
  expect_identical(unseeded$randomization_draw, expected_unseeded_draw)
  expect_identical(.Random.seed, state_after_draw)

  set.seed(241)
  seeded <- randomized_control_fit(TRUE, 84L)
  expect_identical(seeded$randomization_draw, expected_seeded_draw)
  expect_identical(.Random.seed, state_after_seeds)
  for (fit in list(seeded, unseeded)) {
    for (parameter in names(fit$results)) {
      result <- fit$results[[parameter]]
      expect_identical(result$randomization_draw, fit$randomization_draw)
      expect_identical(result$conditional_rejection_probability_curve,
                       fit$conditional_rejection_probability_curves[[parameter]])
      expect_identical(result$diagnostics$permutation_structure$permutation_indices,
                       conservative$results[[parameter]]$diagnostics$permutation_structure$permutation_indices)
    }
  }
  set.seed(725)
  expect_identical(randomized_control_fit(TRUE, 84L, parameter = "hp")$randomization_draw,
                   expected_seeded_draw)
  set.seed(241)
  expect_identical(randomized_control_fit(TRUE, parameter = c("hp", "wt"))$randomization_draw,
                   expected_unseeded_draw)
})

test_that("parallel fits share the fit-wide draw and reproduce sequential curves", {
  skip_on_cran()
  set.seed(926)
  local <- randomized_control_fit(TRUE)
  expected_state <- .Random.seed
  set.seed(926)
  workers <- randomized_control_fit(TRUE, workers = 2L)
  expect_identical(.Random.seed, expected_state)
  expect_identical(workers$randomization_draw, local$randomization_draw)
  expect_identical(lapply(workers$results, `[[`, "randomization_draw"),
                   lapply(local$results, `[[`, "randomization_draw"))
  expect_identical(workers$conditional_rejection_probability_curves,
                   local$conditional_rejection_probability_curves)
})
