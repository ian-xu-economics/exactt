# Two strata of four complete blocks. Each block has eight observations.
.stratified_iv_block_data <- function() {
  set.seed(172)
  data <- expand.grid(position = 1:8, block = 1:4, stratum = factor(1:2))
  data$label <- factor(data$block)
  data$w <- rnorm(64)
  data$x <- c(1, 1, -1, -1)[data$block] + rnorm(64)
  data$y <- data$w + c(rep(rnorm(8), 4L), rep(rnorm(8), 4L))
  for (stratum in 1:2) {
    for (block in 2:4) {
      data[[paste0("z", stratum, block)]] <- as.integer(
        as.integer(data$stratum) == stratum & data$block == block
      )
    }
  }
  data
}

.stratified_iv_block_formulas <- list(
  synchronized = y ~ x + w + stratum | w + stratum + label,
  unsynchronized = y ~ x + w + stratum | w + stratum + z12 + z13 + z14 + z22 + z23 + z24
)

.stratified_iv_block_fit <- function(data, coupling, formula = .stratified_iv_block_formulas[[coupling]],
                                     tolerance = 100 * .Machine$double.eps) {
  exactt(formula, data, parameter = "x", studentize = TRUE, optimization = "none",
         stratum_coupling = coupling, block_config = data.frame(n_observations = c(32L, 32L), n_blocks = 4L),
         control = exactt_control(canonical_ordering = FALSE, comparison_tolerance = tolerance))
}

test_that("pivotal IV preserves all the block-contrast ties under either stratum coupling", {
  data <- .stratified_iv_block_data()
  counts <- c(synchronized = 24L, unsynchronized = 576L)
  for (coupling in names(counts)) {
    count <- counts[[coupling]]
    for (tolerance in c(0, 100 * .Machine$double.eps)) {
      fit <- .stratified_iv_block_fit(data, coupling, tolerance = tolerance)
      result <- fit$results$x
      expect_identical(result$p_value, 1)
      expect_identical(result$pvalue_curve$pvals, 1)
      expect_identical(confint(fit)$x, data.frame(lower_bound = -Inf, upper_bound = Inf))
      expect_identical(unname(result$statistic$coefficient_gaps), matrix(0, 3L, count))
      scores <- unname(as.matrix(randomization_distribution(fit, c(-1, 0, 1))$x))
      expect_identical(scores, matrix(rep(scores[1L, ], each = count), nrow = count))
      expect_gt(scores[1L, 3L], 1)
    }
  }
  data$y <- 0
  for (coupling in names(counts)) {
    expect_error(.stratified_iv_block_fit(data, coupling), "covariance matrix is singular")
  }
})

test_that("separate block contrasts use the nuisance span under both couplings", {
  data <- .stratified_iv_block_data()
  # The intercept and v - w span both stratum means; no nuisance column
  # is itself the stratum indicator.
  data$v <- data$w + as.integer(data$stratum == "2")
  formula <- y ~ x + w + v | w + v + z12 + z13 + z14 + z22 + z23 + z24
  for (coupling in names(.stratified_iv_block_formulas)) {
    result <- .stratified_iv_block_fit(data, coupling, formula)$results$x
    expect_identical(result$pvalue_curve$pvals, 1)
    expect_true(all(result$statistic$coefficient_gaps == 0))
  }
})

test_that("stratified pivotal IV distinguishes block designs with different permutation scores", {
  data <- .stratified_iv_block_data()
  # One shared instrument basis can change under independent permutations.
  pooled <- .stratified_iv_block_fit(data, "unsynchronized", .stratified_iv_block_formulas$synchronized)
  # Separate contrasts using a common intercept need the second stratum mean.
  no_stratum_effect <- .stratified_iv_block_fit(
    data, "unsynchronized", y ~ x + w | w + z12 + z13 + z14 + z22 + z23 + z24
  )
  # A/B swap in stratum 2 leaves each individual block constant but gives the
  # instrument columns different meanings across the two synchronized strata.
  south <- data$stratum == "2"
  data$label[south] <- c("2", "1", "3", "4")[data$block[south]]
  mismatched <- .stratified_iv_block_fit(data, "synchronized")
  for (fit in list(pooled, no_stratum_effect, mismatched)) {
    scores <- as.numeric(as.matrix(randomization_distribution(fit, 1)$x))
    expect_gt(diff(range(scores)), 1e-6)
  }
})
