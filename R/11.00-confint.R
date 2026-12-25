#' Extract confidence sets by exact test inversion
#'
#' Inverts the stored p-value curves without rerunning permutations or ordering
#' optimization. Confidence sets may be empty, disconnected, or unbounded.
#'
#' @param object An object returned by [exactt()].
#' @param parm Optional coefficient names or positions; defaults to all tested
#'   coefficients.
#' @param level Confidence level strictly between zero and one.
#' @param ... Unused.
#'
#' @return A named list of data frames with `lower_bound` and `upper_bound`
#'   columns. Each row is one connected
#'   component. A zero-row data frame denotes an empty set. Randomized fits
#'   include logical `lower_closed` and `upper_closed` columns specifying
#'   whether the corresponding endpoints belong to the set.
#'
#' @details For the default test, accepted null values satisfy `p(beta0) > alpha`.
#'   Randomized fits reuse their single uniform draw at every level. The
#'   confidence set contains a null value when the draw exceeds the
#'   [conditional_rejection_probability()] for that value and level. Requesting
#'   the fitted confidence level reuses the original `alpha`. For a different
#'   level given to at most 15 decimal places, the package takes the decimal
#'   complement before converting the cutoff to an R number. For example,
#'   `level = 0.90` uses the same cutoff as `alpha = 0.10`. Other levels
#'   use floating-point subtraction. Certified integer comparisons use the
#'   stored rank fractions. Reported bounds are numerical approximations
#'   when boundaries cannot be represented exactly.
#'   Coverage is marginal for each coefficient, not simultaneous across all
#'   selected coefficients. Validity requires the exchangeability assumptions
#'   for the chosen permutation action and a valid ordering rule.
#'
#' @examples
#' d <- data.frame(y = c(1, 4, 2, 5, 3, 7), x = c(0, 1, 0, 1, 0, 1))
#' fit <- exactt(y ~ x, d, parameter = "x", n_blocks = 2,
#'               studentize = FALSE, optimization = "none")
#' confint(fit)
#'
#' @method confint exactt
#' @export
confint.exactt <- function(object, parm = NULL, level = 0.95, ...) {
  .check_exactt_report_object(object)
  .check_scalar_numeric(level, "level", lower = 0, upper = 1,
                        lower_inclusive = FALSE, upper_inclusive = FALSE)
  parameters <- .resolve_randomization_distribution_parameters(object, parm)
  result <- lapply(parameters, function(parameter) {
    fit <- object$results[[parameter]]
    fitted_alpha <- fit[["alpha"]]
    if (is.null(fitted_alpha)) fitted_alpha <- object[["alpha"]]
    alpha <- .confidence_level_alpha(level, fitted_alpha)
    if (!is.null(fit$randomization_draw)) {
      return(.randomized_inversion(fit$pvalue_curve, alpha,
                                   fit$randomization_draw)$confidence_interval)
    }
    .extract_confidence_interval(fit$pvalue_curve, alpha)
  })
  names(result) <- parameters
  result
}

# Convert a level in (0, 1) to the cutoff used for strict confidence-set inversion.
.confidence_level_alpha <- function(level, fitted_alpha) {
  if (!is.null(fitted_alpha) && level == 1 - fitted_alpha) return(fitted_alpha)

  # All integers through 10^15 are exact doubles. For a level on this decimal
  # grid, form the complement in integer units so .90 and .10 share a cutoff.
  scale <- 1e15
  units <- round(level * scale)
  if (units / scale == level) return((scale - units) / scale)

  # A tiny positive level can round 1-level to 1. Only p=1 qualifies then.
  min(1 - level, 1 - .Machine$double.neg.eps)
}
