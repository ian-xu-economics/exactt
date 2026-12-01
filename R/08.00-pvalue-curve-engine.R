#' Build a p-value curve from a statistic object
#'
#' @param statistic Internal statistic object from `.compute_statistic_engine()`.
#' @param alternative Alternative hypothesis.
#' @param prepared Optional comparison prepared by module 07.
#'
#' @return A data frame with `beta0.start`, `beta0.end`, and `pvals`.
#'
#' @details
#' The returned rows form a partition of the real line, except for singleton
#' rows used when inclusive ties exceed both neighboring interval counts.
#'
#' @noRd

.build_pvalue_curve <- function(statistic, alternative, prepared = NULL) {
  alternative <- match.arg(alternative, c("two_sided", "less", "greater"))
  if (!is.null(statistic[["comparison"]]) || identical(statistic$type, "line")) {
    return(.build_ols_pvalue_curve(statistic, alternative, prepared))
  }
  if (identical(statistic$type, "quadratic")) {
    return(.build_iv_pvalue_curve(statistic, alternative, prepared))
  }
  .abort("Expected direct OLS comparison coefficients or a quadratic IV statistic.",
         call. = FALSE)
}
