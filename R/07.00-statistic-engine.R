#' Build the statistic object for one parameter
#'
#' @param y Outcome matrix.
#' @param X1 Primary regressor matrix.
#' @param X2 Nuisance regressor matrix.
#' @param permutation_indices Row permutations used for p-values.
#' @param basis_indices Basis indices used for block-permuted nuisance designs.
#' @param x1_annihilated Residualized primary regressor for OLS inference.
#' @param studentize If `TRUE`, studentize the statistic.
#' @param denominator Denominator rule from `exactt_control()`.
#' @param alternative Alternative hypothesis.
#' @param control Control object from `exactt_control()`.
#' @param z_annihilated Optional residualized excluded instruments for IV.
#' @param comparison_context Optional projection metadata for direct comparisons.
#'
#' @return A statistic object of type `"line"`, `"rational"`, or
#'   `"quadratic"`.
#'
#' @details
#' OLS statistics are represented as affine functions of the null value, with
#' either constant, numeric, or beta-dependent denominators. IV statistics are
#' represented as quadratic forms.
#'
#' @noRd
.compute_statistic_engine <- function(
    y,
    X1,
    X2,
    permutation_indices,
    basis_indices,
    x1_annihilated,
    studentize,
    denominator,
    alternative,
    control,
    z_annihilated = NULL,
    comparison_context = NULL
) {
  if (!is.null(z_annihilated)) {
    statistic <- .compute_iv_statistic_engine(
      y = y,
      X1 = X1,
      X2 = X2,
      z_annihilated = z_annihilated,
      permutation_indices = permutation_indices,
      basis_indices = basis_indices,
      studentize = studentize,
      root_tolerance = control$denominator_root_tolerance,
      tied_iv_actions = comparison_context$tied_iv_actions
    )
    # Keep diagnostic access from partially matching comparison_tolerance.
    statistic["comparison"] <- list(NULL)
    statistic$comparison_tolerance <- .resolve_comparison_tolerance(control$comparison_tolerance)
    return(statistic)
  }
  .compute_ols_statistic_engine(
    y, X1, X2, permutation_indices, basis_indices, x1_annihilated,
    studentize, denominator, alternative, control, comparison_context
  )
}
