#' Set advanced options for `exactt()`
#'
#' `exactt_control()` collects options that most users can leave at their
#' defaults. Pass the result to the `control` argument of [exactt()].
#'
#' @param n_perms Number of permutations to use when permutation indices are not
#'   supplied. If `NULL`, [exactt()] enumerates the selected group when
#'   feasible. For a cyclic group, a smaller `n_perms` samples cyclic shifts
#'   from the full group (or the Cartesian product across unsynchronized
#'   strata) while retaining the full theoretical orbit basis. This is a joint
#'   count; use `block_config$n_perms` for per-stratum counts instead.
#' @param optimization_params Optional list of settings passed to the genetic
#'   algorithm used by `optimization = "basic"` or `"advanced"`. Settings use
#'   the argument names from [GA::ga()], including `maxiter`, `run`, `popSize`,
#'   `monitor`, and `seed`. Use `"advanced"` to customize `maxiter` (default
#'   100); `"basic"` fixes it at 10. Both allow `monitor = TRUE` to print
#'   search progress or `monitor = FALSE` to run quietly. Missing
#'   `parallel`, `parallel = FALSE`, and `parallel = 0` run GA serially.
#'   Explicit `parallel = 1` uses GA's doRNG-backed parallel path with one
#'   worker. Use `parallel = TRUE` or a worker count greater than one to request
#'   multi-worker GA-level parallel fitness evaluation.
#' @param ordering_constant_weight Retained compatibility option, between zero
#'   and one. Must be zero when `optimization = "basic"` or `"advanced"`:
#'   full-group ordering fitness excludes group-fixed observations and has no
#'   fixed-remainder fitness component. It is unused when
#'   `optimization = "none"`.
#' @param x1_annihilated Optional vector of numerator weights for unstudentized
#'   OLS tests. The vector takes
#'   the place of the residualized tested regressor and may contain weights
#'   from another test. Use weights appropriate to that test and aligned with
#'   the analysis rows. Requires `studentize = FALSE` and `optimization = "none"`.
#' @param denominator Denominator used in the statistic. One of `"pivotal"`,
#'   `"annihilate_x1"`, or `"keep_x1"`. Tests of endogenous IV coefficients
#'   require `"pivotal"`. Studentized IV fits the outcome residuals once and
#'   permutes them for every covariance estimate, including with a supplied basis.
#' @param denominator_root_tolerance Positive tolerance used when solving
#'   denominator roots.
#' @param max_batch_cells Positive integer giving the maximum number of
#'   observation-by-permutation cells in one direct studentized OLS variance
#'   batch for `"pivotal"` or `"keep_x1"`. Defaults to 13,107,200.
#'   If one permutation exceeds the limit, R processes one column at a time.
#'   At the default limit, a full native batch uses 200 MiB for the two
#'   pivotal product matrices or 500 MiB for the five columns of products per
#'   permutation in `"keep_x1"`. Indices and other fit allocations use
#'   additional memory. Each parallel worker can allocate its own batch.
#' @param comparison_tolerance Relative near-tie cutoff, a finite numeric scalar
#'   in `[0, 1)`. `NULL` uses `100 * .Machine$double.eps` (approximately
#'   `2.22e-14`). Set zero for strict statistic comparisons. Use
#'   `denominator_root_tolerance` to control root solving.
#' @param parallel_type Cluster type for clusters created by [exactt()]. Use
#'   `"auto"`, `"PSOCK"`, or `"FORK"`.
#' @param permutation_algorithm Algorithm used to enumerate block-label
#'   permutations. Use `"auto"`, `"RcppAlgos"`, or `"heap"`. This is a single
#'   per-call setting; permutation algorithms cannot be specified per stratum.
#' @param permutation_method Compatibility alias for `permutation_algorithm`.
#'   If both arguments are supplied they must agree.
#' @param permutation_indices Optional precomputed permutation-index matrix.
#' @param basis_indices Optional precomputed basis-index matrix. For direct OLS
#'   with package-computed weights, the supplied basis applied to \eqn{X_2}
#'   must span the full nuisance orbit \eqn{G X_2} for the intended permutation
#'   group, including when only some group elements are used to compute the
#'   p-value. The caller is responsible for this span condition.
#' @param canonical_ordering If `TRUE`, reorder the input rows into the
#'   deterministic canonical ordering before constructing the permutation
#'   structure and running any requested ordering optimization. If `FALSE`,
#'   retain the input row order. This does not disable `optimization = "basic"`
#'   or `"advanced"`.
#' @param return_permutation_matrices If `TRUE`, store the generated or supplied
#'   `permutation_indices` and `basis_indices` matrices inside each parameter's
#'   `diagnostics$permutation_structure`. Defaults to `FALSE` to keep fitted
#'   objects compact.
#' @param return_permuted_data If `TRUE`, store the row-permuted model-frame
#'   data for each tested parameter. Defaults to `FALSE` to keep fitted objects
#'   compact.
#' @param return_canonical_ordering If `TRUE`, store the canonical row order in
#'   the fitted global summary and store parameter-specific row-order mappings
#'   back to the input data order. When `canonical_ordering = FALSE`, the stored
#'   pre-optimization row order is the identity ordering.
#'
#' @return An object of class `"exactt_control"`.
#'
#' @details
#' `permutation_algorithm` controls how a fully enumerated permutation matrix is
#' generated. All supported algorithms target the same permutations, but they
#' may enumerate them in different row orders. For non-overlapping blocks, when
#' `n_perms` is smaller than the full factorial count, the combination of random
#' seed and `permutation_algorithm` determines the sampled subset.
#'
#' For ordering optimization, serial and parallel GA execution use distinct
#' code paths. Serial runs use GA's ordinary serial path. Explicit
#' `parallel = 1` and multi-worker parallel runs use GA's doRNG-backed parallel
#' path, with GA's seed set for reproducibility within the selected execution
#' mode.
#'
#' A positive `comparison_tolerance` includes near-ties in permutation tails.
#' Write `T0` for the identity statistic, `Tg` for a permuted statistic, and
#' `delta = comparison_tolerance * max(abs(Tg), abs(T0))`. The inclusive tail
#' rules are `Tg >= T0 - delta` for `"greater"`, `Tg <= T0 + delta` for
#' `"less"`, and `abs(Tg) >= abs(T0) - delta` for `"two_sided"`.
#' There is no absolute tolerance floor; when both statistics are zero they
#' tie. For IV, the cutoff applies to the quadratic statistic itself, not its
#' square root. The default cutoff is about `2.22e-14`.
#' It is a practical floating-point decision rule, not a proof of exact
#' arithmetic or a guarantee that a projection or root computation is accurate.
#' The same rule is used to construct the full p-value curve and invert it for
#' confidence sets. Increasing the cutoff can change p-values, endpoints, and
#' confidence-set topology. Singular studentizing denominators remain errors.
#' The beta-dependent studentizing rules report an error if the root solver
#' cannot resolve a crossing.
#' A zero cutoff uses strict comparisons of the computed statistics.
#' Record the cutoff when reporting results and assess sensitivity when
#' conclusions depend on nearly equal statistics.
#'
#' For direct studentized OLS with `denominator = "annihilate_x1"`, both
#' one-sided and two-sided tests compare the statistics at a midpoint between
#' consecutive candidate crossings and evaluate the crossings separately for
#' ties. This applies at zero and positive comparison tolerances. If the
#' endpoints are consecutive double-precision numbers, polynomial signs
#' determine whether the permutation counts inside the interval. Rounded
#' crossings can affect p-values in narrow intervals or at confidence-set
#' endpoints.
#'
#' For eligible unstudentized integer OLS inputs, the package uses a bounded
#' exact integer nuisance projection for inference. This path
#' allows at most 128 observations and nuisance-orbit rank eight, with guarded
#' integer intermediates; it excludes supplied annihilators. Expert action and
#' basis matrices can receive the arithmetic certificate, which does not certify
#' their statistical validity. Ordinary statistic reporting keeps its original
#' scale. With zero cutoff or a cutoff at least `2^-200`, certified affine
#' comparisons retain rounding errors and distinguish a true crossing from its
#' displayed coordinate. A nonrepresentable crossing is displayed at the next
#' lower binary64 number. The curve records its permutation count at that
#' number. Thus confidence bounds approximate real
#' crossings while membership at representable null values follows the exact
#' configured rule. Curve attributes `boundary_rank_counts` and
#' `certified_action_count` identify this path. Inputs outside its arithmetic
#' and resource bounds use the ordinary floating-point calculation.
#'
#' OLS uses direct comparisons. The fit stores
#' numerator and squared-denominator differences in each parameter's
#' `statistic$comparison`, and includes equality in all three permutation
#' tails. Numerator intercept gaps apply the permutation difference to the
#' outcome before taking its inner product with the residualized regressor:
#' `sum(v * (y[p] - y))`. For package-computed residualized weights `v`,
#' the slope gap is `sum((v[p] - v)^2) / 2`, including with supplied indices.
#' In an unstudentized test, supplying `x1_annihilated` selects the defining slope difference
#' `-sum(v * (x[p] - x))`.
#' When the package computes the OLS weights, it compares the numerical QR
#' rank of the nuisance orbit design `GX2` with its rank after appending
#' `X1`. Both use the same tolerance, `max(dim(GX2)) * .Machine$double.eps`.
#' Equal ranks give zero residualized weights. Unstudentized OLS then returns
#' a p-value of 1 for every null and an unbounded confidence set covering the
#' real line. Studentized OLS reports an error because the numerator and
#' its standard error are both zero.
#'
#' With package-computed weights, if adding the outcome to `GX2` leaves its
#' rank unchanged, the observed unstudentized OLS score is zero at the null
#' value zero. With a generated group, every permuted outcome also lies in
#' the nuisance span. The intercepts of all score lines are then zero,
#' giving a p-value of 1 at zero. Their slopes still determine comparisons
#' at other null values. Studentized OLS reports an undefined score at zero.
#'
#' For IV, an excluded instrument in the nuisance span contributes a zero
#' moment to the unstudentized score. If all instruments are in that span,
#' the p-value is 1 at every null. Pivotal IV requires the residualized
#' instrument columns to be linearly independent. A loss of numerical rank
#' makes the instrument covariance singular.
#'
#' For `"annihilate_x1"` and `"keep_x1"`, `statistic$comparison$denominator`
#' stores the constant, linear and quadratic coefficients of the squared
#' denominator, with one column per permutation.
#' With `"keep_x1"`, a package-generated orbit uses inverse-permuted weights
#' and the same fitted residuals for every permutation. With supplied basis
#' indices, the denominator projects the permuted differences instead.
#'
#' For direct studentized pivotal OLS, fit the outcome residuals once using
#' the orbit of the tested regressor and the nuisance regressors. Write
#' `e` for those residuals and `w` for the inverse permutation of `v`.
#' Each variance is `sum((w * e)^2)` and its difference from the identity
#' variance is `sum((w - v) * (w + v) * e^2)`.
#'
#' For unstudentized OLS and all three studentized OLS denominators, the
#' package labels the ordered blocks for both generated non-overlapping
#' permutations and cyclic shifts when it computes the regressor weights.
#' Blocks get the same label if their tested regressor values match exactly
#' at every position. A permutation preserving the labels in every stratum contributes one tie
#' with the identity at every null value where the statistic is defined.
#' Other permutations are compared as usual. If all permutations preserve
#' the labels, both one-sided and two-sided tests give a p-value of 1.
#'
#' Two-sided pivotal OLS also counts a permutation when it reverses the
#' sign of the statistic at every null value. For example, with an intercept
#' in the nuisance design, a swap for which `X1 + X1[p]` is constant reverses
#' the numerator and preserves the pivotal standard error.
#'
#' For unstudentized and pivotal IV, blocks receive the same label when
#' every excluded instrument matches at every corresponding position. Each
#' generated permutation that preserves these labels has the same IV
#' statistic as the identity, even if it changes the tested regressor.
#' For pivotal IV with complete package-generated blocks, the p-value is one
#' at every null if the instruments span all block contrasts and the identity
#' covariance is nonsingular. In one stratum with B blocks and a nuisance
#' intercept, this holds for B-1 block-constant instrument columns that remain
#' independent after nuisance projection. Synchronized strata can share these
#' contrasts when corresponding blocks use the same instrument values.
#' Strata may also have separate contrasts under either coupling. In that case,
#' the columns must be constant within each block, their projected rank must
#' equal the sum of B-1 over strata (using each stratum's block count), and
#' the nuisance design must span the stratum indicators.
#'
#' The nuisance regressors can also force `v` to repeat across the blocks
#' being permuted. For the full symmetric group of B blocks of size m,
#' subtract the first block from each other block of each nuisance model column, excluding
#' the intercept. If the resulting matrix has rank m, the same tie rule
#' applies. In this case the package fits the common residuals using the
#' means at corresponding block positions, weighted by their observation
#' counts. The pivotal fit records
#' `statistic$comparison$diagnostics$block_certificate = TRUE` when either
#' block check establishes that all permutations tie.
#' For other designs the package computes the permutation crossings as usual.
#' Floating-point rounding in that calculation can split a theoretical tie
#' and change a p-value or confidence set.
#'
#' The other direct OLS cases retain their same/opposite and block-contrast
#' checks. Nuisance-adjusted symmetries can certify individual permutations that fix
#' `X1 - z` or `X1 + z` for a nuisance column `z`. These compare the exact stored
#' binary values, including subtraction roundoff. Newly certified permutations
#' are recorded in `statistic$comparison$diagnostics$nuisance_symmetry`.
#' With `comparison_tolerance = 0`, small nonzero differences are not clipped
#' to zero. Studentizing denominators must be positive: the direct
#' implementation reports an error when a denominator is identically zero or
#' has a detected zero at a null value, rather than dropping that permutation.
#' Root tolerances do not define statistic ties; `comparison_tolerance` does.
#' Bounded integer inputs with intercept-only nuisance and no studentization
#' use certified integer contrasts to avoid rounded-centering tie loss.
#' For a bounded subset of integer `keep_x1` inputs, an independent check at
#' null zero rejects proven comparison discrepancies when the cutoff is zero. Agreement at zero does
#' not certify other null values or the whole inverted confidence set.
#' Generic floating-point projections and studentized comparisons are not
#' universally certified; unresolved or undetected near-tie errors remain a
#' numerical limitation of this development implementation.
#'
#' To reproduce a fit with randomized ordering or sampled permutations,
#' reset the random seed and use the same settings. Parameter-parallel
#' sampling is reproducible across worker counts. Serial and parallel runs
#' use distinct random sequences.
#'
#' @examples
#' control <- exactt_control(
#'   n_perms = 100,
#'   denominator = "pivotal",
#'   permutation_algorithm = "auto",
#'   comparison_tolerance = 100 * .Machine$double.eps
#' )
#'
#' @param backend Computational backend: `"auto"` uses measured native hot
#'   paths, `"R"` keeps the reference implementation, and `"Rcpp"` requests
#'   native kernels where supported. Other operations remain in R.
#' @export
exactt_control <- function(
    n_perms = NULL,
    optimization_params = NULL,
    ordering_constant_weight = 0,
    x1_annihilated = NULL,
    denominator = c("pivotal", "annihilate_x1", "keep_x1"),
    denominator_root_tolerance = 1e-8,
    parallel_type = c("auto", "PSOCK", "FORK"),
    permutation_algorithm = c("auto", "RcppAlgos", "heap"),
    permutation_indices = NULL,
    basis_indices = NULL,
    return_permuted_data = FALSE,
    return_canonical_ordering = FALSE,
    return_permutation_matrices = FALSE,
    canonical_ordering = TRUE,
    permutation_method = NULL,
    backend = c("auto", "R", "Rcpp"),
    comparison_tolerance = NULL,
    max_batch_cells = 13107200L
) {
  if (!is.null(permutation_method)) {
    permutation_method <- match.arg(permutation_method, c("auto", "RcppAlgos", "heap"))
    if (!missing(permutation_algorithm) &&
        !identical(match.arg(permutation_algorithm), permutation_method)) {
      .abort("`permutation_method` and `permutation_algorithm` must agree.", call. = FALSE)
    }
    permutation_algorithm <- permutation_method
  }
  inputs <- .validate_exactt_control_inputs(
    n_perms = n_perms,
    denominator = denominator,
    permutation_algorithm = permutation_algorithm,
    parallel_type = parallel_type,
    optimization_params = optimization_params,
    ordering_constant_weight = ordering_constant_weight,
    denominator_root_tolerance = denominator_root_tolerance,
    x1_annihilated = x1_annihilated,
    permutation_indices = permutation_indices,
    basis_indices = basis_indices,
    canonical_ordering = canonical_ordering,
    return_permutation_matrices = return_permutation_matrices,
    return_permuted_data = return_permuted_data,
    return_canonical_ordering = return_canonical_ordering,
    comparison_tolerance = comparison_tolerance,
    max_batch_cells = max_batch_cells,
    backend = backend
  )

  out <- list(
    n_perms = inputs$n_perms,
    denominator = inputs$denominator,
    permutation_algorithm = inputs$permutation_algorithm,
    parallel_type = inputs$parallel_type,
    optimization_params = inputs$optimization_params,
    ordering_constant_weight = inputs$ordering_constant_weight,
    denominator_root_tolerance = inputs$denominator_root_tolerance,
    x1_annihilated = inputs$x1_annihilated,
    permutation_indices = inputs$permutation_indices,
    basis_indices = inputs$basis_indices,
    canonical_ordering = inputs$canonical_ordering,
    return_permutation_matrices = inputs$return_permutation_matrices,
    return_permuted_data = inputs$return_permuted_data,
    return_canonical_ordering = inputs$return_canonical_ordering,
    comparison_tolerance = inputs$comparison_tolerance,
    backend = inputs$backend,
    max_batch_cells = inputs$max_batch_cells
  )

  class(out) <- "exactt_control"
  out
}

# Fill defaults when loading a control object from an earlier package version.
.normalize_exactt_control <- function(control) {
  if (is.null(control$permutation_algorithm) &&
      !is.null(control$permutation_method)) {
    control$permutation_algorithm <- control$permutation_method
  }
  control$comparison_method <- NULL
  defaults <- exactt_control()
  missing_names <- setdiff(names(defaults), names(control))
  control[missing_names] <- defaults[missing_names]
  control$comparison_tolerance <- .resolve_comparison_tolerance(control$comparison_tolerance)
  control
}
