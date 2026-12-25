#' Set advanced options for `exactt()`
#'
#' `exactt_control()` collects advanced options that most users can leave at
#' their defaults. Pass the result to the `control` argument of [exactt()].
#'
#' @param n_perms Number of permutations to use, counting the original order.
#'   If `NULL` (the default), every action in the group is used. If smaller
#'   than the group, [exactt()] uses the original order plus a random sample
#'   of `n_perms - 1` other actions; call [set.seed()] first to make the
#'   results reproducible. Values larger than the group are reduced to the
#'   group size. The test remains exact when permutations are sampled, but
#'   the default conservative test needs at least `1 / alpha` permutations
#'   to reject because its smallest possible p-value is `1 / n_perms`.
#'
#'   With several strata, `n_perms` counts joint actions across all strata.
#'   To set a count for each stratum instead, add an `n_perms` column to
#'   `block_config`; you cannot use both. If you supply
#'   `permutation_indices`, `n_perms` must equal its number of columns.
#' @param optimization_params Optional named list of [GA::ga()] settings for
#'   the row-order search. Used only with `optimization = "advanced"`;
#'   ignored with a warning under `"basic"`, and ignored under `"none"`.
#'   The defaults are `maxiter = 100` and `seed = 31740`. Other [GA::ga()]
#'   arguments, such as `popSize`, `run`, `monitor = TRUE` (print progress)
#'   or `suggestions` (starting orders), are passed through. The package
#'   sets `type`, `fitness`, `lower`, `upper`, and `crossover` itself and
#'   ignores values you give for them, with a warning. `parallel` evaluates
#'   the search in parallel: `FALSE` or `0` (the default) runs serially,
#'   and `TRUE` or a worker count runs in parallel. This is separate from
#'   the `parallel` argument below, which tests coefficients in parallel.
#' @param ordering_constant_weight Weight `w` in `[0, 1]` that the genetic
#'   algorithm's fitness function assigns to the score for positions fixed
#'   by every scored action. In `"basic"` and `"advanced"` modes, the algorithm
#'   maximizes `(1 - w) * average_slope_gap + w * fixed_score`.
#'   The default (`w = 0`) uses only the average gap on moving positions.
#' @param x1_annihilated Optional numeric vector of weights for an
#'   unstudentized OLS test. The weights take the place of the residualized
#'   tested regressor in the statistic's numerator, which lets you run
#'   related tests such as the cyclic permutation test of Lei and Bickel
#'   (2021) with weights built for that test. Supply one weight per
#'   observation, in the row order after canonical ordering; set
#'   `canonical_ordering = FALSE` to supply them in the order of `data`.
#'   Requires `studentize = FALSE` and `optimization = "none"`. Use it with
#'   a single tested coefficient: the same weights are applied to every
#'   coefficient in `parameter`.
#' @param denominator Denominator used in the statistic. One of `"pivotal"`,
#'   `"annihilate_x1"`, or `"keep_x1"`. Tests of endogenous IV coefficients
#'   require `"pivotal"`. Studentized IV fits the outcome residuals once and
#'   permutes them for every covariance estimate, including with a supplied basis.
#' @param denominator_root_tolerance Positive tolerance for floating-point
#'   error when locating zeros of the denominator and computing roots for
#'   the p-value curve. Defaults to `1e-8`.
#' @param parallel_type Kind of cluster [exactt()] creates when `parallel`
#'   is `TRUE` or a number: `"FORK"` (macOS and Linux only; workers share
#'   the session's memory), `"PSOCK"` (any platform; each worker starts a
#'   fresh R session), or `"auto"` (the default: `"FORK"` except on
#'   Windows). Not used when you pass your own cluster.
#' @param permutation_algorithm How the block orderings for
#'   `"non_overlapping"` are listed: `"RcppAlgos"` (requires the RcppAlgos
#'   package), `"heap"` (built in), or `"auto"` (the default: RcppAlgos when
#'   installed, otherwise heap). Both list the same orderings in a different
#'   order, so full-group results are identical, but sampled permutations
#'   (`n_perms`) can differ for the same seed. Set it explicitly if results
#'   must reproduce on machines with and without RcppAlgos. One setting
#'   applies to every stratum.
#' @param permutation_indices,basis_indices Optional integer matrices that
#'   replace the permutations [exactt()] would otherwise build. Most users
#'   should leave both `NULL`. Supply both or neither, and use
#'   `optimization = "none"`. When they are supplied, `n_blocks`,
#'   `block_config`, `permutation_group`, and `stratum_coupling` are ignored,
#'   and every tested coefficient uses the same matrices.
#'
#'   Each column of `permutation_indices` is one permutation used to compute
#'   the p-value. Column `g` permutes a variable `y` as
#'   `y[permutation_indices[, g]]`. Every column must contain each of
#'   `1:nrow(permutation_indices)` exactly once, and the **first column must
#'   be the original order**, `1:nrow(permutation_indices)`. Row numbers refer
#'   to the data after canonical ordering, not to the order of `data`; to
#'   index the rows as supplied, also set `canonical_ordering = FALSE`. If
#'   the matrix has fewer rows than there are observations, the remaining
#'   rows are never permuted.
#'
#'   `basis_indices` has the same format. Its columns are used to remove the
#'   other regressors (the nuisance design \eqn{X_2}{X2}) from the test. The
#'   permuted copies of \eqn{X_2}{X2} under these columns must span the same
#'   space as the copies under *every* permutation in the intended group,
#'   even if `permutation_indices` holds only a sample of that group. If the
#'   matrix holds the full group, passing it as `basis_indices` as well
#'   meets this condition. The package does not check the condition, and a
#'   basis that is too small gives invalid p-values without a warning.
#'
#'   To see the matrices [exactt()] generates, fit with
#'   `return_permutation_matrices = TRUE` and look in
#'   `fit$results[[1]]$diagnostics$permutation_structure`.
#' @param return_permuted_data If `TRUE`, store the row-permuted model-frame
#'   data for each tested parameter. Defaults to `FALSE` to keep fitted objects
#'   compact.
#' @param return_canonical_ordering If `TRUE`, store the canonical row order in
#'   the fitted global summary and store parameter-specific row-order mappings
#'   back to the input data order. When `canonical_ordering = FALSE`, the stored
#'   pre-optimization row order is the identity ordering.
#' @param return_permutation_matrices If `TRUE`, store the generated or supplied
#'   `permutation_indices` and `basis_indices` matrices inside each parameter's
#'   `diagnostics$permutation_structure`. Defaults to `FALSE` to keep fitted
#'   objects compact.
#' @param canonical_ordering If `TRUE` (the default), sort the rows before
#'   building blocks, so the result does not depend on how `data` happens to
#'   be sorted. The sort never uses the outcome. With stratum variables in
#'   `block_config`, rows are sorted by those variables first, then by the
#'   regressor and instrument columns in model-matrix order. Without them,
#'   the columns are ranked by their smallest value, then their
#'   second-smallest, and so on, and rows are sorted by the columns in that
#'   order. Rows tied on every sorting column keep their input order. If
#'   `FALSE`, rows keep their input order until the row-order search; also
#'   set `optimization = "none"` to keep it throughout.
#'   `permutation_indices`, `basis_indices`, and `x1_annihilated` refer to
#'   rows in this sorted order.
#' @param backend Where the heaviest arithmetic runs: `"R"` (plain R),
#'   `"Rcpp"` (compiled C++ where available), or `"auto"` (the default: C++
#'   for problems above a size threshold, R otherwise). The choice affects
#'   speed only; results are the same.
#' @param comparison_tolerance Relative cutoff for treating nearly equal
#'   test statistics as ties. This accounts for small differences caused by
#'   floating-point rounding. Supply a finite numeric scalar in `[0, 1)`.
#'   For the conservative test, `NULL` uses `100 * .Machine$double.eps`
#'   (approximately `2.22e-14`). Set to `0` for strict comparisons of the
#'   computed statistics. The randomized test requires zero and selects it
#'   automatically when this setting is `NULL`.
#' @param max_batch_cells Positive integer limiting the number of
#'   observation-by-permutation cells per batch when computing studentized
#'   OLS variances with `"pivotal"` or `"keep_x1"`. Both R and Rcpp use this
#'   limit, including when `backend = "auto"`. If a single permutation exceeds
#'   the limit, R processes one permutation at a time.
#'   At the default limit of 13,107,200 cells, the product matrices for a
#'   full Rcpp batch use 200 MiB for `"pivotal"` or 500 MiB for `"keep_x1"`.
#'   Permutation indices and other fit allocations use additional memory.
#'   Each parallel worker can allocate its own batch.
#' @param parallel Controls how [exactt()] distributes tests across workers.
#'   Use `FALSE` (the default) or `1L` for sequential execution, `TRUE` for
#'   detected cores, a positive integer for the worker count, or a cluster
#'   from [parallel::makeCluster()]. A single coefficient runs locally.
#'   All settings use the same rule for assigning parameter seeds.
#'   Supplied workers retain their RNG settings and state.
#' @param randomized If `TRUE`, use the randomized test and draw one
#'   uniform number for the fit. When the observed statistic ties the
#'   critical value, use this draw to decide whether to reject with the
#'   probability needed for the nominal significance level. The default
#'   `FALSE` accepts a null when the observed statistic ties the critical value.
#' @param randomization_seed Optional integer seed for the uniform draw when
#'   `randomized = TRUE`. A supplied seed makes the draw reproducible under
#'   the current RNG settings. With `NULL`, the draw comes from the caller's
#'   random stream immediately after the coefficient seeds are assigned.
#'
#' @details
#' Before testing any coefficient, [exactt()] sorts the values in each
#' column of the full regressor matrix, including the intercept and nuisance
#' regressors. It draws one seed per distinct sorted column in lexicographic
#' order. Exactly equal sorted columns share a seed. The outcome and excluded
#' instruments play no role. This rule also applies with
#' `canonical_ordering = FALSE`.
#'
#' These seed draws advance the caller's RNG state even when all permutations
#' are enumerated. Each coefficient then uses its assigned seed, so its
#' random draws do not advance the caller's stream further.
#' Randomized inference uses the same uniform draw for every coefficient,
#' null value and confidence level in the fit. With a supplied
#' `randomization_seed`, generating this draw preserves the caller's stream.
#'
#' With the same initial seed and RNG settings, seed assignments are
#' independent of worker count, scheduling, cluster type, the subset and
#' order of coefficients tested, variable names, formula term order, and
#' observation order. To reproduce sampled permutations, call [set.seed()]
#' with the same seed before each fit and keep permutation settings fixed.
#' Row ordering can still affect the fit.
#'
#' @return An object of class `"exactt_control"`.
#'
#' @seealso [exactt()] and
#'   `vignette("getting-started", package = "exactt")` for worked
#'   examples and a discussion of numerical considerations.
#'
#' @references
#' Lei, L. and Bickel, P. J. (2021). An assumption-free exact test for
#' fixed-design linear models with exchangeable errors. *Biometrika*,
#' 108(2), 397--412. \doi{10.1093/biomet/asaa079}
#'
#' @examples
#' control <- exactt_control(
#'   n_perms = 100,
#'   denominator = "pivotal",
#'   permutation_algorithm = "auto",
#'   comparison_tolerance = 100 * .Machine$double.eps
#' )
#'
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
    backend = c("auto", "R", "Rcpp"),
    comparison_tolerance = NULL,
    max_batch_cells = 13107200L,
    parallel = FALSE,
    randomized = FALSE,
    randomization_seed = NULL
) {
  inputs <- .validate_exactt_control_inputs(
    n_perms = n_perms,
    denominator = denominator,
    permutation_algorithm = permutation_algorithm,
    parallel = parallel,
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
    backend = backend,
    randomized = randomized,
    randomization_seed = randomization_seed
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
    max_batch_cells = inputs$max_batch_cells,
    parallel = inputs$parallel,
    randomized = inputs$randomized,
    randomization_seed = inputs$randomization_seed
  )

  class(out) <- "exactt_control"
  out
}
