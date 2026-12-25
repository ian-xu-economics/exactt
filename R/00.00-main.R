#' Exact randomization-based inference via fast test inversion
#'
#' `exactt()` runs an exact randomization test for each selected coefficient
#' in a linear or instrumental-variable regression. For a coefficient
#' \eqn{\beta}{beta}, the default test reports the p-value for
#' \eqn{H_0: \beta = 0}{H0: beta = 0}. The randomized test reports the
#' conditional probability of rejection and the decision for this null.
#' Each confidence set contains every null value that its test accepts.
#'
#' @param formula A model formula. Linear formulas use ordinary R syntax, such
#' as `y ~ d + x`. Instrumental variable formulas use [ivreg::ivreg()] syntax,
#' such as `y ~ d + x | z + x`.
#' @param data Optional data frame containing the variables referenced in
#'   `formula`. If omitted, variables may be referenced directly by their
#'   object names in the formula environment.
#' @param parameter `NULL` or a character vector specifying the coefficients or
#'   formula terms to test. An individual coefficient name selects only that
#'   coefficient, whereas a formula term selects all coefficients associated
#'   with that term. For example, if a categorical variable `group` generates
#'   coefficients `groupB` and `groupC`, specifying `"group"` tests both
#'   coefficients, while specifying `"groupB"` tests only that coefficient.
#'
#'   Formula expressions follow R's usual expansion rules: `"a*b"` selects
#'   the main effects of `a` and `b` and their interaction `a:b`, whereas
#'   `"a:b"` selects only their interaction. Similarly, `"a*b*c"` selects
#'   all three main effects, all three two-way interactions, and the
#'   three-way interaction. All expanded terms must be present in the
#'   fitted model.
#'
#'   Each selected coefficient is tested separately (not jointly).
#'   Duplicate selections are removed, and results are labeled by
#'   coefficient name. If `NULL`, all coefficients except the intercept
#'   are tested.
#' @param alpha Significance level of each test. Confidence sets have
#'   confidence level `1 - alpha`. Must be a single number strictly between
#'   0 and 1. To report a different level later without refitting, use
#'   `summary(fit, alpha = )` or `confint(fit, level = )`.
#' @param alternative Alternative hypothesis for each test of
#'   \eqn{H_0: \beta = \beta_0}{H0: beta = beta0}. One of `"two_sided"`
#'   (the default; \eqn{\beta \neq \beta_0}{beta != beta0}), `"greater"`
#'   (\eqn{\beta > \beta_0}{beta > beta0}), or `"less"`
#'   (\eqn{\beta < \beta_0}{beta < beta0}). A one-sided alternative also
#'   gives a one-sided confidence set: with `"greater"` it is typically
#'   unbounded above, and with `"less"` unbounded below. Instrumental variable
#'   fits currently support only `"two_sided"`.
#' @param n_blocks Number of blocks when the whole sample is one stratum.
#'   Rows are split, in their final order, into `n_blocks` consecutive
#'   blocks of `floor(n / n_blocks)` rows. If `n` is not a multiple of
#'   `n_blocks`, the last rows are never permuted; the same holds within
#'   each stratum of `block_config`. By default every action in the group
#'   is used: `factorial(n_blocks)` for `"non_overlapping"` and `n_blocks`
#'   for `"cyclic"`. Set `exactt_control(n_perms = )` to sample instead. If
#'   both `n_blocks` and `block_config` are `NULL`, a value between 5 and 11
#'   is chosen from the sample size and the number of coefficients; see
#'   Details. When `block_config` is supplied, its counts are used, with a
#'   warning if they differ from `n_blocks`.
#' @param block_config How to divide observations into blocks. Leave this
#'   `NULL` to treat the whole sample as one stratum and use the `n_blocks`
#'   argument (or let `exactt()` choose the count).
#'
#'   To use the same configuration for every tested coefficient, supply one data
#'   frame. Each row describes one stratum, and `n_blocks` gives its block count
#'   as a positive integer. Choose the form that matches your design.
#'
#'   * **Whole sample.** `data.frame(n_blocks = 4)` divides the sample into
#'     four blocks. Use exactly one row.
#'   * **Strata defined by variables.**
#'     `data.frame(site = c("A", "B"), n_blocks = c(3, 4))` assigns three
#'     blocks to site A and four to site B. Every column other than
#'     `n_blocks` and `n_perms` names a stratum variable. Each stratum
#'     variable must appear in `formula`: for example, write
#'     `y ~ d + x + site`, not `y ~ d + x`. Include one row for each
#'     combination of values that occurs in the data. Rows stay in their own
#'     stratum during optimization.
#'   * **Strata defined by size.**
#'     `data.frame(n_observations = c(12, 20), n_blocks = c(3, 4))` divides
#'     the first 12 observations in each candidate ordering into three blocks
#'     and the next 20 into four. The optimizer can move observations across
#'     the stratum boundary. Both `"non_overlapping"` and `"cyclic"` use
#'     those fixed position ranges to score each ordering and to construct
#'     the test permutations.
#'     Sizes must be positive integers that sum to the fitted sample size.
#'     Each stratum needs at least as many observations as blocks.
#'
#'   To use different configurations for different coefficients, supply a
#'   named list of data frames in any of these forms. For example,
#'   `list(d = data.frame(n_blocks = 3), x = data.frame(n_blocks = 4))`
#'   uses three blocks when testing `d` and four when testing `x`. Include
#'   one entry for each tested coefficient, using its model-matrix column name.
#'
#'   Any of these data frames can include an `n_perms` column giving the
#'   number of permutations to sample in each stratum, counting the original
#'   order. Unsynchronized strata then use every combination of the
#'   per-stratum samples, so counts of 3 and 4 give 12 joint permutations.
#'   Synchronized strata need equal counts. Do not combine this column with
#'   `exactt_control(n_perms = )`, which samples joint permutations instead.
#' @param permutation_group Group of permutations applied to the tested
#'   regressor. Both options split each stratum into `n_blocks` consecutive
#'   blocks of equal size.
#'   \describe{
#'     \item{`"non_overlapping"` (default)}{Reorders whole blocks while
#'       keeping the order of rows within each block. The full group
#'       contains all `factorial(n_blocks)` orderings of the blocks.}
#'     \item{`"cyclic"`}{Shifts the whole sequence of blocks one position to
#'       the right per action. The full group contains only `n_blocks`
#'       shifts, including the unshifted order, so it is much smaller.}
#'   }
#'   See `stratum_coupling` for how actions combine across strata.
#' @param stratum_coupling Whether strata are permuted together or
#'   independently. Only matters when `block_config` defines more than one
#'   stratum.
#'   \describe{
#'     \item{`"synchronized"`}{Applies the same block permutation or cyclic
#'       shift in every stratum. Requires every stratum to have the same
#'       number of blocks. With 3 blocks per stratum and `"non_overlapping"`,
#'       there are 3! = 6 actions in total. A stratum with fewer
#'       observations than its number of blocks keeps its rows fixed.}
#'     \item{`"unsynchronized"`}{Permutes each stratum independently, so the
#'       number of actions is the product across strata: with two strata of
#'       3 blocks each, 6 x 6 = 36.}
#'     \item{`NULL` (default)}{Uses `"synchronized"` when every stratum has
#'       the same number of blocks and `"unsynchronized"` otherwise. This is
#'       decided separately for each tested coefficient.}
#'   }
#' @param studentize If `TRUE`, use a studentized statistic. The variance
#'  estimate follows `exactt_control(denominator = )`. The default, `"pivotal"`,
#'   is the only option for IV fits that test an endogenous coefficient. If
#'   `FALSE`, the statistic is not scaled. Must be `FALSE` when you supply
#'   custom weights through `exactt_control(x1_annihilated = )`.
#' @param optimization How to choose the row order of the data before testing.
#'   The order of the data affects the power of the test. The search scores
#'   candidate orders using only the regressors and instruments, never the
#'   outcome. It runs separately for each tested coefficient, after canonical
#'   ordering (see `exactt_control(canonical_ordering = )`).
#'   \describe{
#'     \item{`"basic"` (default)}{Runs a short genetic-algorithm search with
#'       [GA::ga()] using fixed settings: at most 10 generations, seed
#'       31740, no progress output, and serial evaluation. Any
#'       `control$optimization_params` are ignored with a warning.}
#'     \item{`"advanced"`}{Runs the same search with `maxiter = 100` and
#'       `seed = 31740` by default. Change these or any other [GA::ga()]
#'       setting through `exactt_control(optimization_params = )`.}
#'     \item{`"none"`}{Skips the search and uses the order produced by
#'       canonical ordering. To keep the rows exactly as supplied, also set
#'       `exactt_control(canonical_ordering = FALSE)`.}
#'   }
#' @param control An object returned by [exactt_control()]. Use
#'   `control = exactt_control(parallel = 2L)` for up to two workers.
#'   Every fit draws parameter-specific seeds, even with sequential execution
#'   or full enumeration. To reproduce sampled permutations, call [set.seed()]
#'   with the same seed before each fit and keep permutation settings fixed.
#'   Set `randomized = TRUE` in [exactt_control()] to use the randomized
#'   test. Its `randomization_seed` option reproduces the auxiliary uniform
#'   draw independently of the seed used for permutations.
#'
#' @return
#' An object of class `"exactt"`. Most users only need the methods:
#' [`summary(fit)`][summary.exactt] for estimates, test results, and confidence
#' bounds; [`confint(fit)`][confint.exactt] for confidence sets;
#' [`plot(fit)`][plot.exactt] for p-value curves; and
#' [randomization_distribution()] for the permuted statistics at chosen
#' null values.
#'
#' The object is a list. Its main components are:
#' \describe{
#'   \item{`results`}{A named list with one element per tested coefficient,
#'     named by model-matrix column (see below).}
#'   \item{`global`}{Settings and sample sizes shared by all tested
#'     coefficients, such as the number of observations and how many rows
#'     were permuted.}
#'   \item{`randomization_draw`}{For a randomized fit, the single uniform
#'     draw shared by all coefficients and null values.}
#'   \item{`conditional_rejection_probability_curves`}{For a randomized fit,
#'     a named list of the coefficient-specific rejection probability curves
#'     at the fitted significance level. Use [conditional_rejection_probability()]
#'     to evaluate them at selected null values or another significance level.}
#'   \item{`call`, `formula`, `parameter`, `alpha`, `alternative`,
#'     `studentize`, `optimization`, `permutation_group`,
#'     `stratum_coupling`}{The settings used for the fit, after defaults
#'     were resolved.}
#' }
#'
#' Each element of `results` contains:
#' \describe{
#'   \item{`estimate`}{The point estimate: OLS, or two-stage least squares
#'     for IV formulas.}
#'   \item{`p_value`}{The conservative p-value for \eqn{H_0: \beta = 0}{H0: beta = 0}.}
#'   \item{`confidence_interval`}{A data frame with columns `lower_bound`
#'     and `upper_bound` and one row per connected piece of the confidence
#'     set. The set can have several pieces, and it can be empty (zero
#'     rows). Randomized confidence sets also give `lower_closed` and
#'     `upper_closed` to record membership at each finite endpoint.}
#'   \item{`confidence_hull`}{The smallest interval containing the
#'     confidence set, as a one-row data frame. Both bounds are `NA` if the
#'     set is empty.}
#'   \item{`pvalue_curve`}{A data frame with columns `beta0.start`,
#'     `beta0.end`, and `pvals`, giving the conservative p-value on each interval of
#'     null values.}
#'   \item{`conditional_rejection_probability_curve`}{For randomized fits,
#'     a data frame indexed by `beta0.start` and `beta0.end`. Open intervals
#'     alternate with finite crossing points, whose two bounds are equal.
#'     The columns `n_greater`, `n_equal`, and
#'     `conditional_rejection_probability` record the counts of more extreme
#'     and tied actions and the probability of rejection over the uniform
#'     draw at the fitted significance level.}
#'   \item{`conditional_rejection_probability`, `reject`, `randomization_draw`}{
#'     For randomized fits, the rejection probability at null zero, the
#'     realized decision there, and the uniform draw used for that decision.}
#'   \item{`diagnostics`}{Details of the row ordering and permutation
#'     structure used for this coefficient.}
#' }
#' Other components are used internally and may change between versions.
#'
#' @details
#' ## How the test works
#'
#' For each tested coefficient \eqn{\beta}{beta}, `exactt()`:
#'
#' 1. Puts the rows in order using only the regressors and instruments,
#'    never the outcome. It first applies canonical ordering, then the
#'    search chosen by `optimization`.
#' 2. Splits the ordered rows into blocks (see `n_blocks` and
#'    `block_config`) and forms a group of permutations that reorder or
#'    shift those blocks (see `permutation_group`).
#' 3. For a null value \eqn{\beta_0}{beta0}, computes the test statistic on
#'    the observed data and again after each permutation. The default p-value
#'    \eqn{p(\beta_0)}{p(beta0)} is the share of permutations, including the
#'    original order, whose statistic is at least as extreme as the observed
#'    one. With `randomized = TRUE`, write `G` for the number of strictly
#'    more extreme statistics, `E` for the number tied with the observed
#'    statistic (including the identity), and `M` for the total number
#'    of permutations. The probability of rejection conditional on the
#'    data and permutations is `(M * alpha - G) / E`, bounded to `[0, 1]`.
#'    The test rejects when the uniform draw for the fit is at most this probability.
#' 4. Finds where the comparisons change across all null values. It
#'    constructs the confidence set from the accepted intervals and points.
#'
#' For the default conservative test, the smallest possible p-value is 1
#' divided by the number of permutations. A fit with fewer than `1 / alpha`
#' permutations therefore cannot reject, and its confidence set is the whole real line. For
#' example, `"cyclic"` with 10 blocks has 10 shifts, so every p-value is at
#' least 0.1. With `n_blocks = 1`, the only permutation is the original
#' order and every conservative p-value is 1. In the randomized test,
#' a null value at which all actions tie has conditional rejection
#' probability `alpha`. Under the randomization assumptions, exact coverage of the
#' randomized set is marginal for each coefficient and averages over this draw.
#'
#' ## Example
#'
#' `exactt(len ~ dose + supp, data = datasets::ToothGrowth, parameter = "dose")`
#' tests whether the coefficient on `dose` is zero after adjusting for
#' supplement type. By default, the test is two-sided and reports a 95%
#' confidence set.
#'
#' ## Strata and row order
#'
#' To permute observations only within groups, specify the groups in
#' `block_config`.
#'
#' Canonical ordering makes the result largely independent of how the input
#' rows happen to be sorted. Rows that tie on every regressor and instrument
#' keep their input order. To keep the input order exactly, set both
#' `optimization = "none"` and
#' `control = exactt_control(canonical_ordering = FALSE)`. Because blocks are
#' formed from consecutive rows, the order affects the power of the test.
#'
#' For worked examples of block designs and permutation sampling, see
#' `vignette("getting-started", package = "exactt")`.
#' @examples
#' # Test the coefficient on dose, adjusting for supplement type. This uses
#' # the defaults: 5 blocks (120 permutations) and a short search for a
#' # good row order.
#' fit <- exactt(len ~ dose + supp, data = ToothGrowth, parameter = "dose")
#' summary(fit)
#' confint(fit)
#' plot(fit)
#'
#' # Test every non-intercept coefficient and skip the row-order search.
#' # Without the search, the confidence sets here are much wider.
#' fit_all <- exactt(len ~ dose + supp, data = ToothGrowth,
#'                   optimization = "none")
#' summary(fit_all)
#'
#' # One-sided test: the alternative is that the coefficient on dose is
#' # positive. The confidence set is unbounded above.
#' fit_greater <- exactt(len ~ dose + supp, data = ToothGrowth,
#'                       parameter = "dose", alternative = "greater")
#' confint(fit_greater)
#'
#' # Permute only within each supplement type, with 4 blocks per type.
#' # The stratum variable `supp` must appear in the formula.
#' fit_strata <- exactt(
#'   len ~ dose + supp,
#'   data = ToothGrowth,
#'   parameter = "dose",
#'   block_config = data.frame(supp = c("OJ", "VC"), n_blocks = c(4, 4))
#' )
#' summary(fit_strata)
#'
#' # Use 8 blocks, but sample 500 of the 8! = 40,320 permutations.
#' # Sampling is random, so set a seed for reproducible results.
#' set.seed(1)
#' fit_sampled <- exactt(len ~ dose + supp, data = ToothGrowth,
#'                       parameter = "dose", n_blocks = 8,
#'                       control = exactt_control(n_perms = 500))
#' summary(fit_sampled)
#'
#' @export
exactt <- function(
    formula,
    data = NULL,
    parameter = NULL,
    alpha = 0.05,
    alternative = c("two_sided", "less", "greater"),
    n_blocks = NULL,
    block_config = NULL,
    permutation_group = c("non_overlapping", "cyclic"),
    stratum_coupling = NULL,
    studentize = TRUE,
    optimization = c("basic", "none", "advanced"),
    control = exactt_control()
) {
  # ---------------------------------------------------------------------------
  # Global: Validate inputs
  # ---------------------------------------------------------------------------
  formula_missing <- missing(formula)

  inputs <- .validate_exactt_inputs(
    formula = if (formula_missing) NULL else formula,
    data = data,
    parameter = parameter,
    alpha = alpha,
    alternative = alternative,
    n_blocks = n_blocks,
    block_config = block_config,
    permutation_group = permutation_group,
    stratum_coupling = stratum_coupling,
    studentize = studentize,
    optimization = optimization,
    control = control,
    formula_missing = formula_missing
  )

  formula <- inputs$formula
  data <- inputs$data
  parameter <- inputs$parameter
  alpha <- inputs$alpha
  alternative <- inputs$alternative
  n_blocks <- inputs$n_blocks
  block_config <- inputs$block_config
  permutation_group <- inputs$permutation_group
  stratum_coupling <- inputs$stratum_coupling
  n_perms <- inputs$n_perms
  studentize <- inputs$studentize
  optimization <- inputs$optimization
  control <- inputs$control

  # ---------------------------------------------------------------------------
  # Global: Setup
  # ---------------------------------------------------------------------------
  global <- .global_setup(
    formula = formula,
    data = data,
    parameter = parameter,
    n_blocks = n_blocks,
    block_config = block_config,
    permutation_group = permutation_group,
    stratum_coupling = stratum_coupling,
    n_perms = n_perms,
    optimization = optimization,
    control = control
  )

  # Check only the resolved coefficients, once before dispatch to workers.
  if (!is.null(n_blocks) && !is.null(block_config) &&
      is.null(control$permutation_indices)) {
    configs <- if (is.data.frame(block_config)) {
      list(block_config)
    } else {
      block_config[global$parameter]
    }
    counts <- unique(unlist(lapply(configs, `[[`, "n_blocks"), use.names = FALSE))
    if (any(counts != n_blocks)) {
      .warn(paste0(
        "`n_blocks = ", n_blocks, "` is ignored. Using the ",
        if (length(counts) == 1L) "count" else "counts",
        " from `block_config` (", paste(counts, collapse = ", "), "). ",
        "Omit `n_blocks` to avoid this warning."
      ))
    }
  }

  # ---------------------------------------------------------------------------
  # Parameter-specific: Computation
  # ---------------------------------------------------------------------------
  results <- .compute_parameter_results(
    global = global,
    alpha = alpha,
    alternative = alternative,
    studentize = studentize,
    optimization = optimization,
    control = control
  )
  parameter_parallel <- attr(results, "parameter_parallel")
  attr(results, "parameter_parallel") <- NULL
  randomization_draw <- attr(results, "randomization_draw", exact = TRUE)
  attr(results, "randomization_draw") <- NULL

  # ---------------------------------------------------------------------------
  # Global: Return object
  # ---------------------------------------------------------------------------
  out <- list(
    call = match.call(),
    formula = formula,
    parameter = global$parameter,
    alpha = alpha,
    alternative = alternative,
    studentize = studentize,
    optimization = optimization,
    backend = control$backend,
    permutation_group = permutation_group,
    stratum_coupling = global$stratum_coupling,
    parallel = parameter_parallel,
    global = global$global_summary,
    results = results
  )
  if (!is.null(randomization_draw)) {
    out$randomization_draw <- randomization_draw
    out$conditional_rejection_probability_curves <- lapply(
      results, `[[`, "conditional_rejection_probability_curve"
    )
  }

  class(out) <- "exactt"
  out
}
