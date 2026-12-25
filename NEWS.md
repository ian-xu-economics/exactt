# exactt 0.2.0.9001 (development)

* For small unstudentized OLS problems with bounded integer projection
  weights, the package now retains low-order terms of the outcome products
  when joint integer scaling fails. This can change ranks at closely
  spaced null values. One-sided `annihilate_x1` curves now refine isolated
  crossings using the original signed comparison at positive tolerance.

* `exactt_control(randomized = TRUE)` enables randomized tests and
  confidence sets. Each fit uses one uniform draw across all tested
  coefficients and null values. Set `randomization_seed` to reproduce
  just that draw. Randomized fits use zero comparison tolerance and
  return conditional rejection probability curves. Evaluate them with
  `conditional_rejection_probability()` at any finite null values.
  The default test remains conservative.

* `exactt()` now draws parameter-specific seeds for every fit, including
  the default `parallel = FALSE`. With the same initial RNG state, changing
  workers, the subset or order of coefficients tested, term or row order,
  or variable names leaves seed assignments unchanged. Regressors with
  identical sorted values share a seed. Previously seeded samples can
  change. Seed generation advances the caller's RNG state even when
  `exactt()` enumerates all permutations.

* Ordering optimization now supports precomputed matrices. Supply
  `permutation_indices` and `basis_indices` together in `exactt_control()`.
  Ordering averages over the supplied permutation columns and uses the
  supplied nuisance basis. When both are `NULL`, ordering averages over
  the full generated group regardless of inference sampling.

* In `exactt()`, arguments 7 through 11 are now `block_config`,
  `permutation_group`, `stratum_coupling`, `studentize`, and `optimization`.
  Update positional calls to use this order or pass these arguments by name.
  Named calls and all defaults are unchanged.

* `exactt()` now warns once when an explicit `n_blocks` conflicts with
  the block counts used from `block_config`. The configured counts still apply.

* Seeded ordering searches now restore the RNG state they found on entry,
  keeping their random draws separate from permutation sampling.

* Removed the `permutation_method` alias from `exactt_control()`. Use
  `permutation_algorithm` instead. Arguments from `backend` onward move one
  position earlier.

* `exactt()` no longer fills in missing options in saved controls. Recreate
  controls from earlier development versions with `exactt_control()`.

* `optimization = "basic"` now uses fixed genetic algorithm settings and
  ignores a nonempty `optimization_params` list with one warning per fit.
  Use `optimization = "advanced"` to override the search defaults.
  Set `maxiter = 10` and `monitor = FALSE` in that list to keep the basic
  generation limit and quiet progress display while customizing other settings.

* `ordering_constant_weight` again supports values from zero to one with
  both basic and advanced ordering. The default keeps the full-group gap
  on moving rows. Positive weights add a fixed-position score computed
  after full-sample nuisance adjustment. IV uses its squared norm.
  When all positions move, the weight has no effect.

* Cyclic permutations now support strata defined by `n_observations`.
  The optimizer can move observations across strata while scoring each
  candidate with block rotations within the specified position ranges.

* `parallel` moved from `exactt()` to `exactt_control()`. Update calls such as
  `exactt(..., parallel = 2L)` to `exactt(..., control = exactt_control(parallel = 2L))`.

* Strict unstudentized IV uses the same quadratic root solver as pivotal IV.
  It no longer drops real roots or changes confidence sets solely because
  the comparison coefficients are small after a common rescaling.

* Unstudentized OLS can certify additional integer designs when intermediate
  nuisance projections exceed the original arithmetic bounds. The same check
  applies when a common power of two restores the outcome and tested regressor
  to eligible small integers. This can change a tail count at or beside a
  confidence-curve breakpoint.
* Generated block tests preserve the pivotal variance when the permutation
  fixes the outcome or exactly reflects it about a constant. Opposite
  treatment blocks with one nuisance covariate receive an additional check
  when cancellation makes the sign of the numerator uncertain. When both
  actions have the same positive pivotal denominator, eligible two-block
  comparisons use their exact numerator ranks at the crossing.

# exactt 0.2.0.9000 (development)

* Cyclic block permutations now support continuous tested covariates and
  do not require every stratum to contain all tested covariate values.

* Pivotal IV now returns a p-value of 1 at every null when the excluded
  instruments encode all contrasts among complete package-generated blocks.
  Synchronized strata can share the same block contrasts with a nuisance
  intercept. Both couplings can use separate within-stratum contrasts when
  the nuisance design includes the stratum means. The identity covariance
  must be nonsingular.
  Previously, rounding could break exact ties and exclude zero from the
  confidence set.
* OLS now checks whether the nuisance orbit absorbs the outcome. With a
  generated group and package-computed weights, unstudentized OLS returns
  a p-value of 1 at zero and uses the score slopes at other null values.
  Studentized OLS reports that the statistic is undefined at zero (0/0).
* IV now checks the numerical rank of the excluded instruments after
  nuisance projection. If all instruments are absorbed, unstudentized IV
  returns zero statistics and a p-value of 1 at every null. Pivotal IV
  reports a singular covariance if the projected instruments lose rank.

* Studentized OLS with `denominator = "keep_x1"` now uses inverse-permuted
  weights directly for package-generated orbits. With supplied basis indices,
  it continues to project the permuted differences. If the previous numerical
  commutation check failed, refitting a generated orbit can change its results.

* When adding the tested regressor to the nuisance orbit leaves its numerical
  QR rank unchanged, OLS treats the package-computed weights as zero.
  Unstudentized OLS reports zero statistics and a p-value of 1 at every
  null. Studentized OLS reports that the statistic is undefined (0/0).

* OLS and IV now honor formula offsets in coefficient estimates and
  randomization inference. Fitting `y ~ x + offset(o)` is equivalent to
  fitting `I(y - o) ~ x`. Earlier versions used the unadjusted outcome,
  so refitting a model with an offset can change its estimates, p-values,
  and confidence sets.

* Unstudentized OLS and all three studentized OLS denominators recognize
  ties when a generated block permutation or cyclic shift preserves the
  tested regressor and the package computes the weights. Unstudentized and
  pivotal IV use the same check on all excluded instruments. Each
  label-preserving permutation counts once, including in sampled groups.
  If every permutation preserves the labels, the p-value is 1 wherever
  the statistic is defined.

* Two-sided pivotal OLS also recognizes opposite signs with equal absolute
  statistics. With an intercept, for example, swapping an all-zero treatment
  block with an all-one block reverses the statistic and preserves its
  magnitude. Rounding previously gave a p-value of 1/2 in a two-block
  example where both permutations tie in absolute value.

* Fitted objects store each parameter's permutation settings under
  `diagnostics$permutation_structure` and its degrees of freedom under
  `degrees_freedom`. For studentized OLS with `annihilate_x1` or `keep_x1`,
  the squared-denominator coefficients are in `statistic$comparison$denominator`.
  The fitted `confidence_interval` now has the same two bound columns as
  `confint()`. The p-value curve determines inclusion at a finite bound.

* Studentized pivotal OLS now returns a p-value of 1 at every null value
  when a rank check on the nuisance regressors proves all generated block
  permutations give the same statistic and the common standard error is
  positive and finite. In a continuous four-block example with 24 tied
  statistics, this changes the upper-tail p-value at zero from 1/24 to 1.

* Studentized pivotal IV now fits the outcome residuals once and permutes them
  for every covariance estimate, including with a supplied basis. Previously
  it projected each permuted outcome, which can give different statistics if
  the supplied basis omits part of the orbit. The fit computes covariance and
  quadratic score differences directly. At zero comparison tolerance, a small
  nonzero gap can now affect a p-value or confidence set.

* Unstudentized IV tests now compute the constant, linear, and quadratic
  coefficients of each permutation's difference from the identity directly.
  This can change a p-value or confidence endpoint when separately rounded
  quadratic scores lose the difference between them.

* `confint(fit, level = .90)` now uses the same significance cutoff as
  `exactt(..., alpha = .10)`, including when the fit was made at another
  confidence level. Previously, subtracting the level from one could change
  the confidence set on whole intervals where the p-value equaled the cutoff.

* All OLS fits now use direct comparisons. Remove `comparison_method` from
  calls to `exactt_control()`. The former default legacy implementation and
  the optional exact reference method have been removed. Refitting can change
  p-values and confidence sets for analyses that used either method.
  Instrumental-variables fits use their quadratic statistic.

* `exactt_control(max_batch_cells = 13107200L)` sets the variance batch size
  for direct studentized `pivotal` and `keep_x1` tests. Use `262144L` to
  restore the previous limit.

* Direct studentized OLS with `denominator = "annihilate_x1"` now compares
  statistics at midpoints between consecutive candidate crossings for all
  three alternatives, at zero and positive comparison tolerances. The fit
  checks crossings separately for ties and uses polynomial signs when two
  endpoints are consecutive doubles. This can change p-values near a crossing.

* Model setup checks the column ranks of the regressor matrix `X` and the IV
  cross-product `crossprod(Z, X)` using `max(dim(M)) * .Machine$double.eps` for
  each matrix `M`. Nearly dependent columns can now pass these checks. If
  `ivreg()` drops an OLS column retained by this check, the reported coefficients
  use the same QR of `X`.

* The studentized IV denominator now uses `max(dim(design)) * .Machine$double.eps`
  for the final QR of the combined regressor and nuisance orbit design, including
  the intercept. Retaining a direction that the previous `1e-7` tolerance dropped
  can change the permutation variances, p-values, and confidence sets.

* The IV test now uses the final QR of the nuisance orbit design to residualize
  all excluded instruments, with the same `max(dim(design)) * .Machine$double.eps`
  rank tolerance as the GA. A nearly dependent direction retained by this QR
  can change the residualized instruments, p-values, and confidence sets.

* For direct studentized pivotal OLS, one-sided tests now compute only the
  intercept and slope differences for each permutation. Two-sided tests also
  compute the intercept and slope sums. This applies to both R and C++.

* Reported OLS and two-stage least squares estimates now reuse the fit from
  model setup across all tested parameters. Row reordering can cause small
  rounding differences from the previous refit.

* Direct unstudentized OLS now uses the final QR of the nuisance orbit design
  to calculate the numerator weights, with the same dimension-based rank
  tolerance as direct studentized OLS. Retaining a nearly dependent nuisance
  direction can change p-values and confidence bounds.

* Direct studentized OLS with `annihilate_x1` or `keep_x1` now uses the
  final design QR and its dimension-based rank tolerance for both the numerator
  and denominator. With an intercept, `keep_x1` uses one QR for both.
  Retaining a nearly dependent nuisance direction can change the test results.

* Direct studentized pivotal OLS now reuses the final QR of each orbit design
  to compute the tested-regressor and outcome residuals. As in ordering, the
  rank tolerance is `max(dim(design)) * .Machine$double.eps`. With nearly
  dependent columns this can change the weights, standard errors, p-values,
  and confidence sets.

* Basic and advanced ordering now reuse the final QR of the nuisance design
  to residualize the tested regressor or instruments. Its rank tolerance is
  `max(dim(design)) * .Machine$double.eps`. This avoids a second regression
  and can change the selected ordering when nuisance columns are nearly
  dependent.

* `exactt()` now rejects `studentize = TRUE` with user-supplied
  `x1_annihilated`. These weights may come from another unstudentized
  test. Use `studentize = FALSE` and `optimization = "none"` to supply them.

* Direct studentized pivotal OLS uses the defining formulas for slope,
  intercept and variance differences when it computes permutation crossings.
  The comparison tolerance defines the permutation tail. Roundoff can split
  a theoretical tie and change a p-value or confidence set.

* Direct OLS uses the half squared norm for slope differences whenever the
  package computes the residualized regressor, including with supplied
  permutation indices. A supplied basis must span the full nuisance orbit.
  Supplying weights for an unstudentized test selects the defining slope
  difference. The formulas can give different results for nearly dependent
  nuisance designs.

* Direct pivotal OLS now fits the outcome residuals once and permutes them
  for every action, including with user-supplied indices and bases. The
  previous fallback projected each permuted outcome. With a basis that
  omits part of the orbit, those operations can give different variances,
  p-values, and confidence sets.

* Direct pivotal OLS now takes the square root of the stored squared
  denominator to studentize the observed and permuted scores. This saves a
  second norm calculation. The two formulas can round differently, shifting
  a p-value crossing or a confidence bound. In the seven timed datasets,
  all eight fixed-null p-values agreed and three 95% bounds moved by at
  most `2.78e-17` at the default comparison tolerance.

* Direct OLS fits batch pivotal denominators in both R and C++.
  The batch size is controlled by `max_batch_cells`.

* OLS now batches the construction of one-sided affine
  p-value curves at positive comparison tolerances. Both tails count
  inclusive ties at crossings, including where the identity score changes
  sign. This applies to unstudentized scores and studentizing denominators
  that are constant in the tested parameter.

* With `backend = "Rcpp"`, the OLS
  numerator now forms observation contrasts and computes the invariant
  slopes in C++. It uses the same cross-products, symmetry certificates,
  and cancellation recovery as the R backend. The new kernel is opt-in.

* For more than 64 observations, direct symmetry checks now inspect eight
  rows before copying selected permutation columns. Candidates that pass
  this screen are checked on every row.

* The direct OLS engine now builds numerator differences and sums in bounded
  batches for all three alternatives. It reuses certified integer weights
  when available and fills unstudentized denominators in one operation.
  Compensated dot products recover cancellation-prone coefficients, including
  some exact ties previously lost to rounding, and finite weighted contrasts
  whose observation sums overflow. The configured comparison tolerance still
  governs inference.

* Removed `cyclic_shift_size`. Each cyclic action rotates by a whole number
  of blocks, so `n_blocks = K` gives K rotations per stratum, including the
  identity. Calls that used the default retain the same permutations.

* The direct method now computes numerator intercept differences as
  `sum(v * (y[p] - y))`, applying the permutation difference to the outcome
  before the dot product. Generic slope differences use the corresponding
  regressor difference; invariant squared-norm slopes and exact symmetry and
  integer certificates are retained. The generic calculation preserves zero
  intercept gaps when a permutation leaves the outcome unchanged. Rounding and boundary decisions
  can change for other inputs; the statistical rule and default tolerance are
  unchanged.

* Simplified `confint()` and `summary(fit)$confidence_intervals` to report
  only `lower_bound` and `upper_bound`. Separate components are preserved.
  Endpoint inclusion metadata remains in the parameter results for internal
  inference; p-values, confidence bounds, and test decisions are unchanged.

* When `stratum_coupling` is omitted, `exactt()` now selects the coupling
  for each tested parameter using its block counts. Equal counts give a
  shared block permutation or cyclic shift. Unequal counts give independent
  stratum actions. To use independent actions with equal block counts,
  specify `stratum_coupling = "unsynchronized"`.

* Fixed demonstrated boundary p-values and confidence membership for bounded
  unstudentized integer OLS models, including nuisance adjustment. Eligible fits
  use guarded exact integer projection and compensated
  affine comparisons without increasing the configured tie tolerance.
  Rounded crossings retain their own point ranks; confidence inversion no
  longer treats every displayed coordinate as an exact tie. This intentionally
  corrects previously wrong boundary ranks and inclusion flags. Noninteger,
  studentized, and out-of-bounds calculations retain their numerical paths.

* Added a bounded, certified row-class nuisance residualizer for eligible
  automatically generated OLS designs. Exact stored row signatures and modular
  full rank prove the class-constant nuisance span; compensated deterministic
  class centering repairs demonstrated translated/reordered whole-line ties.
* GA fitness now uses the identity-inclusive full-group average, independent of
  inference sampling: raw numerator-line slope gaps for scalar OLS, and the
  identity squared instrument-score norm minus its full-group mean for scalar
  IV, including one-instrument IV. No candidate normalization is used.
* All positions fixed by the full group are excluded from both candidate nuisance
  projection and fitness, not from inference. Nonzero ordering_constant_weight
  and unknown precomputed groups are rejected with GA; expert matrix reuse
  remains available with optimization="none".
* Full-group objectives use row orbits, symmetric-assignment moments and local
  cyclic moments rather than full Cartesian enumeration per GA candidate.
  Historical basis-average helpers are explicitly isolated as legacy references.


* Added `comparison_tolerance`, defaulting to `100 * .Machine$double.eps`
  (about `2.22e-14`) for OLS and IV. This intentionally changes
  near-tie comparisons; zero retains strict comparisons. The same relative cutoff is used for
  p-value curves and confidence-set inversion, including the IV quadratic
  statistic itself. This practical rule does not certify general floating-point
  or studentized inversion; unresolved roots still fail explicitly.
* Added a bounded fast path for eligible two-sided affine cutoff comparisons,
  preserving the general reference fallback for other or unsafe batches.
  This optimization does not define a different statistical rule.

* Consolidated the newer modular exactt with the local rexactt strata, cyclic,
  interaction-expansion, and corrected one-sided-tail implementations.
* Added per-stratum permutation counts, including identity. Unsynchronized
  counts form the complete Cartesian grid; synchronized counts must agree.
* Canonical row ordering now uses design/instrument columns only, not outcomes.
* Added confint.exactt(), reporting the bounds of every component of potentially
  disconnected confidence sets.
* Preserved existing exactt positional arguments and permutation_method alias.
* Fixed missed nonzero quadratic tangencies in direct comparisons and added
  explicit failure checks for unrepresentable roots and interval interiors.
* This is a development candidate, not a completed CRAN submission.

* Direct comparisons now also certify individual permutations that preserve
  `X1 - z` or `X1 + z` for a nuisance column `z`. Exact subtraction signatures
  establish nuisance-span membership without a numerical tie tolerance, even
  when block contrasts are not saturated. Certificates are cached per parameter
  and reported in `statistic$comparison$diagnostics$nuisance_symmetry`.
* Fixed reversed one-sided tails for affine and beta-dependent statistics:
  `"greater"` counts randomized statistics at least as large as the observed
  statistic, and `"less"` counts those at most as large. Exact ties in
  beta-dependent statistics are included in both one-sided tails.
* Parameter selection now follows R's formula expansion: `"a*b"` selects
  both main effects and their interaction, while `"a:b"` selects only the
  interaction. Higher-order expressions expand likewise, with separate
  inference for each selected coefficient and duplicate selections removed.
  All expanded terms must be present in the model. Reversed interaction order
  and interactions generating multiple factor-contrast columns are supported.
* Synchronized non-overlapping block designs now treat strata smaller than the
  common `n_blocks` as fixed remainder-only strata. Eligible strata continue to
  share the synchronized block-label action.
* Canonical row ordering is now applied to every fit, including
  `optimization = "none"`. Added abstract positional strata through
  `block_config` data frames containing `n_observations` and `n_blocks`.
  Substantive strata condition canonical ordering and constrain later ordering;
  abstract strata partition canonical positions without constraining later
  optimization. Set `exactt_control(canonical_ordering = FALSE)` to retain the
  input row order while still allowing `"basic"` or `"advanced"` ordering
  optimization.
* Precomputed permutation and basis matrices now take precedence over
  group-construction arguments. Warm starts may retain their original
  `n_blocks`, `permutation_group`, and
  `stratum_coupling` settings without regenerating or conflicting with the
  supplied matrices.
* Added `exactt_control(return_permutation_matrices = TRUE)` to retain each
  parameter's `permutation_indices` and `basis_indices` under
  `diagnostics$permutation_structure`, allowing the paired matrices to be
  supplied to a later call as a warm start.
* Restored `"cyclic"` as the whole-block cyclic rotation. It shifts the entire
  sequence of `n_blocks` ordered blocks; synchronized strata share a shift and
  unsynchronized strata combine shifts freely. Removed the separate
  within-matched-block cyclic family and the `"global_cyclic"` public name.
* Split permutation selection into `permutation_group` and
  `stratum_coupling`.
* Added synchronized block permutations within strata, including the
  proof-based synchronized basis and fixed identity action on remainder
  observations.
* Renamed `permutation_method` to `permutation_algorithm`.

* Added bounded exact-integer contrasts for generated intercept-only,
  unstudentized direct comparisons. This prevents demonstrated tie loss from
  non-dyadic centering while retaining the original reporting scale.
* Added a narrow exact-integer `keep_x1` check at null zero that fails explicitly
  on proven strict comparison disagreement when the cutoff is zero. With a
  positive cutoff it checks preservation of exact strict inclusions, not exact
  agreement for relaxed tails. This is not a certificate for other null values,
  general floating inputs, or the entire studentized inversion.
* Confirmed outcome-based tie sorting can invalidate restricted-group inference
  under iid errors; canonical ordering remains outcome-independent. Stable-ID
  tie-breaking is currently a design proposal, not an implemented option.

* Coefficient estimation now uses QR fits, including the ivreg-style two-stage
  projection for IV, instead of forming normal equations. The existing IV
  identification gate is retained; its separate scale/rank limitations are
  not claimed to be resolved by the coefficient solver change.
