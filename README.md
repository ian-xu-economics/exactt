
<!-- README.md is generated from README.Rmd. Please edit README.Rmd. -->

# exactt: Randomization-Based Inference for Linear Regression

<img src="man/figures/package-sticker.png" align="right" height="200" alt="exactt package sticker" />

<!-- badges: start -->

[![Package status:
development](https://img.shields.io/badge/package_status-development-blue)](NEWS.md)
[![R-CMD-check](https://github.com/ian-xu-economics/exactt/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/ian-xu-economics/exactt/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

The `exactt` package uses randomization to test hypotheses and construct
confidence sets for coefficients in linear and instrumental-variables
regressions. The test is developed in Guillaume Pouliot’s [An Exact
t-Test](https://www.econometricsociety.org/publications/econometrica/2026/11/01/An-Exact-t-Test).
The fast confidence-set calculations used in this package follow Ian
Xu’s [Fast Test Inversion for Resampling
Methods](https://arxiv.org/abs/2512.14024).

**Status:** Development version. The interface may change.

## Authors and citation

- Ian Xu (<ianxu.econ@gmail.com>), author and maintainer
- Guillaume Pouliot (<guillaume.pouliot@gmail.com>), author

To cite the package, run:

``` r
citation("exactt")
```

## Installation

Install the package from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("ian-xu-economics/exactt")
```

Then load it into your R session:

``` r
library(exactt)
#>                                                ░██       ░██
#>                                                ░██       ░██
#>  ░███████  ░██    ░██  ░██████    ░███████  ░████████ ░████████
#> ░██    ░██  ░██  ░██        ░██  ░██    ░██    ░██       ░██
#> ░█████████   ░█████    ░███████  ░██           ░██       ░██
#> ░██         ░██  ░██  ░██   ░██  ░██    ░██    ░██       ░██
#>  ░███████  ░██    ░██  ░█████░██  ░███████      ░████     ░████
#> —————————————It's exact. ——————————————————— Version 0.2.0.9001
#> 
#> Type citation("exactt") for details on citing this R package.
```

R 4.2.0 or later is required. Installation from source also requires the
usual R build tools: Rtools on Windows or Xcode Command Line Tools on
macOS.

## A first example

In ordinary linear regression, the exact t-test is valid in small
samples under weaker distributional assumptions than the classical
t-test—the regression errors can be non-normal. Under regularity
conditions comparable to those for the usual heteroskedasticity-robust
t-test, the studentized exact t-test is also asymptotically valid under
heteroskedasticity.

If you are familiar with `lm()`, the basic workflow will look familiar:
write a model formula, choose the coefficient you care about, and
inspect the results.

The built-in `ToothGrowth` data record tooth length in 60 guinea pigs
given different doses and forms of vitamin C. Suppose we want to test
the coefficient on dose, controlling for supplement type.

``` r
fit <- exactt(
  formula = len ~ dose + supp,
  data = datasets::ToothGrowth,
  parameter = "dose"
)

fit
#> Call:
#> exactt(formula = len ~ dose + supp, data = datasets::ToothGrowth, 
#>     parameter = "dose")
#> 
#> Sample size: 60 | Randomized observations: 60
#> Significance level: 5% | Confidence level: 95%
#> 
#> Summary:
#>       Estimate  p-value  Lower Bound  Upper Bound  d.f.
#> dose   9.76357  0.00833      7.27064     12.95127    42
```

Here, `parameter = "dose"` selects the coefficient to test. The reported
p-value tests whether that coefficient equals zero. By default, the test
is two-sided (i.e. `alternative = "two_sided"`) and uses a 5%
significance level (i.e. `alpha = 0.05`), which corresponds to 95%
confidence level.

The estimated dose coefficient using OLS is about 9.76. The p-value is
1/120 (about 0.0083), and the 95% confidence set runs from 7.27 to
12.95.

## Choosing coefficients and model terms

Use coefficient names to select more than one coefficient:

``` r
fit_both <- exactt(
  formula = len ~ dose + supp,
  data = datasets::ToothGrowth,
  parameter = c("dose", "supp")
)

fit_both
#> Call:
#> exactt(formula = len ~ dose + supp, data = datasets::ToothGrowth, 
#>     parameter = c("dose", "supp"))
#> 
#> Sample size: 60 | Randomized observations: 60
#> Significance level: 5% | Confidence level: 95%
#> 
#> Summary:
#>         Estimate  p-value  Lower Bound  Upper Bound  d.f.
#> dose     9.76357  0.00833      7.27064     12.95127    42
#> suppVC  -3.70000  0.01667     -6.64039     -0.69521    42
```

Here, `suppVC` is the coefficient comparing ascorbic acid with the
reference category, orange juice. The default `parameter` value is
`NULL`, which tests all non-intercept coefficients.

Standard R formulas let you include factors, interactions, and
transformations such as `I(dose^2)`. You can select an entire formula
term, too: `parameter = "factor(dose)"` tests each coefficient generated
by that factor, as in the next example.

**Confidence intervals apply separately to each coefficient.** Selecting
several coefficients does not give a joint test or simultaneous
confidence coverage for all of them.

## Optimizing the ordering

The ordering of observations can affect the results and power of the
test. By default, the package first sorts the data lexicographically
using the regressors and, for IV models, the instruments. The default
`optimization = "basic"` then runs a genetic algorithm (using the `GA`
package) to find an informative data ordering using only those
variables.

Some positions, such as rows left over after forming complete blocks,
stay fixed under every permutation. To give their score a weight of 25%
and the full-group gap on moving rows a weight of 75%, pass
`control = exactt_control(ordering_constant_weight = 0.25)` with either
`"basic"` or `"advanced"` optimization. The default weight is zero. When
every position can move, the search always uses the full gap.

The basic search uses fixed settings, including a maximum of 10
generations and seed `31740`. It runs quietly and evaluates candidates
serially. Supplying a nonempty `optimization_params` list in basic mode
produces one warning per fit and leaves the search unchanged.

Here we treat dose as categorical and use the basic search.

``` r
fit_optimized <- exactt(
  formula = len ~ factor(dose) + supp,
  data = datasets::ToothGrowth,
  parameter = "factor(dose)",
  optimization = "basic"
)

fit_optimized
#> Call:
#> exactt(formula = len ~ factor(dose) + supp, data = datasets::ToothGrowth, 
#>     parameter = "factor(dose)", optimization = "basic")
#> 
#> Sample size: 60 | Randomized observations: 60
#> Significance level: 5% | Confidence level: 95%
#> 
#> Summary:
#>                Estimate  p-value  Lower Bound  Upper Bound  d.f.
#> factor(dose)1     9.130  0.00833      5.31882     11.99357    29
#> factor(dose)2    15.495  0.00833     13.18656     20.64899    25
```

The two dose coefficients compare doses of 1 and 2 with the reference
dose of 0.5. Each has its own test and confidence interval. The genetic
algorithm produced narrower confidence intervals on average across
simulations, but for a given dataset it could produce an interval that
was wider.

The advanced search defaults to a maximum of 100 generations and seed
`31740`. Use `optimization_params` to override individual settings.

``` r
fit_custom <- exactt(
  formula = len ~ factor(dose) + supp,
  data = datasets::ToothGrowth,
  parameter = "factor(dose)",
  optimization = "advanced",
  control = exactt_control(
    optimization_params = list(
      maxiter = 30,
      run = 20,
      popSize = 50,
      monitor = TRUE,
      seed = 31740
    )
  )
)
#> ✔ Optimizing ordering for `factor(dose)1`.
#> GA | iter = 1 | Mean = 2.832822 | Best = 5.515479
#> GA | iter = 2 | Mean = 3.210697 | Best = 5.515479
#> GA | iter = 3 | Mean = 3.068694 | Best = 5.515479
#> GA | iter = 4 | Mean = 3.065203 | Best = 5.515479
#> GA | iter = 5 | Mean = 3.366227 | Best = 5.515479
#> GA | iter = 6 | Mean = 3.089988 | Best = 5.515479
#> GA | iter = 7 | Mean = 3.170106 | Best = 5.515479
#> GA | iter = 8 | Mean = 3.121583 | Best = 5.515479
#> GA | iter = 9 | Mean = 2.904656 | Best = 5.515479
#> GA | iter = 10 | Mean = 3.027243 | Best = 5.515479
#> GA | iter = 11 | Mean = 3.118531 | Best = 5.515479
#> GA | iter = 12 | Mean = 3.200546 | Best = 5.515479
#> GA | iter = 13 | Mean = 3.029428 | Best = 5.515479
#> GA | iter = 14 | Mean = 2.944623 | Best = 5.515479
#> GA | iter = 15 | Mean = 3.101025 | Best = 5.515479
#> GA | iter = 16 | Mean = 2.963274 | Best = 5.515479
#> GA | iter = 17 | Mean = 3.322875 | Best = 5.515479
#> GA | iter = 18 | Mean = 3.024175 | Best = 5.515479
#> GA | iter = 19 | Mean = 3.120043 | Best = 5.515479
#> GA | iter = 20 | Mean = 3.176631 | Best = 5.515479
#> ✔ Optimizing ordering for `factor(dose)2`.
#> GA | iter = 1 | Mean = 2.997295 | Best = 4.154463
#> GA | iter = 2 | Mean = 3.21569 | Best = 4.87305
#> GA | iter = 3 | Mean = 2.998404 | Best = 4.873050
#> GA | iter = 4 | Mean = 3.255638 | Best = 4.873050
#> GA | iter = 5 | Mean = 3.113693 | Best = 5.090717
#> GA | iter = 6 | Mean = 3.046291 | Best = 5.217436
#> GA | iter = 7 | Mean = 3.049363 | Best = 5.217436
#> GA | iter = 8 | Mean = 3.002024 | Best = 5.217436
#> GA | iter = 9 | Mean = 3.027588 | Best = 5.217436
#> GA | iter = 10 | Mean = 3.338474 | Best = 5.217436
#> GA | iter = 11 | Mean = 3.238990 | Best = 5.217436
#> GA | iter = 12 | Mean = 3.207437 | Best = 5.217436
#> GA | iter = 13 | Mean = 2.974006 | Best = 5.217436
#> GA | iter = 14 | Mean = 3.099231 | Best = 5.217436
#> GA | iter = 15 | Mean = 3.179589 | Best = 5.217436
#> GA | iter = 16 | Mean = 3.227998 | Best = 5.217436
#> GA | iter = 17 | Mean = 2.992788 | Best = 5.217436
#> GA | iter = 18 | Mean = 3.050681 | Best = 5.217436
#> GA | iter = 19 | Mean = 3.114108 | Best = 5.217436
#> GA | iter = 20 | Mean = 3.165851 | Best = 5.217436
#> GA | iter = 21 | Mean = 3.242241 | Best = 5.628789
#> GA | iter = 22 | Mean = 3.134891 | Best = 5.628789
#> GA | iter = 23 | Mean = 3.158040 | Best = 5.628789
#> GA | iter = 24 | Mean = 2.989756 | Best = 5.628789
#> GA | iter = 25 | Mean = 3.125921 | Best = 5.628789
#> GA | iter = 26 | Mean = 2.955678 | Best = 5.628789
#> GA | iter = 27 | Mean = 2.986757 | Best = 5.972660
#> GA | iter = 28 | Mean = 2.867614 | Best = 5.972660
#> GA | iter = 29 | Mean = 2.908037 | Best = 5.972660
#> GA | iter = 30 | Mean = 2.957278 | Best = 5.972660

fit_custom
#> Call:
#> exactt(formula = len ~ factor(dose) + supp, data = datasets::ToothGrowth, 
#>     parameter = "factor(dose)", optimization = "advanced", control = exactt_control(optimization_params = list(maxiter = 30, 
#>         run = 20, popSize = 50, monitor = TRUE, seed = 31740)))
#> 
#> Sample size: 60 | Randomized observations: 60
#> Significance level: 5% | Confidence level: 95%
#> 
#> Summary:
#>                Estimate  p-value  Lower Bound  Upper Bound  d.f.
#> factor(dose)1     9.130  0.00833      5.31882     11.99357    29
#> factor(dose)2    15.495  0.00833     11.73200     19.29498    25
```

| Setting   | What it controls                                                                            |
|:----------|:--------------------------------------------------------------------------------------------|
| `maxiter` | Maximum number of search iterations (generations).                                          |
| `run`     | Stop after this many consecutive iterations without improving the best search score.        |
| `popSize` | Number of candidate orderings in each generation.                                           |
| `monitor` | `TRUE` prints progress; `FALSE` runs quietly.                                               |
| `seed`    | Makes the randomized search reproducible with the same settings. Set to `31740` by default. |

These are arguments to the [GA package’s `ga()`
function](https://cran.r-project.org/web/packages/GA/refman/GA.html), so
use its parameter names. More iterations or a larger population
generally take longer. Permutation counts are set separately.

To preserve the supplied row order, use both `optimization = "none"` and
`control = exactt_control(canonical_ordering = FALSE)`.

## Permutations within strata

By default, `exactt()` permutes equal-sized blocks of observations.
Observations keep their order within each block, and any observations
left over stay fixed. When the whole sample forms one stratum,
`exactt()` chooses the number of blocks from the sample size and model
dimensions. When permutations must stay within groups, such as study
sites, you supply the block count for each stratum in the `n_blocks`
column of `block_config`. Any ordering optimization also stays within
strata.

For illustration, suppose we want to rearrange observations separately
within each supplement type in `ToothGrowth`, while testing the dose
coefficient:

``` r
strata <- data.frame(
  supp = c("OJ", "VC"),
  n_blocks = 5
)

fit_synchronized <- exactt(
  formula = len ~ dose + supp,
  data = datasets::ToothGrowth,
  parameter = "dose",
  block_config = strata
)

fit_synchronized
#> Call:
#> exactt(formula = len ~ dose + supp, data = datasets::ToothGrowth, 
#>     parameter = "dose", block_config = strata)
#> 
#> Sample size: 60 | Randomized observations: 60
#> Significance level: 5% | Confidence level: 95%
#> 
#> Summary:
#>       Estimate  p-value  Lower Bound  Upper Bound  d.f.
#> dose   9.76357  0.00833      7.72772      11.9432    58
```

Include the stratum variable in the model formula as well as in
`block_config`. Here, `supp` both controls for supplement type and
identifies the strata. Each group has 30 observations divided into five
blocks of six.

### Synchronized or unsynchronized?

We recommend choosing block counts that give at least 100 permutations
in total, including the original ordering. With 100 permutations, for
example, p-values are multiples of 0.01. The total depends on how you
combine the permutations across strata. When you omit
`stratum_coupling`, `exactt()` chooses how to combine them based on the
block counts.

| Setting            | Used by default when                  | How it works                                                                                                     |
|--------------------|---------------------------------------|------------------------------------------------------------------------------------------------------------------|
| `"synchronized"`   | All strata have the same block count. | A single permutation acts in every stratum. For example, blocks 1 and 2 swap together in both supplement groups. |
| `"unsynchronized"` | Block counts differ.                  | Each stratum permutes its own blocks independently. The full scheme uses every combination of permutations.      |

With five blocks in each supplement group, the default gives
`factorial(5) = 120` permutations. If the design allows the groups to
permute independently, you can set `stratum_coupling = "unsynchronized"`
even when their block counts match.

With five blocks in the OJ group and four in the VC group, `exactt()`
automatically uses `stratum_coupling = "unsynchronized"`. The VC group
contributes four blocks of seven observations, with its two remaining
observations held fixed. The full scheme gives `120 * 24 = 2880`
combinations.

``` r
strata_unequal <- data.frame(
  supp = c("OJ", "VC"),
  n_blocks = c(5, 4)
)

fit_unsynchronized <- exactt(
  formula = len ~ dose + supp,
  data = datasets::ToothGrowth,
  parameter = "dose",
  block_config = strata_unequal
)

fit_unsynchronized
#> Call:
#> exactt(formula = len ~ dose + supp, data = datasets::ToothGrowth, 
#>     parameter = "dose", block_config = strata_unequal)
#> 
#> Sample size: 60 | Randomized observations: 58
#> Significance level: 5% | Confidence level: 95%
#> 
#> Summary:
#>       Estimate  p-value  Lower Bound  Upper Bound  d.f.
#> dose   9.76357  0.00035      7.51474     11.98691    58
```

## Reading the confidence set

A confidence set is usually a single interval. In that case, the lower
and upper bounds in the printed summary are all you need. For the
unsynchronized fit above, `confint()` gives the same 95% interval for
the dose coefficient.

``` r
confint(fit_unsynchronized)
#> $dose
#>   lower_bound upper_bound
#> 1    7.514736    11.98691
```

If a confidence set consists of separate intervals, printing the fit or
its `summary()` shows the lower bound of the first interval and the
upper bound of the last. These bounds describe the convex hull of the
confidence set, which spans the gaps between intervals. An `Alert` below
the table names each affected coefficient. If the set for `dose` were
disjoint, you would see this message.

``` text
Alert:
Confidence sets are disjoint for: dose.
The printed lower and upper bounds are the convex hull of each confidence set.
```

For example, if the intervals are \[1, 2\] and \[4, 5\], the summary
shows the outer bounds of 1 and 5. The test rejects values in the gap
between 2 and 4. When you see the alert, use `confint()` at the
displayed confidence level to see one row per interval. An upper bound
of `Inf` means the interval is unbounded above.

To get the 90% confidence set without refitting the model, pass
`level = 0.90` to `confint()`.

``` r
confint(fit_unsynchronized, level = 0.90)
#> $dose
#>   lower_bound upper_bound
#> 1    7.964141    11.59233
```

You can also see this confidence set on the p-value plot.

``` r
plot(fit_unsynchronized, alpha = 0.10)
```

<img src="man/figures/readme-pvalue-curve-1.png" alt="P-value curve for the dose coefficient under unsynchronized permutations, with the 90 percent confidence set shaded." width="100%" />

The horizontal axis shows hypothesized values of the dose coefficient.
For each value, the curve gives the p-value for testing that hypothesis.
The shaded region marks the values with p-values above 0.10. Those
values form the 90% confidence set.

## Randomized tests

The default test is conservative. With `randomized = TRUE` set in the
`exactt_control()` function, the fit draws one uniform number and uses
it for every coefficient and hypothesized value. The summary reports the
probability of rejecting a zero coefficient and the decision made with
that draw.

``` r
set.seed(408)
fit_randomized <- exactt(
  len ~ dose + supp, data = ToothGrowth, parameter = "dose",
  n_blocks = 4, alpha = 0.10,
  control = exactt_control(randomized = TRUE)
)

summary(fit_randomized)
#> Call:
#> exactt(formula = len ~ dose + supp, data = ToothGrowth, parameter = "dose", 
#>     alpha = 0.1, n_blocks = 4, control = exactt_control(randomized = TRUE))
#> 
#> Sample size: 60 | Randomized observations: 60
#> Significance level: 10% | Confidence level: 90%
#> Randomization draw (U): 0.77720374008640647
#> 
#> Summary:
#>      Estimate Pr(Reject | Data) Reject Lower Bound Upper Bound d.f.
#> dose  9.76357                 1    Yes     8.38073    11.92266   49

confint(fit_randomized, level = 0.90)
#> $dose
#>   lower_bound upper_bound lower_closed upper_closed
#> 1    8.380726    11.92266         TRUE         TRUE

conditional_rejection_probability(fit_randomized, beta0 = c(0, 8.4, 10))$dose
#> [1] 1.0 0.4 0.0

head(fit_randomized$conditional_rejection_probability_curves$dose)
#>   beta0.start beta0.end n_greater n_equal conditional_rejection_probability
#> 1        -Inf  7.785962         0       1                               1.0
#> 2    7.785962  7.785962         0       2                               1.0
#> 3    7.785962  8.380726         1       1                               1.0
#> 4    8.380726  8.380726         1       2                               0.7
#> 5    8.380726  8.434396         2       1                               0.4
#> 6    8.434396  8.434396         2       2                               0.2
```

The curve records the probability of rejection given the data and
permutations. Each row covers an open interval or a single point with
equal bounds. The confidence set includes a value when the draw exceeds
its rejection probability. Use `lower_closed` and `upper_closed` in the
`confint()` output to check the closure of the endpoints.

## Instrumental variables

For IV models, place the instruments after `|`, using the same formula
convention as `ivreg`. Exogenous controls appear on both sides of `|`.

This example uses the optional `wooldridge` package. It estimates a wage
equation with education as the coefficient of interest and parental
education as instruments, controlling for experience and its square.

``` r
# install.packages("wooldridge")
fit_iv <- exactt(
  formula = lwage ~ educ + exper + expersq | 
    exper + expersq + motheduc + fatheduc,
  data = wooldridge::mroz,
  parameter = "educ"
)

summary(fit_iv)
#> Call:
#> exactt(formula = lwage ~ educ + exper + expersq | exper + expersq + 
#>     motheduc + fatheduc, data = wooldridge::mroz, parameter = "educ")
#> 
#> Sample size: 428 | Randomized observations: 425
#> Significance level: 5% | Confidence level: 95%
#> 
#> Summary:
#>       Estimate  p-value  Lower Bound  Upper Bound  d.f.
#> educ    0.0614      0.1     -0.01347      0.12403   393
```

IV inference uses the default two-sided test.

## Settings you are likely to use

| Argument           | Default       | What it controls                                                                                                                   |
|--------------------|---------------|------------------------------------------------------------------------------------------------------------------------------------|
| `parameter`        | `NULL`        | Selects coefficients by name or formula term. With `NULL`, `exactt()` tests all non-intercept coefficients.                        |
| `alpha`            | `0.05`        | Sets the significance level. `0.05` gives 95% confidence sets and `0.10` gives 90% confidence sets.                                |
| `alternative`      | `"two_sided"` | Selects a two-sided test. OLS also supports `"less"` and `"greater"` for one-sided tests.                                          |
| `n_blocks`         | `NULL`        | Sets the whole-sample block count. With `NULL`, `exactt()` chooses it from the sample size and model dimensions.                   |
| `block_config`     | `NULL`        | Specifies the strata and their block counts. With `NULL`, `exactt()` treats the whole sample as one stratum.                       |
| `stratum_coupling` | `NULL`        | With `NULL`, `exactt()` uses `"synchronized"` when all strata have the same block count and `"unsynchronized"` when counts differ. |
| `studentize`       | `TRUE`        | Uses an estimated standard deviation for OLS or a covariance matrix for IV. Set to `FALSE` to turn off studentization.             |
| `optimization`     | `"basic"`     | Runs a basic ordering search. Use `"none"` to skip the search or `"advanced"` to customize it.                                     |

See `?exactt` and `?exactt_control` for additional options.

More blocks generally mean more rearrangements and more computation.
Choose the rearrangement scheme to suit the model and data; a larger
number of blocks does not automatically make an analysis better. In the
studentized exact t-test case, a larger number of blocks supports
asymptotic validity under conditional heteroskedasticity. However, using
more blocks can reduce power because adjusting for more permutations of
the controls can leave less variation in the regressor being tested. See
[Pouliot, Supplementary Appendix, Section
6](https://doi.org/10.3982/ECTA22545).

## When is the method appropriate?

The finite-sample guarantee depends on the regression errors being
*exchangeable* under the rearrangements used by the test. Roughly, the
allowed rearrangements must leave their joint distribution unchanged.
For ordinary regression, independent and identically distributed errors
conditional on the regressors are one familiar sufficient case; note
that the errors need not be normally distributed. The papers cited in
the introduction below provide the mathematical background.

## Questions and bugs

For questions or bug reports, please [open a GitHub
issue](https://github.com/ian-xu-economics/exactt/issues), ideally with
a small reproducible example and your `sessionInfo()`.
