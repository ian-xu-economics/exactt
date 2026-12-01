# Minimal reproducible workflows for the consolidated package.
# The simulated errors are iid conditional on the design, hence invariant under
# the within-site actions below. This is an assumption, not a data diagnostic.
library(exactt)
set.seed(104)
n <- 48L
dat <- data.frame(site = rep(c("A", "B"), each = n / 2L),
                  d = rep(c(0, 1), n / 2L), x = rnorm(n))
dat$y <- 0.5 * dat$d + 0.2 * dat$x + (dat$site == "B") + rnorm(n)
config <- data.frame(site = c("A", "B"), n_blocks = c(3L, 3L),
                     n_perms = c(3L, 4L))
set.seed(55)
fit <- exactt(y ~ d + x + site, dat, parameter = "d",
              block_config = config, stratum_coupling = "unsynchronized",
              optimization = "none")
summary(fit)
confint(fit)
stopifnot(fit$results$d$diagnostics$permutation_structure$n_perms == 12L)

# Synchronized actions require matching local budgets and block counts.
config$n_perms <- 3L
cyclic <- exactt(y ~ d + x + site, dat, parameter = "d",
                 block_config = config, permutation_group = "cyclic",
                 stratum_coupling = "synchronized", optimization = "none")
summary(cyclic)

# Difference-first comparisons can be used with every OLS denominator mode.
# Use a common seed and settings to ensure the action sample matches.
comparisons <- lapply(c("pivotal", "annihilate_x1", "keep_x1"), function(mode) {
  set.seed(55)
  exactt(y ~ d + x + site, dat, parameter = "d", block_config = config,
          optimization = "none",
          control = exactt_control(denominator = mode))
})
lapply(comparisons, confint)
sessionInfo()
