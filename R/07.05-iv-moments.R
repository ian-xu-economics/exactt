# Instrument moments against Y and X1 in one action's row order.
.unstudentized_iv_moments <- function(y, x, instruments, rows) {
  y_g <- y[rows, , drop = FALSE]
  x_g <- x[rows, , drop = FALSE]
  x_moment <- crossprod(instruments, x_g)
  y_moment <- crossprod(instruments, y_g)
  list(x = x_moment, y = y_moment)
}

# Moment coefficients against (Y, -X1); instrument sums and differences use
# this same linear map to produce direct contrasts.
.iv_instrument_moments <- function(instruments, data_columns) {
  crossprod(instruments, data_columns)
}

# Score-line sums and differences for a batch of actions for one instrument.
.iv_moment_contrasts <- function(z, x, y, permutations, x_bound, y_bound) {
  list(x = .direct_data_contrasts(z, x, permutations, x_bound),
       y = .direct_data_contrasts(z, y, permutations, y_bound))
}
