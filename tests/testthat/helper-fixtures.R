# Shared test fixtures for exactt tests.

# Isolate forced backend tests from the state of other fits.
native_test_with_backend <- function(mode, expression) {
  state <- exactt:::.native_backend_state
  old_mode <- state$mode
  on.exit({ state$mode <- old_mode }, add = TRUE)
  state$mode <- mode
  force(expression)
}
