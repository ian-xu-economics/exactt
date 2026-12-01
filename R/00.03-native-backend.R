# Native acceleration is an implementation choice, never a statistic choice.
# Per-parameter state is restored on exit, including errors and PSOCK workers.
.native_backend_state <- new.env(parent = emptyenv())
.native_backend_state$mode <- "auto"
.native_backend_state$available <- NULL

#' @useDynLib exactt, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @noRd
.native_kernels_available <- function() {
  if (is.null(.native_backend_state$available)) {
    .native_backend_state$available <-
      is.loaded("_exactt_rational_eval_cpp", PACKAGE = "exactt") &&
      is.loaded("_exactt_checked_product_cpp", PACKAGE = "exactt") &&
      is.loaded("_exactt_pivotal_batch_cpp", PACKAGE = "exactt") &&
      is.loaded("_exactt_keep_x1_batch_cpp", PACKAGE = "exactt") &&
      is.loaded("_exactt_direct_numerator_batch_cpp", PACKAGE = "exactt")
  }
  isTRUE(.native_backend_state$available)
}

.use_native_kernel <- function(work, threshold) {
  mode <- .native_backend_state$mode
  !identical(mode, "R") && (identical(mode, "Rcpp") || work >= threshold) &&
    .native_kernels_available()
}

# Retain the vectorized R arithmetic as the reference and attribute fallback.
.direct_checked_product <- function(left, right) {
  mode <- .native_backend_state$mode
  if (identical(mode, "R") ||
      (identical(mode, "auto") && length(left) < 512L && length(right) < 512L)) {
    return(.direct_checked_product_r(left, right))
  }
  n <- max(length(left), length(right))
  if (!.use_native_kernel(n, 512L)) return(.direct_checked_product_r(left, right))
  eligible <- is.double(left) && is.double(right) &&
    is.null(attributes(left)) && is.null(attributes(right)) &&
    length(left) > 0L && length(right) > 0L &&
    length(left) %in% c(1L, n) && length(right) %in% c(1L, n)
  if (eligible) {
    product <- .checked_product_cpp(left, right)
    if (length(product) == n) return(product)
    # Re-run only failing arithmetic through R to preserve condition classes,
    # messages, and overflow-before-underflow precedence without hot-path tryCatch.
    return(.direct_checked_product_r(left, right))
  }
  .direct_checked_product_r(left, right)
}

# Batch Horner evaluation keeps exactly the same rounded operations. Invalid
# or non-finite inputs retain the R reference's validation/error behavior.
.eval_rational_statistic_at <- function(statistic, beta0) {
  if (identical(.native_backend_state$mode, "R")) return(.eval_rational_statistic_at_r(statistic, beta0))
  numerator <- statistic$numerator
  denominator <- .rational_denominator_coefficients(statistic)
  eligible <- is.double(beta0) && is.null(attributes(beta0)) &&
    is.data.frame(numerator) && is.double(numerator$b) && is.double(numerator$m) &&
    is.null(attributes(numerator$b)) && is.null(attributes(numerator$m)) &&
    is.matrix(denominator) && is.double(denominator) && !is.object(denominator) &&
    is.numeric(statistic$root_tolerance) && is.null(attributes(statistic$root_tolerance)) &&
    length(statistic$root_tolerance) == 1L && is.finite(statistic$root_tolerance) &&
    ncol(denominator) == nrow(numerator) &&
    all(is.finite(beta0)) && all(is.finite(denominator)) &&
    all(is.finite(numerator$b)) && all(is.finite(numerator$m))
  if (eligible && .use_native_kernel(length(beta0) * nrow(numerator), 8L)) {
    return(.rational_eval_cpp(numerator$b, numerator$m, denominator,
                              beta0, statistic$root_tolerance))
  }
  .eval_rational_statistic_at_r(statistic, beta0)
}

# External-pointer bindings cannot be serialized into a PSOCK process. Load
# only this fit's verified DLL path, then recreate its registered bindings.
# Remote workers without that path use R in auto mode; forced Rcpp errors.
.initialize_native_worker <- function() {
  state <- .native_backend_state
  if (!isTRUE(state$worker) || isTRUE(state$initialized)) return(invisible(NULL))
  state$initialized <- TRUE
  state$available <- FALSE
  if (identical(state$mode, "R")) return(invisible(NULL))
  path <- state$dll_path
  if (is.null(path) || !file.exists(path)) return(invisible(NULL))
  ok <- tryCatch({
    if (!requireNamespace("Rcpp", quietly = TRUE)) return(FALSE)
    dlls <- getLoadedDLLs()
    if ("exactt" %in% names(dlls)) {
      if (!identical(normalizePath(dlls[["exactt"]][["path"]]),
                     normalizePath(path))) return(FALSE)
    } else dyn.load(path)
    symbols <- c("_exactt_rational_eval_cpp", "_exactt_checked_product_cpp",
                 "_exactt_pivotal_batch_cpp", "_exactt_keep_x1_batch_cpp",
                 "_exactt_direct_numerator_batch_cpp")
    bindings <- lapply(symbols, getNativeSymbolInfo, PACKAGE = "exactt")
    target <- environment(.rational_eval_cpp)
    for (i in seq_along(symbols)) assign(symbols[[i]], bindings[[i]], target)
    TRUE
  }, error = function(e) FALSE)
  state$available <- isTRUE(ok)
  invisible(NULL)
}

