# Build condition messages from stop-style pieces.
.condition_message <- function(...) {
  pieces <- list(...)
  if (length(pieces) == 0L) {
    return("")
  }

  paste0(
    vapply(
      pieces,
      function(piece) paste0(as.character(piece), collapse = ""),
      character(1L)
    ),
    collapse = ""
  )
}

# Use cli errors when available, while keeping cli out of Imports.
.abort <- function(..., call. = FALSE) {
  message <- .condition_message(...)

  if (requireNamespace("cli", quietly = TRUE)) {
    cli::cli_abort(
      "{message}",
      call = if (isFALSE(call.)) NULL else sys.call(-1L),
      .envir = environment()
    )
  } else {
    base::stop(message, call. = call.)
  }
}

# Default relative tolerance for numerical design ranks.
.design_rank_tolerance <- function(X) max(dim(X)) * .Machine$double.eps

# Use the same relative rank tolerance for column selection and residualization.
.design_qr <- function(X, tol = NULL) {
  if (!is.matrix(X)) {
    .abort("`X` must be a matrix.", call. = FALSE)
  }

  if (is.null(tol)) {
    tol <- .design_rank_tolerance(X)
  }

  qr(X, tol = tol)
}

# Appending columns must use the same rank tolerance as the original design.
.augmented_design_rank <- function(design, extra) {
  .design_qr(cbind(design, extra), tol = .design_rank_tolerance(design))$rank
}

# Return columns retained by QR, in input order unless pivot order is requested.
.drop_dependent_columns <- function(X, tol = NULL, preserve_order = TRUE) {
  qr_decomp <- .design_qr(X, tol)
  if (qr_decomp$rank == 0L) {
    return(X[, integer(0L), drop = FALSE])
  }

  keep <- qr_decomp$pivot[seq_len(qr_decomp$rank)]

  if (preserve_order) {
    keep <- sort(keep)
  }

  X[, keep, drop = FALSE]
}

# Identify a design with only the model-matrix intercept column.
.is_intercept_only_matrix <- function(x) {
  ncol(x) == 1L &&
    !is.null(colnames(x)) &&
    "(Intercept)" %in% colnames(x)
}

# Use cli styling when available, while keeping cli out of Imports.
.warn <- function(message) {
  if (requireNamespace("cli", quietly = TRUE)) {
    cli::cli_warn("{message}", .envir = environment())
  } else {
    base::warning(message, call. = FALSE)
  }
}

# Emit a success-style message with a base R fallback.
.alert_success <- function(message) {
  if (requireNamespace("cli", quietly = TRUE)) {
    cli::cli_alert_success("{message}", .envir = environment())
  } else {
    base::message(message)
  }
}
