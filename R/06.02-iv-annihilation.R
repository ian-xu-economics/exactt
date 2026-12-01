# IV annihilation: compute QZ using the engine's GX2 design and QR.

# Compute instrument weights and identify block permutations tied with identity.
.resolve_iv_annihilation <- function(inputs, studentize, rows, nuisance,
                                     design, projector) {
  instruments <- inputs$z[rows, , drop = FALSE]
  decomposition <- projector$qr
  instrument_rank <- .augmented_design_rank(design, instruments) - decomposition$rank
  nonzero_columns <- seq_len(ncol(instruments))
  if (instrument_rank < ncol(instruments)) {
    if (studentize) {
      .abort("The pivotal IV covariance matrix is singular for `", inputs$parameter,
             "`. Appending Z to GX2 increases its numerical QR rank by ", instrument_rank,
             ". Pivotal IV requires an increase of ", ncol(instruments), ".", call. = FALSE)
    }
    # Two instruments can have identical nonzero residuals. Both squared
    # moments belong in the unstudentized statistic; zero only columns in GX2.
    nonzero_columns <- if (instrument_rank == 0L) integer() else {
      which(vapply(nonzero_columns, function(j) {
        .augmented_design_rank(design, instruments[, j]) > decomposition$rank
      }, logical(1L)))
    }
  }
  weights <- instruments
  weights[] <- 0
  if (length(nonzero_columns)) {
    retained <- instruments[, nonzero_columns, drop = FALSE]
    weights[, nonzero_columns] <- if (.is_intercept_only_matrix(nuisance)) {
      sweep(retained, 2L, colMeans(retained), check.margin = FALSE)
    } else {
      qr.resid(decomposition, retained)
    }
  }
  blocks <- .permutable_block_indices(inputs, combine_synchronized = FALSE)
  tied <- if (!length(nonzero_columns) ||
              (studentize && .instruments_span_block_contrasts(inputs, blocks, design, decomposition$rank))) {
    rep(TRUE, ncol(inputs$permutation_indices))
  } else {
    # A permutation fixes the instruments if it preserves the labels in every stratum.
    .fixed_block_actions(instruments[, nonzero_columns, drop = FALSE], blocks, inputs$permutation_indices)
  }
  list(x1_annihilated = NULL, z_annihilated = weights,
       nuisance_dimension = decomposition$rank, comparison_context = list(tied_iv_actions = tied))
}

# The caller has checked full projected instrument rank. Complete block contrasts
# are invariant under a change of block labels in the pivotal IV quadratic form.
.instruments_span_block_contrasts <- function(inputs, blocks, nuisance_design, nuisance_rank) {
  if (!length(blocks) || length(inputs$n_remainder_indices)) return(FALSE)
  n_instruments <- ncol(inputs$z)
  if (identical(inputs$effective_stratum_coupling, "synchronized") &&
      n_instruments == inputs$common_n_blocks - 1L) {
    # One shared set of contrasts must use the same coding in every stratum.
    blocks <- list(do.call(rbind, blocks))
  }
  if (n_instruments != sum(vapply(blocks, ncol, integer(1L)) - 1L)) return(FALSE)
  for (index in blocks) {
    rows <- as.vector(index)
    first_rows <- rep(index[1L, ], each = nrow(index))
    for (j in seq_len(n_instruments)) {
      if (any(inputs$z[rows, j] != inputs$z[first_rows, j])) return(FALSE)
    }
  }
  if (length(blocks) == 1L) return(.has_model_intercept(inputs$X2))

  # Separate block contrasts require the nuisance projection to remove every
  # stratum mean. Test this on the same design and tolerance used for Z.
  indicators <- matrix(0, nrow(nuisance_design), length(blocks))
  for (s in seq_along(blocks)) indicators[as.vector(blocks[[s]]), s] <- 1
  .augmented_design_rank(nuisance_design, indicators) == nuisance_rank
}
