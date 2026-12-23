.sensitivity_windows <- function(windows, pre, limit) {
  if (
    !is.null(limit) && (length(limit) != 1 || !is.numeric(limit) ||
                          !is.finite(limit) || limit < 0)
  ) {
    stop("validation_max_rmse must be finite and nonnegative")
  }
  if (is.null(windows)) {
    if (!is.null(limit)) stop("validation_max_rmse requires validation_windows")
    return(list())
  }
  if (!is.list(windows) || !length(windows)) {
    stop("validation_windows must be a nonempty list of period vectors")
  }
  seen <- numeric()
  for (window in windows) {
    if (
      !is.numeric(window) || !length(window) || anyNA(window) ||
        anyDuplicated(window) || any(!window %in% pre) ||
        min(window) <= min(pre) || any(window %in% seen)
    ) {
      stop(paste(
        "validation_windows must contain unique, disjoint pre-treatment",
        "periods with earlier training observations"
      ))
    }
    seen <- c(seen, window)
  }
  windows <- lapply(windows, sort)
  windows[order(vapply(windows, min, numeric(1)))]
}

.sensitivity_validate <- function(panel, registry, specifications, windows,
                                  context, check_design) {
  if (!length(windows)) return(NULL)
  records <- runs <- list()
  layout <- context$layout
  for (name in names(registry)) {
    runs[[name]] <- list()
    for (number in seq_along(windows)) {
      window <- windows[[number]]
      fold <- paste0("fold_", number)
      train <- context$times[context$times < min(window)]
      fold_context <- context
      fold_context$times <- c(train, window)
      fold_context$treatment_time <- min(window)
      output <- .sensitivity_fit(
        panel[
          panel[[context$time_col]] %in% fold_context$times, , drop = FALSE
        ],
        registry[[name]], fold_context,
        configure = function(cfg) {
          check_design(cfg, specifications[[name]], name)
          cfg <- .sensitivity_periods(cfg, context)
          for (field in layout$periods) {
            cfg[[field]] <- cfg[[field]][cfg[[field]] < min(window)]
          }
          if (length(cfg[[layout$special]])) {
            cfg[[layout$special]] <- lapply(
              cfg[[layout$special]], function(special) {
                special[[2]] <- special[[2]][special[[2]] < min(window)]
                special
              }
            )
          }
          cfg[[layout$plot]] <- fold_context$times
          layout$forecast(panel, cfg, min(window))
        },
        summarize = function(gap, fit_periods) {
          list(rmse = .sensitivity_rms(gap[match(window, fold_context$times)]))
        }
      )
      if (output$status != "failed") {
        held_out <- output$paths$time %in% window
        output$paths <- output$paths[held_out, , drop = FALSE]
      }
      record <- .sensitivity_record(
        data.frame(spec_id = name, fold_id = fold),
        data.frame(
          rmse = NA_real_, n_train = length(train),
          n_validation = length(window)
        ),
        output
      )
      runs[[name]][[fold]] <- record$run
      records[[length(records) + 1L]] <- record
    }
  }
  result <- .sensitivity_tables(records)
  result$runs <- runs
  result
}
