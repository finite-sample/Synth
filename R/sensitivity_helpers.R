.sensitivity_interface <- function(interface) {
  if (interface == "synth_data") {
    list(
      unit = "unit_col", time = "time_col", controls = "controls",
      periods = "pre_periods", special = "special_predictors",
      plot = "plot_periods",
      prepare = function(panel, cfg) {
        do.call(synth_data, c(list(panel = panel), cfg))
      },
      forecast = function(panel, cfg, cutoff) {
        if (is.null(cfg$controls)) {
          treated <- cfg$treated
          if (!is.numeric(treated)) {
            index <- match(treated, panel[[cfg$unit_names_col]])
            treated <- panel[[cfg$unit_col]][index]
          }
          cfg$controls <- setdiff(unique(panel[[cfg$unit_col]]), treated)
        }
        cfg$treatment_time <- cutoff
        cfg
      }
    )
  } else {
    list(
      unit = "unit.variable", time = "time.variable",
      controls = "controls.identifier",
      periods = c("time.predictors.prior", "time.optimize.ssr"),
      special = "special.predictors", plot = "time.plot",
      prepare = function(panel, cfg) {
        do.call(dataprep, c(list(foo = panel), cfg))
      },
      forecast = function(panel, cfg, cutoff) cfg
    )
  }
}

.sensitivity_periods <- function(cfg, context) {
  check <- function(x, name) {
    index <- match(x, context$times)
    if (!length(index) || anyNA(index) || anyDuplicated(index) ||
          any(context$times[index] >= context$treatment_time)) {
      stop(paste(
        name, "must contain unique observed strictly pre-treatment periods"
      ))
    }
    context$times[index]
  }
  for (field in context$layout$periods) {
    cfg[[field]] <- check(cfg[[field]], field)
  }
  key <- context$layout$special
  for (i in seq_along(cfg[[key]])) {
    special <- cfg[[key]][[i]]
    if (length(special) != 3) {
      stop("Each special predictor must have three entries")
    }
    cfg[[key]][[i]][[2]] <- check(special[[2]], key)
  }
  cfg
}

.sensitivity_fit <- function(panel, cfg, context, configure, summarize) {
  fit_warnings <- character()
  n_donors <- NA_integer_
  output <- tryCatch(withCallingHandlers(
    {
      cfg <- configure(cfg)
      cfg <- .sensitivity_periods(cfg, context)
      dp <- context$layout$prepare(panel, cfg)
      donor_ids <- as.numeric(colnames(dp$Y0plot))
      n_donors <- length(donor_ids)
      if (any(donor_ids %in% context$excluded_donors)) {
        stop("Donor pool contains a declared treated or contaminated donor")
      }
      if (!all(is.finite(c(dp$Y0plot, dp$Y1plot)))) {
        stop("All common trajectory periods require finite outcomes")
      }
      if (!identical(
        as.numeric(rownames(dp$Y0plot)), as.numeric(context$times)
      )) {
        stop("Prepared data changed the common trajectory periods")
      }
      fit <- do.call(synth, c(list(data.prep.obj = dp), context$synth_args))
      optimizer <- if (is.list(fit$rgV.optim)) fit$rgV.optim$out.list
      if (!is.null(optimizer) && !is.null(optimizer$convcode) &&
            any(optimizer$convcode != 0, na.rm = TRUE)) {
        selected <- if (isTRUE(optimizer$convcode[1] == 0)) {
          "converged"
        } else {
          "was not confirmed converged"
        }
        warning(paste(
          "Predictor-weight search included nonconverged candidates;",
          "the selected candidate", selected
        ))
      }
      donor_order <- match(colnames(dp$Y0plot), rownames(fit$solution.w))
      w <- fit$solution.w[donor_order, 1]
      if (!all(is.finite(c(w, unlist(fit$solution.v))))) {
        stop("Estimator returned nonfinite weights")
      }
      synthetic <- as.numeric(dp$Y0plot %*% w)
      observed <- as.numeric(dp$Y1plot)
      gap <- observed - synthetic
      if (!all(is.finite(gap))) {
        stop("Estimator returned a nonfinite trajectory")
      }
      statistics <- summarize(gap, dp$tag$time.optimize.ssr)
      if (!all(is.finite(unlist(statistics)))) {
        stop("Estimator returned nonfinite summary statistics")
      }
      list(
        statistics = statistics, fit = fit, prepared = dp,
        paths = data.frame(
          time = context$times, observed = observed,
          synthetic = synthetic, gap = gap
        )
      )
    },
    warning = function(w) {
      fit_warnings <<- union(fit_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  ), error = identity)
  diagnostics <- list(
    config = cfg, n_donors = n_donors, warnings = fit_warnings
  )
  if (inherits(output, "error")) {
    c(diagnostics, list(
      status = "failed", exception_type = class(output)[1],
      message = conditionMessage(output)
    ))
  } else {
    c(diagnostics, list(
      status = if (length(fit_warnings)) "warning" else "ok"
    ), output)
  }
}

.sensitivity_record <- function(id, metrics, output) {
  paths <- data.frame(
    time = numeric(), observed = numeric(),
    synthetic = numeric(), gap = numeric()
  )
  if (output$status != "failed") {
    metrics[names(output$statistics)] <- output$statistics
    paths <- output$paths
  }
  messages <- output$warnings
  list(
    estimates = data.frame(
      id, metrics, n_donors = output$n_donors, status = output$status,
      exception_type = output$exception_type %||% NA_character_,
      message = output$message %||% NA_character_
    ),
    paths = cbind(id[rep(1L, nrow(paths)), , drop = FALSE], paths),
    warnings = data.frame(
      id[rep(1L, length(messages)), , drop = FALSE], message = messages
    ),
    run = list(
      config = output$config, fit = output$fit, prepared = output$prepared
    )
  )
}

.sensitivity_tables <- function(records) {
  bind <- function(field) {
    table <- do.call(rbind, unname(lapply(records, `[[`, field)))
    rownames(table) <- NULL
    table
  }
  list(
    estimates = bind("estimates"), paths = bind("paths"),
    warnings = bind("warnings")
  )
}
