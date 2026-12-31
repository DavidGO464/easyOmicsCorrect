# Absolute log errors are measured against a common training reference.
metrics <- function(fit, p, ok) {
  log_values <- fit$log[ok, , drop = FALSE]
  roles <- p$role
  metadata <- p$design$m
  batches <- p$design$batches
  # Center all check injections on the pooled training median per feature.
  # Take medians across checks, then features, giving each batch equal weight.
  target <- rowmed(log_values[, roles == "qc", drop = FALSE])
  errors <- offsets <- trends <- numeric(length(batches))
  slopes <- curvature <- rep(NA_real_, length(batches))
  for (b in seq_along(batches)) {
    batch_rows <- batches[[b]]
    checks <- batch_rows[roles[batch_rows] == "check"]
    residuals <- log_values[, checks, drop = FALSE] - target
    errors[b] <- stats::median(rowmed(abs(residuals)), na.rm = TRUE)
    offsets[b] <- stats::median(abs(rowmed(residuals)), na.rm = TRUE)
    trends[b] <- NA_real_
    if (p$design$ordered && length(checks) >= 3) {
      residuals <- residuals[, order(metadata$order[checks]), drop = FALSE]
      time <- sort(metadata$order[checks])
      position <- (time - time[1]) / diff(range(time))
      first <- residuals[, 1L]
      last <- residuals[, ncol(residuals)]
      slopes[b] <- stats::median(abs(last - first), na.rm = TRUE)
      deviations <- abs(residuals - first - outer(last - first, position))
      curvature[b] <- stats::median(
        rowmed(deviations[, 2:(ncol(residuals) - 1), drop = FALSE]),
        na.rm = TRUE
      )
      trends[b] <- stats::median(
        apply(residuals, 1L, function(x) {
          if (all(is.finite(x))) diff(range(x)) else NA_real_
        }),
        na.rm = TRUE
      )
    }
  }
  # RSD is defined on the linear scale, even when scoring uses log2 errors.
  cv <- function(subset) {
    if (sum(subset) < 2L) {
      return(NA_real_)
    }
    intensities <- 2^log_values[, subset, drop = FALSE]
    stats::median(
      apply(intensities, 1L, stats::sd, na.rm = TRUE) /
        rowMeans(intensities, na.rm = TRUE),
      na.rm = TRUE
    )
  }
  list(
    batch = errors,
    values = c(
      error = mean(errors),
      se = stats::sd(errors) / sqrt(length(batches)),
      offset = mean(offsets),
      check_range = if (all(is.finite(trends))) mean(trends) else NA_real_,
      end_change = mean(slopes),
      curvature = mean(curvature),
      check_rsd = cv(roles == "check"),
      train_rsd = cv(roles == "qc")
    )
  )
}

compare_pipelines <- function(plan) {
  stopifnot(inherits(plan, "eoc_plan"))
  design <- plan$design
  role <- plan$role
  menu <- plan$menu
  ids <- menu$id[menu$eligible]
  run <- engine(plan)
  fits <- lapply(ids, function(id) {
    tryCatch(run(id), error = function(e) conditionMessage(e))
  })
  names(fits) <- ids
  failed <- vapply(fits, is.character, logical(1))
  failures <- unlist(fits[failed])
  fits <- fits[!failed]
  ids <- names(fits)
  checks <- role == "check"
  batches <- design$batches
  support <- lapply(fits, function(z) z$supported)
  available <- observable_features(plan)
  coverage <- vapply(support, function(v) mean(v & available), numeric(1))
  usable <- coverage >= plan$coverage &
    vapply(
      fits,
      function(f) {
        all(is.finite(f$factors[role != "reserve"]))
      },
      logical(1)
    )
  common <- Reduce("&", support[usable], init = available)
  status <- if (!design$known || !any(checks) || anyNA(design$pools)) {
    "insufficient QC evidence"
  } else if (length(batches) < 2L) {
    "single batch: no independent batch SE"
  } else if (!design$bridge) {
    "QC pools differ across batches"
  } else if (design$confounding == "aliased") {
    "group and batch aliased"
  } else if (mean(common) < plan$coverage) {
    "insufficient common coverage"
  } else if (sum(usable) < 2L) {
    "no supported alternative"
  } else {
    "ranked"
  }
  scores <- data.frame(
    id = ids,
    coverage = unname(coverage),
    usable = unname(usable),
    error = NA_real_,
    se = NA_real_,
    offset = NA_real_,
    check_range = NA_real_,
    end_change = NA_real_,
    curvature = NA_real_,
    check_rsd = NA_real_,
    train_rsd = NA_real_,
    own_error = NA_real_,
    shortlist = FALSE,
    pareto = FALSE
  )
  by_batch <- matrix(
    NA_real_,
    length(ids),
    length(batches),
    dimnames = list(ids, names(batches))
  )
  selected <- NA_character_
  if (design$bridge && any(checks) && any(available)) {
    for (j in seq_along(ids)) {
      own <- available & support[[j]]
      if (!any(own)) {
        next
      }
      a <- metrics(fits[[j]], plan, own)
      scores$own_error[j] <- a$values["error"]
      if (!usable[j] || !any(common)) {
        next
      }
      common_metrics <- if (identical(own, common)) {
        a
      } else {
        metrics(fits[[j]], plan, common)
      }
      scores[j, names(common_metrics$values)] <- as.list(common_metrics$values)
      by_batch[j, ] <- common_metrics$batch
    }
  }
  if (status == "ranked") {
    best <- which.min(scores$error)
    scores$shortlist <- scores$usable &
      scores$error <= scores$error[best] + scores$se[best]
    workflows <- menu[match(ids, menu$id), ]
    stages <- (workflows$drift != "none") + workflows$align + workflows$pqn
    cost <- match(workflows$drift, c("none", "linear", "loess"))
    selected <- ids[order(!scores$shortlist, stages, cost, ids)[1]]
    # A point is dominated only if a competitor improves at least one
    # objective without worsening the other (error and absolute offset).
    for (j in which(usable)) {
      a <- scores$error[usable]
      b <- scores$offset[usable]
      scores$pareto[j] <- !any(
        a <= scores$error[j] &
          b <= scores$offset[j] &
          (a < scores$error[j] | b < scores$offset[j])
      )
    }
  }
  if (identical(selected, "P4")) {
    selected <- NA_character_
    status <- "P4 requires review of global biological shifts"
  }
  structure(
    list(
      plan = plan,
      scores = scores,
      selected = selected,
      status = status,
      by_batch = by_batch,
      common = common,
      failures = failures,
      fits = fits,
      wave = wave_runs(plan)
    ),
    class = "eoc_result"
  )
}

select_pipeline <- function(result, id = NULL, reason = NULL) {
  if (is.null(id)) {
    return(result$selected)
  }
  if (
    length(id) != 1 ||
      !id %in% names(result$fits) ||
      !is.character(reason) ||
      length(reason) != 1 ||
      is.na(reason) ||
      !nzchar(trimws(reason))
  ) {
    stop("Choose a fitted pipeline and give an override reason")
  }
  id
}

print.eoc_result <- function(x, ...) {
  cat("Technical comparison:", x$status, " | Selected:", x$selected, "\n")
  print(x$scores, digits = 4, row.names = FALSE)
  if (length(x$failures)) {
    print(x$failures)
  }
  if (!is.null(x$wave)) {
    print(x$wave$summary, row.names = FALSE)
  }
  invisible(x)
}

plot.eoc_result <- function(x, ...) {
  a <- x$scores[is.finite(x$scores$error), , drop = FALSE]
  if (!nrow(a)) {
    graphics::plot.new()
    graphics::title(main = x$status)
    return(invisible(x))
  }
  graphics::plot(
    a$error,
    a$offset,
    pch = 19,
    col = ifelse(a$pareto, "#00796B", "#64748B"),
    xlab = "Held-out QC error (log2)",
    ylab = "Absolute offset (log2)",
    xlim = c(0, max(0.01, 1.2 * a$error)),
    ylim = c(0, max(0.01, 1.15 * a$offset)),
    main = "Technical trade-offs | lower is better",
    ...
  )
  graphics::text(a$error, a$offset, labels = a$id, pos = 4, cex = .8)
  invisible(x)
}
