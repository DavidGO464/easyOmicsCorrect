export_suite <- function(result, path, id = NULL, reason = NULL) {
  if (!inherits(result, "eoc_suite")) {
    stop("Supply a run_suite result")
  }
  if (is.null(id)) {
    id <- result$selected
  } else if (
    is.null(reason) ||
      length(reason) != 1 ||
      is.na(reason) ||
      !nzchar(trimws(reason))
  ) {
    stop("Record the reason for manual selection")
  }
  if (length(id) != 1 || is.na(id) || !id %in% names(result$fits)) {
    stop("Select a fitted method explicitly")
  }
  if (file.exists(path) || !dir.create(path, recursive = TRUE)) {
    stop("Use a new private directory")
  }
  file <- function(n) file.path(path, n)
  p <- result$plan
  d <- p$design
  f <- result$fits[[id]]
  b <- d$m$type == "sample"
  write_audit(result, file)
  saveRDS(list(design = d, args = result$args, id = id), file("inputs.rds"))
  saveRDS(f, file("fit.rds"))
  write_biological(d, f, id, file)
  utils::write.csv(
    f$temporary_mask[, b, drop = FALSE],
    file("temporary-mask.csv")
  )
  utils::write.csv(
    data.frame(
      feature = rownames(d$x),
      supported = f$supported,
      reason = f$reason,
      native_common = result$common,
      shared = result$panel
    ),
    file("features.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(d$m, role = p$role, factor = f$factors),
    file("samples.csv"),
    row.names = FALSE
  )
  utils::write.csv(result$scores, file("scores.csv"), row.names = FALSE)
  utils::write.csv(result$menu, file("menu.csv"), row.names = FALSE)
  utils::write.csv(result$by_batch, file("by-batch.csv"))
  if (!is.null(result$tuning)) {
    utils::write.csv(result$tuning, file("tuning.csv"), row.names = FALSE)
  }
  writeLines(
    c(
      paste("QC choice", result$qc_choice),
      paste("Selected", result$selected),
      paste("Decision", result$status),
      paste("Exported", id, reason),
      paste("Scale", d$scale),
      paste("History", d$history),
      "Biological matrix includes unchanged unsupported rows. Inspect features.csv.",
      "TIGERr uses external worker RNG. Its output may vary. fit.rds is authoritative.",
      utils::capture.output(print(result$notes), utils::sessionInfo())
    ),
    file("record.txt")
  )
  writeLines(
    c(
      "library(easyOmicsCorrect)",
      "a <- readRDS('inputs.rds')",
      "r <- do.call(run_suite,c(list(design=a$design),a$args))",
      "stopifnot(a$id %in% names(r$fits))",
      "ok <- all.equal(r$fits[[a$id]]$x,readRDS('fit.rds')$x)",
      "if(!isTRUE(ok)) warning(paste(ok,collapse=' '))",
      "print(r)"
    ),
    file("replay.R")
  )
  sums <- tools::md5sum(list.files(path, full.names = TRUE))
  utils::write.csv(
    data.frame(path = basename(names(sums)), md5 = unname(sums)),
    file("checksums.csv"),
    row.names = FALSE
  )
  invisible(id)
}

launch_app <- function(...) {
  dep("shiny")
  shiny::runApp(
    system.file("app", package = "easyOmicsCorrect", mustWork = TRUE),
    ...
  )
}

support_summary <- function(d, f, id) {
  n <- nrow(f$x)
  ok <- f$supported
  stopifnot(is.logical(ok), length(ok) == n, !anyNA(ok),
            identical(dimnames(f$x), dimnames(d$x)))
  data.frame(method = id, scale = d$scale, biological_samples = sum(d$m$type == "sample"),
             total = n, supported = sum(ok), unsupported = sum(!ok),
             coverage = sum(ok) / n, stringsAsFactors = FALSE)
}

write_biological <- function(d, f, id, file) {
  summary <- support_summary(d, f, id)
  x <- f$x[, d$m$type == "sample", drop = FALSE]
  ok <- f$supported
  utils::write.csv(x, file("biological.csv"))
  utils::write.csv(x[ok, , drop = FALSE], file("biological_supported.csv"))
  utils::write.csv(x[!ok, , drop = FALSE], file("biological_unsupported.csv"))
  utils::write.csv(summary, file("correction_summary.csv"), row.names = FALSE)
  cov <- covariate_report(d)
  if (!is.null(cov)) {
    utils::write.csv(cov, file("covariates.csv"), row.names = FALSE)
    utils::write.csv(as.data.frame(batch_diagnostics(d)), file("batch_model.csv"),
                     row.names = FALSE)
  }
  note <- sprintf("%s: %d of %d features supported (%.1f%%); %d unchanged unsupported rows.",
                  id, summary$supported, summary$total, 100 * summary$coverage,
                  summary$unsupported)
  writeLines(c(note, paste("Working scale:", d$scale),
    "biological.csv contains all rows, including original unsupported measurements.",
    "biological_supported.csv contains only rows supported by this fit.",
    "biological_unsupported.csv contains the remaining rows. See features.csv for reasons.",
    "Support does not imply improvement, complete data or removal of standards.",
    "For raw, supported rows are reference measurements without correction.",
    "Review missing values, sample factors and annotations before analysis.",
    "Covariate files, when present, describe the proposed batch model only."),
    file("README_EXPORT.txt"))
  if (summary$unsupported > 0)
    message(note, " Review features.csv before using biological.csv.")
}
