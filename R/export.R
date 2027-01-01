export_pipeline <- function(result, path, id = NULL, reason = NULL) {
  choice <- select_pipeline(result, id, reason)
  if (is.na(choice)) {
    stop(
      "No automatic choice. Specify a fitted ID and reason for manual export."
    )
  }
  if (
    dir.exists(path) && length(list.files(path, all.files = TRUE, no.. = TRUE))
  ) {
    stop("Choose a new or empty directory")
  }
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  file <- function(n) file.path(path, n)
  p <- result$plan
  f <- result$fits[[choice]]
  write_audit(result, file)
  write_biological(p$design, f, choice, file)
  saveRDS(p, file("plan.rds"))
  saveRDS(f$x, file("corrected.rds"))
  utils::write.csv(f$x, file("corrected.csv"))
  utils::write.csv(result$scores, file("comparison.csv"), row.names = FALSE)
  utils::write.csv(p$menu, file("menu.csv"), row.names = FALSE)
  utils::write.csv(result$by_batch, file("batch-error.csv"))
  utils::write.csv(
    data.frame(p$design$m, role = p$role, pqn_factor = f$factors),
    file("samples.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(
      feature = rownames(f$x),
      supported = f$supported,
      reason = f$reason,
      common = result$common
    ),
    file("features.csv"),
    row.names = FALSE
  )
  labels <- p$design$annotations[["class"]]
  if (!is.null(labels)) {
    freq <- table(
      class = labels,
      supported = f$supported,
      common = result$common,
      useNA = "ifany"
    )
    utils::write.csv(
      as.data.frame(freq),
      file("class-coverage.csv"),
      row.names = FALSE
    )
  }
  writeLines(
    c(
      paste("Objective", p$design$objective),
      paste("Confounding", p$design$confounding),
      paste("Minimum coverage", p$coverage),
      paste("LOESS span", p$span),
      paste("Max gap", p$max_gap),
      paste("Automatic choice", result$selected),
      paste("Choice", choice),
      paste("Rule", result$status),
      paste("Override", reason),
      paste("History", p$design$history),
      paste("Scale", p$design$scale),
      paste("Seed", p$seed),
      paste("Failures", names(result$failures), result$failures),
      utils::capture.output(utils::sessionInfo())
    ),
    file("run.txt")
  )
  writeLines(
    c(
      "library(easyOmicsCorrect)",
      "p <- readRDS('plan.rds')",
      "r <- compare_pipelines(p)",
      sprintf("z <- r$fits[['%s']]$x", choice),
      "stopifnot(isTRUE(all.equal(z,readRDS('corrected.rds'))))",
      sprintf(
        "stopifnot(identical(r$selected, %s))",
        if (is.na(result$selected)) {
          "NA_character_"
        } else {
          shQuote(result$selected, type = "sh")
        }
      ),
      "print(r)"
    ),
    file("replay.R")
  )
  grDevices::pdf(file("comparison.pdf"), width = 7, height = 5)
  tryCatch(graphics::plot(result), finally = grDevices::dev.off())
  sums <- tools::md5sum(list.files(path, full.names = TRUE))
  utils::write.csv(
    data.frame(name = basename(names(sums)), md5 = unname(sums)),
    file("checksums.csv"),
    row.names = FALSE
  )
  invisible(choice)
}

write_audit <- function(result, file) {
  filters <- result$plan$design$filter_log
  for (i in seq_along(filters)) {
    utils::write.csv(
      filters[[i]],
      file(sprintf("prefilter-%02d.csv", i)),
      row.names = FALSE
    )
  }
  a <- result$plan$missingness
  if (!is.null(a)) {
    for (n in c("features", "samples", "by_batch", "by_group")) {
      if (!is.null(a[[n]])) {
        utils::write.csv(
          a[[n]],
          file(paste0("missing-", n, ".csv")),
          row.names = FALSE
        )
      }
    }
    writeLines(
      c(
        paste("Rule", a$rule),
        paste("Maximum missing fraction", a$max_missing),
        paste("Minimum observed", a$min_observed),
        "Native P0-P5 use observed data. Screening does not filter their inputs."
      ),
      file("missing-policy.txt")
    )
  }
  if (!is.null(result$wave)) {
    utils::write.csv(
      result$wave$summary,
      file("exploratory-waveica.csv"),
      row.names = FALSE
    )
  }
}
