run_suite <- function(
  design,
  methods = c("raw", "align", "linear", "loess", "loess_align"),
  normalizations = "none",
  imputation = "complete",
  max_missing = .20,
  rule = "overall",
  seed = 31L,
  span = .8,
  tune = FALSE,
  coverage = .90,
  ntree = 300L,
  components = 3L,
  lambda = 1,
  cutoff = .1,
  limit = 50L,
  bootstrap = 200L,
  selection = c("native", "qc_adaptive"),
  global_shift = c("unknown", "plausible", "unlikely")
) {
  global_shift <- match.arg(global_shift)
  selection <- match.arg(selection)
  stopifnot(
    length(imputation) == 1,
    imputation %in% c("complete", fill_methods),
    scalar_num(ntree, 10, 10000, TRUE),
    scalar_num(components, 2, 100, TRUE),
    scalar_num(lambda, 1e-10, Inf),
    scalar_num(cutoff, 0, 1),
    scalar_num(bootstrap, 0, 1e5, TRUE)
  )
  check_suite_input(design)
  candidates <- plan_suite(
    design,
    methods,
    normalizations,
    limit,
    seed,
    tune,
    span,
    coverage,
    max_missing,
    rule,
    imputation,
    components,
    cutoff
  )
  span <- candidates$plan$span
  fitted <- fit_suite(
    candidates$plan,
    candidates$menu,
    seed,
    imputation,
    ntree,
    components,
    lambda,
    cutoff
  )
  support <- suite_support(candidates$plan, fitted$fits, selection, coverage)
  evaluation <- score_suite(candidates$plan, fitted$fits, support, coverage)
  scores <- batch_intervals(
    evaluation$scores,
    evaluation$by_batch,
    support$candidates,
    bootstrap,
    seed
  )
  decision <- choose_suite(
    candidates$plan,
    fitted$menu,
    support,
    scores,
    coverage,
    selection,
    global_shift
  )

  # Record the effective span, including an inner-validation choice, for replay.
  args <- list(
    methods = methods,
    normalizations = normalizations,
    imputation = imputation,
    max_missing = max_missing,
    rule = rule,
    seed = seed,
    span = span,
    tune = tune,
    coverage = coverage,
    ntree = ntree,
    components = components,
    lambda = lambda,
    cutoff = cutoff,
    limit = limit,
    bootstrap = bootstrap,
    selection = selection,
    global_shift = global_shift
  )
  structure(
    list(
      plan = candidates$plan,
      menu = fitted$menu,
      fits = fitted$fits,
      notes = fitted$notes,
      scores = decision$scores,
      selected = decision$selected,
      qc_choice = decision$qc_choice,
      status = decision$status,
      tuning = candidates$tuning,
      common = support$common,
      panel = support$panel,
      by_batch = evaluation$by_batch,
      args = args
    ),
    class = "eoc_suite"
  )
}


check_suite_input <- function(design) {
  metadata <- design$m
  if (!is.null(design$lipid_source)) {
    original <- design$lipid_source$snapshot$x[
      rownames(design$x),
      colnames(design$x),
      drop = FALSE
    ]
    if (design$scale == "linear" && design$mapping$zeros == "missing") {
      original[which(original == 0)] <- NA_real_
    }
    storage.mode(original) <- "double"
    if (!identical(design$x, original)) {
      stop("Lipid measurements changed since import. Use the original assay")
    }
  }
  if (!any(metadata$type == "sample")) {
    stop("Need biological samples")
  }
  if ("imputation" %in% design$prior && any(metadata$type == "qc")) {
    stop("Use original QC measurements before imputation")
  }
  invisible(NULL)
}

# Tune before fitting. The outer check controls never choose the span.
plan_suite <- function(
  design,
  methods,
  normalizations,
  limit,
  seed,
  tune,
  span,
  coverage,
  max_missing,
  rule,
  imputation,
  components,
  cutoff
) {
  menu <- generate_pipelines(
    design,
    methods,
    normalizations,
    limit,
    seed = seed
  )
  tuning <- NULL
  if (tune && any(menu$eligible & grepl("loess", menu$method))) {
    tuning <- tune_loess(design, seed = seed)
    span <- tuning$span[tuning$selected]
  }
  wave_method <- if (any(menu$method == "waveica2")) imputation else NULL
  plan <- plan_pipelines(
    design,
    seed = seed,
    span = span,
    coverage = coverage,
    max_missing = max_missing,
    missing_rule = rule,
    waveica = wave_method,
    components = components,
    cutoff = cutoff
  )
  if (!is.null(wave_method) && !plan$wave$menu$eligible) {
    wave_rows <- menu$method == "waveica2"
    menu$reason[wave_rows] <- plan$wave$menu$reason
    menu$eligible[wave_rows] <- FALSE
  }
  list(menu = menu, plan = plan, tuning = tuning)
}

# Isolate warnings and failures so one optional engine cannot invalidate its peers.
fit_suite <- function(
  plan,
  menu,
  seed,
  imputation,
  ntree,
  components,
  lambda,
  cutoff
) {
  menu$state <- "ineligible"
  menu$seconds <- NA_real_
  fits <- list()
  notes <- list()
  for (i in which(menu$eligible)) {
    id <- menu$id[i]
    start <- proc.time()[3]
    warnings_seen <- character()
    fit <- tryCatch(
      withCallingHandlers(
        with_seed(seed, {
          output <- utils::capture.output(
            answer <- fit_one(
              plan,
              menu$method[i],
              menu$normalization[i],
              imputation,
              ntree,
              components,
              lambda,
              cutoff
            )
          )
          answer
        }),
        warning = function(w) {
          warnings_seen <<- c(warnings_seen, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) conditionMessage(e)
    )
    notes[[id]] <- unique(warnings_seen)
    menu$seconds[i] <- unname(proc.time()[3] - start)
    if (is.character(fit)) {
      menu$state[i] <- "failed"
      menu$reason[i] <- fit
      next
    }
    menu$state[i] <- "fitted"
    fits[[id]] <- fit
  }
  if (is.null(fits$raw)) {
    stop("Raw reference unavailable")
  }
  list(menu = menu, fits = fits, notes = notes)
}

# Require at least three observed training controls and one independent check

# in every batch for each feature. Never count missing or reserved values.
observable_features <- function(plan) {
  design <- plan$design
  training <- plan$role == "qc"
  checks <- plan$role == "check"
  possible <- rep(design$known && any(checks), nrow(design$x))
  for (batch in design$batches) {
    possible <- possible &
      rowSums(is.finite(design$x[, batch[training[batch]], drop = FALSE])) >=
        3 &
      rowSums(is.finite(design$x[, batch[checks[batch]], drop = FALSE])) >= 1
  }
  possible
}

# The selector and the descriptive panel have different eligibility criteria.

# Intersect feature support separately, so adding an exploratory correction

# cannot change the features used to select a native method.
suite_support <- function(plan, fits, selection, coverage) {
  design <- plan$design
  ids <- names(fits)
  possible <- observable_features(plan)
  technical <- vapply(fits, function(fit) fit$technical, logical(1))
  supported <- vapply(fits, function(fit) mean(fit$supported), numeric(1))
  qc_coverage <- vapply(
    fits,
    function(fit) {
      if (fit$technical) mean(fit$supported & possible) else NA_real_
    },
    numeric(1)
  )
  # Only predeclared native methods participate in automatic choice.
  native <- ids %in%
    c(
      "raw",
      "align",
      "linear",
      "loess",
      "linear_align",
      "loess_align",
      "loess_align+pqn"
    )
  if (selection == "qc_adaptive") {
    # Explicit assumption of dilution, opt-in methods only. No biological endpoints.
    if (!isTRUE(design$dilution) || "normalization" %in% design$prior) {
      stop(
        "Adaptive normalization needs unnormalized data and a plausible dilution effect"
      )
    }
    targets <- !flags(design, "standard") & !flags(design, "negative")
    if (sum(targets) < 3L) {
      stop("Adaptive selection requires at least three non-control features")
    }
    native <- sub("[+].*$", "", ids) %in%
      c(
        "raw",
        "align",
        "linear",
        "loess",
        "linear_align",
        "loess_align",
        norm_engines
      )
    admissible <- function(i) {
      mean(fits[[i]]$supported[targets] & possible[targets])
    }
    qc_coverage[technical] <- vapply(which(technical), admissible, numeric(1))
  } else {
    targets <- rep(TRUE, nrow(design$x))
  }
  selector <- native & technical & qc_coverage >= coverage
  intersect_rows <- function(keep) {
    Reduce(
      "&",
      lapply(fits[keep], function(fit) fit$supported),
      init = possible & targets
    )
  }
  common <- intersect_rows(selector)
  candidates <- technical & qc_coverage >= coverage
  panel <- intersect_rows(candidates)
  list(
    common = common,
    panel = panel,
    selector = selector,
    targets = targets,
    candidates = candidates,
    supported = supported,
    qc_coverage = qc_coverage
  )
}


score_suite <- function(plan, fits, support, coverage) {
  ids <- names(fits)
  design <- plan$design
  common <- support$common
  panel <- support$panel
  panel_usable <- any(panel) && mean(panel[support$targets]) >= coverage
  scores <- data.frame(
    id = ids,
    support = support$supported,
    qc_coverage = support$qc_coverage,
    selector = support$selector,
    qc_error = NA_real_,
    se = NA_real_,
    qc_rsd = NA_real_,
    shared_error = NA_real_,
    delta_lo = NA_real_,
    delta_hi = NA_real_,
    offset = NA_real_,
    drift_range = NA_real_,
    shortlist = FALSE,
    temporary = vapply(fits, function(fit) sum(fit$temporary_mask), numeric(1)),
    row.names = NULL
  )
  by_batch <- matrix(
    NA_real_,
    length(ids),
    length(design$batches),
    dimnames = list(ids, names(design$batches))
  )
  if (design$bridge && any(plan$role == "check")) {
    for (i in which(support$candidates)) {
      if (support$selector[i] && any(common)) {
        values <- metrics(fits[[i]], plan, common)$values
        scores[i, c("qc_error", "se")] <- values[c("error", "se")]
      }
      if (panel_usable) {
        diagnostics <- metrics(fits[[i]], plan, panel)
        by_batch[i, ] <- diagnostics$batch
        scores[i, c("shared_error", "qc_rsd", "offset", "drift_range")] <-
          diagnostics$values[c("error", "check_rsd", "offset", "check_range")]
      }
    }
  }
  list(scores = scores, by_batch = by_batch)
}

# Resample batches in pairs with the raw reference. The intervals describe

# uncertainty in the change in error and never enter the selection rule.
batch_intervals <- function(scores, by_batch, candidates, bootstrap, seed) {
  if (
    bootstrap > 0 && ncol(by_batch) > 1L && all(is.finite(by_batch["raw", ]))
  ) {
    draws <- with_seed(
      seed,
      matrix(
        sample.int(ncol(by_batch), ncol(by_batch) * bootstrap, replace = TRUE),
        ncol = bootstrap
      )
    )
    for (i in which(candidates)) {
      difference <- by_batch[i, ] - by_batch["raw", ]
      scores[i, c("delta_lo", "delta_hi")] <- stats::quantile(
        colMeans(matrix(difference[draws], ncol = bootstrap)),
        c(.025, .975)
      )
    }
  }
  scores
}


choose_suite <- function(
  plan,
  menu,
  support,
  scores,
  coverage,
  selection,
  global_shift
) {
  design <- plan$design
  common <- support$common
  ids <- scores$id
  selector <- support$selector
  status <- if (!design$known || !design$bridge || !any(plan$role == "check")) {
    "insufficient independent QC evidence"
  } else if (length(design$batches) < 2L) {
    "single batch"
  } else if (design$confounding == "aliased") {
    "confounded design"
  } else if (
    mean(common[support$targets]) < coverage ||
      sum(selector) < 2L ||
      !isTRUE(selector["raw"]) ||
      (selection == "qc_adaptive" && sum(common) < 3L)
  ) {
    "insufficient common support or alternatives"
  } else {
    "ranked"
  }
  selected <- NA_character_
  if (status == "ranked") {
    # Prefer the simplest candidate within one batch-based SE of the minimum.
    best <- which.min(scores$qc_error)
    scores$shortlist <- selector &
      scores$qc_error <= scores$qc_error[best] + scores$se[best]
    preference <- c(
      "raw",
      "align",
      "linear",
      "loess",
      "linear_align",
      "loess_align",
      "loess_align+pqn"
    )
    if (selection == "qc_adaptive") {
      base <- preference[1:6]
      preference <- c(
        base,
        unlist(lapply(norm_engines, function(n) {
          c(n, paste(base[-1], n, sep = "+"))
        }))
      )
    }
    selected <- preference[preference %in% ids[scores$shortlist]][1L]
  }
  # Keep the technical preference even if a biological shift requires review.
  qc_choice <- selected
  if (!is.na(selected) && global_shift != "unlikely") {
    choice <- menu[menu$id == selected, , drop = FALSE]
    if (choice$normalization != "none" || choice$method %in% norm_engines) {
      status <- "normalization requires review of global biological shifts"
      selected <- NA_character_
    }
  }
  list(
    scores = scores,
    selected = selected,
    qc_choice = qc_choice,
    status = status
  )
}


print.eoc_suite <- function(x, ...) {
  cat("QC choice:", x$qc_choice, "|", x$status, "| selected:", x$selected, "\n")
  print(x$scores, digits = 4, row.names = FALSE)
  if (any(x$menu$state != "fitted")) {
    print(x$menu[x$menu$state != "fitted", c("id", "reason")])
  }
  invisible(x)
}

# Secondary rankings never alter the technical decision.
rank_suite <- function(
  result,
  metric = c("cv", "distance_pca", "r2_diff"),
  ids = names(result$fits)
) {
  metric <- match.arg(metric)
  design <- result$plan$design
  biological <- design$m$type == "sample"
  stopifnot(length(ids) > 0, all(ids %in% names(result$fits)))
  group <- factor(design$m$group[biological])
  batch <- factor(design$m$batch[biological])
  keep <- Reduce("&", lapply(result$fits[ids], function(fit) fit$supported)) &
    rowSums(is.na(design$x[, biological, drop = FALSE])) == 0 &
    !flags(design, "standard")
  if (sum(keep) < 2L) {
    stop("Insufficient common complete features")
  }
  if (metric != "cv" && (anyNA(batch) || nlevels(batch) < 2)) {
    stop("Need batch labels")
  }
  if (
    metric != "distance_pca" &&
      (anyNA(group) || nlevels(group) < 2 || min(table(group)) < 2)
  ) {
    stop("Need replicated groups")
  }
  if (metric == "r2_diff" && design$confounding == "aliased") {
    stop("Cannot separate group and batch")
  }
  raw <- result$fits$raw$log[keep, biological, drop = FALSE]
  ratio <- function(y) {
    tryCatch(
      {
        fit <- suppressMessages(lme4::lmer(
          y ~ group + (1 | batch),
          data = data.frame(y, group, batch)
        ))
        fixed_variance <- stats::var(as.numeric(stats::predict(
          fit,
          re.form = NA
        )))
        fixed_variance / (fixed_variance + as.numeric(lme4::VarCorr(fit)$batch))
      },
      error = function(e) NA_real_
    )
  }
  if (metric == "r2_diff") {
    dep("lme4")
    high <- rowmed(raw) >= stats::median(rowmed(raw))
    ref <- apply(raw[high, , drop = FALSE], 1, ratio)
  }
  calc <- function(id) {
    y <- result$fits[[id]]$log[keep, biological, drop = FALSE]
    if (metric == "cv") {
      return(apply(2^y, 1, function(a) {
        stats::median(vapply(
          split(a, group),
          function(g) stats::sd(g) / mean(g),
          numeric(1)
        ))
      }))
    }
    if (metric == "distance_pca") {
      pcs <- stats::prcomp(t(y), rank. = 2)$x[, 1:2, drop = FALSE]
      return(as.numeric(stats::dist(
        rowsum(pcs, batch) / as.numeric(table(batch))
      )))
    }
    apply(y[high, , drop = FALSE], 1, ratio) - ref
  }
  diagnostics <- do.call(cbind, lapply(ids, calc))
  finite_units <- rowSums(!is.finite(diagnostics)) == 0L
  if (!any(finite_units)) {
    stop("No common finite comparison")
  }
  values <- apply(diagnostics[finite_units, , drop = FALSE], 2, stats::median)
  data.frame(
    id = ids,
    metric = metric,
    value = values,
    rank = rank(if (metric == "r2_diff") -values else values),
    common_features = sum(keep),
    finite_units = sum(finite_units),
    row.names = NULL
  )
}
