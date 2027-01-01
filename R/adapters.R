# Independent RF implementations. Models and target levels only use training controls.
forest_fit <- function(z, metadata, training, method, ntree) {
  x <- 2^z
  if (any(!is.finite(x) | x <= 0)) {
    stop("Invalid RF input")
  }
  if (method == "tiger") {
    dep("TIGERr")
    dep("pbapply")
    op <- getOption("pboptions")
    on.exit(options(pboptions = op))
    intensities <- as.data.frame(t(x))
    names(intensities) <- paste0("V", seq_len(ncol(intensities)))
    a <- data.frame(
      id = paste0("s", seq_len(nrow(metadata))),
      kind = ifelse(training, "pool", "test"),
      plate = paste0("p", as.integer(factor(metadata$batch)))
    )
    time_column <- NULL
    if (all(is.finite(metadata$order))) {
      a$time <- metadata$order
      time_column <- "time"
    }
    # Select correlated predictors exclusively from training pools.
    predictor_set <- TIGERr::select_variable(
      intensities[training, , drop = FALSE],
      selectVar_corMethod = "pearson",
      selectVar_minNum = 5,
      selectVar_maxNum = min(10, ncol(intensities) - 1L)
    )
    tab <- cbind(a, intensities)
    out <- TIGERr::run_TIGER(
      tab,
      tab[training, , drop = FALSE],
      "id",
      "kind",
      "plate",
      col_order = time_column,
      selectVar_external = predictor_set,
      parallel.cores = 1,
      ntree = ntree,
      mtry_percent = c(.4, .8),
      nodesize_percent = c(.2, .4)
    )
    if (!identical(out$id, a$id)) {
      stop("TIGER changed sample order")
    }
    u <- t(as.matrix(out[, names(intensities), drop = FALSE]))
    dimnames(u) <- dimnames(x)
    return(log2(u))
  }
  # QC-RFSC models time separately in each batch. SERRF pools batches
  # and uses the remaining features as additional technical predictors.
  dep("randomForest")
  out <- x
  for (i in seq_len(nrow(x))) {
    for (j in if (method == "qcrfsc") {
      split(seq_len(nrow(metadata)), metadata$batch)
    } else {
      list(seq_len(nrow(metadata)))
    }) {
      q <- j[training[j]]
      target <- x[i, q]
      predictors <- data.frame(time = metadata$order)
      if (method == "serrf") {
        predictors$batch <- factor(metadata$batch)
        other <- as.data.frame(t(x[-i, , drop = FALSE]))
        names(other) <- paste0("v", seq_len(ncol(other)))
        predictors <- cbind(predictors, other)
      }
      if (diff(range(target)) == 0) {
        next
      }
      rf <- randomForest::randomForest(
        predictors[q, , drop = FALSE],
        target,
        ntree = ntree,
        nodesize = 3
      )
      expected <- stats::predict(rf, predictors[j, , drop = FALSE])
      out[i, j] <- x[i, j] / expected * stats::median(target)
    }
  }
  log2(out)
}

joint_fit <- function(y, design, columns, method, components, lambda, cutoff) {
  metadata <- design$m[columns, , drop = FALSE]
  y0 <- y
  # Preserve specified biological covariates in the two batch models.
  if (method %in% c("combat", "limma")) {
    model_matrix <- bio_design(design)[
      match(columns, which(design$m$type == "sample")),
      ,
      drop = FALSE
    ]
    batch <- factor(metadata$batch)
    if (method == "combat") {
      if (
        any(vapply(
          split(seq_along(batch), batch),
          function(k) {
            any(apply(y[, k, drop = FALSE], 1, stats::sd) == 0)
          },
          logical(1)
        ))
      ) {
        stop("Constant within-batch feature. Filter explicitly before ComBat")
      }
      y <- sva::ComBat(
        dat = y,
        batch = batch,
        mod = model_matrix,
        par.prior = TRUE,
        prior.plots = FALSE
      )
    } else {
      y <- limma::removeBatchEffect(y, batch = batch, design = model_matrix)
    }
  } else if (method == "waveica") {
    issues <- wave_issues(design, components)
    if (length(issues)) stop(paste(issues, collapse = " / "))
    dep("WaveICA")
    a <- WaveICA::WaveICA(
      t(2^y),
      batch = as.integer(factor(metadata$batch)),
      K = components,
      t = cutoff,
      alpha = 0
    )
    y <- suppressWarnings(log2(t(a$data_wave)))
  } else if (method == "eigenms") {
    grDevices::pdf(NULL, width = 12, height = 12)
    on.exit(grDevices::dev.off())
    info <- data.frame(id = rownames(y), label = rownames(y))
    r <- ProteoMM::eig_norm1(
      m = y,
      treatment = factor(metadata$group),
      prot.info = info
    )
    if (r$h.c > 0) y <- ProteoMM::eig_norm2(r)$norm_m
  } else if (method == "nomis") {
    # Log-scale multiple-standard regression, preserving each analyte's intercept.
    st <- flags(design, "standard")[match(rownames(y), rownames(design$x))]
    s <- t(y[st, , drop = FALSE])
    s <- scale(s, scale = FALSE)
    if (sum(st) < 2 || qr(s)$rank < ncol(s) || nrow(s) <= ncol(s) + 1) {
      stop("Unusable standard matrix")
    }
    y[!st, ] <- t(qr.resid(qr(s), t(y[!st, , drop = FALSE])))
  } else if (method == "ruv_random") {
    ctl <- flags(design, "negative")[match(rownames(y), rownames(design$x))]
    x <- t(y)
    cmat <- scale(x[, ctl, drop = FALSE], scale = FALSE)
    if (sum(ctl) < components || qr(cmat)$rank < components) {
      stop("Not enough independent negative controls")
    }
    # Estimate nuisance factors from negative controls only. The ridge
    # penalty shrinks each feature loading before subtracting its fitted effect.
    sv <- svd(cmat, nu = components, nv = 0)
    w <- sweep(sv$u, 2, sv$d[seq_len(components)], "*")
    coef <- solve(crossprod(w) + diag(lambda, components), crossprod(w, x))
    y <- t(x - w %*% coef)
  } else {
    stop("Unknown joint correction")
  }
  if (!identical(dim(y), dim(y0))) {
    stop("Method changed dimensions")
  }
  if (!is.null(rownames(y)) && !identical(rownames(y), rownames(y0))) {
    stop("Feature order changed")
  }
  if (!is.null(colnames(y)) && !identical(colnames(y), colnames(y0))) {
    stop("Sample order changed")
  }
  dimnames(y) <- dimnames(y0)
  y
}

base_fit <- function(plan, method) {
  if (method == "linear") {
    a <- plan$menu$id == "P5"
    plan$menu$eligible[a] <- TRUE
    plan$menu$align[a] <- FALSE
    return(correct_pipeline(plan, "P5"))
  }
  id <- c(
    raw = "P0",
    align = "P1",
    loess = "P2",
    loess_align = "P3",
    linear_align = "P5"
  )[[method]]
  correct_pipeline(plan, id)
}

fit_one <- function(
  plan,
  method,
  normalization,
  impute,
  ntree,
  components,
  lambda,
  cutoff
) {
  design <- plan$design
  metadata <- design$m
  biological <- metadata$type == "sample"
  is_training <- plan$role == "qc"
  samples <- which(biological)
  training <- which(is_training)
  if (method %in% norm_engines) {
    normalization <- method
    method <- "raw"
  }
  forest <- method %in% c("tiger", "qcrfsc", "serrf")
  combined <- method %in% c("loess_combat", "loess_limma")
  init <- if (combined) {
    "loess"
  } else if (method %in% c("raw", qc_engines) && !forest) {
    method
  } else {
    "raw"
  }
  fit <- base_fit(plan, init)
  if (combined) {
    method <- sub("loess_", "", method)
  }
  mask <- is.na(design$x) & FALSE
  technical <- method %in% c("raw", qc_engines)
  if (method == "waveica2") {
    r <- wave_fit(plan, impute)
    fit$log[, samples] <- if (design$scale == "linear") log2(r$x) else r$x
    fit$supported <- r$supported
    fit$reason <- r$reason
    mask[, samples] <- r$temporary_mask
  } else if (forest || method %in% ext_engines) {
    columns <- engine_columns(plan, method, forest, samples, is_training)
    supported <- engine_features(
      plan,
      fit,
      method,
      forest,
      samples,
      training,
      impute,
      components
    )
    # A complete-data engine may use temporary values for biological
    # samples only. Restore the original mask immediately after fitting.
    y <- fit$log[supported, columns, drop = FALSE]
    missing <- is.na(y)
    # Do not let a missing check control influence selection or fill a QC predictor.
    if (forest && anyNA(y[, !biological[columns], drop = FALSE])) {
      stop(
        "Incomplete validation QC. Restrict to a prespecified complete panel"
      )
    }
    if (anyNA(y)) {
      y[, biological[columns]] <- fill_log(
        y[, biological[columns], drop = FALSE],
        impute,
        plan$seed,
        3L
      )
      mask[supported, columns] <- missing
    }
    corrected <- if (forest) {
      forest_fit(
        y,
        metadata[columns, , drop = FALSE],
        is_training[columns],
        method,
        ntree
      )
    } else {
      joint_fit(y, design, columns, method, components, lambda, cutoff)
    }
    corrected[missing] <- NA_real_
    bad <- rowSums(!is.finite(corrected) & !missing) > 0
    fit$reason[
      !supported & fit$reason == ""
    ] <- "insufficient support or missing input"
    fit$reason[which(supported)[bad]] <- "invalid corrected signal"
    supported[supported] <- !bad
    fit$supported <- supported
    fit$log[supported, columns] <- corrected[!bad, , drop = FALSE]
    if (method == "nomis") {
      st <- flags(design, "standard")
      fit$supported[st] <- FALSE
      fit$reason[st] <- "internal standard"
    }
  }
  if (!any(fit$supported)) {
    stop("No usable analytes")
  }
  if (normalization != "none") {
    normalized <- normalize_fit(
      fit,
      design,
      technical,
      normalization,
      training,
      samples
    )
    fit <- normalized$fit
    technical <- normalized$technical
  }
  # Restore all unsupported cells exactly, including input-scale roundoff.
  fit$log[!fit$supported, ] <- aslog(design)[!fit$supported, , drop = FALSE]
  fit$x <- unlog(fit$log, design)
  fit$x[!fit$supported, ] <- design$x[!fit$supported, , drop = FALSE]
  if (method == "raw" && normalization == "none") {
    fit$x <- design$x
  }
  if (!technical) {
    fit$x[, !biological] <- design$x[, !biological, drop = FALSE]
    fit$log[, !biological] <- aslog(design)[, !biological, drop = FALSE]
  }
  if (
    !identical(is.na(fit$x), is.na(design$x)) ||
      any(is.infinite(fit$x)) ||
      (design$scale == "linear" && any(fit$x <= 0, na.rm = TRUE)) ||
      any(mask[, !biological])
  ) {
    stop("Output validation failed")
  }
  fit$temporary_mask <- mask
  fit$technical <- technical
  fit
}

# Normalize on the linear scale. With no training QC reference, comparisons

# against the biological reference are exploratory and cannot be ranked.
normalize_fit <- function(
  fit,
  design,
  technical,
  normalization,
  training,
  samples
) {
  metadata <- design$m
  columns <- if (technical) seq_len(nrow(metadata)) else samples
  supported <- fit$supported & !flags(design, "standard")
  linear <- 2^fit$log[supported, columns, drop = FALSE]
  if (nrow(linear) < 3L) {
    stop("Need >=3 normalization signals")
  }
  reference <- if (technical && length(training)) {
    match(training, columns)
  } else {
    match(samples, columns)
  }
  if (!length(training) || !technical) {
    technical <- FALSE
  }
  # The quotient median tolerates a minority of changing features. TIC
  # needs a fixed complete panel to avoid conflating absence with dilution.
  if (normalization == "pqn") {
    linear <- linear / rowmed(linear[, reference, drop = FALSE])
    factors <- apply(linear, 2, stats::median, na.rm = TRUE)
  } else {
    if (
      normalization == "tic" &&
        anyNA(linear[, metadata$type[columns] != "reserve", drop = FALSE])
    ) {
      stop("TIC requires a common complete panel")
    }
    factors <- if (normalization == "tic") {
      colSums(linear)
    } else {
      apply(linear, 2, stats::median, na.rm = TRUE)
    }
    factors <- factors / stats::median(factors[reference], na.rm = TRUE)
  }
  factors[
    colSums(is.finite(linear)) < max(3, ceiling(nrow(linear) / 2)) |
      !is.finite(factors) |
      factors <= 0
  ] <- NA_real_
  if (anyNA(factors[metadata$type[columns] != "reserve"])) {
    stop("Unreliable normalization factors")
  }
  fit$factors[columns] <- factors
  good <- is.finite(factors)
  fit$log[supported, columns[good]] <- sweep(
    fit$log[supported, columns[good], drop = FALSE],
    2,
    log2(factors[good]),
    "-"
  )
  fit$supported <- supported
  fit$reason[flags(design, "standard")] <- "internal standard"

  list(fit = fit, technical = technical)
}

# A wavelet fit needs acquisition order. For the remaining engines a stable
# sample order prevents ties from being resolved by the input file layout.
engine_columns <- function(plan, method, forest, samples, is_training) {
  design <- plan$design
  metadata <- design$m
  columns <- if (forest) which(metadata$type != "reserve") else samples
  if (method == "waveica") {
    time <- if ("global_order" %in% names(metadata)) {
      metadata$global_order
    } else {
      metadata$order
    }
    columns <- samples[order(time[samples])]
  } else {
    columns <- columns[order(metadata$id[columns], method = "radix")]
  }
  if (forest && method != "tiger") {
    for (k in design$batches) {
      anchor_order <- sort(metadata$order[k[is_training[k]]])
      if (
        any(range(anchor_order) != range(metadata$order[k])) ||
          max(diff(anchor_order)) > plan$max_gap * diff(range(anchor_order))
      ) {
        stop("QC gap or extrapolation")
      }
    }
  }
  columns
}

# Engine-specific minimums are numerical prerequisites. A feature that
# fails here remains in the master matrix with its original measurements.
engine_features <- function(
  plan,
  fit,
  method,
  forest,
  samples,
  training,
  impute,
  components
) {
  design <- plan$design
  supported <- fit$supported & plan$missingness$features$can_impute
  if (forest) {
    supported <- supported &
      rowSums(is.na(design$x[, training, drop = FALSE])) == 0
  }
  if (impute == "complete") {
    supported <- supported &
      rowSums(is.na(design$x[, samples, drop = FALSE])) == 0
  }
  if (
    method == "nomis" &&
      any(is.na(design$x[flags(design, "standard"), samples, drop = FALSE]))
  ) {
    stop("Incomplete standard")
  }
  if (
    method == "ruv_random" &&
      any(is.na(design$x[flags(design, "negative"), samples, drop = FALSE]))
  ) {
    stop("Incomplete negative control")
  }
  if (method == "nomis" && any(!supported & flags(design, "standard"))) {
    stop("Incomplete or excluded standard")
  }
  if (method == "ruv_random" && any(!supported & flags(design, "negative"))) {
    stop("Incomplete or excluded negative control")
  }
  if (
    sum(supported) <
      switch(method, tiger = 7L, eigenms = 10L, waveica = components + 1L, 2L)
  ) {
    stop("Insufficient eligible analytes")
  }
  supported
}
