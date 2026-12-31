# Local multivariate Gaussian EM followed by conditional means, or predictive mean matching.
local_fill <- function(z, method) {
  dep(if (method == "EM") "norm" else "mice")
  u <- z
  for (i in which(rowSums(is.na(z)) > 0)) {
    y <- z[i, ]
    obs <- is.finite(y)
    if (sum(obs) < 5L || stats::sd(y[obs]) == 0) {
      stop("Insufficient target variation")
    }
    r <- suppressWarnings(stats::cor(t(z), y, use = "pairwise.complete.obs")[,
      1
    ])
    r[i] <- NA_real_
    ix <- utils::head(order(-abs(r), na.last = NA), min(5L, sum(obs) - 3L))
    if (!length(ix)) {
      stop("No usable predictor")
    }
    x <- t(z[ix, , drop = FALSE])
    if (method == "PMM") {
      for (j in seq_len(ncol(x))) {
        x[is.na(x[, j]), j] <- stats::median(x[, j], na.rm = TRUE)
      }
      u[i, !obs] <- mice::mice.impute.pmm(y, obs, x, donors = min(5L, sum(obs)))
    } else {
      mat <- cbind(y, x)
      s <- norm::prelim.norm(mat)
      theta <- norm::em.norm(s, showits = FALSE)
      par <- norm::getparam.norm(s, theta)
      for (j in which(!obs)) {
        k <- which(is.finite(mat[j, ]))
        u[i, j] <- par$mu[1] +
          if (!length(k)) {
            0
          } else {
            sum(
              par$sigma[1, k] *
                solve(par$sigma[k, k, drop = FALSE], mat[j, k] - par$mu[k])
            )
          }
      }
    }
  }
  u
}

aslog <- function(d) if (d$scale == "linear") log2(d$x) else d$x

unlog <- function(y, d) if (d$scale == "linear") 2^y else y

prepare_analysis <- function(
  result,
  target = c("PCA", "limma", "PLS-DA", "custom"),
  transformation = "log2",
  imputation = "none",
  scaling = NULL,
  id = NULL,
  incomplete = "error",
  lambda = 1,
  max_missing = .2,
  seed = 31L,
  allow_adjusted = FALSE
) {
  target <- match.arg(target)
  if (is.null(scaling)) {
    scaling <- if (target %in% c("PCA", "PLS-DA")) "center" else "none"
  }
  stopifnot(
    scaling %in% c("none", "center", "auto", "pareto", "range", "power"),
    transformation %in% c("linear", "log2", "log10", "glog", "original"),
    imputation %in% c("none", fill_methods),
    incomplete %in% c("error", "drop"),
    scalar_num(lambda, .Machine$double.eps, Inf)
  )
  if (target == "limma" && (scaling != "none" || transformation != "log2")) {
    stop("The limma preset requires unscaled log2 values")
  }
  if (inherits(result, "eoc_suite") || inherits(result, "eoc_result")) {
    if (is.null(id)) {
      id <- result$selected
    }
    if (length(id) != 1L || is.na(id) || !id %in% names(result$fits)) {
      stop("Choose a fitted ID")
    }
    design <- result$plan$design
    fit <- result$fits[[id]]
    if (
      target == "limma" &&
        !allow_adjusted &&
        (grepl("combat|limma|eigenms", id) || "batch" %in% design$prior)
    ) {
      stop(
        "Prefer including batch in the model. Override only for sensitivity analysis"
      )
    }
    if (anyNA(fit$factors[design$m$type == 'sample'])) {
      stop("Some normalization factors are undefined")
    }
    design$x <- design$x[fit$supported, , drop = FALSE]
    if (!is.null(design$annotations)) {
      design$annotations <- design$annotations[fit$supported, , drop = FALSE]
    }
    design$x[, colnames(fit$x)] <- fit$x[fit$supported, , drop = FALSE]
  } else {
    design <- result
  }
  if (target == 'limma' && !allow_adjusted && 'batch' %in% design$prior) {
    stop('Prior batch adjustment declared')
  }
  if (!nrow(design$x)) {
    stop("No supported variables")
  }
  biological <- design$m$type == "sample"
  mask <- is.na(design$x) & FALSE
  if (imputation != "none") {
    a <- impute_biological(
      design,
      imputation,
      max_missing = max_missing,
      seed = seed
    )
    design$x <- a$x
    mask <- a$imputed
  }
  # Transform before scaling. Compute centers and divisors using only
  # biological injections so technical controls cannot shift the origin.
  log_values <- aslog(design)[, biological, drop = FALSE]
  metadata <- design$m[biological, , drop = FALSE]
  if (transformation == "original") {
    transformation <- if (is.null(design$source_scale)) {
      design$scale
    } else {
      design$source_scale
    }
  }
  if (scaling == "power" && transformation != "linear") {
    stop("Power scaling requires linear values")
  }
  values <- switch(
    transformation,
    linear = 2^log_values,
    log2 = log_values,
    log10 = log_values * log10(2),
    glog = asinh(2^log_values / lambda) / log(2)
  )
  if (scaling == "power") {
    values <- sqrt(values)
  }
  if (any(is.infinite(values))) {
    stop("Transformation overflow")
  }
  samples_in_rows <- target %in% c("PCA", "PLS-DA")
  unusable <- rowSums(is.finite(values)) < 2 |
    (samples_in_rows & rowSums(is.na(values)) > 0)
  if (samples_in_rows || scaling %in% c("auto", "pareto", "range")) {
    unusable <- unusable | apply(values, 1, stats::sd, na.rm = TRUE) == 0
  }
  if (any(unusable) && incomplete == "error") {
    stop("Unusable features. Inspect missingness or select incomplete='drop'")
  }
  dropped <- rownames(values)[unusable]
  values <- values[!unusable, , drop = FALSE]
  if (!nrow(values)) {
    stop("No usable features")
  }
  center <- if (scaling == "none") {
    rep(0, nrow(values))
  } else {
    rowMeans(values, na.rm = TRUE)
  }
  divisor <- switch(
    scaling,
    auto = apply(values, 1, stats::sd, na.rm = TRUE),
    pareto = sqrt(apply(values, 1, stats::sd, na.rm = TRUE)),
    range = apply(values, 1, function(a) diff(range(a, na.rm = TRUE))),
    rep(1, nrow(values))
  )
  values <- (values - center) / divisor
  imputed <- mask[rownames(values), biological, drop = FALSE]
  list(
    x = if (samples_in_rows) t(values) else values,
    metadata = metadata,
    imputed = if (samples_in_rows) t(imputed) else imputed,
    dropped = dropped,
    center = center,
    divisor = divisor,
    target = target,
    transformation = transformation,
    scaling = scaling,
    imputation = imputation,
    lambda = lambda,
    seed = seed
  )
}
