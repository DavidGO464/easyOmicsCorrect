# Missingness policies use biological intensities. QC and reserve are never donors.
scalar_num <- function(x, lo, hi, int = FALSE) {
  is.numeric(x) &&
    length(x) == 1L &&
    is.finite(x) &&
    x >= lo &&
    x <= hi &&
    (!int || x == floor(x))
}

assess_missingness <- function(
  design,
  max_missing = .20,
  rule = c("overall", "each_group", "any_group"),
  min_observed = 5L
) {
  rule <- match.arg(rule)
  stopifnot(
    scalar_num(max_missing, 0, 1),
    scalar_num(min_observed, 3, 1e9, TRUE)
  )
  d <- design
  metadata <- d$m
  x <- d$x
  biological <- metadata$type == "sample"
  qc <- metadata$type == "qc"
  id <- rownames(x)
  missing <- is.na(x[, biological, drop = FALSE])
  rates <- function(mask) {
    if (ncol(mask)) rowMeans(mask) else rep(NA_real_, nrow(mask))
  }
  detail <- function(g) {
    if (!any(biological) || anyNA(g[biological])) {
      return(NULL)
    }
    do.call(
      rbind,
      lapply(sort(unique(g[biological]), method = "radix"), function(key) {
        subset_mask <- missing[, g[biological] == key, drop = FALSE]
        data.frame(
          feature = id,
          stratum = key,
          n = ncol(subset_mask),
          observed = rowSums(!subset_mask),
          missing = rates(subset_mask),
          row.names = NULL
        )
      })
    )
  }
  groups <- detail(metadata$group)
  batches <- detail(metadata$batch)
  if (rule != "overall" && is.null(groups)) {
    stop("Group rules require known groups on every biological sample")
  }
  missing_rate <- rates(missing)
  observed <- rowSums(!missing)
  overall_pass <- !is.na(missing_rate) & missing_rate <= max_missing
  within <- function(t, predicate, fn = all) {
    if (is.null(t)) {
      return(rep(TRUE, length(id)))
    }
    apply(matrix(predicate, nrow = length(id)), 1, fn)
  }
  all_groups <- within(groups, groups$missing <= max_missing)
  any_group <- within(groups, groups$missing <= max_missing, any)
  screen <- switch(
    rule,
    overall = overall_pass,
    each_group = all_groups,
    any_group = any_group
  )
  absent_batch <- !within(batches, batches$observed > 0)
  absent_group <- !within(groups, groups$observed > 0)
  # The permissive discovery screen never authorizes filling a poorly observed arm.
  reason <- ifelse(
    observed < min_observed,
    "too few biological observations",
    ifelse(
      absent_batch,
      "undetected in a batch",
      ifelse(
        absent_group,
        "undetected in a group",
        ifelse(
          !overall_pass,
          "overall missingness above limit",
          ifelse(!all_groups, "group above limit", "")
        )
      )
    )
  )
  features <- data.frame(
    feature = id,
    observed = observed,
    missing = missing_rate,
    qc_missing = rates(is.na(x[, qc, drop = FALSE])),
    screen = screen,
    differential_detection = any_group & !all_groups,
    absent_batch = absent_batch,
    can_impute = reason == "",
    reason = reason,
    row.names = NULL
  )
  samples <- data.frame(
    id = metadata$id[metadata$type != "reserve"],
    type = metadata$type[metadata$type != "reserve"],
    missing = colMeans(is.na(x[, metadata$type != "reserve", drop = FALSE])),
    row.names = NULL
  )
  list(
    features = features,
    by_group = groups,
    by_batch = batches,
    samples = samples,
    rule = rule,
    max_missing = max_missing,
    min_observed = min_observed
  )
}

with_seed <- function(seed, expr) {
  stopifnot(scalar_num(seed, 0, 2147483646, TRUE))
  withr::with_seed(seed, force(expr))
}

# Variant of feature-neighbour imputation, using the detected-value

# likelihood conditional on a feature-specific lower truncation point.
neighbor_fill <- function(y, k, tn) {
  mu <- rowMeans(y, na.rm = TRUE)
  sig <- apply(y, 1L, stats::sd, na.rm = TRUE)
  if (tn) {
    for (i in which(rowSums(is.na(y)) > 0 & sig > 0)) {
      v <- y[i, is.finite(y[i, ])]
      v <- (v - mu[i]) / sig[i]
      # Negative log likelihood conditional on detection above the smallest
      # observed value. Optimize log(SD) to enforce a positive scale.
      objective <- function(theta) {
        s <- exp(theta[2])
        sum(-stats::dnorm(v, theta[1], s, log = TRUE)) +
          length(v) *
            stats::pnorm(min(v), theta[1], s, lower.tail = FALSE, log.p = TRUE)
      }
      fit <- stats::optim(
        c(0, 0),
        objective,
        method = "L-BFGS-B",
        lower = c(-5, -2),
        upper = c(1, 2)
      )
      if (
        fit$convergence != 0 ||
          any(abs(fit$par - c(-5, -2)) < 1e-6) ||
          any(abs(fit$par - c(1, 2)) < 1e-6)
      ) {
        stop("Unstable truncated-normal fit for ", rownames(y)[i])
      }
      mu[i] <- mu[i] + sig[i] * fit$par[1]
      sig[i] <- sig[i] * exp(fit$par[2])
    }
  }
  standardized <- (y - mu) / sig
  out <- y
  for (i in which(rowSums(is.na(y)) > 0)) {
    if (!is.finite(sig[i]) || sig[i] == 0) {
      stop("Constant target with missing cells")
    }
    seen <- is.finite(standardized[i, ])
    correlations <- suppressWarnings(as.numeric(stats::cor(
      t(standardized),
      standardized[i, ],
      use = "pairwise.complete.obs"
    )))
    correlations[i] <- NA_real_
    correlations[
      rowSums(is.finite(standardized[, seen, drop = FALSE])) < 3
    ] <- NA_real_
    for (j in which(!seen)) {
      donors <- which(is.finite(standardized[, j]) & is.finite(correlations))
      if (length(donors) < k) {
        stop("Insufficient correlated donors for ", rownames(y)[i])
      }
      neighbors <- donors[order(
        -abs(correlations[donors]),
        rownames(y)[donors],
        method = "radix"
      )[seq_len(k)]]
      # Use absolute correlation for proximity but keep the sign
      # when projecting a donor back onto the target scale.
      weights <- 1 / pmax(1 - abs(correlations[neighbors]), 1e-8)
      out[i, j] <- mu[i] +
        sig[i] *
          sum(
            weights * sign(correlations[neighbors]) * standardized[neighbors, j]
          ) /
          sum(weights)
    }
  }
  out
}
fill_methods <- c("knn_cr", "knn_tn", "missForest", "QRILC", "EM", "PMM")

fill_log <- function(y, method, seed, k) {
  stopifnot(method %in% fill_methods, scalar_num(k, 1, 1e6, TRUE))
  if (!anyNA(y)) {
    return(y)
  }
  if (nrow(y) < 2 || any(colSums(is.finite(y)) == 0)) {
    stop("Insufficient biological matrix support")
  }
  if (any(rowSums(is.finite(y)) < 3)) {
    stop("Too few observations after masking")
  }
  # Canonical order makes random draws and donor ties independent of input layout.
  feature_order <- order(rownames(y), method = "radix")
  sample_columns <- order(colnames(y), method = "radix")
  z <- y[feature_order, sample_columns, drop = FALSE]
  dimnames(z) <- list(
    paste0("f", seq_len(nrow(z))),
    paste0("s", seq_len(ncol(z)))
  )
  predictions <- with_seed(
    seed,
    switch(
      method,
      EM = local_fill(z, "EM"),
      PMM = local_fill(z, "PMM"),
      knn_cr = neighbor_fill(z, k, FALSE),
      knn_tn = neighbor_fill(z, k, TRUE),
      missForest = {
        if (
          !requireNamespace("missForest", quietly = TRUE) ||
            utils::packageVersion("missForest") < "1.6.1"
        ) {
          stop("Install missForest >= 1.6.1")
        }
        if (nrow(z) < 3) {
          stop("missForest needs at least three eligible features")
        }
        t(as.matrix(
          missForest::missForest(
            as.data.frame(t(z)),
            ntree = 100,
            maxiter = 10,
            backend = "ranger",
            num.threads = 1,
            verbose = FALSE
          )$ximp
        ))
      },
      QRILC = {
        if (!requireNamespace("imputeLCMD", quietly = TRUE)) {
          stop("Install imputeLCMD")
        }
        # impute.QRILC fits its input by column. Fit across subjects for each feature.
        u <- z
        rows <- which(rowSums(is.na(z)) > 0)
        if (any(rowMeans(is.na(z))[rows] >= .99)) {
          stop("QRILC requires more observed values")
        }
        u[rows, ] <- t(imputeLCMD::impute.QRILC(
          t(z[rows, , drop = FALSE]),
          tune.sigma = 1
        )[[1]])
        u
      }
    )
  )
  if (!identical(dim(predictions), dim(z)) || any(!is.finite(predictions))) {
    stop("Incomplete or invalid imputation")
  }
  predictions <- predictions[
    order(feature_order),
    order(sample_columns),
    drop = FALSE
  ]
  y[is.na(y)] <- predictions[is.na(y)]
  y
}

impute_biological <- function(
  design,
  method,
  max_missing = .20,
  rule = "overall",
  min_observed = 5L,
  seed = 31L,
  k = 3L
) {
  stopifnot(length(method) == 1L, method %in% fill_methods)
  audit <- assess_missingness(design, max_missing, rule, min_observed)
  keep <- audit$features$can_impute
  x <- design$x
  mask <- matrix(FALSE, nrow(x), ncol(x), dimnames = dimnames(x))
  sample_columns <- design$m$type == "sample"
  mask[keep, sample_columns] <- is.na(x[keep, sample_columns, drop = FALSE])
  if (any(mask)) {
    z <- x[keep, sample_columns, drop = FALSE]
    y <- fill_log(if (design$scale == "linear") log2(z) else z, method, seed, k)
    if (design$scale == "linear") {
      y <- 2^y
    }
    if (any(!is.finite(y)) || (design$scale == "linear" && any(y <= 0))) {
      stop("Invalid back-transform")
    }
    z[is.na(z)] <- y[is.na(z)]
    x[keep, sample_columns] <- z
  }
  list(x = x, imputed = mask, audit = audit, method = method, seed = seed)
}

# Explicit preprocessing operation. Keep the original object and full decision table.
filter_features <- function(
  design,
  max_missing = .20,
  rule = "overall",
  min_observed = 5L
) {
  if (!any(design$m$type == "sample")) {
    stop("Screening requires biological samples")
  }
  audit <- assess_missingness(design, max_missing, rule, min_observed)
  keep <- audit$features$screen & audit$features$observed >= min_observed
  if (!any(keep)) {
    stop("No feature passes this biological screen")
  }
  d <- design
  d$x <- d$x[keep, , drop = FALSE]
  if (!is.null(d$annotations)) {
    d$annotations <- d$annotations[keep, , drop = FALSE]
  }
  audit$features$retained <- keep
  d$history <- paste(
    d$history,
    sprintf(
      "| Biological filter %s max=%g min=%d retained=%d/%d",
      rule,
      max_missing,
      min_observed,
      sum(keep),
      length(keep)
    )
  )
  d$filter_log <- c(d$filter_log, list(audit$features))
  d
}
