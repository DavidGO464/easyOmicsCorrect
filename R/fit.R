# The cache is local to a single plan, split, and comparison.
rowmed <- function(x) apply(x, 1L, stats::median, na.rm = TRUE)

engine <- function(p) {
  design <- p$design
  training <- p$role == "qc"
  x <- design$x
  original_log <- if (design$scale == "linear") log2(x) else x
  memo <- new.env(parent = emptyenv())
  function(id) {
    settings <- p$menu[p$menu$id == id, , drop = FALSE]
    if (nrow(settings) != 1 || !settings$eligible) {
      stop("Unplanned or ineligible workflow ", id)
    }
    key <- settings$drift
    if (is.null(memo[[key]])) {
      memo[[key]] <- drift_estimate(original_log, p, key, training)
    }
    if (settings$align) {
      aligned <- paste0(key, "_aligned")
      if (is.null(memo[[aligned]])) {
        memo[[aligned]] <- align_centers(memo[[key]], design$batches, training)
      }
      key <- aligned
    }
    corrected <- memo[[key]]$z
    reason <- memo[[key]]$reason
    factors <- stats::setNames(rep(1, ncol(corrected)), colnames(corrected))
    if (settings$pqn) {
      standards <- flags(design, "standard")
      reason[standards] <- "internal standard"
      keep <- reason == ""
      if (sum(keep) < 3L) {
        stop("PQN needs at least three supported features")
      }
      # PQN divides by the median of linear ratios. Only training QCs
      # define the reference, and unreliable factors stay missing.
      linear <- 2^corrected[keep, , drop = FALSE]
      reference <- rowmed(linear[, training, drop = FALSE])
      ratios <- linear / reference
      factors <- apply(ratios, 2L, stats::median, na.rm = TRUE)
      unreliable <- colSums(is.finite(ratios)) <
        max(3, ceiling(sum(keep) / 2)) |
        !is.finite(factors) |
        factors <= 0
      factors[unreliable] <- NA_real_
      corrected <- sweep(corrected, 2L, log2(factors), "-")
      # Unscorable injections keep their original values and an NA factor.
      corrected[, unreliable] <- original_log[, unreliable, drop = FALSE]
    }
    supported <- reason == ""
    corrected[!supported, ] <- original_log[!supported, , drop = FALSE]
    out <- if (id == "P0") {
      x
    } else if (design$scale == "linear") {
      2^corrected
    } else {
      corrected
    }
    out[, is.na(factors)] <- x[, is.na(factors), drop = FALSE]
    out[!supported, ] <- x[!supported, , drop = FALSE]
    if (
      any(is.infinite(out)) ||
        (design$scale == "linear" && any(out <= 0, na.rm = TRUE))
    ) {
      stop("Output outside supported numerical scale")
    }
    list(
      x = out,
      log = corrected,
      supported = supported,
      reason = reason,
      factors = factors
    )
  }
}

correct_pipeline <- function(plan, id, refit = FALSE) {
  if (refit) {
    plan$role[plan$role == "check"] <- "qc"
  }
  engine(plan)(id)
}

# Estimate changes within a batch without extrapolating beyond observed QCs.

# Restore the fitted median at training positions to preserve batch location.
drift_estimate <- function(original_log, p, key, training) {
  batches <- p$design$batches
  metadata <- p$design$m
  corrected <- original_log
  reason <- rep("", nrow(original_log))
  if (key != "none") {
    for (batch in batches) {
      anchors <- batch[training[batch]]
      anchors <- anchors[order(metadata$order[anchors])]
      time <- metadata$order[batch]
      for (feature in which(reason == "")) {
        observed <- anchors[is.finite(original_log[feature, anchors])]
        t <- metadata$order[observed]
        v <- original_log[feature, observed]
        if (length(t) < if (key == "linear") 3L else 8L) {
          reason[feature] <- "few observed anchors"
          next
        }
        if (
          any(range(t) != range(time)) ||
            max(diff(t)) > p$max_gap * diff(range(t))
        ) {
          reason[feature] <- "unbracketed or QC gap"
          next
        }
        if (diff(range(v)) < 1e-12) {
          next
        }
        prediction <- tryCatch(
          {
            if (key == "linear") {
              mean(v) +
                (time - mean(t)) *
                  sum((t - mean(t)) * (v - mean(v))) /
                  sum((t - mean(t))^2)
            } else {
              model <- stats::loess(
                v ~ t,
                span = p$span,
                degree = 1,
                family = "symmetric",
                control = stats::loess.control(
                  surface = "direct",
                  statistics = "none"
                )
              )
              stats::predict(model, data.frame(t = time))
            }
          },
          warning = function(e) conditionMessage(e),
          error = function(e) conditionMessage(e)
        )
        if (is.character(prediction) || any(!is.finite(prediction))) {
          reason[feature] <- if (is.character(prediction)) {
            prediction
          } else {
            "unstable fit"
          }
          next
        }
        corrected[feature, batch] <- original_log[feature, batch] -
          prediction +
          stats::median(prediction[match(observed, batch)])
      }
    }
  }
  list(z = corrected, reason = reason)
}

# Median of medians gives each batch the same weight regardless of QC count.
align_centers <- function(drift, batches, training) {
  corrected <- drift$z
  reason <- drift$reason
  centers <- do.call(
    cbind,
    lapply(batches, function(batch) {
      observations <- corrected[, batch[training[batch]], drop = FALSE]
      medians <- rowmed(observations)
      medians[rowSums(is.finite(observations)) < 3] <- NA_real_
      medians
    })
  )
  target <- rowmed(centers)
  reason[reason == "" & !is.finite(rowSums(centers))] <- "missing batch center"
  for (b in seq_along(batches)) {
    batch <- batches[[b]]
    corrected[, batch] <- corrected[, batch] + (target - centers[, b])
  }
  list(z = corrected, reason = reason)
}
