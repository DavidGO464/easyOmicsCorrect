# Descriptive sensitivity diagnostics. Nothing here feeds run_suite().
lipid_diagnostics <- function(
  result,
  ids = names(result$fits),
  min_pairs = 6L,
  block = 200L
) {
  if (
    !inherits(result, "eoc_suite") ||
      !length(ids) ||
      anyDuplicated(ids) ||
      !all(ids %in% names(result$fits))
  ) {
    stop("Choose distinct fitted suite IDs")
  }
  stopifnot(
    scalar_num(min_pairs, 3, 1e6, TRUE),
    scalar_num(block, 2, 1000, TRUE)
  )
  design <- result$plan$design
  annotations <- design$annotations
  metadata <- design$m
  if (is.null(annotations$class)) {
    stop("Supply class annotations or use from_lipidomics")
  }
  label <- as.character(annotations$class)
  label[is.na(label) | !nzchar(trimws(label))] <- "(unclassified)"
  standard <- flags(design, "standard")
  negative <- flags(design, "negative")
  target <- !standard & !negative
  controls <- metadata$type == "qc"
  biological <- metadata$type == "sample"
  check <- result$plan$role == "check"
  raw <- aslog(design)
  # Restrict paired changes to a common feature panel. Report coverage
  # separately to expose apparent gains caused by losing difficult rows.
  common <- Reduce("&", lapply(result$fits[ids], function(f) f$supported))
  bins <- split(which(target), label[target])
  if (!length(bins)) {
    stop("No non-control features")
  }
  groups <- if (anyNA(metadata$group[biological])) {
    list(pooled = which(biological))
  } else {
    split(which(biological), metadata$group[biological])
  }
  valid <- !as.logical(lipid_column(annotations, "conflict", FALSE)) &
    !as.logical(lipid_column(annotations, "overlap", FALSE))
  if ("status" %in% names(annotations)) {
    valid <- valid &
      (is.na(annotations$status) | annotations$status == "parsed")
  }
  valid[is.na(valid)] <- FALSE
  numbers <- function(keys) {
    suppressWarnings(as.numeric(as.character(lipid_column(
      annotations,
      keys,
      NA_real_
    ))))
  }
  carbon <- numbers(c("carbon", "total_carbons", "total_cl"))
  double_bonds <- numbers(c(
    "double_bonds",
    "db_shorthand",
    "total_double_bonds",
    "total_cs"
  ))
  med <- function(x) {
    if (any(is.finite(x))) stats::median(x[is.finite(x)]) else NA_real_
  }
  rate <- function(x) if (length(x)) mean(is.na(x)) else NA_real_
  rsd <- function(z, j) {
    if (sum(j) < 2 || !nrow(z)) {
      return(rep(NA_real_, nrow(z)))
    }
    y <- 2^z[, j, drop = FALSE]
    100 * apply(y, 1, stats::sd, na.rm = TRUE) / rowMeans(y, na.rm = TRUE)
  }
  # Pairwise complete observations are identical before and after processing.
  # Blockwise Pearson correlations bound the size of each temporary matrix.
  corr <- function(x, y) {
    n <- nrow(x)
    total <- 0
    pairs <- 0
    if (n < 2L || ncol(x) < min_pairs) {
      return(c(pairs = 0, change = NA_real_))
    }
    chunks <- split(seq_len(n), ceiling(seq_len(n) / block))
    for (i in seq_along(chunks)) {
      for (j in seq_len(i)) {
        u <- chunks[[i]]
        v <- chunks[[j]]
        getcor <- function(z) {
          suppressWarnings(stats::cor(
            t(z[u, , drop = FALSE]),
            t(z[v, , drop = FALSE]),
            use = "pairwise.complete.obs"
          ))
        }
        a1 <- is.finite(x[u, , drop = FALSE])
        a2 <- is.finite(x[v, , drop = FALSE])
        ok <- tcrossprod(a1, a2) >= min_pairs
        if (i == j) {
          ok <- ok & lower.tri(ok)
        }
        delta <- abs(getcor(x) - getcor(y))
        ok <- ok & is.finite(delta)
        total <- total + sum(delta[ok])
        pairs <- pairs + sum(ok)
      }
    }
    c(pairs = pairs, change = if (pairs) total / pairs else NA_real_)
  }
  classes <- structures <- correlations <- standards <- list()
  before <- rsd(raw, check)
  pooled <- rsd(raw, controls)
  for (id in ids) {
    f <- result$fits[[id]]
    z <- f$log
    if (
      !identical(
        is.na(raw[, biological, drop = FALSE]),
        is.na(z[, biological, drop = FALSE])
      )
    ) {
      stop("Different observed biological cells")
    }
    after <- if (f$technical) rsd(z, check) else rep(NA_real_, nrow(raw))
    observed <- if (f$technical) rsd(z, controls) else rep(NA_real_, nrow(raw))
    if (any(standard)) {
      j <- which(standard)
      standards[[id]] <- data.frame(
        id = id,
        feature = rownames(raw)[j],
        class = label[j],
        supported = f$supported[j],
        reason = f$reason[j],
        qc_observed = rowSums(is.finite(raw[j, controls, drop = FALSE])),
        all_qc_rsd_before = pooled[j],
        all_qc_rsd_after = ifelse(f$supported[j], observed[j], NA_real_),
        check_rsd_before = before[j],
        check_rsd_after = ifelse(f$supported[j], after[j], NA_real_),
        median_abs_shift_log2 = ifelse(
          f$supported[j],
          apply(
            abs(
              z[j, biological, drop = FALSE] -
                raw[j, biological, drop = FALSE]
            ),
            1,
            med
          ),
          NA_real_
        ),
        row.names = NULL
      )
    }
    for (cl in names(bins)) {
      j <- bins[[cl]]
      k <- j[common[j]]
      h <- k[is.finite(before[k]) & is.finite(after[k])]
      allq <- k[is.finite(pooled[k]) & is.finite(observed[k])]
      classes[[length(classes) + 1L]] <- data.frame(
        id = id,
        class = cl,
        n = length(j),
        supported = sum(f$supported[j]),
        common = length(k),
        bio_missing = rate(raw[j, biological, drop = FALSE]),
        qc_missing = rate(raw[j, controls, drop = FALSE]),
        all_qc_n = sum(controls),
        all_qc_rsd_before = med(pooled[allq]),
        all_qc_rsd_after = med(observed[allq]),
        check_n = sum(check),
        paired_rsd_n = length(h),
        check_rsd_before = med(before[h]),
        check_rsd_after = med(after[h]),
        annotation_review = sum(!valid[j]),
        row.names = NULL
      )
      for (g in names(groups)) {
        w <- groups[[g]]
        val <- corr(raw[k, w, drop = FALSE], z[k, w, drop = FALSE])
        correlations[[length(correlations) + 1L]] <- data.frame(
          id = id,
          class = cl,
          group = g,
          n_samples = length(w),
          pairs = val[1],
          mean_abs_delta_r = val[2],
          row.names = NULL
        )
      }
      for (axis in c("carbon", "double_bonds")) {
        index <- if (axis == "carbon") carbon else double_bonds
        u <- k[
          valid[k] &
            is.finite(index[k]) &
            index[k] >= (if (axis == "carbon") 1 else 0)
        ]
        if (!length(u)) {
          next
        }
        for (value in sort(unique(index[u]))) {
          w <- u[index[u] == value]
          delta <- z[w, biological, drop = FALSE] -
            raw[w, biological, drop = FALSE]
          per_sample <- apply(delta, 2L, med)
          structures[[length(structures) + 1L]] <- data.frame(
            id = id,
            class = cl,
            axis = axis,
            value = value,
            n = length(w),
            n_samples = sum(is.finite(per_sample)),
            median_shift_log2 = med(per_sample),
            median_abs_shift_log2 = med(abs(per_sample))
          )
        }
      }
    }
  }
  bind <- function(x) {
    if (!length(x)) {
      return(data.frame())
    }
    y <- do.call(rbind, x)
    rownames(y) <- NULL
    y
  }
  list(
    classes = bind(classes),
    structure = bind(structures),
    correlations = bind(correlations),
    standards = bind(standards)
  )
}
