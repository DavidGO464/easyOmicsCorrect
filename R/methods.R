qc_engines <- c(
  "loess",
  "linear",
  "align",
  "loess_align",
  "linear_align",
  "qcrfsc",
  "serrf",
  "tiger"
)
ext_engines <- c(
  "combat",
  "limma",
  "eigenms",
  "ruv_random",
  "waveica",
  "waveica2",
  "nomis"
)
norm_engines <- c("pqn", "median", "tic")

flags <- function(design, key) {
  z <- design$annotations[[key]]
  if (is.null(z)) {
    return(rep(FALSE, nrow(design$x)))
  }
  if (!is.logical(z) || anyNA(z)) {
    stop("Control flags must be logical")
  }
  z
}

bio_design <- function(design) {
  metadata <- design$m[design$m$type == "sample", , drop = FALSE]
  z <- metadata[, design$covariates, drop = FALSE]
  if (anyNA(metadata$group) && !all(is.na(metadata$group))) {
    stop("Incomplete group annotation")
  }
  if (!anyNA(metadata$group) && length(unique(metadata$group)) > 1L) {
    z$group <- factor(metadata$group)
  }
  if (anyNA(z)) {
    stop("Incomplete covariate annotation")
  }
  a <- if (!ncol(z)) {
    matrix(1, nrow(metadata), 1L)
  } else {
    stats::model.matrix(~., z)
  }
  full <- cbind(
    a,
    stats::model.matrix(~ factor(batch), metadata)[, -1, drop = FALSE]
  )
  if (qr(full)$rank < ncol(full) || nrow(full) <= ncol(full)) {
    stop("Aliased terms or no residual degrees of freedom")
  }
  a
}

available_methods <- function(design, seed = 31L) {
  metadata <- design$m
  biological <- metadata$type == "sample"
  training <- split_anchors(design, seed) == "qc"
  plan <- plan_pipelines(design, seed = seed)
  menu <- plan$menu
  ids <- c(
    "raw",
    "align",
    "loess",
    "loess_align",
    "linear_align",
    "linear",
    "qcrfsc",
    "serrf",
    "tiger",
    ext_engines,
    norm_engines
  )
  packages <- c(
    qcrfsc = "randomForest",
    serrf = "randomForest",
    tiger = "TIGERr",
    combat = "sva",
    limma = "limma",
    waveica = "WaveICA",
    waveica2 = "WaveICA2.0",
    eigenms = "ProteoMM"
  )
  time <- if ("global_order" %in% names(metadata)) {
    metadata$global_order[biological]
  } else {
    metadata$order[biological]
  }
  batch <- design$known &&
    length(unique(metadata$batch[biological])) > 1L &&
    min(table(metadata$batch[biological])) >= 2
  # A shared pool ties the training measurements to the same material.
  shared <- design$bridge &&
    all(vapply(design$batches, function(i) sum(training[i]) >= 6L, logical(1)))
  check <- function(method) {
    issues <- character()
    if (method == "raw") {
      return("")
    }
    if (
      method %in%
        names(packages) &&
        !nzchar(system.file(package = packages[[method]]))
    ) {
      issues <- c(issues, paste("install", packages[[method]]))
    }
    if (method %in% ids[2:4]) {
      issues <- c(issues, menu$reason[match(method, ids)])
    }
    if (method == "linear_align") {
      issues <- c(issues, menu$reason[6])
    }
    if (method == "linear") {
      if (!design$known || !design$ordered || anyNA(design$pools)) {
        issues <- c(issues, "require order, pool and batch")
      } else {
        for (k in design$batches) {
          t <- sort(metadata$order[k[training[k]]])
          if (
            length(t) < 3L ||
              any(range(t) != range(metadata$order[k])) ||
              max(diff(t)) > plan$max_gap * diff(t[c(1, length(t))])
          ) {
            issues <- c(issues, "insufficient training QC coverage")
            break
          }
        }
      }
    }
    if (method %in% c("qcrfsc", "serrf", "tiger") && !shared) {
      issues <- c(issues, "require a shared pool and >=6 training QC per batch")
    }
    if (method %in% c("qcrfsc", "serrf") && !design$ordered) {
      issues <- c(issues, "missing order")
    }
    if (method == "tiger" && nrow(design$x) < 7) {
      issues <- c(issues, "TIGER requires >=7 eligible analytes here")
    }
    if (method %in% c("combat", "limma", "waveica")) {
      if (!batch) {
        issues <- c(issues, "need >=2 biological batches with replication")
      } else {
        issues <- c(
          issues,
          tryCatch(
            {
              bio_design(design)
              ""
            },
            error = function(e) conditionMessage(e)
          )
        )
      }
    }
    if (
      method %in%
        c("waveica", "waveica2") &&
        (sum(biological) < 12 || any(!is.finite(time)) || anyDuplicated(time))
    ) {
      issues <- c(issues, "require a unique global sequence and >=12 samples")
    }
    if (
      method == "eigenms" &&
        (anyNA(metadata$group[biological]) ||
          length(unique(metadata$group[biological])) < 2L ||
          min(table(metadata$group[biological])) < 2L)
    ) {
      issues <- c(issues, "requires replicated biological groups")
    }
    if (method == "ruv_random" && sum(flags(design, "negative")) < 2L) {
      issues <- c(issues, "declare negative control analytes")
    }
    if (method == "nomis" && sum(flags(design, "standard")) < 2L) {
      issues <- c(issues, "declare multiple internal standards")
    }
    if (method %in% norm_engines && !design$dilution) {
      issues <- c(issues, "confirm dilution assumption")
    }
    if (
      (method %in%
        c(norm_engines, "nomis") &&
        "normalization" %in% design$prior) ||
        (method %in%
          c(qc_engines, ext_engines) &&
          method != "nomis" &&
          any(c("batch", "drift") %in% design$prior))
    ) {
      issues <- c(issues, "prior correction declared; review original matrix")
    }
    if (
      method %in%
        c("eigenms", "waveica", "waveica2", "ruv_random") &&
        design$confounding == "aliased"
    ) {
      issues <- c(issues, "group and batch confounded")
    }
    paste(unique(issues[nzchar(issues)]), collapse = " / ")
  }
  why <- vapply(ids, check, character(1))
  data.frame(
    method = ids,
    package = ifelse(ids %in% names(packages), packages[ids], "base R"),
    eligible = !nzchar(why),
    reason = why,
    scope = ifelse(ids %in% c("raw", qc_engines), "technical", "exploratory"),
    row.names = NULL
  )
}

generate_pipelines <- function(
  design,
  methods = NULL,
  normalizations = "none",
  limit = 50L,
  seed = 31L
) {
  availability <- available_methods(design, seed = seed)
  good <- availability$method[availability$eligible]
  if (is.null(methods)) {
    methods <- setdiff(good, norm_engines)
  }
  if (
    !all(methods %in% c(availability$method, "loess_combat", "loess_limma")) ||
      !all(normalizations %in% c("none", norm_engines))
  ) {
    stop("Unknown method")
  }
  a1 <- unique(c("raw", methods))
  grid <- expand.grid(
    method = a1,
    normalization = unique(c("none", normalizations)),
    stringsAsFactors = FALSE
  )
  grid <- grid[
    grid$normalization == "none" | !grid$method %in% c(norm_engines, "nomis"),
    ,
    drop = FALSE
  ]
  grid$id <- ifelse(
    grid$normalization == "none",
    grid$method,
    ifelse(
      grid$method == "raw",
      grid$normalization,
      paste(grid$method, grid$normalization, sep = "+")
    )
  )
  grid <- grid[!duplicated(grid$id), , drop = FALSE]
  grid$reason <- vapply(
    seq_len(nrow(grid)),
    function(i) {
      method <- grid$method[i]
      keys <- c(
        if (method %in% c("loess_combat", "loess_limma")) {
          strsplit(method, "_")[[1]]
        } else {
          method
        },
        grid$normalization[i]
      )
      paste(
        availability$reason[
          availability$method %in% keys & !availability$eligible
        ],
        collapse = " / "
      )
    },
    character(1)
  )
  grid$eligible <- !nzchar(grid$reason)
  if (nrow(grid) > limit) {
    stop("Reduce candidates or increase limit explicitly")
  }
  grid
}

tune_loess <- function(design, spans = c(.65, .8, 1), seed = 31L) {
  stopifnot(
    is.numeric(spans),
    length(spans) > 0,
    all(spans >= .65 & spans <= 1)
  )
  metadata <- design$m
  z <- aslog(design)
  training <- split_anchors(design, seed) == "qc"
  if (!design$known || !design$ordered) {
    stop("Need batches and order")
  }
  rows <- list()
  # Hide interior anchors only. All candidate spans must predict each
  # retained point, or they would compete on different observations.
  for (batch_rows in design$batches) {
    j <- batch_rows[training[batch_rows]]
    j <- j[order(metadata$order[j])]
    if (length(j) < 9) {
      stop("Need >=9 training QC per batch for internal tuning")
    }
    for (i in seq_len(nrow(z))) {
      k <- j[is.finite(z[i, j])]
      if (length(k) < 9) {
        next
      }
      t <- metadata$order[k]
      y <- z[i, k]
      for (test in seq(2, length(k) - 1, by = 3)) {
        err <- vapply(
          spans,
          function(s) {
            tryCatch(
              {
                fit <- stats::loess(
                  y ~ t,
                  data = data.frame(y = y[-test], t = t[-test]),
                  degree = 1,
                  family = "symmetric",
                  span = s,
                  control = stats::loess.control(
                    surface = "direct",
                    statistics = "none"
                  )
                )
                abs(
                  as.numeric(stats::predict(fit, data.frame(t = t[test]))) -
                    y[test]
                )
              },
              error = function(e) NA_real_,
              warning = function(w) NA_real_
            )
          },
          numeric(1)
        )
        if (all(is.finite(err))) rows[[length(rows) + 1L]] <- err
      }
    }
  }
  if (!length(rows)) {
    stop("No common internal validation predictions")
  }
  loss <- apply(do.call(rbind, rows), 2, stats::median)
  data.frame(
    span = spans,
    mae = loss,
    n = length(rows),
    selected = seq_along(spans) == which.min(loss)
  )
}
