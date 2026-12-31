# Store each user's column order. Sort anchors explicitly when splitting.
check_id <- function(v, n) {
  if (
    length(v) != n || anyNA(v) || any(!nzchar(trimws(v))) || anyDuplicated(v)
  ) {
    stop("Require unique nonblank IDs for each sample and feature")
  }
}

assess_design <- function(
  x,
  metadata,
  scale,
  history,
  dilution = FALSE,
  annotations = NULL,
  objective = "technical reproducibility"
) {
  stopifnot(
    is.matrix(x),
    is.numeric(x),
    nrow(x) > 0,
    ncol(x) > 0,
    is.data.frame(metadata),
    is.logical(dilution),
    length(dilution) == 1,
    !is.na(dilution),
    length(history) == 1,
    is.character(history),
    !is.na(history),
    nzchar(history),
    length(scale) == 1
  )
  if (!scale %in% c("linear", "log2")) {
    stop("Specify linear or log2 scale")
  }
  if (
    any(is.infinite(x)) ||
      any(is.nan(x)) ||
      (scale == "linear" && any(x <= 0, na.rm = TRUE))
  ) {
    stop(
      "Require finite observed values and positive linear abundances. Encode missing values as NA."
    )
  }
  check_id(rownames(x), nrow(x))
  check_id(colnames(x), ncol(x))
  if (!is.null(annotations)) {
    if (
      !is.data.frame(annotations) ||
        !setequal(rownames(annotations), rownames(x))
    ) {
      stop("Annotations need one row per feature ID")
    }
    annotations <- annotations[rownames(x), , drop = FALSE]
  }
  samples <- metadata
  if (!all(c("id", "type") %in% names(samples))) {
    stop("Metadata need id and type")
  }
  samples$id <- as.character(samples$id)
  check_id(samples$id, ncol(x))
  if (!setequal(samples$id, colnames(x))) {
    stop("Sample ID mismatch")
  }
  samples <- samples[match(colnames(x), samples$id), , drop = FALSE]
  samples$type <- as.character(samples$type)
  if (!all(samples$type %in% c("sample", "qc", "reserve"))) {
    stop("Unknown sample type")
  }
  for (v in c("batch", "pool", "group")) {
    samples[[v]] <- if (v %in% names(samples)) {
      as.character(samples[[v]])
    } else {
      NA_character_
    }
    samples[[v]][!nzchar(trimws(samples[[v]]))] <- NA_character_
  }
  if (!"order" %in% names(samples)) {
    samples$order <- NA_real_
  }
  if (all(is.na(samples$order))) {
    samples$order <- NA_real_
  }
  if (!is.numeric(samples$order) || any(is.infinite(samples$order))) {
    stop("Use finite numeric injection order")
  }
  known <- !anyNA(samples$batch)
  ordered <- !anyNA(samples$order)
  if (
    known && anyDuplicated(samples[!is.na(samples$order), c("batch", "order")])
  ) {
    stop("Duplicate injection order within batch")
  }
  # A bridge requires one known material per batch and the same material
  # everywhere. A QC label by itself does not establish a common pool.
  controls <- which(samples$type == "qc")
  b <- if (known) split(seq_len(ncol(x)), samples$batch) else list()
  n <- vapply(b, function(i) sum(i %in% controls), integer(1))
  pools <- vapply(
    b,
    function(i) {
      p <- unique(samples$pool[intersect(i, controls)])
      if (length(p) == 1 && !is.na(p)) p else NA_character_
    },
    character(1)
  )
  bridge <- known && !anyNA(pools) && length(unique(pools)) == 1
  s <- samples[samples$type == "sample", , drop = FALSE]
  confounding <- "not assessed"
  if (
    known &&
      nrow(s) &&
      !anyNA(s$group) &&
      length(unique(s$group)) > 1 &&
      length(unique(s$batch)) > 1
  ) {
    mm <- stats::model.matrix(~ factor(batch) + factor(group), s)
    confounding <- if (qr(mm)$rank < ncol(mm)) {
      "aliased"
    } else if (any(table(s$group, s$batch) == 0)) {
      "partial overlap"
    } else {
      "overlap"
    }
  }
  list(
    x = x,
    m = samples,
    scale = scale,
    history = history,
    dilution = dilution,
    objective = objective,
    annotations = annotations,
    batches = b,
    counts = n,
    pools = pools,
    bridge = bridge,
    ordered = ordered,
    confounding = confounding,
    known = known
  )
}

catalog <- function() {
  data.frame(
    id = paste0("P", 0:5),
    drift = c("none", "none", "loess", "loess", "loess", "linear"),
    align = c(FALSE, TRUE, FALSE, TRUE, TRUE, TRUE),
    pqn = c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE)
  )
}

split_anchors <- function(d, seed) {
  role <- d$m$type
  # Stable ordering, even when the input columns were shuffled.
  for (i in d$batches) {
    controls <- i[role[i] == "qc"]
    controls <- if (d$ordered) {
      controls[order(d$m$order[controls])]
    } else {
      controls[order(d$m$id[controls], method = "radix")]
    }
    n <- length(controls)
    if (n < 4) {
      next
    }
    k <- max(1L, floor(n / 4))
    # Preserve the two boundary anchors for fitting. Draw checks from
    # interior blocks so the holdout spans the acquisition sequence.
    blocks <- split(seq.int(2L, n - 1L), cut_blocks(n - 2L, k))
    hold <- vapply(
      seq_along(blocks),
      function(j) {
        z <- blocks[[j]]
        z[1L + ((seed + 7 * j) %% length(z))]
      },
      integer(1)
    )
    role[controls[hold]] <- "check"
  }
  role
}

cut_blocks <- function(n, k) floor((seq_len(n) - 1) * k / n)

plan_pipelines <- function(
  design,
  mode = c("automatic", "custom", "manual"),
  ids = NULL,
  drift = NULL,
  align = NULL,
  pqn = NULL,
  exclude = character(),
  limit = 20L,
  seed = 31L,
  span = 0.8,
  coverage = 0.90,
  max_gap = 0.40,
  max_missing = .20,
  missing_rule = "overall",
  min_observed = 5L,
  waveica = NULL,
  k = 3L,
  components = 3L,
  cutoff = .10
) {
  mode <- match.arg(mode)
  stopifnot(
    length(seed) == 1,
    is.finite(seed),
    seed >= 0,
    seed < 2^31 - 1,
    seed == floor(seed),
    length(span) == 1,
    span >= 0.65,
    span <= 1,
    length(coverage) == 1,
    coverage > 0,
    coverage <= 1,
    length(max_gap) == 1,
    max_gap > 0,
    max_gap <= 1,
    length(limit) == 1,
    limit >= 1
  )
  if (
    any(!drift %in% c("none", "linear", "loess")) ||
      (!is.null(align) && (!is.logical(align) || anyNA(align))) ||
      (!is.null(pqn) && (!is.logical(pqn) || anyNA(pqn)))
  ) {
    stop("Invalid stage filter")
  }
  d <- design
  menu <- catalog()
  if ("imputation" %in% d$prior && any(d$m$type == "qc")) {
    stop("Use original QC measurements before imputation")
  }
  if (any(!c(ids, exclude) %in% menu$id)) {
    stop("Unknown workflow ID")
  }
  if (mode == "manual" && length(ids) != 1) {
    stop("Manual mode requires one ID")
  }
  if (!is.null(ids)) {
    menu <- menu[menu$id %in% ids, , drop = FALSE]
  }
  if (!is.null(drift)) {
    menu <- menu[menu$drift %in% drift, , drop = FALSE]
  }
  if (!is.null(align)) {
    menu <- menu[menu$align %in% align, , drop = FALSE]
  }
  if (!is.null(pqn)) {
    menu <- menu[menu$pqn %in% pqn, , drop = FALSE]
  }
  menu <- menu[!menu$id %in% exclude, , drop = FALSE]
  if (mode == "manual" && !nrow(menu)) {
    stop("Conflicting manual choices")
  }
  menu <- rbind(catalog()[1, ], menu[menu$id != "P0", , drop = FALSE])
  role <- split_anchors(d, seed)
  training_counts <- vapply(
    d$batches,
    function(i) sum(role[i] == "qc"),
    integer(1)
  )
  menu$reason <- vapply(
    seq_len(nrow(menu)),
    function(j) {
      t <- menu[j, ]
      z <- character()
      if (t$id == "P0") {
        return("")
      }
      if (t$pqn && "normalization" %in% d$prior) {
        z <- c(z, "normalization already applied")
      }
      if (any(c("batch", "drift") %in% d$prior)) {
        z <- c(z, "prior correction declared")
      }
      if (!d$known) {
        z <- c(z, "batch unknown")
      }
      if (!length(training_counts) || any(training_counts < 3)) {
        z <- c(z, "need >=3 training QCs per batch")
      }
      if (anyNA(d$pools)) {
        z <- c(z, "one identified QC material per batch required")
      }
      if (t$align && (length(training_counts) < 2 || !d$bridge)) {
        z <- c(z, "need common QC across batches")
      }
      if (t$drift != "none") {
        if (!d$ordered) {
          z <- c(z, "no complete order")
        }
        if (t$drift == "loess" && any(training_counts < 8)) {
          z <- c(z, "need >=8 LOESS training QCs")
        }
        if (
          d$ordered &&
            any(vapply(
              d$batches,
              function(i) {
                anchor_order <- sort(d$m$order[i[role[i] == "qc"]])
                r <- range(d$m$order[i])
                length(anchor_order) < 2 ||
                  any(range(anchor_order) != r) ||
                  max(diff(anchor_order)) > max_gap * diff(r)
              },
              logical(1)
            ))
        ) {
          z <- c(z, "insufficient bracketing or excessive QC gap")
        }
      }
      if (t$pqn && !d$dilution) {
        z <- c(z, "PQN assumption not confirmed")
      }
      paste(z, collapse = " / ")
    },
    character(1)
  )
  menu$eligible <- menu$reason == ""
  audit <- assess_missingness(d, max_missing, missing_rule, min_observed)
  wave <- wave_plan(d, audit, waveica, k, components, cutoff)
  if (sum(menu$eligible) + sum(wave$menu$eligible) > limit) {
    stop("Candidate limit exceeded (P0 included)")
  }
  structure(
    list(
      design = d,
      menu = menu,
      missingness = audit,
      wave = wave,
      role = role,
      training = training_counts,
      seed = seed,
      span = span,
      coverage = coverage,
      max_gap = max_gap,
      mode = mode
    ),
    class = "eoc_plan"
  )
}

print.eoc_plan <- function(x, ...) {
  cat("Design:", x$design$confounding, " | Training QCs:", x$training, "\n")
  print(x$menu, row.names = FALSE)
  if (!is.null(x$wave)) {
    cat("Exploratory WaveICA (biological samples only)\n")
    print(x$wave$menu, row.names = FALSE)
  }
  invisible(x)
}
