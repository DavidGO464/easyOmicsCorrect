read_eoc <- function(x) {
  if (is.data.frame(x)) {
    return(x)
  }
  if (!is.character(x) || length(x) != 1L || !file.exists(x)) {
    stop("Expected a table or a local file")
  }
  ext <- tolower(tools::file_ext(x))
  if (ext %in% c("xlsx", "xls")) {
    dep("readxl")
    return(as.data.frame(
      readxl::read_excel(x, col_types = "text", .name_repair = "minimal"),
      check.names = FALSE
    ))
  }
  utils::read.table(
    x,
    header = TRUE,
    sep = if (ext %in% c("tsv", "txt")) "\t" else ",",
    check.names = FALSE,
    comment.char = "",
    quote = "\"",
    colClasses = "character",
    na.strings = c("", "NA"),
    row.names = NULL,
    fileEncoding = "UTF-8-BOM",
    fill = FALSE
  )
}

dep <- function(p) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Install or repair ", p)
}

num_field <- function(x) {
  if (is.numeric(x)) {
    if (any(is.infinite(x) | is.nan(x))) {
      stop("Invalid numeric data")
    }
    return(as.numeric(x))
  }
  a <- trimws(as.character(x))
  a[a == ""] <- NA_character_
  y <- suppressWarnings(as.numeric(a))
  if (any(is.na(y) & !is.na(a)) || any(is.infinite(y))) {
    stop("Invalid numeric data")
  }
  y
}

suggest_mapping <- function(metadata) {
  n <- names(read_eoc(metadata))
  keys <- tolower(gsub("[^A-Za-z0-9]", "", n))
  rules <- list(
    sample_id = c("id", "sample", "sampleid", "injectionid"),
    sample_type = c("type", "sampletype", "role"),
    batch = c("batch", "batchid", "plate", "plateid"),
    injection_order = c("order", "injectionorder", "runorder"),
    group = c("group", "condition", "phenotype", "diagnosis"),
    pool = c("pool", "qcpool", "poolid"),
    subject = c("subject", "subjectid", "patientid"),
    global_order = c("globalorder", "acquisitionorder")
  )
  vapply(
    rules,
    function(x) {
      i <- which(keys %in% x)
      if (length(i) == 1L) n[i] else NA_character_
    },
    character(1)
  )
}

import_omics <- function(
  abundance,
  metadata,
  sample_id,
  scale,
  orientation = "features_in_rows",
  sample_type = NULL,
  qc_values = character(),
  reserve_values = character(),
  exclude_values = character(),
  study_values = NULL,
  batch = NULL,
  injection_order = NULL,
  global_order = NULL,
  group = NULL,
  pool = NULL,
  common_pool = FALSE,
  subject = NULL,
  covariates = NULL,
  feature_metadata = NULL,
  standards = character(),
  negative_controls = character(),
  zeros = "error",
  dilution = FALSE,
  history = "Unspecified processing",
  prior = character(),
  single_run = FALSE,
  covariate_types = NULL,
  covariate_levels = NULL
) {
  stopifnot(
    scale %in% c("linear", "log2", "log10"),
    orientation %in% c("features_in_rows", "samples_in_rows"),
    zeros %in% c("error", "missing"),
    all(prior %in% c("drift", "batch", "normalization", "imputation"))
  )
  if (is.matrix(abundance)) {
    x <- abundance
  } else {
    tab <- read_eoc(abundance)
    if (ncol(tab) < 2) {
      stop("First column must contain row IDs")
    }
    x <- as.matrix(tab[, -1, drop = FALSE])
    rownames(x) <- as.character(tab[[1]])
  }
  x <- matrix(num_field(x), nrow(x), ncol(x), dimnames = dimnames(x))
  if (orientation == "samples_in_rows") {
    x <- t(x)
  }
  check_id(rownames(x), nrow(x))
  check_id(colnames(x), ncol(x))
  md <- read_eoc(metadata)
  if (anyDuplicated(names(md))) {
    stop("Duplicate metadata headers")
  }
  field <- function(key, numeric = FALSE) {
    if (is.null(key)) {
      return(
        if (numeric) rep(NA_real_, nrow(md)) else rep(NA_character_, nrow(md))
      )
    }
    if (length(key) != 1 || !key %in% names(md)) {
      stop("Unknown column ", key)
    }
    if (numeric) num_field(md[[key]]) else as.character(md[[key]])
  }
  ids <- field(sample_id)
  check_id(ids, ncol(x))
  # Validate the complete set before removing blanks so exclusions
  # cannot hide a mismatched sample identifier.
  if (!setequal(ids, colnames(x))) {
    stop("Injection IDs must match exactly before exclusions")
  }
  roles <- rep("sample", length(ids))
  codes <- c(qc_values, reserve_values, exclude_values, study_values)
  if (anyNA(codes) || anyDuplicated(codes)) {
    stop("Ambiguous role mapping")
  }
  if (!is.null(sample_type)) {
    v <- field(sample_type)
    if (is.null(study_values)) {
      study_values <- intersect(
        unique(v),
        c("sample", "study", "Study", "Sample", "Biological")
      )
    }
    if (
      !length(study_values) ||
        anyNA(v) ||
        !all(v %in% c(codes, study_values)) ||
        !all(codes %in% v)
    ) {
      stop(
        "Map every observed role explicitly with study_values, qc_values, reserve_values and exclude_values"
      )
    }
    roles[v %in% qc_values] <- "qc"
    roles[v %in% reserve_values] <- "reserve"
    roles[v %in% exclude_values] <- "exclude"
  } else if (length(codes)) {
    stop("Provide sample_type for role mapping")
  }
  if (!any(roles == "sample")) {
    stop("At least one biological sample required")
  }
  m <- data.frame(
    id = ids,
    type = roles,
    batch = field(batch),
    order = field(injection_order, TRUE),
    pool = field(pool),
    group = field(group),
    subject = field(subject)
  )
  if (single_run) {
    if (!is.null(batch)) {
      stop("Choose a batch column or single_run")
    }
    m$batch <- "run1"
  }
  if (!is.null(global_order)) {
    m$global_order <- field(global_order, TRUE)
    if (anyDuplicated(m$global_order[is.finite(m$global_order)])) {
      stop("Duplicate global order")
    }
    if (is.null(injection_order)) m$order <- m$global_order
  }
  if (common_pool) {
    if (!is.null(pool)) {
      stop("Choose a pool column or common_pool")
    }
    m$pool[roles == "qc"] <- "common"
  }
  if (
    any(covariates %in% c(names(m), "global_order")) ||
      anyDuplicated(covariates)
  ) {
    stop("Conflicting covariate names")
  }
  protected <- map_covariates(md, covariates, covariate_types, covariate_levels)
  for (k in covariates) m[[k]] <- protected[[k]]
  take <- roles != "exclude"
  x <- x[, !colnames(x) %in% ids[!take], drop = FALSE]
  if (scale == "linear" && zeros == "missing") {
    x[which(x == 0)] <- NA_real_
  }
  a <- data.frame(row.names = rownames(x))
  if (!is.null(feature_metadata)) {
    a <- read_eoc(feature_metadata)
    f <- as.character(a[[1]])
    check_id(f, nrow(x))
    if (!setequal(f, rownames(x))) {
      stop("Feature ID mismatch")
    }
    rownames(a) <- f
    a <- a[rownames(x), -1, drop = FALSE]
  }
  if (!all(c(standards, negative_controls) %in% rownames(x))) {
    stop("Unknown control analyte")
  }
  for (k in c("standard", "negative")) {
    old <- if (k %in% names(a)) as.logical(a[[k]]) else rep(FALSE, nrow(x))
    if (anyNA(old)) {
      stop("Use TRUE/FALSE for standard and negative")
    }
    a[[k]] <- old |
      rownames(x) %in% (if (k == "standard") standards else negative_controls)
  }
  d <- assess_design(
    if (scale == "log10") x * log2(10) else x,
    m[take, , drop = FALSE],
    if (scale == "log10") "log2" else scale,
    history,
    dilution,
    a
  )
  d$source_scale <- scale
  d$excluded <- ids[!take]
  d$prior <- prior
  d$covariates <- covariates
  d$covariate_types <- vapply(protected, function(x) {
    if (is.ordered(x)) "ordered" else if (is.factor(x)) "factor" else "numeric"
  }, character(1))
  d$mapping <- list(
    covariate_types = d$covariate_types,
    covariate_levels = lapply(protected, levels),
    sample_id = sample_id,
    sample_type = sample_type,
    batch = batch,
    group = group,
    injection_order = injection_order,
    global_order = global_order,
    pool = pool,
    subject = subject,
    qc = qc_values,
    study = study_values,
    reserve = reserve_values,
    exclude = exclude_values,
    zeros = zeros
  )
  d
}

from_pmart <- function(object, scale, ...) {
  if (!all(c("e_data", "f_data") %in% names(object))) {
    stop("Expected a pmartR object")
  }
  ed <- object$e_data
  md <- object$f_data
  fi <- attr(object, "cnames")$edata_cname
  si <- attr(object, "cnames")$fdata_cname
  if (is.null(fi) || is.null(si)) {
    stop("Missing pmartR ID attributes")
  }
  em <- object$e_meta
  if (!is.null(em)) {
    em <- em[, c(fi, setdiff(names(em), fi)), drop = FALSE]
  }
  import_omics(
    ed[, c(fi, setdiff(names(ed), fi)), drop = FALSE],
    md,
    si,
    scale,
    feature_metadata = em,
    ...
  )
}

assess_dataset <- function(
  design,
  max_missing = .2,
  rule = "overall",
  min_observed = 5L
) {
  list(
    dim = dim(design$x),
    roles = table(design$m$type),
    covariates = covariate_report(design),
    batch_model = batch_diagnostics(design),
    confounding = design$confounding,
    batches = design$counts,
    shared_pool = design$bridge,
    order = design$ordered,
    missingness = assess_missingness(design, max_missing, rule, min_observed),
    methods = available_methods(design)
  )
}
