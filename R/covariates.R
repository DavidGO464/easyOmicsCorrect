# Never infer a continuous scale from a text identifier.
map_covariates <- function(md, keys, types, levels_map) {
  if (is.null(keys)) keys <- character()
  if (!is.character(keys) || anyNA(keys) || any(!nzchar(keys)) ||
      anyDuplicated(keys) || !all(keys %in% names(md)))
    stop("Use unique existing metadata columns for covariates")
  for (spec in list(types, levels_map)) {
    if (length(spec) && (is.null(names(spec)) || anyDuplicated(names(spec)) ||
                        !all(names(spec) %in% keys)))
      stop("Use unique covariate names for type and level declarations")
  }
  if (!is.null(types) && (!is.character(types) || !is.null(dim(types)) ||
                          !all(types %in% c("numeric", "factor", "ordered"))))
    stop("Use numeric, factor or ordered for covariate_types")
  if (!is.null(levels_map) && !is.list(levels_map))
    stop("Supply covariate_levels as a named list")
  out <- list()
  for (key in keys) {
    x <- md[[key]]
    if (!is.null(dim(x)) || !is.atomic(x))
      stop("Expected a single covariate column: ", key)
    kind <- if (key %in% names(types)) types[[key]] else "auto"
    lev <- levels_map[[key]]
    if (kind == "auto" && !is.null(lev))
      stop("Declare factor or ordered when providing levels: ", key)
    if (kind == "numeric" || (kind == "auto" && is.numeric(x))) {
      if (!is.null(lev)) stop("Numeric covariates cannot have levels: ", key)
      if (kind == "numeric") x <- num_field(x)
      if (any(is.infinite(x) | is.nan(x))) stop("Invalid numeric covariate: ", key)
    } else if (kind != "auto" || !is.factor(x)) {
      if (is.null(lev) && is.factor(x)) lev <- levels(x)
      if (kind == "ordered" && is.null(lev))
        stop("Supply ordered levels in covariate_levels: ", key)
      if (!is.null(lev) && (!is.character(lev) || anyNA(lev) ||
          any(!nzchar(lev)) || anyDuplicated(lev) ||
          !all(as.character(x[!is.na(x)]) %in% lev)))
        stop("Invalid or incomplete covariate levels: ", key)
      if (kind == "auto" && is.character(x) &&
          any(grepl("^[+-]?[0-9]", trimws(x)), na.rm = TRUE))
        warning("Numeric-looking text kept categorical: ", key,
                ". Declare covariate_types explicitly to confirm the model.")
      if (is.null(lev)) lev <- sort(unique(as.character(x[!is.na(x)])), method = "radix")
      x <- factor(as.character(x), levels = lev, ordered = kind == "ordered")
    }
    out[[key]] <- x
  }
  out
}

covariate_report <- function(d) {
  keys <- d$covariates
  if (!length(keys)) return(NULL)
  data.frame(
    covariate = keys,
    type = unname(d$covariate_types[keys]),
    levels = vapply(keys, function(k) paste(levels(d$m[[k]]), collapse = " | "), ""),
    row.names = NULL
  )
}

batch_diagnostics <- function(d) {
  m <- d$m[d$m$type == "sample", , drop = FALSE]
  if (!isTRUE(d$known) || length(unique(m$batch)) < 2L)
    return(list(status = "requires multiple known batches"))
  tryCatch({
    a <- bio_design(d, diagnostics = TRUE)
    list(status = if (a$rank < a$columns) "aliased" else if (a$residual_df <= 0)
      "no residual degrees of freedom" else "full rank",
      rank = a$rank, columns = a$columns, residual_df = a$residual_df)
  }, error = function(e) list(status = conditionMessage(e)))
}
