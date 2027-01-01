# Run each provider in its own R process. Both register LipidomicsExperiment.
provider <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(provider %in% c("lipidr", "easyLipidomics"))
suppressPackageStartupMessages({
  library(provider, character.only = TRUE)
  library(easyOmicsCorrect)
})
cat(
  provider,
  as.character(packageVersion(provider)),
  "easyOmicsCorrect",
  as.character(packageVersion("easyOmicsCorrect")),
  "\n"
)
s <- example_study(40921, "dilution", 40)
m <- s$metadata
rownames(s$x) <- paste0(
  rep(c("PC", "PE"), each = 20),
  " ",
  rep(30:39, 4),
  ":",
  rep(rep(1:2, each = 10), 2)
)
obj <- as_lipidomics_experiment(s$x, logged = FALSE, normalized = FALSE)
stopifnot(identical(attr(class(obj), "package"), provider))
colData(obj) <- DataFrame(m, row.names = m$id)
area <- assay(obj, "Area")
qc <- which(m$type == "qc")[3]
bio <- which(m$type == "sample")[5]
area[1, qc] <- area[2, bio] <- NA_real_
assay(obj, "Area") <- area
read_design <- function(object, measure = "Area") {
  from_lipidomics(
    object,
    measure,
    sample_type = "type",
    qc_values = "qc",
    reserve_values = "reserve",
    pool = "pool",
    batch = "batch",
    injection_order = "order",
    group = "group",
    dilution = TRUE
  )
}
design <- read_design(obj)
stopifnot(startsWith(design$history, provider))
fit <- run_suite(design, methods = "align", bootstrap = 0L)
out <- to_lipidomics(fit, obj, id = "align", reason = "Batch alignment test")
restored <- read_design(out, "Area_corrected")
stopifnot(
  validObject(out),
  identical(class(out), class(obj)),
  identical(assay(out, "Area"), area),
  identical(colData(out), colData(obj)),
  identical(rowData(out), rowData(obj)),
  identical(assayNames(obj), "Area"),
  identical(assay(out, "Area_corrected"), fit$fits$align$x),
  "batch" %in% restored$prior,
  identical(restored$x, assay(out, "Area_corrected"))
)
filled <- to_lipidomics(
  fit,
  obj,
  id = "align",
  reason = "Biological imputation test",
  transformation = "log2",
  imputation = "knn_cr"
)
record <- metadata(filled)$easyOmicsCorrect$Area_corrected
stopifnot(
  is.na(assay(filled, "Area_corrected")[1, qc]),
  !any(record$imputed[, m$type != "sample"]),
  record$imputed[2, bio],
  is.finite(assay(filled, "Area_corrected")[2, bio]),
  isTRUE(mcols(assays(filled))$logged[2])
)
cat(provider, "round trip PASS\n")

if (provider == "lipidr") {
  example("from_lipidomics", package = "easyOmicsCorrect", character.only = TRUE)
  example("to_lipidomics", package = "easyOmicsCorrect", character.only = TRUE)
}

colData(obj)$site <- factor(rep(c("01", "02", "03"), length.out = ncol(obj)))
typed <- from_lipidomics(obj, sample_type = "type", qc_values = "qc",
                         reserve_values = "reserve", batch = "batch",
                         pool = "pool", injection_order = "order",
                         covariates = "site", covariate_types = c(site = "factor"))
stopifnot(identical(levels(typed$m$site), c("01", "02", "03")))
if (provider == "easyLipidomics") {
  stopifnot(packageVersion(provider) == "1.9.2")
  err <- tryCatch(validate_mva(out, "group", measure = "Area_corrected"), error = identity)
  stopifnot(inherits(err, "error"), grepl("easyOmicsCorrect", conditionMessage(err)))
}
