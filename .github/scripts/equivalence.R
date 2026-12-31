# Run once per installed version in a fresh R session. Compare RDS files with identical().
library(easyOmicsCorrect)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2)
snapshot <- function(scenario, seed) {
  study <- example_study(seed, scenario, features = 24)
  study$x[1, which(study$metadata$type == "qc")[4]] <- NA_real_
  study$x[2, which(study$metadata$type == "sample")[2]] <- NA_real_
  design <- assess_design(
    study$x,
    study$metadata,
    "linear",
    "simulation",
    dilution = TRUE,
    annotations = study$annotations
  )
  suite <- run_suite(design, bootstrap = 30, tune = seed == 707)
  adaptive <- run_suite(
    design,
    normalizations = c("pqn", "tic", "median"),
    selection = "qc_adaptive",
    bootstrap = 30,
    global_shift = "unlikely"
  )
  # Wall-clock duration is the only volatile field.
  suite$menu$seconds <- adaptive$menu$seconds <- NULL
  list(
    study = study,
    suite = suite,
    adaptive = adaptive,
    fixed = compare_pipelines(plan_pipelines(design)),
    preparation = prepare_analysis(suite, id = "raw", imputation = "knn_cr"),
    masks = benchmark_imputation(design, methods = "knn_cr", rates = .05)
  )
}
cases <- expand.grid(
  scenario = c(
    "clean",
    "drift",
    "offset",
    "combined",
    "dilution",
    "global",
    "null"
  ),
  seed = c(707L, 708L),
  stringsAsFactors = FALSE
)
results <- Map(snapshot, cases$scenario, cases$seed)
sample <- example_study(51, features = 12)
bio <- sample$metadata$type == "sample"
no_qc <- assess_design(
  sample$x[, bio],
  sample$metadata[bio, ],
  "linear",
  "No QC"
)
abstain <- run_suite(no_qc)
abstain$menu$seconds <- NULL
stopifnot(is.na(abstain$selected))
out <- list(
  cases = cases,
  results = results,
  no_qc = abstain,
  api = lapply(sort(getNamespaceExports("easyOmicsCorrect")), function(n) {
    list(name = n, args = formals(getExportedValue("easyOmicsCorrect", n)))
  })
)
saveRDS(out, args[1])
cat(
  "Version",
  as.character(packageVersion("easyOmicsCorrect")),
  "cases",
  nrow(cases),
  "+ no QC\n"
)
if (length(args) == 2L) {
  reference <- readRDS(args[2])
  if (!identical(out, reference)) {
    print(head(all.equal(out, reference), 10))
    stop("Reference mismatch")
  }
  message("All objects and public signatures identical.")
}
