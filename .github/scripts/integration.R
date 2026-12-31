# Test the installed package. A missing fit or skipped method must fail the job.
library(easyOmicsCorrect)
s <- example_study(554623, "combined", 30)
m <- s$metadata
m$global_order <- seq_len(nrow(m))
bio <- m$type == "sample"
a <- s$annotations
# Artificial controls to exercise the interface, not validated assay standards.
a$standard <- seq_len(nrow(a)) %in% 28:30
a$negative <- seq_len(nrow(a)) %in% 24:27
d <- assess_design(s$x, m, "linear", "Synthetic integration study", TRUE, a)
d$covariates <- character()
native <- c("raw", "linear", "align", "loess", "loess_align", "linear_align")
normal <- c("pqn", "median", "tic")
fills <- c("knn_cr", "knn_tn", "missForest", "QRILC", "EM", "PMM")

correction <- function(id) {
    r <- run_suite(d, methods = id, ntree = 50L, bootstrap = 0L)
    f <- r$fits[[id]]
    if (is.null(f)) stop(id, " did not fit. ", paste(r$menu$reason, collapse = " "))
    stopifnot(all(r$menu$state == "fitted"), any(f$supported),
              identical(dimnames(f$x), dimnames(d$x)), all(is.finite(f$x)), all(f$x > 0),
              !any(f$temporary_mask), max(abs(log2(f$x) - f$log)) < 1e-8)
    if (id == "raw") stopifnot(identical(f$x, d$x))
    else stopifnot(any(abs(f$log[f$supported, bio] - log2(d$x[f$supported, bio])) > 1e-8))
    if (!f$technical) stopifnot(identical(f$x[, !bio], d$x[, !bio]))
    if (id %in% native) stopifnot(all(is.finite(r$scores$qc_error)))
    if (id %in% c("qcrfsc", "serrf", "tiger"))
        stopifnot(is.finite(r$scores$shared_error[r$scores$id == id]))
    j <- which(bio)
    j <- j[order(m$id[j], method = "radix")]
    if (id %in% c("combat", "limma", "loess_combat", "loess_limma")) {
        y <- if (startsWith(id, "loess_")) run_suite(d, methods = "loess",
                bootstrap = 0L)$fits$loess$log[, j] else log2(s$x[, j])
        mod <- model.matrix(~factor(m$group[j]))
        batch <- factor(m$batch[j])
        expected <- if (endsWith(id, "limma")) {
            limma::removeBatchEffect(y, batch = batch, design = mod)
        } else sva::ComBat(y, batch, mod = mod, prior.plots = FALSE)
        stopifnot(max(abs(f$log[, j] - expected)) < 1e-8)
    }
    if (id %in% normal) {
        v <- s$x[!a$standard, ]
        tr <- r$plan$role == "qc"
        med <- function(x) apply(x, 2, median)
        fac <- switch(id,
            pqn = med(v / apply(v[, tr], 1, median)),
            median = med(v) / median(med(v[, tr])),
            tic = colSums(v) / median(colSums(v[, tr])))
        stopifnot(max(abs(log2(sweep(v, 2, fac, "/")) - f$log[!a$standard, ])) < 1e-8)
    }
    if (id == "waveica2") {
        w <- d
        w$x[1, which(bio)[1:3]] <- NA_real_
        w$x[2, which(!bio)[1]] <- NA_real_
        tmp <- run_suite(w, methods = id, imputation = "knn_cr", bootstrap = 0)$fits[[id]]
        stopifnot(!is.null(tmp), sum(tmp$temporary_mask) == 3,
                  !any(tmp$temporary_mask[, !bio]), identical(is.na(tmp$x), is.na(w$x)))
    }
    cat("Supported features:", sum(f$supported), "/", nrow(s$x), "\n")
}

imputation <- function(id) {
    w <- d
    w$x[1:3, which(bio)[1:6]] <- NA_real_
    w$x[1, which(m$type == "qc")[1]] <- NA_real_
    w$x[2, which(m$type == "reserve")[1]] <- NA_real_
    fit <- impute_biological(w, id)
    stopifnot(sum(fit$imputed) == 18L, !any(fit$imputed[, !bio]),
              identical(fit$x[!fit$imputed], w$x[!fit$imputed]),
              all(is.finite(fit$x[, bio])), all(fit$x[, bio] > 0))
}

tables <- function() {
    path <- system.file("extdata", package = "easyOmicsCorrect", mustWork = TRUE)
    study <- import_omics(file.path(path, "abundance.csv"), file.path(path, "metadata.csv"),
        "id", "linear", sample_type = "type", study_values = "sample", qc_values = "qc",
        reserve_values = "reserve", batch = "batch", injection_order = "order",
        pool = "pool", group = "group")
    r <- run_suite(study)
    stopifnot(r$selected == "loess_align", identical(dim(prepare_analysis(r, "PCA")$x), c(120L, 50L)))
    out <- tempfile()
    export_suite(r, out)
    copy <- new.env()
    source(file.path(out, "replay.R"), local = copy, chdir = TRUE)
    stopifnot(isTRUE(copy$ok))
}
excel <- function() {
    x <- tempfile(fileext = ".xlsx")
    meta <- tempfile(fileext = ".xlsx")
    writexl::write_xlsx(data.frame(feature = rownames(s$x), s$x, check.names = FALSE), x)
    writexl::write_xlsx(m[nrow(m):1, ], meta)
    obj <- import_omics(x, meta, "id", "linear", sample_type = "type",
        qc_values = "qc", reserve_values = "reserve", study_values = "sample",
        batch = "batch", injection_order = "order", pool = "pool")
    stopifnot(isTRUE(all.equal(s$x, obj$x, tolerance = 1e-8)), identical(obj$m$id, m$id))
}
bridge <- function() {
    # A minimal S4 fixture for the assay contract, independent of a name parser.
    loadNamespace("SummarizedExperiment")
    methods::setClass("LipidomicsExperiment", contains = "SummarizedExperiment",
                      where = .GlobalEnv)
    rd <- S4Vectors::DataFrame(Class = a$class, Molecule = rownames(s$x), istd = a$standard,
                               row.names = rownames(s$x))
    obj <- SummarizedExperiment::SummarizedExperiment(assays = list(Area = s$x),
        rowData = rd, colData = S4Vectors::DataFrame(m, row.names = m$id),
        metadata = list(summarized = TRUE))
    aa <- SummarizedExperiment::assays(obj)
    S4Vectors::mcols(aa) <- S4Vectors::DataFrame(logged = FALSE, normalized = FALSE)
    SummarizedExperiment::assays(obj) <- aa
    obj <- methods::new("LipidomicsExperiment", obj)
    inp <- from_lipidomics(obj, sample_type = "type", qc_values = "qc",
        reserve_values = "reserve", batch = "batch", injection_order = "order", pool = "pool")
    res <- run_suite(inp)
    dest <- to_lipidomics(res, obj)
    stopifnot(identical(SummarizedExperiment::assay(dest, "Area"), s$x),
              identical(SummarizedExperiment::assay(dest, "Area_corrected"), res$fits[[res$selected]]$x))
}
one <- function(id) {
    if (id %in% fills) return(imputation(id))
    if (id == "tables") return(tables())
    if (id == "excel") return(excel())
    if (id == "bridge") return(bridge())
    if (id == "shiny") return(source(".github/scripts/shiny.R", local = TRUE))
    if (id == "r2_diff") {
        ranks <- rank_suite(run_suite(d, "align"), "r2_diff")
        stopifnot(nrow(ranks) == 2, all(is.finite(ranks$value)))
        return(invisible(NULL))
    }
    correction(id)
}

ids <- commandArgs(trailingOnly = TRUE)
stopifnot(length(ids) > 0L)
summary_file <- Sys.getenv("GITHUB_STEP_SUMMARY")
failed <- character()
for (id in ids) {
    cat("\n::group::", id, "\n", sep = "")
    err <- tryCatch({ one(id); NULL }, error = function(e) conditionMessage(e))
    cat("::endgroup::\n")
    if (!is.null(err)) {
        failed <- c(failed, id)
        cat("::error title=", id, "::", gsub("[\r\n]", " ", err), "\n", sep = "")
    }
    status <- if (is.null(err)) "PASS" else "FAIL"
    cat(id, status, "\n")
    if (nzchar(summary_file)) cat("- ", status, " **", id, "**\n",
        file = summary_file, append = TRUE, sep = "")
}
print(sessionInfo())
if (length(failed)) stop("Failed: ", paste(failed, collapse = ", "))
