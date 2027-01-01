library(easyOmicsCorrect)
s <- example_study(5701, features = 16)
m <- s$metadata
m$sequence <- seq_len(nrow(m))
m$site <- factor(rep(c("01", "02", "03"), length.out = nrow(m)))
m$age <- 30 + m$sequence %% 37
m$grade <- ifelse(m$sequence %% 5 == 0, "II", "I")
make <- function(mt = m, x = s$x, keys = c("site", "age"), ...) {
  import_omics(x, mt, "id", "linear", sample_type = "type", qc_values = "qc",
    reserve_values = "reserve", batch = "batch", group = "group", pool = "pool",
    injection_order = "order", global_order = "sequence", covariates = keys, ...)
}
fails <- function(x) inherits(try(x, silent = TRUE), "try-error")
d <- make()
z <- assess_dataset(d)$batch_model
stopifnot(identical(d$m$site, m$site), identical(d$m$age, m$age),
          z$status == "full rank", z$columns == 5 + length(unique(m$batch)) - 1)
linear <- make(covariate_types = c(site = "numeric"))
stopifnot(assess_dataset(linear)$batch_model$columns == z$columns - 1,
          identical(linear$m$site, as.numeric(as.character(m$site))))
f <- tempfile(fileext = ".csv")
write.csv(m, f, row.names = FALSE)
warned <- FALSE
file_d <- withCallingHandlers(make(f, covariate_types = c(age = "numeric")),
  warning = function(w) {
    stopifnot(grepl("Numeric-looking text", conditionMessage(w)))
    warned <<- TRUE
    invokeRestart("muffleWarning")
  })
unlink(f)
stopifnot(warned, identical(d$m$site, file_d$m$site), identical(d$m$age, file_d$m$age))
ord <- make(keys = "grade", covariate_types = c(grade = "ordered"),
            covariate_levels = list(grade = c("II", "I")))
stopifnot(is.ordered(ord$m$grade), identical(levels(ord$m$grade), c("II", "I")),
  fails(make(covariate_types = c(site = "ordered"), mt = transform(m, site = as.character(site)))),
  fails(make(covariate_types = c(other = "numeric"))),
  fails(make(covariate_types = c(site = "factor"), covariate_levels = list(site = "01"))),
  fails(make(keys = "grade", covariate_types = c(grade = "numeric"))))
alias <- make(transform(m, site = batch))
stopifnot(assess_dataset(alias)$batch_model$status == "aliased")
blocked <- function(design, pattern) {
  a <- available_methods(design)
  a <- a[a$method %in% c("waveica", "waveica2"), ]
  w <- plan_pipelines(design, waveica = "complete")$wave$menu
  stopifnot(nrow(a) == 2, nrow(w) == 1, !any(c(a$eligible, w$eligible)),
            all(grepl(pattern, c(a$reason, w$reason))))
}
for (stage in c("batch", "drift")) blocked(make(prior = stage), "prior correction")
blocked(make(transform(m, group = batch)), "confounded")

x <- s$x
x[1, m$type == "qc"] <- NA_real_
r <- run_suite(make(x = x), "align", bootstrap = 0L)
p <- tempfile()
export_suite(r, p, "align", "Coverage regression")
read_rows <- function(name) as.matrix(read.csv(file.path(p, name), row.names = 1,
                                               check.names = FALSE))
fit <- r$fits$align
ok <- fit$supported
a <- read_rows("biological.csv")
stopifnot(!ok[1], any(ok), isTRUE(all.equal(a, fit$x[, m$type == "sample"])),
          identical(a[ok, , drop = FALSE], read_rows("biological_supported.csv")),
          identical(a[!ok, , drop = FALSE], read_rows("biological_unsupported.csv")),
          isTRUE(all.equal(a[1, ], x[1, m$type == "sample"])),
          read.csv(file.path(p, "correction_summary.csv"))$supported == sum(ok))
manifest <- read.csv(file.path(p, "checksums.csv"))
stopifnot(all(c("covariates.csv", "batch_model.csv", "biological_supported.csv",
                "biological_unsupported.csv", "correction_summary.csv") %in% manifest$path),
          all(tools::md5sum(file.path(p, manifest$path)) == manifest$md5))
unlink(p, recursive = TRUE)
export_pipeline(compare_pipelines(plan_pipelines(d)), p, "P0", "Reference")
stopifnot(nrow(read_rows("biological_supported.csv")) == nrow(x),
          length(readLines(file.path(p, "biological_unsupported.csv"))) == 1)
unlink(p, recursive = TRUE)
