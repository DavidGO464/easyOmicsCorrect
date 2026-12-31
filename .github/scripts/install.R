# Each matrix entry requests only the dependencies used in that job.
options(timeout = 600, Ncpus = 2L)
ids <- commandArgs(trailingOnly = TRUE)
cran <- list(
    qcrfsc = "randomForest", serrf = "randomForest",
    tiger = c("pbapply", "ppcor", "randomForest"),
    waveica = c("waveslim", "JADE", "corpcor", "pROC", "plsdepot",
                "fdrtool", "scatterplot3d", "ggfortify", "RColorBrewer", "ggplot2"),
    waveica2 = c("JADE", "corpcor", "waveslim", "ica", "mgcv"),
    EM = "norm", PMM = "mice", missForest = "missForest",
    QRILC = c("norm", "tmvtnorm"), excel = c("readxl", "writexl"),
    shiny = c("shiny", "testthat"), r2_diff = "lme4")
bioc <- list(limma = "limma", loess_limma = "limma", combat = "sva",
             loess_combat = "sva", eigenms = "ProteoMM",
             QRILC = c("impute", "pcaMethods"), bridge = c("S4Vectors", "SummarizedExperiment"))
pinned <- c(tiger = "cran/TIGERr@6b3c561e83148f1857056b795dd7b95861034737",
            waveica = "dengkuistat/WaveICA@55ccd67a8b54c8d1dc5bec9138ee7b2d397c8c49",
            waveica2 = "dengkuistat/WaveICA_2.0@56fff2e6b0410b5957c6ea83bc658241df222f41",
            QRILC = "cran/imputeLCMD@23debc0c095e85072f9d352ec7c531e17a5c70b2")
get_deps <- function(x) unique(unlist(x[intersect(ids, names(x))], use.names = FALSE))
# The two providers define the same class. Use separate matrix jobs so the
# constructor, validity checks and assay methods all come from one namespace.
if (any(ids %in% c("easyLipidomics", "lipidr"))) {
    provider <- ids[[1L]]
    cran[[provider]] <- c(cran$QRILC, "jsonlite", "data.table", "rlang", "dplyr",
                          "tidyr", "forcats", "ggplot2", "magrittr")
    bioc[[provider]] <- c(bioc$QRILC, bioc$bridge, "limma", "fgsea", "ropls")
    # Both providers require imputeLCMD before their own installation.
    ids <- c("QRILC", provider)
    if (provider == "easyLipidomics") {
        pinned[provider] <- "DavidGO464/easyLipidomics@4732ecabbd77313b9720ee7cbaa926a43e4c473e"
    }
}
b <- get_deps(bioc)
refs <- get_deps(pinned)
p <- c("withr", get_deps(cran), if (length(b)) "BiocManager", if (length(refs)) "remotes")
if (length(p)) install.packages(p)
if (length(b)) BiocManager::install(b, ask = FALSE, update = FALSE)
for (ref in refs) remotes::install_github(ref, dependencies = FALSE, upgrade = "never",
                                        build = FALSE, build_vignettes = FALSE)
if ("lipidr" %in% ids) BiocManager::install("lipidr", ask = FALSE, update = FALSE)
install.packages(".", repos = NULL, type = "source")
required <- c("easyOmicsCorrect", p, b, intersect(ids, c("lipidr", "easyLipidomics")),
              if ("QRILC" %in% ids) "imputeLCMD")
for (pkg in unique(required)) {
    if (!nzchar(system.file(package = pkg))) stop("Installation missing: ", pkg)
    cat(pkg, as.character(packageVersion(pkg)), "\n")
}
