# Server-level regression test, no browser or submission of sample data.
library(shiny)
library(easyOmicsCorrect)
path <- system.file("app", "app.R", package = "easyOmicsCorrect")
invisible(source(path, local = TRUE, encoding = "UTF-8"))
testServer(server, {
  session$setInputs(
    demo = TRUE,
    dilution = TRUE,
    rule = "overall",
    maxna = 20,
    filter = FALSE,
    methods = c("align", "loess", "loess_align"),
    norm = "pqn",
    adaptive = TRUE,
    shift = "unknown",
    imp = "complete",
    tune = FALSE,
    id = "align",
    target = "PCA",
    trans = "log2",
    sc = "center",
    fill = "none",
    drop = FALSE
  )
  session$setInputs(run = 1L)
  stopifnot(
    inherits(result(), "eoc_suite"),
    result()$args$selection == "qc_adaptive",
    nrow(lipid_view()$classes) == 20,
    nrow(ready()$x) == 120,
    identical(sort(unique(lipid_view()$classes$id)), c("align", "raw"))
  )
  initial <- result()
  stopifnot(
    grepl("biological", output$count),
    grepl("Eligible", output$catalog),
    grepl("QC coverage", output$scores)
  )
  session$setInputs(language = "es")
  stopifnot(
    identical(initial, result()),
    grepl("analitos", output$count),
    grepl("Disponible", output$catalog),
    grepl("Cobertura de QC", output$scores),
    grepl("celdas imputadas", output$outdim)
  )
  session$setInputs(language = "en")
  stopifnot(
    identical(initial, result()),
    grepl("imputed cells", output$outdim),
    identical(input$id, "align")
  )
  session$setInputs(dilution = FALSE, run = 2L)
  diagnostic <- function() tryCatch(result(), error = conditionMessage)
  stopifnot(grepl("Adaptive normalization", diagnostic()))
  session$setInputs(language = "es")
  stopifnot(grepl("normalización adaptativa", diagnostic()))
  cat("Shiny server comparison, PCA and class tables OK\n")
})

testServer(server, {
  session$setInputs(demo = TRUE, dilution = TRUE, rule = "overall",
    maxna = 20, filter = FALSE, methods = "align", norm = "none",
    adaptive = FALSE, shift = "unknown", imp = "complete", tune = FALSE,
    id = "align", language = "en")
  session$setInputs(run = 1L)
  stopifnot(grepl("supported", output$coverage_notice),
            nrow(biological_rows(fit()$supported)) == coverage_data()$supported,
            ncol(biological_rows(TRUE)) == 120L)
  session$setInputs(language = "es")
  stopifnot(grepl("con soporte", output$coverage_notice))
  session$setInputs(cov = c("site", "age", "grade"))
  do.call(session$setInputs, setNames(list("factor", "numeric", "ordered", "I\nII"),
    c(cov_id("site"), cov_id("age"), cov_id("grade"), paste0(cov_id("grade"), "_levels"))))
  stopifnot(identical(cov_specs()$levels$grade, c("I", "II")),
            identical(cov_specs()$types[["age"]], "numeric"))
})
