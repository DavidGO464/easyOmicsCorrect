library(shiny)
library(easyOmicsCorrect)
options(shiny.maxRequestSize = 100 * 1024^2)
read_local <- getFromNamespace("read_eoc", "easyOmicsCorrect")
app_file <- function(name) {
  system.file("app", name, package = "easyOmicsCorrect", mustWork = TRUE)
}
source(app_file("language.R"), local = TRUE, encoding = "UTF-8")
upload <- function(key) {
  fileInput(
    key,
    caption(key),
    accept = c(".csv", ".tsv", ".xlsx", ".xls"),
    buttonLabel = caption("browse"),
    placeholder = label_text("empty", "en")
  )
}
download <- function(key, title = key) downloadButton(key, caption(title))
check <- function(key, value = FALSE) checkboxInput(key, caption(key), value)
fillers <- c("knn_cr", "knn_tn", "missForest", "QRILC", "EM", "PMM")
table_panel <- function(name) div(class = "data", tableOutput(name))
ui <- fluidPage(
  tags$head(tags$style(HTML(
    "
        body{background:#f3f7f7;color:#17383c;font:15px/1.5 system-ui,sans-serif}
        .container-fluid{max-width:1420px;padding:24px 4%}
        header{display:flex;align-items:center;gap:24px;justify-content:space-between;flex-wrap:wrap;margin-bottom:18px}
        header .form-group{width:170px!important;margin:0}
        h1,h2,h3{font-weight:650;letter-spacing:-.025em}h1{font-size:28px;margin:0 0 5px}h3{font-size:19px}
        .well,.card{background:white;border:1px solid #d6e4e5;border-radius:14px;box-shadow:none;padding:20px;margin-bottom:18px}
        label{font-weight:560}.btn-primary{background:#076d67;border-color:#076d67}
        .nav-tabs>li>a{color:#096962;font-weight:550}.tab-content{padding-top:16px}
        small,.help-block{color:#49656a}.data{overflow-x:auto}table{font-size:13px}
        .kpi{background:#e4f4f0;padding:14px;border-radius:8px;font-weight:600;margin-bottom:8px}
        .shiny-output-error{color:#963127}.btn{margin-bottom:6px}.form-control{box-shadow:none}
        .text-es,html[lang=es] .text-en{display:none}html[lang=es] .text-es{display:inline}
        #catalog td:nth-child(2){min-width:190px}#catalog td:last-child{min-width:150px}
        #warnings{color:#834300;white-space:pre-wrap}#catalog td,#log td{vertical-align:top}
    "
  ))),
  includeScript(app_file("locale.js")),
  tags$header(
    id = "locale-settings",
    `data-upload-en` = label_text("uploaded", "en"),
    `data-upload-es` = label_text("uploaded", "es"),
    `data-en` = label_text("empty", "en"),
    `data-es` = label_text("empty", "es"),
    div(
      h1("easyOmicsCorrect"),
      caption("title"),
      as.character(utils::packageVersion("easyOmicsCorrect"))
    ),
    selectInput(
      "language",
      "Language / Idioma",
      c("English" = "en", "Español" = "es"),
      selectize = FALSE
    )
  ),
  sidebarLayout(
    sidebarPanel(
      width = 4,
      check("demo", TRUE),
      conditionalPanel(
        "!input.demo",
        upload("x"),
        upload("md"),
        upload("feat"),
        choice_input("orientation", c("features_in_rows", "samples_in_rows")),
        choice_input("scale", c("", "linear", "log2", "log10")),
        check("zeros"),
        uiOutput("mapping"),
        uiOutput("cov_controls"),
        uiOutput("roles"),
        conditionalPanel("!input.sample_type", check("onlystudy")),
        uiOutput("markers"),
        check("one"),
        check("shared"),
        choice_group(
          "prior",
          c("drift", "batch", "normalization", "imputation")
        ),
        textInput("history", caption("history"), "")
      ),
      check("dilution"),
      numericInput("maxna", caption("maxna"), 20, min = 0, max = 100, step = 5),
      choice_input("rule", c("overall", "each_group", "any_group")),
      check("filter"),
      helpText(caption("filter_help"))
    ),
    mainPanel(
      width = 8,
      div(
        class = "card",
        div(class = "kpi", textOutput("count")),
        textOutput("confounding"),
        tabsetPanel(
          id = "tabs",
          tabPanel(
            caption("design"),
            value = "design",
            h3(caption("requirements")),
            p(caption("preliminary")),
            textOutput("model_info"),
            table_panel("catalog"),
            h3(caption("missing_title")),
            table_panel("missing"),
            download("audit")
          ),
          tabPanel(
            caption("compare"),
            value = "compare",
            uiOutput("choose"),
            helpText(caption("combined_help")),
            check("adaptive"),
            choice_input("shift", c("unknown", "plausible", "unlikely")),
            choice_group("norm", c("pqn", "median", "tic"), TRUE),
            choice_input("imp", c("complete", fillers)),
            helpText(caption("impute_help")),
            check("tune"),
            actionButton("run", caption("run"), class = "btn-primary"),
            p(caption("run_help")),
            textOutput("msg")
          ),
          tabPanel(
            caption("results"),
            value = "results",
            h3(textOutput("status")),
            plotOutput("qc", height = "280px"),
            table_panel("scores"),
            table_panel("log"),
            textOutput("warnings"),
            helpText(caption("score_help")),
            uiOutput("lipid_tab"),
            download("report"),
            download("full")
          ),
          tabPanel(
            caption("export"),
            value = "export",
            uiOutput("fitted"),
            p(caption("export_help")),
            div(class = "kpi", textOutput("coverage_notice")),
            download("supported_csv"),
            download("unsupported_csv"),
            download("coverage_csv"),
            download("master"),
            download("support", "support_button"),
            h3(caption("prepare")),
            choice_input("target", c("PCA", "limma", "PLS-DA", "custom")),
            choice_input(
              "trans",
              c("log2", "linear", "log10", "glog", "original")
            ),
            choice_input(
              "sc",
              c("none", "center", "pareto", "auto", "range", "power")
            ),
            choice_input("fill", c("none", fillers)),
            check("drop"),
            textOutput("outdim"),
            download("ready"),
            download("prep")
          )
        )
      ),
      tags$small(caption("privacy"))
    )
  )
)
server <- function(input, output, session) {
  language <- reactive(if (identical(input$language, "es")) "es" else "en")
  txt <- function(key) label_text(key, language())
  # Keep errors as data until rendering. A language switch must not fit
  # models again or clear a user's files and manually selected pipeline.
  checked <- function(expr) {
    tryCatch(expr, error = function(e) {
      if (inherits(e, "shiny.silent.error")) {
        stop(e)
      }
      validate(need(
        FALSE,
        paste(txt("error"), translate_messages(conditionMessage(e), language()))
      ))
    })
  }
  base <- reactive(checked({
    if (isTRUE(input$demo)) {
      study <- example_study(5655, features = 30)
      study$metadata$global_order <- seq_len(nrow(study$metadata))
      return(list(
        x = study$x,
        m = study$metadata,
        an = data.frame(id = rownames(study$x), study$annotations)
      ))
    }
    req(input$x, input$md)
    list(x = read_local(input$x$datapath), m = read_local(input$md$datapath))
  }))
  output$mapping <- renderUI({
    req(!input$demo)
    metadata <- base()$m
    guesses <- suggest_mapping(metadata)
    tagList(
      lapply(names(guesses), function(key) {
        guess <- guesses[[key]]
        choice_input(
          key,
          c("", names(metadata)),
          empty = "unassigned",
          literal = TRUE,
          selected = if (is.na(guess)) "" else guess
        )
      }),
      selectizeInput("cov", caption("cov"), names(metadata), multiple = TRUE)
    )
  })
  # Bind choices to column names, independent of selection order or language.
  cov_id <- function(k) paste0("cov_", paste(utf8ToInt(enc2utf8(k)), collapse = "_"))
  output$cov_controls <- renderUI({
    req(!input$demo, length(input$cov) > 0)
    tagList(helpText(caption("cov_hint")), lapply(input$cov, function(key) {
      id <- cov_id(key)
      old <- isolate(input[[id]])
      tagList(
        choice_input(id, c("factor", "numeric", "ordered"), label = key,
                     selected = if (is.null(old)) "factor" else old),
        conditionalPanel(sprintf("input.%s == 'ordered'", id),
          textAreaInput(paste0(id, "_levels"), caption("cov_levels"),
                        value = isolate(input[[paste0(id, "_levels")]])))
      )
    }))
  })
  cov_specs <- reactive({
    keys <- input$cov
    if (!length(keys)) return(list())
    types <- vapply(keys, function(k) req(input[[cov_id(k)]]), character(1))
    names(types) <- keys
    ordered_keys <- keys[types == "ordered"]
    lev <- lapply(ordered_keys, function(k) {
      raw <- req(input[[paste0(cov_id(k), "_levels")]])
      trimws(strsplit(raw, "\n", fixed = TRUE)[[1]])
    })
    names(lev) <- ordered_keys
    list(types = types, levels = lev)
  })
  role_values <- reactive({
    req(!input$demo, input$sample_type)
    unique(as.character(base()$m[[input$sample_type]]))
  })
  output$roles <- renderUI({
    values <- role_values()
    tagList(lapply(seq_along(values), function(i) {
      choice_input(
        paste0("role", i),
        c("", "sample", "qc", "reserve", "exclude"),
        label = span(caption("assign"), values[i])
      )
    }))
  })
  output$markers <- renderUI({
    req(!input$demo, input$orientation)
    abundance <- base()$x
    ids <- if (input$orientation == "features_in_rows") {
      abundance[[1]]
    } else {
      names(abundance)[-1]
    }
    tagList(
      selectizeInput("standards", caption("standards"), ids, multiple = TRUE),
      selectizeInput("neg", caption("neg"), ids, multiple = TRUE)
    )
  })
  design <- reactive(checked({
    data <- base()
    if (isTRUE(input$demo)) {
      return(import_omics(
        data$x,
        data$m,
        "id",
        "linear",
        sample_type = "type",
        qc_values = "qc",
        reserve_values = "reserve",
        batch = "batch",
        group = "group",
        injection_order = "order",
        global_order = "global_order",
        pool = "pool",
        feature_metadata = data$an,
        dilution = input$dilution
      ))
    }
    req(input$scale, input$sample_id)
    if (!isTruthy(input$sample_type) && !isTRUE(input$onlystudy)) {
      validate(need(FALSE, txt("confirm_role")))
    }
    column <- function(key) if (isTruthy(input[[key]])) input[[key]] else NULL
    values <- roles <- character()
    if (isTruthy(input$sample_type)) {
      values <- role_values()
      roles <- vapply(
        seq_along(values),
        function(i) req(input[[paste0("role", i)]]),
        character(1)
      )
    }
    import_omics(
      data$x,
      data$m,
      input$sample_id,
      input$scale,
      input$orientation,
      sample_type = column("sample_type"),
      qc_values = values[roles == "qc"],
      reserve_values = values[roles == "reserve"],
      exclude_values = values[roles == "exclude"],
      study_values = values[roles == "sample"],
      batch = column("batch"),
      injection_order = column("injection_order"),
      global_order = column("global_order"),
      group = column("group"),
      pool = column("pool"),
      common_pool = input$shared,
      subject = column("subject"),
      covariates = input$cov,
      covariate_types = cov_specs()$types,
      covariate_levels = cov_specs()$levels,
      feature_metadata = if (!is.null(input$feat)) {
        input$feat$datapath
      } else {
        NULL
      },
      standards = input$standards,
      negative_controls = input$neg,
      zeros = if (input$zeros) "missing" else "error",
      dilution = input$dilution,
      history = if (isTruthy(trimws(input$history))) {
        input$history
      } else {
        "Unspecified processing"
      },
      prior = input$prior,
      single_run = input$one
    )
  }))
  audit <- reactive(checked(assess_missingness(
    design(),
    input$maxna / 100,
    input$rule
  )))
  d <- reactive(checked(
    if (input$filter) {
      filter_features(design(), input$maxna / 100, input$rule)
    } else {
      design()
    }
  ))
  output$count <- renderText({
    study <- d()
    sprintf(
      txt("count"),
      nrow(study$x),
      nrow(design()$x),
      sum(study$m$type == "sample"),
      sum(study$m$type == "qc"),
      sum(study$m$type == "reserve"),
      length(study$batches)
    )
  })
  output$model_info <- renderText({
    study <- d()
    if (!length(study$covariates)) return("")
    info <- getFromNamespace("batch_diagnostics", "easyOmicsCorrect")(study)
    status <- translate_messages(info$status, language())
    if (!is.null(info$rank))
      status <- paste(status, sprintf(txt("cov_rank"), info$rank, info$columns,
                                     info$residual_df))
    paste(paste(study$covariates, txt(study$covariate_types), sep = " = ",
                collapse = ", "), status, sep = " · ")
  })
  output$confounding <- renderText(txt(d()$confounding))
  catalog <- reactive(checked(available_methods(d())))
  output$catalog <- renderTable(
    {
      methods <- catalog()
      details <- data.frame(
        method = methods$method,
        summary = txt(paste0("about_", methods$method)),
        package = methods$package,
        eligible = methods$eligible,
        reason = methods$reason
      )
      display_table(details, language())
    },
    striped = TRUE
  )
  output$missing <- renderTable(display_table(
    head(audit()$features, 8),
    language()
  ))
  output$choose <- renderUI({
    methods <- catalog()
    keys <- setdiff(methods$method[methods$eligible], "raw")
    if (all(c("loess", "combat") %in% keys)) {
      keys <- c(keys, "loess_combat")
    }
    if (all(c("loess", "limma") %in% keys)) {
      keys <- c(keys, "loess_limma")
    }
    checkboxGroupInput(
      "methods",
      caption("methods"),
      keys,
      selected = intersect(keys, c("align", "loess", "loess_align", "linear")),
      inline = TRUE
    )
  })
  conf <- reactive(list(
    design = d(),
    global_shift = input$shift,
    selection = if (isTRUE(input$adaptive)) "qc_adaptive" else "native",
    methods = as.character(input$methods),
    normalizations = c("none", input$norm),
    imputation = input$imp,
    max_missing = input$maxna / 100,
    rule = input$rule,
    tune = input$tune
  ))
  done <- eventReactive(input$run, {
    settings <- conf()
    comparison <- tryCatch(
      withProgress(
        message = txt("progress"),
        value = .3,
        do.call(run_suite, settings)
      ),
      error = identity
    )
    if (!inherits(comparison, "error")) {
      updateTabsetPanel(session, "tabs", "results")
    }
    list(settings = settings, comparison = comparison)
  })
  result <- reactive(checked({
    previous <- done()
    if (!identical(conf(), previous$settings)) {
      validate(need(FALSE, txt("changed")))
    }
    if (inherits(previous$comparison, "error")) {
      stop(previous$comparison)
    }
    previous$comparison
  }))
  output$msg <- renderText({
    result()
    txt("finished")
  })
  output$status <- renderText({
    comparison <- result()
    if (!is.na(comparison$selected)) {
      return(paste(txt("selected"), "·", comparison$selected))
    }
    if (!is.na(comparison$qc_choice)) {
      return(sprintf(txt("review"), comparison$qc_choice))
    }
    paste(
      txt("abstain"),
      "·",
      translate_messages(comparison$status, language())
    )
  })
  output$warnings <- renderText({
    notes <- result()$notes
    lines <- unlist(lapply(names(notes), function(id) {
      if (length(notes[[id]])) {
        paste(id, "·", translate_messages(notes[[id]], language()))
      }
    }))
    if (length(lines)) paste(c(txt("warnings"), lines), collapse = "\n") else ""
  })
  output$qc <- renderPlot({
    scores <- result()$scores
    scores <- scores[is.finite(scores$shared_error), ]
    validate(need(nrow(scores) > 0, txt("needqc")))
    par(mar = c(3, 9, 2, 1))
    barplot(
      scores$shared_error,
      names.arg = scores$id,
      horiz = TRUE,
      las = 1,
      col = "#137b71",
      border = NA,
      main = txt("plot")
    )
  })
  output$lipid_tab <- renderUI({
    if (is.null(result()$plan$design$annotations$class)) {
      return(NULL)
    }
    tagList(
      h3(caption("class_title")),
      helpText(caption("class_help")),
      table_panel("lipid_preview"),
      download("lipid_csv", "classes"),
      download("lipid_structure", "structure"),
      download("lipid_cor", "correlations"),
      download("lipid_standards", "standards")
    )
  })
  lipid_view <- reactive(checked({
    fit()
    lipid_diagnostics(result(), unique(c("raw", input$id)))
  }))
  output$lipid_preview <- renderTable(
    display_table(head(lipid_view()$classes, 12), language()),
    digits = 3
  )
  lipid_file <- function(key) {
    force(key)
    downloadHandler(paste0(key, ".csv"), function(p) {
      write.csv(lipid_view()[[key]], p, row.names = FALSE)
    })
  }
  output$lipid_csv <- lipid_file("classes")
  output$lipid_structure <- lipid_file("structure")
  output$lipid_cor <- lipid_file("correlations")
  output$lipid_standards <- lipid_file("standards")
  output$scores <- renderTable(
    display_table(result()$scores, language()),
    digits = 4
  )
  output$log <- renderTable(display_table(result()$menu, language()))
  output$fitted <- renderUI({
    comparison <- result()
    selectInput(
      "id",
      caption("export_id"),
      names(comparison$fits),
      selected = if (is.na(comparison$selected)) "raw" else comparison$selected
    )
  })
  fit <- reactive({
    req(input$id %in% names(result()$fits))
    result()$fits[[input$id]]
  })
  ready <- reactive(checked({
    fit()
    prepare_analysis(
      result(),
      target = input$target,
      transformation = input$trans,
      scaling = input$sc,
      imputation = input$fill,
      id = input$id,
      max_missing = input$maxna / 100,
      incomplete = if (input$drop) "drop" else "error"
    )
  }))
  output$outdim <- renderText({
    data <- ready()
    sprintf(
      txt("dimensions"),
      nrow(data$x),
      ncol(data$x),
      sum(data$imputed),
      length(data$dropped)
    )
  })
  output$audit <- downloadHandler("ausencias.csv", function(p) {
    write.csv(audit()$features, p, row.names = FALSE)
  })
  output$full <- downloadHandler("estudio.rds", function(p) {
    saveRDS(result(), p)
  })
  output$report <- downloadHandler("comparacion.csv", function(p) {
    write.csv(result()$scores, p, row.names = FALSE)
  })
  coverage_data <- reactive({
    getFromNamespace("support_summary", "easyOmicsCorrect")(
      result()$plan$design, fit(), input$id)
  })
  biological_rows <- function(rows) {
    fit()$x[rows, result()$plan$design$m$type == "sample", drop = FALSE]
  }
  output$coverage_notice <- renderText({
    info <- coverage_data()
    sprintf(txt("coverage_notice"), info$supported, info$total,
            100 * info$coverage, info$unsupported)
  })
  output$coverage_csv <- downloadHandler("correction_summary.csv", function(p) {
    write.csv(coverage_data(), p, row.names = FALSE)
  })
  output$supported_csv <- downloadHandler("biological_supported.csv", function(p) {
    write.csv(biological_rows(fit()$supported), p)
  })
  output$unsupported_csv <- downloadHandler("biological_unsupported.csv", function(p) {
    write.csv(biological_rows(!fit()$supported), p)
  })
  output$master <- downloadHandler("biologicas.csv", function(p) {
    write.csv(biological_rows(TRUE), p)
  })
  output$support <- downloadHandler("soporte.csv", function(p) {
    write.csv(
      data.frame(
        id = rownames(fit()$x),
        ok = fit()$supported,
        reason = fit()$reason
      ),
      p,
      row.names = FALSE
    )
  })
  output$ready <- downloadHandler("preparada.csv", function(p) {
    write.csv(ready()$x, p)
  })
  output$prep <- downloadHandler("preparacion.rds", function(p) {
    saveRDS(ready(), p)
  })
}
shinyApp(ui, server)
