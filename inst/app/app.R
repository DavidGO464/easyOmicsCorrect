library(shiny)
library(easyOmicsCorrect)
options(shiny.maxRequestSize=100*1024^2)
read_local <- getFromNamespace("read_eoc","easyOmicsCorrect")
roles <- c("Biológica"="sample","QC de ajuste"="qc","Referencia reservada"="reserve","Blanco o excluir"="exclude")
ui <- fluidPage(
 tags$head(tags$style(HTML("
 body{background:#f4f7f8;color:#13353f;font:15px/1.55 system-ui,sans-serif}
 .container-fluid{max-width:1320px;padding:24px 4%}
 h1,h2,h3{font-weight:650;letter-spacing:-.025em} h1{font-size:29px} h3{font-size:19px}
 .well,.card{background:white;border:1px solid #d6e4e5;border-radius:14px;box-shadow:none;padding:20px;margin-bottom:18px}
 label{font-weight:560}.btn-primary{background:#076d67;border-color:#076d67}
 .nav-tabs>li>a{color:#096962;font-weight:550}.tab-content{padding-top:16px}
 small,.help-block{color:#49656a}.data{overflow-x:auto}table{font-size:13px}
 .kpi{background:#e4f4f0;padding:14px;border-radius:8px;font-weight:600}
 .shiny-output-error{color:#a84231} .form-control{box-shadow:none}
 "))),
 h1("easyOmicsCorrect"),p(paste("Corrección de intensidades · Estudio local · Versión",
    as.character(utils::packageVersion("easyOmicsCorrect")))),
 sidebarLayout(sidebarPanel(width=4,
  checkboxInput("demo","Usar el estudio simulado",TRUE),
  conditionalPanel("!input.demo",
   fileInput("x","1  ·  Matriz de abundancias",accept=c(".csv",".tsv",".xlsx")),
   fileInput("md","2  ·  Metadatos de inyecciones",accept=c(".csv",".tsv",".xlsx")),
   fileInput("feat","Anotaciones opcionales por analito",accept=c(".csv",".tsv",".xlsx")),
   selectInput("orientation","Cada fila de la matriz representa",c("Analito"="features_in_rows","Inyección"="samples_in_rows")),
   selectInput("scale","Escala de entrada",c("Confirmar"="","Lineal"="linear","Log2"="log2","Log10"="log10")),
   checkboxInput("zeros","Ceros lineales significan ausencia",FALSE),
   uiOutput("mapping"),uiOutput("roles"),
   conditionalPanel("!input.sample_type",checkboxInput("onlystudy","Confirmo que todas las inyecciones son biológicas",FALSE)),
   uiOutput("markers"),
   checkboxInput("one","Confirmo una única corrida sin columna de lote",FALSE),
   checkboxInput("shared","Confirmo un mismo pool de QC sin columna de pool",FALSE),
   checkboxGroupInput("prior","Ya se aplicó",c("Deriva"="drift","Lote"="batch","Normalización"="normalization","Imputación"="imputation")),
   textInput("history","Procesamiento previo","Desconocido")),
  checkboxInput("dilution","Es razonable asumir dilución",FALSE),
  numericInput("maxna","Máximo de NA biológicos (%)",20,min=0,max=100,step=5),
  selectInput("rule","Evaluar detección",c("Global"="overall","En cada grupo"="each_group","En algún grupo"="any_group")),
  checkboxInput("filter","Aplicar el filtro a las filas",FALSE),
  helpText("La auditoría por sí sola conserva todas las filas. Los QC y las reservas nunca se imputan.")),
 mainPanel(width=8,
  div(class="card",div(class="kpi",textOutput("count")),textOutput("confounding"),
   tabsetPanel(id="tabs",
    tabPanel("1 · Diseño",h3("Métodos y requisitos"),p("Elegibilidad preliminar. El ajuste puede revelar limitaciones adicionales."),
      div(class="data",tableOutput("catalog")),h3("Datos faltantes"),div(class="data",tableOutput("missing")),downloadButton("audit","Auditoría CSV")),
    tabPanel("2 · Comparar",uiOutput("choose"),
       checkboxInput("adaptive","Evaluar las normalizaciones elegidas con QC separados (experimental)",FALSE),
       selectInput("shift","¿Podría haber un cambio biológico global?",c("Se desconoce"="unknown","Sí, es plausible"="plausible","Poco probable según el diseño"="unlikely")),
       checkboxGroupInput("norm","Añadir alternativas de normalización",c("PQN"="pqn","Mediana"="median","TIC"="tic"),inline=TRUE),
       selectInput("imp","Datos incompletos en métodos que exigen completitud",c("Solo analitos completos"="complete","knn_cr","knn_tn","missForest","QRILC","EM","PMM")),
       checkboxInput("tune","Ajustar LOESS con validación interna",FALSE),
       actionButton("run","Comparar métodos",class="btn-primary"),
       p("Se incluye la matriz original como referencia. Los métodos externos pueden tardar varios minutos."),
       textOutput("msg")),
    tabPanel("3 · Resultados",h3(textOutput("status")),plotOutput("qc",height="260px"),
       div(class="data",tableOutput("scores"),tableOutput("log")),
       helpText("La selección usa métodos nativos. El modo experimental compara también sus normalizaciones si se confirma dilución. shared_error compara los QC de evaluación en un panel común. NA indica evidencia insuficiente o una rama exploratoria."),
       uiOutput("lipid_tab"),
       downloadButton("report","Resultados CSV"),downloadButton("full","Estudio RDS privado")),
    tabPanel("4 · Exportar",uiOutput("fitted"),
       p("La matriz maestra contiene solo las inyecciones biológicas. Se conservan los NA y las filas sin soporte permanecen sin corregir."),
       downloadButton("master","Matriz maestra CSV"),downloadButton("support","Soporte por analito"),
       h3("Preparar una copia"),selectInput("target","Destino",c("PCA","limma","PLS-DA","custom")),
       selectInput("trans","Transformación",c("log2","linear","log10","glog","original")),
       selectInput("sc","Escalado",c("none","center","pareto","auto","range","power")),
       selectInput("fill","Imputación final",c("none","knn_cr","knn_tn","EM","PMM","missForest","QRILC")),
       checkboxInput("drop","Excluir filas que no se puedan usar",FALSE),
       textOutput("outdim"),downloadButton("ready","Matriz preparada CSV"),downloadButton("prep","Copia y máscara RDS"))
   )),tags$small("Los archivos RDS pueden contener datos y metadatos del estudio. Consérvalos en un entorno privado."))))
server <- function(input,output,session){
 base <- reactive({
   if(input$demo) {
       s <- example_study(5655,features=30); s$metadata$global_order <- seq_len(nrow(s$metadata))
       return(list(x=s$x,m=s$metadata,an=data.frame(id=rownames(s$x),s$annotations)))
   }
   req(input$x,input$md)
   list(x=read_local(input$x$datapath),m=read_local(input$md$datapath))
 })
 output$mapping <- renderUI({
   req(!input$demo); md <- base()$m; a <- suggest_mapping(md)
   lab <- c("ID de inyección","Tipo de muestra","Lote","Orden de inyección","Grupo biológico","Pool de QC","Sujeto","Orden global")
   tagList(lapply(seq_along(a),function(i) selectInput(names(a)[i],lab[i],choices=c("Sin asignar"="",names(md)),
     selected=if(is.na(a[i])) "" else a[i])),selectizeInput("cov","Covariables a proteger en ComBat y limma",names(md),multiple=TRUE))
 })
 vals <- reactive({req(!input$demo,input$sample_type); unique(as.character(base()$m[[input$sample_type]]))})
 output$roles <- renderUI({
    v <- vals()
    tagList(lapply(seq_along(v),function(i) selectInput(paste0("role",i),paste("Clasificar",v[i]),c("Seleccionar"="",roles),selected="")))
 })
 output$markers <- renderUI({
    req(!input$demo,input$orientation); a <- base()$x
    ids <- if(input$orientation=="features_in_rows") a[[1]] else names(a)[-1]
    tagList(selectizeInput("standards","Estándares internos",ids,multiple=TRUE),
            selectizeInput("neg","Controles negativos",ids,multiple=TRUE))
 })
 design <- reactive({
    a <- base()
    if(input$demo) return(import_omics(a$x,a$m,"id","linear",sample_type="type",qc_values="qc",reserve_values="reserve",
        batch="batch",group="group",injection_order="order",global_order="global_order",pool="pool",feature_metadata=a$an,dilution=input$dilution))
    req(input$scale,input$sample_id)
    validate(need(isTruthy(input$sample_type)||isTRUE(input$onlystudy),"Asigna tipo de muestra o confirma que todas son biológicas."))
    getkey <- function(k) if(isTruthy(input[[k]])) input[[k]] else NULL
    v <- r <- character()
    if(isTruthy(input$sample_type)){
       v <- vals()
       r <- vapply(seq_along(v),function(i) req(input[[paste0("role",i)]]),character(1))
    }
    import_omics(a$x,a$m,input$sample_id,input$scale,input$orientation,getkey("sample_type"),
       v[r=="qc"],v[r=="reserve"],v[r=="exclude"],v[r=="sample"],getkey("batch"),getkey("injection_order"),
       getkey("global_order"),getkey("group"),getkey("pool"),input$shared,getkey("subject"),input$cov,
       if(!is.null(input$feat)) input$feat$datapath else NULL,input$standards,input$neg,
       if(input$zeros)"missing" else "error",input$dilution,input$history,input$prior,input$one)
 })
 audit <- reactive(assess_missingness(design(),input$maxna/100,input$rule))
 d <- reactive(if(input$filter) filter_features(design(),input$maxna/100,input$rule) else design())
 output$count <- renderText({a <- d(); sprintf("%d de %d analitos  ·  %d biológicas  ·  %d QC  ·  %d reservas  ·  %d lotes conocidos",
      nrow(a$x),nrow(design()$x),sum(a$m$type=="sample"),sum(a$m$type=="qc"),sum(a$m$type=="reserve"),length(a$batches))})
 output$confounding <- renderText({
     a <- d()
     if(a$confounding=="aliased") "Grupo y lote confundidos. No se puede separar su efecto."
     else if(a$confounding=="partial overlap") "Algunos grupos faltan en uno o más lotes. Revisa el diseño."
     else if(a$confounding=="not assessed") "No se pudo evaluar el solapamiento entre grupos y lotes."
     else "Hay solapamiento entre grupos y lotes."
 })
 output$catalog <- renderTable({
     z <- available_methods(d())
     data.frame(Método=z$method,Paquete=z$package,Disponible=ifelse(z$eligible,"Sí","No"),Motivo=z$reason)
 },striped=TRUE)
 output$missing <- renderTable(head(audit()$features,8))
 output$choose <- renderUI({
    z <- available_methods(d()); keys <- setdiff(z$method[z$eligible],"raw")
    if(all(c("loess","combat") %in% keys)) keys <- c(keys,"loess_combat")
    if(all(c("loess","limma") %in% keys)) keys <- c(keys,"loess_limma")
    checkboxGroupInput("methods","Métodos elegibles",keys,selected=intersect(keys,c("align","loess","loess_align","linear")),inline=TRUE)
 })
 conf <- reactive(list(design=d(),global_shift=input$shift,selection=if(isTRUE(input$adaptive))"qc_adaptive" else "native",methods=as.character(input$methods),normalizations=c("none",input$norm),
             imputation=input$imp,max_missing=input$maxna/100,rule=input$rule,tune=input$tune))
 done <- eventReactive(input$run,{
     q <- conf()
     obj <- withProgress(message="Comparando métodos",value=.3,do.call(run_suite,q))
     updateTabsetPanel(session,"tabs","3 · Resultados")
     list(q=q,obj=obj)
 })
 result <- reactive({z <- done();validate(need(identical(conf(),z$q),"Cambiaste parámetros. Vuelve a comparar."));z$obj})
 output$msg <- renderText({result();"Comparación terminada."})
 output$status <- renderText({z <- result();if(is.na(z$selected)&&!is.na(z$qc_choice)) paste("Los QC favorecen",z$qc_choice,"· Revisar posible cambio biológico global antes de normalizar.") else if(is.na(z$selected)) paste("Sin selección automática ·",z$status) else paste("Selección técnica ·",z$selected)})
 output$qc <- renderPlot({
    s <- result()$scores; s <- s[is.finite(s$shared_error),]
    validate(need(nrow(s)>0,"No hay suficientes QC para comparar."))
    par(mar=c(3,9,2,1)); barplot(s$shared_error,names.arg=s$id,horiz=TRUE,las=1,col="#137b71",border=NA,main="Error en QC de evaluación (log2)")
 })
 output$lipid_tab <- renderUI({
    if(is.null(result()$plan$design$annotations$class)) return(NULL)
    tagList(h3("Diagnóstico por clase"),helpText("Compara la opción elegida para exportación con los datos originales. Los cambios son descriptivos."),
      div(class="data",tableOutput("lipid_preview")),downloadButton("lipid_csv","Clases"),
      downloadButton("lipid_structure","Carbonos y dobles enlaces"),downloadButton("lipid_cor","Correlaciones"),
      downloadButton("lipid_standards","Estándares"))
 })
 lipid_view <- reactive({
    fit()
    lipid_diagnostics(result(),unique(c("raw",input$id)))
 })
 output$lipid_preview <- renderTable(head(lipid_view()$classes,12),digits=3)
 lipid_file <- function(key) {
    force(key)
    downloadHandler(paste0(key,".csv"),function(p)write.csv(lipid_view()[[key]],p,row.names=FALSE))
 }
 output$lipid_csv <- lipid_file("classes")
 output$lipid_structure <- lipid_file("structure")
 output$lipid_cor <- lipid_file("correlations")
 output$lipid_standards <- lipid_file("standards")
 output$scores <- renderTable(result()$scores,digits=4)
 output$log <- renderTable(result()$menu)
 output$fitted <- renderUI({z <- result();selectInput("id","Resultado a exportar",names(z$fits),selected=if(is.na(z$selected))"raw" else z$selected)})
 fit <- reactive({req(input$id %in% names(result()$fits));result()$fits[[input$id]]})
 ready <- reactive({fit();prepare_analysis(result(),target=input$target,transformation=input$trans,scaling=input$sc,
      imputation=input$fill,id=input$id,max_missing=input$maxna/100,incomplete=if(input$drop)"drop" else "error")})
 output$outdim <- renderText({a <- ready();paste(nrow(a$x),"×",ncol(a$x)," · celdas imputadas",sum(a$imputed)," · filas descartadas al preparar",length(a$dropped))})
 output$audit <- downloadHandler("ausencias.csv",function(p)write.csv(audit()$features,p,row.names=FALSE))
 output$full <- downloadHandler("estudio.rds",function(p)saveRDS(result(),p))
 output$report <- downloadHandler("comparacion.csv",function(p)write.csv(result()$scores,p,row.names=FALSE))
 output$master <- downloadHandler("biologicas.csv",function(p)write.csv(fit()$x[,d()$m$type=="sample",drop=FALSE],p))
 output$support <- downloadHandler("soporte.csv",function(p)write.csv(data.frame(id=rownames(fit()$x),ok=fit()$supported,reason=fit()$reason),p,row.names=FALSE))
 output$ready <- downloadHandler("preparada.csv",function(p)write.csv(ready()$x,p))
 output$prep <- downloadHandler("preparacion.rds",function(p)saveRDS(ready(),p))
}
shinyApp(ui,server)
