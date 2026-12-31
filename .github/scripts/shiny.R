# Server-level regression test, no browser or submission of sample data.
library(shiny)
library(easyOmicsCorrect)
path <- system.file("app","app.R",package="easyOmicsCorrect")
invisible(source(path,local=TRUE,encoding="UTF-8"))
testServer(server,{
  session$setInputs(demo=TRUE,dilution=TRUE,rule="overall",maxna=20,filter=FALSE,
    methods=c("align","loess","loess_align"),norm="pqn",adaptive=TRUE,
    shift="unknown",imp="complete",tune=FALSE,id="align",
    target="PCA",trans="log2",sc="center",fill="none",drop=FALSE)
  session$setInputs(run=1L)
  stopifnot(inherits(result(),"eoc_suite"),result()$args$selection=="qc_adaptive",
    nrow(lipid_view()$classes)==20, nrow(ready()$x)==120,
    identical(sort(unique(lipid_view()$classes$id)),c("align","raw")))
  cat("Shiny server comparison, PCA and class tables OK\n")
})
